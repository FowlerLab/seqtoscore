"""End-to-end orchestration for Stage 1 (count cache) and Stage 2 (scoring & QC)."""

from __future__ import annotations

import json
import time
from collections import defaultdict
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from isal import igzip

from seqtoscore.config import PipelineConfig, SampleEntry, sanitize_key
from seqtoscore.count import count_all_samples, count_paths
from seqtoscore.identity import canonicalize_variant
from seqtoscore.maps import BarcodeRegistry
from seqtoscore.provenance import build_catalog, write_provenance
from seqtoscore.qc import generate_cell_qc
from seqtoscore.scoring.calibration import (
    apply_gain_correction,
    apply_standard_curve,
    classify_variants,
    compute_ev_threshold,
    split_unscorable_variants,
)
from seqtoscore.scoring.error_models import get_error_model
from seqtoscore.scoring.scorers import get_scorer


def _read_cached_counts(counts_path: Path) -> pd.DataFrame:
    with igzip.open(counts_path, "rt", encoding="utf-8") as fh:
        return pd.read_csv(
            fh,
            sep="\t",
            dtype={
                "barcode": str,
                "library": str,
                "source": str,
                "raw_variant": str,
                "collision": int,
                "count": int,
            },
            keep_default_na=False,
        )


def _expand_cells(
    samples: list[SampleEntry],
    registry: BarcodeRegistry,
) -> dict[tuple[str, str, str], list[SampleEntry]]:
    """Group manifest entries by (library, assay, condition), expanding pooled FASTQs."""
    cells: dict[tuple[str, str, str], list[SampleEntry]] = defaultdict(list)
    all_libs = registry.library_names
    for s in samples:
        targets = all_libs if "*" in s.target_libraries else s.target_libraries
        for lib in targets:
            cells[(lib, s.assay, s.condition)].append(s)
    return dict(cells)


def _assemble_cell_barcode_table(
    library: str,
    assay: str,
    condition: str,
    cell_name: str,
    entries: list[SampleEntry],
    registry: BarcodeRegistry,
    cfg: PipelineConfig,
    cache_dir: Path,
    *,
    log_fn=print,
) -> tuple[pd.DataFrame, list[int], list[str], list[dict[str, Any]], list[dict[str, Any]], list[int]]:
    """Combine cached per-sample counts into one wide barcode table for a cell.

    Handles:
      - `merge_mode == "sum"`: sums raw barcode counts across runs for the same (replicate, channel)
      - `merge_mode == "separate_rep"`: promotes additional runs to new replicate indices
    """
    assay_cfg = cfg.get_assay_config(assay)

    # Assign effective replicate IDs per entry
    # If merge_mode == "separate_rep", distinct run_ids for the same replicate get distinct rep IDs
    base_reps = sorted({e.replicate for e in entries})
    sep_map: dict[tuple[int, str], int] = {}
    next_rep = (max(base_reps) + 1) if base_reps else 1

    # Track first run_id seen per replicate
    first_run_per_rep: dict[int, str] = {}
    for e in sorted(entries, key=lambda x: (x.replicate, x.run_id)):
        if e.replicate not in first_run_per_rep:
            first_run_per_rep[e.replicate] = e.run_id

    slot_entries: dict[tuple[int, str], list[SampleEntry]] = defaultdict(list)
    for e in entries:
        ch = assay_cfg.resolve_channel(e.channel)
        if e.merge_mode == "separate_rep" and e.run_id != first_run_per_rep[e.replicate]:
            key = (e.replicate, e.run_id)
            if key not in sep_map:
                sep_map[key] = next_rep
                next_rep += 1
            eff_rep = sep_map[key]
        else:
            eff_rep = e.replicate
        slot_entries[(eff_rep, ch)].append(e)

    rep_ids = sorted({rep for rep, _ in slot_entries})
    obs_channels = sorted({ch for _, ch in slot_entries})
    cfg_channels = assay_cfg.channel_order()
    if assay_cfg.scorer == "count_only" or not cfg_channels:
        channels = obs_channels
    elif assay_cfg.scorer == "enrich2" and not assay_cfg.channels:
        # Auto-detect 2-channel ratio vs >=3-timepoint WLS from manifest channels
        if len(obs_channels) >= 3 or not set(obs_channels).issubset(set(cfg_channels)):
            channels = obs_channels
        else:
            channels = cfg_channels
    else:
        channels = cfg_channels

    # Drop structurally incomplete replicates (e.g. Flag_3 present without Halo_3) with a clear
    # warning so only complete replicates in the manifest are scored and counted in mean_quant_barcodes.
    dropped_incomplete: list[dict[str, Any]] = []
    if assay_cfg.scorer != "count_only":
        is_wls = assay_cfg.scorer == "enrich2_wls" or (
            assay_cfg.scorer == "enrich2" and len(channels) >= 3
        )
        valid_reps: list[int] = []
        for rep in rep_ids:
            present = [ch for ch in channels if (rep, ch) in slot_entries]
            missing = [ch for ch in channels if (rep, ch) not in slot_entries]
            complete = (len(present) >= 3) if is_wls else (len(missing) == 0)
            if complete:
                valid_reps.append(rep)
            else:
                rec = {
                    "replicate": rep,
                    "present_channels": present,
                    "missing_channels": missing,
                }
                dropped_incomplete.append(rec)
                log_fn(
                    f"  [WARNING] {library}/{assay}: dropping incomplete replicate {rep} "
                    f"(present={present}, missing={missing})"
                )
        if not valid_reps:
            raise ValueError(
                f"No complete replicates available for ({library}, {assay}): "
                f"required channels={channels}; incomplete={dropped_incomplete}"
            )
        rep_ids = valid_reps

    # Apply explicit replicate exclusions configured in config.yaml (e.g. failed/degraded rep)
    excl_req = cfg.excluded_replicates_for(library, assay, condition, cell_name)
    excluded_reps = [r for r in rep_ids if r in excl_req]
    if excluded_reps:
        remaining = [r for r in rep_ids if r not in excl_req]
        if not remaining:
            raise ValueError(
                f"All replicates ({rep_ids}) were excluded for cell {cell_name!r} via exclude_replicates."
            )
        log_fn(
            f"  [INFO] {library}/{assay}/{condition}: excluding replicate(s) {excluded_reps} "
            f"per config.exclude_replicates (keeping {remaining})"
        )
        rep_ids = remaining

    valid_rep_set = set(rep_ids)

    # Resolve unresolved vs. softfilter-resolved collisions from the live registry so
    # toggling `filters.drop_softfilter_collisions` works immediately on cached Stage 1 counts.
    has_lib_map = library in registry.library_maps
    unresolved_coll_bcs: set[str] = set()
    softfilter_coll_bcs: set[str] = set()
    if has_lib_map:
        lib_df = registry.library_maps[library]
        unresolved_coll_bcs = set(lib_df.loc[lib_df["collision"], "barcode"])
        if "softfilter_collision" in lib_df.columns:
            softfilter_coll_bcs = set(lib_df.loc[lib_df["softfilter_collision"], "barcode"])
    std_name_by_bc: dict[str, str] = {}
    if registry.standards_df is not None and len(registry.standards_df):
        std_name_by_bc = dict(zip(registry.standards_df["barcode"], registry.standards_df["name"]))

    # Accumulate raw counts per (barcode, source, raw_variant, collision, softfilter_collision)
    bc_meta: dict[str, tuple[str, str, bool, bool]] = {}
    slot_counts: dict[tuple[int, str], dict[str, int]] = defaultdict(lambda: defaultdict(int))
    sample_qcs: list[dict[str, Any]] = []
    seen_qc_ids: set[str] = set()

    for (rep, ch), group in sorted(slot_entries.items()):
        if rep not in valid_rep_set:
            continue
        for e in group:
            c_path, q_path = count_paths(cache_dir, e.sample_id)
            if not c_path.exists():
                raise FileNotFoundError(
                    f"Cached count file missing for {e.sample_id}: {c_path}. Run `seqtoscore count` first."
                )
            if e.sample_id not in seen_qc_ids and q_path.exists():
                sample_qcs.append(json.loads(q_path.read_text(encoding="utf-8")))
                seen_qc_ids.add(e.sample_id)

            df = _read_cached_counts(c_path)
            sub = df[(df["library"] == library) | (df["library"] == "__standards__")]
            slot_dict = slot_counts[(rep, ch)]
            for bc, src, raw_var, coll, cnt in zip(
                sub["barcode"], sub["source"], sub["raw_variant"], sub["collision"], sub["count"]
            ):
                slot_dict[bc] += int(cnt)
                if src == "library" and has_lib_map:
                    is_sf = bc in softfilter_coll_bcs
                    eff_coll = (bc in unresolved_coll_bcs) or (
                        cfg.filters.drop_softfilter_collisions and is_sf
                    )
                else:
                    if bc in std_name_by_bc:
                        raw_var = std_name_by_bc[bc]
                    is_sf = False
                    eff_coll = bool(coll)

                if bc not in bc_meta:
                    bc_meta[bc] = (src, raw_var, eff_coll, is_sf)
                else:
                    p_src, p_var, p_coll, p_sf = bc_meta[bc]
                    if p_var != raw_var:
                        bc_meta[bc] = (p_src, p_var, True, p_sf or is_sf)
                    elif eff_coll and not p_coll:
                        bc_meta[bc] = (p_src, p_var, True, p_sf or is_sf)
                    elif is_sf and not p_sf:
                        bc_meta[bc] = (p_src, p_var, p_coll, True)

    all_bcs = sorted(bc_meta.keys())
    if not all_bcs:
        raise ValueError(f"No mapped barcodes found for cell ({library}, {assay})")

    # Canonicalize unique (source, raw_variant) pairs once via lookup cache
    offset, min_pos = cfg.position_offset_for(library, assay)
    id_cache: dict[tuple[str, str], Any] = {}
    records: list[dict[str, Any]] = []
    for bc in all_bcs:
        src, raw_var, coll, is_sf = bc_meta[bc]
        ckey = (src, raw_var)
        cv = id_cache.get(ckey)
        if cv is None:
            cv = canonicalize_variant(
                raw_var, source=src, offset=offset, min_pos=min_pos, mode=cfg.identity_mode
            )
            id_cache[ckey] = cv
        rec: dict[str, Any] = {
            "barcode": bc,
            "raw_variant": raw_var,
            "source": src,
            "collision": coll,
            "softfilter_collision": is_sf,
            "variant": cv.variant,
            "hgvs_p": cv.hgvs_p,
            "mutation_type": cv.mutation_type,
            "variant_category": cv.variant_category,
            "wt_aa": cv.wt_aa,
            "mut_aa": cv.mut_aa,
            "position": cv.position,
        }
        for rep in rep_ids:
            for ch in channels:
                rec[f"raw_{ch}_{rep}"] = slot_counts[(rep, ch)].get(bc, 0)
        records.append(rec)

    bc_df = pd.DataFrame(records)
    return bc_df, rep_ids, channels, sample_qcs, dropped_incomplete, excluded_reps


def _canonicalize_lut_variants(
    registry: BarcodeRegistry,
    library: str,
    assay: str,
    cfg: PipelineConfig,
) -> pd.DataFrame | None:
    """Build unique canonicalized variants table for a library's BC LUT (for recovery QC)."""
    if library not in registry.library_maps:
        return None
    df = registry.library_maps[library]
    offset, min_pos = cfg.position_offset_for(library, assay)
    rows = []
    seen_vars: set[str] = set()
    for raw_var in df["raw_variant"].unique():
        cv = canonicalize_variant(
            raw_var, source="library", offset=offset, min_pos=min_pos, mode=cfg.identity_mode
        )
        if cv.variant in seen_vars:
            continue
        seen_vars.add(cv.variant)
        rows.append(
            {
                "variant": cv.variant,
                "variant_category": cv.variant_category,
                "position": cv.position,
            }
        )
    return pd.DataFrame(rows)


def score_cell(
    library: str,
    assay: str,
    condition: str,
    entries: list[SampleEntry],
    registry: BarcodeRegistry,
    cfg: PipelineConfig,
    cache_dir: Path,
    scores_root: Path,
    *,
    map_path: Path | None = None,
    library_build_qc: Path | None = None,
    skip_qc: bool = False,
    log_fn=print,
) -> dict[str, Any]:
    """Score one (library, assay, condition) cell from cached Stage 1 barcode counts."""
    t0 = time.perf_counter()
    cell_name = sanitize_key(f"{library}__{assay}__{condition}")
    out_dir = scores_root / cell_name
    out_dir.mkdir(parents=True, exist_ok=True)

    assay_cfg = cfg.get_assay_config(assay)
    bc_df, rep_ids, channels, sample_qcs, dropped_incomplete, excluded_reps = _assemble_cell_barcode_table(
        library, assay, condition, cell_name, entries, registry, cfg, cache_dir, log_fn=log_fn
    )

    # 1. Core scoring (pluggable Scorer)
    scorer = get_scorer(assay_cfg.scorer)
    score_res = scorer.score(bc_df, assay_cfg, cfg.filters, rep_ids)
    vdf = score_res.variant_df
    bdf = score_res.barcode_df
    channels = score_res.channels

    any_gain_corrected = False
    gain_log: dict[str, Any] = {"applied": False}
    gain_maps: dict[int, Any] = {}
    std_meta: dict[str, Any] = {"applied": False}
    cls_meta: dict[str, Any] = {"applied": False}
    std_cls_meta: dict[str, Any] = {"applied": False}
    ev_meta: dict[str, Any] = {"applied": False}
    assigned_std = registry.assigned_standards_for(assay)

    eff_err_model_name = cfg.error.model
    if eff_err_model_name == "auto":
        eff_err_model_name = "enrich2_rml" if score_res.se_col_prefix else "replicate_t"

    if score_res.has_scores:
        # 2. Optional replicate gain correction (positive ratio scale only; guarded by scorer)
        vdf, gain_log, gain_maps = apply_gain_correction(
            vdf,
            rep_ids,
            cfg.calibration,
            min_mean_barcodes=cfg.filters.min_mean_barcodes,
            supports_gain_correction=score_res.supports_gain_correction,
        )
        any_gain_corrected = any(fn is not None for fn in gain_maps.values())

        # 3. Primary score track + CI (pluggable ErrorModel)
        err_model = get_error_model(eff_err_model_name)
        score_cols = [f"score_{r}" for r in rep_ids]
        se_cols = (
            [f"{score_res.se_col_prefix}_{r}" for r in rep_ids]
            if score_res.se_col_prefix
            else None
        )
        score_err = err_model.compute(
            vdf,
            score_cols,
            prefix="score",
            alpha=cfg.error.alpha,
            barcode_df=bdf,
            barcode_score_cols=score_cols,
            se_cols=se_cols,
        )
        vdf = pd.concat([vdf, score_err], axis=1)

        # 4. Universal Standardized score track + CI (works for LABEL-seq, sortseq/VAMP-seq, etc.)
        skip_std = cfg.should_skip_standard_curve(library, assay)
        default_std_fit = "through_origin" if score_res.supports_gain_correction else "linear"
        vdf, std_meta = apply_standard_curve(
            vdf,
            rep_ids,
            assigned_std,
            cfg.calibration,
            skip=skip_std,
            default_fit=default_std_fit,
        )
        std_cols = [f"std_score_{r}" for r in rep_ids]
        std_err = err_model.compute(
            vdf,
            std_cols,
            prefix="std_score",
            alpha=cfg.error.alpha,
            barcode_df=bdf,
        )
        vdf = pd.concat([vdf, std_err], axis=1)

    # 5. Auditable filtering: barcode cutoff, C-term truncation, construct junction, unknown
    exclude_trunc = (
        assay_cfg.exclude_truncating
        or (
            cfg.is_cterm_tagged(library)
            and assay.lower()
            in ("labelseq_abundance", "labelseq_interaction", "abundance", "interaction")
        )
    )
    prot_len = cfg.protein_lengths.get(library)
    eff_min_reps = (
        min(max(int(cfg.filters.min_reps), 0), len(rep_ids))
        if score_res.has_scores
        else 0
    )
    kept_df, excluded_df = split_unscorable_variants(
        vdf,
        min_mean_barcodes=cfg.filters.min_mean_barcodes,
        min_reps=eff_min_reps,
        exempt_standards=cfg.filters.exempt_standards_from_bc_cutoff,
        exclude_truncating=exclude_trunc,
        protein_length=prot_len,
    )

    kept_df = kept_df.copy()
    if score_res.has_scores:
        # 6. Synonymous-based classification (on both primary score and standardized score if fitted)
        kept_df["classification"], cls_meta = classify_variants(
            kept_df, "score_mean", cfg.calibration
        )
        if std_meta.get("applied"):
            kept_df["std_classification"], std_cls_meta = classify_variants(
                kept_df, "std_score_mean", cfg.calibration
            )
        else:
            kept_df["std_classification"] = pd.NA
            std_cls_meta = {"applied": False}

        # 7. Optional empty-vector / negative-control bootstrap threshold
        ev_meta = compute_ev_threshold(bdf, rep_ids, gain_maps, cfg.calibration)

    # Attach cell identity columns and enforce clean deterministic column ordering
    for target_df in (kept_df, excluded_df):
        target_df.insert(0, "condition", condition)
        target_df.insert(0, "assay", assay)
        target_df.insert(0, "library", library)

    id_cols = [
        "library", "assay", "condition", "variant", "hgvs_p", "mutation_type",
        "variant_category", "wt_aa", "mut_aa", "position",
    ]
    support_cols = (
        ["total_barcodes", "mean_quant_barcodes"]
        + [f"quant_barcodes_rep_{r}" for r in rep_ids]
        + ["variant_frequency"]
    )
    count_freq_cols = [
        col
        for ch in channels
        for r in rep_ids
        for col in (f"count_{ch}_{r}",)
    ] + [
        col
        for ch in channels
        for r in rep_ids
        for col in (f"freq_{ch}_{r}",)
    ]
    raw_metric_cols = (
        [f"ratio_{r}" for r in rep_ids]
        + ["ratio_mean"]
        + [f"weighted_bin_{r}" for r in rep_ids]
        + ["weighted_bin_mean"]
    )
    raw_score_cols = [f"raw_score_{r}" for r in rep_ids] if any_gain_corrected else []
    score_track_cols = (
        [f"score_{r}" for r in rep_ids]
        + [f"se_{r}" for r in rep_ids]
        + [f"intercept_{r}" for r in rep_ids]
        + [
            "score_mean", "score_sd", "score_se",
            "score_ci_low", "score_ci_high", "score_n_reps", "score_rml_eps",
        ]
    )
    std_track_cols = (
        [f"std_score_{r}" for r in rep_ids]
        + ["std_score_mean", "std_score_sd", "std_score_se", "std_score_ci_low", "std_score_ci_high", "std_score_n_reps"]
    )
    cls_cols = ["classification", "std_classification"]

    ordered_cols = [
        c
        for c in (
            id_cols + support_cols + count_freq_cols + raw_metric_cols + raw_score_cols
            + score_track_cols + std_track_cols + cls_cols
        )
        if c in kept_df.columns
    ]
    kept_df = kept_df[ordered_cols].sort_values(
        ["position", "variant"], na_position="last"
    ).reset_index(drop=True)
    if "position" in kept_df.columns:
        kept_df["position"] = pd.to_numeric(kept_df["position"], errors="coerce").astype("Int64")
    if "position" in excluded_df.columns:
        excluded_df["position"] = pd.to_numeric(excluded_df["position"], errors="coerce").astype("Int64")

    # Write outputs
    kept_df.to_csv(out_dir / "variant_scores.tsv", sep="\t", index=False)

    if len(excluded_df):
        excl_cols = [c for c in ordered_cols if c in excluded_df.columns] + ["exclusion_reason"]
        excluded_df[excl_cols].to_csv(out_dir / "excluded_variants.tsv", sep="\t", index=False)

    # Mark which barcodes belong to scored variants and write full barcode audit table
    scored_set = set(kept_df["variant"])
    excl_reason_map = (
        dict(zip(excluded_df["variant"], excluded_df["exclusion_reason"]))
        if len(excluded_df)
        else {}
    )
    bdf_out = bdf.copy()
    bdf_out.insert(0, "condition", condition)
    bdf_out.insert(0, "assay", assay)
    bdf_out.insert(0, "library", library)
    bdf_out["variant_in_score_table"] = bdf_out["variant"].isin(scored_set)
    bdf_out["variant_exclusion_reason"] = (
        bdf_out["variant"].map(excl_reason_map).astype("object").fillna("")
    )
    with igzip.open(out_dir / "barcode_scores.tsv.gz", "wt", encoding="utf-8", compresslevel=3) as fh:
        bdf_out.to_csv(fh, sep="\t", index=False)

    elapsed = time.perf_counter() - t0
    excluded_rep_reasons = {
        str(r): (
            cfg.excluded_replicate_reason_for(library, assay, condition, cell_name, rep=r)
            or "Excluded via config.yaml exclude_replicates"
        )
        for r in excluded_reps
    }
    cell_meta = {
        "library": library,
        "assay": assay,
        "condition": condition,
        "rep_ids": rep_ids,
        "excluded_replicates": excluded_reps,
        "excluded_replicate_reasons": excluded_rep_reasons,
        "dropped_incomplete_replicates": dropped_incomplete,
        "channels": channels,
        "min_count": cfg.filters.min_count,
        "min_mean_barcodes": cfg.filters.min_mean_barcodes,
        "min_reps": eff_min_reps,
        "score_scale": score_res.score_scale,
        "normalization": (
            score_res.metadata.get("normalize_to")
            or score_res.metadata.get("logr_method_requested")
            or "none"
        ),
        "scorer_metadata": score_res.metadata,
        "error_model": eff_err_model_name,
        "ci_alpha": cfg.error.alpha,
        "gain_correction": gain_log,
        "any_gain_corrected": any_gain_corrected,
        "standard_curve": std_meta,
        "classification": cls_meta,
        "std_classification": std_cls_meta,
        "ev_threshold": ev_meta,
        "elapsed_sec": round(elapsed, 2),
    }

    lut_variants_df = _canonicalize_lut_variants(registry, library, assay, cfg)

    summary = generate_cell_qc(
        out_dir / "qc",
        cell_name=cell_name,
        library=library,
        variant_df=kept_df,
        excluded_df=excluded_df,
        barcode_df=bdf_out,
        sample_qcs=sample_qcs,
        rep_ids=rep_ids,
        channels=channels,
        cell_summary=cell_meta,
        assigned_standards=assigned_std,
        lut_variants_df=lut_variants_df,
        map_path=map_path,
        protein_length=prot_len,
        library_build_qc=library_build_qc,
        skip_plots=skip_qc,
    )
    log_fn(
        f"  [scored] {cell_name}: {len(kept_df):,} variants scored "
        f"({len(excluded_df):,} excluded, std_curve={'yes' if std_meta.get('applied') else 'no'}) "
        f"in {elapsed:.2f}s"
    )
    return summary


def run_scoring(
    samples: list[SampleEntry],
    registry: BarcodeRegistry,
    cfg: PipelineConfig,
    workspace: Path,
    *,
    map_paths_by_lib: dict[str, Path] | None = None,
    standards_path: Path | None = None,
    manifest_path: Path | None = None,
    config_path: Path | None = None,
    cache_dir: Path | None = None,
    library_build_qc: Path | None = None,
    catalog_root: Path | None = None,
    skip_qc: bool = False,
    log_fn=print,
) -> list[dict[str, Any]]:
    """Run Stage 2 scoring for every (library, assay, condition) cell in the manifest."""
    eff_cache = cache_dir if cache_dir is not None else (workspace / "counts")
    scores_root = workspace / "scores"
    cells = _expand_cells(samples, registry)
    summaries: list[dict[str, Any]] = []
    for (lib, assay, cond), entries in sorted(cells.items()):
        summaries.append(
            score_cell(
                lib,
                assay,
                cond,
                entries,
                registry,
                cfg,
                eff_cache,
                scores_root,
                map_path=(map_paths_by_lib or {}).get(lib),
                library_build_qc=library_build_qc,
                skip_qc=skip_qc,
                log_fn=log_fn,
            )
        )
    prov_path = write_provenance(
        workspace,
        samples=samples,
        registry=registry,
        map_paths_by_lib=map_paths_by_lib or {},
        standards_path=standards_path,
        cfg=cfg,
        cell_summaries=summaries,
        manifest_path=manifest_path,
        config_path=config_path,
    )
    log_fn(f"  [provenance] wrote {prov_path}")
    if catalog_root is not None:
        try:
            cat = build_catalog(catalog_root)
            log_fn(
                f"  [catalog] updated {cat['tsv_path']} "
                f"({cat['n_experiments']} experiment(s), {cat['n_cells']} cell(s))"
            )
        except PermissionError as exc:
            log_fn(f"  [WARNING] could not update catalog at {catalog_root}: {exc}")
    return summaries


def run_pipeline(
    samples: list[SampleEntry],
    registry: BarcodeRegistry,
    map_specs: list[tuple[str | None, Path]],
    standards_path: Path | None,
    cfg: PipelineConfig,
    workspace: Path,
    *,
    cpus: int = 1,
    cache_dir: Path | None = None,
    library_build_qc: Path | None = None,
    manifest_path: Path | None = None,
    config_path: Path | None = None,
    catalog_root: Path | None = None,
    force_count: bool = False,
    max_reads: int | None = None,
    skip_qc: bool = False,
    log_fn=print,
) -> dict[str, Any]:
    """Execute Stage 1 (cached counting) + Stage 2 (scoring & QC) end-to-end."""
    t0 = time.perf_counter()
    workspace.mkdir(parents=True, exist_ok=True)
    eff_cache = cache_dir if cache_dir is not None else (workspace / "counts")
    map_paths_by_lib = {
        lib: p for lib, (_, p) in zip(registry.library_names, map_specs)
    }
    log_fn(f"=== seqtoscore: {len(samples)} FASTQ entries -> {workspace} ===")
    count_qcs = count_all_samples(
        samples,
        registry,
        map_specs,
        standards_path,
        cfg.extract,
        eff_cache,
        cpus=cpus,
        force=force_count,
        max_reads=max_reads,
        log_fn=log_fn,
    )
    cell_summaries = run_scoring(
        samples,
        registry,
        cfg,
        workspace,
        map_paths_by_lib=map_paths_by_lib,
        standards_path=standards_path,
        manifest_path=manifest_path,
        config_path=config_path,
        cache_dir=eff_cache,
        library_build_qc=library_build_qc,
        catalog_root=catalog_root,
        skip_qc=skip_qc,
        log_fn=log_fn,
    )
    total_sec = round(time.perf_counter() - t0, 2)
    log_fn(f"=== Done ({len(cell_summaries)} cell(s)) in {total_sec:.1f}s ===")
    return {
        "workspace": str(workspace),
        "n_samples": len(samples),
        "n_cells": len(cell_summaries),
        "elapsed_sec": total_sec,
        "counts": count_qcs,
        "cells": cell_summaries,
    }
