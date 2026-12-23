"""QC summaries, diagnostic plots (lazy matplotlib), BC LUT QC bundling, and qc_report.html."""

from __future__ import annotations

import base64
import html
import io
import json
import shutil
from itertools import combinations
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from scipy import stats


def _fig_to_b64(fig) -> str:
    buf = io.BytesIO()
    fig.savefig(buf, format="png", dpi=130, bbox_inches="tight")
    buf.seek(0)
    return base64.b64encode(buf.read()).decode("ascii")


def compute_replicate_correlations(
    variant_df: pd.DataFrame,
    rep_ids: list[int],
    col_prefix: str = "score",
) -> dict[str, dict[str, float | int | None]]:
    """Compute pairwise Pearson r and Spearman rho across replicates."""
    out: dict[str, dict[str, float | int | None]] = {}
    for r1, r2 in combinations(rep_ids, 2):
        c1, c2 = f"{col_prefix}_{r1}", f"{col_prefix}_{r2}"
        if c1 not in variant_df.columns or c2 not in variant_df.columns:
            continue
        sub = variant_df[[c1, c2]].apply(pd.to_numeric, errors="coerce").dropna()
        n = len(sub)
        if n >= 3:
            x = sub[c1].to_numpy(dtype=float)
            y = sub[c2].to_numpy(dtype=float)
            pr = float(stats.pearsonr(x, y).statistic) if (np.std(x) > 0 and np.std(y) > 0) else None
            sr = float(stats.spearmanr(x, y).statistic) if (np.std(x) > 0 and np.std(y) > 0) else None
        else:
            pr, sr = None, None
        out[f"rep{r1}_vs_rep{r2}"] = {"n": int(n), "pearson_r": pr, "spearman_rho": sr}
    return out


def compute_variant_recovery(
    variant_df: pd.DataFrame,
    lut_variants_df: pd.DataFrame | None,
    *,
    protein_length: int | None = None,
) -> dict[str, Any]:
    """Compute both recovery metrics:
      (a) Assay recovery of the BC LUT: scored variants / variants present in BC LUT (overall & by class)
      (b) Theoretical protein completeness: scored single missense / (L * 19)
    """
    non_ctrl_scored = variant_df[~variant_df["variant_category"].isin(["standard", "negative_control"])]
    scored_by_cat = non_ctrl_scored["variant_category"].value_counts().to_dict()

    rec: dict[str, Any] = {
        "scored_library_variants": int(len(non_ctrl_scored)),
        "lut_recovery": {},
        "theoretical_missense": {},
    }

    if lut_variants_df is not None and len(lut_variants_df):
        lut_lib = lut_variants_df[
            ~lut_variants_df["variant_category"].isin(["standard", "negative_control", "unknown"])
        ]
        lut_by_cat = lut_lib["variant_category"].value_counts().to_dict()
        n_lut_tot = int(len(lut_lib))
        rec["lut_total_variants"] = n_lut_tot
        rec["lut_overall_fraction"] = (
            round(len(non_ctrl_scored) / n_lut_tot, 4) if n_lut_tot > 0 else None
        )
        for cat in ["missense", "synonymous", "nonsense", "3nt deletion", "frameshift", "other", "WT"]:
            n_lut = int(lut_by_cat.get(cat, 0))
            n_sc = int(scored_by_cat.get(cat, 0))
            if n_lut > 0 or n_sc > 0:
                rec["lut_recovery"][cat] = {
                    "scored": n_sc,
                    "in_lut": n_lut,
                    "fraction": round(n_sc / n_lut, 4) if n_lut > 0 else None,
                }

    # Theoretical single-AA missense completeness: scored missense / (L * 19)
    inferred = False
    eff_len = protein_length
    min_pos_obs: int | None = None
    max_pos_obs: int | None = None
    pos_sources = [non_ctrl_scored]
    if lut_variants_df is not None and len(lut_variants_df):
        pos_sources.append(lut_variants_df)
    mins: list[int] = []
    maxs: list[int] = []
    for src_df in pos_sources:
        if "position" in src_df.columns and "variant_category" in src_df.columns:
            sub = src_df[src_df["variant_category"].isin(["missense", "synonymous", "nonsense"])]
            p = pd.to_numeric(sub["position"], errors="coerce").dropna()
            if len(p):
                mins.append(int(p.min()))
                maxs.append(int(p.max()))
    if maxs:
        min_pos_obs = min(mins)
        max_pos_obs = max(maxs)
    if eff_len is None and maxs and min_pos_obs is not None and max_pos_obs is not None:
        # For tiled sub-libraries starting well past residue 1 (e.g. RET_SB2 335..664, F8_MAVE2 1052..1255),
        # compute theoretical missense denominator across the assayed tile span rather than 1..max_pos.
        if min_pos_obs > 15 and max_pos_obs >= min_pos_obs:
            eff_len = max_pos_obs - min_pos_obs + 1
        else:
            eff_len = max_pos_obs
        inferred = True

    if eff_len is not None and eff_len > 0:
        n_miss = int(scored_by_cat.get("missense", 0))
        possible = int(eff_len * 19)
        miss_pos_covered = int(
            pd.to_numeric(
                non_ctrl_scored.loc[non_ctrl_scored["variant_category"] == "missense", "position"],
                errors="coerce",
            )
            .dropna()
            .nunique()
        )
        length_src = "configured"
        if inferred:
            length_src = (
                "inferred_tile_span"
                if (min_pos_obs is not None and min_pos_obs > 15)
                else "inferred_from_lut_max_pos"
            )
        rec["theoretical_missense"] = {
            "protein_length": int(eff_len),
            "assayed_min_pos": min_pos_obs,
            "assayed_max_pos": max_pos_obs,
            "length_source": length_src,
            "scored_missense": n_miss,
            "possible_missense_19xL": possible,
            "fraction_of_theoretical": round(n_miss / possible, 4),
            "positions_with_scored_missense": miss_pos_covered,
            "fraction_positions_covered": round(miss_pos_covered / eff_len, 4),
        }

    return rec


def _missense_coverage_series(
    variant_df: pd.DataFrame,
    theo: dict[str, Any],
) -> tuple[np.ndarray, np.ndarray, int, int]:
    """Return (xs, coverage_fraction, start_pos, end_pos) across the assayed residue window."""
    prot_l = max(1, int(theo["protein_length"]))
    if "variant_category" in variant_df.columns and "position" in variant_df.columns:
        miss = variant_df[variant_df["variant_category"] == "missense"]
        pos_cnt = (
            pd.to_numeric(miss["position"], errors="coerce")
            .dropna()
            .astype(int)
            .value_counts()
        )
    else:
        pos_cnt = pd.Series(dtype=int)

    min_obs = theo.get("assayed_min_pos")
    max_obs = theo.get("assayed_max_pos")
    if (
        theo.get("length_source") == "inferred_tile_span"
        and min_obs is not None
        and max_obs is not None
        and int(max_obs) >= int(min_obs)
    ):
        start_pos = int(min_obs)
        end_pos = int(max_obs)
    elif len(pos_cnt) and int(pos_cnt.index.min()) > 15 and int(pos_cnt.index.max()) > prot_l:
        start_pos = int(pos_cnt.index.min())
        end_pos = max(int(pos_cnt.index.max()), start_pos + prot_l - 1)
    else:
        start_pos = 1
        end_pos = prot_l

    xs = np.arange(start_pos, end_pos + 1, dtype=int)
    cov = np.array([pos_cnt.get(int(p), 0) / 19.0 for p in xs], dtype=float)
    return xs, cov, start_pos, end_pos


def bundle_upstream_qc(
    qc_dir: Path,
    *,
    library: str,
    map_path: Path | None = None,
    library_build_qc: Path | None = None,
) -> dict[str, Any]:
    """Copy sibling subassembly_lite BC LUT QC report (and optional future library build QC)."""
    bundled: dict[str, Any] = {"bc_lut_qc": None, "library_build_qc": None}

    if map_path is not None:
        # subassembly_lite writes qc/qc_report.html and qc/summary.json beside the map CSV
        src_qc_dir = map_path.parent / "qc"
        src_html = src_qc_dir / "qc_report.html"
        src_json = src_qc_dir / "summary.json"
        if src_html.exists() or src_json.exists():
            dst_dir = qc_dir / "bc_lut_qc"
            dst_dir.mkdir(parents=True, exist_ok=True)
            info: dict[str, Any] = {"source_dir": str(src_qc_dir)}
            if src_html.exists():
                dst_html = dst_dir / f"{library}_bc_lut_qc_report.html"
                shutil.copy2(src_html, dst_html)
                info["report_relpath"] = f"bc_lut_qc/{dst_html.name}"
            if src_json.exists():
                dst_json = dst_dir / f"{library}_bc_lut_summary.json"
                shutil.copy2(src_json, dst_json)
                info["summary_relpath"] = f"bc_lut_qc/{dst_json.name}"
                try:
                    info["summary"] = json.loads(src_json.read_text(encoding="utf-8"))
                except Exception:
                    pass
            bundled["bc_lut_qc"] = info

    if library_build_qc is not None and library_build_qc.exists():
        dst_dir = qc_dir / "library_build_qc"
        dst_dir.mkdir(parents=True, exist_ok=True)
        if library_build_qc.is_dir():
            dst_sub = dst_dir / library_build_qc.name
            if dst_sub.exists():
                shutil.rmtree(dst_sub)
            shutil.copytree(library_build_qc, dst_sub)
            bundled["library_build_qc"] = {"source": str(library_build_qc), "relpath": f"library_build_qc/{library_build_qc.name}"}
        else:
            dst_file = dst_dir / library_build_qc.name
            shutil.copy2(library_build_qc, dst_file)
            bundled["library_build_qc"] = {"source": str(library_build_qc), "relpath": f"library_build_qc/{dst_file.name}"}

    return bundled


def detect_outlier_replicates(
    rep_corrs: dict[str, dict[str, Any]],
    rep_ids: list[int],
    *,
    r_threshold: float = 0.45,
    r_margin: float = 0.20,
) -> list[int]:
    """Flag severely degraded replicate(s) when >=3 replicates are present.

    A replicate k is flagged if its mean pairwise Pearson r with all other replicates is
    < r_threshold AND at least r_margin lower than the mean pairwise r among the remaining replicates.
    """
    if len(rep_ids) < 3 or not rep_corrs:
        return []
    pair_r: dict[tuple[int, int], float] = {}
    for pair_key, stats_d in rep_corrs.items():
        if not isinstance(stats_d, dict):
            continue
        r_val = stats_d.get("pearson_r")
        if r_val is None or not np.isfinite(float(r_val)):
            continue
        parts = pair_key.replace("rep", "").split("_vs_")
        if len(parts) == 2 and parts[0].isdigit() and parts[1].isdigit():
            a, b = int(parts[0]), int(parts[1])
            pair_r[(a, b)] = float(r_val)
            pair_r[(b, a)] = float(r_val)

    flagged: list[int] = []
    for rep in rep_ids:
        with_r = [pair_r[(rep, o)] for o in rep_ids if o != rep and (rep, o) in pair_r]
        others = [o for o in rep_ids if o != rep]
        without_r = [
            pair_r[(others[i], others[j])]
            for i in range(len(others))
            for j in range(i + 1, len(others))
            if (others[i], others[j]) in pair_r
        ]
        if with_r and without_r:
            m_with = float(np.mean(with_r))
            m_without = float(np.mean(without_r))
            if m_with < r_threshold and (m_without - m_with) >= r_margin:
                flagged.append(rep)
    return sorted(flagged)


def generate_cell_qc(
    qc_dir: Path,
    *,
    cell_name: str,
    library: str,
    variant_df: pd.DataFrame,
    excluded_df: pd.DataFrame,
    barcode_df: pd.DataFrame,
    sample_qcs: list[dict[str, Any]],
    rep_ids: list[int],
    channels: list[str],
    cell_summary: dict[str, Any],
    assigned_standards: dict[str, float] | None = None,
    lut_variants_df: pd.DataFrame | None = None,
    map_path: Path | None = None,
    protein_length: int | None = None,
    library_build_qc: Path | None = None,
    skip_plots: bool = False,
) -> dict[str, Any]:
    """Write qc/summary.json, copy upstream BC LUT QC, and render self-contained qc_report.html."""
    qc_dir.mkdir(parents=True, exist_ok=True)

    rep_corrs = compute_replicate_correlations(variant_df, rep_ids, "score")
    flagged_outlier_reps = detect_outlier_replicates(rep_corrs, rep_ids)
    recovery = compute_variant_recovery(variant_df, lut_variants_df, protein_length=protein_length)
    upstream = bundle_upstream_qc(
        qc_dir, library=library, map_path=map_path, library_build_qc=library_build_qc
    )

    cat_counts = (
        variant_df["variant_category"].value_counts().to_dict()
        if len(variant_df) and "variant_category" in variant_df.columns
        else {}
    )
    excl_counts = (
        excluded_df["exclusion_reason"].value_counts().to_dict()
        if len(excluded_df) and "exclusion_reason" in excluded_df.columns
        else {}
    )

    # Depth summary statistics per BC and per variant
    depth_stats: dict[str, Any] = {"per_barcode": {}, "per_variant": {}}
    for ch in channels:
        bc_cols = [f"raw_{ch}_{r}" for r in rep_ids if f"raw_{ch}_{r}" in barcode_df.columns]
        if bc_cols and len(barcode_df):
            vals = barcode_df[bc_cols].apply(pd.to_numeric, errors="coerce").to_numpy(dtype=float).ravel()
            vals = vals[np.isfinite(vals) & (vals > 0)]
            if len(vals):
                depth_stats["per_barcode"][ch] = {
                    "median": float(np.median(vals)),
                    "p25": float(np.percentile(vals, 25)),
                    "p75": float(np.percentile(vals, 75)),
                }
        var_cols = [f"count_{ch}_{r}" for r in rep_ids if f"count_{ch}_{r}" in variant_df.columns]
        if var_cols and len(variant_df):
            vals = variant_df[var_cols].apply(pd.to_numeric, errors="coerce").to_numpy(dtype=float).ravel()
            vals = vals[np.isfinite(vals) & (vals > 0)]
            if len(vals):
                depth_stats["per_variant"][ch] = {
                    "median": float(np.median(vals)),
                    "p25": float(np.percentile(vals, 25)),
                    "p75": float(np.percentile(vals, 75)),
                }

    summary = {
        "cell": cell_name,
        "n_variants_scored": int(len(variant_df)),
        "n_variants_excluded": int(len(excluded_df)),
        "n_barcodes_total": int(len(barcode_df)),
        "variant_categories": {str(k): int(v) for k, v in cat_counts.items()},
        "exclusion_reasons": {str(k): int(v) for k, v in excl_counts.items()},
        "variant_recovery": recovery,
        "depth_stats": depth_stats,
        "replicate_correlations": rep_corrs,
        "flagged_outlier_replicates": flagged_outlier_reps,
        "upstream_qc": upstream,
        "samples": sample_qcs,
        **cell_summary,
    }
    (qc_dir / "summary.json").write_text(json.dumps(summary, indent=2, default=str), encoding="utf-8")

    if skip_plots:
        return summary

    # Lazy matplotlib import keeps CLI startup and --skip-qc instant
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    plots: list[tuple[str, str]] = []

    # 1. Sample read & mapping funnel
    if sample_qcs:
        fig, ax = plt.subplots(figsize=(max(6.5, 0.75 * len(sample_qcs) + 2.5), 3.8))
        labels = [s["sample_id"] for s in sample_qcs]
        x = np.arange(len(labels))
        mapped = np.array([s.get("mapped_reads", 0) for s in sample_qcs], dtype=float) / 1e6
        unmapped = np.array([s.get("unmapped_reads", 0) for s in sample_qcs], dtype=float) / 1e6
        failed = (
            np.array(
                [
                    max(0, s.get("total_reads", 0) - s.get("passed_extract_reads", 0))
                    for s in sample_qcs
                ],
                dtype=float,
            )
            / 1e6
        )
        ax.bar(x, mapped, label="Mapped to BC map", color="#2b6cb0")
        ax.bar(x, unmapped, bottom=mapped, label="Unmapped (QC-pass)", color="#ed8936")
        ax.bar(x, failed, bottom=mapped + unmapped, label="Failed extract/Q", color="#cbd5e0")
        ax.set_xticks(x)
        ax.set_xticklabels(labels, rotation=35, ha="right", fontsize=8)
        ax.set_ylabel("Reads (millions)")
        ax.set_title("Per-FASTQ Read & Barcode Mapping Breakdown")
        ax.legend(frameon=False, fontsize=8)
        fig.tight_layout()
        plots.append(("Read & Barcode Mapping Breakdown", _fig_to_b64(fig)))
        plt.close(fig)

    # 2. Sequencing depth per barcode AND per variant
    if len(barcode_df) and channels and rep_ids:
        fig, axes = plt.subplots(2, len(channels), figsize=(5.0 * len(channels), 6.2), squeeze=False)
        min_c = cell_summary.get("min_count", 10)
        all_vars_df = pd.concat([variant_df, excluded_df], ignore_index=True) if len(excluded_df) else variant_df
        for ci, ch in enumerate(channels):
            # Row 0: per-barcode depth
            ax_bc = axes[0, ci]
            for rep in rep_ids:
                col = f"raw_{ch}_{rep}"
                if col not in barcode_df.columns:
                    continue
                vals = pd.to_numeric(barcode_df[col], errors="coerce").dropna()
                vals = vals[vals > 0]
                if len(vals):
                    ax_bc.hist(
                        np.log10(vals.to_numpy(dtype=float)),
                        bins=40,
                        alpha=0.45,
                        label=f"rep {rep} (med={vals.median():.0f})",
                    )
            if min_c and min_c > 0:
                ax_bc.axvline(np.log10(min_c), color="#e53e3e", ls="--", lw=1.2, label=f"min_count={min_c}")
            ax_bc.set_xlabel("log10(reads per barcode)")
            ax_bc.set_ylabel("Barcodes")
            ax_bc.set_title(f"Depth per Barcode — {ch}")
            ax_bc.legend(frameon=False, fontsize=8)

            # Row 1: per-variant summed depth
            ax_var = axes[1, ci]
            for rep in rep_ids:
                col = f"count_{ch}_{rep}"
                if col not in all_vars_df.columns:
                    continue
                vals = pd.to_numeric(all_vars_df[col], errors="coerce").dropna()
                vals = vals[vals > 0]
                if len(vals):
                    ax_var.hist(
                        np.log10(vals.to_numpy(dtype=float)),
                        bins=40,
                        alpha=0.45,
                        label=f"rep {rep} (med={vals.median():.0f})",
                    )
            ax_var.set_xlabel("log10(reads per variant)")
            ax_var.set_ylabel("Variants")
            ax_var.set_title(f"Depth per Variant — {ch}")
            ax_var.legend(frameon=False, fontsize=8)
        fig.tight_layout()
        plots.append(("Sequencing Depth per Barcode and per Variant", _fig_to_b64(fig)))
        plt.close(fig)

    # 3. Barcodes per variant (total observed vs. mean quantified)
    all_vars_df = pd.concat([variant_df, excluded_df], ignore_index=True) if len(excluded_df) else variant_df
    if len(all_vars_df) and "total_barcodes" in all_vars_df.columns:
        fig, axes = plt.subplots(1, 2, figsize=(10.5, 3.8))
        tot_bcs = pd.to_numeric(all_vars_df["total_barcodes"], errors="coerce").dropna()
        tot_bcs = tot_bcs[tot_bcs > 0]
        if len(tot_bcs):
            cap = float(np.percentile(tot_bcs, 99))
            axes[0].hist(np.clip(tot_bcs, 0, max(cap, 10)), bins=40, color="#3182ce", alpha=0.75)
            axes[0].set_title(f"Total Barcodes per Variant (med={tot_bcs.median():.1f}, n={len(tot_bcs):,})")
            axes[0].set_xlabel("Observed barcodes (clipped at p99)")
            axes[0].set_ylabel("Variants")

        q_bcs = pd.to_numeric(all_vars_df["mean_quant_barcodes"], errors="coerce").dropna()
        if len(q_bcs):
            cap_q = float(np.percentile(q_bcs, 99))
            axes[1].hist(np.clip(q_bcs, 0, max(cap_q, 10)), bins=40, color="#38a169", alpha=0.75)
            min_bc = cell_summary.get("min_mean_barcodes", 5.0)
            axes[1].axvline(min_bc, color="#e53e3e", ls="--", lw=1.4, label=f"cutoff={min_bc}")
            pct_pass = 100.0 * float((q_bcs >= min_bc).mean())
            axes[1].set_title(f"Mean Quantified BCs per Variant ({pct_pass:.1f}% >= {min_bc})")
            axes[1].set_xlabel("Mean quantified barcodes across replicates (clipped at p99)")
            axes[1].set_ylabel("Variants")
            axes[1].legend(frameon=False, fontsize=8.5)
        fig.tight_layout()
        plots.append(("Barcodes per Variant", _fig_to_b64(fig)))
        plt.close(fig)

    # 4. Fraction of variants recovered (BC LUT recovery by class + per-position missense coverage)
    lut_rec = recovery.get("lut_recovery") or {}
    theo = recovery.get("theoretical_missense") or {}
    if lut_rec or theo:
        n_pan = (1 if lut_rec else 0) + (1 if theo else 0)
        fig, axes = plt.subplots(1, n_pan, figsize=(5.8 * n_pan, 3.8), squeeze=False)
        pi = 0
        if lut_rec:
            ax = axes[0, pi]
            pi += 1
            cats = list(lut_rec.keys())
            fracs = [100.0 * (lut_rec[c]["fraction"] or 0.0) for c in cats]
            bars = ax.bar(np.arange(len(cats)), fracs, color="#2b6cb0", alpha=0.85)
            ax.set_xticks(np.arange(len(cats)))
            ax.set_xticklabels(cats, rotation=25, ha="right", fontsize=8.5)
            ax.set_ylim(0, 112)
            ax.set_ylabel("% of BC LUT recovered")
            ax.set_title("Assay Recovery of BC LUT by Variant Class")
            for b, c in zip(bars, cats):
                ax.text(
                    b.get_x() + b.get_width() / 2,
                    b.get_height() + 2,
                    f"{lut_rec[c]['scored']:,}/{lut_rec[c]['in_lut']:,}",
                    ha="center",
                    va="bottom",
                    fontsize=7.5,
                )
        if theo:
            ax = axes[0, pi]
            prot_l = theo["protein_length"]
            xs, cov, start_pos, end_pos = _missense_coverage_series(variant_df, theo)
            ax.fill_between(xs, 100.0 * cov, color="#38a169", alpha=0.55)
            ax.plot(xs, 100.0 * cov, color="#276749", lw=0.8)
            if end_pos > start_pos:
                ax.set_xlim(start_pos, end_pos)
            ax.set_ylim(0, 105)
            ax.set_xlabel("Residue position")
            ax.set_ylabel("% of 19 missense scored")
            span_txt = f"pos {start_pos}–{end_pos}, L={prot_l}" if start_pos > 1 else f"L={prot_l}"
            ax.set_title(
                f"Theoretical Missense Coverage: {100 * theo['fraction_of_theoretical']:.1f}% "
                f"({theo['scored_missense']:,}/{theo['possible_missense_19xL']:,}, {span_txt})"
            )
        fig.tight_layout()
        plots.append(("Fraction of Variants Recovered", _fig_to_b64(fig)))
        plt.close(fig)

    # 5. Replicate-vs-replicate scatter plots (primary score, or log10 frequency for count_only)
    pairs = list(combinations(rep_ids, 2))
    has_scores = any(f"score_{r}" in variant_df.columns for r in rep_ids)
    if pairs and len(variant_df) and (has_scores or channels):
        fig, axes = plt.subplots(1, len(pairs), figsize=(4.2 * len(pairs), 3.8), squeeze=False)
        any_plotted = False
        for idx, (r1, r2) in enumerate(pairs):
            ax = axes[0, idx]
            if has_scores:
                c1, c2 = f"score_{r1}", f"score_{r2}"
                xlabel, ylabel = f"Score rep {r1}", f"Score rep {r2}"
            else:
                ch0 = channels[0]
                c1, c2 = f"freq_{ch0}_{r1}", f"freq_{ch0}_{r2}"
                xlabel, ylabel = f"log10 freq ({ch0}) rep {r1}", f"log10 freq ({ch0}) rep {r2}"
            if c1 not in variant_df.columns or c2 not in variant_df.columns:
                continue
            sub = variant_df[[c1, c2]].apply(pd.to_numeric, errors="coerce").dropna()
            if not has_scores:
                sub = sub[(sub[c1] > 0) & (sub[c2] > 0)]
            if len(sub):
                any_plotted = True
                x = sub[c1].to_numpy(dtype=float)
                y = sub[c2].to_numpy(dtype=float)
                if not has_scores:
                    x, y = np.log10(x), np.log10(y)
                ax.scatter(x, y, s=6, alpha=0.35, color="#2b6cb0", edgecolors="none")
                lo = float(np.nanpercentile(np.concatenate([x, y]), 0.5))
                hi = float(np.nanpercentile(np.concatenate([x, y]), 99.5))
                if hi > lo:
                    ax.plot([lo, hi], [lo, hi], color="#718096", ls="--", lw=1)
                    ax.set_xlim(lo, hi)
                    ax.set_ylim(lo, hi)
                if has_scores:
                    corr = rep_corrs.get(f"rep{r1}_vs_rep{r2}", {})
                    pr = corr.get("pearson_r")
                    sr = corr.get("spearman_rho")
                elif len(x) >= 3 and np.std(x) > 0 and np.std(y) > 0:
                    pr = float(stats.pearsonr(x, y).statistic)
                    sr = float(stats.spearmanr(x, y).statistic)
                else:
                    pr, sr = None, None
                lbl = f"n={len(sub):,}"
                if pr is not None:
                    lbl += f"\nr={pr:.3f}, ρ={sr:.3f}"
                ax.text(0.05, 0.95, lbl, transform=ax.transAxes, va="top", fontsize=8.5,
                        bbox={"facecolor": "white", "alpha": 0.8, "edgecolor": "none"})
            ax.set_xlabel(xlabel)
            ax.set_ylabel(ylabel)
            ax.set_title(f"Rep {r1} vs Rep {r2}")
        if any_plotted:
            fig.tight_layout()
            title_5 = (
                "Replicate Correlation (Score)"
                if has_scores
                else f"Replicate Correlation (log10 Frequency, {channels[0]})"
            )
            plots.append((title_5, _fig_to_b64(fig)))
        plt.close(fig)

    # 6. Synonymous vs. Missense vs. Nonsense histogram (Primary & Standardized score)
    if len(variant_df) and "score_mean" in variant_df.columns:
        has_std = (
            "std_score_mean" in variant_df.columns
            and variant_df["std_score_mean"].notna().any()
        )
        n_panels = 2 if has_std else 1
        fig, axes = plt.subplots(1, n_panels, figsize=(6.0 * n_panels, 4.0), squeeze=False)
        core_palette = [
            ("synonymous", "#38a169"),
            ("missense", "#3182ce"),
            ("nonsense", "#e53e3e"),
            ("3nt deletion", "#d69e2e"),
        ]
        for p_idx, (col, title) in enumerate(
            [("score_mean", "Primary Score")]
            + ([("std_score_mean", "Standardized Score")] if has_std else [])
        ):
            ax = axes[0, p_idx]
            all_v = variant_df[col].dropna()
            if len(all_v):
                lo_x, hi_x = np.percentile(all_v, [0.5, 99.5])
                bins = np.linspace(lo_x, max(hi_x, lo_x + 0.1), 45)
                for cat, color in core_palette:
                    vals = variant_df.loc[variant_df["variant_category"] == cat, col].dropna()
                    if len(vals) >= 2:
                        ax.hist(
                            vals.to_numpy(dtype=float),
                            bins=bins,
                            density=True,
                            alpha=0.45,
                            color=color,
                            label=f"{cat} (n={len(vals):,}, med={vals.median():.2f})",
                        )
                scorer_name = (cell_summary.get("scorer_metadata") or {}).get("scorer", "")
                wt_ref_val = 0.0 if scorer_name.startswith("enrich2") else 1.0
                ax.axvline(wt_ref_val, color="black", ls=":", lw=1.0, label=f"WT = {wt_ref_val:.1f}")
                cls_info = cell_summary.get("classification", {})
                if p_idx == 0 and cls_info.get("applied"):
                    ax.axvline(cls_info["lower_bound"], color="#2f855a", ls="--", lw=1.0)
                    ax.axvline(cls_info["upper_bound"], color="#2f855a", ls="--", lw=1.0)
                ev_info = cell_summary.get("ev_threshold", {})
                if p_idx == 0 and ev_info.get("applied"):
                    ax.axvline(
                        ev_info["threshold"], color="#c53030", ls="-.", lw=1.2,
                        label=f"EV thr={ev_info['threshold']:.2f}"
                    )
            ax.set_xlabel(title)
            ax.set_ylabel("Density")
            ax.set_title(f"Synonymous vs. Missense vs. Nonsense ({title})")
            ax.legend(frameon=False, fontsize=8)
        fig.tight_layout()
        plots.append(("Synonymous vs. Missense vs. Nonsense Histogram", _fig_to_b64(fig)))
        plt.close(fig)

    # 7. Standard curve fits (when applied)
    std_meta = cell_summary.get("standard_curve", {})
    if std_meta.get("applied") and assigned_standards:
        std_rows = variant_df[variant_df["variant_category"] == "standard"].copy()
        std_rows["assigned"] = pd.to_numeric(std_rows["variant"].map(assigned_standards), errors="coerce")
        fig, ax = plt.subplots(figsize=(5.5, 4.0))
        colors = ["#2b6cb0", "#d69e2e", "#38a169", "#805ad5", "#e53e3e"]
        for i, rep in enumerate(rep_ids):
            r_meta = std_meta.get("replicates", {}).get(str(rep), {})
            if not r_meta.get("fitted"):
                continue
            col = f"score_{rep}"
            sub = std_rows.dropna(subset=["assigned", col])
            c = colors[i % len(colors)]
            ax.scatter(sub["assigned"], sub[col], color=c, s=36, label=f"rep {rep} (m={r_meta['slope']:.3f}, R²={r_meta['r2']:.3f})")
            xs = np.linspace(0, float(sub["assigned"].max()) * 1.05, 50)
            ax.plot(xs, r_meta["slope"] * xs + r_meta.get("intercept", 0.0), color=c, lw=1.3, alpha=0.8)
        ax.set_xlabel("Assigned standard value")
        ax.set_ylabel("Measured primary score")
        ax.set_title("Per-Replicate Standard Curve Calibration")
        ax.legend(frameon=False, fontsize=8)
        fig.tight_layout()
        plots.append(("Standard Curve Calibration", _fig_to_b64(fig)))
        plt.close(fig)

    # Assemble self-contained HTML report
    def _fmt_r(val: float | None) -> str:
        return "—" if val is None else f"{val:.4f}"

    corr_rows = "".join(
        f"<tr><td>{html.escape(k)}</td><td>{v['n']:,}</td>"
        f"<td>{_fmt_r(v['pearson_r'])}</td>"
        f"<td>{_fmt_r(v['spearman_rho'])}</td></tr>"
        for k, v in rep_corrs.items()
    )
    cat_rows = "".join(
        f"<tr><td>{html.escape(str(k))}</td><td>{int(v):,}</td></tr>"
        for k, v in cat_counts.items()
    )

    upstream_links: list[str] = []
    if upstream.get("bc_lut_qc") and upstream["bc_lut_qc"].get("report_relpath"):
        rel = html.escape(upstream["bc_lut_qc"]["report_relpath"])
        upstream_links.append(f"<li><strong>BC LUT QC Report (copied):</strong> <a href='{rel}'>{rel}</a></li>")
    if upstream.get("library_build_qc"):
        rel = html.escape(upstream["library_build_qc"]["relpath"])
        upstream_links.append(f"<li><strong>Library Build QC (copied):</strong> <a href='{rel}'>{rel}</a></li>")
    upstream_html = (
        f"<h2>Upstream QC Reports</h2><ul>{''.join(upstream_links)}</ul>"
        if upstream_links
        else ""
    )

    lut_pct_str = (
        f"{100.0 * recovery['lut_overall_fraction']:.1f}%"
        if recovery.get("lut_overall_fraction") is not None
        else "—"
    )
    theo_pct_str = (
        f"{100.0 * theo['fraction_of_theoretical']:.1f}%"
        if theo.get("fraction_of_theoretical") is not None
        else "—"
    )

    plot_html = "".join(
        f"<section><h2>{html.escape(title)}</h2>"
        f"<img src='data:image/png;base64,{b64}' style='max-width:100%;height:auto;border:1px solid #e2e8f0;border-radius:6px;'/>"
        f"</section>"
        for title, b64 in plots
    )

    excluded_banner = ""
    excl_reps_meta = cell_summary.get("excluded_replicates") or []
    if excl_reps_meta:
        excl_reasons_meta = cell_summary.get("excluded_replicate_reasons") or {}
        items_html = []
        for r in excl_reps_meta:
            reason_txt = str(excl_reasons_meta.get(str(r)) or "Excluded via config.yaml exclude_replicates")
            items_html.append(f"<li><strong>Rep {html.escape(str(r))}:</strong> {html.escape(reason_txt)}</li>")
        excluded_banner = (
            f"<div style='background:#fef2f2;border:1px solid #fca5a5;border-left:4px solid #dc2626;"
            f"border-radius:6px;padding:12px 14px;margin:14px 0;color:#7f1d1d;'>"
            f"<strong>Replicate(s) Excluded From Scoring:</strong>"
            f"<ul style='margin:6px 0 6px 18px;padding:0;'>{''.join(items_html)}</ul>"
            f"<div style='font-size:0.86rem;color:#991b1b;'>Raw barcode counts for excluded replicate(s) remain preserved "
            f"in Stage 1 <code>counts/</code>; edit <code>exclude_replicates</code> in <code>config.yaml</code> and "
            f"re-run <code>seqtoscore score</code> (~5s) to inspect or restore them.</div></div>"
        )

    outlier_banner = ""
    if flagged_outlier_reps:
        reps_s = ", ".join(str(r) for r in flagged_outlier_reps)
        outlier_banner = (
            f"<div style='background:#fffbeb;border:1px solid #f59e0b;border-left:4px solid #d97706;"
            f"border-radius:6px;padding:12px 14px;margin:14px 0;color:#78350f;'>"
            f"<strong>Outlier Replicate Detected (Rep {html.escape(reps_s)}):</strong> "
            f"Mean pairwise Pearson r is markedly lower than the remaining replicates. "
            f"To produce a clean dataset of record, add <code>exclude_replicates: {{{html.escape(cell_name)}: [{html.escape(reps_s)}]}}"
            f"</code> (and optional <code>exclude_replicate_reasons</code>) to <code>config.yaml</code> and re-run <code>seqtoscore score</code> (~5s from Stage 1 cache).</div>"
        )

    reps_card_val = (
        f"{len(rep_ids)} <span style='font-size:0.8rem;font-weight:500;color:#b91c1c;'>"
        f"(excl: {', '.join(str(r) for r in excl_reps_meta)})</span>"
        if excl_reps_meta
        else f"{len(rep_ids)}"
    )

    doc = f"""<!doctype html>
<html lang="en">
<head>
<meta charset="utf-8"/>
<title>seqtoscore QC — {html.escape(cell_name)}</title>
<style>
  body {{ font-family: -apple-system, BlinkMacSystemFont, "Segoe UI", Roboto, sans-serif;
         max-width: 1080px; margin: 24px auto; padding: 0 20px; color: #1a202c; line-height: 1.5; }}
  h1 {{ border-bottom: 2px solid #2b6cb0; padding-bottom: 8px; }}
  h2 {{ margin-top: 28px; color: #2d3748; font-size: 1.15rem; }}
  .cards {{ display: grid; grid-template-columns: repeat(auto-fit, minmax(160px, 1fr)); gap: 12px; margin: 16px 0; }}
  .card {{ background: #f7fafc; border: 1px solid #e2e8f0; border-radius: 8px; padding: 12px 14px; }}
  .card .k {{ font-size: 0.76rem; color: #718096; text-transform: uppercase; letter-spacing: 0.04em; }}
  .card .v {{ font-size: 1.35rem; font-weight: 600; color: #1a202c; }}
  table {{ border-collapse: collapse; width: 100%; max-width: 640px; margin: 10px 0 20px; font-size: 0.9rem; }}
  th, td {{ border: 1px solid #e2e8f0; padding: 6px 10px; text-align: left; }}
  th {{ background: #edf2f7; }}
</style>
</head>
<body>
  <h1>seqtoscore QC Report: {html.escape(cell_name)}</h1>
  {excluded_banner}
  {outlier_banner}
  <div class="cards">
    <div class="card"><div class="k">Scored Variants</div><div class="v">{len(variant_df):,}</div></div>
    <div class="card"><div class="k">LUT Recovery</div><div class="v">{lut_pct_str}</div></div>
    <div class="card"><div class="k">Theoretical Missense</div><div class="v">{theo_pct_str}</div></div>
    <div class="card"><div class="k">Total Barcodes</div><div class="v">{len(barcode_df):,}</div></div>
    <div class="card"><div class="k">Replicates</div><div class="v">{reps_card_val}</div></div>
    <div class="card"><div class="k">Standard Curve</div><div class="v">{'Applied' if std_meta.get('applied') else 'Not applied'}</div></div>
  </div>
  {upstream_html}
  <h2>Replicate Correlations</h2>
  <table><thead><tr><th>Pair</th><th>Shared Variants</th><th>Pearson r</th><th>Spearman ρ</th></tr></thead>
  <tbody>{corr_rows or '<tr><td colspan="4">Single replicate</td></tr>'}</tbody></table>
  <h2>Scored Variants by Category</h2>
  <table><thead><tr><th>Category</th><th>Count</th></tr></thead><tbody>{cat_rows}</tbody></table>
  {plot_html}
</body>
</html>"""

    (qc_dir / "qc_report.html").write_text(doc, encoding="utf-8")
    return summary
