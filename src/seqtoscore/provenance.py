"""Experiment provenance tracking, raw_data traceability verification, and multi-user NFS-safe catalog."""

from __future__ import annotations

import csv
import getpass
import hashlib
import html
import json
import os
import re
import socket
import subprocess
from datetime import datetime, timezone
from pathlib import Path
from typing import TYPE_CHECKING, Any

from seqtoscore import __version__

if TYPE_CHECKING:
    from seqtoscore.config import PipelineConfig, SampleEntry
    from seqtoscore.maps import BarcodeRegistry

PROVENANCE_FILENAME = "provenance.json"
DATE_PREFIX_RE = re.compile(r"^(\d{8})_")


def _utc_now_iso() -> str:
    return datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def _atomic_write_shared(path: Path, text: str) -> None:
    """Write atomically with user+host+PID+nonce temp file and group-readable/writable 0o664 mode.

    Safe for concurrent multi-user writes across SGE compute nodes on shared NFS directories.
    """
    import secrets

    path.parent.mkdir(parents=True, exist_ok=True)
    user = re.sub(r"[^A-Za-z0-9._-]+", "_", getpass.getuser() or "user")
    host = re.sub(r"[^A-Za-z0-9._-]+", "_", socket.gethostname().split(".")[0] or "host")
    tmp = path.parent / f".{path.name}.tmp.{user}.{host}.{os.getpid()}.{secrets.token_hex(4)}"
    tmp.write_text(text, encoding="utf-8")
    try:
        os.chmod(tmp, 0o664)
    except OSError:
        pass
    os.replace(tmp, path)


def _git_commit_short() -> str | None:
    try:
        pkg_dir = Path(__file__).resolve().parent
        out = subprocess.check_output(
            ["git", "-C", str(pkg_dir), "rev-parse", "--short", "HEAD"],
            stderr=subprocess.DEVNULL,
            text=True,
            timeout=2,
        ).strip()
        return out or None
    except Exception:
        return None


def _file_meta(path: Path | None, *, hash_small: bool = False, max_hash_bytes: int = 100 * 1024 * 1024) -> dict[str, Any] | None:
    if path is None:
        return None
    p = Path(path).resolve()
    info: dict[str, Any] = {"path": str(p), "exists": p.exists()}
    if p.exists() and p.is_file():
        st = p.stat()
        info["size_bytes"] = int(st.st_size)
        info["mtime"] = int(st.st_mtime)
        if hash_small and st.st_size <= max_hash_bytes:
            h = hashlib.sha256()
            with p.open("rb") as fh:
                for chunk in iter(lambda: fh.read(1 << 20), b""):
                    h.update(chunk)
            info["sha256"] = h.hexdigest()[:16]
    return info


def _infer_raw_run(path: Path, instrument_token: str) -> str:
    """Infer the run directory name under raw_data/<instrument>/<run>/..., else parent dir name."""
    parts = Path(path).resolve().parts
    for i, tok in enumerate(parts):
        if tok.lower() == instrument_token.lower() and i + 1 < len(parts) - 1:
            return parts[i + 1]
    return Path(path).resolve().parent.name


def _infer_pacbio_run(path: Path) -> str:
    """Infer PacBio run ID from canonical pipeline_outputs/SUBASSEMBLY/<run>/... or legacy raw_data/pacbio/<run>/..."""
    parts = Path(path).resolve().parts
    for token in ("subassembly", "pacbio"):
        for i, tok in enumerate(parts):
            if tok.lower() == token and i + 1 < len(parts) - 1:
                return parts[i + 1]
    return Path(path).resolve().parent.name


def _infer_assay_class(workspace: Path, cells: list[dict[str, Any]]) -> str:
    parent = workspace.resolve().parent.name
    if parent.upper() in ("LABELSEQ", "SORTSEQ", "GROWTH", "LIBRARYBUILD"):
        return parent
    assays = {str(c.get("assay", "")).lower() for c in cells}
    if any(a.startswith("labelseq") or a in ("activity", "abundance", "interaction") for a in assays):
        return "LABELSEQ"
    if any(a in ("sortseq", "vampseq", "multistep") for a in assays):
        return "SORTSEQ"
    if any(a in ("growth", "growth_wls", "selection") for a in assays):
        return "GROWTH"
    if any(a == "barcode_qc" for a in assays):
        return "LibraryBuild"
    return "OTHER"


def _infer_date(experiment_id: str, created_at: str) -> str:
    m = DATE_PREFIX_RE.match(experiment_id)
    if m:
        return m.group(1)
    return created_at[:10].replace("-", "")


def _median_rep_r(summary: dict[str, Any]) -> float | None:
    corrs = summary.get("replicate_correlations") or {}
    vals = [
        float(v["pearson_r"])
        for v in corrs.values()
        if isinstance(v, dict) and v.get("pearson_r") is not None
    ]
    if not vals:
        return None
    vals.sort()
    mid = len(vals) // 2
    return round(vals[mid] if len(vals) % 2 else 0.5 * (vals[mid - 1] + vals[mid]), 4)


def _median_std_r2(summary: dict[str, Any]) -> float | None:
    sc = summary.get("standard_curve") or {}
    if not sc.get("applied"):
        return None
    reps = sc.get("replicates") or {}
    vals = [
        float(v["r2"])
        for v in reps.values()
        if isinstance(v, dict) and v.get("fitted") and v.get("r2") is not None
    ]
    if not vals:
        return None
    vals.sort()
    mid = len(vals) // 2
    return round(vals[mid] if len(vals) % 2 else 0.5 * (vals[mid - 1] + vals[mid]), 4)


def write_provenance(
    workspace: Path,
    *,
    samples: list[SampleEntry],
    registry: BarcodeRegistry,
    map_paths_by_lib: dict[str, Path],
    standards_path: Path | None,
    cfg: PipelineConfig,
    cell_summaries: list[dict[str, Any]],
    manifest_path: Path | None = None,
    config_path: Path | None = None,
) -> Path:
    """Write <workspace>/provenance.json atomically for traceability and central cataloging."""
    ws = Path(workspace).resolve()
    prov_path = ws / PROVENANCE_FILENAME

    # Preserve original created_at across Stage 2 re-scores
    now = _utc_now_iso()
    prev_created = now
    if prov_path.exists():
        try:
            old = json.loads(prov_path.read_text(encoding="utf-8"))
            prev_created = old.get("experiment", {}).get("created_at") or now
        except Exception:
            pass

    exp_id = cfg.experiment.id.strip() or ws.name
    owner = cfg.experiment.owner.strip() or getpass.getuser() or "unknown"

    # Deduplicate FASTQ provenance by resolved (r1, r2) and collect unique Illumina runs
    illumina_runs: set[str] = set()
    fastq_records: list[dict[str, Any]] = []
    seen_sids: set[str] = set()
    for s in samples:
        r1_info = _file_meta(s.r1, hash_small=False)
        r2_info = _file_meta(s.r2, hash_small=False) if s.r2 is not None else None
        if r1_info:
            illumina_runs.add(_infer_raw_run(Path(r1_info["path"]), "illumina"))
        if s.sample_id in seen_sids:
            continue
        seen_sids.add(s.sample_id)
        fastq_records.append(
            {
                "sample_id": s.sample_id,
                "run_id": s.run_id,
                "library": s.library,
                "assay": s.assay,
                "condition": s.condition,
                "replicate": s.replicate,
                "channel": s.channel,
                "r1": r1_info,
                "r2": r2_info,
            }
        )

    # Map provenance
    maps_info: dict[str, Any] = {}
    for lib, mp in sorted(map_paths_by_lib.items()):
        meta = _file_meta(mp, hash_small=True) or {"path": str(Path(mp).resolve()), "exists": False}
        meta["pacbio_run"] = _infer_pacbio_run(Path(meta["path"]))
        if lib in registry.library_maps:
            df = registry.library_maps[lib]
            meta["n_barcodes"] = int(len(df))
            meta["n_unresolved_collisions"] = int(df["collision"].sum()) if "collision" in df.columns else 0
            meta["n_softfilter_collisions"] = (
                int(df["softfilter_collision"].sum()) if "softfilter_collision" in df.columns else 0
            )
        maps_info[lib] = meta

    # Standards provenance
    std_info = _file_meta(standards_path, hash_small=True) if standards_path is not None else None
    if std_info is not None:
        std_info["n_barcodes"] = int(len(registry.standards_df))

    # Cell summaries
    cells_out: list[dict[str, Any]] = []
    for s in cell_summaries:
        cname = str(s.get("cell", ""))
        cell_rel = f"scores/{cname}"
        cells_out.append(
            {
                "cell_name": cname,
                "library": s.get("library", ""),
                "assay": s.get("assay", ""),
                "condition": s.get("condition", ""),
                "scorer": (s.get("scorer_metadata") or {}).get("scorer", ""),
                "rep_ids": s.get("rep_ids", []),
                "n_reps": len(s.get("rep_ids", [])),
                "excluded_replicates": s.get("excluded_replicates", []),
                "excluded_replicate_reasons": s.get("excluded_replicate_reasons", {}),
                "dropped_incomplete_replicates": s.get("dropped_incomplete_replicates", []),
                "n_variants_scored": s.get("n_variants_scored", 0),
                "n_variants_excluded": s.get("n_variants_excluded", 0),
                "median_rep_r": _median_rep_r(s),
                "std_curve_r2": _median_std_r2(s),
                "scores_tsv": f"{cell_rel}/variant_scores.tsv",
                "qc_report_html": f"{cell_rel}/qc/qc_report.html",
                "summary_json": f"{cell_rel}/qc/summary.json",
            }
        )

    assay_class = _infer_assay_class(ws, cells_out)
    payload = {
        "schema_version": 1,
        "experiment": {
            "id": exp_id,
            "owner": owner,
            "date": _infer_date(exp_id, prev_created),
            "assay_class": assay_class,
            "status": cfg.experiment.status,
            "description": cfg.experiment.description,
            "tags": list(cfg.experiment.tags),
            "workspace": str(ws),
            "created_at": prev_created,
            "updated_at": now,
            "user": getpass.getuser(),
            "hostname": socket.gethostname(),
        },
        "software": {
            "name": "seqtoscore",
            "version": __version__,
            "git_commit": _git_commit_short(),
        },
        "inputs": {
            "manifest": _file_meta(manifest_path, hash_small=True),
            "config": _file_meta(config_path, hash_small=True),
            "data_dir": cfg.data_dir,
            "illumina_runs": sorted(illumina_runs),
            "fastqs": fastq_records,
            "maps": maps_info,
            "standards": std_info,
        },
        "parameters": {
            "identity_mode": cfg.identity_mode,
            "min_count": cfg.filters.min_count,
            "min_mean_barcodes": cfg.filters.min_mean_barcodes,
            "min_reps": cfg.filters.min_reps,
            "drop_collisions": cfg.filters.drop_collisions,
            "drop_softfilter_collisions": cfg.filters.drop_softfilter_collisions,
            "error_model": cfg.error.model,
            "standard_curve_fit": cfg.calibration.standard_curve_fit,
            "gain_correction_enabled": cfg.calibration.gain_correction_enabled,
        },
        "cells": cells_out,
    }
    _atomic_write_shared(prov_path, json.dumps(payload, indent=2) + "\n")
    return prov_path


def write_barcode_qc_provenance(
    output_dir: Path,
    *,
    sample_records: list[dict[str, Any]],
    summary_rows: list[dict[str, Any]],
    manifest_path: Path | None = None,
    owner: str = "",
    description: str = "",
    status: str = "active",
) -> Path:
    """Write <output_dir>/provenance.json for map-free barcode-qc runs so LibraryBuild appears in catalog."""
    ws = Path(output_dir).resolve()
    prov_path = ws / PROVENANCE_FILENAME
    now = _utc_now_iso()
    exp_id = ws.name
    eff_owner = owner.strip() or getpass.getuser() or "unknown"

    illumina_runs: set[str] = set()
    fastqs: list[dict[str, Any]] = []
    for rec in sample_records:
        r1 = _file_meta(Path(rec["r1"]), hash_small=False)
        r2 = _file_meta(Path(rec["r2"]), hash_small=False) if rec.get("r2") else None
        if r1:
            illumina_runs.add(_infer_raw_run(Path(r1["path"]), "illumina"))
        fastqs.append(
            {
                "sample_id": rec.get("sample_name", ""),
                "run_id": _infer_raw_run(Path(rec["r1"]), "illumina"),
                "library": rec.get("sample_name", ""),
                "assay": "barcode_qc",
                "condition": "LibraryBuild",
                "replicate": 1,
                "channel": "BC",
                "r1": r1,
                "r2": r2,
            }
        )

    cells_out = []
    for row in summary_rows:
        sname = str(row.get("sample_name", ""))
        cells_out.append(
            {
                "cell_name": sname,
                "library": sname,
                "assay": "barcode_qc",
                "condition": "LibraryBuild",
                "scorer": "barcode_qc",
                "rep_ids": [1],
                "n_reps": 1,
                "dropped_incomplete_replicates": [],
                "n_variants_scored": int(
                    row.get("real_unique_barcodes", row.get("n_real_barcodes", 0))
                ),
                "n_variants_excluded": 0,
                "median_rep_r": None,
                "std_curve_r2": None,
                "scores_tsv": "barcode_qc_summary.tsv",
                "qc_report_html": "barcode_qc_report.html",
                "summary_json": "barcode_qc_summary.json",
            }
        )

    payload = {
        "schema_version": 1,
        "experiment": {
            "id": exp_id,
            "owner": eff_owner,
            "date": _infer_date(exp_id, now),
            "assay_class": "LibraryBuild",
            "status": status,
            "description": description or "Map-free library barcode diversity QC",
            "tags": ["barcode_qc"],
            "workspace": str(ws),
            "created_at": now,
            "updated_at": now,
            "user": getpass.getuser(),
            "hostname": socket.gethostname(),
        },
        "software": {
            "name": "seqtoscore",
            "version": __version__,
            "git_commit": _git_commit_short(),
        },
        "inputs": {
            "manifest": _file_meta(manifest_path, hash_small=True),
            "config": None,
            "data_dir": None,
            "illumina_runs": sorted(illumina_runs),
            "fastqs": fastqs,
            "maps": {},
            "standards": None,
        },
        "parameters": {},
        "cells": cells_out,
    }
    _atomic_write_shared(prov_path, json.dumps(payload, indent=2) + "\n")
    return prov_path


# ---------------------------------------------------------------------------
# Traceability verification (`seqtoscore verify`)
# ---------------------------------------------------------------------------


def verify_workspace(
    workspace: Path,
    *,
    raw_data_roots: list[Path] | None = None,
    lut_roots: list[Path] | None = None,
) -> dict[str, Any]:
    """Verify every input (raw_data FASTQs, pipeline_outputs/SUBASSEMBLY BC LUTs, standards) and scored output in provenance.json."""
    ws = Path(workspace).resolve()
    prov_path = ws / PROVENANCE_FILENAME
    errors: list[str] = []
    warnings: list[str] = []

    if not prov_path.exists():
        return {
            "workspace": str(ws),
            "ok": False,
            "n_inputs_checked": 0,
            "n_outputs_checked": 0,
            "errors": [f"Missing {PROVENANCE_FILENAME} in {ws}"],
            "warnings": [],
        }

    prov = json.loads(prov_path.read_text(encoding="utf-8"))
    roots = [Path(r).resolve() for r in (raw_data_roots or [])]
    # Canonical BC LUTs live under <shared>/pipeline_outputs/SUBASSEMBLY/ (with legacy fallback under raw_data/pacbio/).
    # When raw_data_roots includes <shared>/raw_data and no explicit lut_roots are given, automatically allow
    # sibling <shared>/pipeline_outputs/SUBASSEMBLY alongside raw_data_roots, and sibling <shared>/reference_data for standards.
    if lut_roots is not None:
        eff_lut_roots = [Path(r).resolve() for r in lut_roots]
    elif roots:
        eff_lut_roots = list(roots)
        for r in roots:
            if r.name.lower() == "raw_data":
                eff_lut_roots.append((r.parent / "pipeline_outputs" / "SUBASSEMBLY").resolve())
    else:
        eff_lut_roots = []

    eff_std_roots = list(roots)
    for r in roots:
        if r.name.lower() == "raw_data":
            eff_std_roots.append((r.parent / "reference_data").resolve())

    n_inputs = 0
    n_outputs = 0

    def _check_input(
        label: str,
        rec: dict[str, Any] | None,
        *,
        allowed_roots: list[Path] | None = None,
        root_kind: str = "raw_data",
    ) -> None:
        nonlocal n_inputs
        if not rec or not rec.get("path"):
            return
        n_inputs += 1
        p = Path(rec["path"])
        if not p.is_absolute():
            warnings.append(f"{label}: non-absolute path ({p})")
        if not p.exists():
            errors.append(f"{label}: missing file on disk ({p})")
            return
        st = p.stat()
        exp_sz = rec.get("size_bytes")
        if exp_sz is not None and int(st.st_size) != int(exp_sz):
            errors.append(
                f"{label}: size changed since run ({exp_sz} -> {st.st_size} bytes) at {p}"
            )
        exp_mt = rec.get("mtime")
        if exp_mt is not None and int(st.st_mtime) != int(exp_mt):
            warnings.append(f"{label}: mtime changed since run at {p}")
        if allowed_roots:
            resolved = p.resolve()
            if not any(str(resolved).startswith(str(r)) for r in allowed_roots):
                warnings.append(f"{label}: path is outside configured {root_kind} roots ({resolved})")

    inputs = prov.get("inputs") or {}
    _check_input("manifest", inputs.get("manifest"), allowed_roots=None)
    _check_input("config", inputs.get("config"), allowed_roots=None)
    for lib, mrec in (inputs.get("maps") or {}).items():
        _check_input(f"map[{lib}]", mrec, allowed_roots=eff_lut_roots, root_kind="LUT / raw_data")
    _check_input("standards", inputs.get("standards"), allowed_roots=eff_std_roots, root_kind="reference_data / raw_data")
    for fq in inputs.get("fastqs") or []:
        sid = fq.get("sample_id", "fastq")
        _check_input(f"fastq[{sid}].r1", fq.get("r1"), allowed_roots=roots, root_kind="raw_data")
        if fq.get("r2"):
            _check_input(f"fastq[{sid}].r2", fq.get("r2"), allowed_roots=roots, root_kind="raw_data")

    for cell in prov.get("cells") or []:
        cname = cell.get("cell_name", "cell")
        for key in ("scores_tsv", "summary_json"):
            rel = cell.get(key)
            if rel:
                n_outputs += 1
                if not (ws / rel).exists():
                    errors.append(f"output[{cname}].{key}: missing ({ws / rel})")

    return {
        "workspace": str(ws),
        "experiment_id": (prov.get("experiment") or {}).get("id", ws.name),
        "ok": len(errors) == 0,
        "n_inputs_checked": n_inputs,
        "n_outputs_checked": n_outputs,
        "errors": errors,
        "warnings": warnings,
    }


# ---------------------------------------------------------------------------
# Central NFS-safe Experiment Catalog (`seqtoscore catalog`)
# ---------------------------------------------------------------------------


CATALOG_COLUMNS = [
    "experiment_id",
    "status",
    "owner",
    "date",
    "assay_class",
    "cell_name",
    "library",
    "assay",
    "condition",
    "scorer",
    "n_reps",
    "n_variants_scored",
    "n_variants_excluded",
    "median_rep_r",
    "std_curve_r2",
    "illumina_runs",
    "pacbio_luts",
    "standards_file",
    "seqtoscore_version",
    "updated_at",
    "experiment_dir",
    "scores_tsv",
    "qc_report_html",
    "description",
    "tags",
]


def _render_catalog_html(rows: list[dict[str, Any]], root: Path, built_at: str) -> str:
    n_expts = len({r["experiment_id"] for r in rows})
    n_cells = len(rows)
    n_libs = len({r["library"] for r in rows if r["library"]})
    n_canon = sum(1 for r in rows if r["status"] == "canonical")

    statuses = sorted({r["status"] for r in rows if r["status"]})
    classes = sorted({r["assay_class"] for r in rows if r["assay_class"]})
    owners = sorted({r["owner"] for r in rows if r["owner"]})

    def _opts(vals: list[str]) -> str:
        return "".join(f'<option value="{html.escape(v)}">{html.escape(v)}</option>' for v in vals)

    row_html_parts: list[str] = []
    for r in rows:
        st = r["status"] or "active"
        badge_cls = f"badge badge-{re.sub(r'[^a-z]', '', st.lower())}"
        qc_link = html.escape(r["qc_report_html"])
        tsv_link = html.escape(r["scores_tsv"])
        rep_r_str = "" if r["median_rep_r"] in ("", None) else f"{float(r['median_rep_r']):.3f}"
        std_r2_str = "" if r["std_curve_r2"] in ("", None) else f"{float(r['std_curve_r2']):.3f}"
        search_blob = " ".join(
            str(r.get(k, ""))
            for k in (
                "experiment_id", "owner", "library", "assay", "condition",
                "illumina_runs", "pacbio_luts", "description", "tags", "status", "assay_class",
            )
        ).lower()
        row_html_parts.append(
            f'<tr data-status="{html.escape(st)}" data-class="{html.escape(r["assay_class"])}" '
            f'data-owner="{html.escape(r["owner"])}" data-search="{html.escape(search_blob)}">'
            f'<td><strong>{html.escape(r["experiment_id"])}</strong>'
            + (f'<div class="sub">{html.escape(r["description"])}</div>' if r["description"] else "")
            + f'</td>'
            f'<td><span class="{badge_cls}">{html.escape(st)}</span></td>'
            f'<td>{html.escape(r["owner"])}</td>'
            f'<td>{html.escape(r["date"])}</td>'
            f'<td>{html.escape(r["assay_class"])}</td>'
            f'<td><code>{html.escape(r["library"])}</code></td>'
            f'<td>{html.escape(r["assay"])}</td>'
            f'<td>{html.escape(r["condition"])}</td>'
            f'<td class="num">{html.escape(str(r["n_reps"]))}</td>'
            f'<td class="num">{html.escape(str(r["n_variants_scored"]))}</td>'
            f'<td class="num">{rep_r_str}</td>'
            f'<td class="num">{std_r2_str}</td>'
            f'<td class="mono">{html.escape(r["illumina_runs"])}</td>'
            f'<td class="mono">{html.escape(r["pacbio_luts"])}</td>'
            f'<td><a href="{qc_link}">QC</a> · <a href="{tsv_link}">TSV</a></td>'
            f'</tr>'
        )

    return f"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8">
<title>seqtoscore Experiment Catalog</title>
<style>
  body {{ font-family: -apple-system, BlinkMacSystemFont, "Segoe UI", Roboto, sans-serif; margin: 24px; color: #1e293b; background: #f8fafc; }}
  h1 {{ margin: 0 0 4px 0; font-size: 22px; }}
  .meta {{ color: #64748b; font-size: 13px; margin-bottom: 18px; }}
  .kpis {{ display: flex; gap: 14px; flex-wrap: wrap; margin-bottom: 18px; }}
  .kpi {{ background: #fff; border: 1px solid #e2e8f0; border-radius: 8px; padding: 12px 18px; min-width: 140px; }}
  .kpi .val {{ font-size: 22px; font-weight: 700; color: #0f172a; }}
  .kpi .lbl {{ font-size: 12px; color: #64748b; text-transform: uppercase; letter-spacing: 0.04em; }}
  .controls {{ display: flex; gap: 10px; flex-wrap: wrap; margin-bottom: 14px; align-items: center; }}
  input, select {{ padding: 7px 10px; border: 1px solid #cbd5e1; border-radius: 6px; font-size: 13px; background: #fff; }}
  input {{ min-width: 280px; }}
  .count-lbl {{ font-size: 13px; color: #475569; margin-left: auto; }}
  .table-wrap {{ overflow-x: auto; background: #fff; border: 1px solid #e2e8f0; border-radius: 8px; }}
  table {{ border-collapse: collapse; width: 100%; font-size: 13px; }}
  th {{ background: #f1f5f9; text-align: left; padding: 9px 10px; border-bottom: 1px solid #cbd5e1; position: sticky; top: 0; white-space: nowrap; }}
  td {{ padding: 8px 10px; border-bottom: 1px solid #f1f5f9; vertical-align: top; }}
  tr:hover {{ background: #f8fafc; }}
  .num {{ text-align: right; font-variant-numeric: tabular-nums; }}
  .mono {{ font-family: ui-monospace, SFMono-Regular, Menlo, monospace; font-size: 12px; color: #334155; }}
  .sub {{ font-size: 11px; color: #64748b; margin-top: 2px; }}
  .badge {{ display: inline-block; padding: 2px 8px; border-radius: 999px; font-size: 11px; font-weight: 600; }}
  .badge-canonical {{ background: #dcfce7; color: #166534; }}
  .badge-active {{ background: #dbeafe; color: #1e40af; }}
  .badge-superseded {{ background: #fef3c7; color: #92400e; }}
  .badge-test {{ background: #e2e8f0; color: #475569; }}
  a {{ color: #2563eb; text-decoration: none; }}
  a:hover {{ text-decoration: underline; }}
</style>
</head>
<body>
<h1>seqtoscore Experiment Catalog</h1>
<div class="meta">Root: <code>{html.escape(str(root))}</code> · Built: {html.escape(built_at)} · <a href="experiments.tsv">Download experiments.tsv</a></div>
<div class="kpis">
  <div class="kpi"><div class="val">{n_expts}</div><div class="lbl">Experiments</div></div>
  <div class="kpi"><div class="val">{n_cells}</div><div class="lbl">Scored Cells</div></div>
  <div class="kpi"><div class="val">{n_libs}</div><div class="lbl">Unique Libraries</div></div>
  <div class="kpi"><div class="val">{n_canon}</div><div class="lbl">Canonical Cells</div></div>
</div>
<div class="controls">
  <input id="q" type="search" placeholder="Search library, experiment, Illumina run, PacBio LUT, notes..." oninput="filterRows()">
  <select id="fStatus" onchange="filterRows()"><option value="">All statuses</option>{_opts(statuses)}</select>
  <select id="fClass" onchange="filterRows()"><option value="">All assay classes</option>{_opts(classes)}</select>
  <select id="fOwner" onchange="filterRows()"><option value="">All owners</option>{_opts(owners)}</select>
  <span class="count-lbl" id="visCount">Showing {n_cells} of {n_cells}</span>
</div>
<div class="table-wrap">
<table>
  <thead>
    <tr>
      <th>Experiment</th><th>Status</th><th>Owner</th><th>Date</th><th>Class</th>
      <th>Library</th><th>Assay</th><th>Condition</th><th class="num">Reps</th>
      <th class="num">Scored</th><th class="num">Rep r</th><th class="num">Std R²</th>
      <th>Illumina Run(s)</th><th>PacBio LUT(s)</th><th>Links</th>
    </tr>
  </thead>
  <tbody id="tbody">
    {"".join(row_html_parts)}
  </tbody>
</table>
</div>
<script>
function filterRows() {{
  const q = document.getElementById('q').value.trim().toLowerCase();
  const st = document.getElementById('fStatus').value;
  const cl = document.getElementById('fClass').value;
  const ow = document.getElementById('fOwner').value;
  const rows = document.querySelectorAll('#tbody tr');
  let shown = 0;
  for (const tr of rows) {{
    const ok = (!st || tr.dataset.status === st)
            && (!cl || tr.dataset.class === cl)
            && (!ow || tr.dataset.owner === ow)
            && (!q || tr.dataset.search.includes(q));
    tr.style.display = ok ? '' : 'none';
    if (ok) shown++;
  }}
  document.getElementById('visCount').textContent = `Showing ${{shown}} of ${{rows.length}}`;
}}
</script>
</body>
</html>
"""


def build_catalog(
    outputs_root: Path,
    *,
    output_dir: Path | None = None,
) -> dict[str, Any]:
    """Scan all `provenance.json` files under `outputs_root` and atomically emit
    `experiments.tsv` + searchable `experiments.html`."""
    root = Path(outputs_root).resolve()
    out_dir = Path(output_dir).resolve() if output_dir is not None else root
    out_dir.mkdir(parents=True, exist_ok=True)

    # Depth-bounded scan skips SUBASSEMBLY/, ASSEMBLED_DATASETS/, counts/, sge_logs/
    skip_top = {"subassembly", "assembled_datasets", "legacy_luts"}
    cand_files: set[Path] = set()
    for pattern in (PROVENANCE_FILENAME, f"*/{PROVENANCE_FILENAME}", f"*/*/{PROVENANCE_FILENAME}"):
        for p in root.glob(pattern):
            rel_parts = p.relative_to(root).parts
            if any(part.startswith(".") for part in rel_parts):
                continue
            if rel_parts and rel_parts[0].lower() in skip_top:
                continue
            cand_files.add(p)
    prov_files = sorted(cand_files)

    rows: list[dict[str, Any]] = []
    skipped: list[str] = []

    for pfile in prov_files:
        try:
            prov = json.loads(pfile.read_text(encoding="utf-8"))
        except Exception as exc:
            skipped.append(f"{pfile}: {exc}")
            continue

        sw = prov.get("software") or {}
        sw_name = str(sw.get("name") or "").strip().lower()
        if sw_name and sw_name not in {"seqtoscore", "seqtoscore-lite"}:
            continue
        exp = prov.get("experiment") or {}
        inp = prov.get("inputs") or {}
        ws_dir = pfile.parent
        try:
            rel_exp = os.path.relpath(ws_dir, out_dir)
        except ValueError:
            rel_exp = str(ws_dir)

        ill_runs = ";".join(inp.get("illumina_runs") or [])
        maps_dict = inp.get("maps") or {}
        lut_summary = ";".join(
            f"{lib}:{Path(m['path']).name}" for lib, m in sorted(maps_dict.items()) if m and m.get("path")
        )
        std_rec = inp.get("standards") or {}
        std_name = Path(std_rec["path"]).name if std_rec.get("path") else ""
        ver_str = str(sw.get("version", ""))
        if sw.get("git_commit"):
            ver_str = f"{ver_str} ({sw['git_commit']})"

        cells = prov.get("cells") or []
        for c in cells:
            scores_rel = str(Path(rel_exp) / c["scores_tsv"]) if c.get("scores_tsv") else ""
            qc_rel = str(Path(rel_exp) / c["qc_report_html"]) if c.get("qc_report_html") else ""
            rows.append(
                {
                    "experiment_id": exp.get("id", ws_dir.name),
                    "status": exp.get("status", "active"),
                    "owner": exp.get("owner", exp.get("user", "")),
                    "date": exp.get("date", ""),
                    "assay_class": exp.get("assay_class", ""),
                    "cell_name": c.get("cell", ""),
                    "library": c.get("library", ""),
                    "assay": c.get("assay", ""),
                    "condition": c.get("condition", ""),
                    "scorer": c.get("scorer", ""),
                    "n_reps": c.get("n_reps", ""),
                    "n_variants_scored": c.get("n_variants_scored", ""),
                    "n_variants_excluded": c.get("n_variants_excluded", ""),
                    "median_rep_r": "" if c.get("median_rep_r") is None else c["median_rep_r"],
                    "std_curve_r2": "" if c.get("std_curve_r2") is None else c["std_curve_r2"],
                    "illumina_runs": ill_runs,
                    "pacbio_luts": lut_summary,
                    "standards_file": std_name,
                    "seqtoscore_version": ver_str,
                    "updated_at": exp.get("updated_at", ""),
                    "experiment_dir": rel_exp,
                    "scores_tsv": scores_rel,
                    "qc_report_html": qc_rel,
                    "description": exp.get("description", ""),
                    "tags": ";".join(exp.get("tags") or []),
                }
            )

    # Sort newest date/updated_at first, then experiment_id, library, condition
    rows.sort(
        key=lambda r: (r["date"], r["updated_at"], r["experiment_id"], r["library"], r["condition"]),
        reverse=True,
    )

    built_at = _utc_now_iso()
    tsv_path = out_dir / "experiments.tsv"
    html_path = out_dir / "experiments.html"

    import io

    buf = io.StringIO()
    writer = csv.DictWriter(buf, fieldnames=CATALOG_COLUMNS, delimiter="\t", lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
    _atomic_write_shared(tsv_path, buf.getvalue())
    _atomic_write_shared(html_path, _render_catalog_html(rows, root, built_at))

    return {
        "outputs_root": str(root),
        "tsv_path": str(tsv_path),
        "html_path": str(html_path),
        "n_experiments": len({r["experiment_id"] for r in rows}),
        "n_cells": len(rows),
        "skipped": skipped,
    }
