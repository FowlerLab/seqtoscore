"""SGE cluster script generator and messy lab pooling-sheet importer."""

from __future__ import annotations

import csv
import re
import sys
from pathlib import Path

from seqtoscore.config import SampleEntry, sanitize_key


def _default_cli_cmd() -> str:
    """Resolve the active venv's seqtoscore binary if present, else `uv run seqtoscore`."""
    cand = Path(sys.executable).resolve().parent / "seqtoscore"
    if cand.exists():
        return str(cand)
    return "uv run seqtoscore"


def write_sge_scripts(
    *,
    manifest_path: Path,
    workspace: Path,
    output_dir: Path,
    map_args: list[str],
    standards_path: Path | None = None,
    config_path: Path | None = None,
    data_dir: Path | None = None,
    n_samples: int,
    mem_count: str = "8G",
    mem_score: str = "16G",
    h_rt_count: str = "02:00:00",
    h_rt_score: str = "01:00:00",
    cpus_count: int = 1,
    job_prefix: str = "s2s",
    project: str | None = None,
    cli_bin: str | None = None,
) -> dict[str, Path]:
    """Write ready-to-submit SGE array job (Stage 1 count) + hold_jid job (Stage 2 score)."""
    output_dir.mkdir(parents=True, exist_ok=True)
    log_dir = workspace / "sge_logs"
    proj_line = f"#$ -P {project}\n" if project else ""
    cmd = cli_bin or _default_cli_cmd()

    common_flags = []
    for m in map_args:
        common_flags.append(f"--map {m}")
    if standards_path is not None:
        common_flags.append(f"--standards {standards_path}")
    if config_path is not None:
        common_flags.append(f"--config {config_path}")
    if data_dir is not None:
        common_flags.append(f"--data-dir {data_dir}")
    common_flags.append(f"--workspace {workspace}")
    flags_str = " \\\n  ".join(common_flags)

    count_script = output_dir / "01_count_array.sge"
    count_script.write_text(
        f"""#!/usr/bin/env bash
#$ -S /bin/bash
#$ -N {job_prefix}_count
{proj_line}#$ -t 1-{n_samples}
#$ -pe serial {cpus_count}
#$ -l mfree={mem_count}
#$ -l h_rt={h_rt_count}
#$ -cwd
#$ -j y
#$ -o {log_dir}/count.$JOB_ID.$TASK_ID.log

set -euo pipefail
mkdir -p "{log_dir}"
export XDG_CACHE_HOME="${{TMPDIR:-/tmp}}/xdg_cache"
export MPLCONFIGDIR="${{TMPDIR:-/tmp}}/mpl_cache"

{cmd} count "{manifest_path}" \\
  --sample-index "$SGE_TASK_ID" \\
  --cpus {cpus_count} \\
  {flags_str}
""",
        encoding="utf-8",
    )

    score_script = output_dir / "02_score.sge"
    score_script.write_text(
        f"""#!/usr/bin/env bash
#$ -S /bin/bash
#$ -N {job_prefix}_score
{proj_line}#$ -pe serial 2
#$ -l mfree={mem_score}
#$ -l h_rt={h_rt_score}
#$ -cwd
#$ -j y
#$ -o {log_dir}/score.$JOB_ID.log

set -euo pipefail
mkdir -p "{log_dir}"
export XDG_CACHE_HOME="${{TMPDIR:-/tmp}}/xdg_cache"
export MPLCONFIGDIR="${{TMPDIR:-/tmp}}/mpl_cache"

{cmd} score "{manifest_path}" \\
  {flags_str}
""",
        encoding="utf-8",
    )

    submit_script = output_dir / "submit_all.sh"
    submit_script.write_text(
        f"""#!/usr/bin/env bash
set -euo pipefail
if ! command -v qsub >/dev/null 2>&1 && [ -f /opt/sge/default/common/settings.sh ]; then
  # shellcheck disable=SC1091
  source /opt/sge/default/common/settings.sh
fi
mkdir -p "{log_dir}"
COUNT_JID=$(qsub -terse "{count_script}" | cut -d. -f1)
echo "Submitted Stage 1 count array job: $COUNT_JID (1-{n_samples})"
SCORE_JID=$(qsub -terse -hold_jid "$COUNT_JID" "{score_script}")
echo "Submitted Stage 2 score job: $SCORE_JID (waiting on $COUNT_JID)"
""",
        encoding="utf-8",
    )
    submit_script.chmod(0o755)
    return {
        "count_script": count_script,
        "score_script": score_script,
        "submit_script": submit_script,
    }


_RESEQ_TAG_RE = re.compile(r"[_\s-]+reseq[_\s-]*(\d{6,8})\b", re.IGNORECASE)
_REPEAT_TAG_RE = re.compile(r"[_\s-]+repeat[_\s-]*(\d{6,8})\b", re.IGNORECASE)


def parse_pipeline_notes(notes: str) -> dict[str, str]:
    """Parse semicolon-separated `key=value` pairs from a `pipeline_notes` cell."""
    out: dict[str, str] = {}
    if not notes or not notes.strip():
        return out
    for part in notes.split(";"):
        tok = part.strip()
        if "=" not in tok:
            continue
        k, v = tok.split("=", 1)
        k_clean = k.strip().lower()
        v_clean = v.strip()
        if k_clean and v_clean:
            out[k_clean] = v_clean
    return out


def _guess_metadata_from_sample_name(name: str) -> tuple[str, str, int, str]:
    """Best-effort heuristic to parse (assay, channel, replicate, condition) from lab sample names."""
    s = name.strip()
    # Strip trailing `_reseq_<DATE>` / `_repeat_<DATE>` tags before inferring replicate index
    s_core = _RESEQ_TAG_RE.sub("", s)
    s_core = _REPEAT_TAG_RE.sub("", s_core).strip(" _-")
    low = s_core.lower()

    # Channel & assay
    m_bin = re.search(r"(?:^|[_\s-])(q[1-4]|bin[1-4])(?:[_\s-]|$)", low)
    if m_bin:
        tok = m_bin.group(1)
        q_num = tok[-1]
        assay, channel = "sortseq", f"Q{q_num}"
    elif "pem1" in low or "perk" in low:
        assay, channel = "labelseq_activity", "pEM1"
    elif "e40" in low:
        assay, channel = "labelseq_activity", "E40"
    elif "strep" in low:
        assay, channel = "labelseq_interaction", "Strep"
    elif "halo" in low or re.search(r"(?:^|[_\s-])ht(?:[_\s-]|$|\d)", low):
        assay, channel = "labelseq_abundance", "HT"
    elif "flag" in low:
        assay, channel = "labelseq_abundance", "Flag"
    else:
        assay, channel = "labelseq_abundance", "UNKNOWN"

    # Replicate number (e.g., _1, rep2, R3, Flag 1)
    rep = 1
    m_rep = re.search(r"(?:rep|r)[_\s-]*(\d+)\b", low) or re.search(r"[_\s-]+(\d+)\s*$", low)
    if m_rep:
        rep = int(m_rep.group(1))

    # Condition
    if "hsp90" in low or "pim" in low:
        cond = "HSP90i"
    elif "serumstarve" in low or re.search(r"(?:^|[_\s-])ss(?:[_\s-]|$)", low):
        cond = "SerumStarve"
    elif "ciar" in low and "lztr1" in low:
        cond = "LZTR1koCIAR"
    elif "lztr1" in low:
        cond = "LZTR1ko"
    elif "ciar" in low:
        cond = "CIAR"
    elif "dmso" in low:
        cond = "DMSO"
    else:
        cond = "No_treatment"

    return assay, channel, rep, cond


_PIPELINE_NOTES_COLS = ("pipeline_notes", "custom_pipeline_notes")


def _sheet_has_pipeline_notes(path: Path) -> bool:
    """Return True if a CSV/TSV sample sheet header contains a `pipeline_notes` or `custom_pipeline_notes` column."""
    delim = "\t" if path.suffix.lower() in (".tsv", ".txt") else ","
    try:
        with path.open("r", encoding="utf-8-sig", newline="") as fh:
            for idx, row in enumerate(csv.reader(fh, delimiter=delim)):
                if idx > 100:
                    break
                norm = [c.strip().lower() for c in row]
                if "sample_id" in norm or "sample_name" in norm or "sample name" in norm:
                    return any(col in norm for col in _PIPELINE_NOTES_COLS)
    except Exception:
        return False
    return False


def _find_sheet_in_dir(d: Path) -> Path | None:
    csvs = sorted(
        [p for p in d.iterdir() if p.is_file() and p.suffix.lower() in (".csv", ".tsv")]
    )
    demux_sheets = [
        p for p in csvs if "samplesheet" in p.name.lower() and not p.name.lower().startswith("gsheet")
    ]
    gsheet_exports = [p for p in csvs if p.name.lower().startswith("gsheet")]
    other_sheets = [
        p for p in csvs if "sample" in p.name.lower() and "sheet" in p.name.lower()
        and p not in demux_sheets and p not in gsheet_exports
    ]

    # 1. Demux SampleSheet.csv that already carries pipeline_notes / custom_pipeline_notes
    for p in demux_sheets:
        if _sheet_has_pipeline_notes(p):
            return p

    # 2. Archived Google Sheet export (retrospective gsheet_sample_sheet_*.csv)
    for p in gsheet_exports:
        if _sheet_has_pipeline_notes(p):
            return p
    if gsheet_exports:
        return gsheet_exports[0]

    # 3. Any other annotated sample sheet, else bare demux SampleSheet.csv
    for p in other_sheets:
        if _sheet_has_pipeline_notes(p):
            return p
    if demux_sheets:
        return demux_sheets[0]
    if other_sheets:
        return other_sheets[0]
    return None


def find_run_sample_sheet(run_dir: Path) -> Path:
    """Resolve the best sample sheet inside an Illumina run directory (or its `demux/` subdir).

    Supports both workflows seamlessly:
      1. `bclconvert` layout (`<run>/demux/SampleSheet.csv` with `custom_pipeline_notes`):
         auto-descends into `<run>/demux/` when present.
      2. Retrospective runs: archived Google Sheet export (`gsheet*.csv`, e.g.,
         `gsheet_sample_sheet_<run>.csv`) -> preferred over a bare demux `SampleSheet.csv`
         lacking `pipeline_notes`.
      3. Legacy fallback: bare `SampleSheet.csv` (or any `*sample*sheet*.csv`).
    """
    d = Path(run_dir)
    if d.is_file():
        return d
    if not d.is_dir():
        raise FileNotFoundError(f"Run directory or sample sheet not found: {d}")

    demux_sub = d / "demux"
    if demux_sub.is_dir():
        found_sub = _find_sheet_in_dir(demux_sub)
        if found_sub is not None:
            return found_sub

    found = _find_sheet_in_dir(d)
    if found is not None:
        return found

    raise FileNotFoundError(f"No sample sheet CSV/TSV found in run directory: {d}")


def import_pooling_sheet(
    sheet_path: Path,
    *,
    fastq_dir: Path | None = None,
    run_id: str | None = None,
    project_filter: str | None = None,
    default_library: str = "library1",
) -> list[dict[str, str]]:
    """Parse a lab NextSeq pooling sheet CSV/TSV export (or Illumina run directory) into draft manifest rows."""
    raw_in = Path(sheet_path)
    if raw_in.is_dir():
        p = find_run_sample_sheet(raw_in)
        if fastq_dir is None:
            fastq_dir = p.parent
        if run_id is None:
            if raw_in.name.lower() == "demux" and raw_in.parent.name:
                run_id = sanitize_key(raw_in.parent.name)
            else:
                run_id = sanitize_key(raw_in.name)
    else:
        p = raw_in
    delim = "\t" if p.suffix.lower() in (".tsv", ".txt") else ","
    raw_rows: list[list[str]] = []
    with p.open("r", encoding="utf-8-sig", newline="") as fh:
        for row in csv.reader(fh, delimiter=delim):
            raw_rows.append(row)

    # Locate the header row containing Sample_ID or Sample_Name
    header_idx = None
    for i, row in enumerate(raw_rows):
        norm = [c.strip().lower() for c in row]
        if "sample_id" in norm or "sample_name" in norm or "sample name" in norm:
            header_idx = i
            break
    if header_idx is None:
        raise ValueError(f"Could not find 'Sample_ID' or 'Sample_Name' header row in {p}")

    header = [c.strip().lower() for c in raw_rows[header_idx]]
    id_col = (
        header.index("sample_id")
        if "sample_id" in header
        else header.index("sample_name")
        if "sample_name" in header
        else header.index("sample name")
    )
    proj_col = (
        header.index("sample_project")
        if "sample_project" in header
        else header.index("custom_sample_project")
        if "custom_sample_project" in header
        else None
    )
    notes_col = next((header.index(col) for col in _PIPELINE_NOTES_COLS if col in header), None)

    fastqs: list[Path] = []
    if fastq_dir is not None and fastq_dir.exists():
        fastqs = sorted(
            f
            for f in (list(fastq_dir.glob("*.fastq.gz")) + list(fastq_dir.glob("*.fastq")))
            if not f.name.lower().startswith("undetermined")
        )

    rid = run_id or sanitize_key(p.stem)
    out_rows: list[dict[str, str]] = []

    for row in raw_rows[header_idx + 1 :]:
        if len(row) <= id_col:
            continue
        raw_name = row[id_col].strip()
        if not raw_name or raw_name.lower().startswith("phix"):
            continue
        proj = row[proj_col].strip() if proj_col is not None and proj_col < len(row) else ""
        notes_raw = row[notes_col].strip() if notes_col is not None and notes_col < len(row) else ""
        notes = parse_pipeline_notes(notes_raw)
        if project_filter and project_filter.lower() not in (raw_name + " " + proj + " " + notes_raw).lower():
            continue

        assay, channel, rep, cond = _guess_metadata_from_sample_name(raw_name)
        lib = default_library
        merge_mode = "sum"

        if _REPEAT_TAG_RE.search(raw_name):
            merge_mode = "separate_rep"
        elif _RESEQ_TAG_RE.search(raw_name):
            merge_mode = "sum"

        if notes:
            if "library" in notes:
                lib = notes["library"].replace("+", ";")
            if "assay" in notes:
                assay = notes["assay"]
            if "condition" in notes:
                cond = notes["condition"]
            if "channel" in notes:
                channel = notes["channel"]
            elif "bin" in notes:
                channel = notes["bin"]
            if "rep" in notes or "replicate" in notes:
                rep_s = notes.get("rep") or notes.get("replicate", "")
                if rep_s.isdigit():
                    rep = int(rep_s)
            if "merge_mode" in notes and notes["merge_mode"].lower() in ("sum", "separate_rep"):
                merge_mode = notes["merge_mode"].lower()
            elif "repeat_of" in notes:
                merge_mode = "separate_rep"
            elif "reseq_of" in notes:
                merge_mode = "sum"

        clean_prefix = sanitize_key(raw_name).lower()

        r1_match, r2_match = "", ""
        if fastqs:
            cands = [f for f in fastqs if clean_prefix in sanitize_key(f.name).lower()]
            r1s = [f for f in cands if "_r1" in f.name.lower()]
            r2s = [f for f in cands if "_r2" in f.name.lower()]
            if r1s:
                r1_match = r1s[0].name
            elif cands:
                r1_match = cands[0].name
            if r2s:
                r2_match = r2s[0].name

        out_rows.append(
            {
                "library": lib,
                "assay": assay,
                "condition": cond,
                "replicate": str(rep),
                "channel": channel,
                "run_id": rid,
                "r1": r1_match or f"TODO_{sanitize_key(raw_name)}_R1.fastq.gz",
                "r2": r2_match,
                "merge_mode": merge_mode,
                "sample_id": sanitize_key(f"{rid}__{raw_name}"),
            }
        )

    return out_rows
