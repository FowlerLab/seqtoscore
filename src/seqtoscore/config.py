"""Configuration and experiment manifest dataclasses + YAML/CSV loaders."""

from __future__ import annotations

import csv
import re
from dataclasses import asdict, dataclass, field
from pathlib import Path
from typing import Any

import yaml

# Canonical assay presets (easily overridden or extended in config.yaml)
DEFAULT_ASSAYS: dict[str, dict[str, Any]] = {
    "labelseq_activity": {
        "numerator": "pEM1",
        "denominator": "E40",
        "numerator_aliases": ["pem1", "pERK"],
        "denominator_aliases": ["e40", "ERK"],
        "scorer": "ratio",
        "normalize_to": "wt",
        "barcode_agg": "mean",
        "exclude_truncating": False,
    },
    "labelseq_abundance": {
        "numerator": "Flag",
        "denominator": "HT",
        "numerator_aliases": ["FLAG", "flag"],
        "denominator_aliases": ["Halo", "halo", "HaloTag", "halotag", "ht"],
        "scorer": "ratio",
        "normalize_to": "wt",
        "barcode_agg": "mean",
        "exclude_truncating": False,
    },
    "labelseq_interaction": {
        "numerator": "Strep",
        "denominator": "Flag",
        "numerator_aliases": ["strep", "STREP"],
        "denominator_aliases": ["FLAG", "flag"],
        "scorer": "ratio",
        "normalize_to": "wt",
        "barcode_agg": "mean",
        "exclude_truncating": False,
    },
    "sortseq": {
        "channels": ["Q1", "Q2", "Q3", "Q4"],
        "bin_weights": [0.25, 0.50, 0.75, 1.00],
        "channel_aliases": {
            "bin1": "Q1", "bin2": "Q2", "bin3": "Q3", "bin4": "Q4",
            "b1": "Q1", "b2": "Q2", "b3": "Q3", "b4": "Q4",
        },
        "scorer": "weighted_bin",
        "normalize_to": "wt_nonsense",
        "barcode_agg": "mean",
        "exclude_truncating": False,
    },
    "growth": {
        "numerator": "selected",
        "denominator": "input",
        "numerator_aliases": ["TPn", "T1", "Halo", "HT", "treated", "out"],
        "denominator_aliases": ["T0", "gDNA", "control", "NOBlocker", "in"],
        "scorer": "enrich2",  # auto-dispatches: 2 channels -> enrich2_ratio; >=3 -> enrich2_wls
        "logr_method": "wt",
        "pseudocount": 0.5,
        "normalize_to": "wt",
        "barcode_agg": "mean",
        "exclude_truncating": False,
    },
    "count_only": {
        "scorer": "count_only",
        "normalize_to": "none",
        "barcode_agg": "mean",
        "exclude_truncating": False,
    },
}

# Backwards-compatible short/legacy assay aliases resolved transparently in get_assay_config()
ASSAY_ALIASES: dict[str, str] = {
    "activity": "labelseq_activity",
    "abundance": "labelseq_abundance",
    "interaction": "labelseq_interaction",
    "vampseq": "sortseq",
    "multistep": "sortseq",
    "growth_wls": "growth",
}


def sanitize_key(text: str) -> str:
    """Convert arbitrary label into a clean filesystem-safe key."""
    cleaned = re.sub(r"[^A-Za-z0-9._-]+", "_", text.strip())
    return cleaned.strip("_") or "unnamed"


@dataclass
class SampleEntry:
    """One FASTQ (R1, optional R2) entry from an experiment manifest."""

    library: str
    assay: str
    condition: str
    replicate: int
    channel: str
    run_id: str
    r1: Path
    r2: Path | None = None
    merge_mode: str = "sum"  # "sum" (re-sequenced deeper) or "separate_rep"
    sample_id: str = ""
    orientation: str = ""  # optional per-sample override: "", "auto", "fwd", "revcomp"

    def __post_init__(self) -> None:
        self.library = self.library.strip()
        self.assay = self.assay.strip()
        self.condition = self.condition.strip() or "No_treatment"
        self.channel = self.channel.strip()
        self.run_id = self.run_id.strip() or "run1"
        self.merge_mode = (self.merge_mode or "sum").strip().lower()
        if self.merge_mode not in ("sum", "separate_rep"):
            raise ValueError(
                f"Invalid merge_mode {self.merge_mode!r}; expected 'sum' or 'separate_rep'"
            )
        if not self.sample_id:
            self.sample_id = sanitize_key(
                f"{self.run_id}__{self.library}__{self.assay}__{self.condition}"
                f"__rep{self.replicate}__{self.channel}"
            )

    @property
    def target_libraries(self) -> list[str]:
        """Libraries represented in this FASTQ ('*' means all loaded maps)."""
        if self.library == "*":
            return ["*"]
        return [tok.strip() for tok in re.split(r"[;|,]", self.library) if tok.strip()]

    @property
    def is_paired(self) -> bool:
        return self.r2 is not None


@dataclass
class AssayConfig:
    """Per-assay channel and scoring configuration."""

    numerator: str = ""
    denominator: str = ""
    numerator_aliases: list[str] = field(default_factory=list)
    denominator_aliases: list[str] = field(default_factory=list)
    channels: list[str] = field(default_factory=list)
    channel_aliases: dict[str, str] = field(default_factory=dict)
    bin_weights: list[float] = field(default_factory=list)
    timepoints: list[float] = field(default_factory=list)
    scorer: str = "ratio"  # "ratio" | "weighted_bin" | "enrich2" | "enrich2_ratio" | "enrich2_wls" | "count_only"
    normalize_to: str = "wt"  # "wt" | "synonymous" | "wt_nonsense" | "none"
    logr_method: str = "wt"  # "wt" | "complete" | "full" (Enrich2 scorers)
    pseudocount: float = 0.5  # Enrich2 log-ratio pseudocount
    barcode_agg: str = "mean"  # "mean" | "median"
    exclude_truncating: bool = False

    def channel_order(self) -> list[str]:
        """Return ordered canonical channel names for this assay."""
        if self.channels:
            return list(self.channels)
        out = []
        if self.numerator:
            out.append(self.numerator)
        if self.denominator and self.denominator not in out:
            out.append(self.denominator)
        return out

    def resolve_channel(self, raw_channel: str) -> str:
        """Normalize channel aliases (e.g. Halo -> HT, FLAG -> Flag, bin1 -> Q1)."""
        ch = raw_channel.strip()
        ch_low = ch.lower()
        for alias, target in self.channel_aliases.items():
            if ch_low == alias.lower():
                return target
        for c in self.channels:
            if ch_low == c.lower():
                return c
        if self.numerator and (
            ch == self.numerator
            or ch_low == self.numerator.lower()
            or ch_low in {a.lower() for a in self.numerator_aliases}
        ):
            return self.numerator
        if self.denominator and (
            ch == self.denominator
            or ch_low == self.denominator.lower()
            or ch_low in {a.lower() for a in self.denominator_aliases}
        ):
            return self.denominator
        return ch


@dataclass
class ExtractConfig:
    """FASTQ barcode extraction & paired-end consensus parameters."""

    mode: str = "auto"  # auto | direct_overlap | fixed_offset | flank_anchor | overlap_merge | single_end
    orientation: str = "auto"  # auto | fwd | revcomp (for library maps)
    standards_orientation: str = "auto"  # auto | fwd | revcomp (for standards.csv)
    r1_offset: int | None = None
    r2_offset: int | None = None
    barcode_len: int | None = None
    flank_5p: str | None = None
    flank_3p: str | None = None
    max_flank_mismatch: int = 1
    min_base_q: int = 20
    min_mean_q: int = 25
    max_mismatch: int = 0  # 0 = exact barcode match; 1 = unambiguous 1-bp Hamming rescue
    reject_equal_q_conflict: bool = True
    min_overlap: int = 10


@dataclass
class FilterConfig:
    """Per-barcode and per-variant QC filtering thresholds."""

    drop_collisions: bool = True  # drop true unresolved multi-variant / cross-library collisions
    drop_softfilter_collisions: bool = False  # keep pre-resolved dominant-cluster softfilter tags by default
    min_count: int = 10
    min_freq: float = 0.0
    outlier_enabled: bool = True
    outlier_sd: float = 2.5
    outlier_min_reps: int = 2
    outlier_direction: str = "upper_only"  # "upper_only" | "two_sided"
    min_mean_barcodes: float = 5.0
    min_reps: int = 2  # min scored replicates per variant (auto-clamped to 1 for 1-rep cells)
    exempt_standards_from_bc_cutoff: bool = True


@dataclass
class ErrorConfig:
    """Uncertainty / confidence interval estimation configuration."""

    model: str = "auto"  # "auto" (enrich2_rml when per-rep SEs exist, else replicate_t) | "replicate_t" | "enrich2_rml"
    alpha: float = 0.05  # 95% CI


@dataclass
class CalibrationConfig:
    """Optional standardization, gain correction, classification, and negative-control thresholds."""

    standard_curve_enabled: str = "auto"  # "auto" | "true" | "false"
    standard_curve_fit: str = "auto"  # "auto" (through_origin for positive ratios, linear for sortseq/log) | "through_origin" | "linear"
    skip_standard_curve: list[dict[str, str]] = field(default_factory=list)
    gain_correction_enabled: str = "false"  # "false" | "auto"
    gain_max_dev_log2: float = 0.5
    gain_min_snr: float = 1.0
    gain_min_variants: int = 500
    classification_enabled: bool = True
    classification_lower_pct: float = 2.5
    classification_upper_pct: float = 97.5
    classification_null_class: str = "synonymous"
    ev_threshold_enabled: str = "auto"  # "auto" | "true" | "false"
    ev_control_name: str = "empty_vector_std"
    ev_boot_k: int = 10
    ev_boot_n: int = 500
    ev_n_seeds: int = 200
    ev_pct: float = 2.5
    ev_min_barcodes: int = 10


VALID_EXPERIMENT_STATUSES = ("active", "canonical", "superseded", "test")


@dataclass
class ExperimentConfig:
    """Human-readable experiment metadata recorded in provenance.json and the central catalog."""

    id: str = ""  # defaults to workspace directory name (e.g. 20261118_sbg_RET_SB1_abundance_HSP90i)
    owner: str = ""  # username or initials of person who ran the pipeline (defaults to current user)
    description: str = ""
    status: str = "active"  # active | canonical | superseded | test
    tags: list[str] = field(default_factory=list)

    def __post_init__(self) -> None:
        self.status = (self.status or "active").strip().lower()
        if self.status not in VALID_EXPERIMENT_STATUSES:
            raise ValueError(
                f"Invalid experiment.status {self.status!r}; expected one of {VALID_EXPERIMENT_STATUSES}"
            )


def suggest_experiment_dir_name(
    date: str,
    owner: str,
    library: str,
    assay_short: str,
    scope: str = "",
) -> str:
    """Build standardized directory name: <YYYYMMDD>_<owner>_<library>_<assay_short>[_<scope>]."""
    parts = [
        sanitize_key(date),
        sanitize_key(owner),
        sanitize_key(library),
        sanitize_key(assay_short),
    ]
    if scope.strip():
        parts.append(sanitize_key(scope))
    return "_".join(p for p in parts if p)


@dataclass
class PipelineConfig:
    """Top-level configuration for a seqtoscore run."""

    experiment: ExperimentConfig = field(default_factory=ExperimentConfig)
    identity_mode: str = "canonical_protein"  # "canonical_protein" | "raw"
    extract: ExtractConfig = field(default_factory=ExtractConfig)
    filters: FilterConfig = field(default_factory=FilterConfig)
    error: ErrorConfig = field(default_factory=ErrorConfig)
    calibration: CalibrationConfig = field(default_factory=CalibrationConfig)
    assays: dict[str, AssayConfig] = field(default_factory=dict)
    position_offsets: dict[str, int] = field(default_factory=dict)
    position_offset_min_pos: dict[str, int] = field(default_factory=dict)
    exclude_replicates: dict[str, list[int]] = field(default_factory=dict)
    exclude_replicate_reasons: dict[str, str] = field(default_factory=dict)
    cterm_tagged_libraries: list[str] = field(default_factory=list)
    protein_lengths: dict[str, int] = field(default_factory=dict)
    maps: dict[str, str] = field(default_factory=dict)
    standards: str | None = None
    data_dir: str | None = None  # optional base directory for resolving relative manifest FASTQ paths

    def __post_init__(self) -> None:
        # Ensure canonical assays are always populated unless explicitly overridden
        for name, spec in DEFAULT_ASSAYS.items():
            if name not in self.assays:
                self.assays[name] = AssayConfig(**spec)

    def get_assay_config(self, assay: str) -> AssayConfig:
        key = assay.strip().lower()
        for k, v in self.assays.items():
            if k.lower() == key:
                return v
        canon = ASSAY_ALIASES.get(key)
        if canon:
            for k, v in self.assays.items():
                if k.lower() == canon:
                    return v
        raise KeyError(
            f"Unknown assay {assay!r}. Built-in assays: {sorted(DEFAULT_ASSAYS)}. "
            "Or define custom channels under 'assays:' in config.yaml."
        )

    def should_skip_standard_curve(self, library: str, assay: str) -> bool:
        lib_l, assay_l = library.lower(), assay.lower()
        assay_cands = {assay_l, ASSAY_ALIASES.get(assay_l, assay_l)}
        if assay_l.startswith("labelseq_"):
            assay_cands.add(assay_l[len("labelseq_") :])
        for item in self.calibration.skip_standard_curve:
            if (
                str(item.get("library", "")).lower() == lib_l
                and str(item.get("assay", "")).lower() in assay_cands
            ):
                return True
        return False

    def is_cterm_tagged(self, library: str) -> bool:
        return library.lower() in {x.lower() for x in self.cterm_tagged_libraries}

    def position_offset_for(self, library: str, assay: str = "") -> tuple[int, int]:
        """Return (offset, min_pos) for a library/assay (min_pos defaults to 1)."""
        offset = self.position_offsets.get(
            library, self.position_offsets.get(f"{library}:{assay}", 0)
        )
        min_pos = self.position_offset_min_pos.get(
            library, self.position_offset_min_pos.get(f"{library}:{assay}", 1)
        )
        return int(offset), int(min_pos)

    def excluded_replicates_for(
        self,
        library: str,
        assay: str = "",
        condition: str = "",
        cell_name: str = "",
    ) -> set[int]:
        """Return replicate IDs explicitly excluded for a cell/library via config.yaml."""
        out: set[int] = set()
        if not self.exclude_replicates:
            return out
        cands = {
            "*",
            library.lower(),
            f"{library}:{assay}".lower(),
            f"{library}:{assay}:{condition}".lower(),
            cell_name.lower(),
        }
        for key, reps in self.exclude_replicates.items():
            if str(key).strip().lower() in cands:
                for r in reps:
                    out.add(int(r))
        return out

    def excluded_replicate_reason_for(
        self,
        library: str,
        assay: str = "",
        condition: str = "",
        cell_name: str = "",
        rep: int | None = None,
    ) -> str:
        """Return human-readable exclusion rationale from config.exclude_replicate_reasons, if configured."""
        if not self.exclude_replicate_reasons:
            return ""
        lookup = {str(k).strip().lower(): str(v).strip() for k, v in self.exclude_replicate_reasons.items() if str(v or "").strip()}
        cands: list[str] = []
        if rep is not None:
            r = int(rep)
            cands.extend([
                f"{cell_name}:rep{r}".lower(),
                f"{cell_name}:{r}".lower(),
                f"{library}:{assay}:{condition}:rep{r}".lower(),
                f"{library}:{assay}:rep{r}".lower(),
                f"{library}:rep{r}".lower(),
                f"rep{r}",
                str(r),
            ])
        cands.extend([
            cell_name.lower(),
            f"{library}:{assay}:{condition}".lower(),
            f"{library}:{assay}".lower(),
            library.lower(),
            "*",
        ])
        for c in cands:
            if c and c in lookup:
                return lookup[c]
        return ""

    def to_dict(self) -> dict[str, Any]:
        return asdict(self)


def _parse_exclude_replicates(raw_val: Any) -> dict[str, list[int]]:
    """Accept either `[3]` (global wildcard '*') or `{cell_or_lib: [3, ...]}`."""
    if not raw_val:
        return {}
    if isinstance(raw_val, (list, tuple)):
        return {"*": [int(x) for x in raw_val]}
    if isinstance(raw_val, dict):
        out: dict[str, list[int]] = {}
        for k, v in raw_val.items():
            if isinstance(v, (list, tuple)):
                out[str(k)] = [int(x) for x in v]
            elif v is not None:
                out[str(k)] = [int(v)]
        return out
    raise ValueError(f"exclude_replicates must be a list or mapping, got {type(raw_val).__name__}")


def load_config(path: Path | None) -> PipelineConfig:
    """Load a YAML PipelineConfig, returning defaults if path is None."""
    if path is None:
        return PipelineConfig()
    raw = yaml.safe_load(Path(path).read_text(encoding="utf-8")) or {}
    if not isinstance(raw, dict):
        raise ValueError(f"Config file {path} must contain a YAML mapping")

    assays: dict[str, AssayConfig] = {}
    for k, v in (raw.get("assays") or {}).items():
        assays[k] = AssayConfig(**v)

    return PipelineConfig(
        experiment=ExperimentConfig(**(raw.get("experiment") or {})),
        identity_mode=str(raw.get("identity_mode", "canonical_protein")),
        extract=ExtractConfig(**(raw.get("extract") or {})),
        filters=FilterConfig(**(raw.get("filters") or {})),
        error=ErrorConfig(**(raw.get("error") or {})),
        calibration=CalibrationConfig(**(raw.get("calibration") or {})),
        assays=assays,
        position_offsets={
            str(k): int(v) for k, v in (raw.get("position_offsets") or {}).items()
        },
        position_offset_min_pos={
            str(k): int(v) for k, v in (raw.get("position_offset_min_pos") or {}).items()
        },
        exclude_replicates=_parse_exclude_replicates(raw.get("exclude_replicates")),
        exclude_replicate_reasons={
            str(k): str(v) for k, v in (raw.get("exclude_replicate_reasons") or {}).items() if v is not None
        },
        cterm_tagged_libraries=[str(x) for x in (raw.get("cterm_tagged_libraries") or [])],
        protein_lengths={
            str(k): int(v) for k, v in (raw.get("protein_lengths") or {}).items()
        },
        maps={str(k): str(v) for k, v in (raw.get("maps") or {}).items()},
        standards=raw.get("standards"),
        data_dir=raw.get("data_dir"),
    )


def save_config(cfg: PipelineConfig, path: Path) -> None:
    """Write a PipelineConfig to YAML."""
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(
        yaml.safe_dump(cfg.to_dict(), sort_keys=False, default_flow_style=False),
        encoding="utf-8",
    )


def load_manifest(manifest_path: Path, data_dir: Path | None = None) -> list[SampleEntry]:
    """Load an experiment manifest CSV or YAML file.

    Required columns: library, assay, condition, replicate, channel, run_id, r1
    Optional columns: r2, merge_mode, sample_id
    """
    path = Path(manifest_path)
    base_dir = Path(data_dir) if data_dir is not None else path.parent

    if path.suffix.lower() in (".yaml", ".yml"):
        raw = yaml.safe_load(path.read_text(encoding="utf-8"))
        rows = raw.get("samples", raw) if isinstance(raw, dict) else raw
        if not isinstance(rows, list):
            raise ValueError(f"YAML manifest {path} must be a list or contain a 'samples' list")
    else:
        delimiter = "\t" if path.suffix.lower() in (".tsv", ".txt") else ","
        with path.open("r", encoding="utf-8-sig", newline="") as fh:
            reader = csv.DictReader(fh, delimiter=delimiter)
            rows = list(reader)

    if not rows:
        raise ValueError(f"Manifest {path} contains no sample rows")

    required = {"library", "assay", "replicate", "channel", "r1"}
    entries: list[SampleEntry] = []
    seen_ids: dict[str, tuple[str, Path, Path | None]] = {}

    for idx, row in enumerate(rows, start=1):
        norm = {str(k).strip().lower(): ("" if v is None else str(v).strip()) for k, v in row.items() if k is not None}
        if not any(norm.values()):
            continue
        missing = [c for c in sorted(required) if not norm.get(c)]
        if missing:
            raise ValueError(f"Manifest row {idx} missing required column(s): {missing}")

        r1_raw = norm["r1"]
        r1 = Path(r1_raw) if Path(r1_raw).is_absolute() else (base_dir / r1_raw)
        r2_raw = norm.get("r2", "")
        r2 = (
            None
            if not r2_raw or r2_raw.lower() in ("na", "none", "null")
            else (Path(r2_raw) if Path(r2_raw).is_absolute() else (base_dir / r2_raw))
        )

        entry = SampleEntry(
            library=norm["library"],
            assay=norm["assay"],
            condition=norm.get("condition") or "No_treatment",
            replicate=int(norm["replicate"]),
            channel=norm["channel"],
            run_id=norm.get("run_id") or "run1",
            r1=r1,
            r2=r2,
            merge_mode=norm.get("merge_mode") or "sum",
            sample_id=norm.get("sample_id") or "",
            orientation=norm.get("orientation") or "",
        )
        # Allow identical sample_id when pointing to the exact same FASTQ + library
        # (e.g. a shared control / TP0 referenced by multiple conditions), so Stage 1
        # counts that FASTQ once and shares the cache file.
        sig = (entry.library, entry.r1, entry.r2)
        if entry.sample_id in seen_ids and seen_ids[entry.sample_id] != sig:
            entry.sample_id = f"{entry.sample_id}_{idx}"
        seen_ids[entry.sample_id] = sig
        entries.append(entry)

    return entries
