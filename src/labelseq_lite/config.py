"""Configuration and experiment manifest dataclasses + YAML/CSV loaders."""

from __future__ import annotations

import csv
import re
from dataclasses import asdict, dataclass, field
from pathlib import Path
from typing import Any

import yaml

# Canonical assay defaults (easily overridden or extended in config.yaml)
DEFAULT_ASSAYS: dict[str, dict[str, Any]] = {
    "activity": {
        "numerator": "pEM1",
        "denominator": "E40",
        "numerator_aliases": ["pem1", "pERK"],
        "denominator_aliases": ["e40", "ERK"],
        "scorer": "ratio",
        "normalize_to": "wt",
        "barcode_agg": "mean",
        "exclude_truncating": False,
    },
    "abundance": {
        "numerator": "Flag",
        "denominator": "HT",
        "numerator_aliases": ["FLAG", "flag"],
        "denominator_aliases": ["Halo", "halo", "HaloTag", "halotag", "ht"],
        "scorer": "ratio",
        "normalize_to": "wt",
        "barcode_agg": "mean",
        "exclude_truncating": False,
    },
    "interaction": {
        "numerator": "Strep",
        "denominator": "Flag",
        "numerator_aliases": ["strep", "STREP"],
        "denominator_aliases": ["FLAG", "flag"],
        "scorer": "ratio",
        "normalize_to": "wt",
        "barcode_agg": "mean",
        "exclude_truncating": False,
    },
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

    numerator: str
    denominator: str
    numerator_aliases: list[str] = field(default_factory=list)
    denominator_aliases: list[str] = field(default_factory=list)
    scorer: str = "ratio"
    normalize_to: str = "wt"  # "wt" | "synonymous" | "none"
    barcode_agg: str = "mean"  # "mean" | "median"
    exclude_truncating: bool = False

    def resolve_channel(self, raw_channel: str) -> str:
        """Normalize channel aliases (e.g. Halo -> HT, FLAG -> Flag)."""
        ch = raw_channel.strip()
        if ch == self.numerator or ch.lower() in {a.lower() for a in self.numerator_aliases} or ch.lower() == self.numerator.lower():
            return self.numerator
        if ch == self.denominator or ch.lower() in {a.lower() for a in self.denominator_aliases} or ch.lower() == self.denominator.lower():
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

    drop_collisions: bool = True
    min_count: int = 10
    min_freq: float = 0.0
    outlier_enabled: bool = True
    outlier_sd: float = 2.5
    outlier_min_reps: int = 2
    outlier_direction: str = "upper_only"  # "upper_only" | "two_sided"
    min_mean_barcodes: float = 5.0
    exempt_standards_from_bc_cutoff: bool = True


@dataclass
class ErrorConfig:
    """Uncertainty / confidence interval estimation configuration."""

    model: str = "replicate_t"
    alpha: float = 0.05  # 95% CI


@dataclass
class CalibrationConfig:
    """Optional standardization, gain correction, classification, and negative-control thresholds."""

    standard_curve_enabled: str = "auto"  # "auto" | "true" | "false"
    standard_curve_fit: str = "through_origin"  # "through_origin" | "linear"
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


@dataclass
class PipelineConfig:
    """Top-level configuration for a labelseq-lite run."""

    identity_mode: str = "canonical_protein"  # "canonical_protein" | "raw"
    extract: ExtractConfig = field(default_factory=ExtractConfig)
    filters: FilterConfig = field(default_factory=FilterConfig)
    error: ErrorConfig = field(default_factory=ErrorConfig)
    calibration: CalibrationConfig = field(default_factory=CalibrationConfig)
    assays: dict[str, AssayConfig] = field(default_factory=dict)
    position_offsets: dict[str, int] = field(default_factory=dict)
    cterm_tagged_libraries: list[str] = field(default_factory=list)
    protein_lengths: dict[str, int] = field(default_factory=dict)
    maps: dict[str, str] = field(default_factory=dict)
    standards: str | None = None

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
        raise KeyError(
            f"Unknown assay {assay!r}. Define its numerator/denominator channels under 'assays:' in config.yaml."
        )

    def should_skip_standard_curve(self, library: str, assay: str) -> bool:
        lib_l, assay_l = library.lower(), assay.lower()
        for item in self.calibration.skip_standard_curve:
            if (
                str(item.get("library", "")).lower() == lib_l
                and str(item.get("assay", "")).lower() == assay_l
            ):
                return True
        return False

    def is_cterm_tagged(self, library: str) -> bool:
        return library.lower() in {x.lower() for x in self.cterm_tagged_libraries}

    def to_dict(self) -> dict[str, Any]:
        return asdict(self)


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
        identity_mode=str(raw.get("identity_mode", "canonical_protein")),
        extract=ExtractConfig(**(raw.get("extract") or {})),
        filters=FilterConfig(**(raw.get("filters") or {})),
        error=ErrorConfig(**(raw.get("error") or {})),
        calibration=CalibrationConfig(**(raw.get("calibration") or {})),
        assays=assays,
        position_offsets={
            str(k): int(v) for k, v in (raw.get("position_offsets") or {}).items()
        },
        cterm_tagged_libraries=[str(x) for x in (raw.get("cterm_tagged_libraries") or [])],
        protein_lengths={
            str(k): int(v) for k, v in (raw.get("protein_lengths") or {}).items()
        },
        maps={str(k): str(v) for k, v in (raw.get("maps") or {}).items()},
        standards=raw.get("standards"),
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
    seen_ids: set[str] = set()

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
        )
        if entry.sample_id in seen_ids:
            entry.sample_id = f"{entry.sample_id}_{idx}"
        seen_ids.add(entry.sample_id)
        entries.append(entry)

    return entries
