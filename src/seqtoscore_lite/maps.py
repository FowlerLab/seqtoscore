"""Barcode-to-variant map loader (subassembly_lite + generic CSV) and standards.csv loader."""

from __future__ import annotations

import csv
from collections import Counter
from dataclasses import dataclass, field
from pathlib import Path
from typing import Iterable

import pandas as pd
from isal import igzip

RC_TRANS = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def revcomp(seq: str) -> str:
    """Return the reverse complement of a DNA string."""
    return seq.translate(RC_TRANS)[::-1]


def _open_text(path: Path):
    if str(path).endswith(".gz"):
        return igzip.open(path, "rt", encoding="utf-8-sig", newline="")
    return path.open("r", encoding="utf-8-sig", newline="")


def _detect_delimiter(path: Path) -> str:
    name = path.name.lower()
    if name.endswith(".tsv") or name.endswith(".tsv.gz"):
        return "\t"
    with _open_text(path) as fh:
        first = fh.readline()
    if "\t" in first and first.count("\t") >= first.count(","):
        return "\t"
    return ","


@dataclass(frozen=True)
class BarcodeTarget:
    """Resolved target for a known barcode sequence."""

    source: str  # "library" | "standard" | "negative_control" | "wt_control"
    library: str  # library name or "__standards__"
    raw_variant: str
    map_barcode: str  # canonical barcode as stored in the map
    collision: bool = False


@dataclass
class BarcodeRegistry:
    """Unified collection of one or more library maps + optional standards.csv."""

    library_maps: dict[str, pd.DataFrame] = field(default_factory=dict)
    standards_df: pd.DataFrame = field(
        default_factory=lambda: pd.DataFrame(columns=["barcode", "name", "role"])
    )
    standards_assigned: dict[str, dict[str, float]] = field(default_factory=dict)
    cross_library_collisions: set[str] = field(default_factory=set)
    std_library_collisions: set[str] = field(default_factory=set)

    @property
    def library_names(self) -> list[str]:
        return list(self.library_maps.keys())

    @property
    def barcode_length_counts(self) -> dict[int, int]:
        counts: Counter[int] = Counter()
        for df in self.library_maps.values():
            counts.update(df["barcode"].str.len().tolist())
        if len(self.standards_df):
            counts.update(self.standards_df["barcode"].str.len().tolist())
        return dict(sorted(counts.items()))

    @property
    def primary_barcode_length(self) -> int:
        lc = self.barcode_length_counts
        if not lc:
            raise ValueError("No barcodes loaded in registry")
        return max(lc.items(), key=lambda kv: kv[1])[0]

    def library_barcode_set(self, libraries: Iterable[str] | None = None, orient: str = "fwd") -> set[str]:
        libs = list(self.library_maps.keys()) if libraries is None else list(libraries)
        out: set[str] = set()
        for lib in libs:
            bcs = self.library_maps[lib]["barcode"]
            if orient == "revcomp":
                out.update(revcomp(b) for b in bcs)
            else:
                out.update(bcs)
        return out

    def standards_barcode_set(self, orient: str = "fwd") -> set[str]:
        if not len(self.standards_df):
            return set()
        bcs = self.standards_df["barcode"]
        if orient == "revcomp":
            return {revcomp(b) for b in bcs}
        return set(bcs)

    def assigned_standards_for(self, assay: str) -> dict[str, float]:
        """Look up assigned standard values for any assay (supports aliases and generic `*` column)."""
        if not self.standards_assigned:
            return {}
        key = assay.strip().lower()
        cands = [key]
        if key.startswith("labelseq_"):
            cands.append(key[len("labelseq_") :])
        else:
            cands.append(f"labelseq_{key}")
        if key in ("sortseq", "vampseq", "multistep"):
            cands.extend(["sortseq", "vampseq", "multistep"])
        cands.append("*")
        for c in cands:
            if c in self.standards_assigned and self.standards_assigned[c]:
                return self.standards_assigned[c]
        return {}

    def build_lookup(
        self,
        *,
        libraries: Iterable[str] | None = None,
        lib_orientation: str = "fwd",
        std_orientation: str = "fwd",
        drop_cross_library_collisions: bool = True,
    ) -> dict[str, BarcodeTarget]:
        """Build O(1) read-orientation barcode -> BarcodeTarget lookup dictionary.

        Reads matching a barcode in `standards.csv` are tagged with `library="__standards__"`
        so they can be attached to every library scored from the FASTQ.
        """
        libs = (
            list(self.library_maps.keys())
            if libraries is None or "*" in libraries
            else list(libraries)
        )
        missing = [lib for lib in libs if lib not in self.library_maps]
        if missing:
            raise KeyError(
                f"Requested library map(s) {missing} not loaded; available: {self.library_names}"
            )

        lookup: dict[str, BarcodeTarget] = {}
        seen_in_multi_lib: set[str] = set()

        for lib in libs:
            df = self.library_maps[lib]
            for bc, var, coll in zip(
                df["barcode"], df["raw_variant"], df["collision"]
            ):
                key = revcomp(bc) if lib_orientation == "revcomp" else bc
                if key in lookup:
                    # Same barcode mapped in multiple entries/libraries -> collision
                    seen_in_multi_lib.add(key)
                    prev = lookup[key]
                    if prev.library != lib or prev.raw_variant != var:
                        lookup[key] = BarcodeTarget(
                            source=prev.source,
                            library=prev.library,
                            raw_variant=prev.raw_variant,
                            map_barcode=prev.map_barcode,
                            collision=True,
                        )
                    continue
                lookup[key] = BarcodeTarget(
                    source="library",
                    library=lib,
                    raw_variant=var,
                    map_barcode=bc,
                    collision=bool(coll),
                )

        if drop_cross_library_collisions and seen_in_multi_lib:
            for key in seen_in_multi_lib:
                if key in lookup and lookup[key].collision:
                    del lookup[key]

        # Attach standards (checked for collisions with library barcodes)
        if len(self.standards_df):
            for bc, name, role in zip(
                self.standards_df["barcode"],
                self.standards_df["name"],
                self.standards_df["role"],
            ):
                key = revcomp(bc) if std_orientation == "revcomp" else bc
                if key in lookup:
                    # Collision between standard and library barcode -> drop to stay clean
                    del lookup[key]
                    continue
                lookup[key] = BarcodeTarget(
                    source=role,
                    library="__standards__",
                    raw_variant=name,
                    map_barcode=bc,
                    collision=False,
                )

        return lookup


def load_library_map(path: Path, library_name: str | None = None) -> tuple[str, pd.DataFrame]:
    """Load a subassembly_lite (or generic) barcode-to-variant map CSV/TSV(.gz).

    Auto-detects:
      - subassembly_lite softfilter/transl: `upBarcode`/`virtualBarcode` + `aaChanges`/`hgvsp`
      - subassembly_lite filtered: `barcode` + `aaChanges`/`hgvsp`
      - generic map: `barcode` + `variant`
    """
    p = Path(path)
    if not p.exists():
        raise FileNotFoundError(f"Barcode map not found: {p}")

    if library_name is None:
        stem = p.name
        for suf in (".csv.gz", ".tsv.gz", ".csv", ".tsv"):
            if stem.endswith(suf):
                stem = stem[: -len(suf)]
                break
        library_name = stem

    delim = _detect_delimiter(p)
    with _open_text(p) as fh:
        reader = csv.reader(fh, delimiter=delim)
        header = next(reader, None)
        if not header:
            raise ValueError(f"Empty barcode map: {p}")
        cols = [c.strip() for c in header]
        col_idx = {c: i for i, c in enumerate(cols)}
        col_idx_lower = {c.lower(): i for i, c in enumerate(cols)}

        # Barcode column priority: upBarcode > barcode > virtualBarcode
        bc_col = None
        for cand in ("upBarcode", "barcode", "virtualBarcode", "bc"):
            if cand in col_idx:
                bc_col = col_idx[cand]
                break
            if cand.lower() in col_idx_lower:
                bc_col = col_idx_lower[cand.lower()]
                break
        if bc_col is None:
            raise ValueError(
                f"Cannot locate barcode column in {p}; columns={cols}"
            )

        # Variant column priority: aaChanges > variant > hgvsp > aaChangeHGVS
        var_col = None
        for cand in ("aaChanges", "variant", "hgvsp", "aaChangeHGVS", "geno"):
            if cand in col_idx:
                var_col = col_idx[cand]
                break
            if cand.lower() in col_idx_lower:
                var_col = col_idx_lower[cand.lower()]
                break
        if var_col is None:
            raise ValueError(
                f"Cannot locate variant column in {p}; columns={cols}"
            )

        coll_col = col_idx.get("collision", col_idx_lower.get("collision"))
        size_col = col_idx.get("size", col_idx_lower.get("size"))

        barcodes: list[str] = []
        variants: list[str] = []
        softfilter_collisions: list[bool] = []
        sizes: list[int] = []

        for row in reader:
            if not row or len(row) <= max(bc_col, var_col):
                continue
            bc = row[bc_col].strip().upper()
            if not bc:
                continue
            var = row[var_col].strip()
            coll_raw = row[coll_col].strip().lower() if coll_col is not None and coll_col < len(row) else ""
            is_sf_coll = coll_raw in ("collision", "true", "1", "yes")
            sz = 0
            if size_col is not None and size_col < len(row):
                try:
                    sz = int(float(row[size_col]))
                except ValueError:
                    sz = 0
            barcodes.append(bc)
            variants.append(var)
            softfilter_collisions.append(is_sf_coll)
            sizes.append(sz)

    df = pd.DataFrame(
        {
            "barcode": barcodes,
            "raw_variant": variants,
            "collision": False,
            "softfilter_collision": softfilter_collisions,
            "size": sizes,
        }
    )

    # Mark ONLY true unresolved duplicate barcodes (>1 distinct variant in this map) as collisions.
    # Pre-resolved dominant-cluster tags (`collision="collision"` on unique-barcode rows in
    # subassembly-lite/pacybara `*_softfilter.csv.gz`) stay in `softfilter_collision` and are kept
    # by default unless `filters.drop_softfilter_collisions=True`.
    if len(df):
        vc = df.groupby("barcode")["raw_variant"].nunique()
        multi_bcs = set(vc[vc > 1].index)
        if multi_bcs:
            df.loc[df["barcode"].isin(multi_bcs), "collision"] = True
        # Deduplicate exact (barcode, raw_variant) rows, keeping max size
        df = (
            df.sort_values("size", ascending=False)
            .drop_duplicates(subset=["barcode", "raw_variant"], keep="first")
            .reset_index(drop=True)
        )

    return library_name, df


def load_standards(path: Path) -> tuple[pd.DataFrame, dict[str, dict[str, float]]]:
    """Load separate standards.csv defining spike-in standard and control barcodes.

    Accepted schemas:
      Wide: barcode, name (or variant), [role], [activity_assigned], [abundance_assigned], ...
      Tidy: barcode, name (or variant), [role], assay, assigned_value
    """
    p = Path(path)
    if not p.exists():
        raise FileNotFoundError(f"Standards file not found: {p}")

    delim = _detect_delimiter(p)
    df = pd.read_csv(p, sep=delim)
    df.columns = [str(c).strip() for c in df.columns]
    lower_map = {c.lower(): c for c in df.columns}

    bc_col = lower_map.get("barcode") or lower_map.get("bc")
    name_col = (
        lower_map.get("name")
        or lower_map.get("variant")
        or lower_map.get("standard")
        or lower_map.get("aa_construct")
        or lower_map.get("aachanges")
    )
    if bc_col is None or name_col is None:
        raise ValueError(
            f"standards.csv ({p}) requires 'barcode' and 'name' (or 'variant'/'aa_construct') columns; got {list(df.columns)}"
        )

    role_col = lower_map.get("role")
    assigned_by_assay: dict[str, dict[str, float]] = {}

    def _norm_std_name(raw_nm: Any) -> str:
        nm = str(raw_nm).strip()
        # Suffix every spike-in standard with `_std` (unless already suffixed)
        # so standards never merge into endogenous library variants (e.g., WT, Y1018F, R1027C).
        if nm.upper() == "WT":
            return "WT_std"
        if not nm.lower().endswith("_std"):
            return f"{nm}_std"
        return nm

    def _infer_role(name: str, raw_role: str) -> str:
        r = raw_role.strip().lower()
        if r in ("standard", "negative_control", "wt_control"):
            return r
        nl = name.lower()
        if "empty_vector" in nl or "novar" in nl or "neg" in nl:
            return "negative_control"
        return "standard"

    if "assay" in lower_map and ("assigned_value" in lower_map or "assigned" in lower_map):
        assay_col = lower_map["assay"]
        val_col = lower_map.get("assigned_value") or lower_map["assigned"]
        for _, row in df.iterrows():
            nm = _norm_std_name(row[name_col])
            assay = str(row[assay_col]).strip().lower()
            val = pd.to_numeric(row[val_col], errors="coerce")
            if assay and pd.notna(val):
                assigned_by_assay.setdefault(assay, {})[nm] = float(val)
    else:
        # Wide format: <assay>_assigned, assigned_<assay>, or generic assigned / assigned_value
        for col in df.columns:
            cl = col.lower()
            assay_name = None
            if cl in ("assigned", "assigned_value"):
                assay_name = "*"
            elif cl.endswith("_assigned"):
                assay_name = cl[: -len("_assigned")]
            elif cl.startswith("assigned_"):
                assay_name = cl[len("assigned_") :]
            if assay_name:
                for _, row in df.iterrows():
                    nm = _norm_std_name(row[name_col])
                    val = pd.to_numeric(row[col], errors="coerce")
                    if pd.notna(val):
                        assigned_by_assay.setdefault(assay_name, {})[nm] = float(val)

    out_rows = []
    seen: set[str] = set()
    for _, row in df.iterrows():
        bc = str(row[bc_col]).strip().upper()
        if not bc or bc == "NAN" or bc in seen:
            continue
        seen.add(bc)
        nm = _norm_std_name(row[name_col])
        raw_role = "" if role_col is None or pd.isna(row[role_col]) else str(row[role_col])
        out_rows.append({"barcode": bc, "name": nm, "role": _infer_role(nm, raw_role)})

    std_df = pd.DataFrame(out_rows, columns=["barcode", "name", "role"])
    return std_df, assigned_by_assay


def load_registry(
    map_specs: dict[str, Path] | list[tuple[str | None, Path]],
    standards_path: Path | None = None,
) -> BarcodeRegistry:
    """Load one or more library maps and optional standards.csv into a BarcodeRegistry."""
    reg = BarcodeRegistry()
    items = map_specs.items() if isinstance(map_specs, dict) else map_specs

    bc_to_libs: dict[str, set[str]] = {}
    for lib_name, path in items:
        resolved_name, df = load_library_map(Path(path), library_name=lib_name)
        if resolved_name in reg.library_maps:
            raise ValueError(f"Duplicate library map name: {resolved_name!r}")
        reg.library_maps[resolved_name] = df
        for bc in df["barcode"].unique():
            bc_to_libs.setdefault(bc, set()).add(resolved_name)

    reg.cross_library_collisions = {bc for bc, libs in bc_to_libs.items() if len(libs) > 1}

    if standards_path is not None:
        std_df, assigned = load_standards(Path(standards_path))
        reg.standards_df = std_df
        reg.standards_assigned = assigned
        all_lib_bcs = set(bc_to_libs.keys())
        all_lib_bcs_rc = {revcomp(b) for b in all_lib_bcs}
        std_bcs = set(std_df["barcode"])
        reg.std_library_collisions = (std_bcs & all_lib_bcs) | (std_bcs & all_lib_bcs_rc)

    return reg


def parse_map_arg(spec: str) -> tuple[str | None, Path]:
    """Parse CLI `--map` spec: either `path.csv.gz` or `libname=path.csv.gz`."""
    if "=" in spec:
        name, path_str = spec.split("=", 1)
        if name.strip() and not Path(spec).exists():
            return name.strip(), Path(path_str.strip())
    return None, Path(spec.strip())
