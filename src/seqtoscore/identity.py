"""Canonical protein-level variant identity parser (Simon et al., 2026) and raw mode."""

from __future__ import annotations

import re
from dataclasses import dataclass

TOKEN_RE = re.compile(r"^([A-Z*])(\d+)([A-Z*]|-)$")
FS_TOKEN_RE = re.compile(r"^([A-Z*])(\d+)fs$")
INSERTION_RE = re.compile(r"^([A-Z*])(\d+)([A-Z]+)$")

AA3 = {
    "A": "Ala", "R": "Arg", "N": "Asn", "D": "Asp", "C": "Cys", "Q": "Gln",
    "E": "Glu", "G": "Gly", "H": "His", "I": "Ile", "L": "Leu", "K": "Lys",
    "M": "Met", "F": "Phe", "P": "Pro", "S": "Ser", "T": "Thr", "W": "Trp",
    "Y": "Tyr", "V": "Val", "*": "Ter",
}

CATEGORY_MAP = {
    "wild type": "WT",
    "synonymous wild type": "synonymous",
    "missense": "missense",
    "deletion": "3nt deletion",
    "delins_2for1": "3nt deletion",
    "delins_stop": "other",
    "nonsense": "nonsense",
    "frame shift": "frameshift",
    "standard": "standard",
    "negative_control": "negative_control",
    "wt_control": "WT",
    "deletion_multi": "other",
    "multi_change": "other",
    "multi_change_fs": "other",
    "unrecognised": "other",
    "unknown": "unknown",
    "raw": "other",
}


@dataclass(frozen=True)
class CanonicalVariant:
    """Canonicalized variant identity and metadata."""

    variant: str
    hgvs_p: str | None
    mutation_type: str
    variant_category: str
    wt_aa: str | None
    mut_aa: str | None
    position: int | None


def _tok(token: str) -> tuple[str, int, str] | None:
    m = TOKEN_RE.match(token)
    return (m.group(1), int(m.group(2)), m.group(3)) if m else None


def _hgvs_token(wt: str, pos: int, mut: str) -> str:
    if mut == "-":
        return f"{AA3[wt]}{pos}del"
    if mut == "*":
        return f"{AA3[wt]}{pos}Ter"
    if mut == wt:
        return f"{AA3[wt]}{pos}="
    return f"{AA3[wt]}{pos}{AA3[mut]}"


def _shift_pos(pos: int, offset: int, min_pos: int = 1) -> int:
    return pos + offset if (offset and pos >= min_pos) else pos


def _hgvs_part(part: str, offset: int = 0, min_pos: int = 1) -> str | None:
    t = _tok(part)
    if t:
        return _hgvs_token(t[0], _shift_pos(t[1], offset, min_pos), t[2])
    m = FS_TOKEN_RE.match(part)
    if m:
        return f"{AA3[m.group(1)]}{_shift_pos(int(m.group(2)), offset, min_pos)}fs"
    m = INSERTION_RE.match(part)
    if m:
        wt, pos, ins = m.group(1), _shift_pos(int(m.group(2)), offset, min_pos), m.group(3)
        return f"{AA3[wt]}{pos}delins{''.join(AA3[c] for c in ins)}"
    return None


def parse_variant_spec(raw_variant: str | None, source: str = "library") -> tuple[str, tuple]:
    """Parse an `aaChanges` string into `(mutation_type, spec)`.

    Follows canonical protein-consequence rules:
      - Mid-codon 3-nt deletions (`X_n_Y | Z_{n+1}_-`) collapse to `X_n_-` if Y==Z,
        `Z_{n+1}_-` if Y==X, `X_n_Z_{n+1}delins*` (`category="other"`, never collapsed into
        single-codon `nonsense`) if Y==*, else `X_n_Z_{n+1}delinsY`.
      - Synonymous substitutions (`L155L`) stay distinct per-position from `WT`.
      - Failed calls (`""`, `"NA"`, `"nan"`) become `"unknown"` (never folded into WT).
    """
    v = "" if raw_variant is None else str(raw_variant).strip()

    if source in ("standard", "negative_control", "wt_control"):
        return source, ("ctrl", v, source)

    if v in ("WT", "p.=", "wild type") or "_wt" in v.lower():
        return "wild type", ("raw", "WT")
    if v in ("", "nan", "NA", "None"):
        return "unknown", ("raw", "unknown_genotype")
    if v.lower() == "silent":
        return "wild type", ("raw", "WT")
    if "std" in v.lower():
        if "empty_vector" in v.lower() or "novar" in v.lower():
            return "negative_control", ("ctrl", v, "negative_control")
        return "standard", ("ctrl", v, "standard")

    parts = v.split("|")
    if len(parts) == 1:
        t = _tok(v)
        if t:
            wt, pos, mut = t
            if mut == "-":
                return "deletion", ("del", wt, pos)
            if mut == "*":
                return "nonsense", ("nonsense", wt, pos)
            if mut == wt:
                return "synonymous wild type", ("syn", wt, pos)
            return "missense", ("sub", wt, pos, mut)
        m = FS_TOKEN_RE.match(v)
        if m:
            return "frame shift", ("fs", m.group(1), int(m.group(2)))
        return "unrecognised", ("raw", v)

    toks = [_tok(p) for p in parts]

    # Mid-codon 3-nt deletion: substitution at n plus deletion at n+1
    if len(parts) == 2 and all(toks):
        a, b = toks[0], toks[1]
        assert a is not None and b is not None
        for sub, dl in ((a, b), (b, a)):
            if dl[2] == "-" and sub[2] != "-" and dl[1] == sub[1] + 1:
                x, n, y = sub
                z, m_pos = dl[0], dl[1]
                if y == "*":
                    # Keep stop+deletion distinct from single-codon nonsense so mid-codon stop-indel
                    # artifacts (and legacy pacybara +2bp shifted deletions) never contaminate X_n*.
                    return "delins_stop", ("delins2", x, n, z, m_pos, "*")
                if y == z:
                    return "deletion", ("del", x, n)
                if y == x:
                    return "deletion", ("del", z, m_pos)
                return "delins_2for1", ("delins2", x, n, z, m_pos, y)
        if a[2] == "-" and b[2] == "-" and abs(a[1] - b[1]) == 1:
            first, second = sorted((a, b), key=lambda t: t[1])
            return "deletion_multi", ("del2", first[0], first[1], second[0], second[1])

    if all(toks):
        return "multi_change", ("multi", tuple(toks))
    if "fs" in v:
        return "multi_change_fs", ("raw", v)
    return "multi_change", ("raw", v)


def canonicalize_variant(
    raw_variant: str | None,
    *,
    source: str = "library",
    offset: int = 0,
    min_pos: int = 1,
    mode: str = "canonical_protein",
) -> CanonicalVariant:
    """Turn a raw map variant string into a CanonicalVariant."""
    v = "" if raw_variant is None else str(raw_variant).strip()

    if mode == "raw":
        if source in ("standard", "negative_control", "wt_control"):
            return CanonicalVariant(
                variant=v,
                hgvs_p=None,
                mutation_type=source,
                variant_category=CATEGORY_MAP[source],
                wt_aa=None,
                mut_aa=None,
                position=None,
            )
        if v in ("", "nan", "NA", "None"):
            return CanonicalVariant("unknown_genotype", None, "unknown", "unknown", None, None, None)
        if v in ("WT", "p.=", "wild type"):
            return CanonicalVariant("WT", "p.=", "wild type", "WT", None, None, None)
        return CanonicalVariant(v, None, "raw", "other", None, None, None)

    mut_type, spec = parse_variant_spec(v, source=source)
    kind = spec[0]
    cat = CATEGORY_MAP.get(mut_type, "other")

    if kind == "ctrl":
        return CanonicalVariant(spec[1], None, mut_type, cat, None, None, None)
    if kind == "sub":
        _, wt, pos, mut = spec
        p = _shift_pos(pos, offset, min_pos)
        return CanonicalVariant(
            f"{wt}{p}{mut}", f"p.{_hgvs_token(wt, p, mut)}", mut_type, cat, wt, mut, p
        )
    if kind == "syn":
        _, wt, pos = spec
        p = _shift_pos(pos, offset, min_pos)
        return CanonicalVariant(
            f"{wt}{p}{wt}", f"p.{AA3[wt]}{p}=", mut_type, cat, wt, wt, p
        )
    if kind == "del":
        _, wt, pos = spec
        p = _shift_pos(pos, offset, min_pos)
        return CanonicalVariant(
            f"{wt}{p}-", f"p.{AA3[wt]}{p}del", mut_type, cat, wt, "-", p
        )
    if kind == "nonsense":
        _, wt, pos = spec
        p = _shift_pos(pos, offset, min_pos)
        return CanonicalVariant(
            f"{wt}{p}*", f"p.{AA3[wt]}{p}Ter", mut_type, cat, wt, "*", p
        )
    if kind == "fs":
        _, wt, pos = spec
        p = _shift_pos(pos, offset, min_pos)
        return CanonicalVariant(
            f"{wt}{p}fs", f"p.{AA3[wt]}{p}fs", mut_type, cat, wt, "fs", p
        )
    if kind == "delins2":
        _, x, n, z, m_pos, y = spec
        p1, p2 = _shift_pos(n, offset, min_pos), _shift_pos(m_pos, offset, min_pos)
        return CanonicalVariant(
            f"{x}{p1}_{z}{p2}delins{y}",
            f"p.{AA3[x]}{p1}_{AA3[z]}{p2}delins{AA3[y]}",
            mut_type,
            cat,
            x,
            f"delins{y}",
            p1,
        )
    if kind == "del2":
        _, a, n, b, m_pos = spec
        p1, p2 = _shift_pos(n, offset, min_pos), _shift_pos(m_pos, offset, min_pos)
        return CanonicalVariant(
            f"{a}{p1}_{b}{p2}del",
            f"p.{AA3[a]}{p1}_{AA3[b]}{p2}del",
            mut_type,
            cat,
            a,
            "-",
            p1,
        )
    if kind == "multi":
        toks = spec[1]
        ident = "|".join(f"{wt}{_shift_pos(pos, offset, min_pos)}{mut}" for wt, pos, mut in toks)
        hgvs = "p.[" + ";".join(_hgvs_token(wt, _shift_pos(pos, offset, min_pos), mut) for wt, pos, mut in toks) + "]"
        first = sorted(toks, key=lambda t: t[1])[0]
        return CanonicalVariant(
            ident, hgvs, mut_type, cat, first[0], "multi", _shift_pos(first[1], offset, min_pos)
        )

    # kind == "raw"
    raw_val = spec[1]
    if raw_val == "WT":
        return CanonicalVariant("WT", "p.=", "wild type", "WT", None, None, None)
    if raw_val == "unknown_genotype":
        return CanonicalVariant("unknown_genotype", None, "unknown", "unknown", None, None, None)

    parts_hgvs = [_hgvs_part(q, offset, min_pos) for q in raw_val.split("|")]
    hgvs_val = (
        (f"p.[{';'.join(parts_hgvs)}]" if len(parts_hgvs) > 1 else f"p.{parts_hgvs[0]}")
        if all(parts_hgvs)
        else None
    )
    m = re.match(r"^([A-Z*])(\d+)", raw_val)
    wt_aa = m.group(1) if m else None
    pos_val = _shift_pos(int(m.group(2)), offset, min_pos) if m else None
    return CanonicalVariant(raw_val, hgvs_val, mut_type, cat, wt_aa, "complex" if m else None, pos_val)
