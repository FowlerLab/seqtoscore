"""Fast native FASTQ reader, Q-score paired-end consensus merger, and barcode extractor."""

from __future__ import annotations

from collections import Counter
from dataclasses import dataclass
from pathlib import Path
from typing import Iterator

import numpy as np
from isal import igzip

from seqtoscore_lite.config import ExtractConfig
from seqtoscore_lite.maps import BarcodeTarget

# Lookup table for ASCII DNA reverse-complement in uint8 NumPy arrays
_RC_LUT = np.arange(256, dtype=np.uint8)
for _src, _dst in zip(b"ACGTNacgtn", b"TGCANtgcan"):
    _RC_LUT[_src] = _dst

_RC_BYTES = bytes.maketrans(b"ACGTNacgtn", b"TGCANtgcan")
_N_ORD = ord("N")
_BASES = ("A", "C", "G", "T")


def revcomp_bytes(seq: bytes) -> bytes:
    return seq.translate(_RC_BYTES)[::-1]


def open_fastq_binary(path: Path):
    """Open .fastq or .fastq.gz in binary mode using ISA-L when gzipped."""
    if str(path).endswith(".gz"):
        return igzip.open(path, "rb")
    return path.open("rb")


def iter_fastq_chunks(
    r1_path: Path,
    r2_path: Path | None = None,
    *,
    chunk_size: int = 100_000,
    max_reads: int | None = None,
) -> Iterator[tuple[list[bytes], list[bytes], list[bytes] | None, list[bytes] | None]]:
    """Stream chunks of (r1_seqs, r1_quals, r2_seqs, r2_quals) from FASTQ(.gz)."""
    emitted = 0
    with open_fastq_binary(r1_path) as f1:
        f2 = open_fastq_binary(r2_path) if r2_path is not None else None
        try:
            while True:
                r1_seqs: list[bytes] = []
                r1_quals: list[bytes] = []
                r2_seqs: list[bytes] | None = [] if f2 is not None else None
                r2_quals: list[bytes] | None = [] if f2 is not None else None

                limit = chunk_size
                if max_reads is not None:
                    rem = max_reads - emitted
                    if rem <= 0:
                        break
                    limit = min(limit, rem)

                r1_readline = f1.readline
                r2_readline = f2.readline if f2 is not None else None

                for _ in range(limit):
                    h1 = r1_readline()
                    if not h1:
                        break
                    s1 = r1_readline().rstrip(b"\r\n")
                    r1_readline()  # +
                    q1 = r1_readline().rstrip(b"\r\n")
                    r1_seqs.append(s1)
                    r1_quals.append(q1)

                    if r2_readline is not None:
                        h2 = r2_readline()
                        if not h2:
                            raise ValueError(
                                f"R2 FASTQ {r2_path} ended early at read {emitted + len(r1_seqs)}"
                            )
                        s2 = r2_readline().rstrip(b"\r\n")
                        r2_readline()
                        q2 = r2_readline().rstrip(b"\r\n")
                        assert r2_seqs is not None and r2_quals is not None
                        r2_seqs.append(s2)
                        r2_quals.append(q2)

                if not r1_seqs:
                    break
                emitted += len(r1_seqs)
                yield r1_seqs, r1_quals, r2_seqs, r2_quals
        finally:
            if f2 is not None:
                f2.close()


@dataclass
class ExtractionStats:
    """Counters tracking read fates during barcode extraction."""

    total_reads: int = 0
    passed_reads: int = 0
    failed_length: int = 0
    failed_flank: int = 0
    failed_overlap: int = 0
    failed_conflict: int = 0
    failed_n_base: int = 0
    failed_low_q: int = 0
    rescued_r1_n_or_err: int = 0


def _merge_fixed_matrix(
    r1_slices: list[bytes],
    q1_slices: list[bytes],
    r2_slices: list[bytes],
    q2_slices: list[bytes],
    bc_len: int,
    cfg: ExtractConfig,
    stats: ExtractionStats,
) -> list[str]:
    """Vectorized NumPy Q-score consensus merger for fixed-length paired slices."""
    n = len(r1_slices)
    if n == 0:
        return []

    s1 = np.frombuffer(b"".join(r1_slices), dtype=np.uint8).reshape(n, bc_len)
    q1 = np.frombuffer(b"".join(q1_slices), dtype=np.uint8).reshape(n, bc_len).astype(np.int16) - 33
    s2 = _RC_LUT[np.frombuffer(b"".join(r2_slices), dtype=np.uint8).reshape(n, bc_len)[:, ::-1]]
    q2 = (
        np.frombuffer(b"".join(q2_slices), dtype=np.uint8).reshape(n, bc_len)[:, ::-1].astype(np.int16)
        - 33
    )

    s1_is_n = s1 == _N_ORD
    s2_is_n = s2 == _N_ORD
    agree = (s1 == s2) & (~s1_is_n)

    # Disagreement resolution: pick strictly higher-Q non-N base; tie -> conflict
    pick_r2 = (~agree) & (
        (s1_is_n & (~s2_is_n)) | ((~s1_is_n) & (~s2_is_n) & (q2 > q1))
    )
    pick_r1 = (~agree) & (
        (s2_is_n & (~s1_is_n)) | ((~s1_is_n) & (~s2_is_n) & (q1 > q2))
    )
    tie_conflict = (~agree) & (~s1_is_n) & (~s2_is_n) & (q1 == q2)
    both_n = s1_is_n & s2_is_n

    cons_s = np.where(pick_r2, s2, s1)
    if cfg.reject_equal_q_conflict:
        has_conflict = tie_conflict.any(axis=1)
    else:
        has_conflict = np.zeros(n, dtype=bool)

    has_n = both_n.any(axis=1)

    # Effective quality: agreeing pairs sum Phred Q (capped at 93); disagreements use winner Q
    cons_q = np.where(
        agree,
        np.minimum(93, q1 + q2),
        np.where(pick_r2, q2, np.where(pick_r1, q1, np.minimum(q1, q2))),
    )

    low_q = (cons_q.min(axis=1) < cfg.min_base_q) | (cons_q.mean(axis=1) < cfg.min_mean_q)
    ok = (~has_conflict) & (~has_n) & (~low_q)

    stats.failed_conflict += int(has_conflict.sum())
    stats.failed_n_base += int((~has_conflict & has_n).sum())
    stats.failed_low_q += int((~has_conflict & ~has_n & low_q).sum())
    stats.rescued_r1_n_or_err += int((ok & pick_r2.any(axis=1)).sum())
    stats.passed_reads += int(ok.sum())

    if not ok.any():
        return []

    raw_ok = cons_s[ok].tobytes().decode("ascii")
    return [raw_ok[i : i + bc_len] for i in range(0, len(raw_ok), bc_len)]


def _filter_single_matrix(
    r1_slices: list[bytes],
    q1_slices: list[bytes],
    bc_len: int,
    cfg: ExtractConfig,
    stats: ExtractionStats,
) -> list[str]:
    """Vectorized NumPy quality filter for fixed-length single-end slices."""
    n = len(r1_slices)
    if n == 0:
        return []

    s1 = np.frombuffer(b"".join(r1_slices), dtype=np.uint8).reshape(n, bc_len)
    q1 = np.frombuffer(b"".join(q1_slices), dtype=np.uint8).reshape(n, bc_len).astype(np.int16) - 33

    has_n = (s1 == _N_ORD).any(axis=1)
    low_q = (q1.min(axis=1) < cfg.min_base_q) | (q1.mean(axis=1) < cfg.min_mean_q)
    ok = (~has_n) & (~low_q)

    stats.failed_n_base += int(has_n.sum())
    stats.failed_low_q += int((~has_n & low_q).sum())
    stats.passed_reads += int(ok.sum())

    if not ok.any():
        return []

    raw_ok = s1[ok].tobytes().decode("ascii")
    return [raw_ok[i : i + bc_len] for i in range(0, len(raw_ok), bc_len)]


def _find_anchor(seq: bytes, anchor: bytes, max_mm: int) -> int:
    """Locate anchor in seq with exact fast-path and optional 1-mismatch fallback."""
    idx = seq.find(anchor)
    if idx != -1 or max_mm <= 0:
        return idx
    alen = len(anchor)
    limit = len(seq) - alen + 1
    for i in range(limit):
        mm = 0
        for j in range(alen):
            if seq[i + j] != anchor[j]:
                mm += 1
                if mm > max_mm:
                    break
        if mm <= max_mm:
            return i
    return -1


def merge_pair_overlap(
    s1: bytes,
    q1: bytes,
    s2: bytes,
    q2: bytes,
    *,
    min_overlap: int = 10,
    max_mismatch_frac: float = 0.25,
    reject_equal_q_conflict: bool = True,
) -> tuple[bytes, bytes] | None:
    """Find best ungapped overlap between R1 and revcomp(R2) and return consensus (seq, qual)."""
    s2rc = revcomp_bytes(s2)
    q2rc = q2[::-1]
    l1, l2 = len(s1), len(s2rc)
    if min(l1, l2) < min_overlap:
        return None

    best_shift = None
    best_score = -1.0

    # Shift = position of s2rc[0] in s1 coordinates (can be negative)
    for shift in range(-(l2 - min_overlap), l1 - min_overlap + 1):
        a_start = max(0, shift)
        b_start = max(0, -shift)
        ov = min(l1 - a_start, l2 - b_start)
        if ov < min_overlap:
            continue
        matches = 0
        for k in range(ov):
            ca = s1[a_start + k]
            cb = s2rc[b_start + k]
            if ca == cb and ca != _N_ORD:
                matches += 1
            elif ca == _N_ORD or cb == _N_ORD:
                matches += 0.5
        mm_frac = 1.0 - (matches / ov)
        if mm_frac <= max_mismatch_frac and matches > best_score:
            best_score = matches
            best_shift = shift

    if best_shift is None:
        return None

    # Build consensus across the merged span
    span_start = min(0, best_shift)
    span_end = max(l1, best_shift + l2)
    out_s = bytearray(span_end - span_start)
    out_q = bytearray(span_end - span_start)

    for pos in range(span_start, span_end):
        i1 = pos
        i2 = pos - best_shift
        in1 = 0 <= i1 < l1
        in2 = 0 <= i2 < l2
        idx = pos - span_start
        if in1 and in2:
            c1, c2 = s1[i1], s2rc[i2]
            qv1, qv2 = q1[i1] - 33, q2rc[i2] - 33
            if c1 == c2 and c1 != _N_ORD:
                out_s[idx] = c1
                out_q[idx] = min(93, qv1 + qv2) + 33
            elif c1 == _N_ORD and c2 != _N_ORD:
                out_s[idx] = c2
                out_q[idx] = qv2 + 33
            elif c2 == _N_ORD and c1 != _N_ORD:
                out_s[idx] = c1
                out_q[idx] = qv1 + 33
            elif qv1 > qv2:
                out_s[idx] = c1
                out_q[idx] = qv1 + 33
            elif qv2 > qv1:
                out_s[idx] = c2
                out_q[idx] = qv2 + 33
            else:
                if reject_equal_q_conflict:
                    return None
                out_s[idx] = c1
                out_q[idx] = qv1 + 33
        elif in1:
            out_s[idx] = s1[i1]
            out_q[idx] = q1[i1]
        else:
            out_s[idx] = s2rc[i2]
            out_q[idx] = q2rc[i2]

    return bytes(out_s), bytes(out_q)


def _extract_from_flanks(
    seq: bytes,
    qual: bytes,
    flank_5p: bytes | None,
    flank_3p: bytes | None,
    bc_len: int | None,
    cfg: ExtractConfig,
    stats: ExtractionStats,
) -> str | None:
    start = 0
    end = len(seq)

    if flank_5p:
        i5 = _find_anchor(seq, flank_5p, cfg.max_flank_mismatch)
        if i5 == -1:
            stats.failed_flank += 1
            return None
        start = i5 + len(flank_5p)

    if flank_3p:
        i3 = _find_anchor(seq[start:], flank_3p, cfg.max_flank_mismatch)
        if i3 == -1:
            stats.failed_flank += 1
            return None
        end = start + i3
    elif bc_len is not None:
        end = start + bc_len

    if end <= start or end > len(seq):
        stats.failed_length += 1
        return None
    if bc_len is not None and not (flank_5p and flank_3p) and (end - start) != bc_len:
        stats.failed_length += 1
        return None

    bc_b = seq[start:end]
    q_b = qual[start:end]
    if _N_ORD in bc_b:
        stats.failed_n_base += 1
        return None
    q_vals = [b - 33 for b in q_b]
    if min(q_vals) < cfg.min_base_q or (sum(q_vals) / len(q_vals)) < cfg.min_mean_q:
        stats.failed_low_q += 1
        return None

    stats.passed_reads += 1
    return bc_b.decode("ascii")


def extract_barcodes_chunk(
    r1_seqs: list[bytes],
    r1_quals: list[bytes],
    r2_seqs: list[bytes] | None,
    r2_quals: list[bytes] | None,
    cfg: ExtractConfig,
    stats: ExtractionStats,
) -> list[str]:
    """Extract QC-passing barcode strings from one chunk of FASTQ reads."""
    n = len(r1_seqs)
    stats.total_reads += n
    mode = cfg.mode
    if mode == "auto":
        mode = "direct_overlap" if r2_seqs is not None else "single_end"

    if mode in ("direct_overlap", "fixed_offset") and r2_seqs is not None and r2_quals is not None:
        bc_len = cfg.barcode_len or len(r1_seqs[0])
        r1_off = 0 if cfg.r1_offset is None else cfg.r1_offset
        r2_off = 0 if cfg.r2_offset is None else cfg.r2_offset
        r1_end = r1_off + bc_len
        r2_end = r2_off + bc_len

        s1_sl: list[bytes] = []
        q1_sl: list[bytes] = []
        s2_sl: list[bytes] = []
        q2_sl: list[bytes] = []
        for s1, q1, s2, q2 in zip(r1_seqs, r1_quals, r2_seqs, r2_quals):
            if len(s1) >= r1_end and len(q1) >= r1_end and len(s2) >= r2_end and len(q2) >= r2_end:
                s1_sl.append(s1[r1_off:r1_end])
                q1_sl.append(q1[r1_off:r1_end])
                s2_sl.append(s2[r2_off:r2_end])
                q2_sl.append(q2[r2_off:r2_end])
            else:
                stats.failed_length += 1

        return _merge_fixed_matrix(s1_sl, q1_sl, s2_sl, q2_sl, bc_len, cfg, stats)

    if mode == "single_end" or r2_seqs is None or r2_quals is None:
        if cfg.flank_5p or cfg.flank_3p:
            f5 = cfg.flank_5p.encode("ascii") if cfg.flank_5p else None
            f3 = cfg.flank_3p.encode("ascii") if cfg.flank_3p else None
            out: list[str] = []
            for s1, q1 in zip(r1_seqs, r1_quals):
                bc = _extract_from_flanks(s1, q1, f5, f3, cfg.barcode_len, cfg, stats)
                if bc is not None:
                    out.append(bc)
            return out

        bc_len = cfg.barcode_len or len(r1_seqs[0])
        r1_off = 0 if cfg.r1_offset is None else cfg.r1_offset
        r1_end = r1_off + bc_len
        s1_sl, q1_sl = [], []
        for s1, q1 in zip(r1_seqs, r1_quals):
            if len(s1) >= r1_end and len(q1) >= r1_end:
                s1_sl.append(s1[r1_off:r1_end])
                q1_sl.append(q1[r1_off:r1_end])
            else:
                stats.failed_length += 1
        return _filter_single_matrix(s1_sl, q1_sl, bc_len, cfg, stats)

    # General paired-end modes: overlap_merge or flank_anchor on merged reads
    f5 = cfg.flank_5p.encode("ascii") if cfg.flank_5p else None
    f3 = cfg.flank_3p.encode("ascii") if cfg.flank_3p else None
    out = []
    for s1, q1, s2, q2 in zip(r1_seqs, r1_quals, r2_seqs, r2_quals):
        merged = merge_pair_overlap(
            s1,
            q1,
            s2,
            q2,
            min_overlap=cfg.min_overlap,
            reject_equal_q_conflict=cfg.reject_equal_q_conflict,
        )
        if merged is None:
            stats.failed_overlap += 1
            continue
        ms, mq = merged
        if f5 or f3:
            bc = _extract_from_flanks(ms, mq, f5, f3, cfg.barcode_len, cfg, stats)
            if bc is not None:
                out.append(bc)
        else:
            r1_off = 0 if cfg.r1_offset is None else cfg.r1_offset
            bc_len = cfg.barcode_len or len(ms) - r1_off
            if r1_off + bc_len > len(ms):
                stats.failed_length += 1
                continue
            bc_b = ms[r1_off : r1_off + bc_len]
            q_b = mq[r1_off : r1_off + bc_len]
            if _N_ORD in bc_b:
                stats.failed_n_base += 1
                continue
            q_vals = [b - 33 for b in q_b]
            if min(q_vals) < cfg.min_base_q or (sum(q_vals) / len(q_vals)) < cfg.min_mean_q:
                stats.failed_low_q += 1
                continue
            stats.passed_reads += 1
            out.append(bc_b.decode("ascii"))
    return out


def rescue_1mm(bc: str, lookup: dict[str, BarcodeTarget]) -> str | None:
    """Return the unique 1-bp Hamming neighbor in lookup, or None if 0 or >1 hits."""
    hit: str | None = None
    for i, orig in enumerate(bc):
        prefix = bc[:i]
        suffix = bc[i + 1 :]
        for alt in _BASES:
            if alt == orig:
                continue
            cand = prefix + alt + suffix
            if cand in lookup:
                if hit is not None:
                    return None  # ambiguous
                hit = cand
    return hit
