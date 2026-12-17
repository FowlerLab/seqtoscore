"""Offline FASTQ probe: auto-detect read geometry, barcode orientation, flanks, and Q-scale."""

from __future__ import annotations

from collections import Counter
from pathlib import Path
from typing import Any

import numpy as np

from seqtoscore_lite.config import ExtractConfig, PipelineConfig
from seqtoscore_lite.extract import iter_fastq_chunks, merge_pair_overlap, revcomp_bytes
from seqtoscore_lite.maps import BarcodeRegistry


def _consensus_flank(seqs: list[bytes], min_freq: float = 0.85) -> str | None:
    """Find a constant flanking sequence across matched reads if >= min_freq agree."""
    if not seqs:
        return None
    min_len = min(len(s) for s in seqs)
    if min_len < 4:
        return None
    # Inspect up to 8 bp adjacent to barcode
    out = []
    for i in range(min_len):
        c = Counter(s[i] for s in seqs)
        base, cnt = c.most_common(1)[0]
        if cnt / len(seqs) >= min_freq and base != ord("N"):
            out.append(chr(base))
        else:
            break
    return "".join(out) if len(out) >= 4 else None


def probe_fastq(
    r1_path: Path,
    registry: BarcodeRegistry,
    *,
    r2_path: Path | None = None,
    n_reads: int = 50_000,
    libraries: list[str] | None = None,
) -> dict[str, Any]:
    """Inspect a FASTQ (R1 or R1+R2) against loaded map(s) & standards.csv.

    Auto-detects:
      - Read length distribution & Phred Q-score quantiles
      - Paired-end overlap shift & per-position mismatch / N rates
      - Barcode orientation (fwd vs revcomp) independently for library maps and standards
      - Recommended ExtractConfig (mode, r1_offset, r2_offset, barcode_len, flanks)
    """
    r1_seqs: list[bytes] = []
    r1_quals: list[bytes] = []
    r2_seqs: list[bytes] | None = [] if r2_path is not None else None
    r2_quals: list[bytes] | None = [] if r2_path is not None else None

    for c_s1, c_q1, c_s2, c_q2 in iter_fastq_chunks(
        r1_path, r2_path, chunk_size=n_reads, max_reads=n_reads
    ):
        r1_seqs.extend(c_s1)
        r1_quals.extend(c_q1)
        if r2_seqs is not None and c_s2 is not None and r2_quals is not None and c_q2 is not None:
            r2_seqs.extend(c_s2)
            r2_quals.extend(c_q2)

    if not r1_seqs:
        raise ValueError(f"FASTQ file {r1_path} is empty")

    n = len(r1_seqs)
    r1_len_counts = Counter(len(s) for s in r1_seqs)
    r1_mode_len = r1_len_counts.most_common(1)[0][0]
    r2_mode_len = Counter(len(s) for s in r2_seqs).most_common(1)[0][0] if r2_seqs else None

    # Q-score summary on R1 (first 10k reads)
    sample_q = np.frombuffer(b"".join(r1_quals[:10_000]), dtype=np.uint8).astype(np.int16) - 33
    q_quantiles = {
        "p05": float(np.percentile(sample_q, 5)),
        "p25": float(np.percentile(sample_q, 25)),
        "median": float(np.percentile(sample_q, 50)),
        "p75": float(np.percentile(sample_q, 75)),
        "max": float(sample_q.max()),
        "n_unique_scores": int(len(np.unique(sample_q))),
    }

    # Build candidate consensus reads for probing
    paired = r2_seqs is not None and r2_quals is not None
    overlap_shift: int | None = None
    exact_agree_rate: float | None = None
    pos_mm_rates: list[float] | None = None
    probe_reads: list[bytes] = []
    probe_r2_rc_map: list[tuple[bytes, bytes]] = []

    if paired:
        assert r2_seqs is not None and r2_quals is not None
        # Detect dominant overlap shift on first 2,000 equal-length pairs
        min_ov = min(10, r1_mode_len, r2_mode_len or r1_mode_len)
        best_shift = 0
        best_hits = -1
        test_pairs = [
            (s1, q1, s2, q2)
            for s1, q1, s2, q2 in zip(r1_seqs[:2000], r1_quals[:2000], r2_seqs[:2000], r2_quals[:2000])
            if len(s1) == r1_mode_len and len(s2) == r2_mode_len
        ]
        l2 = r2_mode_len or r1_mode_len
        for shift in range(-(l2 - min_ov), r1_mode_len - min_ov + 1):
            a0 = max(0, shift)
            b0 = max(0, -shift)
            ov = min(r1_mode_len - a0, l2 - b0)
            if ov < min_ov:
                continue
            good = 0
            for s1, _, s2, _ in test_pairs[:500]:
                s2rc = revcomp_bytes(s2)
                mm = sum(
                    1
                    for k in range(ov)
                    if s1[a0 + k] != s2rc[b0 + k]
                    and s1[a0 + k] != ord("N")
                    and s2rc[b0 + k] != ord("N")
                )
                if mm <= max(1, int(0.15 * ov)):
                    good += 1
            if good > best_hits:
                best_hits = good
                best_shift = shift

        overlap_shift = best_shift
        # Compute consensus reads and per-position mismatch rate at best_shift
        a0 = max(0, best_shift)
        b0 = max(0, -best_shift)
        ov = min(r1_mode_len - a0, l2 - b0)
        mm_counts = np.zeros(ov, dtype=np.int64)
        n_exact = 0
        n_eval = 0

        for s1, q1, s2, q2 in zip(r1_seqs, r1_quals, r2_seqs, r2_quals):
            if len(s1) == r1_mode_len and len(s2) == l2:
                s2rc = revcomp_bytes(s2)
                q2rc = q2[::-1]
                n_eval += 1
                span_s = min(0, best_shift)
                span_e = max(r1_mode_len, best_shift + l2)
                cons = bytearray(span_e - span_s)
                all_eq = True
                for pos in range(span_s, span_e):
                    i1, i2 = pos, pos - best_shift
                    in1, in2 = 0 <= i1 < r1_mode_len, 0 <= i2 < l2
                    if in1 and in2:
                        c1, c2 = s1[i1], s2rc[i2]
                        if c1 != c2:
                            all_eq = False
                            mm_counts[i1 - a0] += 1
                        if c1 == ord("N") and c2 != ord("N"):
                            cons[pos - span_s] = c2
                        elif c2 == ord("N") and c1 != ord("N"):
                            cons[pos - span_s] = c1
                        elif q2rc[i2] > q1[i1]:
                            cons[pos - span_s] = c2
                        else:
                            cons[pos - span_s] = c1
                    elif in1:
                        cons[pos - span_s] = s1[i1]
                    else:
                        cons[pos - span_s] = s2rc[i2]
                if all_eq:
                    n_exact += 1
                probe_reads.append(bytes(cons))
                probe_r2_rc_map.append((s1, s2rc))
            else:
                merged = merge_pair_overlap(s1, q1, s2, q2, min_overlap=min_ov)
                if merged is not None:
                    probe_reads.append(merged[0])

        if n_eval > 0:
            exact_agree_rate = round(n_exact / n_eval, 4)
            pos_mm_rates = [round(float(x) / n_eval, 4) for x in mm_counts]
    else:
        probe_reads = r1_seqs

    bc_len = registry.primary_barcode_length
    lib_fwd = registry.library_barcode_set(libraries, orient="fwd")
    lib_rc = registry.library_barcode_set(libraries, orient="revcomp")

    # Scan every candidate offset in consensus reads to detect orientation & barcode offset
    cons_mode_len = Counter(len(s) for s in probe_reads).most_common(1)[0][0] if probe_reads else r1_mode_len
    max_off = max(0, cons_mode_len - bc_len)

    best_orient = "fwd"
    best_off = 0
    best_hits = -1
    orient_hits = {"fwd": 0, "revcomp": 0}
    offset_dist: dict[int, int] = {}

    for orient, bc_set in (("fwd", lib_fwd), ("revcomp", lib_rc)):
        per_off: Counter[int] = Counter()
        for seq_b in probe_reads:
            s = seq_b.decode("ascii", errors="ignore")
            for off in range(0, max(0, len(s) - bc_len) + 1):
                if s[off : off + bc_len] in bc_set:
                    per_off[off] += 1
                    break
        tot_h = sum(per_off.values())
        orient_hits[orient] = tot_h
        if tot_h > best_hits:
            best_hits = tot_h
            best_orient = orient
            if per_off:
                best_off = per_off.most_common(1)[0][0]
                offset_dist = dict(per_off.most_common(5))

    lib_hit_rate = round(best_hits / max(1, len(probe_reads)), 4)

    # Check standards.csv orientation independently
    std_orient = best_orient
    std_hits = {"fwd": 0, "revcomp": 0}
    if len(registry.standards_df):
        for orient in ("fwd", "revcomp"):
            std_set = registry.standards_barcode_set(orient=orient)
            hits = 0
            for seq_b in probe_reads:
                s = seq_b.decode("ascii", errors="ignore")
                if best_off + bc_len <= len(s) and s[best_off : best_off + bc_len] in std_set:
                    hits += 1
            std_hits[orient] = hits
        if std_hits["revcomp"] > std_hits["fwd"]:
            std_orient = "revcomp"
        elif std_hits["fwd"] > std_hits["revcomp"]:
            std_orient = "fwd"

    # Infer constant flanks if barcode is shorter than consensus read
    flank_5p: str | None = None
    flank_3p: str | None = None
    if cons_mode_len > bc_len and best_hits > 0:
        bc_set = lib_rc if best_orient == "revcomp" else lib_fwd
        left_seqs: list[bytes] = []
        right_seqs: list[bytes] = []
        for seq_b in probe_reads[:5000]:
            s = seq_b.decode("ascii", errors="ignore")
            if best_off + bc_len <= len(s) and s[best_off : best_off + bc_len] in bc_set:
                if best_off >= 4:
                    left_seqs.append(seq_b[max(0, best_off - 8) : best_off][::-1])
                if len(seq_b) - (best_off + bc_len) >= 4:
                    right_seqs.append(seq_b[best_off + bc_len : best_off + bc_len + 8])
        f5_rev = _consensus_flank(left_seqs)
        if f5_rev:
            flank_5p = f5_rev[::-1]
        flank_3p = _consensus_flank(right_seqs)

    # Choose extraction mode and R1/R2 offsets
    top_off_frac = (offset_dist.get(best_off, 0) / max(1, best_hits)) if best_hits > 0 else 1.0
    r1_offset: int | None = best_off
    r2_offset: int | None = None

    if not paired:
        mode = "single_end"
        if top_off_frac < 0.90 and (flank_5p or flank_3p):
            r1_offset = None
    elif (
        overlap_shift == 0
        and r1_mode_len == bc_len
        and r2_mode_len == bc_len
        and best_off == 0
    ):
        mode = "direct_overlap"
        r1_offset = 0
        r2_offset = 0
    elif top_off_frac >= 0.90 and overlap_shift is not None and r2_mode_len is not None:
        # Compute barcode slice coordinates directly in R1 and R2!
        span_start = min(0, overlap_shift)
        pos_in_r1 = span_start + best_off
        pos_in_r2rc = pos_in_r1 - overlap_shift
        if (
            0 <= pos_in_r1
            and pos_in_r1 + bc_len <= r1_mode_len
            and 0 <= pos_in_r2rc
            and pos_in_r2rc + bc_len <= r2_mode_len
        ):
            mode = "fixed_offset"
            r1_offset = pos_in_r1
            # Convert rc(R2) coordinate back to forward R2 coordinate
            r2_offset = r2_mode_len - (pos_in_r2rc + bc_len)
        else:
            mode = "flank_anchor" if (flank_5p or flank_3p) else "overlap_merge"
    else:
        mode = "flank_anchor" if (flank_5p or flank_3p) else "overlap_merge"

    recommended = ExtractConfig(
        mode=mode,
        orientation=best_orient,
        standards_orientation=std_orient,
        r1_offset=r1_offset,
        r2_offset=r2_offset,
        barcode_len=bc_len,
        flank_5p=flank_5p if mode == "flank_anchor" else None,
        flank_3p=flank_3p if mode == "flank_anchor" else None,
    )

    return {
        "r1": str(r1_path),
        "r2": str(r2_path) if r2_path else None,
        "paired": paired,
        "reads_probed": n,
        "r1_mode_len": r1_mode_len,
        "r2_mode_len": r2_mode_len,
        "q_quantiles": q_quantiles,
        "overlap_shift": overlap_shift,
        "exact_pair_agree_rate": exact_agree_rate,
        "pos_mismatch_rates": pos_mm_rates,
        "map_barcode_lengths": registry.barcode_length_counts,
        "primary_barcode_len": bc_len,
        "library_orientation_hits": orient_hits,
        "library_hit_rate": lib_hit_rate,
        "offset_distribution": offset_dist,
        "standards_orientation_hits": std_hits,
        "detected_flanks": {"flank_5p": flank_5p, "flank_3p": flank_3p},
        "cross_library_collisions": len(registry.cross_library_collisions),
        "standards_library_collisions": len(registry.std_library_collisions),
        "recommended_extract": recommended.__dict__,
    }


def build_probed_config(
    probe_result: dict[str, Any],
    base_config: PipelineConfig | None = None,
) -> PipelineConfig:
    """Create a PipelineConfig populated with probe's recommended ExtractConfig."""
    cfg = base_config if base_config is not None else PipelineConfig()
    cfg.extract = ExtractConfig(**probe_result["recommended_extract"])
    return cfg
