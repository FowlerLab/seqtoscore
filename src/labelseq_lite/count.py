"""Stage 1: Streaming per-FASTQ barcode counting with atomic immutable caching."""

from __future__ import annotations

import hashlib
import json
import os
import time
from collections import Counter
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path
from typing import Any

from isal import igzip

from labelseq_lite.config import ExtractConfig, SampleEntry
from labelseq_lite.extract import (
    ExtractionStats,
    extract_barcodes_chunk,
    iter_fastq_chunks,
    rescue_1mm,
)
from labelseq_lite.maps import BarcodeRegistry, BarcodeTarget
from labelseq_lite.probe import probe_fastq


def _file_fingerprint(path: Path | None) -> dict[str, Any] | None:
    if path is None:
        return None
    st = path.stat()
    return {
        "name": path.name,
        "size": st.st_size,
        "mtime_ns": st.st_mtime_ns,
    }


def _cache_signature(
    sample: SampleEntry,
    extract_cfg: ExtractConfig,
    map_fingerprint: str,
) -> str:
    payload = {
        "r1": _file_fingerprint(sample.r1),
        "r2": _file_fingerprint(sample.r2),
        "target_libraries": sample.target_libraries,
        "extract": extract_cfg.__dict__,
        "map_fingerprint": map_fingerprint,
    }
    blob = json.dumps(payload, sort_keys=True).encode("utf-8")
    return hashlib.sha256(blob).hexdigest()[:16]


def registry_fingerprint(registry: BarcodeRegistry) -> str:
    """Deterministic lightweight fingerprint of loaded maps + standards."""
    h = hashlib.sha256()
    for lib in sorted(registry.library_maps):
        df = registry.library_maps[lib]
        h.update(f"{lib}:{len(df)}:".encode())
        if len(df):
            h.update(str(df["barcode"].iloc[0]).encode())
            h.update(str(df["barcode"].iloc[-1]).encode())
    h.update(f"std:{len(registry.standards_df)}".encode())
    return h.hexdigest()[:16]


def _atomic_write_text(path: Path, text: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.parent / f".{path.name}.tmp.{os.getpid()}"
    tmp.write_text(text, encoding="utf-8")
    os.replace(tmp, path)


def _atomic_write_counts_tsv_gz(
    path: Path,
    rows: list[tuple[str, str, str, str, bool, int]],
) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.parent / f".{path.name}.tmp.{os.getpid()}"
    with igzip.open(tmp, "wt", encoding="utf-8", compresslevel=3) as fh:
        fh.write("barcode\tlibrary\tsource\traw_variant\tcollision\tcount\n")
        for map_bc, lib, src, raw_var, coll, cnt in rows:
            fh.write(f"{map_bc}\t{lib}\t{src}\t{raw_var}\t{1 if coll else 0}\t{cnt}\n")
    os.replace(tmp, path)


def count_paths(cache_dir: Path, sample_id: str) -> tuple[Path, Path]:
    return (
        cache_dir / f"{sample_id}.counts.tsv.gz",
        cache_dir / f"{sample_id}.qc.json",
    )


def count_sample(
    sample: SampleEntry,
    registry: BarcodeRegistry,
    extract_cfg: ExtractConfig,
    cache_dir: Path,
    *,
    force: bool = False,
    max_reads: int | None = None,
    chunk_size: int = 100_000,
    log_fn=print,
) -> dict[str, Any]:
    """Count barcodes for a single SampleEntry, using or populating the immutable cache."""
    if not sample.r1.exists():
        raise FileNotFoundError(f"R1 FASTQ not found for {sample.sample_id}: {sample.r1}")
    if sample.r2 is not None and not sample.r2.exists():
        raise FileNotFoundError(f"R2 FASTQ not found for {sample.sample_id}: {sample.r2}")

    # Resolve auto extraction settings via quick probe if needed
    eff_cfg = ExtractConfig(**extract_cfg.__dict__)
    if eff_cfg.mode == "auto" or eff_cfg.orientation == "auto" or eff_cfg.standards_orientation == "auto":
        target_libs = None if "*" in sample.target_libraries else sample.target_libraries
        probe_res = probe_fastq(
            sample.r1, registry, r2_path=sample.r2, n_reads=25_000, libraries=target_libs
        )
        rec = probe_res["recommended_extract"]
        if eff_cfg.mode == "auto":
            eff_cfg.mode = rec["mode"]
            if eff_cfg.r1_offset is None:
                eff_cfg.r1_offset = rec["r1_offset"]
            if eff_cfg.r2_offset is None:
                eff_cfg.r2_offset = rec["r2_offset"]
            if eff_cfg.barcode_len is None:
                eff_cfg.barcode_len = rec["barcode_len"]
            if eff_cfg.flank_5p is None:
                eff_cfg.flank_5p = rec["flank_5p"]
            if eff_cfg.flank_3p is None:
                eff_cfg.flank_3p = rec["flank_3p"]
        if eff_cfg.orientation == "auto":
            eff_cfg.orientation = rec["orientation"]
        if eff_cfg.standards_orientation == "auto":
            eff_cfg.standards_orientation = rec["standards_orientation"]

    map_fp = registry_fingerprint(registry)
    sig = _cache_signature(sample, eff_cfg, map_fp)
    counts_file, qc_file = count_paths(cache_dir, sample.sample_id)

    if not force and max_reads is None and counts_file.exists() and qc_file.exists():
        try:
            existing_qc = json.loads(qc_file.read_text(encoding="utf-8"))
            if existing_qc.get("cache_signature") == sig:
                log_fn(
                    f"  [cache hit] {sample.sample_id}: "
                    f"{existing_qc.get('mapped_reads', 0):,} mapped reads"
                )
                return existing_qc
        except Exception:
            pass

    t0 = time.perf_counter()
    target_libs = None if "*" in sample.target_libraries else sample.target_libraries
    lookup = registry.build_lookup(
        libraries=target_libs,
        lib_orientation=eff_cfg.orientation,
        std_orientation=eff_cfg.standards_orientation,
        drop_cross_library_collisions=True,
    )

    stats = ExtractionStats()
    exact_counts: Counter[str] = Counter()
    rescued_counts: Counter[str] = Counter()
    unmapped_counts: Counter[str] = Counter()
    do_1mm = eff_cfg.max_mismatch >= 1
    rescue_cache: dict[str, str | None] = {}

    for r1_s, r1_q, r2_s, r2_q in iter_fastq_chunks(
        sample.r1, sample.r2, chunk_size=chunk_size, max_reads=max_reads
    ):
        bcs = extract_barcodes_chunk(r1_s, r1_q, r2_s, r2_q, eff_cfg, stats)
        chunk_counter = Counter(bcs)
        for bc, cnt in chunk_counter.items():
            if bc in lookup:
                exact_counts[bc] += cnt
            elif do_1mm:
                hit = rescue_cache.get(bc)
                if hit is None and bc not in rescue_cache:
                    hit = rescue_1mm(bc, lookup)
                    rescue_cache[bc] = hit
                if hit is not None:
                    rescued_counts[hit] += cnt
                else:
                    unmapped_counts[bc] += cnt
            else:
                unmapped_counts[bc] += cnt

    total_mapped_counts: Counter[str] = Counter(exact_counts)
    total_mapped_counts.update(rescued_counts)

    rows: list[tuple[str, str, str, str, bool, int]] = []
    lib_mapped = 0
    std_mapped = 0
    for seq_key, cnt in total_mapped_counts.most_common():
        tgt: BarcodeTarget = lookup[seq_key]
        rows.append((tgt.map_barcode, tgt.library, tgt.source, tgt.raw_variant, tgt.collision, cnt))
        if tgt.library == "__standards__":
            std_mapped += cnt
        else:
            lib_mapped += cnt

    _atomic_write_counts_tsv_gz(counts_file, rows)

    elapsed = time.perf_counter() - t0
    exact_reads = sum(exact_counts.values())
    rescued_reads = sum(rescued_counts.values())
    mapped_reads = exact_reads + rescued_reads
    unmapped_reads = sum(unmapped_counts.values())

    qc = {
        "sample_id": sample.sample_id,
        "run_id": sample.run_id,
        "library": sample.library,
        "assay": sample.assay,
        "condition": sample.condition,
        "replicate": sample.replicate,
        "channel": sample.channel,
        "r1": str(sample.r1),
        "r2": str(sample.r2) if sample.r2 else None,
        "cache_signature": sig,
        "extract_config": eff_cfg.__dict__,
        "total_reads": stats.total_reads,
        "passed_extract_reads": stats.passed_reads,
        "failed_length": stats.failed_length,
        "failed_flank": stats.failed_flank,
        "failed_overlap": stats.failed_overlap,
        "failed_conflict": stats.failed_conflict,
        "failed_n_base": stats.failed_n_base,
        "failed_low_q": stats.failed_low_q,
        "rescued_r1_n_or_err": stats.rescued_r1_n_or_err,
        "exact_mapped_reads": exact_reads,
        "rescued_1mm_reads": rescued_reads,
        "mapped_reads": mapped_reads,
        "library_mapped_reads": lib_mapped,
        "standards_mapped_reads": std_mapped,
        "unmapped_reads": unmapped_reads,
        "unique_mapped_barcodes": len(rows),
        "map_rate_of_total": round(mapped_reads / max(1, stats.total_reads), 4),
        "map_rate_of_passed": round(mapped_reads / max(1, stats.passed_reads), 4),
        "unmapped_top10": unmapped_counts.most_common(10),
        "elapsed_sec": round(elapsed, 2),
        "max_reads_truncated": max_reads is not None,
    }
    _atomic_write_text(qc_file, json.dumps(qc, indent=2))
    log_fn(
        f"  [counted] {sample.sample_id}: {stats.total_reads:,} reads -> "
        f"{mapped_reads:,} mapped ({100 * qc['map_rate_of_total']:.1f}%, "
        f"{len(rows):,} unique BCs) in {elapsed:.1f}s"
    )
    return qc


def _count_worker(args: tuple) -> dict[str, Any]:
    sample, map_specs, standards_path, extract_cfg, cache_dir, force, max_reads = args
    from labelseq_lite.maps import load_registry

    reg = load_registry(map_specs, standards_path=standards_path)
    return count_sample(
        sample,
        reg,
        extract_cfg,
        cache_dir,
        force=force,
        max_reads=max_reads,
        log_fn=lambda _msg: None,
    )


def count_all_samples(
    samples: list[SampleEntry],
    registry: BarcodeRegistry,
    map_specs: list[tuple[str | None, Path]],
    standards_path: Path | None,
    extract_cfg: ExtractConfig,
    cache_dir: Path,
    *,
    cpus: int = 1,
    force: bool = False,
    max_reads: int | None = None,
    log_fn=print,
) -> list[dict[str, Any]]:
    """Count all manifest samples (in parallel across samples when cpus > 1)."""
    cache_dir.mkdir(parents=True, exist_ok=True)
    if cpus <= 1 or len(samples) <= 1:
        return [
            count_sample(
                s,
                registry,
                extract_cfg,
                cache_dir,
                force=force,
                max_reads=max_reads,
                log_fn=log_fn,
            )
            for s in samples
        ]

    # Run probe once in main process if extract settings are auto, so workers don't repeat it
    eff_cfg = ExtractConfig(**extract_cfg.__dict__)
    if eff_cfg.mode == "auto" or eff_cfg.orientation == "auto":
        s0 = samples[0]
        target_libs = None if "*" in s0.target_libraries else s0.target_libraries
        probe_res = probe_fastq(
            s0.r1, registry, r2_path=s0.r2, n_reads=25_000, libraries=target_libs
        )
        rec = probe_res["recommended_extract"]
        if eff_cfg.mode == "auto":
            eff_cfg.mode = rec["mode"]
            eff_cfg.r1_offset = rec["r1_offset"] if eff_cfg.r1_offset is None else eff_cfg.r1_offset
            eff_cfg.r2_offset = rec["r2_offset"] if eff_cfg.r2_offset is None else eff_cfg.r2_offset
            eff_cfg.barcode_len = rec["barcode_len"] if eff_cfg.barcode_len is None else eff_cfg.barcode_len
            eff_cfg.flank_5p = rec["flank_5p"] if eff_cfg.flank_5p is None else eff_cfg.flank_5p
            eff_cfg.flank_3p = rec["flank_3p"] if eff_cfg.flank_3p is None else eff_cfg.flank_3p
        if eff_cfg.orientation == "auto":
            eff_cfg.orientation = rec["orientation"]
        if eff_cfg.standards_orientation == "auto":
            eff_cfg.standards_orientation = rec["standards_orientation"]

    results_by_id: dict[str, dict[str, Any]] = {}
    pending: list[SampleEntry] = []
    map_fp = registry_fingerprint(registry)
    for s in samples:
        counts_file, qc_file = count_paths(cache_dir, s.sample_id)
        if not force and max_reads is None and counts_file.exists() and qc_file.exists():
            try:
                existing_qc = json.loads(qc_file.read_text(encoding="utf-8"))
                if existing_qc.get("cache_signature") == _cache_signature(s, eff_cfg, map_fp):
                    results_by_id[s.sample_id] = existing_qc
                    log_fn(
                        f"  [cache hit] {s.sample_id}: "
                        f"{existing_qc.get('mapped_reads', 0):,} mapped reads"
                    )
                    continue
            except Exception:
                pass
        pending.append(s)

    if not pending:
        return [results_by_id[s.sample_id] for s in samples]

    workers = min(cpus, len(pending))
    tasks = [
        (s, map_specs, standards_path, eff_cfg, cache_dir, force, max_reads)
        for s in pending
    ]
    with ProcessPoolExecutor(max_workers=workers) as pool:
        fut_map = {pool.submit(_count_worker, t): t[0].sample_id for t in tasks}
        for fut in as_completed(fut_map):
            sid = fut_map[fut]
            qc = fut.result()
            results_by_id[sid] = qc
            log_fn(
                f"  [done] {sid}: {qc['total_reads']:,} reads -> "
                f"{qc['mapped_reads']:,} mapped ({100 * qc['map_rate_of_total']:.1f}%, "
                f"{qc['unique_mapped_barcodes']:,} BCs) in {qc['elapsed_sec']:.1f}s"
            )

    return [results_by_id[s.sample_id] for s in samples]
