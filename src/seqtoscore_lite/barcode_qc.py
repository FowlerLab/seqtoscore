"""Map-free library barcode diversity QC (PE consensus + 1-bp error-cloud collapse)."""

from __future__ import annotations

import base64
import html
import io
import json
import os
import time
from collections import Counter, deque
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from isal import igzip

from seqtoscore_lite.config import ExtractConfig, sanitize_key
from seqtoscore_lite.extract import (
    ExtractionStats,
    extract_barcodes_chunk,
    iter_fastq_chunks,
    revcomp_bytes,
)


def probe_fastq_mapfree(
    r1_path: Path,
    r2_path: Path | None = None,
    *,
    barcode_len: int | None = None,
    n_reads: int = 10_000,
) -> ExtractConfig:
    """Auto-detect read geometry (PE overlap length / offsets or SE) without a barcode map."""
    r1_seqs: list[bytes] = []
    r2_seqs: list[bytes] | None = [] if r2_path is not None else None
    for c_s1, _, c_s2, _ in iter_fastq_chunks(r1_path, r2_path, chunk_size=n_reads, max_reads=n_reads):
        r1_seqs.extend(c_s1)
        if r2_seqs is not None and c_s2 is not None:
            r2_seqs.extend(c_s2)

    if not r1_seqs:
        raise ValueError(f"FASTQ file {r1_path} is empty")

    r1_mode = Counter(len(s) for s in r1_seqs).most_common(1)[0][0]
    if r2_seqs is None:
        return ExtractConfig(
            mode="single_end",
            orientation="fwd",
            r1_offset=0,
            r2_offset=None,
            barcode_len=barcode_len or r1_mode,
        )

    r2_mode = Counter(len(s) for s in r2_seqs).most_common(1)[0][0]
    min_ov = min(10, r1_mode, r2_mode)
    pairs = [
        (s1, s2)
        for s1, s2 in zip(r1_seqs[:2000], r2_seqs[:2000])
        if len(s1) == r1_mode and len(s2) == r2_mode
    ]

    best_shift = 0
    best_hits = -1
    for shift in range(-(r2_mode - min_ov), r1_mode - min_ov + 1):
        a0 = max(0, shift)
        b0 = max(0, -shift)
        ov = min(r1_mode - a0, r2_mode - b0)
        if ov < min_ov:
            continue
        good = 0
        for s1, s2 in pairs[:500]:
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

    a0 = max(0, best_shift)
    b0 = max(0, -best_shift)
    ov = min(r1_mode - a0, r2_mode - b0)
    eff_len = barcode_len if barcode_len is not None else ov

    if best_shift == 0 and r1_mode == eff_len and r2_mode == eff_len:
        return ExtractConfig(
            mode="direct_overlap",
            orientation="fwd",
            r1_offset=0,
            r2_offset=0,
            barcode_len=eff_len,
        )

    # Convert overlap region coordinates into forward R1 and forward R2 offsets
    r1_off = a0
    r2_off = r2_mode - (b0 + eff_len)
    if r1_off >= 0 and r1_off + eff_len <= r1_mode and r2_off >= 0 and r2_off + eff_len <= r2_mode:
        return ExtractConfig(
            mode="fixed_offset",
            orientation="fwd",
            r1_offset=r1_off,
            r2_offset=r2_off,
            barcode_len=eff_len,
        )

    return ExtractConfig(
        mode="overlap_merge",
        orientation="fwd",
        barcode_len=eff_len,
    )


def collapse_1mm_directional(
    counts: Counter[str],
    *,
    parent_ratio: float = 2.0,
    min_parent_count: int = 2,
) -> tuple[list[tuple[str, int, int, int]], dict[str, int]]:
    """Collapse 1-bp Hamming sequencing-error clouds via UMI-tools directional adjacency.

    Iterates barcodes in descending count order. A parent barcode with count `c_p >= min_parent_count`
    absorbs any unvisited 1-bp neighbor with count `c_n` satisfying `c_p >= parent_ratio * c_n - 1`
    (applied transitively so chains of errors collapse into their true parent).

    Returns
    -------
    clusters : list of (parent_barcode, total_count, parent_count, n_children)
        Sorted by descending total_count.
    stats : dict with error-collapse counts.
    """
    if not counts:
        return [], {"raw_unique": 0, "real_unique": 0, "error_barcodes": 0, "error_reads": 0}

    sorted_items = counts.most_common()
    visited: set[str] = set()
    clusters: list[tuple[str, int, int, int]] = []
    bases = ("A", "C", "G", "T")
    total_err_bcs = 0
    total_err_reads = 0

    for bc, p_cnt in sorted_items:
        if bc in visited:
            continue
        visited.add(bc)
        if p_cnt < min_parent_count:
            clusters.append((bc, p_cnt, p_cnt, 0))
            continue

        tot = p_cnt
        n_child = 0
        queue: deque[tuple[str, int]] = deque([(bc, p_cnt)])
        while queue:
            cur_bc, cur_cnt = queue.popleft()
            if cur_cnt < min_parent_count:
                continue
            max_child = int((cur_cnt + 1) // parent_ratio)
            if max_child < 1:
                continue
            L = len(cur_bc)
            for i in range(L):
                orig = cur_bc[i]
                pre = cur_bc[:i]
                suf = cur_bc[i + 1 :]
                for b in bases:
                    if b == orig:
                        continue
                    nb = f"{pre}{b}{suf}"
                    if nb in counts and nb not in visited:
                        nb_cnt = counts[nb]
                        if nb_cnt <= max_child:
                            visited.add(nb)
                            tot += nb_cnt
                            n_child += 1
                            total_err_bcs += 1
                            total_err_reads += nb_cnt
                            if nb_cnt >= min_parent_count:
                                queue.append((nb, nb_cnt))

        clusters.append((bc, tot, p_cnt, n_child))

    clusters.sort(key=lambda x: (-x[1], x[0]))
    return clusters, {
        "raw_unique": len(counts),
        "real_unique": len(clusters),
        "error_barcodes": total_err_bcs,
        "error_reads": total_err_reads,
    }


def _gini(arr: np.ndarray) -> float | None:
    if len(arr) < 2:
        return None
    s = np.sort(arr.astype(float))
    tot = float(s.sum())
    if tot <= 0:
        return None
    n = len(s)
    idx = np.arange(1, n + 1, dtype=float)
    return float((2.0 * np.sum(idx * s) / (n * tot)) - (n + 1.0) / n)


def _analytical_rarefaction(cluster_counts: np.ndarray, n_points: int = 20) -> list[dict[str, float]]:
    """Exact expected unique real barcodes E[S(m)] = sum_i (1 - (1 - c_i/N)^m)."""
    N = float(cluster_counts.sum())
    if N <= 0 or len(cluster_counts) == 0:
        return []
    freqs = cluster_counts.astype(float) / N
    log1m = np.log1p(-np.clip(freqs, 0.0, 1.0 - 1e-15))
    depths = np.unique(np.round(np.linspace(max(1.0, N / n_points), N, n_points)).astype(int))
    pts = []
    for m in depths:
        expected = float(np.sum(-np.expm1(m * log1m)))
        pts.append({"reads": int(m), "expected_unique_barcodes": round(expected, 1)})
    return pts


def run_barcode_qc_sample(
    sample_name: str,
    r1_path: Path,
    r2_path: Path | None,
    output_dir: Path,
    *,
    extract_cfg: ExtractConfig | None = None,
    barcode_len: int | None = None,
    parent_ratio: float = 2.0,
    max_reads: int | None = None,
    chunk_size: int = 100_000,
    log_fn=print,
) -> dict[str, Any]:
    """Run map-free barcode extraction, 1-bp error collapse, and diversity QC for one sample."""
    t0 = time.perf_counter()
    if not r1_path.exists():
        raise FileNotFoundError(f"R1 FASTQ not found: {r1_path}")
    if r2_path is not None and not r2_path.exists():
        raise FileNotFoundError(f"R2 FASTQ not found: {r2_path}")

    eff_cfg = (
        ExtractConfig(**extract_cfg.__dict__)
        if extract_cfg is not None and extract_cfg.mode != "auto"
        else probe_fastq_mapfree(r1_path, r2_path, barcode_len=barcode_len)
    )

    stats = ExtractionStats()
    raw_counts: Counter[str] = Counter()
    for r1_s, r1_q, r2_s, r2_q in iter_fastq_chunks(
        r1_path, r2_path, chunk_size=chunk_size, max_reads=max_reads
    ):
        bcs = extract_barcodes_chunk(r1_s, r1_q, r2_s, r2_q, eff_cfg, stats)
        raw_counts.update(bcs)

    clusters, c_stats = collapse_1mm_directional(raw_counts, parent_ratio=parent_ratio)

    # Write collapsed real barcodes table atomically
    output_dir.mkdir(parents=True, exist_ok=True)
    safe_name = sanitize_key(sample_name)
    out_tsv = output_dir / f"{safe_name}_real_barcodes.tsv.gz"
    tmp = output_dir / f".{out_tsv.name}.tmp.{os.getpid()}"
    with igzip.open(tmp, "wt", encoding="utf-8", compresslevel=3) as fh:
        fh.write("barcode\ttotal_count\tparent_count\tn_error_children\n")
        for bc, tot, p_cnt, n_ch in clusters:
            fh.write(f"{bc}\t{tot}\t{p_cnt}\t{n_ch}\n")
    os.replace(tmp, out_tsv)

    arr = np.array([c[1] for c in clusters], dtype=np.int64)
    n_passed = int(arr.sum())
    s_obs = int(len(arr))
    n1 = int(np.sum(arr == 1))
    n2 = int(np.sum(arr == 2))
    ge2 = int(np.sum(arr >= 2))
    ge5 = int(np.sum(arr >= 5))
    ge10 = int(np.sum(arr >= 10))

    chao1 = float(s_obs + (n1 * max(0, n1 - 1)) / (2.0 * (n2 + 1))) if s_obs > 0 else 0.0
    good_turing = float(1.0 - n1 / n_passed) if n_passed > 0 else 0.0

    # Uniformity across real barcodes (count >= 2 if available, else all)
    arr_u = arr[arr >= 2] if ge2 >= 10 else arr
    p10 = float(np.percentile(arr_u, 10)) if len(arr_u) else 0.0
    p50 = float(np.percentile(arr_u, 50)) if len(arr_u) else 0.0
    p90 = float(np.percentile(arr_u, 90)) if len(arr_u) else 0.0
    p90_p10 = round(p90 / p10, 2) if p10 > 0 else None

    top1_share = float(arr[: max(1, int(0.01 * s_obs))].sum() / n_passed) if (s_obs and n_passed) else None
    top10_share = float(arr[: max(1, int(0.10 * s_obs))].sum() / n_passed) if (s_obs and n_passed) else None

    rarefaction = _analytical_rarefaction(arr)
    elapsed = round(time.perf_counter() - t0, 2)

    # Compact rank-abundance curve sample for plotting (up to 400 log-spaced ranks)
    rank_curve: list[tuple[int, int]] = []
    if s_obs > 0:
        idxs = np.unique(np.round(np.geomspace(1, s_obs, min(400, s_obs))).astype(int)) - 1
        rank_curve = [(int(i + 1), int(arr[i])) for i in idxs]

    summary = {
        "sample_name": sample_name,
        "r1": str(r1_path),
        "r2": str(r2_path) if r2_path else None,
        "extract_config": eff_cfg.__dict__,
        "total_reads": stats.total_reads,
        "passed_reads": stats.passed_reads,
        "pass_rate": round(stats.passed_reads / max(1, stats.total_reads), 4),
        "rescued_r1_n_or_err": stats.rescued_r1_n_or_err,
        "raw_unique_barcodes": c_stats["raw_unique"],
        "real_unique_barcodes": c_stats["real_unique"],
        "error_barcodes_collapsed": c_stats["error_barcodes"],
        "error_reads_rescued": c_stats["error_reads"],
        "error_read_fraction": round(c_stats["error_reads"] / max(1, n_passed), 4),
        "singletons": n1,
        "barcodes_ge2": ge2,
        "barcodes_ge5": ge5,
        "barcodes_ge10": ge10,
        "median_reads_per_bc_ge2": round(p50, 1),
        "mean_reads_per_real_bc": round(n_passed / max(1, s_obs), 2),
        "p90_p10_ratio": p90_p10,
        "gini": round(_gini(arr_u), 4) if _gini(arr_u) is not None else None,
        "top1pct_read_share": round(top1_share, 4) if top1_share is not None else None,
        "top10pct_read_share": round(top10_share, 4) if top10_share is not None else None,
        "chao1_estimated_diversity": round(chao1, 1),
        "good_turing_coverage": round(good_turing, 4),
        "top5_barcodes": [(bc, int(tot)) for bc, tot, _, _ in clusters[:5]],
        "real_barcodes_file": out_tsv.name,
        "rarefaction": rarefaction,
        "rank_curve": rank_curve,
        "elapsed_sec": elapsed,
    }
    log_fn(
        f"  [barcode-qc] {sample_name}: {stats.total_reads:,} reads -> "
        f"{c_stats['real_unique']:,} real BCs ({ge2:,} >=2 reads, "
        f"Chao1~{chao1:,.0f}, GT={100*good_turing:.1f}%) in {elapsed:.1f}s"
    )
    return summary


def _bqc_worker(args: tuple) -> dict[str, Any]:
    name, r1, r2, out_dir, cfg, bc_len, pr, max_reads = args
    return run_barcode_qc_sample(
        name,
        r1,
        r2,
        out_dir,
        extract_cfg=cfg,
        barcode_len=bc_len,
        parent_ratio=pr,
        max_reads=max_reads,
        log_fn=lambda _m: None,
    )


def _fig_to_b64(fig) -> str:
    buf = io.BytesIO()
    fig.savefig(buf, format="png", dpi=130, bbox_inches="tight")
    buf.seek(0)
    return base64.b64encode(buf.read()).decode("ascii")


def run_barcode_qc_batch(
    sample_specs: list[tuple[str, Path, Path | None]],
    output_dir: Path,
    *,
    extract_cfg: ExtractConfig | None = None,
    barcode_len: int | None = None,
    parent_ratio: float = 2.0,
    cpus: int = 1,
    max_reads: int | None = None,
    skip_plots: bool = False,
    manifest_path: Path | None = None,
    owner: str = "",
    description: str = "",
    status: str = "active",
    catalog_root: Path | None = None,
    log_fn=print,
) -> list[dict[str, Any]]:
    """Run map-free barcode QC across one or more samples and build summary + HTML report."""
    output_dir.mkdir(parents=True, exist_ok=True)
    if cpus <= 1 or len(sample_specs) <= 1:
        summaries = [
            run_barcode_qc_sample(
                name,
                r1,
                r2,
                output_dir,
                extract_cfg=extract_cfg,
                barcode_len=barcode_len,
                parent_ratio=parent_ratio,
                max_reads=max_reads,
                log_fn=log_fn,
            )
            for name, r1, r2 in sample_specs
        ]
    else:
        workers = min(cpus, len(sample_specs))
        tasks = [
            (name, r1, r2, output_dir, extract_cfg, barcode_len, parent_ratio, max_reads)
            for name, r1, r2 in sample_specs
        ]
        by_name: dict[str, dict[str, Any]] = {}
        with ProcessPoolExecutor(max_workers=workers) as pool:
            futs = {pool.submit(_bqc_worker, t): t[0] for t in tasks}
            for fut in as_completed(futs):
                s = fut.result()
                by_name[s["sample_name"]] = s
                log_fn(
                    f"  [barcode-qc] {s['sample_name']}: {s['total_reads']:,} reads -> "
                    f"{s['real_unique_barcodes']:,} real BCs ({s['barcodes_ge2']:,} >=2, "
                    f"Chao1~{s['chao1_estimated_diversity']:,.0f}, "
                    f"GT={100*s['good_turing_coverage']:.1f}%) in {s['elapsed_sec']:.1f}s"
                )
        summaries = [by_name[name] for name, _, _ in sample_specs]

    # Write flat TSV + JSON summaries
    flat_cols = [
        "sample_name", "total_reads", "passed_reads", "pass_rate",
        "raw_unique_barcodes", "real_unique_barcodes", "error_barcodes_collapsed",
        "error_read_fraction", "singletons", "barcodes_ge2", "barcodes_ge5", "barcodes_ge10",
        "mean_reads_per_real_bc", "median_reads_per_bc_ge2", "p90_p10_ratio", "gini",
        "top1pct_read_share", "chao1_estimated_diversity", "good_turing_coverage", "elapsed_sec",
    ]
    pd.DataFrame([{k: s.get(k) for k in flat_cols} for s in summaries]).to_csv(
        output_dir / "barcode_qc_summary.tsv", sep="\t", index=False
    )
    (output_dir / "barcode_qc_summary.json").write_text(
        json.dumps(summaries, indent=2), encoding="utf-8"
    )

    if not skip_plots and summaries:
        _write_barcode_qc_html(summaries, output_dir / "barcode_qc_report.html")

    from seqtoscore_lite.provenance import build_catalog, write_barcode_qc_provenance

    write_barcode_qc_provenance(
        output_dir,
        sample_records=[
            {"sample_name": name, "r1": str(r1), "r2": str(r2) if r2 is not None else None}
            for name, r1, r2 in sample_specs
        ],
        summary_rows=summaries,
        manifest_path=manifest_path,
        owner=owner,
        description=description,
        status=status,
    )
    if catalog_root is not None:
        try:
            build_catalog(catalog_root)
        except PermissionError as exc:
            log_fn(f"  [WARNING] could not update catalog at {catalog_root}: {exc}")

    return summaries


def _write_barcode_qc_html(summaries: list[dict[str, Any]], report_path: Path) -> None:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    plots: list[tuple[str, str]] = []
    cmap = plt.get_cmap("tab10")

    # 1. Rank-abundance (knee) plot + Rarefaction saturation plot
    fig, axes = plt.subplots(1, 2, figsize=(11.5, 4.3))
    for i, s in enumerate(summaries):
        col = cmap(i % 10)
        rc = s.get("rank_curve") or []
        if rc:
            xs = [p[0] for p in rc]
            ys = [p[1] for p in rc]
            axes[0].loglog(xs, ys, lw=1.6, color=col, label=f"{s['sample_name']} ({s['real_unique_barcodes']:,})")
        rar = s.get("rarefaction") or []
        if rar:
            axes[1].plot(
                [p["reads"] / 1e6 for p in rar],
                [p["expected_unique_barcodes"] / 1e3 for p in rar],
                lw=1.7,
                color=col,
                label=f"{s['sample_name']} (GT={100*s['good_turing_coverage']:.0f}%)",
            )
    axes[0].set_xlabel("Barcode rank (log10)")
    axes[0].set_ylabel("Reads per real barcode (log10)")
    axes[0].set_title("Rank-Abundance / Knee Curve (1-bp Error Collapsed)")
    axes[0].legend(frameon=False, fontsize=8)
    axes[0].grid(True, alpha=0.25)

    axes[1].set_xlabel("Sequenced passing reads (millions)")
    axes[1].set_ylabel("Expected unique real barcodes (thousands)")
    axes[1].set_title("Analytical Rarefaction / Saturation Curve")
    axes[1].legend(frameon=False, fontsize=8)
    axes[1].grid(True, alpha=0.25)
    fig.tight_layout()
    plots.append(("Barcode Diversity & Saturation", _fig_to_b64(fig)))
    plt.close(fig)

    # 2. Bar chart comparing unique real barcodes (>=1, >=2, >=5, >=10) and Chao1
    fig, ax = plt.subplots(figsize=(max(6.5, 1.3 * len(summaries)), 4.0))
    xs = np.arange(len(summaries))
    w = 0.25
    ax.bar(xs - w, [s["real_unique_barcodes"] for s in summaries], width=w, label="All real (>=1)", color="#3182ce")
    ax.bar(xs, [s["barcodes_ge2"] for s in summaries], width=w, label=">=2 reads", color="#38a169")
    ax.bar(xs + w, [s["barcodes_ge10"] for s in summaries], width=w, label=">=10 reads", color="#805ad5")
    ax.set_xticks(xs)
    ax.set_xticklabels([s["sample_name"] for s in summaries], rotation=25, ha="right", fontsize=8.5)
    ax.set_ylabel("Unique real barcodes")
    ax.set_title("Real Barcode Counts by Read-Depth Threshold")
    ax.legend(frameon=False, fontsize=8.5)
    fig.tight_layout()
    plots.append(("Unique Real Barcodes by Depth Threshold", _fig_to_b64(fig)))
    plt.close(fig)

    rows_html = "".join(
        f"<tr>"
        f"<td><strong>{html.escape(s['sample_name'])}</strong></td>"
        f"<td>{s['total_reads']:,}</td>"
        f"<td>{100*s['pass_rate']:.1f}%</td>"
        f"<td>{s['raw_unique_barcodes']:,}</td>"
        f"<td><strong>{s['real_unique_barcodes']:,}</strong></td>"
        f"<td>{s['barcodes_ge2']:,}</td>"
        f"<td>{s['barcodes_ge10']:,}</td>"
        f"<td>{100*s['error_read_fraction']:.1f}%</td>"
        f"<td>{s['chao1_estimated_diversity']:,.0f}</td>"
        f"<td>{100*s['good_turing_coverage']:.1f}%</td>"
        f"<td>{s['p90_p10_ratio'] if s['p90_p10_ratio'] is not None else '—'}</td>"
        f"</tr>"
        for s in summaries
    )
    plot_html = "".join(
        f"<section><h2>{html.escape(t)}</h2>"
        f"<img src='data:image/png;base64,{b64}' style='max-width:100%;height:auto;border:1px solid #e2e8f0;border-radius:6px;'/>"
        f"</section>"
        for t, b64 in plots
    )
    doc = f"""<!doctype html>
<html lang="en">
<head>
<meta charset="utf-8"/>
<title>Library Barcode Diversity QC Report</title>
<style>
  body {{ font-family: -apple-system, BlinkMacSystemFont, "Segoe UI", Roboto, sans-serif;
         max-width: 1120px; margin: 24px auto; padding: 0 20px; color: #1a202c; line-height: 1.5; }}
  h1 {{ border-bottom: 2px solid #2b6cb0; padding-bottom: 8px; }}
  h2 {{ margin-top: 28px; color: #2d3748; font-size: 1.15rem; }}
  table {{ border-collapse: collapse; width: 100%; margin: 14px 0 22px; font-size: 0.88rem; }}
  th, td {{ border: 1px solid #e2e8f0; padding: 6px 8px; text-align: right; }}
  th:first-child, td:first-child {{ text-align: left; }}
  th {{ background: #edf2f7; }}
</style>
</head>
<body>
  <h1>Map-Free Library Barcode Diversity QC</h1>
  <p>Paired-end Q-score consensus extraction followed by 1-bp Hamming directional error-cloud collapse
     (separating true library barcodes from sequencing/PCR error clouds without a PacBio map).</p>
  <table>
    <thead><tr>
      <th>Sample</th><th>Total Reads</th><th>Pass %</th><th>Raw Unique</th>
      <th>Real Unique</th><th>&ge;2 Reads</th><th>&ge;10 Reads</th>
      <th>1-bp Err Reads</th><th>Chao1 Est.</th><th>Good-Turing</th><th>P90/P10</th>
    </tr></thead>
    <tbody>{rows_html}</tbody>
  </table>
  {plot_html}
</body>
</html>"""
    report_path.write_text(doc, encoding="utf-8")
