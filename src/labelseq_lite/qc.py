"""QC summaries, diagnostic plots (lazy matplotlib), and self-contained qc_report.html."""

from __future__ import annotations

import base64
import html
import io
import json
from itertools import combinations
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from scipy import stats


def _fig_to_b64(fig) -> str:
    buf = io.BytesIO()
    fig.savefig(buf, format="png", dpi=130, bbox_inches="tight")
    buf.seek(0)
    return base64.b64encode(buf.read()).decode("ascii")


def compute_replicate_correlations(
    variant_df: pd.DataFrame,
    rep_ids: list[int],
    col_prefix: str = "wt_score",
) -> dict[str, dict[str, float | int | None]]:
    """Compute pairwise Pearson r and Spearman rho across replicates."""
    out: dict[str, dict[str, float | int | None]] = {}
    for r1, r2 in combinations(rep_ids, 2):
        c1, c2 = f"{col_prefix}_{r1}", f"{col_prefix}_{r2}"
        if c1 not in variant_df.columns or c2 not in variant_df.columns:
            continue
        sub = variant_df[[c1, c2]].apply(pd.to_numeric, errors="coerce").dropna()
        n = len(sub)
        if n >= 3:
            x = sub[c1].to_numpy(dtype=float)
            y = sub[c2].to_numpy(dtype=float)
            pr = float(stats.pearsonr(x, y).statistic) if (np.std(x) > 0 and np.std(y) > 0) else None
            sr = float(stats.spearmanr(x, y).statistic) if (np.std(x) > 0 and np.std(y) > 0) else None
        else:
            pr, sr = None, None
        out[f"rep{r1}_vs_rep{r2}"] = {"n": int(n), "pearson_r": pr, "spearman_rho": sr}
    return out


def generate_cell_qc(
    qc_dir: Path,
    *,
    cell_name: str,
    variant_df: pd.DataFrame,
    excluded_df: pd.DataFrame,
    barcode_df: pd.DataFrame,
    sample_qcs: list[dict[str, Any]],
    rep_ids: list[int],
    channels: list[str],
    cell_summary: dict[str, Any],
    assigned_standards: dict[str, float] | None = None,
    skip_plots: bool = False,
) -> dict[str, Any]:
    """Write qc/summary.json and self-contained qc/qc_report.html for a scored cell."""
    qc_dir.mkdir(parents=True, exist_ok=True)

    rep_corrs = compute_replicate_correlations(variant_df, rep_ids, "wt_score")
    cat_counts = (
        variant_df["variant_category"].value_counts().to_dict()
        if len(variant_df) and "variant_category" in variant_df.columns
        else {}
    )
    excl_counts = (
        excluded_df["exclusion_reason"].value_counts().to_dict()
        if len(excluded_df) and "exclusion_reason" in excluded_df.columns
        else {}
    )

    summary = {
        "cell": cell_name,
        "n_variants_scored": int(len(variant_df)),
        "n_variants_excluded": int(len(excluded_df)),
        "n_barcodes_total": int(len(barcode_df)),
        "variant_categories": {str(k): int(v) for k, v in cat_counts.items()},
        "exclusion_reasons": {str(k): int(v) for k, v in excl_counts.items()},
        "replicate_correlations": rep_corrs,
        "samples": sample_qcs,
        **cell_summary,
    }
    (qc_dir / "summary.json").write_text(json.dumps(summary, indent=2, default=str), encoding="utf-8")

    if skip_plots:
        return summary

    # Lazy matplotlib import keeps CLI startup and --skip-qc instant
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    plots: list[tuple[str, str]] = []

    # 1. Sample read & mapping funnel
    if sample_qcs:
        fig, ax = plt.subplots(figsize=(max(6.5, 0.75 * len(sample_qcs) + 2.5), 4.0))
        labels = [s["sample_id"] for s in sample_qcs]
        x = np.arange(len(labels))
        mapped = np.array([s.get("mapped_reads", 0) for s in sample_qcs], dtype=float) / 1e6
        unmapped = np.array([s.get("unmapped_reads", 0) for s in sample_qcs], dtype=float) / 1e6
        failed = (
            np.array(
                [
                    max(0, s.get("total_reads", 0) - s.get("passed_extract_reads", 0))
                    for s in sample_qcs
                ],
                dtype=float,
            )
            / 1e6
        )
        ax.bar(x, mapped, label="Mapped to BC map", color="#2b6cb0")
        ax.bar(x, unmapped, bottom=mapped, label="Unmapped (QC-pass)", color="#ed8936")
        ax.bar(x, failed, bottom=mapped + unmapped, label="Failed extract/Q", color="#cbd5e0")
        ax.set_xticks(x)
        ax.set_xticklabels(labels, rotation=35, ha="right", fontsize=8)
        ax.set_ylabel("Reads (millions)")
        ax.set_title("Per-FASTQ Read & Barcode Mapping Breakdown")
        ax.legend(frameon=False, fontsize=8)
        fig.tight_layout()
        plots.append(("Read & Barcode Mapping Breakdown", _fig_to_b64(fig)))
        plt.close(fig)

    # 2. Barcode count distributions per channel (rep 1 or all reps pooled)
    if len(barcode_df) and channels and rep_ids:
        fig, axes = plt.subplots(1, len(channels), figsize=(5.0 * len(channels), 3.6), squeeze=False)
        for ci, ch in enumerate(channels):
            ax = axes[0, ci]
            for rep in rep_ids:
                col = f"raw_{ch}_{rep}"
                if col not in barcode_df.columns:
                    continue
                vals = pd.to_numeric(barcode_df[col], errors="coerce").dropna()
                vals = vals[vals > 0]
                if len(vals):
                    ax.hist(
                        np.log10(vals.to_numpy(dtype=float)),
                        bins=40,
                        alpha=0.45,
                        label=f"rep {rep} (med={vals.median():.0f})",
                    )
            min_c = cell_summary.get("min_count", 10)
            if min_c and min_c > 0:
                ax.axvline(np.log10(min_c), color="#e53e3e", ls="--", lw=1.2, label=f"min_count={min_c}")
            ax.set_xlabel("log10(barcode read count)")
            ax.set_ylabel("Barcodes")
            ax.set_title(f"Channel: {ch}")
            ax.legend(frameon=False, fontsize=8)
        fig.tight_layout()
        plots.append(("Barcode Read Depth Distributions", _fig_to_b64(fig)))
        plt.close(fig)

    # 3. Replicate-vs-replicate scatter plots
    pairs = list(combinations(rep_ids, 2))
    if pairs and len(variant_df):
        fig, axes = plt.subplots(1, len(pairs), figsize=(4.2 * len(pairs), 3.8), squeeze=False)
        for idx, (r1, r2) in enumerate(pairs):
            ax = axes[0, idx]
            c1, c2 = f"wt_score_{r1}", f"wt_score_{r2}"
            sub = variant_df[[c1, c2]].apply(pd.to_numeric, errors="coerce").dropna()
            if len(sub):
                x = sub[c1].to_numpy(dtype=float)
                y = sub[c2].to_numpy(dtype=float)
                ax.scatter(x, y, s=6, alpha=0.35, color="#2b6cb0", edgecolors="none")
                lo = float(np.nanpercentile(np.concatenate([x, y]), 0.5))
                hi = float(np.nanpercentile(np.concatenate([x, y]), 99.5))
                ax.plot([lo, hi], [lo, hi], color="#718096", ls="--", lw=1)
                ax.set_xlim(lo, hi)
                ax.set_ylim(lo, hi)
                corr = rep_corrs.get(f"rep{r1}_vs_rep{r2}", {})
                pr = corr.get("pearson_r")
                sr = corr.get("spearman_rho")
                lbl = f"n={len(sub):,}"
                if pr is not None:
                    lbl += f"\nr={pr:.3f}, ρ={sr:.3f}"
                ax.text(0.05, 0.95, lbl, transform=ax.transAxes, va="top", fontsize=8.5,
                        bbox={"facecolor": "white", "alpha": 0.8, "edgecolor": "none"})
            ax.set_xlabel(f"WT score rep {r1}")
            ax.set_ylabel(f"WT score rep {r2}")
            ax.set_title(f"Rep {r1} vs Rep {r2}")
        fig.tight_layout()
        plots.append(("Replicate Agreement (WT-Relative Score)", _fig_to_b64(fig)))
        plt.close(fig)

    # 4. Score distributions by variant category
    if len(variant_df) and "wt_score_mean" in variant_df.columns:
        has_std = (
            "std_score_mean" in variant_df.columns
            and variant_df["std_score_mean"].notna().any()
        )
        n_panels = 2 if has_std else 1
        fig, axes = plt.subplots(1, n_panels, figsize=(6.0 * n_panels, 4.0), squeeze=False)
        palette = {
            "synonymous": "#38a169",
            "missense": "#3182ce",
            "nonsense": "#e53e3e",
            "3nt deletion": "#d69e2e",
            "frameshift": "#805ad5",
        }
        for p_idx, (col, title) in enumerate(
            [("wt_score_mean", "WT-Relative Score")]
            + ([("std_score_mean", "Standardized Score")] if has_std else [])
        ):
            ax = axes[0, p_idx]
            all_v = variant_df[col].dropna()
            if len(all_v):
                lo_x, hi_x = np.percentile(all_v, [0.5, 99.5])
                bins = np.linspace(lo_x, max(hi_x, lo_x + 0.1), 45)
                for cat, color in palette.items():
                    vals = variant_df.loc[variant_df["variant_category"] == cat, col].dropna()
                    if len(vals) >= 3:
                        ax.hist(
                            vals.to_numpy(dtype=float),
                            bins=bins,
                            density=True,
                            alpha=0.42,
                            color=color,
                            label=f"{cat} (n={len(vals):,})",
                        )
                ax.axvline(1.0, color="black", ls=":", lw=1.0, label="WT = 1.0")
                cls_info = cell_summary.get("classification", {})
                if p_idx == 0 and cls_info.get("applied"):
                    ax.axvline(cls_info["lower_bound"], color="#2f855a", ls="--", lw=1.0)
                    ax.axvline(cls_info["upper_bound"], color="#2f855a", ls="--", lw=1.0)
                ev_info = cell_summary.get("ev_threshold", {})
                if p_idx == 0 and ev_info.get("applied"):
                    ax.axvline(
                        ev_info["threshold"], color="#c53030", ls="-.", lw=1.2,
                        label=f"EV thr={ev_info['threshold']:.2f}"
                    )
            ax.set_xlabel(title)
            ax.set_ylabel("Density")
            ax.set_title(f"{title} Distribution by Variant Category")
            ax.legend(frameon=False, fontsize=8)
        fig.tight_layout()
        plots.append(("Variant Score Distributions", _fig_to_b64(fig)))
        plt.close(fig)

    # 5. Standard curve fits (when applied)
    std_meta = cell_summary.get("standard_curve", {})
    if std_meta.get("applied") and assigned_standards:
        std_rows = variant_df[variant_df["variant_category"] == "standard"].copy()
        std_rows["assigned"] = pd.to_numeric(std_rows["variant"].map(assigned_standards), errors="coerce")
        fig, ax = plt.subplots(figsize=(5.5, 4.0))
        colors = ["#2b6cb0", "#d69e2e", "#38a169", "#805ad5", "#e53e3e"]
        for i, rep in enumerate(rep_ids):
            r_meta = std_meta.get("replicates", {}).get(str(rep), {})
            if not r_meta.get("fitted"):
                continue
            col = f"wt_score_{rep}"
            sub = std_rows.dropna(subset=["assigned", col])
            c = colors[i % len(colors)]
            ax.scatter(sub["assigned"], sub[col], color=c, s=36, label=f"rep {rep} (m={r_meta['slope']:.3f}, R²={r_meta['r2']:.3f})")
            xs = np.linspace(0, float(sub["assigned"].max()) * 1.05, 50)
            ax.plot(xs, r_meta["slope"] * xs + r_meta.get("intercept", 0.0), color=c, lw=1.3, alpha=0.8)
        ax.set_xlabel("Assigned standard value")
        ax.set_ylabel("Measured WT-relative score")
        ax.set_title("Per-Replicate Standard Curve Calibration")
        ax.legend(frameon=False, fontsize=8)
        fig.tight_layout()
        plots.append(("Standard Curve Calibration", _fig_to_b64(fig)))
        plt.close(fig)

    # Assemble clean self-contained HTML report
    def _fmt_r(val: float | None) -> str:
        return "—" if val is None else f"{val:.4f}"

    corr_rows = "".join(
        f"<tr><td>{html.escape(k)}</td><td>{v['n']:,}</td>"
        f"<td>{_fmt_r(v['pearson_r'])}</td>"
        f"<td>{_fmt_r(v['spearman_rho'])}</td></tr>"
        for k, v in rep_corrs.items()
    )
    cat_rows = "".join(
        f"<tr><td>{html.escape(str(k))}</td><td>{int(v):,}</td></tr>"
        for k, v in cat_counts.items()
    )
    plot_html = "".join(
        f"<section><h2>{html.escape(title)}</h2>"
        f"<img src='data:image/png;base64,{b64}' style='max-width:100%;height:auto;border:1px solid #e2e8f0;border-radius:6px;'/>"
        f"</section>"
        for title, b64 in plots
    )

    doc = f"""<!doctype html>
<html lang="en">
<head>
<meta charset="utf-8"/>
<title>labelseq-lite QC — {html.escape(cell_name)}</title>
<style>
  body {{ font-family: -apple-system, BlinkMacSystemFont, "Segoe UI", Roboto, sans-serif;
         max-width: 1080px; margin: 24px auto; padding: 0 20px; color: #1a202c; line-height: 1.5; }}
  h1 {{ border-bottom: 2px solid #2b6cb0; padding-bottom: 8px; }}
  h2 {{ margin-top: 28px; color: #2d3748; font-size: 1.15rem; }}
  .cards {{ display: grid; grid-template-columns: repeat(auto-fit, minmax(170px, 1fr)); gap: 12px; margin: 16px 0; }}
  .card {{ background: #f7fafc; border: 1px solid #e2e8f0; border-radius: 8px; padding: 12px 14px; }}
  .card .k {{ font-size: 0.78rem; color: #718096; text-transform: uppercase; letter-spacing: 0.04em; }}
  .card .v {{ font-size: 1.4rem; font-weight: 600; color: #1a202c; }}
  table {{ border-collapse: collapse; width: 100%; max-width: 640px; margin: 10px 0 20px; font-size: 0.9rem; }}
  th, td {{ border: 1px solid #e2e8f0; padding: 6px 10px; text-align: left; }}
  th {{ background: #edf2f7; }}
</style>
</head>
<body>
  <h1>labelseq-lite QC Report: {html.escape(cell_name)}</h1>
  <div class="cards">
    <div class="card"><div class="k">Scored Variants</div><div class="v">{len(variant_df):,}</div></div>
    <div class="card"><div class="k">Excluded Variants</div><div class="v">{len(excluded_df):,}</div></div>
    <div class="card"><div class="k">Total Barcodes</div><div class="v">{len(barcode_df):,}</div></div>
    <div class="card"><div class="k">Replicates</div><div class="v">{len(rep_ids)}</div></div>
    <div class="card"><div class="k">Standard Curve</div><div class="v">{'Applied' if std_meta.get('applied') else 'Not applied'}</div></div>
  </div>
  <h2>Replicate Correlations</h2>
  <table><thead><tr><th>Pair</th><th>Shared Variants</th><th>Pearson r</th><th>Spearman ρ</th></tr></thead>
  <tbody>{corr_rows or '<tr><td colspan="4">Single replicate</td></tr>'}</tbody></table>
  <h2>Scored Variants by Category</h2>
  <table><thead><tr><th>Category</th><th>Count</th></tr></thead><tbody>{cat_rows}</tbody></table>
  {plot_html}
</body>
</html>"""

    (qc_dir / "qc_report.html").write_text(doc, encoding="utf-8")
    return summary
