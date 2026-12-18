"""Optional calibration, standardization, gain correction, classification, and exclusion modules."""

from __future__ import annotations

from typing import Any, Callable

import numpy as np
import pandas as pd

from seqtoscore_lite.config import CalibrationConfig

LOG2_10 = float(np.log2(10.0))
DEV_BINS = 12
MIN_IMPROVEMENT = 0.01 * LOG2_10
CLAMP_PCT = (1.0, 99.0)


# ---------------------------------------------------------------------------
# 1. Replicate gain correction (ported faithfully from MAPK-LABEL-seq/scripts/gain_correction.py)
# ---------------------------------------------------------------------------


def _binned_dev(x: np.ndarray, y: np.ndarray, nbin: int = DEV_BINS) -> float:
    e = np.quantile(x, np.linspace(0, 1, nbin + 1))
    e[0] -= 1e-9
    e[-1] += 1e-9
    idx = np.digitize(x, e) - 1
    out = [
        abs(np.median(y[idx == b]) - np.median(x[idx == b]))
        for b in range(nbin)
        if (idx == b).sum() >= 20
    ]
    return float(np.max(out)) * LOG2_10 if len(out) >= 6 else float("nan")


def _curvature(x: np.ndarray, y: np.ndarray, nbin: int = 20) -> float:
    e = np.quantile(x, np.linspace(0, 1, nbin + 1))
    e[0] -= 1e-9
    e[-1] += 1e-9
    idx = np.digitize(x, e) - 1
    bx, by = [], []
    for b in range(nbin):
        m = idx == b
        if m.sum() >= 20:
            bx.append(np.median(x[m]))
            by.append(np.median(y[m]))
    if len(bx) < 6:
        return float("nan")
    bx_a, by_a = np.array(bx), np.array(by)
    sl, ic = np.polyfit(bx_a, by_a, 1)
    return float(np.max(np.abs(by_a - (sl * bx_a + ic)))) * LOG2_10


def _gains_and_snr(log_mat: np.ndarray) -> tuple[np.ndarray | None, float]:
    """Identify per-replicate gains from off-diagonal covariances for k >= 3 replicates."""
    k = log_mat.shape[1]
    cov = np.cov(log_mat, rowvar=False)
    off = [cov[i, j] for i in range(k) for j in range(i + 1, k)]
    s_sig = float(np.mean(off))
    n_noise = float(np.mean([cov[i, i] for i in range(k)]) - s_sig)
    snr = float(np.sqrt(s_sig / n_noise)) if (s_sig > 0 and n_noise > 0) else float("nan")
    if min(off) <= 0:
        return None, snr

    if k == 3:
        c12, c13, c23 = cov[0, 1], cov[0, 2], cov[1, 2]
        a = np.array(
            [
                np.sqrt(c12 * c13 / c23),
                np.sqrt(c12 * c23 / c13),
                np.sqrt(c13 * c23 / c12),
            ],
            dtype=float,
        )
    else:
        # General k >= 4 log-linear least squares: log(cov_ij) = log(a_i) + log(a_j) + log(S)
        rows, rhs = [], []
        for i in range(k):
            for j in range(i + 1, k):
                r = np.zeros(k + 1)
                r[i] = 1.0
                r[j] = 1.0
                r[k] = 1.0
                rows.append(r)
                rhs.append(np.log(cov[i, j]))
        sol, *_ = np.linalg.lstsq(np.vstack(rows), np.array(rhs), rcond=None)
        a = np.exp(sol[:k])

    return a / np.median(a), snr


def _make_gain_map(ratio: float, lo: float, hi: float) -> Callable[[np.ndarray], np.ndarray]:
    def apply(score: np.ndarray) -> np.ndarray:
        s = np.asarray(score, dtype=float)
        out = s.copy()
        ok = np.isfinite(s) & (s > 0)
        if ok.any():
            y = np.log10(s[ok])
            out[ok] = 10.0 ** (y + np.clip(y, lo, hi) * (ratio - 1.0))
        return out

    return apply


def apply_gain_correction(
    variant_df: pd.DataFrame,
    rep_ids: list[int],
    cfg: CalibrationConfig,
    *,
    min_mean_barcodes: float = 5.0,
    supports_gain_correction: bool = True,
) -> tuple[pd.DataFrame, list[dict[str, Any]], dict[int, Callable | None]]:
    """Optionally correct replicates with severe dynamic-range compression (positive ratio scale only)."""
    out = variant_df.copy()
    k = len(rep_ids)
    maps: dict[int, Callable | None] = {r: None for r in rep_ids}

    if not supports_gain_correction:
        recs = [{"rep": r, "status": "skipped: incompatible score scale (requires strictly positive ratio scale)"} for r in rep_ids]
        return out, recs, maps

    if cfg.gain_correction_enabled.lower() not in ("auto", "true") or k < 3:
        status = "disabled" if cfg.gain_correction_enabled.lower() not in ("auto", "true") else "skipped: <3 replicates"
        recs = [{"rep": r, "status": status} for r in rep_ids]
        return out, recs, maps

    cols = [f"score_{r}" for r in rep_ids]
    raw = out[cols].apply(pd.to_numeric, errors="coerce").to_numpy(dtype=float)
    corrected = raw.copy()

    good = np.isfinite(raw).all(axis=1) & (raw > 0).all(axis=1)
    fit_mask = (
        (out["variant_category"] == "missense")
        & (out["mean_quant_barcodes"] >= min_mean_barcodes)
    ).to_numpy()
    fit = fit_mask & good

    if int(fit.sum()) < cfg.gain_min_variants:
        recs = [
            {"rep": r, "n_fit": int(fit.sum()), "status": "too few fitting variants"}
            for r in rep_ids
        ]
        return out, recs, maps

    lf = np.log10(raw[fit])
    gains, snr = _gains_and_snr(lf)
    if gains is None or not np.isfinite(snr) or snr < cfg.gain_min_snr:
        why = "non-positive covariance" if gains is None else f"refused: SNR {snr:.2f} < {cfg.gain_min_snr}"
        recs = [{"rep": r, "snr": snr, "n_fit": int(fit.sum()), "status": why} for r in rep_ids]
        return out, recs, maps

    gd = np.abs(np.log2(gains))
    cv = np.array(
        [
            _curvature(lf[:, [m for m in range(k) if m != j]].mean(axis=1), lf[:, j])
            for j in range(k)
        ]
    )
    flagged = gd >= cfg.gain_max_dev_log2
    if flagged.all():
        recs = [
            {
                "rep": rep_ids[j],
                "snr": snr,
                "n_fit": int(fit.sum()),
                "gain": float(gains[j]),
                "gain_dev_log2": float(gd[j]),
                "curvature": float(cv[j]),
                "status": "all replicates flagged; no sound reference",
            }
            for j in range(k)
        ]
        return out, recs, maps

    lg = np.log10(raw[good])
    fit_of_good = fit[good]
    records: list[dict[str, Any]] = []

    for j, rep in enumerate(rep_ids):
        others = [m for m in range(k) if m != j]
        rec: dict[str, Any] = {
            "rep": rep,
            "snr": float(snr),
            "n_fit": int(fit.sum()),
            "gain": float(gains[j]),
            "gain_dev_log2": float(gd[j]),
            "curvature": float(cv[j]),
            "reference_reps": "+".join(str(rep_ids[m]) for m in others),
        }
        if not flagged[j]:
            records.append({**rec, "status": "unchanged", "shift_log2": 0.0})
            continue

        cons = lf[:, others].mean(axis=1)
        dev_before = _binned_dev(cons, lg[fit_of_good, j])
        ratio = float(np.mean(gains[others]) / gains[j])
        lo, hi = np.percentile(lf[:, j], CLAMP_PCT)
        rec.update(
            dev_before=dev_before,
            clamp_lo=float(10.0**lo),
            clamp_hi=float(10.0**hi),
            gain_ratio=ratio,
        )
        if not (lo <= 0.0 <= hi):
            records.append({**rec, "shift_log2": 0.0, "status": "refused: middle 98% excludes WT"})
            continue

        fn = _make_gain_map(ratio, float(lo), float(hi))
        cand = fn(raw[good, j])
        dev_after = _binned_dev(cons, np.log10(cand[fit_of_good]))
        if not (np.isfinite(dev_after) and dev_after < dev_before - MIN_IMPROVEMENT):
            records.append({**rec, "dev_after": dev_after, "shift_log2": 0.0, "status": "no improvement; unchanged"})
            continue

        corrected[good, j] = cand
        maps[rep] = fn
        shift = float(np.median(np.abs(np.log2(cand[fit_of_good] / raw[good, j][fit_of_good]))))
        records.append(
            {
                **rec,
                "dev_after": dev_after,
                "shift_log2": shift,
                "status": f"corrected: gain x{ratio:.3f}",
            }
        )

    for j, rep in enumerate(rep_ids):
        out[f"score_{rep}"] = corrected[:, j]
    return out, records, maps


# ---------------------------------------------------------------------------
# 2. Standard-curve calibration (universal: works for LABEL-seq, sort-seq/VAMP-seq, etc.)
# ---------------------------------------------------------------------------


def apply_standard_curve(
    variant_df: pd.DataFrame,
    rep_ids: list[int],
    assigned_standards: dict[str, float],
    cfg: CalibrationConfig,
    *,
    skip: bool = False,
    default_fit: str = "through_origin",
) -> tuple[pd.DataFrame, dict[str, Any]]:
    """Fit per-replicate standard curve and emit `std_score_1..k`.

    Works on any score-producing assay (`ratio`, `weighted_bin` / sort-seq, `enrich2`)
    that has spike-in standard variants in `standards.csv`.
    Fits `measured = m * assigned` (`through_origin`) or `measured = m * assigned + b`
    (`linear`) over variants with `variant_category == "standard"` present in `assigned_standards`.
    When `cfg.standard_curve_fit == "auto"`, uses `default_fit` (`through_origin` for
    positive ratio assays; `linear` for sort-seq / log-space assays).
    """
    out = variant_df.copy()
    mode = cfg.standard_curve_enabled.lower()
    eff_fit = default_fit if cfg.standard_curve_fit.lower() == "auto" else cfg.standard_curve_fit.lower()
    meta: dict[str, Any] = {
        "applied": False,
        "fit": eff_fit,
        "replicates": {},
    }

    if mode == "false" or skip or not assigned_standards:
        if skip:
            meta["reason"] = "skipped by config (e.g. host library is standard source)"
        elif not assigned_standards:
            meta["reason"] = "no assigned standards provided for this assay"
        else:
            meta["reason"] = "disabled by config"
        for rep in rep_ids:
            out[f"std_score_{rep}"] = np.nan
        return out, meta

    std_rows = out[out["variant_category"] == "standard"].copy()
    std_rows["assigned"] = std_rows["variant"].map(assigned_standards)
    std_rows["assigned"] = pd.to_numeric(std_rows["assigned"], errors="coerce")

    any_fitted = False
    for rep in rep_ids:
        src_col = f"score_{rep}"
        dst_col = f"std_score_{rep}"
        sub = std_rows.dropna(subset=["assigned", src_col])
        if len(sub) < 2:
            out[dst_col] = np.nan
            meta["replicates"][str(rep)] = {
                "fitted": False,
                "n_standards": int(len(sub)),
                "reason": "fewer than 2 quantified assigned standards",
            }
            continue

        x = sub["assigned"].to_numpy(dtype=float)
        y = sub[src_col].to_numpy(dtype=float)

        if eff_fit == "linear":
            slope, intercept = np.polyfit(x, y, 1)
            y_pred = slope * x + intercept
        else:
            # Closed-form OLS through origin: min sum (y - m*x)^2
            denom = float(np.dot(x, x))
            slope = float(np.dot(x, y) / denom) if denom > 0 else float("nan")
            intercept = 0.0
            y_pred = slope * x

        ss_res = float(np.sum((y - y_pred) ** 2))
        ss_tot = float(np.sum((y - np.mean(y)) ** 2))
        r2 = float(1.0 - ss_res / ss_tot) if ss_tot > 0 else float("nan")

        if np.isfinite(slope) and slope > 0:
            out[dst_col] = (out[src_col] - intercept) / slope
            any_fitted = True
            meta["replicates"][str(rep)] = {
                "fitted": True,
                "n_standards": int(len(sub)),
                "standards_used": list(sub["variant"]),
                "slope": float(slope),
                "intercept": float(intercept),
                "r2": r2,
            }
        else:
            out[dst_col] = np.nan
            meta["replicates"][str(rep)] = {
                "fitted": False,
                "n_standards": int(len(sub)),
                "slope": float(slope) if np.isfinite(slope) else None,
                "reason": "non-positive slope",
            }

    meta["applied"] = any_fitted
    return out, meta


# ---------------------------------------------------------------------------
# 3. Synonymous-based variant classification
# ---------------------------------------------------------------------------


def classify_variants(
    variant_df: pd.DataFrame,
    score_col: str,
    cfg: CalibrationConfig,
) -> tuple[pd.Series, dict[str, Any]]:
    """Classify variants as 'low' / 'wt-like' / 'high' from null-class quantiles."""
    if not cfg.classification_enabled or score_col not in variant_df.columns:
        return pd.Series(pd.NA, index=variant_df.index, dtype="object"), {"enabled": False}

    null_vals = variant_df.loc[
        variant_df["variant_category"] == cfg.classification_null_class, score_col
    ].dropna()
    if len(null_vals) < 5:
        return pd.Series(pd.NA, index=variant_df.index, dtype="object"), {
            "enabled": True,
            "applied": False,
            "n_null": int(len(null_vals)),
            "reason": f"fewer than 5 {cfg.classification_null_class} variants",
        }

    lo = float(np.percentile(null_vals, cfg.classification_lower_pct))
    hi = float(np.percentile(null_vals, cfg.classification_upper_pct))
    vals = variant_df[score_col].to_numpy(dtype=float)
    labels = np.where(
        ~np.isfinite(vals),
        None,
        np.where(vals < lo, "low", np.where(vals > hi, "high", "wt-like")),
    )
    return pd.Series(labels, index=variant_df.index, dtype="object"), {
        "enabled": True,
        "applied": True,
        "null_class": cfg.classification_null_class,
        "n_null": int(len(null_vals)),
        "lower_pct": cfg.classification_lower_pct,
        "upper_pct": cfg.classification_upper_pct,
        "lower_bound": lo,
        "upper_bound": hi,
    }


# ---------------------------------------------------------------------------
# 4. Empty-vector / negative-control bootstrap threshold
# ---------------------------------------------------------------------------


def compute_ev_threshold(
    barcode_df: pd.DataFrame,
    rep_ids: list[int],
    gain_maps: dict[int, Callable | None],
    cfg: CalibrationConfig,
) -> dict[str, Any]:
    """Bootstrap K-barcode means of negative-control barcodes to estimate DN threshold."""
    if cfg.ev_threshold_enabled.lower() == "false":
        return {"enabled": False}

    ev = barcode_df[
        (barcode_df["variant"] == cfg.ev_control_name)
        | (barcode_df["variant_category"] == "negative_control")
    ].copy()
    if not len(ev):
        return {"enabled": True, "applied": False, "n_barcodes": 0}

    score_cols = []
    for rep in rep_ids:
        col = f"score_{rep}"
        if col not in ev.columns:
            continue
        vals = ev[col].to_numpy(dtype=float)
        fn = gain_maps.get(rep)
        if fn is not None:
            vals = fn(vals)
        ev[f"_corr_{rep}"] = vals
        score_cols.append(f"_corr_{rep}")

    bc_means = ev[score_cols].mean(axis=1).dropna().to_numpy(dtype=float)
    if len(bc_means) < cfg.ev_min_barcodes:
        return {
            "enabled": True,
            "applied": False,
            "n_barcodes": int(len(bc_means)),
            "reason": f"fewer than {cfg.ev_min_barcodes} quantified negative-control barcodes",
        }

    thresholds = np.empty(cfg.ev_n_seeds, dtype=float)
    for seed in range(cfg.ev_n_seeds):
        rng = np.random.default_rng(seed)
        draws = rng.choice(bc_means, size=(cfg.ev_boot_n, cfg.ev_boot_k), replace=True).mean(axis=1)
        thresholds[seed] = float(np.percentile(draws, cfg.ev_pct))

    lo, med, hi = np.percentile(thresholds, [2.5, 50.0, 97.5])
    return {
        "enabled": True,
        "applied": True,
        "control_name": cfg.ev_control_name,
        "n_barcodes": int(len(bc_means)),
        "median_barcode_score": float(np.median(bc_means)),
        "threshold": float(med),
        "seed_ci_low": float(lo),
        "seed_ci_high": float(hi),
        "boot_k": cfg.ev_boot_k,
        "boot_n": cfg.ev_boot_n,
        "pct": cfg.ev_pct,
    }


# ---------------------------------------------------------------------------
# 5. Auditable unscorable-variant filtering (C-term MCP truncation / junction / unknown)
# ---------------------------------------------------------------------------


def split_unscorable_variants(
    variant_df: pd.DataFrame,
    *,
    min_mean_barcodes: float,
    min_reps: int = 1,
    exempt_standards: bool,
    exclude_truncating: bool,
    protein_length: int | None = None,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Split scored variants from excluded variants with explicit audit reasons."""
    df = variant_df.copy()
    reasons = pd.Series("", index=df.index, dtype="object")

    is_ctrl = df["variant_category"].isin(["standard", "negative_control"])

    # Unknown genotype (failed subassembly call)
    is_unknown = df["variant_category"] == "unknown"
    reasons = reasons.mask(is_unknown & (reasons == ""), "unknown_genotype")

    # Barcode count cutoff
    below_bc = df["mean_quant_barcodes"] < min_mean_barcodes
    if exempt_standards:
        below_bc = below_bc & (~is_ctrl)
    reasons = reasons.mask(below_bc & (reasons == ""), f"mean_quant_barcodes<{min_mean_barcodes}")

    # Minimum scored replicates cutoff (e.g. excludes 1-of-3 partial-dropout variants with no CI)
    if min_reps > 0 and "score_n_reps" in df.columns:
        below_reps = pd.to_numeric(df["score_n_reps"], errors="coerce").fillna(0) < min_reps
        if exempt_standards:
            below_reps = below_reps & (~is_ctrl)
        reasons = reasons.mask(below_reps & (reasons == ""), f"score_n_reps<{min_reps}")

    # C-terminal MCP tag truncation (nonsense / frameshift)
    if exclude_truncating:
        trunc = df["mutation_type"].isin(["nonsense", "frame shift", "multi_change_fs"])
        reasons = reasons.mask(
            trunc & (reasons == ""),
            "truncates_before_cterm_tag",
        )

    # Construct-junction variants outside reference protein length (keeping native stop at len+1)
    if protein_length is not None:
        pos = pd.to_numeric(df["position"], errors="coerce")
        outside = pos.notna() & (
            (pos > protein_length + 1)
            | ((pos == protein_length + 1) & (df["wt_aa"] != "*"))
        )
        reasons = reasons.mask(outside & (reasons == ""), "position_outside_protein")

    excluded_mask = reasons != ""
    excluded = df.loc[excluded_mask].copy()
    excluded["exclusion_reason"] = reasons.loc[excluded_mask]
    kept = df.loc[~excluded_mask].copy()
    return kept, excluded
