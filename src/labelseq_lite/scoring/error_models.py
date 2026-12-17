"""Pluggable error / confidence-interval models (registry pattern; ships with replicate_t)."""

from __future__ import annotations

from typing import Protocol

import numpy as np
import pandas as pd
from scipy import stats


class ErrorModel(Protocol):
    """Protocol for pluggable uncertainty / CI estimators.

    Receives both variant-level replicate score columns AND the underlying
    barcode-level table so future models (barcode bootstrap, hierarchical EB)
    can be registered without changing the scoring pipeline.
    """

    name: str

    def compute(
        self,
        variant_df: pd.DataFrame,
        score_cols: list[str],
        *,
        prefix: str,
        alpha: float = 0.05,
        barcode_df: pd.DataFrame | None = None,
        barcode_score_cols: list[str] | None = None,
        se_cols: list[str] | None = None,
    ) -> pd.DataFrame: ...


ERROR_MODELS: dict[str, ErrorModel] = {}


def register_error_model(model: ErrorModel) -> ErrorModel:
    ERROR_MODELS[model.name] = model
    return model


def get_error_model(name: str) -> ErrorModel:
    if name not in ERROR_MODELS:
        raise KeyError(f"Unknown error model {name!r}; registered: {sorted(ERROR_MODELS)}")
    return ERROR_MODELS[name]


class ReplicateTErrorModel:
    """Replicate-level mean, sample SD, SEM, and two-sided Student's t confidence interval."""

    name = "replicate_t"

    def compute(
        self,
        variant_df: pd.DataFrame,
        score_cols: list[str],
        *,
        prefix: str,
        alpha: float = 0.05,
        barcode_df: pd.DataFrame | None = None,
        barcode_score_cols: list[str] | None = None,
        se_cols: list[str] | None = None,
    ) -> pd.DataFrame:
        n_rows = len(variant_df)
        if not score_cols or n_rows == 0:
            return pd.DataFrame(
                {
                    f"{prefix}_mean": pd.Series(dtype=float),
                    f"{prefix}_sd": pd.Series(dtype=float),
                    f"{prefix}_se": pd.Series(dtype=float),
                    f"{prefix}_ci_low": pd.Series(dtype=float),
                    f"{prefix}_ci_high": pd.Series(dtype=float),
                    f"{prefix}_n_reps": pd.Series(dtype="Int64"),
                },
                index=variant_df.index,
            )

        mat = variant_df[score_cols].apply(pd.to_numeric, errors="coerce").to_numpy(dtype=float)
        finite = np.isfinite(mat)
        n_reps = finite.sum(axis=1)

        mean = np.full(n_rows, np.nan, dtype=float)
        sd = np.full(n_rows, np.nan, dtype=float)
        se = np.full(n_rows, np.nan, dtype=float)

        m1 = n_reps >= 1
        if m1.any():
            mean[m1] = np.nanmean(mat[m1], axis=1)
        m2 = n_reps >= 2
        if m2.any():
            sd[m2] = np.nanstd(mat[m2], axis=1, ddof=1)
            se[m2] = sd[m2] / np.sqrt(n_reps[m2])

        # Vectorized t critical values by unique replicate count
        t_crit = np.full(n_rows, np.nan, dtype=float)
        for k in np.unique(n_reps):
            if k >= 2:
                t_crit[n_reps == k] = float(stats.t.ppf(1.0 - alpha / 2.0, df=int(k) - 1))

        half_width = t_crit * se
        ci_low = mean - half_width
        ci_high = mean + half_width

        return pd.DataFrame(
            {
                f"{prefix}_mean": mean,
                f"{prefix}_sd": sd,
                f"{prefix}_se": se,
                f"{prefix}_ci_low": ci_low,
                f"{prefix}_ci_high": ci_high,
                f"{prefix}_n_reps": pd.Series(n_reps, index=variant_df.index, dtype="Int64"),
            },
            index=variant_df.index,
        )


register_error_model(ReplicateTErrorModel())


def rml_estimator(
    y: np.ndarray,
    sigma2i: np.ndarray,
    iterations: int = 50,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Enrich2 / Demidenko (2013) restricted maximum-likelihood random-effects meta-analysis.

    Parameters
    ----------
    y : ndarray, shape (n_reps, n_variants)
        Per-replicate variant scores (may contain NaN for missing replicates).
    sigma2i : ndarray, shape (n_reps, n_variants)
        Per-replicate sampling variances (SE^2), positive where y is finite.
    iterations : int
        Fixed-point EM iterations (Enrich2 default = 50).

    Returns
    -------
    beta_ml, var_beta_ml, eps : ndarrays of shape (n_variants,)
    """
    valid = np.isfinite(y) & np.isfinite(sigma2i) & (sigma2i > 0)
    n_valid = valid.sum(axis=0)
    n_var = y.shape[1]

    beta_ml = np.full(n_var, np.nan, dtype=float)
    var_beta_ml = np.full(n_var, np.nan, dtype=float)
    eps = np.full(n_var, np.nan, dtype=float)

    # Single valid replicate: return point estimate & its sampling variance
    m1 = n_valid == 1
    if m1.any():
        y1 = np.where(valid[:, m1], y[:, m1], 0.0).sum(axis=0)
        s1 = np.where(valid[:, m1], sigma2i[:, m1], 0.0).sum(axis=0)
        beta_ml[m1] = y1
        var_beta_ml[m1] = s1
        eps[m1] = 0.0

    # Multiple valid replicates: vectorized Demidenko RML update
    m2 = n_valid >= 2
    if m2.any():
        yv = np.where(valid[:, m2], y[:, m2], 0.0)
        s2v = np.where(valid[:, m2], sigma2i[:, m2], np.inf)
        mask = valid[:, m2]
        k = n_valid[m2].astype(float)

        # Initialize between-replicate variance from replicate sample variance
        mean_y = yv.sum(axis=0) / k
        diff_init = np.where(mask, (yv - mean_y) ** 2, 0.0)
        sigma2_ml = diff_init.sum(axis=0) / np.maximum(k - 1.0, 1.0)

        b_cur = mean_y.copy()
        eps_cur = np.zeros_like(sigma2_ml)
        for _ in range(iterations):
            w = np.where(mask, 1.0 / (s2v + sigma2_ml), 0.0)
            sw = w.sum(axis=0)
            sw2 = (w * w).sum(axis=0)
            b_cur = (yv * w).sum(axis=0) / sw
            denom = sw - (sw2 / sw)
            num = np.where(mask, ((yv - b_cur) ** 2) * (w * w), 0.0).sum(axis=0)
            sigma2_new = np.where(denom > 0, sigma2_ml * num / np.maximum(denom, 1e-30), 0.0)
            eps_cur = np.abs(sigma2_ml - sigma2_new)
            sigma2_ml = sigma2_new

        w_final = np.where(mask, 1.0 / (s2v + sigma2_ml), 0.0)
        beta_ml[m2] = b_cur
        var_beta_ml[m2] = 1.0 / w_final.sum(axis=0)
        eps[m2] = eps_cur

    return beta_ml, var_beta_ml, eps


class Enrich2RMLErrorModel:
    """Enrich2 random-effects meta-analysis combining per-replicate scores and SEs.

    Falls back cleanly to `ReplicateTErrorModel` if per-replicate SE columns are absent.
    """

    name = "enrich2_rml"

    def compute(
        self,
        variant_df: pd.DataFrame,
        score_cols: list[str],
        *,
        prefix: str,
        alpha: float = 0.05,
        barcode_df: pd.DataFrame | None = None,
        barcode_score_cols: list[str] | None = None,
        se_cols: list[str] | None = None,
    ) -> pd.DataFrame:
        if not se_cols or not all(c in variant_df.columns for c in se_cols):
            return ReplicateTErrorModel().compute(
                variant_df,
                score_cols,
                prefix=prefix,
                alpha=alpha,
                barcode_df=barcode_df,
                barcode_score_cols=barcode_score_cols,
            )

        n_rows = len(variant_df)
        if not score_cols or n_rows == 0:
            return ReplicateTErrorModel().compute(
                variant_df, score_cols, prefix=prefix, alpha=alpha
            )

        y = variant_df[score_cols].apply(pd.to_numeric, errors="coerce").to_numpy(dtype=float).T
        se_mat = variant_df[se_cols].apply(pd.to_numeric, errors="coerce").to_numpy(dtype=float).T
        sigma2i = se_mat ** 2

        finite_y = np.isfinite(y)
        n_reps = finite_y.sum(axis=0)

        # Handle WT rows with exact 0.0 score and 0.0 SE (Enrich2 convention)
        zero_se = (se_mat == 0.0) & finite_y
        all_zero_se = zero_se.any(axis=0) & (zero_se.sum(axis=0) == n_reps)

        beta_ml, var_beta_ml, eps = rml_estimator(y, sigma2i)
        se = np.sqrt(var_beta_ml)

        if all_zero_se.any():
            beta_ml[all_zero_se] = np.nanmean(y[:, all_zero_se], axis=0)
            se[all_zero_se] = 0.0
            eps[all_zero_se] = 0.0

        sd = np.full(n_rows, np.nan, dtype=float)
        m2 = n_reps >= 2
        if m2.any():
            sd[m2] = np.nanstd(y[:, m2], axis=0, ddof=1)

        z_crit = float(stats.norm.ppf(1.0 - alpha / 2.0))
        ci_low = beta_ml - z_crit * se
        ci_high = beta_ml + z_crit * se

        return pd.DataFrame(
            {
                f"{prefix}_mean": beta_ml,
                f"{prefix}_sd": sd,
                f"{prefix}_se": se,
                f"{prefix}_ci_low": ci_low,
                f"{prefix}_ci_high": ci_high,
                f"{prefix}_n_reps": pd.Series(n_reps, index=variant_df.index, dtype="Int64"),
                f"{prefix}_rml_eps": eps,
            },
            index=variant_df.index,
        )


register_error_model(Enrich2RMLErrorModel())
