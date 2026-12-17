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
