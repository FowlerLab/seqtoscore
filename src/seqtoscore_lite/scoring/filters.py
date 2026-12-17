"""Per-barcode quality filtering and outlier detection."""

from __future__ import annotations

import numpy as np
import pandas as pd

from seqtoscore_lite.config import FilterConfig


def apply_barcode_count_filters(
    df: pd.DataFrame,
    channels: list[str],
    rep_ids: list[int],
    cfg: FilterConfig,
) -> pd.DataFrame:
    """Filter barcode collisions, minimum counts, and minimum frequencies.

    Preserves raw counts in `raw_<ch>_<rep>` and writes filtered counts to `filt_<ch>_<rep>`.
    Adds boolean audit flags `flag_collision` and `flag_low_count`.
    """
    out = df.copy()

    # 1. Collision flag: map-level collision OR barcode mapping to >1 variant in this cell
    nuniq = out.groupby("barcode")["variant"].transform("nunique")
    multi_var = nuniq > 1
    out["flag_collision"] = out["collision"].astype(bool) | multi_var

    # Copy raw -> filtered columns
    for rep in rep_ids:
        for ch in channels:
            raw_col = f"raw_{ch}_{rep}"
            filt_col = f"filt_{ch}_{rep}"
            vals = pd.to_numeric(out[raw_col], errors="coerce").astype(float)
            if cfg.drop_collisions:
                vals = vals.where(~out["flag_collision"], np.nan)
            out[filt_col] = vals

    # 2. Count cutoff per channel per replicate
    low_any = np.zeros(len(out), dtype=bool)
    for rep in rep_ids:
        for ch in channels:
            filt_col = f"filt_{ch}_{rep}"
            below = out[filt_col].notna() & (out[filt_col] < cfg.min_count)
            low_any |= below.to_numpy()
            out[filt_col] = np.where(out[filt_col] < cfg.min_count, np.nan, out[filt_col])
    out["flag_low_count"] = low_any

    # 3. Optional per-replicate frequency cutoff
    if cfg.min_freq > 0.0:
        for rep in rep_ids:
            ch_cols = [f"filt_{ch}_{rep}" for ch in channels]
            rep_sum = out[ch_cols].sum(axis=1, min_count=1)
            tot = float(np.nansum(rep_sum.to_numpy()))
            if tot > 0:
                freq = rep_sum / tot
                below_f = freq < cfg.min_freq
                for col in ch_cols:
                    out[col] = np.where(below_f, np.nan, out[col])

    return out


def flag_outlier_barcodes(
    df: pd.DataFrame,
    ratio_cols: list[str],
    cfg: FilterConfig,
) -> pd.Series:
    """Flag per-variant outlier barcodes across replicates.

    Matches Simon et al. (2026) defaults:
      - Per variant and replicate: `ratio > median + sd_threshold * std`
      - Optional `two_sided`: also flags `ratio < median - sd_threshold * std`
      - Barcode is flagged as outlier if it triggers in `>= min_replicates` replicates.
    """
    if not cfg.outlier_enabled or len(ratio_cols) < cfg.outlier_min_reps:
        return pd.Series(False, index=df.index, dtype=bool)

    flag_sum = np.zeros(len(df), dtype=np.int32)
    for col in ratio_cols:
        grp = df.groupby("variant")[col]
        med = grp.transform("median")
        sd = grp.transform("std")  # ddof=1, matching pandas default
        hi = df[col] > (med + cfg.outlier_sd * sd)
        if cfg.outlier_direction == "two_sided":
            lo = df[col] < (med - cfg.outlier_sd * sd)
            flagged = hi | lo
        else:
            flagged = hi
        flag_sum += flagged.fillna(False).to_numpy(dtype=np.int32)

    return pd.Series(flag_sum >= cfg.outlier_min_reps, index=df.index, dtype=bool)
