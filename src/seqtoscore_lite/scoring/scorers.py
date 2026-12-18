"""Pluggable scoring models (registry pattern; ships with LABEL-seq frequency-ratio scorer)."""

from __future__ import annotations

from dataclasses import dataclass, field
import re
from typing import Any, Protocol

import numpy as np
import pandas as pd

from seqtoscore_lite.config import AssayConfig, FilterConfig
from seqtoscore_lite.scoring.filters import apply_barcode_count_filters, flag_outlier_barcodes


@dataclass
class ScoreResult:
    """Output of a Scorer before calibration/error-model attachment."""

    variant_df: pd.DataFrame
    barcode_df: pd.DataFrame
    rep_ids: list[int]
    channels: list[str]
    has_scores: bool = True
    se_col_prefix: str | None = None
    score_scale: str = "linear"  # "linear" | "log" | "none"
    supports_gain_correction: bool = False
    metadata: dict[str, Any] = field(default_factory=dict)


class Scorer(Protocol):
    """Protocol for pluggable assay scorers (ratio, future FACS weighted_bin, etc.)."""

    name: str

    def score(
        self,
        barcode_df: pd.DataFrame,
        assay_cfg: AssayConfig,
        filter_cfg: FilterConfig,
        rep_ids: list[int],
    ) -> ScoreResult: ...


SCORERS: dict[str, Scorer] = {}


def register_scorer(scorer: Scorer) -> Scorer:
    SCORERS[scorer.name] = scorer
    return scorer


def get_scorer(name: str) -> Scorer:
    if name not in SCORERS:
        raise KeyError(f"Unknown scorer {name!r}; registered scorers: {sorted(SCORERS)}")
    return SCORERS[name]


class RatioScorer:
    """Two-channel LABEL-seq frequency-space ratio scorer.

    For each replicate j:
      1. Filter collisions, min_count, and optional min_freq on barcode counts.
      2. Compute per-barcode channel frequencies (`filt_ch_j / total_filt_ch_j`)
         and frequency-space ratio `ratio_j = freq_num_j / freq_denom_j`.
      3. Detect and mask outlier barcodes across replicates (in all replicates).
      4. Normalize each replicate to WT (or synonymous / none) so WT = 1.0 by construction.
      5. Aggregate barcode scores to variants, attaching Option-B raw summed counts &
         raw frequencies per channel per replicate.
    """

    name = "ratio"

    def score(
        self,
        barcode_df: pd.DataFrame,
        assay_cfg: AssayConfig,
        filter_cfg: FilterConfig,
        rep_ids: list[int],
    ) -> ScoreResult:
        num = assay_cfg.numerator
        den = assay_cfg.denominator
        channels = [num, den]

        bc = apply_barcode_count_filters(barcode_df, channels, rep_ids, filter_cfg)

        # Compute depth-invariant per-barcode frequency-space ratios
        ratio_cols: list[str] = []
        total_filt_reads: dict[str, float] = {}
        for rep in rep_ids:
            n_col = f"filt_{num}_{rep}"
            d_col = f"filt_{den}_{rep}"
            tot_n = float(np.nansum(bc[n_col].to_numpy(dtype=float)))
            tot_d = float(np.nansum(bc[d_col].to_numpy(dtype=float)))
            total_filt_reads[f"{num}_{rep}"] = tot_n
            total_filt_reads[f"{den}_{rep}"] = tot_d

            f_n = bc[n_col] / tot_n if tot_n > 0 else np.nan
            f_d = bc[d_col] / tot_d if tot_d > 0 else np.nan
            r_col = f"ratio_{rep}"
            bc[r_col] = f_n / f_d
            ratio_cols.append(r_col)

        # Outlier barcode removal (masked across all replicates)
        outliers = flag_outlier_barcodes(bc, ratio_cols, filter_cfg)
        bc["flag_outlier"] = outliers
        if outliers.any():
            for rep in rep_ids:
                bc.loc[outliers, [f"filt_{num}_{rep}", f"filt_{den}_{rep}", f"ratio_{rep}"]] = np.nan

        bc["ratio_mean"] = bc[ratio_cols].mean(axis=1)

        # Per-replicate reference normalization (WT = 1.0 by default)
        norm_mode = assay_cfg.normalize_to.lower()
        wt_normalizers: dict[int, float] = {}
        score_cols: list[str] = []

        if norm_mode == "wt":
            ref_mask = bc["variant_category"] == "WT"
        elif norm_mode == "synonymous":
            ref_mask = bc["variant_category"] == "synonymous"
        elif norm_mode == "none":
            ref_mask = pd.Series(False, index=bc.index)
        else:
            raise ValueError(f"Unknown normalize_to={assay_cfg.normalize_to!r}")

        norm_fallback = False
        syn_mask = bc["variant_category"] == "synonymous"
        for rep in rep_ids:
            r_col = f"ratio_{rep}"
            s_col = f"score_{rep}"
            if norm_mode == "none":
                ref_mean = 1.0
            else:
                ref_vals = bc.loc[ref_mask, r_col].dropna()
                if len(ref_vals) == 0 and norm_mode == "wt":
                    ref_vals = bc.loc[syn_mask, r_col].dropna()
                    if len(ref_vals) > 0:
                        norm_fallback = True
                ref_mean = float(ref_vals.mean()) if len(ref_vals) > 0 else float("nan")
            wt_normalizers[rep] = ref_mean
            bc[s_col] = bc[r_col] / ref_mean if (np.isfinite(ref_mean) and ref_mean > 0) else np.nan
            score_cols.append(s_col)

        # Keep only non-collision barcodes for variant aggregation if drop_collisions=True
        bc_for_agg = bc[~bc["flag_collision"]] if filter_cfg.drop_collisions else bc

        # Aggregate barcode-level ratios and normalized scores to variants
        agg_fn = "median" if assay_cfg.barcode_agg == "median" else "mean"
        grp = bc_for_agg.groupby("variant", sort=True)

        v_meta = grp[
            ["hgvs_p", "mutation_type", "variant_category", "wt_aa", "mut_aa", "position", "source"]
        ].first()
        v_tot_bc = grp["barcode"].size().rename("total_barcodes")

        v_ratios = grp[ratio_cols].agg(agg_fn)
        v_ratios["ratio_mean"] = v_ratios[ratio_cols].mean(axis=1)

        v_scores = grp[score_cols].agg(agg_fn)
        # Preserve raw pre-gain-correction scores alongside for transparency
        v_raw_scores = v_scores.rename(
            columns={f"score_{r}": f"raw_score_{r}" for r in rep_ids}
        )

        # Quantified barcode support per replicate and mean across replicates
        q_counts = grp[score_cols].count()
        q_counts.columns = [f"quant_barcodes_rep_{r}" for r in rep_ids]
        q_counts["mean_quant_barcodes"] = q_counts.mean(axis=1)

        # Option B: pre-filter RAW summed counts & frequencies per replicate per channel
        raw_sum_frames = []
        total_raw_reads: dict[str, float] = {}
        for rep in rep_ids:
            for ch in channels:
                raw_col = f"raw_{ch}_{rep}"
                tot_raw = float(np.nansum(bc_for_agg[raw_col].to_numpy(dtype=float)))
                total_raw_reads[f"{ch}_{rep}"] = tot_raw
                cnt_s = grp[raw_col].sum(min_count=1).fillna(0).astype("Int64").rename(f"count_{ch}_{rep}")
                freq_s = (
                    cnt_s.astype(float) / tot_raw
                    if tot_raw > 0
                    else pd.Series(np.nan, index=cnt_s.index, dtype=float)
                ).rename(f"freq_{ch}_{rep}")
                raw_sum_frames.extend([cnt_s, freq_s])

        variant_df = pd.concat(
            [v_meta, v_tot_bc, q_counts, *raw_sum_frames, v_ratios, v_raw_scores, v_scores],
            axis=1,
        ).reset_index()

        # Total variant read share across all channels/replicates
        all_cnt_cols = [f"count_{ch}_{rep}" for rep in rep_ids for ch in channels]
        tot_var_reads = variant_df[all_cnt_cols].astype(float).sum(axis=1)
        grand_tot = float(tot_var_reads.sum())
        variant_df["variant_frequency"] = tot_var_reads / grand_tot if grand_tot > 0 else np.nan

        return ScoreResult(
            variant_df=variant_df,
            barcode_df=bc,
            rep_ids=rep_ids,
            channels=channels,
            has_scores=True,
            score_scale="linear",
            supports_gain_correction=True,
            metadata={
                "scorer": self.name,
                "numerator": num,
                "denominator": den,
                "normalize_to": norm_mode,
                "normalize_fallback": "synonymous" if norm_fallback else None,
                "barcode_agg": agg_fn,
                "wt_mean_ratios": {str(k): (None if np.isnan(v) else float(v)) for k, v in wt_normalizers.items()},
                "total_raw_reads": total_raw_reads,
                "total_filtered_reads": total_filt_reads,
                "n_collision_barcodes": int(bc["flag_collision"].sum()),
                "n_outlier_barcodes": int(bc["flag_outlier"].sum()),
            },
        )


register_scorer(RatioScorer())


def _build_option_b_raw_frames(
    bc_for_agg: pd.DataFrame,
    grp,
    channels: list[str],
    rep_ids: list[int],
) -> tuple[list[pd.Series], dict[str, float]]:
    """Compute Option-B pre-filter raw summed counts & frequencies per replicate per channel."""
    raw_sum_frames: list[pd.Series] = []
    total_raw_reads: dict[str, float] = {}
    for rep in rep_ids:
        for ch in channels:
            raw_col = f"raw_{ch}_{rep}"
            tot_raw = float(np.nansum(bc_for_agg[raw_col].to_numpy(dtype=float)))
            total_raw_reads[f"{ch}_{rep}"] = tot_raw
            cnt_s = grp[raw_col].sum(min_count=1).fillna(0).astype("Int64").rename(f"count_{ch}_{rep}")
            freq_s = (
                cnt_s.astype(float) / tot_raw
                if tot_raw > 0
                else pd.Series(np.nan, index=cnt_s.index, dtype=float)
            ).rename(f"freq_{ch}_{rep}")
            raw_sum_frames.extend([cnt_s, freq_s])
    return raw_sum_frames, total_raw_reads


class WeightedBinScorer:
    """FACS sort-seq / VAMP-seq / MultiSTEP variant-level weighted-bin scorer.

    Standard VAMP-seq (Matreyek et al. 2018) variant-level frequency-summed math:
      1. Barcode-level QC: drop true collisions, require total barcode count across all bins
         in replicate r to be >= `filter_cfg.min_count` (preserving legitimate 0s in extreme
         bins), and remove cross-replicate outlier barcodes.
      2. Sum passing filtered barcode counts per variant per bin (naturally depth-weighting
         barcodes) and compute per-bin variant frequencies `F_{v,b,r} = C_{v,b,r} / sum_k C_{k,b,r}`
         (mathematically identical to summing barcode bin frequencies per variant).
      3. Compute variant raw weighted bin score:
         `ratio_{v,r} = sum_b (w_b * F_{v,b,r}) / sum_b F_{v,b,r}`
         using uniform weights `[1/B, 2/B, ..., 1.0]` by default (or `assay_cfg.bin_weights`).
      4. Normalize per replicate at the variant level:
         - `wt_nonsense` (default): `(ratio - med_nonsense) / (wt_ref - med_nonsense)` -> WT=1, nonsense=0
         - `wt`: `ratio / wt_ref`
         - `synonymous`: `ratio / med_syn`
         - `none`: unnormalized weighted bin score
    """

    name = "weighted_bin"

    def score(
        self,
        barcode_df: pd.DataFrame,
        assay_cfg: AssayConfig,
        filter_cfg: FilterConfig,
        rep_ids: list[int],
    ) -> ScoreResult:
        channels = assay_cfg.channel_order()
        if len(channels) < 2:
            raise ValueError(
                f"weighted_bin scorer requires >= 2 bin channels; got {channels}"
            )
        if assay_cfg.bin_weights:
            if len(assay_cfg.bin_weights) != len(channels):
                raise ValueError(
                    f"bin_weights length ({len(assay_cfg.bin_weights)}) != channels ({len(channels)})"
                )
            weights = np.asarray(assay_cfg.bin_weights, dtype=float)
        else:
            weights = np.linspace(1.0 / len(channels), 1.0, len(channels), dtype=float)

        bc = barcode_df.copy()
        nuniq = bc.groupby("barcode")["variant"].transform("nunique")
        bc["flag_collision"] = bc["collision"].astype(bool) | (nuniq > 1)

        low_any = np.zeros(len(bc), dtype=bool)
        ratio_cols: list[str] = []
        total_filt_reads: dict[str, float] = {}

        for rep in rep_ids:
            bin_mat = np.column_stack(
                [
                    pd.to_numeric(bc[f"raw_{ch}_{rep}"], errors="coerce").fillna(0.0).to_numpy(dtype=float)
                    for ch in channels
                ]
            )
            if filter_cfg.drop_collisions:
                bin_mat[bc["flag_collision"].to_numpy()] = np.nan

            rep_tot = np.nansum(bin_mat, axis=1)
            all_nan = np.isnan(bin_mat).all(axis=1)
            below = (~all_nan) & (rep_tot < filter_cfg.min_count)
            low_any |= below
            bin_mat[below | all_nan, :] = np.nan

            if filter_cfg.min_freq > 0.0:
                valid_tot = float(np.nansum(bin_mat))
                if valid_tot > 0:
                    below_f = (rep_tot / valid_tot) < filter_cfg.min_freq
                    bin_mat[below_f, :] = np.nan

            for j, ch in enumerate(channels):
                bc[f"filt_{ch}_{rep}"] = bin_mat[:, j]

            col_sums = np.nansum(bin_mat, axis=0)
            freq_mat = np.full_like(bin_mat, np.nan)
            for j in range(len(channels)):
                if col_sums[j] > 0:
                    freq_mat[:, j] = bin_mat[:, j] / col_sums[j]

            denom = np.nansum(freq_mat, axis=1)
            num = np.nansum(freq_mat * weights[None, :], axis=1)
            r_col = f"ratio_{rep}"
            with np.errstate(divide="ignore", invalid="ignore"):
                r_vals = np.where((denom > 0) & (~np.isnan(freq_mat).all(axis=1)), num / denom, np.nan)
            bc[r_col] = r_vals
            ratio_cols.append(r_col)

        bc["flag_low_count"] = low_any

        # Outlier barcode removal prior to summing passing barcode counts into variants
        outliers = flag_outlier_barcodes(bc, ratio_cols, filter_cfg)
        bc["flag_outlier"] = outliers
        if outliers.any():
            for rep in rep_ids:
                cols_to_mask = [f"filt_{ch}_{rep}" for ch in channels] + [f"ratio_{rep}"]
                bc.loc[outliers, cols_to_mask] = np.nan

        bc["ratio_mean"] = bc[ratio_cols].mean(axis=1)

        bc_for_agg = bc[~bc["flag_collision"]] if filter_cfg.drop_collisions else bc
        grp = bc_for_agg.groupby("variant", sort=True)

        v_meta = grp[
            ["hgvs_p", "mutation_type", "variant_category", "wt_aa", "mut_aa", "position", "source"]
        ].first()
        v_tot_bc = grp["barcode"].size().rename("total_barcodes")
        q_counts = grp[ratio_cols].count()
        q_counts.columns = [f"quant_barcodes_rep_{r}" for r in rep_ids]
        q_counts["mean_quant_barcodes"] = q_counts.mean(axis=1)

        # Sum passing filtered barcode counts per variant per bin, then compute bin frequencies
        # and variant-level weighted bin scores (mathematically identical to summing barcode bin
        # frequencies across barcodes of each variant).
        v_ratios = pd.DataFrame(index=v_meta.index)
        for rep in rep_ids:
            filt_cols = [f"filt_{ch}_{rep}" for ch in channels]
            v_bin_cnt = grp[filt_cols].sum(min_count=1).to_numpy(dtype=float)
            for j, ch in enumerate(channels):
                total_filt_reads[f"{ch}_{rep}"] = float(np.nansum(v_bin_cnt[:, j]))

            col_sums = np.nansum(v_bin_cnt, axis=0)
            v_freq_mat = np.full_like(v_bin_cnt, np.nan)
            for j in range(len(channels)):
                if col_sums[j] > 0:
                    v_freq_mat[:, j] = v_bin_cnt[:, j] / col_sums[j]

            denom = np.nansum(v_freq_mat, axis=1)
            num = np.nansum(v_freq_mat * weights[None, :], axis=1)
            with np.errstate(divide="ignore", invalid="ignore"):
                r_vals = np.where((denom > 0) & (~np.isnan(v_freq_mat).all(axis=1)), num / denom, np.nan)
            v_ratios[f"ratio_{rep}"] = r_vals
        v_ratios["ratio_mean"] = v_ratios[ratio_cols].mean(axis=1)

        # Variant-level per-replicate normalization (WT = 1.0, nonsense = 0.0 by default)
        norm_mode = assay_cfg.normalize_to.lower()
        wt_mask = v_meta["variant_category"] == "WT"
        syn_mask = v_meta["variant_category"] == "synonymous"
        non_mask = v_meta["variant_category"] == "nonsense"

        norm_anchors: dict[str, dict[str, float | None]] = {}
        v_scores = pd.DataFrame(index=v_meta.index)
        for rep in rep_ids:
            r_col = f"ratio_{rep}"
            s_col = f"score_{rep}"
            wt_vals = v_ratios.loc[wt_mask, r_col].dropna()
            syn_vals = v_ratios.loc[syn_mask, r_col].dropna()
            non_vals = v_ratios.loc[non_mask, r_col].dropna()
            wt_ref = (
                float(wt_vals.median())
                if len(wt_vals)
                else (float(syn_vals.median()) if len(syn_vals) else float("nan"))
            )
            non_ref = float(non_vals.median()) if len(non_vals) else float("nan")
            syn_ref = float(syn_vals.median()) if len(syn_vals) else float("nan")

            if norm_mode == "wt_nonsense" and np.isfinite(wt_ref) and np.isfinite(non_ref) and abs(wt_ref - non_ref) > 1e-9:
                v_scores[s_col] = (v_ratios[r_col] - non_ref) / (wt_ref - non_ref)
                bc[s_col] = (bc[r_col] - non_ref) / (wt_ref - non_ref)
            elif norm_mode == "wt" and np.isfinite(wt_ref) and wt_ref > 0:
                v_scores[s_col] = v_ratios[r_col] / wt_ref
                bc[s_col] = bc[r_col] / wt_ref
            elif norm_mode == "synonymous" and np.isfinite(syn_ref) and syn_ref > 0:
                v_scores[s_col] = v_ratios[r_col] / syn_ref
                bc[s_col] = bc[r_col] / syn_ref
            elif norm_mode == "none":
                v_scores[s_col] = v_ratios[r_col]
                bc[s_col] = bc[r_col]
            elif np.isfinite(wt_ref) and wt_ref > 0:
                v_scores[s_col] = v_ratios[r_col] / wt_ref
                bc[s_col] = bc[r_col] / wt_ref
            else:
                v_scores[s_col] = v_ratios[r_col]
                bc[s_col] = bc[r_col]

            norm_anchors[str(rep)] = {
                "wt_ref": None if np.isnan(wt_ref) else wt_ref,
                "nonsense_median": None if np.isnan(non_ref) else non_ref,
            }

        v_raw_scores = v_scores.rename(
            columns={f"score_{r}": f"raw_score_{r}" for r in rep_ids}
        )

        raw_sum_frames, total_raw_reads = _build_option_b_raw_frames(
            bc_for_agg, grp, channels, rep_ids
        )

        variant_df = pd.concat(
            [v_meta, v_tot_bc, q_counts, *raw_sum_frames, v_ratios, v_raw_scores, v_scores],
            axis=1,
        ).reset_index()

        all_cnt_cols = [f"count_{ch}_{rep}" for rep in rep_ids for ch in channels]
        tot_var_reads = variant_df[all_cnt_cols].astype(float).sum(axis=1)
        grand_tot = float(tot_var_reads.sum())
        variant_df["variant_frequency"] = tot_var_reads / grand_tot if grand_tot > 0 else np.nan

        return ScoreResult(
            variant_df=variant_df,
            barcode_df=bc,
            rep_ids=rep_ids,
            channels=channels,
            has_scores=True,
            score_scale="linear",
            supports_gain_correction=False,
            metadata={
                "scorer": self.name,
                "aggregation": "variant_freq_sum",
                "channels": channels,
                "bin_weights": [float(w) for w in weights],
                "normalize_to": norm_mode,
                "norm_anchors": norm_anchors,
                "total_raw_reads": total_raw_reads,
                "total_filtered_reads": total_filt_reads,
                "n_collision_barcodes": int(bc["flag_collision"].sum()),
                "n_softfilter_collision_barcodes": int(bc["softfilter_collision"].sum())
                if "softfilter_collision" in bc.columns
                else 0,
                "n_outlier_barcodes": int(bc["flag_outlier"].sum()),
            },
        )


def _enrich2_ref_counts(
    v_counts: np.ndarray,
    is_wt: np.ndarray,
    is_syn: np.ndarray,
    logr_method: str,
    pseudocount: float,
    complete_mask: np.ndarray,
) -> tuple[np.ndarray, str]:
    """Compute Enrich2 shared reference counts S_t + pseudocount for each column."""
    method = logr_method.lower()
    if method == "wt":
        if is_wt.any():
            wt_sum = np.nansum(v_counts[is_wt], axis=0)
            if np.all(wt_sum > 0):
                return wt_sum + pseudocount, "wt"
        if is_syn.any():
            syn_sum = np.nansum(v_counts[is_syn], axis=0)
            if np.all(syn_sum > 0):
                return syn_sum + pseudocount, "synonymous_fallback"
        method = "complete"

    if method == "complete":
        comp_sum = np.nansum(v_counts[complete_mask], axis=0)
        return comp_sum + pseudocount, "complete"
    if method == "full":
        full_sum = np.nansum(v_counts, axis=0)
        return full_sum + pseudocount, "full"
    raise ValueError(f"Unknown Enrich2 logr_method {logr_method!r}; expected 'wt', 'complete', or 'full'")


class Enrich2RatioScorer:
    """Enrich2 (Rubin et al. 2017) two-timepoint / two-condition log-ratio scorer.

    Exact Enrich2 math:
      - Log ratio relative to reference S_t (WT, complete, or full) with +0.5 pseudocount:
          score = [ln(c_num + eps) - ln(S_num + eps)] - [ln(c_den + eps) - ln(S_den + eps)]
      - Poisson sampling variance & standard error:
          var = 1/(c_num + eps) + 1/(c_den + eps) + 1/(S_num + eps) + 1/(S_den + eps)
          SE  = sqrt(var)
      - Supports barcode-level collision & outlier filtering before summing counts to
        variants; outputs `score_<rep>` and `se_<rep>` for Enrich2 RML meta-analysis.
    """

    name = "enrich2_ratio"

    def score(
        self,
        barcode_df: pd.DataFrame,
        assay_cfg: AssayConfig,
        filter_cfg: FilterConfig,
        rep_ids: list[int],
    ) -> ScoreResult:
        num = assay_cfg.numerator
        den = assay_cfg.denominator
        if not num or not den:
            raise ValueError("enrich2_ratio requires both `numerator` and `denominator` channels")
        channels = [num, den]
        eps = float(assay_cfg.pseudocount)

        bc = barcode_df.copy()
        nuniq = bc.groupby("barcode")["variant"].transform("nunique")
        bc["flag_collision"] = bc["collision"].astype(bool) | (nuniq > 1)

        # Require denominator (input/T0) >= min_count; allow numerator == 0 so lethal dropouts score via +eps
        low_any = np.zeros(len(bc), dtype=bool)
        ratio_cols: list[str] = []
        total_filt_reads: dict[str, float] = {}

        for rep in rep_ids:
            raw_n = pd.to_numeric(bc[f"raw_{num}_{rep}"], errors="coerce").astype(float)
            raw_d = pd.to_numeric(bc[f"raw_{den}_{rep}"], errors="coerce").astype(float)
            if filter_cfg.drop_collisions:
                raw_n = raw_n.where(~bc["flag_collision"], np.nan)
                raw_d = raw_d.where(~bc["flag_collision"], np.nan)

            below = raw_d.notna() & (raw_d < filter_cfg.min_count)
            low_any |= below.to_numpy()
            keep = raw_d.notna() & (raw_d >= filter_cfg.min_count) & raw_n.notna()

            fn = raw_n.where(keep, np.nan)
            fd = raw_d.where(keep, np.nan)
            bc[f"filt_{num}_{rep}"] = fn
            bc[f"filt_{den}_{rep}"] = fd

            tot_n = float(np.nansum(fn.to_numpy(dtype=float)))
            tot_d = float(np.nansum(fd.to_numpy(dtype=float)))
            total_filt_reads[f"{num}_{rep}"] = tot_n
            total_filt_reads[f"{den}_{rep}"] = tot_d

            r_col = f"ratio_{rep}"
            if tot_n > 0 and tot_d > 0:
                bc[r_col] = (np.log(fn + eps) - np.log(tot_n + eps)) - (
                    np.log(fd + eps) - np.log(tot_d + eps)
                )
            else:
                bc[r_col] = np.nan
            ratio_cols.append(r_col)

        bc["flag_low_count"] = low_any

        # Barcode-level outlier filtering (two-sided works well in log space, or follow config)
        outliers = flag_outlier_barcodes(bc, ratio_cols, filter_cfg)
        bc["flag_outlier"] = outliers
        if outliers.any():
            for rep in rep_ids:
                bc.loc[outliers, [f"filt_{num}_{rep}", f"filt_{den}_{rep}", f"ratio_{rep}"]] = np.nan

        bc["ratio_mean"] = bc[ratio_cols].mean(axis=1)

        bc_for_agg = bc[~bc["flag_collision"]] if filter_cfg.drop_collisions else bc
        grp = bc_for_agg.groupby("variant", sort=True)

        v_meta = grp[
            ["hgvs_p", "mutation_type", "variant_category", "wt_aa", "mut_aa", "position", "source"]
        ].first()
        v_tot_bc = grp["barcode"].size().rename("total_barcodes")

        q_counts = grp[ratio_cols].count()
        q_counts.columns = [f"quant_barcodes_rep_{r}" for r in rep_ids]
        q_counts["mean_quant_barcodes"] = q_counts.mean(axis=1)

        raw_sum_frames, total_raw_reads = _build_option_b_raw_frames(
            bc_for_agg, grp, channels, rep_ids
        )

        # Sum non-collision, non-outlier passing barcode counts per variant per replicate (Enrich2 variant level)
        is_wt = (v_meta["variant_category"] == "WT").to_numpy()
        is_syn = (v_meta["variant_category"] == "synonymous").to_numpy()

        score_frames: list[pd.Series] = []
        used_methods: dict[str, str] = {}
        ref_counts_meta: dict[str, list[float]] = {}

        for rep in rep_ids:
            c_den = grp[f"filt_{den}_{rep}"].sum(min_count=1).to_numpy(dtype=float)
            c_num = grp[f"filt_{num}_{rep}"].sum(min_count=1).to_numpy(dtype=float)
            valid = np.isfinite(c_den) & np.isfinite(c_num) & (c_den >= filter_cfg.min_count)

            pair_mat = np.column_stack([c_den, c_num])
            shared, used_m = _enrich2_ref_counts(
                pair_mat, is_wt, is_syn, assay_cfg.logr_method, eps, valid
            )
            used_methods[str(rep)] = used_m
            ref_counts_meta[str(rep)] = [float(shared[0]), float(shared[1])]

            logr = np.full(len(v_meta), np.nan, dtype=float)
            se = np.full(len(v_meta), np.nan, dtype=float)
            if valid.any() and np.all(shared > 0):
                l_den = np.log(c_den[valid] + eps) - np.log(shared[0])
                l_num = np.log(c_num[valid] + eps) - np.log(shared[1])
                logr[valid] = l_num - l_den
                var = (
                    1.0 / (c_den[valid] + eps)
                    + 1.0 / (c_num[valid] + eps)
                    + 1.0 / shared[0]
                    + 1.0 / shared[1]
                )
                se[valid] = np.sqrt(var)

            # Enrich2 convention: WT has exact score=0, SE=0 when logr_method=='wt'
            if used_m == "wt" and is_wt.any():
                logr[is_wt & valid] = 0.0
                se[is_wt & valid] = 0.0

            score_frames.append(pd.Series(logr, index=v_meta.index, name=f"ratio_{rep}"))
            score_frames.append(pd.Series(logr, index=v_meta.index, name=f"raw_score_{rep}"))
            score_frames.append(pd.Series(logr, index=v_meta.index, name=f"score_{rep}"))
            score_frames.append(pd.Series(se, index=v_meta.index, name=f"se_{rep}"))

            # Populate barcode-level score_{rep} for transparency
            bc[f"score_{rep}"] = bc[f"ratio_{rep}"]

        variant_df = pd.concat(
            [v_meta, v_tot_bc, q_counts, *raw_sum_frames, *score_frames],
            axis=1,
        ).reset_index()
        variant_df["ratio_mean"] = variant_df[[f"ratio_{r}" for r in rep_ids]].mean(axis=1)

        all_cnt_cols = [f"count_{ch}_{rep}" for rep in rep_ids for ch in channels]
        tot_var_reads = variant_df[all_cnt_cols].astype(float).sum(axis=1)
        grand_tot = float(tot_var_reads.sum())
        variant_df["variant_frequency"] = tot_var_reads / grand_tot if grand_tot > 0 else np.nan

        return ScoreResult(
            variant_df=variant_df,
            barcode_df=bc,
            rep_ids=rep_ids,
            channels=channels,
            has_scores=True,
            se_col_prefix="se",
            score_scale="log",
            supports_gain_correction=False,
            metadata={
                "scorer": self.name,
                "numerator": num,
                "denominator": den,
                "logr_method_requested": assay_cfg.logr_method,
                "logr_method_used": used_methods,
                "pseudocount": eps,
                "shared_ref_counts": ref_counts_meta,
                "total_raw_reads": total_raw_reads,
                "total_filtered_reads": total_filt_reads,
                "n_collision_barcodes": int(bc["flag_collision"].sum()),
                "n_outlier_barcodes": int(bc["flag_outlier"].sum()),
            },
        )


def vectorized_enrich2_wls(
    counts_mat: np.ndarray,
    ref_counts: np.ndarray,
    timepoints: np.ndarray,
    pseudocount: float = 0.5,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Exact vectorized Enrich2 WLS regression matching `statsmodels.WLS.fit()`.

    Parameters
    ----------
    counts_mat : ndarray, shape (n_variants, K)
        Variant counts across K >= 3 timepoints.
    ref_counts : ndarray, shape (K,)
        Enrich2 shared reference counts `S_t + pseudocount` at each timepoint.
    timepoints : ndarray, shape (K,)
        Numeric timepoints (e.g. [0, 1, 2, 4]), rescaled to x = t / max(t) in [0, 1].
    pseudocount : float
        Pseudocount (Enrich2 default 0.5).

    Returns
    -------
    slope, se_slope, intercept : ndarrays of shape (n_variants,)
    """
    n_var, k = counts_mat.shape
    if k < 3:
        raise ValueError(f"Enrich2 WLS regression requires >= 3 timepoints; got {k}")

    t_max = float(np.max(timepoints))
    if t_max <= 0:
        raise ValueError(f"Timepoints must have a positive maximum; got {timepoints}")
    x = np.asarray(timepoints, dtype=float) / t_max  # shape (K,)

    valid = np.isfinite(counts_mat).all(axis=1)
    slope = np.full(n_var, np.nan, dtype=float)
    se_slope = np.full(n_var, np.nan, dtype=float)
    intercept = np.full(n_var, np.nan, dtype=float)

    if not valid.any():
        return slope, se_slope, intercept

    c = counts_mat[valid]
    y = np.log(c + pseudocount) - np.log(ref_counts)[None, :]
    var_y = 1.0 / (c + pseudocount) + 1.0 / ref_counts[None, :]
    w = 1.0 / var_y  # shape (m, K)

    sw = w.sum(axis=1)
    xw = (w * x[None, :]).sum(axis=1) / sw
    yw = (w * y).sum(axis=1) / sw

    dx = x[None, :] - xw[:, None]
    dy = y - yw[:, None]
    sxx = (w * dx * dx).sum(axis=1)
    sxy = (w * dx * dy).sum(axis=1)

    b = np.where(sxx > 0, sxy / sxx, np.nan)
    a = yw - b * xw
    resid = y - (a[:, None] + b[:, None] * x[None, :])
    ssr = (w * resid * resid).sum(axis=1)

    # statsmodels.WLS scales parameter covariance by MSE = ssr / (K - 2)
    mse = ssr / float(k - 2)
    se_b = np.where(sxx > 0, np.sqrt(mse / sxx), np.nan)

    slope[valid] = b
    se_slope[valid] = se_b
    intercept[valid] = a
    return slope, se_slope, intercept


class Enrich2WLSScorer:
    """Enrich2 (Rubin et al. 2017) weighted linear least-squares time-series scorer (K >= 3)."""

    name = "enrich2_wls"

    def score(
        self,
        barcode_df: pd.DataFrame,
        assay_cfg: AssayConfig,
        filter_cfg: FilterConfig,
        rep_ids: list[int],
    ) -> ScoreResult:
        channels = assay_cfg.channel_order()
        if len(channels) < 3:
            raise ValueError(
                f"enrich2_wls requires >= 3 timepoint channels; got {channels}"
            )
        if assay_cfg.timepoints:
            if len(assay_cfg.timepoints) != len(channels):
                raise ValueError(
                    f"timepoints length ({len(assay_cfg.timepoints)}) != channels ({len(channels)})"
                )
            tps = np.asarray(assay_cfg.timepoints, dtype=float)
        else:
            tps = _infer_numeric_timepoints(channels)

        eps = float(assay_cfg.pseudocount)
        bc = barcode_df.copy()
        nuniq = bc.groupby("barcode")["variant"].transform("nunique")
        bc["flag_collision"] = bc["collision"].astype(bool) | (nuniq > 1)

        low_any = np.zeros(len(bc), dtype=bool)
        ratio_cols: list[str] = []
        total_filt_reads: dict[str, float] = {}

        t0_ch, tn_ch = channels[0], channels[-1]
        for rep in rep_ids:
            t0_raw = pd.to_numeric(bc[f"raw_{t0_ch}_{rep}"], errors="coerce").astype(float)
            if filter_cfg.drop_collisions:
                t0_raw = t0_raw.where(~bc["flag_collision"], np.nan)
            below = t0_raw.notna() & (t0_raw < filter_cfg.min_count)
            low_any |= below.to_numpy()
            keep = t0_raw.notna() & (t0_raw >= filter_cfg.min_count)

            for ch in channels:
                raw_c = pd.to_numeric(bc[f"raw_{ch}_{rep}"], errors="coerce").astype(float)
                if filter_cfg.drop_collisions:
                    raw_c = raw_c.where(~bc["flag_collision"], np.nan)
                filt_c = raw_c.where(keep, np.nan)
                bc[f"filt_{ch}_{rep}"] = filt_c
                total_filt_reads[f"{ch}_{rep}"] = float(np.nansum(filt_c.to_numpy(dtype=float)))

            # Quick endpoint log-ratio for barcode-level outlier flagging
            tot0 = total_filt_reads[f"{t0_ch}_{rep}"]
            totn = total_filt_reads[f"{tn_ch}_{rep}"]
            r_col = f"ratio_{rep}"
            if tot0 > 0 and totn > 0:
                bc[r_col] = (np.log(bc[f"filt_{tn_ch}_{rep}"] + eps) - np.log(totn + eps)) - (
                    np.log(bc[f"filt_{t0_ch}_{rep}"] + eps) - np.log(tot0 + eps)
                )
            else:
                bc[r_col] = np.nan
            ratio_cols.append(r_col)

        bc["flag_low_count"] = low_any
        outliers = flag_outlier_barcodes(bc, ratio_cols, filter_cfg)
        bc["flag_outlier"] = outliers
        if outliers.any():
            for rep in rep_ids:
                bc.loc[outliers, [f"filt_{ch}_{rep}" for ch in channels] + [f"ratio_{rep}"]] = np.nan
        bc["ratio_mean"] = bc[ratio_cols].mean(axis=1)

        bc_for_agg = bc[~bc["flag_collision"]] if filter_cfg.drop_collisions else bc
        grp = bc_for_agg.groupby("variant", sort=True)

        v_meta = grp[
            ["hgvs_p", "mutation_type", "variant_category", "wt_aa", "mut_aa", "position", "source"]
        ].first()
        v_tot_bc = grp["barcode"].size().rename("total_barcodes")
        q_counts = grp[ratio_cols].count()
        q_counts.columns = [f"quant_barcodes_rep_{r}" for r in rep_ids]
        q_counts["mean_quant_barcodes"] = q_counts.mean(axis=1)
        raw_sum_frames, total_raw_reads = _build_option_b_raw_frames(
            bc_for_agg, grp, channels, rep_ids
        )

        is_wt = (v_meta["variant_category"] == "WT").to_numpy()
        is_syn = (v_meta["variant_category"] == "synonymous").to_numpy()

        score_frames: list[pd.Series] = []
        used_methods: dict[str, str] = {}
        ref_counts_meta: dict[str, list[float]] = {}

        for rep in rep_ids:
            c_mat = np.column_stack(
                [grp[f"filt_{ch}_{rep}"].sum(min_count=1).to_numpy(dtype=float) for ch in channels]
            )
            valid = np.isfinite(c_mat).all(axis=1) & (c_mat[:, 0] >= filter_cfg.min_count)
            shared, used_m = _enrich2_ref_counts(
                c_mat, is_wt, is_syn, assay_cfg.logr_method, eps, valid
            )
            used_methods[str(rep)] = used_m
            ref_counts_meta[str(rep)] = [float(x) for x in shared]

            c_for_fit = np.where(valid[:, None], c_mat, np.nan)
            slope, se_slope, intercept = vectorized_enrich2_wls(
                c_for_fit, shared, tps, pseudocount=eps
            )
            if used_m == "wt" and is_wt.any():
                slope[is_wt & valid] = 0.0
                se_slope[is_wt & valid] = 0.0

            score_frames.append(pd.Series(slope, index=v_meta.index, name=f"ratio_{rep}"))
            score_frames.append(pd.Series(intercept, index=v_meta.index, name=f"intercept_{rep}"))
            score_frames.append(pd.Series(slope, index=v_meta.index, name=f"raw_score_{rep}"))
            score_frames.append(pd.Series(slope, index=v_meta.index, name=f"score_{rep}"))
            score_frames.append(pd.Series(se_slope, index=v_meta.index, name=f"se_{rep}"))
            bc[f"score_{rep}"] = bc[f"ratio_{rep}"]

        variant_df = pd.concat(
            [v_meta, v_tot_bc, q_counts, *raw_sum_frames, *score_frames],
            axis=1,
        ).reset_index()
        variant_df["ratio_mean"] = variant_df[[f"ratio_{r}" for r in rep_ids]].mean(axis=1)

        all_cnt_cols = [f"count_{ch}_{rep}" for rep in rep_ids for ch in channels]
        tot_var_reads = variant_df[all_cnt_cols].astype(float).sum(axis=1)
        grand_tot = float(tot_var_reads.sum())
        variant_df["variant_frequency"] = tot_var_reads / grand_tot if grand_tot > 0 else np.nan

        return ScoreResult(
            variant_df=variant_df,
            barcode_df=bc,
            rep_ids=rep_ids,
            channels=channels,
            has_scores=True,
            se_col_prefix="se",
            score_scale="log",
            supports_gain_correction=False,
            metadata={
                "scorer": self.name,
                "channels": channels,
                "timepoints": [float(t) for t in tps],
                "logr_method_requested": assay_cfg.logr_method,
                "logr_method_used": used_methods,
                "pseudocount": eps,
                "shared_ref_counts": ref_counts_meta,
                "total_raw_reads": total_raw_reads,
                "total_filtered_reads": total_filt_reads,
                "n_collision_barcodes": int(bc["flag_collision"].sum()),
                "n_outlier_barcodes": int(bc["flag_outlier"].sum()),
            },
        )


class CountOnlyScorer:
    """Count-and-frequency aggregator with no ratio or enrichment score calculation.

    Ideal for single-timepoint runs (e.g. TP4 gDNA waiting for Halo/TP0), library
    representation checks against a BC LUT, or multi-condition raw frequency tables.
    """

    name = "count_only"

    def score(
        self,
        barcode_df: pd.DataFrame,
        assay_cfg: AssayConfig,
        filter_cfg: FilterConfig,
        rep_ids: list[int],
    ) -> ScoreResult:
        # Discover channels present in barcode_df
        channels = assay_cfg.channel_order()
        if not channels:
            seen: list[str] = []
            for col in barcode_df.columns:
                if col.startswith("raw_"):
                    rest = col[4:]
                    parts = rest.rsplit("_", 1)
                    if len(parts) == 2 and parts[0] not in seen:
                        seen.append(parts[0])
            channels = seen

        bc = apply_barcode_count_filters(barcode_df, channels, rep_ids, filter_cfg)
        bc["flag_outlier"] = False
        bc_for_agg = bc[~bc["flag_collision"]] if filter_cfg.drop_collisions else bc
        grp = bc_for_agg.groupby("variant", sort=True)

        v_meta = grp[
            ["hgvs_p", "mutation_type", "variant_category", "wt_aa", "mut_aa", "position", "source"]
        ].first()
        v_tot_bc = grp["barcode"].size().rename("total_barcodes")

        # Quantified barcodes per replicate: count barcodes passing min_count in any channel
        q_cols = []
        for rep in rep_ids:
            rep_any = bc_for_agg[[f"filt_{ch}_{rep}" for ch in channels]].notna().any(axis=1)
            q_s = rep_any.groupby(bc_for_agg["variant"]).sum().astype("Int64").rename(f"quant_barcodes_rep_{rep}")
            q_cols.append(q_s)
        q_df = pd.concat(q_cols, axis=1)
        q_df["mean_quant_barcodes"] = q_df.mean(axis=1)

        raw_sum_frames, total_raw_reads = _build_option_b_raw_frames(
            bc_for_agg, grp, channels, rep_ids
        )

        variant_df = pd.concat(
            [v_meta, v_tot_bc, q_df, *raw_sum_frames],
            axis=1,
        ).reset_index()

        all_cnt_cols = [f"count_{ch}_{rep}" for rep in rep_ids for ch in channels]
        tot_var_reads = variant_df[all_cnt_cols].astype(float).sum(axis=1)
        grand_tot = float(tot_var_reads.sum())
        variant_df["variant_frequency"] = tot_var_reads / grand_tot if grand_tot > 0 else np.nan

        return ScoreResult(
            variant_df=variant_df,
            barcode_df=bc,
            rep_ids=rep_ids,
            channels=channels,
            has_scores=False,
            score_scale="none",
            supports_gain_correction=False,
            metadata={
                "scorer": self.name,
                "channels": channels,
                "total_raw_reads": total_raw_reads,
                "n_collision_barcodes": int(bc["flag_collision"].sum()),
                "n_outlier_barcodes": 0,
            },
        )


def _discover_barcode_df_channels(barcode_df: pd.DataFrame) -> list[str]:
    seen: list[str] = []
    for col in barcode_df.columns:
        if col.startswith("raw_"):
            rest = col[4:]
            parts = rest.rsplit("_", 1)
            if len(parts) == 2 and parts[0] not in seen:
                seen.append(parts[0])
    return seen


def _parse_timepoint_number(ch: str) -> float | None:
    m = re.search(r"(\d+(?:\.\d+)?)$", ch.strip())
    return float(m.group(1)) if m else None


def _infer_numeric_timepoints(channels: list[str]) -> np.ndarray:
    parsed = [_parse_timepoint_number(c) for c in channels]
    if all(p is not None for p in parsed) and len(set(parsed)) == len(channels):
        vals = np.asarray(parsed, dtype=float)
        if np.max(vals) > 0:
            return vals
    return np.arange(len(channels), dtype=float)


class Enrich2AutoScorer:
    """Unified Enrich2 growth/selection scorer with automatic 2-point vs. time-series dispatch.

    - 2 channels/timepoints -> `Enrich2RatioScorer` (exact Enrich2 log-ratio + Poisson SE)
    - >=3 channels/timepoints -> `Enrich2WLSScorer` (exact Enrich2 WLS regression + SE_slope)
    """

    name = "enrich2"

    def score(
        self,
        barcode_df: pd.DataFrame,
        assay_cfg: AssayConfig,
        filter_cfg: FilterConfig,
        rep_ids: list[int],
    ) -> ScoreResult:
        obs_channels = _discover_barcode_df_channels(barcode_df)
        cfg_channels = list(assay_cfg.channels) if assay_cfg.channels else obs_channels

        if len(cfg_channels) >= 3:
            # Sort channels by inferred numeric timepoint if channels weren't explicitly ordered
            if not assay_cfg.channels:
                parsed = [(_parse_timepoint_number(c), c) for c in cfg_channels]
                if all(p is not None for p, _ in parsed):
                    cfg_channels = [c for _, c in sorted(parsed, key=lambda x: x[0])]  # type: ignore[arg-type]
            eff_cfg = AssayConfig(**assay_cfg.__dict__)
            eff_cfg.channels = cfg_channels
            res = Enrich2WLSScorer().score(barcode_df, eff_cfg, filter_cfg, rep_ids)
            res.metadata["auto_dispatched_from"] = "enrich2"
            return res

        if len(cfg_channels) == 2:
            eff_cfg = AssayConfig(**assay_cfg.__dict__)
            if not (eff_cfg.numerator in obs_channels and eff_cfg.denominator in obs_channels):
                # Order by numeric timepoint if present (e.g. TP0 -> denom, TP4 -> num)
                p0, p1 = _parse_timepoint_number(cfg_channels[0]), _parse_timepoint_number(cfg_channels[1])
                if p0 is not None and p1 is not None and p0 != p1:
                    low_c, high_c = (cfg_channels[0], cfg_channels[1]) if p0 < p1 else (cfg_channels[1], cfg_channels[0])
                    eff_cfg.denominator, eff_cfg.numerator = low_c, high_c
                else:
                    eff_cfg.denominator, eff_cfg.numerator = cfg_channels[0], cfg_channels[1]
            res = Enrich2RatioScorer().score(barcode_df, eff_cfg, filter_cfg, rep_ids)
            res.metadata["auto_dispatched_from"] = "enrich2"
            return res

        raise ValueError(
            f"enrich2 growth scorer requires >= 2 timepoint/condition channels; found {cfg_channels}"
        )


register_scorer(WeightedBinScorer())
register_scorer(Enrich2AutoScorer())
register_scorer(Enrich2RatioScorer())
register_scorer(Enrich2WLSScorer())
register_scorer(CountOnlyScorer())
