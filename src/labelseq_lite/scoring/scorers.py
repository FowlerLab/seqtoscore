"""Pluggable scoring models (registry pattern; ships with LABEL-seq frequency-ratio scorer)."""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Any, Protocol

import numpy as np
import pandas as pd

from labelseq_lite.config import AssayConfig, FilterConfig
from labelseq_lite.scoring.filters import apply_barcode_count_filters, flag_outlier_barcodes


@dataclass
class ScoreResult:
    """Output of a Scorer before calibration/error-model attachment."""

    variant_df: pd.DataFrame
    barcode_df: pd.DataFrame
    rep_ids: list[int]
    channels: list[str]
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
        wt_score_cols: list[str] = []

        if norm_mode == "wt":
            ref_mask = bc["variant_category"] == "WT"
        elif norm_mode == "synonymous":
            ref_mask = bc["variant_category"] == "synonymous"
        elif norm_mode == "none":
            ref_mask = pd.Series(False, index=bc.index)
        else:
            raise ValueError(f"Unknown normalize_to={assay_cfg.normalize_to!r}")

        for rep in rep_ids:
            r_col = f"ratio_{rep}"
            s_col = f"wt_score_{rep}"
            if norm_mode == "none":
                ref_mean = 1.0
            else:
                ref_vals = bc.loc[ref_mask, r_col].dropna()
                ref_mean = float(ref_vals.mean()) if len(ref_vals) > 0 else float("nan")
            wt_normalizers[rep] = ref_mean
            bc[s_col] = bc[r_col] / ref_mean if (np.isfinite(ref_mean) and ref_mean > 0) else np.nan
            wt_score_cols.append(s_col)

        # Keep only non-collision barcodes for variant aggregation if drop_collisions=True
        bc_for_agg = bc[~bc["flag_collision"]] if filter_cfg.drop_collisions else bc

        # Aggregate barcode-level ratios and WT-relative scores to variants
        agg_fn = "median" if assay_cfg.barcode_agg == "median" else "mean"
        grp = bc_for_agg.groupby("variant", sort=True)

        v_meta = grp[
            ["hgvs_p", "mutation_type", "variant_category", "wt_aa", "mut_aa", "position", "source"]
        ].first()
        v_tot_bc = grp["barcode"].size().rename("total_barcodes")

        v_ratios = grp[ratio_cols].agg(agg_fn)
        v_ratios["ratio_mean"] = v_ratios[ratio_cols].mean(axis=1)

        v_scores = grp[wt_score_cols].agg(agg_fn)
        # Preserve raw WT scores alongside (for transparency if gain correction runs later)
        v_raw_scores = v_scores.rename(
            columns={f"wt_score_{r}": f"raw_wt_score_{r}" for r in rep_ids}
        )

        # Quantified barcode support per replicate and mean across replicates
        q_counts = grp[wt_score_cols].count()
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
                    (cnt_s.astype(float) / tot_raw if tot_raw > 0 else np.nan)
                    .rename(f"freq_{ch}_{rep}")
                )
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
            metadata={
                "scorer": self.name,
                "numerator": num,
                "denominator": den,
                "normalize_to": norm_mode,
                "barcode_agg": agg_fn,
                "wt_mean_ratios": {str(k): (None if np.isnan(v) else float(v)) for k, v in wt_normalizers.items()},
                "total_raw_reads": total_raw_reads,
                "total_filtered_reads": total_filt_reads,
                "n_collision_barcodes": int(bc["flag_collision"].sum()),
                "n_outlier_barcodes": int(bc["flag_outlier"].sum()),
            },
        )


register_scorer(RatioScorer())
