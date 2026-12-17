# Architecture & Design

## 1. Two-Stage Immutable Cache Design

`labelseq-lite` deliberately splits heavy I/O from fast statistical math:

1. **Stage 1 (`count`) — assay-agnostic, embarrassingly parallel, immutable:**
   - Each FASTQ pair (or single-end FASTQ) is counted independently against the loaded barcode registry (`library_maps` + `standards.csv`).
   - Cache entries (`counts/<sample_id>.counts.tsv.gz` + `.qc.json`) are keyed by a SHA-256 signature of `(FASTQ sizes/mtimes, target_libraries, ExtractConfig, registry_fingerprint)` and written atomically via PID-scoped temp file + `os.replace()` for NFS/SGE safety.
   - Re-running after adding a new sequencing run only counts the newly added FASTQs.
2. **Stage 2 (`score`) — pure math, always recomputed from scratch (~1–3 s):**
   - Combines cached counts per `(library, assay, condition)`.
   - When `merge_mode=sum`, raw counts for the same `(replicate, channel)` are summed across runs **before** applying `min_count`, rescuing low-depth barcodes from deeper re-sequencing.
   - When `merge_mode=separate_rep`, additional runs become new replicate indices (`rep 4, 5, ...`).

## 2. Native Paired-End Q-Score Consensus Merger (No PEAR)

Real NextSeq 2000 `2×16 bp` and `2×25 bp` LABEL-seq runs frequently exhibit elevated error rates or `N` calls (`#`, Q2) in R1 cycles 1–2 while `revcomp(R2)` carries clean Q34 (`C`) bases at those exact coordinates.

`extract.py` implements four extraction modes auto-selected by `probe.py`:
- `direct_overlap` & `fixed_offset`: vectorized NumPy byte-matrix consensus across 100k-read chunks. Agreeing bases boost Phred Q (`min(93, q1 + q2)`); disagreements select the strictly higher-Q non-`N` base; equal-Q disagreements are rejected when `reject_equal_q_conflict=true`.
- `flank_anchor`: exact `bytes.find` fast-path + optional 1-mismatch fallback to excise variable-length or offset-shifted barcodes between constant 5′/3′ flanks.
- `overlap_merge`: general ungapped R1↔`revcomp(R2)` consensus overlap search for arbitrary short-read amplicons.
- `single_end`: R1-only extraction (fixed offset or flank-anchored) with Phred Q filtering.

## 3. Pluggable Scoring & Error-Model Registries

To support future assay modalities (e.g., FACS multi-bin sorting, selection timecourses) and alternative uncertainty models (barcode-level bootstrap, Enrich2-style empirical Bayes) without refactoring:

- **`scoring/scorers.py` (`register_scorer`):** implements `Scorer.score(barcode_df, assay_cfg, filter_cfg, rep_ids) -> ScoreResult`. Ships with `RatioScorer` (`name="ratio"`), which computes depth-invariant per-barcode frequency-space ratios (`freq_num / freq_denom`), masks outlier barcodes, normalizes per replicate to WT (`WT = 1.0`), and attaches Option-B pre-filter raw counts & frequencies per replicate per channel.
- **`scoring/error_models.py` (`register_error_model`):** implements `ErrorModel.compute(variant_df, score_cols, *, prefix, alpha, barcode_df, barcode_score_cols) -> DataFrame`. Invoked identically on both `wt_score_1..k` and `std_score_1..k` so both score tracks receive consistent mean/SD/SE/CI columns. Ships with `ReplicateTErrorModel` (`name="replicate_t"`).
- **`scoring/calibration.py`:** parameterized optional modules matching Simon et al. (2026) — covariance-based replicate gain correction, standard-curve regression (`through_origin` or `linear`), synonymous percentile classification, empty-vector bootstrap DN threshold, and auditable C-terminal truncation / junction exclusion.
