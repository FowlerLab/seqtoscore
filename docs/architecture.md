# Architecture & Design

## 1. Two-Stage Immutable Cache Design

`seqtoscore` deliberately splits heavy FASTQ I/O from fast statistical math:

1. **Stage 1 (`count`) — assay-agnostic, embarrassingly parallel, immutable:**
   - Each unique FASTQ pair (or single-end FASTQ) is counted independently against the loaded barcode registry (`library_maps` + optional `standards.csv`).
   - Cache entries (`counts/<sample_id>.counts.tsv.gz` + `.qc.json`) are keyed by a SHA-256 signature of `(FASTQ sizes/mtimes, target_libraries, ExtractConfig, registry_fingerprint)` and written atomically via PID-scoped temp file + `os.replace()` for NFS/SGE safety.
   - Re-running after adding a new sequencing run only counts the newly added FASTQs; identical `sample_id`s referencing a shared control (`NOBlocker`, `TP0`) across multiple conditions are counted **once** and reused.
   - Mixed-orientation manifests (e.g., `fwd` gDNA denominator paired with `revcomp` cDNA Halo numerator) resolve orientation per sample automatically when `orientation: auto` or via the optional `orientation` manifest column.
2. **Stage 2 (`score`) — pure math, always recomputed from scratch (~1–3 s):**
   - Combines cached counts per `(library, assay, condition)`.
   - When `merge_mode=sum`, raw counts for the same `(replicate, channel)` are summed across runs **before** applying `min_count`, rescuing low-depth barcodes from deeper re-sequencing.
   - When `merge_mode=separate_rep`, additional runs become new replicate indices (`rep 4, 5, ...`).

## 2. Native Paired-End Q-Score Consensus Merger (No PEAR)

Real NextSeq 2000 `2×16 bp`, `2×18 bp`, and `2×25 bp` barcode runs frequently exhibit elevated error rates or `N` calls (`#`, Q2) in early R1 cycles while `revcomp(R2)` carries clean high-Q bases at those exact coordinates.

`extract.py` implements four extraction modes auto-selected by `probe.py`:
- `direct_overlap` & `fixed_offset`: vectorized NumPy byte-matrix consensus across 100k-read chunks. Agreeing bases boost Phred Q (`min(93, q1 + q2)`); disagreements select the strictly higher-Q non-`N` base; equal-Q disagreements are rejected when `reject_equal_q_conflict=true`.
- `flank_anchor`: exact `bytes.find` fast-path + optional 1-mismatch fallback to excise variable-length or offset-shifted barcodes between constant 5′/3′ flanks.
- `overlap_merge`: general ungapped R1↔`revcomp(R2)` consensus overlap search for arbitrary short-read amplicons.
- `single_end`: R1-only extraction (fixed offset or flank-anchored) with Phred Q filtering.

## 3. Pluggable Scoring & Error-Model Registries

### Scorers (`scoring/scorers.py` via `register_scorer`)

| Scorer | Canonical Assay Preset(s) | Aggregation Level | Math Summary |
| :--- | :--- | :--- | :--- |
| `ratio` | `labelseq_activity`, `labelseq_abundance`, `labelseq_interaction` | **Barcode → Variant** | Computes per-barcode `freq(num) / freq(den)` (requiring both channels ≥ `min_count`), flags outlier barcodes, normalizes per rep to WT=1 (fallback `synonymous`), then aggregates barcodes → variant (`mean`/`median`). |
| `weighted_bin` | `sortseq` | **Variant summed bin counts** | Filters collisions, low-count (`sum_b c_b < min_count`, preserving 0s in extreme bins), and outlier barcodes; sums passing barcode counts per variant per bin; depth-normalizes each bin to variant bin frequencies $F_{v,b}$; computes variant-level $\sum w_b F_{v,b} / \sum F_{v,b}$ (default uniform `[0.25, 0.50, 0.75, 1.00]`); and scales per rep at the variant level to WT=1 & nonsense=0 (`wt_nonsense`, matching Matreyek et al. 2018). |
| `enrich2` *(auto)* | `growth` | **Variant summed counts** | Auto-dispatches **2 channels → `enrich2_ratio`** (Rubin et al., 2017 log-ratio + `+0.5` pseudocount + exact Poisson SE) and **≥3 timepoints → `enrich2_wls`** (vectorized WLS slope on $x = t / \max(t)$ + exact `SE_slope`). Filters collisions & outlier barcodes, then sums passing counts per variant (exact Enrich2 behavior). |
| `count_only` | `count_only` | **Variant summed counts** | Aggregates raw counts & Option-B frequencies per channel/replicate with full LUT/missense coverage QC HTML and no score transformation. |

### Error Models & Replicate Dropout Policy (`scoring/error_models.py` via `register_error_model`)
- `replicate_t`: unweighted replicate mean, sample SD, SEM, and two-sided Student's *t* 95% CI with `df = k - 1` over the `k = score_n_reps` finite replicates.
- `enrich2_rml`: Demidenko (2013) / Enrich2 restricted maximum-likelihood random-effects meta-analysis combining per-replicate `(score_r, se_r^2)` into inverse-variance weighted $\hat{\beta}_{\text{ML}}$, SE, and normal 95% CI.
- `error.model: auto` *(default)* automatically selects `enrich2_rml` when per-replicate SEs are emitted (`enrich2*`) and `replicate_t` otherwise.
- **Incomplete replicates:** Before scoring, any replicate missing a required channel in the manifest (e.g., `Flag_3` present without `Halo_3`) is dropped with a logged warning and recorded under `dropped_incomplete_replicates` in `qc/summary.json`, so `mean_quant_barcodes` and `score_*` only reflect complete replicates.
- **Partial-replicate variant dropout:** `score_n_reps` records how many complete replicates produced a finite score for each variant. `filters.min_reps` defaults to `2` (automatically clamped to `1` for 1-replicate cells): variants with only 1 scored replicate in a multi-replicate run move to `excluded_variants.tsv` (`score_n_reps<2`), whereas 2-of-3 variants remain scored with a properly widened CI (`df = 1`) and `mean_quant_barcodes` averaged across all complete replicates.

### Collision Handling & Canonical Variant Identity
- **Unresolved vs. softfilter-resolved collisions (`maps.py`, `pipeline.py`):**
  - *Unresolved collisions* — a barcode mapping to >1 distinct variant in the same LUT, conflicting across runs, shared across pooled libraries, or colliding with `standards.csv` — are always dropped (`filters.drop_collisions: true`).
  - *Softfilter provenance tags* — unique-barcode rows carrying `collision="collision"` in `subassembly_lite` or `pacybara` `*_softfilter.csv.gz` (already resolved at `> 66.6%` dominant-cluster purity) — are **kept by default** (`filters.drop_softfilter_collisions: false`). Users wanting strict zero-collision barcodes can either supply `clusters_transl_filtered.csv.gz` or set `filters.drop_softfilter_collisions: true` and re-run Stage 2 (`score`) without recounting FASTQs.
- **Canonical protein identity (`identity.py`):** Mid-codon 3-nt deletions (`X_n_Y|Z_{n+1}-`) collapse to `X_n-` when `Y == Z`, `Z_{n+1}-` when `Y == X`, and `X_n_Z_{n+1}delinsY` (`3nt deletion`) otherwise — **except** when `Y == "*"`, which stays distinct as `X_n_Z_{n+1}delins*` (`mutation_type="delins_stop"`, `variant_category="other"`, `p.X_n_Z_{n+1}delinsTer`) so stop-indel artifacts (and legacy `pacybara` `+2` bp shifted deletions) never contaminate single-codon `nonsense` (`X_n*`) scores or `wt_nonsense` normalization.

### Calibration & Post-Scoring (`scoring/calibration.py`)
- **Universal standard-curve calibration (`std_score_*`):** Works for **any** score-producing assay (`labelseq_*`, `sortseq`/VAMP-seq, `growth`) when `standards.csv` supplies assigned values. With `standard_curve_fit: auto`, fits through the origin (`y = m·x`) on strictly positive ratio scales and linear (`y = m·x + b`) on zero-anchored (`sortseq`) or log-space (`enrich2`) scales.
- **Scale-guarded replicate gain correction:** Covariance-based `log10` gain correction only runs on strictly positive ratio scales (`supports_gain_correction=True`) and explicitly skips `sortseq` (`wt_nonsense`) and `enrich2` (`log`) scores.
- **Synonymous classification, EV bootstrap threshold, and C-term truncation exclusion:** Auditable rules matching Simon et al. (2026).

## 4. Map-Free Library Barcode Diversity QC (`barcode_qc.py`)

For pre-PacBio libraries with no barcode-variant map, `seqtoscore barcode-qc` reuses the exact vectorized PE Q-score consensus extractor, applies 1-bp Hamming directional error-cloud collapse (`c_parent ≥ 2·c_child − 1`), and reports unique real barcodes, Chao1 richness, Good-Turing coverage, uniformity (P90/P10, Gini), analytical rarefaction curves, and a standard `provenance.json` so `LibraryBuild` runs appear in the central experiment catalog.

## 5. Unified Tier-1B Workspaces, Provenance & Multi-User NFS-Safe Catalog (`provenance.py`)

At 100+ experiments sharing libraries and flowcells, every run must stay traceable to `raw_data/` without duplicating Stage 1 caches or introducing a fragile shared database server over NFS:
- **One living workspace per experimental unit (`pipeline_outputs/<ASSAY>/<Library>_<assay_short>[_<scope>]/`):** Accumulates conditions, repeats, and deeper re-sequencing (`merge_mode=sum` or `separate_rep`) in one canonical home (e.g., `LABELSEQ/EGFR_SB1_abundance`, `LABELSEQ/EGFR_SB2_abundance`, `LABELSEQ/EGFR_SB1-SB2_activity`), reusing Stage 1 `counts/` and recording each sequencing addition's exported sample sheet, manifest snapshot, and SGE scripts under `runs/<YYYYMMDD>_<run_id>/`. Pooled-tube and solo-tile FASTQs can coexist in the same manifest (`_expand_cells()` routes each row independently) and always emit identical-schema per-tile cells (`scores/<Library>__<assay>__<Condition>/`) for downstream multi-tile assembly in `dms_basic_analysis` (`ASSEMBLED_DATASETS/`, which holds immutable versioned releases and checks upstream `variant_scores.tsv` SHA-256 freshness).
- **Per-experiment source of truth (`<workspace>/provenance.json`):** Written atomically at the end of every `run`, `score`, and `barcode-qc`. Records experiment metadata (`id`, `owner`, `status`, `description`, `tags`), `seqtoscore` version + git SHA, resolved absolute paths + sizes + mtimes + SHA-256 digests of every FASTQ, BC LUT, `standards.csv`, manifest, and config, plus per-cell scored counts and QC summaries.
- **Verification (`seqtoscore verify`):** Audits every input path and scored output recorded in `provenance.json`, flagging missing files, modified inputs (size/mtime drift), or inputs outside expected `raw_data/` roots.
- **Multi-user NFS-safe catalog (`seqtoscore catalog <pipeline_outputs_root>`):** Reads every `**/provenance.json` read-only (depth `<= 3`; `runs/` contains no `provenance.json`) and rebuilds `experiments.tsv` + searchable `experiments.html` atomically via user+PID-scoped `.tmp.<user>.<pid>` (`0o664`) + `os.replace()`. Zero SQLite/file-locking contention across concurrent SGE jobs or multiple users (requires `chmod g+ws` on `pipeline_outputs/`).
