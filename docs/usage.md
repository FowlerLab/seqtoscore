# User Guide & CLI Reference

## 1. Input Files

### A. Experiment Manifest (`manifest.csv`)
Separates experimental structure from flowcell pooling sheets. One row per FASTQ pair (or single-end FASTQ):

```csv
library,assay,condition,replicate,channel,run_id,r1,r2,merge_mode
araf_nterm,labelseq_activity,No_treatment,1,pEM1,run1,araf_pEM1_1_R1.fastq.gz,araf_pEM1_1_R2.fastq.gz,sum
araf_nterm,labelseq_activity,No_treatment,1,E40,run1,araf_E40_1_R1.fastq.gz,araf_E40_1_R2.fastq.gz,sum
```

| Column | Required | Description |
| :--- | :---: | :--- |
| `library` | yes | Library name matching `--map <name>=...`, semicolon-separated list (`sb1;sb2`), or `*` for pooled multi-library FASTQs. |
| `assay` | yes | Canonical assay preset: `labelseq_activity`, `labelseq_abundance`, `labelseq_interaction`, `sortseq`, `growth`, `count_only` (legacy aliases `activity`, `abundance`, `interaction`, `vampseq`, `growth_wls` also resolve transparently). |
| `condition` | no | Treatment arm (`No_treatment`, `DMSO`, `HSP90i`, `anti-A2`, `0728Blocker_vs_NOBlocker`, etc.). Defaults to `No_treatment`. |
| `replicate` | yes | Integer replicate index (`1`, `2`, `3`, ...). |
| `channel` | yes | Channel name: `Flag`/`HT` (`Halo`), `pEM1`/`E40`, `Strep`/`Flag`, `Q1`–`Q4` (`bin1`–`bin4`), `input`/`selected` (`gDNA`/`Halo`), or timepoints (`TP0`, `TP1`, `TP2`, `TP4`). |
| `run_id` | no | Sequencing run identifier (e.g., `20261118`). Defaults to `run1`. |
| `r1` | yes | Path to R1 `.fastq(.gz)` (relative to `--data-dir` or manifest directory). |
| `r2` | no | Path to R2 `.fastq(.gz)`; leave blank for single-end reads. |
| `merge_mode` | no | `sum` (default: sum raw barcode counts across runs for the same `(replicate, channel)` before `min_count`) or `separate_rep` (promote additional runs to new replicate indices). |
| `sample_id` | no | Optional cache key. Reusing an identical `sample_id` for the same FASTQ across conditions (e.g. shared `NOBlocker` or `TP0`) counts that FASTQ once and shares the cache. |
| `orientation` | no | Optional per-sample override (`fwd`, `revcomp`, `auto`) for mixed-orientation manifests (e.g. `fwd` gDNA + `revcomp` cDNA Halo). |

To draft a `manifest.csv` from a lab NextSeq Google Sheet export:
```bash
uv run seqtoscore-lite import-sheet 20261118_samplesheet.csv \
  --fastq-dir /path/to/demuxed_fastqs \
  --filter RET \
  --library ret_sb2 \
  --output manifest.csv
```

### B. Barcode-Variant Map(s) (`--map`)
Accepts one or more maps (`--map libA=pathA.csv.gz --map libB=pathB.csv.gz`):
- `subassembly_lite` `clusters_transl_softfilter.csv.gz` (14 columns, primary) or `clusters_transl_filtered.csv.gz` (9 columns)
- Legacy `pacybara` `*_clusters_transl_softfilter.csv` (automatically respects `collision` flags)
- Generic CSV/TSV with `barcode` and `variant` (or `aaChanges` / `hgvsp`) columns

Barcodes appearing in more than one loaded library map (e.g., libraries cloned into the same pre-barcoded backbone) are automatically flagged as cross-library collisions and excluded when `drop_collisions: true`.

### C. Universal Standards Table (`--standards standards.csv`, optional)
Works for **any** score-producing assay (`labelseq_*`, `sortseq`/VAMP-seq, `growth`):

```csv
barcode,name,role,activity_assigned,abundance_assigned,sortseq_assigned
ACGTACGTACGTACG,R509Y_std,standard,0.396,,
TGCATGCATGCATGC,Wild Type_std,standard,1.0,1.0,1.0
GCTAGCTAGCTAGCT,E695*_std,standard,,0.16,0.05
CGATCGATCGATCGA,empty_vector_std,negative_control,,,
```

- Also accepts a single generic `assigned` / `assigned_value` column (applies to whichever assay is being scored) or tidy format (`barcode, name, role, assay, assigned_value`).
- `standard_curve_fit: auto` uses `through_origin` (`y = m·x`) on strictly positive ratio scales (LABEL-seq) and `linear` (`y = m·x + b`) on `sortseq` / `enrich2` scales.
- `probe` checks `standards.csv` orientation (`fwd` vs `revcomp`) independently from library maps.

---

## 2. Output Files

Inside `<workspace>/`:
- `counts/<sample_id>.counts.tsv.gz` + `<sample_id>.qc.json` — immutable Stage 1 barcode count cache.
- `scores/<library>__<assay>__<condition>/`:
  - `variant_scores.tsv` — main variant effect table:
    - **Identity:** `library, assay, condition, variant, hgvs_p, mutation_type, variant_category, wt_aa, mut_aa, position`
    - **Support:** `total_barcodes, mean_quant_barcodes, quant_barcodes_rep_1..k, variant_frequency`
    - **Raw counts & frequencies (Option B, pre-filter):** `count_<ch>_1..k, freq_<ch>_1..k`
    - **Raw ratio / bin metric:** `ratio_1..k, ratio_mean`
    - **Primary score track:** `score_1..k, score_mean, score_sd, score_se, score_ci_low, score_ci_high, score_n_reps` *(plus `se_1..k`, `intercept_1..k`, `score_rml_eps` for Enrich2, and `raw_score_1..k` when gain correction triggers)*
    - **Standardized score track:** `std_score_1..k, std_score_mean, std_score_sd, std_score_se, std_score_ci_low, std_score_ci_high, std_score_n_reps` *(populated whenever `standards.csv` has assigned values for the assay)*
    - **Classification:** `classification, std_classification` (`low` / `wt-like` / `high` vs. synonymous 2.5%–97.5%)
  - `barcode_scores.tsv.gz` — full barcode-level audit trail (raw counts, filtered counts, collision/low-count/outlier flags, per-barcode scores, `variant_in_score_table`, `variant_exclusion_reason`).
  - `excluded_variants.tsv` — auditable table of variants excluded by `min_mean_barcodes`, C-terminal tag truncation, construct-junction bounds, or `unknown_genotype`.
  - `qc/summary.json` & `qc/qc_report.html` — machine-readable QC metrics (`score_scale`, `normalization`, correlations, LUT & theoretical recovery) and self-contained HTML report with embedded plots and copied BC LUT QC report.
