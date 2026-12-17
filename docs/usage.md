# User Guide & CLI Reference

## 1. Input Files

### A. Experiment Manifest (`manifest.csv`)
Separates experimental structure from flowcell pooling sheets. One row per FASTQ pair (or single-end FASTQ):

```csv
library,assay,condition,replicate,channel,run_id,r1,r2,merge_mode
araf_nterm,activity,No_treatment,1,pEM1,run1,araf_pEM1_1_R1.fastq.gz,araf_pEM1_1_R2.fastq.gz,sum
araf_nterm,activity,No_treatment,1,E40,run1,araf_E40_1_R1.fastq.gz,araf_E40_1_R2.fastq.gz,sum
```

| Column | Required | Description |
| :--- | :---: | :--- |
| `library` | yes | Library name matching `--map <name>=...`, semicolon-separated list (`sb1;sb2`), or `*` for pooled multi-library FASTQs. |
| `assay` | yes | Assay name (built-in defaults: `activity`, `abundance`, `interaction`; custom assays defined in `config.yaml`). |
| `condition` | no | Treatment arm (`No_treatment`, `DMSO`, `HSP90i`, `SerumStarve`, `CIAR`, etc.). Defaults to `No_treatment`. |
| `replicate` | yes | Integer replicate index (`1`, `2`, `3`, ...). |
| `channel` | yes | Channel name (`Flag`/`HT` or `Halo`, `pEM1`/`E40`, `Strep`/`Flag`, or custom). |
| `run_id` | no | Sequencing run identifier (e.g., `11252026`). Defaults to `run1`. |
| `r1` | yes | Path to R1 `.fastq(.gz)` (relative to `--data-dir` or manifest directory). |
| `r2` | no | Path to R2 `.fastq(.gz)`; leave blank for single-end reads. |
| `merge_mode` | no | `sum` (default: sum raw barcode counts across runs for the same `(replicate, channel)` before `min_count`) or `separate_rep` (promote additional runs to new replicate indices). |
| `sample_id` | no | Optional unique ID for the Stage 1 cache filename (auto-generated if omitted). |

To draft a `manifest.csv` from a lab NextSeq Google Sheet export:
```bash
uv run labelseq-lite import-sheet 11252026_p4_50.csv \
  --fastq-dir /path/to/demuxed_fastqs \
  --filter RET \
  --library ret_sb2 \
  --output manifest.csv
```

### B. Barcode-Variant Map(s) (`--map`)
Accepts one or more maps (`--map libA=pathA.csv.gz --map libB=pathB.csv.gz`):
- `subassembly_lite` `clusters_transl_softfilter.csv.gz` (14 columns, primary)
- `subassembly_lite` `clusters_transl_filtered.csv.gz` (9 columns)
- Generic CSV/TSV with `barcode` and `variant` (or `aaChanges` / `hgvsp`) columns

Barcodes appearing in more than one loaded library map are automatically flagged as cross-library collisions and excluded when `drop_collisions: true`.

### C. Separate Standards Table (`--standards standards.csv`, optional)
One reusable lab file shared across libraries and assays:

```csv
barcode,name,role,activity_assigned,abundance_assigned
ACGTACGTACGTACG,R509Y_std,standard,0.396,
TGCATGCATGCATGC,Wild Type_std,standard,1.0,1.0
GCTAGCTAGCTAGCT,E695*_std,standard,,0.16
CGATCGATCGATCGA,empty_vector_std,negative_control,,
```

- `role`: `standard` (used for standard-curve fitting), `negative_control` (used for empty-vector bootstrap DN threshold; excluded from curve fit), or `wt_control`.
- Also accepts tidy format (`barcode, name, role, assay, assigned_value`).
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
    - **Frequency-space ratios:** `ratio_1..k, ratio_mean`
    - **WT-relative track:** `wt_score_1..k, wt_score_mean, wt_score_sd, wt_score_se, wt_score_ci_low, wt_score_ci_high, wt_score_n_reps` *(plus `raw_wt_score_1..k` when gain correction triggers)*
    - **Standardized track:** `std_score_1..k, std_score_mean, std_score_sd, std_score_se, std_score_ci_low, std_score_ci_high, std_score_n_reps`
    - **Classification:** `classification, std_classification` (`low` / `wt-like` / `high` vs. synonymous 2.5%–97.5%)
  - `barcode_scores.tsv.gz` — full barcode-level audit trail (raw counts, filtered counts, collision/low-count/outlier flags, per-barcode ratios & WT scores, `variant_in_score_table`, `variant_exclusion_reason`).
  - `excluded_variants.tsv` — auditable table of variants excluded by `min_mean_barcodes`, C-terminal tag truncation, construct-junction bounds, or `unknown_genotype`.
  - `qc/summary.json` & `qc/qc_report.html` — machine-readable QC metrics and self-contained HTML report with embedded diagnostic plots.
