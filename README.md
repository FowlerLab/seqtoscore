# seqtoscore

Fast, cross-platform, modular barcode counting and variant scoring pipeline for **LABEL-seq**, **FACS sort-seq (VAMP-seq / MultiSTEP)**, **growth & selection assays (Enrich2)**, and **map-free library barcode diversity QC** — the Tier-1B single-experiment **Dataset of Record** in the Fowler Lab MAVE stack alongside [`FowlerLab/bclconvert`](https://github.com/FowlerLab/bclconvert), [`FowlerLab/subassembly_lite`](https://github.com/FowlerLab/subassembly_lite), [`FowlerLab/dms_basic_analysis`](https://github.com/FowlerLab/dms_basic_analysis), and [`FowlerLab/fowler-dashboard`](https://github.com/FowlerLab/fowler-dashboard).

- **Zero external CLI dependencies:** Pure Python + native PyPI wheels (`isal`, `numpy`, `pandas`, `scipy`, `matplotlib`, `pyyaml`, `click`) managed cleanly via `uv`. No Conda, R, `PEAR`, `bowtie2`, `samtools`, or Docker.
- **Native paired-end Q-score consensus:** Vectorized NumPy base-by-base quality consensus automatically rescues R1 cycle errors/`N`s using high-Q R2 mates across `direct_overlap`, `fixed_offset`, `flank_anchor`, `overlap_merge`, and `single_end` layouts.
- **Two-stage incremental architecture:**
  - **Stage 1 (`count`):** Streams each FASTQ once into an atomic, immutable `.counts.tsv.gz` + `.qc.json` cache keyed by file, map, and extraction fingerprint — supporting split/multi-run sequencing (`merge_mode=sum` or `separate_rep`), shared controls (`NOBlocker`/`TP0` counted once), and mixed orientations (`fwd` gDNA + `revcomp` cDNA) in one manifest.
  - **Stage 2 (`score`):** Fast (~1–2s) pluggable scoring, replicate error modeling (dropping incomplete replicates with a warning, auto-detecting outlier replicates in QC & Slack, declarative `exclude_replicates` and gapped-construct `position_offset_min_pos` support, and requiring `filters.min_reps >= 2` by default in multi-replicate runs), optional universal `standards.csv` calibration, and self-contained `qc_report.html` (automatically bundling copied `subassembly_lite` BC LUT QC reports). Multi-tile stitching, biological/clinical annotation, MaveDB export/upload, and versioned `ASSEMBLED_DATASETS/` publishing live downstream in [`dms_basic_analysis`](https://github.com/FowlerLab/dms_basic_analysis).

## Supported Assay Presets & Scoring Modes

| Assay Preset | Scorer | Error Model (`auto`) | Inputs & Math | Aggregation Level |
| :--- | :--- | :--- | :--- | :--- |
| `labelseq_activity` | `ratio` | `replicate_t` | `freq(pEM1) / freq(E40)` normalized to WT = 1 | Barcode → Variant (`mean`/`median`) |
| `labelseq_abundance` | `ratio` | `replicate_t` | `freq(Flag) / freq(HT)` normalized to WT = 1 | Barcode → Variant (`mean`/`median`) |
| `labelseq_interaction` | `ratio` | `replicate_t` | `freq(Strep) / freq(Flag)` normalized to WT = 1 | Barcode → Variant (`mean`/`median`) |
| `sortseq` | `weighted_bin` | `replicate_t` | Summed variant bin freqs across `Q1..Q4` (uniform `0.25..1.0` or custom), scaled WT=1 / nonsense=0 | Variant summed bin counts (VAMP-seq) |
| `growth` | `enrich2` *(auto)* | `enrich2_rml` | **2 channels:** Enrich2 log-ratio + Poisson SE (`+0.5` pseudocount)<br/>**≥3 timepoints:** Enrich2 WLS regression slope + `SE_slope` | Variant summed counts (exact Rubin et al. 2017) |
| `count_only` | `count_only` | — | Summed raw barcode counts & Option-B frequencies + full LUT coverage QC | Variant summed counts |
| `barcode-qc` *(CLI)* | Map-free | — | PE Q-consensus + 1-bp directional collapse → real unique BCs, Chao1, Good-Turing | Map-free library QC |

*(Legacy short assay aliases `activity`, `abundance`, `interaction`, `vampseq`, `multistep`, and `growth_wls` continue to resolve transparently.)*

## Quick Start

```bash
# Install environment
uv sync --extra dev

# 1. Probe one FASTQ pair against PacBio BC LUT(s) (+ optional standards.csv)
uv run seqtoscore probe sample_R1.fastq.gz --r2 sample_R2.fastq.gz \
  --map mylib=clusters_transl_softfilter.csv.gz \
  --standards standards.csv \
  --write-config config.yaml

# 2. Run Stage 1 (cached counting) + Stage 2 (scoring & QC) end-to-end
uv run seqtoscore run manifest.csv --config config.yaml --workspace results/my_expt --cpus 6

# 3. Re-score instantly from cached counts after tweaking config.yaml or adding standards.csv
uv run seqtoscore score manifest.csv --config config.yaml --workspace results/my_expt

# 4. Map-free library barcode diversity QC (pre-PacBio)
uv run seqtoscore barcode-qc --manifest barcode_qc_manifest.csv \
  --data-dir /path/to/fastqs --output-dir results/barcode_qc --cpus 4

# 5. Verify raw_data traceability & rebuild central multi-user experiment catalog
uv run seqtoscore verify results/20261118_sbg_RET_SB1_abundance_HSP90i
uv run seqtoscore catalog /shared/pipeline_outputs

# 6. Generate SGE array-job (count) + hold_jid (score) cluster scripts
uv run seqtoscore sge-script manifest.csv --config config.yaml \
  --map mylib=clusters_transl_softfilter.csv.gz \
  --workspace /shared/pipeline_outputs/LABELSEQ/20261118_sbg_my_expt \
  --output-dir /shared/pipeline_outputs/LABELSEQ/20261118_sbg_my_expt/sge
```

## For Wet-Lab Staff: Sample Naming & Sample Sheets (4 Quick Rules)

You do **not** need to hand-build an experiment manifest for `seqtoscore`. Just follow four simple habits when filling out the lab sequencing sample sheet:

1. **Keep `Sample_ID` clean (no spaces):** Use letters, numbers, `_`, or `-` and include the library, condition, channel/bin, and replicate (e.g., `EGFR_SB1_HSP90i_Flag_1`, `F8_MAVE2_anti-A2_Q1_Rep1`).
2. **Tag re-sequenced samples with `_reseq_<YYYYMMDD>`:** If you are sequencing the **exact same tubes deeper** from an earlier run, append `_reseq_<YYYYMMDD>` to `Sample_ID` (e.g., `RET_SB2_DMSO_Flag_1_reseq_20261125`) — the pipeline automatically sums reads with the earlier run (`merge_mode=sum`) before applying count cutoffs. For an **independent biological repeat**, use `_repeat_<YYYYMMDD>` (or a new replicate number) so it is scored as a separate replicate (`merge_mode=separate_rep`).
3. **Fill in the `pipeline_notes` column** with semicolon-separated `key=value` tags (`bcl2fastq` and `bcl-convert` ignore this column automatically, so it stays right in the demux sample sheet):
   - **LABEL-seq:** `pipeline=labelseq; library=RET_SB2; assay=labelseq_abundance; condition=DMSO; channel=Flag; rep=1; reseq_of=20261125`
   - **Sort-seq / FACS:** `pipeline=sortseq; library=F8_MAVE2; assay=sortseq; condition=anti-A2; bin=Q1; rep=1`
   - **Growth / Selection:** `pipeline=growth; library=GRIN2A_abu; assay=growth; condition=0728Blocker; channel=selected; rep=1`
   - **Pre-PacBio Barcode QC:** `pipeline=barcode_qc; library=ETV6_Act; stage=pre_pacbio_qc`
4. **Leave non-pipeline rows blank:** PhiX, one-off PCR tests, and unrelated controls leave `pipeline_notes` empty and are automatically skipped.

See [docs/pipeline_notes_spec.md](docs/pipeline_notes_spec.md) for the full copy-paste cheat sheet and field reference.

## Documentation

- **[Visual Lab Guide (2-page Quick Reference + Printable PDF)](https://fowler-web.gs.washington.edu/#guides/seqtoscore)** — Live guide hosted in the Fowler Lab Dashboard ([Architecture Overview](https://fowler-web.gs.washington.edu/#guides/overview))
- [docs/usage.md](docs/usage.md) — Input schemas, CLI reference, outputs (`score_*` & `std_score_*`), and troubleshooting
- [docs/architecture.md](docs/architecture.md) — Two-stage cache model, PE Q-score consensus, barcode vs. variant aggregation, and pluggable scoring/CI architecture
- [docs/agentic_manifest_workflow.md](docs/agentic_manifest_workflow.md) — Shared cluster directory layout, agentic manifest interview, and pre-launch confirmation gate
- [docs/pipeline_notes_spec.md](docs/pipeline_notes_spec.md) — Sample-sheet `pipeline_notes` specification across assays
- [docs/slack_notifications.md](docs/slack_notifications.md) — Posting run summaries & native QC PDFs to `#ngs_sequencing` via `SeqToScore Bot`
- [AGENTS.md](AGENTS.md) — Guide for AI coding & research agents
