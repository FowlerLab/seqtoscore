# Agentic Experiment Manifest Workflow

Because wet-lab sample naming inevitably varies across people and runs, `seqtoscore` pairs a lightweight `pipeline_notes` column in the sequencing sample sheets with an **agentic interview workflow** that drafts, validates, and updates each experiment's `manifest.csv` and `config.yaml`.

## Shared Cluster Directory Convention

```text
/net/fowler/vol1/shared/
├── raw_data/                                  # Immutable per-instrument-run inputs (READ-ONLY)
│   ├── pacbio/<run_id>/                       #   SampleSheet + raw PacBio .hifi_reads.bam / .fastq.gz ONLY
│   ├── illumina/<run_id>/demux/               #   SampleSheet, demuxed FASTQs, demux QC (from bclconvert)
│   └── imaging/<run_id>/
├── reference_data/
│   └── labelseq/                              # Versioned reference files (e.g. standards_v1.csv)
└── pipeline_outputs/                          # Group-writable (`chmod g+ws`) for multi-user catalog
    ├── experiments.tsv                        # Auto-rebuilt central catalog (1 row per scored cell)
    ├── experiments.html                       # Searchable/filterable HTML dashboard across all experiments
    ├── SUBASSEMBLY/<run_id>/                  # Canonical home for subassembly_lite BC LUTs + qc/
    │   ├── configs/                           #   Probed & audited <library>_parameters.txt
    │   └── runs/<library>/<prefix>_clustering/#   clusters_transl_softfilter.csv.gz, clusters_transl_filtered.csv.gz, qc/
    ├── LABELSEQ/<YYYYMMDD>_<owner>_<lib>_<assay>_<scope>/
    │   ├── manifest.csv                       #   Generated & approved via agentic workflow
    │   ├── config.yaml                        #   Probed extraction, experiment metadata & scoring params
    │   ├── provenance.json                    #   Auto-emitted traceability record (raw_data/SUBASSEMBLY paths, digests, versions)
    │   ├── counts/                            #   Stage 1 atomic per-FASTQ barcode count cache
    │   ├── scores/<library>__<assay>__<cond>/ #   variant_scores.tsv, barcode_scores.tsv.gz, excluded_variants.tsv
    │   │   └── qc/                            #   qc_report.html, summary.json, bc_lut_qc/
    │   └── sge_jobs/                          #   Generated SGE array + hold_jid scripts & logs
    ├── SORTSEQ/<YYYYMMDD>_<owner>_<lib>_<assay>_<scope>/
    ├── GROWTH/<YYYYMMDD>_<owner>_<lib>_<assay>_<scope>/
    └── LibraryBuild/<YYYYMMDD>_<owner>_barcode_qc_<scope>/
```

### Experiment Directory Naming & Status Convention
- **Directory name:** `<YYYYMMDD>_<owner>_<library>_<assay_short>_<scope>` (e.g., `20261118_sbg_RET_SB1_abundance_HSP90i`, `20261118_dfowler_F8_MAVE1_sortseq_antiA2`).
- **Status (`experiment.status` in `config.yaml`):** defaults to `active`; promote publication-ready analyses to `canonical`, mark replaced runs `superseded`, and tag scratch runs `test`.
- **Multi-user safety:** Each user writes `provenance.json` only inside their own experiment folder. `seqtoscore catalog pipeline_outputs/` reads all `provenance.json` files read-only and swaps `experiments.tsv` and `experiments.html` atomically via `.tmp.<user>.<pid>` (`0o664`) → `os.replace()`.

---

## Example Prompts (Plain Language — No Manual Sample-Sheet Copy-Pasting!)

Do **not** copy-paste rows from Google Sheets into chat; just give the agent the relevant `raw_data/` run path(s) and a short plain-language description. The agent reads the sample sheets directly.

### 1. Start a new LABEL-seq experiment
> *"Build a LABEL-seq experiment at `pipeline_outputs/LABELSEQ/2026_RET_SB1_abundance` for RET SB1 abundance (untreated + HSP90i) using Illumina runs `raw_data/illumina/261118` and `raw_data/illumina/261217`, the PacBio BC LUT in `pipeline_outputs/SUBASSEMBLY/260910`, and `reference_data/labelseq/standards_v1.csv`. Draft the manifest and ask me to confirm anything ambiguous before running."*

### 2. Add new sequencing data to an existing experiment
> *"Add new sequencing data from `raw_data/illumina/261222` to `pipeline_outputs/LABELSEQ/2026_RET_SB1_abundance`. The RET SB1 DMSO tubes were sequenced deeper so sum them with existing replicates, then re-run counting (cached) and re-score."*

### 3. Re-run an existing experiment with a new PacBio BC LUT
> *"Update `pipeline_outputs/LABELSEQ/2026_RET_SB1_abundance` to use the new BC LUT from `pipeline_outputs/SUBASSEMBLY/261220` and re-run on SGE."*

*(Because `seqtoscore`'s Stage 1 count cache hashes the BC LUT fingerprint, switching maps automatically triggers a clean recount and fresh scoring with zero stale-cache risk.)*

---

## The Agentic Interview Protocol (Step-by-Step)

When asked to create or update an experiment manifest, the agent follows these 7 steps:

1. **Check the catalog & resolve the run's sample sheet (read-only):** First inspect `pipeline_outputs/experiments.tsv` (if present) to avoid duplicating an existing experiment for the same library/run. In each `raw_data/illumina/<run>/`, `seqtoscore import-sheet <run_dir>` (and the agent) resolves sample sheets in priority order to support **both** workflows seamlessly:
   - *(a) Future `bcl-convert` demux wrapper:* `SampleSheet.csv` already contains a `pipeline_notes` column → use it directly (single source of truth).
   - *(b) Retrospective runs:* `SampleSheet.csv` lacks `pipeline_notes` → prefer an archived `gsheet_sample_sheet_<run>.csv` in the run directory (or export the finalized Google Sheet tab write-once `chmod 0444` as `gsheet_sample_sheet_<run>.csv` with user confirmation at kickoff, plus save a copy under `<expt>/source_sample_sheets/` — **never** overwrite or edit `bcl2fastq`/`bcl-convert`'s original `SampleSheet.csv` in `raw_data/`).
   - *(c) Legacy fallback:* bare `SampleSheet.csv` parsed via `Sample_ID` heuristics + interview.
   Also locate candidate `subassembly_lite` BC LUT(s) (`clusters_transl_softfilter.csv.gz` or `clusters_transl_filtered.csv.gz`) in `pipeline_outputs/SUBASSEMBLY/<run>/` (with fallback to legacy LUTs in `raw_data/pacbio/<run>/`) and versioned `standards.csv` files in `reference_data/`.
2. **Parse & match:** Extract candidate rows using `pipeline_notes` (if present), `_reseq_<DATE>` / `_repeat_<DATE>` tags in `Sample_ID` (which map automatically to `merge_mode=sum` vs. `separate_rep` without corrupting replicate numbers), and sample-name heuristics, pairing every row to its exact R1/R2 FASTQ paths. Ignore unrelated projects and PhiX on the same flowcell.
3. **Present a concise draft table + targeted interview questions ONLY for genuine ambiguities:**
   - Missing or mismatched channels/replicates (e.g., `Halo_3` absent on `261118` — exclude the unpaired `Flag_3` from paired-channel manifests; as a safety net, Stage 2 also drops incomplete replicates with a warning).
   - Multi-run combining: confirm `merge_mode=sum` (re-sequenced same tubes deeper) vs. `separate_rep` (independent repeat).
   - Condition label normalization (e.g., `HSp90` → `HSP90i`, `untreated` → `No_treatment` vs. `DMSO`).
   - Library/construct flags: C-terminal MCP tag (`cterm_tagged_libraries`, which excludes truncating variants on abundance/interaction), `standards.csv` version, and whether to skip standard curve (e.g., BRAF activity).
   - Pooled sub-libraries (`library="libA;libB"` or `"*"`).
4. **Write `manifest.csv` & run `probe`:** Write `<expt>/manifest.csv`, run `seqtoscore probe` on representative FASTQ pair(s) against the chosen BC LUT(s) + `standards.csv`, verify hit rate, orientation (`fwd`/`revcomp`), and R1/R2 overlap, and write `<expt>/config.yaml`.
5. **Pre-Launch Confirmation Gate (Required):** Before submitting any SGE jobs or running full counting/scoring, show the user a clear summary table of **every final analysis to be launched** (output directory, BC LUTs, channels/conditions/replicates, score definition/formula, key flags) and **offer to show the completed `manifest.csv` and `config.yaml` files**. Wait for explicit user confirmation before launching.
6. **Execute via SGE (or local/compute node):** Submit `seqtoscore sge-script` (`01_count_array.sge` + `-hold_jid` `02_score.sge`) or run on an allocated `qlogin` compute node—never run heavy counting on a login node.
7. **Verify, catalog & report QC summary:** Run `seqtoscore verify <expt>` to confirm full `raw_data/` traceability and `seqtoscore catalog <pipeline_outputs_root>` to refresh `experiments.tsv` + `experiments.html`. Inspect `<expt>/scores/<cell>/qc/summary.json` and report mapping rate, scored vs. excluded variants, LUT & theoretical recovery, replicate correlations, standard curve *R²*, and link to `qc/qc_report.html` (which also bundles the copied BC LUT QC report).
8. **Post run summary + QC PDF to `#ngs_sequencing` (optional Slack bot):** Preview with `seqtoscore notify-slack <expt1> [expt2 ...] --run-label <YYYYMMDD>` and post with `--send` once confirmed. If the user has not configured `~/.config/seqtoscore/slack_bot_token` yet (and has not previously opted out via `~/.config/seqtoscore/slack_prompted`), show the one-time setup instructions in [docs/slack_notifications.md](slack_notifications.md).
