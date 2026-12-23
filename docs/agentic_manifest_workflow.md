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
    ├── LABELSEQ/<Library>_<assay_short>[_<scope>]/  # Unified living workspace per experimental unit
    │   ├── manifest.csv                             #   Living master manifest (-> raw_data/illumina/<run>/demux/)
    │   ├── config.yaml                              #   Probed extraction, experiment metadata & scoring params
    │   ├── provenance.json                          #   Auto-emitted traceability across ALL linked raw_data runs
    │   ├── counts/                                  #   Shared Stage 1 atomic per-FASTQ barcode count cache
    │   ├── scores/<Library>__<assay>__<Condition>/  #   Latest merged variant_scores.tsv, barcode_scores.tsv.gz, qc/
    │   └── runs/<YYYYMMDD>_<run_id>/                #   Dated audit record per sequencing addition (source_gsheet, manifest_snapshot, sge_jobs/)
    ├── SORTSEQ/<Library>_sortseq[_<scope>]/
    ├── GROWTH/<Library>_growth[_<scope>]/
    ├── LibraryBuild/<YYYYMMDD>_<owner>_<Library>_barcode_qc/
    └── ASSEMBLED_DATASETS/<GENE>/<dataset_id>/      # Tier 3 immutable versioned releases (+ latest_<track>)
```

### Unified Tier-1B Workspace & Canonical Naming Convention
- **Workspace directory name:** `<Library>_<assay_short>` (e.g., `LABELSEQ/EGFR_SB1_abundance`, `LABELSEQ/EGFR_SB2_abundance`, `LABELSEQ/EGFR_SB1-SB2_activity`, `SORTSEQ/F8_MAVE2_sortseq`). Append `_<scope>` only for a genuinely distinct experimental series (e.g., different cell line or construct tag). Keep `owner` in `config.yaml`/`provenance.json` rather than in the folder name so multiple lab members can add conditions, repeats, or deeper re-sequencing to the same workspace while reusing Stage 1 `counts/`.
- **Dated per-run audit subdirs (`runs/<YYYYMMDD>_<run_id>/`):** Whenever a new Illumina run is added to a workspace, archive its exported sample sheet, manifest snapshot, and SGE scripts inside `runs/<YYYYMMDD>_<run_id>/` (no `provenance.json` inside `runs/`, so `experiments.tsv` shows one clean active row per `(Library, Assay, Condition)`).
- **Canonical naming across all 4 tiers:**
  - `Gene`: Official HGNC uppercase (`EGFR`, `RET`, `ETV6`, `SUFU`, `F8`, `GRIN2A`).
  - `Library`: `<GENE>_<TILE>` or `<GENE>` for single-tile ORFs (`EGFR_SB1`, `EGFR_SB2`, `F8_MAVE2`, `ETV6`; pooled tubes: `EGFR_SB1+EGFR_SB2`) — **no** PacBio `bc####_` prefix or `_abu`/`_act` suffix.
  - `Condition`: Standardize unperturbed baseline to **`Untreated`** (avoid `untreated`, `No_treatment`, `Norm`), vehicle controls to **`DMSO`** / `EtOH` / `Water`, and perturbations consistently (`HSP90i`, `SerumStarve`, `anti-A2`, `0728Blocker`, or `Drug_100nM`).
  - `Channel` / `Bin`: `Flag`, `Halo` (alias `HT`); `pEM1`, `E40`; `Strep`, `Flag`; `Q1`–`Q4`; `T0`..`Tn`.
- **Interoperability with `ASSEMBLED_DATASETS/`:** Tier 1B workspaces are living per-tile Datasets of Record; Tier 3 `dms-analysis publish` creates immutable versioned releases (`<YYYYMMDD>_<track>_vN` + `latest_<track>`) and checks upstream `variant_scores.tsv` SHA-256 digests so updating a living Tier 1B workspace automatically flags downstream snapshots as `stale` without path changes. Pooled-tube workspaces (`EGFR_SB1-SB2_activity/`) still emit separate per-tile score cells and can mix pooled + solo FASTQs seamlessly via `_expand_cells()`.
- **Status (`experiment.status` in `config.yaml`):** defaults to `active`; promote publication-ready analyses to `canonical`, mark replaced runs `superseded`, and tag scratch runs `test`.
- **Multi-user safety:** Each user writes `provenance.json` only inside their own experiment folder. `seqtoscore catalog pipeline_outputs/` reads all `provenance.json` files read-only and swaps `experiments.tsv` and `experiments.html` atomically via `.tmp.<user>.<pid>` (`0o664`) → `os.replace()`.

---

## Example Prompts (Plain Language — No Manual Sample-Sheet Copy-Pasting!)

Do **not** copy-paste rows from Google Sheets into chat; just give the agent the relevant `raw_data/` run path(s) and a short plain-language description. The agent reads the sample sheets directly.

### 1. Start a new LABEL-seq workspace
> *"Build a LABEL-seq workspace at `pipeline_outputs/LABELSEQ/EGFR_SB2_abundance` for `EGFR_SB2` abundance (`Untreated`, `DMSO`, `HSP90i`) using Illumina run `raw_data/illumina/261222_VH02694_7_222J55CNX` and the PacBio BC LUT in `pipeline_outputs/SUBASSEMBLY/`. Draft the manifest and ask me to confirm anything ambiguous before running."*

### 2. Add new sequencing data to an existing workspace
> *"Add new sequencing data from `raw_data/illumina/261222_VH02694_7_222J55CNX` to `pipeline_outputs/LABELSEQ/EGFR_SB1_abundance`. Archive the run under `runs/`, count only the new FASTQs (reusing cached counts), and re-score."*

### 3. Re-run an existing workspace with a new PacBio BC LUT
> *"Update `pipeline_outputs/LABELSEQ/EGFR_SB1_abundance` to use the new BC LUT from `pipeline_outputs/SUBASSEMBLY/261220` and re-run on SGE."*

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
   - **Paired vs. unpaired channels (context-dependent — always ask):** When an orphan/unpaired channel is present (e.g., `Halo_1` without `Flag_1`), ask whether the experiment uses **paired lysate pull-downs** (omit/drop the orphan replicate — do not pool across reps) vs. a **shared-denominator / unpaired design** (reuse or pool across reps). As a safety net, Stage 2 never silently scores incomplete replicates and logs `dropped_incomplete_replicates`.
   - **Multi-run combining:** Confirm `merge_mode=sum` (re-sequenced same tubes deeper) vs. `separate_rep` (independent repeat).
   - **Canonical naming normalization:** Prompt the user to standardize `Library` (`<GENE>_<TILE>` without `bc####_` / `_abu` / `_act`) and `Condition` (**`Untreated`** for unperturbed baseline, **`DMSO`** for vehicle, `HSP90i`, `SerumStarve`, etc.) before writing `manifest.csv`.
   - **Library/construct flags:** C-terminal MCP tag (`cterm_tagged_libraries`, which excludes truncating variants on abundance/interaction), `standards.csv` version, and whether to skip standard curve (e.g., BRAF activity).
   - **Pooled sub-libraries (`library="libA;libB"` or `"*"`):** Note that pooled-tube FASTQs and single-tile FASTQs can coexist in the same workspace (`_expand_cells()` routes each row independently) and always produce identical-schema per-tile score cells for `dms_basic_analysis`.
4. **Write `manifest.csv` & run `probe`:** Write `<expt>/manifest.csv`, run `seqtoscore probe` on representative FASTQ pair(s) against the chosen BC LUT(s) + `standards.csv`, verify hit rate, orientation (`fwd`/`revcomp`), and R1/R2 overlap, and write `<expt>/config.yaml`.
5. **Pre-Launch Confirmation Gate (Required):** Before submitting any SGE jobs or running full counting/scoring, show the user a clear summary table of **every final analysis to be launched** (output directory, BC LUTs, channels/conditions/replicates, score definition/formula, key flags) and **offer to show the completed `manifest.csv` and `config.yaml` files**. Wait for explicit user confirmation before launching.
6. **Execute via SGE (or local/compute node):** Submit `seqtoscore sge-script` (`01_count_array.sge` + `-hold_jid` `02_score.sge`) or run on an allocated `qlogin` compute node—never run heavy counting on a login node.
7. **Verify, catalog & report QC summary:** Run `seqtoscore verify <expt>` to confirm full `raw_data/` traceability and `seqtoscore catalog <pipeline_outputs_root>` to refresh `experiments.tsv` + `experiments.html`. Inspect `<expt>/scores/<cell>/qc/summary.json` and report mapping rate, scored vs. excluded variants, LUT & theoretical recovery, replicate correlations, standard curve *R²*, and link to `qc/qc_report.html` (which also bundles the copied BC LUT QC report).
8. **Post run summary + QC PDF to `#ngs_sequencing` (optional Slack bot):** Preview with `seqtoscore notify-slack <expt1> [expt2 ...] --run-label <YYYYMMDD>` and post with `--send` once confirmed. If the user has not configured `~/.config/seqtoscore/slack_bot_token` yet (and has not previously opted out via `~/.config/seqtoscore/slack_prompted`), show the one-time setup instructions in [docs/slack_notifications.md](slack_notifications.md).
