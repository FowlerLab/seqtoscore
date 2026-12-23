# AGENTS.md — Guide for AI Coding & Research Agents

This file provides practical instructions for AI agents (Antigravity, Claude Code, Codex, Cursor, etc.) running or extending **`seqtoscore`** on behalf of users.

## 1. What This Repo Does

`seqtoscore` is a fast, cross-platform Python + native-wheel barcode counting and variant scoring pipeline for **LABEL-seq**, **FACS sort-seq (VAMP-seq / MultiSTEP)**, **growth & selection assays (Enrich2)**, and **map-free library barcode QC**. It serves as the Tier-1B single-experiment **Dataset of Record** alongside [`bclconvert`](https://github.com/FowlerLab/bclconvert) (Tier 0), [`subassembly_lite`](https://github.com/FowlerLab/subassembly_lite) (Tier 1A), [`dms_basic_analysis`](https://github.com/FowlerLab/dms_basic_analysis) (Tier 3 multi-tile assembly, biological analysis, MaveDB & `ASSEMBLED_DATASETS/`), and [`fowler-dashboard`](https://github.com/FowlerLab/fowler-dashboard).

- **Scope:** Demuxed short-read FASTQs (paired-end or single-end) + `subassembly_lite` / `pacybara` barcode-variant map(s) + optional `standards.csv` → cached per-FASTQ barcode counts → per-variant primary `score_*` (+ CI) and optional standardized `std_score_*` (+ CI), full barcode audit table, and self-contained `qc_report.html`.
- **Zero external CLI dependencies:** Do **not** introduce shell calls to `pear`, `bowtie2`, `samtools`, `Rscript`, Conda, or Docker. Everything runs inside `uv` via pure Python + PyPI wheels (`isal`, `numpy`, `pandas`, `scipy`, `matplotlib`, `pyyaml`, `click`).

## 2. Repository Map

```text
seqtoscore/
├── pyproject.toml                       # Package metadata, deps, CLI entrypoint (seqtoscore)
├── src/seqtoscore/
│   ├── cli.py                           # Click CLI: probe, count, score, run, verify, catalog, barcode-qc, import-sheet, sge-script
│   ├── config.py                        # Manifest, ExperimentConfig, YAML config dataclasses + canonical assay presets
│   ├── maps.py                          # Multi-map subassembly_lite/pacybara loader + universal standards.csv
│   ├── identity.py                      # Canonical protein-level variant identity (Simon et al. 2026) or raw
│   ├── extract.py                       # Native PE Q-score consensus merger & flank/offset/SE extractor (no PEAR)
│   ├── probe.py                         # Offline FASTQ probe (PE/SE, orientation, offsets, flanks, Q-scale)
│   ├── count.py                         # Stage 1: streaming FASTQ -> atomic immutable .counts.tsv.gz + .qc.json
│   ├── provenance.py                    # Automatic provenance.json, raw_data verify, and NFS-safe experiments.tsv/.html catalog
│   ├── barcode_qc.py                    # Map-free library barcode diversity QC (PE consensus + 1-bp collapse)
│   ├── scoring/
│   │   ├── filters.py                   # Collisions, min_count, min_freq, outlier barcodes
│   │   ├── scorers.py                   # Pluggable Scorer registry: ratio, weighted_bin, enrich2 (auto/ratio/wls), count_only
│   │   ├── error_models.py              # Pluggable ErrorModel registry: replicate_t, enrich2_rml
│   │   └── calibration.py               # Universal standard curve, guarded gain correction, classification, EV bootstrap, exclusions
│   ├── qc.py                            # Lazy Matplotlib QC plots, summary.json, qc_report.html
│   ├── slack.py                         # Pure-Python Slack Bot notifier + multi-page QC PDF bundler (#ngs_sequencing)
│   ├── sge.py                           # SGE array-job generator + messy lab pooling-sheet importer
│   └── pipeline.py                      # End-to-end orchestration (Stage 1 cache + Stage 2 scoring)
├── tests/
│   └── test_seqtoscore.py          # Fast deterministic unit + end-to-end tests
└── docs/
    ├── usage.md                         # Input schemas, CLI reference, outputs, troubleshooting
    ├── architecture.md                  # Two-stage cache model, aggregation levels, pluggable scoring/CIs
    ├── agentic_manifest_workflow.md     # Shared cluster layout + interview & pre-launch confirmation gate
    ├── pipeline_notes_spec.md           # Sample-sheet pipeline_notes specification
    └── slack_notifications.md           # SeqToScore Bot setup & #ngs_sequencing reporting guide
```

## 3. Canonical Assay Presets & Scoring Modes

- **`labelseq_activity`** (`ratio`, `pEM1 / E40`, `normalize_to=wt`, `replicate_t`)
- **`labelseq_abundance`** (`ratio`, `Flag / HT`, `normalize_to=wt`, `replicate_t`)
- **`labelseq_interaction`** (`ratio`, `Strep / Flag`, `normalize_to=wt`, `replicate_t`)
- **`sortseq`** (`weighted_bin`, `Q1..Q4` uniform `[0.25, 0.50, 0.75, 1.00]`, `normalize_to=wt_nonsense`, `replicate_t`)
- **`growth`** (`enrich2` auto-dispatch: 2 channels → `enrich2_ratio`, ≥3 timepoints → `enrich2_wls`; `enrich2_rml` meta-analysis)
- **`count_only`** (`count_only`, raw summed counts & frequencies + LUT coverage QC)
- **`barcode-qc`** (top-level CLI subcommand for map-free pre-PacBio library barcode diversity QC)

**Aggregation levels (explicitly documented for users):**
- `ratio` (`labelseq_*`) scores each **barcode** first, flags outlier barcodes, then aggregates (`mean`/`median`) barcodes → variant.
- `weighted_bin` (`sortseq`) filters collisions, low-count, & outlier barcodes, then **sums passing bin counts per variant** and computes variant-level weighted bin scores (standard VAMP-seq / Matreyek et al. 2018 math).
- `enrich2` (`growth`: `enrich2_ratio` / `enrich2_wls`) filters collisions & outlier barcodes, then **sums counts per variant** and computes Enrich2 log-ratios/WLS + exact Poisson/WLS SEs at variant level (matching Rubin et al., 2017).

## 4. Essential Commands

Always run through `uv` (set `MPLCONFIGDIR=/tmp/mpl_cache` in sandboxed environments):

```bash
uv sync --extra dev
MPLCONFIGDIR=/tmp/mpl_cache uv run pytest -v

# Probe representative FASTQ pair against barcode map(s) + optional standards.csv
uv run seqtoscore probe sample_R1.fastq.gz --r2 sample_R2.fastq.gz \
  --map araf_nterm=ARAF_clusters_transl_softfilter.csv.gz \
  --standards standards.csv --write-config config.yaml

# Run end-to-end (incremental Stage 1 cache + fresh Stage 2 scoring)
MPLCONFIGDIR=/tmp/mpl_cache uv run seqtoscore run manifest.csv \
  --config config.yaml --workspace results/araf --cpus 6

# Re-score instantly from cached counts
MPLCONFIGDIR=/tmp/mpl_cache uv run seqtoscore score manifest.csv \
  --config config.yaml --workspace results/araf

# Map-free library barcode diversity QC
MPLCONFIGDIR=/tmp/mpl_cache uv run seqtoscore barcode-qc \
  --manifest barcode_qc_manifest.csv --data-dir fastqs/ --output-dir results/bqc --cpus 4

# Preview (dry-run) or send a run summary + native QC PDF to #ngs_sequencing
MPLCONFIGDIR=/tmp/mpl_cache uv run seqtoscore notify-slack \
  results/expt1 results/expt2 --run-label 20261217 [--send]
```

## 5. Agentic Manifest Interview & Cluster Execution (UW GS SGE)

See [docs/agentic_manifest_workflow.md](docs/agentic_manifest_workflow.md) and [docs/pipeline_notes_spec.md](docs/pipeline_notes_spec.md) for the shared cluster layout (`raw_data/{illumina,pacbio}/`, `reference_data/`, `pipeline_outputs/{SUBASSEMBLY,LABELSEQ,SORTSEQ,GROWTH,LibraryBuild,ASSEMBLED_DATASETS}/`) and plain-language prompts.

### Cluster Rules (Strict)
- **Never write, modify, move, or delete any file outside the user's home directory (`$HOME` / `~`) or `/net/fowler/vol1/shared/pipeline_outputs/`** (unless the user explicitly approves an additional target path in the session), with one narrow exception below for dataset-local `AGENTS.md` notes. Keep `uv`, caches (`XDG_CACHE_HOME`, `MPLCONFIGDIR`), repos, and scratch scripts inside `$HOME` (or compute-node `$TMPDIR`), write pipeline runs strictly inside `/net/fowler/vol1/shared/pipeline_outputs/`, and keep shared experiment folders group-writable (`chmod -R g+rwX`) for `fowlerlab`.
- **Treat all data files in `raw_data/` and `reference_data/` as strictly read-only** — never modify, rename, or delete FASTQs, BAMs, standards CSVs, or `bcl2fastq`/`bcl-convert` `SampleSheet.csv` files (and never write new BC LUTs into `raw_data/`; `subassembly_lite` writes BC LUTs under `/net/fowler/vol1/shared/pipeline_outputs/SUBASSEMBLY/<run_id>/`).
  - **Dataset-local `AGENTS.md` exception (progressive disclosure):** To keep repo-wide `AGENTS.md` concise as datasets accumulate, agents **may** create or update a plain-text `AGENTS.md` inside a target `raw_data/` or `reference_data/` directory (only after confirming with the user and when directory permissions allow) to record dataset-specific quirks (e.g., overlapping legacy LUT sets, construct tags, swapped sample notes). **Always check for and read any `AGENTS.md` files in an inspected `raw_data/`/`reference_data/` directory and its parent directories up to `raw_data/` before probing or drafting manifests.**
- **Never run heavy counting/scoring on a login node** (`nexus3`). Use **SGE (`qsub`)** array jobs or an allocated `qlogin` compute node. Note that non-login `ssh gs` shells need `/opt/sge/bin/lx-amd64` on `PATH` and `/opt/sge/default/common/settings.sh` sourced (avoid `set -u` while sourcing `/etc/profile` due to `/etc/profile.d/Z97-byobu.sh`).
- **Never ask the user to paste passwords or Duo codes into chat.** Use an SSH `ControlMaster` session authenticated once by the user (`ssh -MNf gs`) and invoke commands with `ssh -o BatchMode=yes gs` so expired sessions fail cleanly instead of hanging.

### Interview & Launch Protocol
1. **User authenticates once** (`ssh -MNf gs`).
2. **Check existing catalog first & use unified library workspaces:** Read `pipeline_outputs/experiments.tsv` (if present) to see whether a workspace already exists for the same `(library, assay)` before creating a new directory.
   - **Unified Tier-1B workspace convention:** Use one living workspace per experimental unit: `<Library>_<assay_short>` (e.g., `LABELSEQ/EGFR_SB1_abundance`, `LABELSEQ/EGFR_SB2_abundance`, `LABELSEQ/EGFR_SB1-SB2_activity`, `SORTSEQ/F8_MAVE2_sortseq`) — append `_<scope>` only for genuinely distinct experimental series (e.g., different cell line or construct tag). Keep `owner` in `config.yaml` / `provenance.json` rather than in the folder name so multiple lab members can add conditions, repeats, or deeper re-sequencing to the same workspace while reusing Stage 1 `counts/`. Archive each sequencing addition's sample sheet, manifest snapshot, and SGE scripts in a dated audit subdir under `runs/<YYYYMMDD>_<run_id>/`. *(Point-in-time `LibraryBuild/` barcode QC stays dated: `<YYYYMMDD>_<owner>_<Library>_barcode_qc`.)*
   - **Canonical naming (prompt to standardize during interview):**
     - `Library`: `<GENE>_<TILE>` or `<GENE>` (HGNC uppercase gene; **no** PacBio `bc####_` prefix or `_abu`/`_act` suffix; pooled tubes: `EGFR_SB1+EGFR_SB2` / `EGFR_SB1;EGFR_SB2`).
     - `Condition`: standardize unperturbed baseline to **`Untreated`** (not `untreated`, `No_treatment`, or `Norm`), vehicle controls to **`DMSO`** / `EtOH` / `Water`, and perturbations cleanly (`HSP90i`, `SerumStarve`, `anti-A2`, `0728Blocker`, or `Drug_100nM`).
     - `Channel`: `Flag`, `Halo` (alias `HT`), `pEM1`, `E40`, `Strep`, `Q1`–`Q4`, `T0`..`Tn`.
3. **Agent reads `raw_data/` sample sheets read-only** (using `find_run_sample_sheet()` priority: (1) `SampleSheet.csv` if it already has `pipeline_notes` from integrated `bcl-convert` demux, (2) retrospective `gsheet_sample_sheet_<run>.csv`, (3) bare `SampleSheet.csv`; parses `pipeline_notes` + `_reseq_<DATE>` / `_repeat_<DATE>` `Sample_ID` tags). Archive each run's exported/copied sample sheet inside `<workspace>/runs/<YYYYMMDD>_<run_id>/` — **never** modify `bcl2fastq`/`bcl-convert`'s original `SampleSheet.csv` in `raw_data/`. Run a concise interview for genuine ambiguities:
   - **Paired vs. unpaired channels (never hard-coded):** Whenever an orphan/unpaired channel exists (e.g., `Halo_1` without `Flag_1`), ask whether replicates are **paired-lysate** (drop/omit the orphan replicate — do not pool into other reps) vs. **shared-denominator / unpaired** (reuse or pool across reps).
   - **Multi-run combining:** Confirm `merge_mode=sum` (deeper re-seq of same tubes) vs. `separate_rep` (independent repeat).
   - **Standardization & construct flags:** Prompt to normalize non-canonical `Library` / `Condition` labels (`Untreated`, `DMSO`, `HSP90i`, etc.), confirm `cterm_tagged_libraries`, `standards.csv`, and BC LUT path.
4. **Agent drafts `<expt>/manifest.csv` and runs `probe`** on representative FASTQ pair(s) to draft `<expt>/config.yaml`.
5. **Mandatory Pre-Launch Confirmation Gate:** Before submitting any SGE jobs or running full local scoring, the agent **MUST** show the user a concise summary table of the final analyses to be run (output paths, matched BC LUTs, channels/conditions/replicates, score definition/formula, key flags) and **offer to show the completed `manifest.csv` and `config.yaml`**, waiting for explicit user approval before launching.
6. **Agent generates and submits SGE jobs** (`seqtoscore sge-script` + `bash sge/submit_all.sh`), monitors with `qstat`, runs `seqtoscore verify <expt>` and `seqtoscore catalog <pipeline_outputs_root>`, and reports QC metrics + links to `qc/qc_report.html`.
7. **Post-Run Slack Summary to `#ngs_sequencing` (Bot Token + QC PDF):** After `verify --strict` and `catalog` pass for a sequencing run, check whether a Slack bot token is configured (`~/.config/fowlerlab/slack_bot_token`, `~/.config/seqtoscore/slack_bot_token`, `$SEQTOSCORE_SLACK_BOT_TOKEN`, `$SLACK_BOT_TOKEN`, or `$SEQTOSCORE_SLACK_TOKEN_FILE`):
   - **If configured:** Run `seqtoscore notify-slack <expt1> [expt2 ...] --run-label <YYYYMMDD>` (dry-run preview; pull `provenance.json` + `scores/*/qc/{summary.json,qc_report.html}` locally first if running from a laptop since cluster compute nodes lack outbound HTTPS; messages include `@channel` / `<!channel>` by default, pass `--no-channel-mention` to suppress). Show the user the exact drafted summary and compiled QC PDF attachment, and post to `#ngs_sequencing` with `--send` **only after explicit user confirmation**.
   - **If not configured:** Check `~/.config/fowlerlab/slack_prompted` and `~/.config/seqtoscore/slack_prompted`. If neither marker exists, prompt the user **once** with concise instructions from [docs/slack_notifications.md](docs/slack_notifications.md) to set up their Fowler Lab Bot token (`~/.config/fowlerlab/slack_bot_token`, `chmod 600`) so future runs can post summaries + QC PDFs to `#ngs_sequencing`. If the user chooses to skip, create `~/.config/fowlerlab/slack_prompted` so future runs do not prompt again.

## 6. Critical Invariants

- **Option B variant counts & frequencies:** `count_<ch>_j` and `freq_<ch>_j` in `variant_scores.tsv` are **pre-filter raw summed reads/frequencies** per variant per replicate per channel; exact per-barcode counts and filter flags live in `barcode_scores.tsv.gz`.
- **Unified score tracks:** `variant_scores.tsv` emits the primary assay track `score_*` (`score_1..k`, `score_mean`, `score_sd`, `score_se`, `score_ci_low`, `score_ci_high`, `score_n_reps`, plus `se_1..k` for Enrich2) and the universal standardized track `std_score_*` whenever `standards.csv` provides assigned values for the assay (works for LABEL-seq, `sortseq`/VAMP-seq, and `growth`).
- **Replicate completeness, outlier detection, & declarative exclusion:** Only complete replicates present in the manifest are scored; structurally incomplete replicates are dropped with a warning (`dropped_incomplete_replicates`). Stage 2 automatically flags outlier replicates (`detect_outlier_replicates()`, banner in `qc_report.html`, warning in `notify-slack`), and users or `dms-analysis sync-to-seqtoscore` can declare `exclude_replicates` (list or per-cell mapping) and `position_offset_min_pos` (for internal construct deletions such as BDD-F8 `pos >= 986 → +681`) directly in `config.yaml` and re-score in ~2–6 seconds without recounting. For partial-replicate variant dropout, `filters.min_reps: 2` (default, auto-clamped to `1` for single-replicate cells) routes 1-of-*R* variants with no CI to `excluded_variants.tsv` (`score_n_reps<2`), while keeping 2-of-3 variants with properly widened Student's *t* (`df = k - 1`) or Enrich2 RML CIs.
- **Catalog invariants (`provenance.py`):** `build_catalog()` scans bounded depth (`<= 3`), skips `SUBASSEMBLY` and `ASSEMBLED_DATASETS`, requires `software.name == "seqtoscore"`, records `cell_name` in `experiments.tsv`, and uses host+PID+nonce atomic temp files for NFS safety.
- **Collision semantics:** True unresolved collisions (a barcode mapping to >1 variant in a LUT, across runs, across pooled libraries, or against `standards.csv`) are always dropped (`filters.drop_collisions: true`). Pre-resolved dominant-cluster provenance tags (`collision="collision"` on unique-barcode rows in `subassembly_lite`/`pacybara` `*_softfilter.csv.gz`) are **kept by default** (`filters.drop_softfilter_collisions: false`, toggleable in Stage 2 without recounting).
- **Mid-codon stop-indel safety (`identity.py`):** Adjacent stop+deletion calls (`X_n*|Z_{n+1}-`) are classified as `X_n_Z_{n+1}delins*` (`mutation_type="delins_stop"`, `variant_category="other"`) rather than collapsed into single-codon `nonsense` (`X_n*`), preventing mid-codon artifacts or legacy `pacybara` `+2` bp shifted deletions from contaminating nonsense scores or `wt_nonsense` normalization.
- **Gain correction scale guard:** Replicate covariance gain correction (`log10` transform) only runs on strictly positive ratio scales (`supports_gain_correction=True`); it is automatically skipped on `sortseq` (`wt_nonsense`) and `enrich2` (log-space) scores.
- **Atomic cache writes:** Never write directly to `counts/<sample>.counts.tsv.gz`; always write to a PID-scoped `.tmp` file and `os.replace()`.
- **Lazy Matplotlib import:** Keep `matplotlib` imported inside plotting functions (`qc.py`, `barcode_qc.py`).
- **Pluggable extensions:** New scorers register via `register_scorer`; new error models register via `register_error_model`. Every bug fix or new mode must add a deterministic test in `tests/test_seqtoscore.py` and pass `uv run pytest -v`.
