# AGENTS.md — Guide for AI Coding & Research Agents

This file provides practical instructions for AI agents (Antigravity, Claude Code, Codex, Cursor, etc.) running or extending **`labelseq-lite`** on behalf of users.

## 1. What This Repo Does

`labelseq-lite` is a fast, cross-platform Python + native-wheel barcode counting and variant scoring pipeline for **LABEL-seq** (Simon et al., *Nature Methods* 2025; Simon et al., 2026), built as the downstream sibling of [`subassembly_lite`](https://github.com/FowlerLab/subassembly_lite).

- **Scope:** Demuxed short-read FASTQs (paired-end or single-end) + `subassembly_lite` barcode-variant map(s) + optional `standards.csv` → cached per-FASTQ barcode counts → per-variant `WT_score` (+ CI) and `Standard_score` (+ CI), full barcode audit table, and self-contained `qc_report.html`.
- **Zero external CLI dependencies:** Do **not** introduce shell calls to `pear`, `bowtie2`, `samtools`, `Rscript`, Conda, or Docker. Everything runs inside `uv` via pure Python + PyPI wheels (`isal`, `numpy`, `pandas`, `scipy`, `matplotlib`, `pyyaml`, `click`).

## 2. Repository Map

```text
labelseq-lite/
├── pyproject.toml                       # Package metadata, deps, CLI entrypoint (labelseq-lite)
├── src/labelseq_lite/
│   ├── cli.py                           # Click CLI: probe, count, score, run, import-sheet, sge-script
│   ├── config.py                        # Manifest & YAML config dataclasses + loaders
│   ├── maps.py                          # Multi-map subassembly_lite loader + separate standards.csv + collisions
│   ├── identity.py                      # Canonical protein-level variant identity (Simon et al. 2026) or raw
│   ├── extract.py                       # Native PE Q-score consensus merger & flank/offset/SE extractor (no PEAR)
│   ├── probe.py                         # Offline FASTQ probe (PE/SE, orientation, offsets, flanks, Q-scale)
│   ├── count.py                         # Stage 1: streaming FASTQ -> atomic immutable .counts.tsv.gz + .qc.json
│   ├── scoring/
│   │   ├── filters.py                   # Collisions, min_count, min_freq, outlier barcodes
│   │   ├── scorers.py                   # Pluggable Scorer registry (ships with `ratio`)
│   │   ├── error_models.py              # Pluggable ErrorModel registry (ships with `replicate_t`)
│   │   └── calibration.py               # Standard curve, gain correction, syn classification, EV bootstrap, exclusions
│   ├── qc.py                            # Lazy Matplotlib QC plots, summary.json, qc_report.html
│   ├── sge.py                           # SGE array-job generator + messy lab pooling-sheet importer
│   └── pipeline.py                      # End-to-end orchestration (Stage 1 cache + Stage 2 scoring)
├── tests/
│   └── test_labelseq_lite.py            # Fast deterministic unit + end-to-end tests
└── docs/
    ├── usage.md                         # Input schemas, CLI reference, outputs, troubleshooting
    └── architecture.md                  # Two-stage cache model, PE Q-score rescue, pluggable scoring/CIs
```

## 3. Essential Commands

Always run through `uv` (set `MPLCONFIGDIR=/tmp/mpl_cache` in sandboxed environments):

```bash
# Sync environment (including pytest)
uv sync --extra dev

# Run test suite (~2 seconds)
MPLCONFIGDIR=/tmp/mpl_cache uv run pytest -v

# 1. Probe one sample FASTQ pair against barcode map(s) + standards.csv to draft config.yaml
uv run labelseq-lite probe sample_R1.fastq.gz --r2 sample_R2.fastq.gz \
  --map araf_nterm=ARAF_clusters_transl_softfilter.csv.gz \
  --standards standards.csv \
  --write-config config.yaml

# 2. Smoke-test on first 100k reads per FASTQ
MPLCONFIGDIR=/tmp/mpl_cache uv run labelseq-lite run manifest.csv \
  --config config.yaml --workspace results/smoke --max-reads 100000 --skip-qc

# 3. Full local run (incremental: skips already-counted FASTQs, recomputes scoring fresh)
MPLCONFIGDIR=/tmp/mpl_cache uv run labelseq-lite run manifest.csv \
  --config config.yaml --workspace results/araf --cpus 6

# 4. Re-score after tweaking config.yaml (takes ~1-2 seconds, reuses counts/ cache!)
MPLCONFIGDIR=/tmp/mpl_cache uv run labelseq-lite score manifest.csv \
  --config config.yaml --workspace results/araf
```

## 4. Workflow A: Running Locally (or Smoke-Testing Before Cluster Submission)

1. **Validate inputs first:** Confirm the user has (a) `manifest.csv` (or run `labelseq-lite import-sheet` on an exported Google Sheet tab), (b) one or more `subassembly_lite` maps, and (c) optional `standards.csv`.
2. **Always run `probe` on one FASTQ pair first:**
   - Check `library_hit_rate` (healthy runs are typically 65–95%). If `< 30%`, STOP and check whether the wrong map, wrong flanking sequence, or low-Q sequencing run was supplied.
   - Check `pos_mismatch_rates` — NextSeq 2000 `2×16 bp` / `2×25 bp` runs frequently have elevated errors or `N`s in R1 cycles 1–2 that paired-end Q-score consensus rescues cleanly.
   - Check `library_orientation_hits` vs. `standards_orientation_hits` independently—library maps from PacBio are often `revcomp` relative to Illumina reads, while lab `standards.csv` tables may already be in read (`fwd`) orientation.
   - Check `cross_library_collisions` and `standards_library_collisions`.
3. **Smoke-test with `--max-reads 100000 --skip-qc`** before launching a multi-hundred-million-read run.
4. **Run full `count` + `score`** and inspect `<workspace>/scores/<cell>/qc/summary.json` and `qc/qc_report.html`. Report:
   - Per-FASTQ mapping rate & R1 rescue rate
   - Scored vs. excluded variant counts
   - Pairwise replicate Pearson *r* / Spearman *ρ*
   - Standard-curve slopes & *R²* (if `standards.csv` supplied)
   - Gain correction triggers (if enabled)

## 5. Workflow B: Agentic Execution on the UW Genome Sciences SGE Cluster (SSH + Duo 2FA)

Do **not** run heavy FASTQ counting on a cluster login node, and **never** ask the user to paste passwords or Duo codes into chat. Use an SSH `ControlMaster` session authenticated once by the user:

1. **User authenticates once in their own terminal** (with `~/.ssh/config` having `ControlMaster auto`, `ControlPath ~/.ssh/cm-%r@%h:%p`, `ControlPersist 12h`):
   ```bash
   ssh -MNf <gs-host>
   ```
2. **Agent verifies the multiplexed socket** (`ssh -O check <gs-host>`) and runs fast metadata/probe commands on the login node:
   ```bash
   ssh <gs-host> "cd /net/fowler/vol1/shared/<project> && uv run labelseq-lite probe ..."
   ```
3. **Agent generates and submits SGE array jobs for Stage 1 (`count`) + `-hold_jid` Stage 2 (`score`):**
   ```bash
   ssh <gs-host> "cd /net/fowler/vol1/shared/<project> && \
     uv run labelseq-lite sge-script manifest.csv \
       --map mylib=map.csv.gz --standards standards.csv --config config.yaml \
       --workspace work --output-dir sge_jobs && \
     bash sge_jobs/submit_all.sh"
   ```
4. **Monitor with `qstat`**, then inspect `work/scores/<cell>/qc/summary.json` directly over SSH (or pull back only the compact `qc_report.html` and `variant_scores.tsv`).
5. **Adding a new sequencing run later:** Append the new FASTQ rows to `manifest.csv` (`merge_mode=sum` to sum deeper sequencing of existing tubes, or `separate_rep` for an independent repeat) and re-submit. Stage 1 automatically skips already-cached FASTQs via fingerprint check; Stage 2 recomputes all scores fresh in seconds.

## 6. Critical Invariants

- **Option B variant counts & frequencies:** `count_<ch>_j` and `freq_<ch>_j` in `variant_scores.tsv` are **pre-filter raw summed reads/frequencies** per variant per replicate per channel; exact per-barcode counts and filter flags live in `barcode_scores.tsv.gz`.
- **Both score tracks are first-class:** `variant_scores.tsv` always emits `wt_score_*` (mean, SD, SE, CI) and `std_score_*` (mean, SD, SE, CI; `NaN` when no assigned standards are configured).
- **Atomic cache writes:** Never write directly to `counts/<sample>.counts.tsv.gz`; always write to a PID-scoped `.tmp` file and `os.replace()` so concurrent SGE array jobs on NFS cannot corrupt shared cache files.
- **Lazy Matplotlib import:** Keep `matplotlib` imported inside `generate_cell_qc()` in `qc.py`.
- **Pluggable extensions:** New scorers register in `scoring/scorers.py` (`register_scorer`); new error/CI models register in `scoring/error_models.py` (`register_error_model`). Every bug fix or new scorer/error model must add a deterministic test in `tests/test_labelseq_lite.py` and pass `uv run pytest -v`.
