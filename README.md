# labelseq-lite

A fast, cross-platform, modular barcode counting and variant scoring pipeline for **LABEL-seq** ([Simon, Fowler & Maly, *Nature Methods* 2025](https://pmc.ncbi.nlm.nih.gov/articles/PMC11785348/); Simon et al., 2026) — designed as the downstream sibling of [`subassembly_lite`](https://github.com/FowlerLab/subassembly_lite).

Runs on **a laptop/desktop or an SGE HPC cluster** with **zero Conda, zero R, zero PEAR, and zero Docker dependencies**.

## Why `labelseq-lite`?

- **Two-stage immutable cache (`count` → `score`):**
  - **Stage 1 (`count`):** streams demuxed FASTQs with `isal` + vectorized NumPy paired-end Q-score consensus merging (no PEAR subprocesses!) into compact, atomic per-FASTQ count caches (`counts/<sample_id>.counts.tsv.gz`, ~1–3 MB each). Adding a new sequencing run only counts the new FASTQs.
  - **Stage 2 (`score`):** recomputes all variant scores, CIs, and QC fresh in ~1–3 seconds from cached counts—supporting `merge_mode: sum` (summing deeper re-sequencing of the same tubes *before* `min_count` filtering) and `merge_mode: separate_rep` (independent repeat runs).
- **Handles real-world NextSeq reads cleanly:** auto-discovers `2×16 bp`, `2×25 bp` (15-bp barcodes + flanks), variable-length barcodes, single-end reads, and forward vs. reverse-complement orientation independently for library maps and `standards.csv` via `labelseq-lite probe`. Base-by-base Q-score consensus automatically rescues R1 cycle 1–2 errors and `N` calls.
- **First-class dual scores & confidence intervals:** emits both **WT-relative scores** (`wt_score_1..k`, mean, SD, SE, 95% CI) and **Standard-curve calibrated scores** (`std_score_1..k`, mean, SD, SE, 95% CI) alongside pre-filter per-replicate, per-channel raw counts & frequencies.
- **Pluggable & parameterized:** clean registries for custom `Scorer`s (ratio today; FACS/timecourse later) and `ErrorModel`s (`replicate_t` today; barcode bootstrap / hierarchical EB later), plus optional Simon et al. 2026 modules (outlier barcodes, covariance replicate gain correction, synonymous classification, empty-vector bootstrap DN threshold, C-terminal MCP tag truncation exclusion).
- **Multi-library pooling & separate `standards.csv`:** accepts multiple `subassembly_lite` barcode-variant maps (`--map libA=... --map libB=...`) with automatic cross-library collision checks, plus a single reusable lab `standards.csv`.
- **Cluster-ready (SGE):** atomic NFS-safe cache writes, `--sample-index` for SGE array jobs, and `labelseq-lite sge-script` to generate ready-to-submit `01_count_array.sge` + `02_score.sge` (`-hold_jid`) scripts.

## Installation

Requires [`uv`](https://docs.astral.sh/uv/) (Python 3.11+):

```bash
git clone https://github.com/FowlerLab/labelseq-lite.git
cd labelseq-lite
uv sync
uv run labelseq-lite --help
```

## Quick Start

### 1. Probe your FASTQ against your `subassembly_lite` map + `standards.csv`
```bash
uv run labelseq-lite probe sample_R1.fastq.gz --r2 sample_R2.fastq.gz \
  --map araf_nterm=ARAF_clusters_transl_softfilter.csv.gz \
  --standards standards.csv \
  --write-config config.yaml
```

### 2. Run Stage 1 (cached counting) + Stage 2 (scoring & QC)
```bash
uv run labelseq-lite run manifest.csv \
  --config config.yaml \
  --data-dir /path/to/fastqs \
  --workspace results/araf \
  --cpus 6
```

### 3. Tweak scoring parameters and re-score in ~2 seconds (reuses `counts/` cache)
```bash
uv run labelseq-lite score manifest.csv \
  --config config.yaml \
  --workspace results/araf
```

### 4. Generate SGE cluster array jobs
```bash
uv run labelseq-lite sge-script manifest.csv \
  --map araf_nterm=ARAF_clusters_transl_softfilter.csv.gz \
  --standards standards.csv \
  --config config.yaml \
  --data-dir /net/fowler/vol1/shared/fastqs \
  --workspace /net/fowler/vol1/shared/work/araf \
  --output-dir sge_jobs
bash sge_jobs/submit_all.sh
```

## Documentation

- **[User Guide & CLI Reference](docs/usage.md)** — `manifest.csv`, `standards.csv`, `config.yaml`, output column schemas, and `import-sheet`.
- **[`pipeline_notes` Spec](docs/pipeline_notes_spec.md)** — Shared sample-sheet annotation conventions across LABEL-seq, VISSEQ/FACS, selection/gDNA, and LibraryBuild.
- **[Agentic Manifest Workflow](docs/agentic_manifest_workflow.md)** — Cluster directory layout (`raw_data/`, `reference_data/labelseq/`, `pipeline_outputs/`), plain-language prompts, and interactive manifest interview protocol.
- **[Architecture & Algorithms](docs/architecture.md)** — Two-stage caching, paired-end Q-score consensus, canonical variant identity, and pluggable scorer/error-model extension points.
- **[AI Agent Guide (`AGENTS.md`)](AGENTS.md)** — Local and SGE cluster (SSH `ControlMaster` + Duo 2FA) playbooks for coding agents.

## Development

```bash
uv sync --extra dev
MPLCONFIGDIR=/tmp/mpl_cache uv run pytest -v
```
