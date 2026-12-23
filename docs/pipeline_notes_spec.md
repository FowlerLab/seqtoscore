# Wet-Lab Sample Naming & `pipeline_notes` Specification

This guide is the **cheat sheet for wet-lab staff** filling out Illumina (and PacBio) sequencing sample sheets. Following these lightweight conventions lets downstream pipelines (`seqtoscore`, `subassembly_lite`) and AI agents build accurate experiment manifests automatically—with zero manual manifest editing.

---

## Quick-Start Rules for Wet-Lab Staff

### Rule 1: Clean Canonical `Sample_ID`, `Library`, and `Condition` Naming
- **Avoid spaces or slashes** (use `_` or `-` so `bcl2fastq` / `bcl-convert` emits clean FASTQ filenames).
- **Canonical `Library`:** `<GENE>_<TILE>` (or `<GENE>` for single-tile full-ORF libraries), HGNC uppercase gene, **no** PacBio `bc####_` prefix or `_abu`/`_act` suffix (`EGFR_SB1`, `EGFR_SB2`, `F8_MAVE2`, `ETV6`; pooled in one tube: `EGFR_SB1+EGFR_SB2`).
- **Canonical `Condition`:** Standardize unperturbed baseline to **`Untreated`** (avoid `untreated`, `No_treatment`, `Norm`), vehicle controls to **`DMSO`** / `EtOH` / `Water`, and perturbations cleanly (`HSP90i`, `SerumStarve`, `anti-A2`, `0728Blocker`, or `Drug_100nM`).
- **Canonical `Sample_ID`:** `<Library>_<Condition>_<ChannelOrBin>_<Rep>`:
  - Good: `EGFR_SB1_HSP90i_Flag_1`, `EGFR_SB2_Untreated_Halo_2`, `F8_MAVE2_anti-A2_Q1_1`
  - Avoid: `Sample 1`, `EGFR Flag rep 1 (new)`, `bc2060_EGFR_SB2_abu`

### Rule 2: Encoding Resequencing (`_reseq_<YYYYMMDD>`) vs. Repeats
- **Deeper re-sequencing of the exact same tubes** (`merge_mode=sum` — raw reads summed with the earlier run before count filtering):
  - Append **`_reseq_<YYYYMMDD>`** to `Sample_ID` (e.g., `RET_SB2_DMSO_Flag_1_reseq_20261125`) **and/or** include `reseq_of=20261125` in `pipeline_notes`.
  - Both `Sample_ID` (`_reseq_<DATE>`) and `pipeline_notes` (`reseq_of=<DATE>`) are recognized automatically by `seqtoscore import-sheet` and the agentic manifest builder.
- **Independent biological repeat** (`merge_mode=separate_rep` — scored as an additional replicate):
  - Use a new replicate number (e.g., `_4`), append **`_repeat_<YYYYMMDD>`** to `Sample_ID`, or write `repeat_of=20261125` in `pipeline_notes`.

### Rule 3: Fill In the `pipeline_notes` Column (Copy-Paste Templates)
Add a single **`pipeline_notes`** column to the sample sheet (`bcl2fastq` v2.20 and `bcl-convert` ignore unknown columns in `[Data]`, so including `pipeline_notes` *before* exporting for demultiplexing keeps everything in one `SampleSheet.csv`).

| Assay Type | Copy-Paste `pipeline_notes` Template |
| :--- | :--- |
| **LABEL-seq abundance** | `pipeline=labelseq; library=EGFR_SB1; assay=labelseq_abundance; condition=HSP90i; channel=Flag; rep=1` |
| **LABEL-seq abundance (re-seq)** | `pipeline=labelseq; library=RET_SB2; assay=labelseq_abundance; condition=DMSO; channel=Halo; rep=1; reseq_of=20261125` |
| **LABEL-seq activity (pooled)** | `pipeline=labelseq; library=EGFR_SB1+EGFR_SB2; assay=labelseq_activity; condition=SerumStarve; channel=pEM1; rep=1` |
| **Sort-seq / FACS (4-bin)** | `pipeline=sortseq; library=F8_MAVE2; assay=sortseq; condition=anti-A2; bin=Q1; rep=1` |
| **Growth / Selection** | `pipeline=growth; library=GRIN2A_abu; assay=growth; condition=0728Blocker; channel=selected; rep=1` |
| **Pre-PacBio Barcode QC** | `pipeline=barcode_qc; library=ETV6_Act; stage=pre_pacbio_qc` |
| **PhiX / PCR test / other** | *(leave blank — automatically skipped)* |

- **Format:** Semicolon-separated `key=value` pairs are recommended, followed by any free-text notes. Plain English alone also works—the agentic manifest builder parses both and confirms any ambiguity during its brief interview.
- **Keep `bcl2fastq`'s `SampleSheet.csv` immutable:** Include `pipeline_notes` before demuxing whenever possible. If a run was already demuxed without `pipeline_notes`, never edit the demuxer's original `SampleSheet.csv` in place—archive the annotated Google Sheet tab as a read-only copy (e.g., `gsheet_sample_sheet_<run>.csv`) alongside it or inside the experiment output folder.

---

## 1. LABEL-seq (`pipeline=labelseq`)

| Key | Required? | Examples / Allowed Values | Notes |
| :--- | :---: | :--- | :--- |
| `pipeline` | yes | `labelseq` | Identifies row for `seqtoscore`. |
| `library` | yes | `EGFR_SB1`, `RET_SB1`, `ARAF_nterm`, `EGFR_SB1+EGFR_SB2` | Canonical `<GENE>_<TILE>` (or `<GENE>`) without PacBio `bc####_` prefix or `_abu`/`_act` suffix (use `+` for pooled sub-libraries in one FASTQ). |
| `assay` | yes | `labelseq_abundance`, `labelseq_activity`, `labelseq_interaction`, or custom | Determines default channel pair (`Flag/Halo`, `pEM1/E40`, `Strep/Flag`). |
| `condition` | recommended | `Untreated`, `DMSO`, `HSP90i`, `SerumStarve`, `CIAR`, `LZTR1_KO` | Canonical unperturbed baseline is `Untreated` (keep `DMSO` distinct as vehicle control). |
| `channel` | yes | `Flag`, `Halo` *(alias `HT`)*, `pEM1`, `E40`, `Strep` | Numerator or denominator channel. |
| `rep` | yes | `1`, `2`, `3`, ... | Biological/technical replicate index. |
| `lut` | optional | `SUBASSEMBLY/260910` | Hints which `pipeline_outputs/SUBASSEMBLY/<run>/` BC LUT to use (legacy `raw_data/pacbio/<run>/` also supported). |
| `standards` | optional | `20261217_F8_standards.csv`, `none` | Versioned CSV in `reference_data/`. |
| `reseq_of` | optional | `20261125` | Marks deeper re-sequencing of the same tubes (`merge_mode=sum`); also auto-detected from `_reseq_<DATE>` in `Sample_ID`. Use `repeat_of=<DATE>` for independent repeats (`merge_mode=separate_rep`). |

**Example cells:**
```text
pipeline=labelseq; library=EGFR_SB1; assay=labelseq_abundance; condition=HSP90i; channel=Flag; rep=1
pipeline=labelseq; library=RET_SB2; assay=labelseq_abundance; condition=DMSO; channel=Halo; rep=2; reseq_of=20261125
pipeline=labelseq; library=EGFR_SB1+EGFR_SB2; assay=labelseq_activity; condition=SerumStarve; channel=pEM1; rep=3; lut=SUBASSEMBLY/260815
```

---

## 2. Sort-seq / FACS Sorting (`pipeline=sortseq`)

| Key | Examples | Notes |
| :--- | :--- | :--- |
| `pipeline` | `sortseq` (aliases: `vampseq`, `visseq`, `facs`) | Routes to `seqtoscore` `sortseq` (`weighted_bin`) analysis. |
| `library` | `F8_MAVE2`, `F9_Tile1` | Library or tile identifier. |
| `assay` | `sortseq` | Canonical preset name (`weighted_bin` scorer). |
| `condition` | `anti-A2`, `anti-C1`, `abundance` | Antibody / reporter stain or sort condition. |
| `bin` (or `channel`) | `Q1`, `Q2`, `Q3`, `Q4`, `unsorted` | Sort gate / bin. |
| `rep` | `1`, `2`, `3` | Replicate index. |
| `cell_count` | `250000` | Optional sorted cell count for QC / custom bin weighting. |

**Example cell:**
```text
pipeline=sortseq; library=F8_MAVE2; assay=sortseq; condition=anti-A2; bin=Q1; rep=1; cell_count=300000
```

---

## 3. Growth / Selection / gDNA Timecourse (`pipeline=growth`)

| Key | Examples | Notes |
| :--- | :--- | :--- |
| `pipeline` | `growth` (aliases: `selection`, `gdna`) | Routes to `seqtoscore` `growth` (`enrich2` auto-dispatch: 2-point ratio or ≥3-point WLS). |
| `library` | `RET_SB2`, `Grin2A` | Library identifier. |
| `condition` | `DMSO`, `0728Blocker`, `NOBlocker` | Drug / selection arm. |
| `timepoint` | `TP1`, `TP2`, `TP3`, `TP4`, `day0`, `day14` | Timepoint / generation. |
| `rep` | `1`, `2`, `3` | Replicate index. |

**Example cell:**
```text
pipeline=growth; library=RET_SB2; condition=DMSO; timepoint=TP4; rep=1
```

---

## 4. Library Build / Subassembly (`pipeline=library_build` — PacBio & QC)

| Key | Examples | Notes |
| :--- | :--- | :--- |
| `pipeline` | `library_build` | Used on PacBio run sample sheets (`subassembly_lite`) or Illumina library-diversity QC runs. |
| `library` | `RET_SB1`, `ARAF_nterm` | Canonical library name shared with downstream assays. |
| `gene` | `RET`, `ARAF` | HGNC gene symbol. |
| `uniprot` | `P07949`, `P10398` | Target UniProt isoform accession. |
| `tag_position` | `N-terminal`, `C-terminal` | Records MCP tag orientation (flags C-term truncation exclusion for abundance). |
| `stage` | `pacbio_subassembly`, `plasmid_qc`, `cell_line_qc` | Distinguishes subassembly vs. bottleneck QC. |

**Example cell:**
```text
pipeline=library_build; library=RET_SB1; gene=RET; uniprot=P07949; tag_position=C-terminal; stage=pacbio_subassembly
```
