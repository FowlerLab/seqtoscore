# `pipeline_notes` Specification (Shared Across Assays)

A single optional **`pipeline_notes`** column added to the lab's Illumina (and PacBio) sequencing sample sheets carries lightweight, human-readable metadata so downstream pipelines and AI agents can auto-build experiment manifests without imposing rigid `Sample_ID` naming rules.

- `bcl2fastq` v2.20 and `bcl-convert` ignore unknown columns in `[Data]`, so the same CSV works for demultiplexing and downstream analysis.
- **Format:** Semicolon-separated `key=value` pairs are recommended (e.g., `pipeline=labelseq; library=RET_SB1; assay=abundance; condition=HSP90i; channel=Flag; rep=1`), followed by any free-text notes. Plain English alone also works—the agentic manifest builder parses both and confirms any ambiguity during its brief interview.
- Non-pipeline rows (PhiX, one-off QC checks) simply leave `pipeline_notes` blank.

---

## 1. LABEL-seq (`pipeline=labelseq`)

| Key | Required? | Examples / Allowed Values | Notes |
| :--- | :---: | :--- | :--- |
| `pipeline` | yes | `labelseq` | Identifies row for `seqtoscore-lite`. |
| `library` | yes | `RET_SB1`, `ARAF_nterm`, `EGFR_SB1+EGFR_SB2` | Matches the PacBio BC LUT library name (use `+` for pooled sub-libraries in one FASTQ). |
| `assay` | yes | `labelseq_abundance`, `labelseq_activity`, `labelseq_interaction`, or custom | Determines default channel pair (`Flag/HT`, `pEM1/E40`, `Strep/Flag`). |
| `condition` | recommended | `No_treatment`, `DMSO`, `HSP90i`, `SerumStarve`, `CIAR`, `LZTR1ko` | Defaults to `No_treatment` if omitted. |
| `channel` | yes | `Flag`, `Halo`/`HT`, `pEM1`, `E40`, `Strep` | Numerator or denominator channel. |
| `rep` | yes | `1`, `2`, `3`, ... | Biological/technical replicate index. |
| `lut` | optional | `PacBio/260910` | Hints which `raw_data/PacBio/<run>/` BC LUT to use. |
| `standards` | optional | `standards_v1.csv`, `none` | Versioned CSV in `reference_data/labelseq/`. |
| `reseq_of` | optional | `261118` | Marks deeper re-sequencing of the same tubes (`merge_mode=sum`); omit or write `repeat_of=261118` for independent repeats (`merge_mode=separate_rep`). |

**Example cells:**
```text
pipeline=labelseq; library=RET_SB1; assay=labelseq_abundance; condition=HSP90i; channel=Flag; rep=1
pipeline=labelseq; library=RET_SB1; assay=labelseq_abundance; condition=DMSO; channel=Halo; rep=2; reseq_of=261125
pipeline=labelseq; library=EGFR_SB1+EGFR_SB2; assay=labelseq_activity; condition=SerumStarve; channel=pEM1; rep=3; lut=PacBio/260815
```

---

## 2. Sort-seq / FACS Sorting (`pipeline=sortseq`)

| Key | Examples | Notes |
| :--- | :--- | :--- |
| `pipeline` | `sortseq` (aliases: `vampseq`, `visseq`, `facs`) | Routes to `seqtoscore-lite` `sortseq` (`weighted_bin`) analysis. |
| `library` | `F8_Lib4`, `F9_Tile1` | Library or tile identifier. |
| `assay` | `anti-A2`, `anti-C1`, `abundance` | Antibody / reporter stain. |
| `bin` | `Q1`, `Q2`, `Q3`, `Q4`, `unsorted` | Sort gate / bin. |
| `rep` | `1`, `2`, `3` | Replicate index. |
| `cell_count` | `250000` | Optional sorted cell count for bin weighting. |

**Example cell:**
```text
pipeline=sortseq; library=F8_MAVE1; assay=anti-A2; bin=Q1; rep=1; cell_count=300000
```

---

## 3. Growth / Selection / gDNA Timecourse (`pipeline=growth`)

| Key | Examples | Notes |
| :--- | :--- | :--- |
| `pipeline` | `growth` (aliases: `selection`, `gdna`) | Routes to `seqtoscore-lite` `growth` (`enrich2` auto-dispatch: 2-point ratio or ≥3-point WLS). |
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
