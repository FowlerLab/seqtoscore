"""Comprehensive unit and end-to-end synthetic tests for seqtoscore."""

from __future__ import annotations

import json
import random
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
from isal import igzip

from seqtoscore.config import (
    CalibrationConfig,
    ExtractConfig,
    FilterConfig,
    PipelineConfig,
    SampleEntry,
    load_manifest,
    save_config,
)
from seqtoscore.count import count_sample
from seqtoscore.extract import ExtractionStats, extract_barcodes_chunk, rescue_1mm
from seqtoscore.identity import canonicalize_variant
from seqtoscore.maps import load_registry, revcomp
from seqtoscore.pipeline import run_pipeline
from seqtoscore.probe import probe_fastq
from seqtoscore.scoring.calibration import apply_gain_correction
from seqtoscore.sge import import_pooling_sheet, write_sge_scripts


def _write_fq_gz(path: Path, records: list[tuple[str, str, str]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with igzip.open(path, "wt", encoding="utf-8") as fh:
        for rid, seq, qual in records:
            fh.write(f"@{rid}\n{seq}\n+\n{qual}\n")


def _rand_bcs(n: int, length: int = 15, seed: int = 42, exclude: set[str] | None = None) -> list[str]:
    rng = random.Random(seed)
    seen = set(exclude or ())
    out: list[str] = []
    while len(out) < n:
        bc = "".join(rng.choices("ACGT", k=length))
        if bc not in seen:
            seen.add(bc)
            out.append(bc)
    return out


# ---------------------------------------------------------------------------
# 1. Identity canonicalization (Simon et al., 2026 rules)
# ---------------------------------------------------------------------------


@pytest.mark.parametrize(
    "raw,offset,exp_var,exp_hgvs,exp_cat",
    [
        ("M149F", 0, "M149F", "p.Met149Phe", "missense"),
        ("S25S", 0, "S25S", "p.Ser25=", "synonymous"),
        ("A52*", 0, "A52*", "p.Ala52Ter", "nonsense"),
        ("A350-", 0, "A350-", "p.Ala350del", "3nt deletion"),
        ("WT", 0, "WT", "p.=", "WT"),
        ("NA", 0, "unknown_genotype", None, "unknown"),
        ("", 0, "unknown_genotype", None, "unknown"),
        ("A350D|D351-", 0, "A350-", "p.Ala350del", "3nt deletion"),
        ("S25S|A26-", 0, "A26-", "p.Ala26del", "3nt deletion"),
        ("Y264S|P265-", 0, "Y264_P265delinsS", "p.Tyr264_Pro265delinsSer", "3nt deletion"),
        ("Y37*|K38-", 0, "Y37_K38delins*", "p.Tyr37_Lys38delinsTer", "other"),
        ("W979*|G980-", 0, "W979_G980delins*", "p.Trp979_Gly980delinsTer", "other"),
        ("A350-|D351-", 0, "A350_D351del", "p.Ala350_Asp351del", "other"),
        ("G253A|E275D", 0, "G253A|E275D", "p.[Gly253Ala;Glu275Asp]", "other"),
        ("K384fs", 0, "K384fs", "p.Lys384fs", "frameshift"),
        ("A350D|D351-", 1, "A351-", "p.Ala351del", "3nt deletion"),
        ("Wild Type_std", 1, "Wild Type_std", None, "standard"),
    ],
)
def test_canonical_identity(raw, offset, exp_var, exp_hgvs, exp_cat):
    cv = canonicalize_variant(raw, offset=offset)
    assert cv.variant == exp_var
    assert cv.hgvs_p == exp_hgvs
    assert cv.variant_category == exp_cat


def test_raw_identity_mode():
    cv = canonicalize_variant("custom_clone_42", mode="raw")
    assert cv.variant == "custom_clone_42"
    assert cv.variant_category == "other"
    cv_wt = canonicalize_variant("WT", mode="raw")
    assert cv_wt.variant_category == "WT"


# ---------------------------------------------------------------------------
# 2. Paired-end Q-score consensus rescue, flanks, single-end, 1-mm rescue
# ---------------------------------------------------------------------------


def test_direct_overlap_qscore_rescue_and_conflict():
    """Verify NextSeq cycle-1/2 R1 errors and Ns are rescued by high-Q R2, while equal-Q conflicts drop."""
    true_bc = "CCACAAAATCATAACT"  # 16 bp (modeled on KSR1 IGVF read 1!)
    r1_with_n = b"GNACAAAATCATAACT"  # pos 0 err (; = Q26), pos 1 N (# = Q2)
    q1_with_n = b";#CCCC-CCCCCCCCC"
    r2_clean = revcomp(true_bc).encode("ascii")
    q2_clean = b"CCCCCCCCCCCCCCCC"

    # Equal high-Q conflict at pos 5 -> should be rejected
    r1_conf = b"CCACAGAATCATAACT"
    q1_conf = b"CCCCCCCCCCCCCCCC"

    cfg = ExtractConfig(mode="direct_overlap", barcode_len=16, min_base_q=20, min_mean_q=25)
    stats = ExtractionStats()
    res = extract_barcodes_chunk(
        [r1_with_n, r1_conf],
        [q1_with_n, q1_conf],
        [r2_clean, r2_clean],
        [q2_clean, q2_clean],
        cfg,
        stats,
    )
    assert res == [true_bc]
    assert stats.rescued_r1_n_or_err == 1
    assert stats.failed_conflict == 1


def test_fixed_offset_2x25bp_15bp_barcode_and_probe(tmp_path: Path):
    """2x25bp reads with 15bp barcodes + constant flanks; map stored in revcomp, standards in fwd."""
    flank5 = "ACGTT"
    flank3 = "GCTAG"
    lib_bcs_map = _rand_bcs(30, length=15, seed=101)
    std_bcs_map = _rand_bcs(6, length=15, seed=202, exclude=set(lib_bcs_map) | {revcomp(b) for b in lib_bcs_map})

    # Write subassembly_lite softfilter-style map
    map_path = tmp_path / "lib1.csv.gz"
    pd.DataFrame(
        {
            "virtualBarcode": lib_bcs_map,
            "upBarcode": lib_bcs_map,
            "reads": ["r1|r2"] * len(lib_bcs_map),
            "size": [10] * len(lib_bcs_map),
            "collision": [""] * len(lib_bcs_map),
            "upTagCollision": [""] * len(lib_bcs_map),
            "geno": ["WT"] * len(lib_bcs_map),
            "hgvsc": ["c.="] * len(lib_bcs_map),
            "hgvsp": ["p.="] * len(lib_bcs_map),
            "codonChanges": ["WT"] * len(lib_bcs_map),
            "codonHGVS": ["c.="] * len(lib_bcs_map),
            "aaChanges": ["WT"] * len(lib_bcs_map),
            "aaChangeHGVS": ["p.="] * len(lib_bcs_map),
            "offTarget": ["NA"] * len(lib_bcs_map),
        }
    ).to_csv(map_path, index=False)

    std_path = tmp_path / "standards.csv"
    pd.DataFrame(
        {
            "barcode": std_bcs_map,
            "name": ["Wild Type_std"] * 3 + ["R509Y_std"] * 3,
            "role": ["standard"] * 6,
            "activity_assigned": [1.0] * 3 + [0.396] * 3,
        }
    ).to_csv(std_path, index=False)

    # Reads carry revcomp(lib_bcs_map) and fwd(std_bcs_map) inside 5bp + 15bp + 5bp = 25bp
    r1_recs, r2_recs = [], []
    idx = 0
    for bc in lib_bcs_map:
        full = flank5 + revcomp(bc) + flank3
        for _ in range(10):
            r1_recs.append((f"lib_{idx}", full, "C" * 25))
            r2_recs.append((f"lib_{idx}", revcomp(full), "C" * 25))
            idx += 1
    for bc in std_bcs_map:
        full = flank5 + bc + flank3
        for _ in range(10):
            r1_recs.append((f"std_{idx}", full, "C" * 25))
            r2_recs.append((f"std_{idx}", revcomp(full), "C" * 25))
            idx += 1

    r1_p, r2_p = tmp_path / "s_R1.fastq.gz", tmp_path / "s_R2.fastq.gz"
    _write_fq_gz(r1_p, r1_recs)
    _write_fq_gz(r2_p, r2_recs)

    reg = load_registry([("lib1", map_path)], standards_path=std_path)
    res = probe_fastq(r1_p, reg, r2_path=r2_p)
    rec = res["recommended_extract"]
    assert rec["mode"] == "fixed_offset"
    assert rec["orientation"] == "revcomp"
    assert rec["standards_orientation"] == "fwd"
    assert rec["r1_offset"] == 5
    assert rec["r2_offset"] == 5
    assert rec["barcode_len"] == 15
    assert res["library_hit_rate"] > 0.80


def test_single_end_flank_anchor_variable_bc_len():
    """Variable-length barcodes (15bp & 16bp) extracted cleanly from single-end reads via flanks."""
    f5, f3 = "TTACGT", "GGAATC"
    s1 = (f"NN{f5}ACGTACGTACGTACG{f3}TT").encode()  # 15 bp BC
    s2 = (f"A{f5}ACGTACGTACGTACGT{f3}GG").encode()  # 16 bp BC
    cfg = ExtractConfig(mode="single_end", flank_5p=f5, flank_3p=f3, min_base_q=20, min_mean_q=25)
    stats = ExtractionStats()
    out = extract_barcodes_chunk([s1, s2], [b"C" * len(s1), b"C" * len(s2)], None, None, cfg, stats)
    assert out == ["ACGTACGTACGTACG", "ACGTACGTACGTACGT"]


def test_1mm_unambiguous_rescue():
    lookup = {"ACGTACGTACGTACG": object(), "TTTTTTTTTTTTTTT": object()}
    # 1-bp away from first only -> rescued
    assert rescue_1mm("TCGTACGTACGTACG", lookup) == "ACGTACGTACGTACG"
    # Ambiguous (1-bp away from two keys) -> rejected
    lookup["GCGTACGTACGTACG"] = object()
    assert rescue_1mm("TCGTACGTACGTACG", lookup) is None


# ---------------------------------------------------------------------------
# 3. Full End-to-End Pipeline: Dual Scores + CIs + Split-Run Sum + Multi-Map + Exclusions
# ---------------------------------------------------------------------------


def test_end_to_end_pipeline_dual_scores_split_runs_and_multimap(tmp_path: Path):
    """End-to-end test covering:
      - Two pooled libraries (libA + libB) + cross-library collision
      - Separate standards.csv (assigned standards + empty_vector_std negative control)
      - Replicate 1 split across two runs (run1 + run2) with merge_mode=sum rescuing low-count BCs
      - Mid-codon 3-nt deletion pooling (A10D|D11- + A10- -> A10-)
      - Outlier barcode removal (1 outlier BC flagged in >=2 reps)
      - C-terminal tag truncation exclusion (nonsense excluded to excluded_variants.tsv)
      - Both first-class WT_score + CI and Standard_score + CI
      - Option B pre-filter raw counts & frequencies
      - Cache reuse on second run
    """
    rng = random.Random(7)
    n_bc_per_var = 6

    # Define variants in libA
    # True underlying ratios (num/denom): WT=1.0, syn=1.0, missense_low=0.25, del_pooled=0.5, nonsense=0.1
    lib_a_defs = [
        ("WT", 1.0, 12),
        ("L5L", 1.0, 6),
        ("M6M", 1.02, 6),
        ("G7G", 0.98, 6),
        ("K8K", 1.01, 6),
        ("V9V", 0.99, 6),
        ("P10P", 1.0, 6),
        ("G12V", 0.25, 10),
        ("A10-", 0.50, 3),         # pooled with A10D|D11- -> 6 total barcodes -> crosses cutoff=5!
        ("A10D|D11-", 0.50, 3),
        ("Q20*", 0.25, 6),         # will be excluded when libA is C-terminally tagged
        ("R30H", 0.80, 2),         # below min_mean_barcodes=5 -> excluded
    ]
    all_bcs = _rand_bcs(200, length=15, seed=99)
    cursor = 0

    rows_a = []
    bc_true_ratio: dict[str, float] = {}
    outlier_bc = None
    for raw_var, true_r, nbc in lib_a_defs:
        for k in range(nbc):
            bc = all_bcs[cursor]
            cursor += 1
            rows_a.append((bc, raw_var))
            bc_true_ratio[bc] = true_r
            if raw_var == "G12V" and k == 0:
                outlier_bc = bc

    # Shared collision barcode present in both libA and libB
    collision_bc = all_bcs[cursor]
    cursor += 1
    rows_a.append((collision_bc, "G12V"))

    # libB has WT + one variant + the collision barcode
    rows_b = []
    for raw_var, true_r, nbc in [("WT", 1.0, 8), ("S50A", 1.5, 6)]:
        for _ in range(nbc):
            bc = all_bcs[cursor]
            cursor += 1
            rows_b.append((bc, raw_var))
            bc_true_ratio[bc] = true_r
    rows_b.append((collision_bc, "S50A"))

    # Separate standards.csv: assigned slope m = 2.0 relative to WT (so std_score = score / 2.0)
    std_defs = [
        ("Wild Type_std", "standard", 1.0, 2.0, 6),
        ("E695*_std", "standard", 0.16, 0.32, 6),
        ("P367N_std", "standard", 0.71, 1.42, 6),
        ("empty_vector_std", "negative_control", np.nan, 0.12, 12),
    ]
    std_rows = []
    for name, role, assigned, true_r, nbc in std_defs:
        for _ in range(nbc):
            bc = all_bcs[cursor]
            cursor += 1
            std_rows.append(
                {"barcode": bc, "name": name, "role": role, "abundance_assigned": assigned}
            )
            bc_true_ratio[bc] = true_r

    # Write maps & standards (plus a mock subassembly_lite sibling qc/report to verify bundling!)
    map_a_dir = tmp_path / "libA_clustering"
    (map_a_dir / "qc").mkdir(parents=True)
    (map_a_dir / "qc" / "qc_report.html").write_text("<html><body>Mock BC LUT QC</body></html>")
    (map_a_dir / "qc" / "summary.json").write_text(json.dumps({"total_reads": 100000}))
    map_a = map_a_dir / "clusters_transl_softfilter.csv.gz"
    map_b = tmp_path / "libB_map.csv.gz"
    std_csv = tmp_path / "standards.csv"
    pd.DataFrame(rows_a, columns=["barcode", "aaChanges"]).to_csv(map_a, index=False)
    pd.DataFrame(rows_b, columns=["barcode", "aaChanges"]).to_csv(map_b, index=False)
    pd.DataFrame(std_rows).to_csv(std_csv, index=False)

    # Generate FASTQs for 3 replicates x 2 channels (Flag / HT).
    # Split rep 1 across TWO runs (run1 + run2), giving 6+6=12 reads on denom so min_count=10 rescues it!
    fq_dir = tmp_path / "fastqs"
    manifest_rows = []
    rep_noise = {1: 0.97, 2: 1.00, 3: 1.03}

    for rep in (1, 2, 3):
        runs = [("run1", 0.5), ("run2", 0.5)] if rep == 1 else [("run1", 1.0)]
        for run_id, frac in runs:
            for ch in ("Flag", "HT"):
                r1_recs, r2_recs = [], []
                ridx = 0
                for bc, true_r in bc_true_ratio.items():
                    base_den = 100
                    eff_r = true_r * rep_noise[rep]
                    # Make outlier_bc 20x higher in reps 1 and 2
                    if bc == outlier_bc and rep in (1, 2):
                        eff_r = true_r * 25.0
                    if ch == "HT":
                        cnt = max(1, int(round(base_den * frac)))
                    else:
                        cnt = max(1, int(round(base_den * eff_r * frac)))
                    # Use revcomp in reads to test auto-orientation
                    seq_r1 = revcomp(bc)
                    seq_r2 = bc
                    for _ in range(cnt):
                        r1_recs.append((f"r{rep}_{run_id}_{ch}_{ridx}", seq_r1, "C" * 15))
                        r2_recs.append((f"r{rep}_{run_id}_{ch}_{ridx}", seq_r2, "C" * 15))
                        ridx += 1

                r1_p = fq_dir / f"{run_id}_rep{rep}_{ch}_R1.fastq.gz"
                r2_p = fq_dir / f"{run_id}_rep{rep}_{ch}_R2.fastq.gz"
                _write_fq_gz(r1_p, r1_recs)
                _write_fq_gz(r2_p, r2_recs)
                manifest_rows.append(
                    {
                        "library": "*",
                        "assay": "abundance",
                        "condition": "DMSO",
                        "replicate": rep,
                        "channel": ch,
                        "run_id": run_id,
                        "r1": r1_p.name,
                        "r2": r2_p.name,
                        "merge_mode": "sum",
                    }
                )

    manifest_csv = tmp_path / "manifest.csv"
    pd.DataFrame(manifest_rows).to_csv(manifest_csv, index=False)

    cfg = PipelineConfig(
        filters=FilterConfig(min_count=10, min_mean_barcodes=5.0),
        calibration=CalibrationConfig(
            standard_curve_enabled="auto",
            standard_curve_fit="through_origin",
            ev_threshold_enabled="auto",
            ev_boot_k=5,
            ev_boot_n=100,
            ev_n_seeds=20,
            ev_min_barcodes=5,
        ),
        cterm_tagged_libraries=["libA"],
    )

    map_specs = [("libA", map_a), ("libB", map_b)]
    reg = load_registry(map_specs, standards_path=std_csv)
    assert collision_bc in reg.cross_library_collisions

    samples = load_manifest(manifest_csv, data_dir=fq_dir)
    ws = tmp_path / "work"
    res = run_pipeline(samples, reg, map_specs, std_csv, cfg, ws, cpus=1, log_fn=lambda _: None)

    assert res["n_cells"] == 2  # libA + libB expanded from library="*"

    # Inspect libA score table
    cell_a = ws / "scores" / "libA__abundance__DMSO"
    vdf = pd.read_csv(cell_a / "variant_scores.tsv", sep="\t")
    edf = pd.read_csv(cell_a / "excluded_variants.tsv", sep="\t")
    summary = json.loads((cell_a / "qc" / "summary.json").read_text())

    assert (cell_a / "qc" / "qc_report.html").exists()
    assert (cell_a / "barcode_scores.tsv.gz").exists()

    # Check pooled 3-nt deletion A10- survived cutoff (3 + 3 = 6 barcodes >= 5)
    a10 = vdf[vdf["variant"] == "A10-"].iloc[0]
    assert a10["total_barcodes"] == 6
    assert a10["variant_category"] == "3nt deletion"
    assert a10["score_mean"] == pytest.approx(0.50, abs=0.05)

    # Check G12V outlier barcode was removed (true score ~0.25, NOT inflated by 25x outlier!)
    g12v = vdf[vdf["variant"] == "G12V"].iloc[0]
    assert g12v["score_mean"] == pytest.approx(0.25, abs=0.05)
    assert g12v["score_ci_low"] < g12v["score_mean"] < g12v["score_ci_high"]

    # Check dual score tracks: std_score should be ~score / 2.0 (since standards had slope=2.0)
    assert summary["standard_curve"]["applied"] is True
    assert g12v["std_score_mean"] == pytest.approx(0.125, abs=0.03)
    assert g12v["std_score_ci_low"] < g12v["std_score_mean"] < g12v["std_score_ci_high"]

    # Check Option B per-replicate per-channel counts & frequencies exist and sum properly
    for ch in ("Flag", "HT"):
        for rep in (1, 2, 3):
            assert f"count_{ch}_{rep}" in vdf.columns
            assert f"freq_{ch}_{rep}" in vdf.columns
    # Rep 1 HT count for A10- = 6 barcodes * 100 reads = 600 (summed from run1=300 + run2=300!)
    assert int(a10["count_HT_1"]) == 600

    # Check C-terminal truncation excluded Q20*, and R30H excluded for <5 barcodes
    excl_map = dict(zip(edf["variant"], edf["exclusion_reason"]))
    assert excl_map["Q20*"] == "truncates_before_cterm_tag"
    assert excl_map["R30H"].startswith("mean_quant_barcodes<")

    # Check EV negative-control threshold was bootstrapped
    assert summary["ev_threshold"]["applied"] is True
    assert summary["ev_threshold"]["threshold"] == pytest.approx(0.12, abs=0.03)

    # Check whiteboard QC additions: BC LUT QC copied, LUT & theoretical recovery, depth stats
    assert (cell_a / "qc" / "bc_lut_qc" / "libA_bc_lut_qc_report.html").exists()
    assert summary["upstream_qc"]["bc_lut_qc"]["report_relpath"] == "bc_lut_qc/libA_bc_lut_qc_report.html"
    assert summary["variant_recovery"]["lut_total_variants"] >= 9
    assert summary["variant_recovery"]["lut_recovery"]["missense"]["scored"] == 1
    assert summary["variant_recovery"]["theoretical_missense"]["protein_length"] >= 20
    assert "Flag" in summary["depth_stats"]["per_barcode"]
    assert "Flag" in summary["depth_stats"]["per_variant"]

    # Verify cache hit on second count_sample call
    logs: list[str] = []
    count_sample(samples[0], reg, cfg.extract, ws / "counts", log_fn=logs.append)
    assert any("[cache hit]" in m for m in logs)


def test_gain_correction_recovers_compressed_replicate():
    """Verify covariance gain correction detects & rescues a dynamic-range compressed rep 2."""
    rng = np.random.default_rng(123)
    n = 800
    true_log = rng.normal(0.0, 0.35, size=n)
    # Rep 1 & 3 have gain=1.0; Rep 2 compressed to gain=0.45 (score^0.45)
    r1 = 10.0 ** (true_log + rng.normal(0.0, 0.03, size=n))
    r2 = 10.0 ** (0.45 * true_log + rng.normal(0.0, 0.02, size=n))
    r3 = 10.0 ** (true_log + rng.normal(0.0, 0.03, size=n))

    df = pd.DataFrame(
        {
            "variant": [f"A{i}C" for i in range(n)],
            "variant_category": ["missense"] * n,
            "mean_quant_barcodes": [12.0] * n,
            "score_1": r1,
            "score_2": r2,
            "score_3": r3,
        }
    )
    cfg = CalibrationConfig(gain_correction_enabled="auto", gain_min_variants=500)
    corr_df, log, maps = apply_gain_correction(df, [1, 2, 3], cfg)

    assert maps[1] is None
    assert maps[2] is not None
    assert maps[3] is None
    # Corrected rep 2 should now closely match true_log (RMSE dramatically reduced)
    rmse_before = float(np.sqrt(np.mean((np.log10(r2) - true_log) ** 2)))
    rmse_after = float(np.sqrt(np.mean((np.log10(corr_df["score_2"]) - true_log) ** 2)))
    assert rmse_after < rmse_before * 0.35


def test_import_pooling_sheet_and_sge_scripts(tmp_path: Path):
    sheet = tmp_path / "11252026_p4_50.csv"
    sheet.write_text(
        ",,,RUN DATE,11/25/2026\n"
        "Sample_ID,Sample_Name,I7_Index_ID,index1,Sample_Project\n"
        "RET SB2 DMSO_ Flag 1 ,RET SB2 DMSO_ Flag 1 ,JJS9,CAGGATAA,RET_SB2\n"
        "RET SB2 DMSO_ Halo 1 ,RET SB2 DMSO_ Halo 1 ,JJS12,TCGAGAAT,RET_SB2\n"
        "Phix (seqwell),Phix, , , \n",
        encoding="utf-8",
    )
    rows = import_pooling_sheet(sheet, default_library="ret_sb2", project_filter="RET")
    assert len(rows) == 2
    assert rows[0]["channel"] == "Flag"
    assert rows[1]["channel"] == "HT"
    assert rows[0]["condition"] == "DMSO"
    assert rows[0]["replicate"] == "1"

    out_sge = write_sge_scripts(
        manifest_path=tmp_path / "manifest.csv",
        workspace=tmp_path / "ws",
        output_dir=tmp_path / "sge",
        map_args=["ret_sb2=ret.csv.gz"],
        standards_path=tmp_path / "standards.csv",
        n_samples=6,
        project="shendure_bbi",
    )
    assert out_sge["count_script"].exists()
    assert "#$ -t 1-6" in out_sge["count_script"].read_text()
    assert "#$ -P shendure_bbi" in out_sge["count_script"].read_text()
    assert "-hold_jid" in out_sge["submit_script"].read_text()


def test_weighted_bin_vampseq_scorer():
    from seqtoscore.config import AssayConfig, FilterConfig
    from seqtoscore.scoring.scorers import get_scorer

    # 3 variants (WT, missense, nonsense) x 3 barcodes each x 2 replicates x 4 bins (Q1..Q4)
    # Note: nonsense has 0 reads in Q3/Q4 -> must NOT be dropped!
    rows = []
    specs = [
        ("WT", "WT", [5, 10, 30, 155]),
        ("A10V", "missense", [10, 90, 90, 10]),
        ("Q20*", "nonsense", [180, 20, 0, 0]),
    ]
    for v_idx, (var, cat, dist) in enumerate(specs):
        for b in range(3):
            rec = {
                "barcode": f"BC_{v_idx}_{b}",
                "raw_variant": var,
                "source": "library",
                "collision": False,
                "variant": var,
                "hgvs_p": "p.=" if var == "WT" else f"p.{var}",
                "mutation_type": cat,
                "variant_category": cat,
                "wt_aa": None if var == "WT" else var[0],
                "mut_aa": None if var == "WT" else var[-1],
                "position": None if var == "WT" else 10 + v_idx * 10,
            }
            for rep in (1, 2):
                for q_i, q in enumerate(("Q1", "Q2", "Q3", "Q4")):
                    rec[f"raw_{q}_{rep}"] = dist[q_i] * rep
            rows.append(rec)

    bc_df = pd.DataFrame(rows)
    assay_cfg = AssayConfig(
        channels=["Q1", "Q2", "Q3", "Q4"],
        bin_weights=[0.25, 0.50, 0.75, 1.00],
        scorer="weighted_bin",
        normalize_to="wt_nonsense",
    )
    res = get_scorer("weighted_bin").score(bc_df, assay_cfg, FilterConfig(min_count=10), [1, 2])
    vdf = res.variant_df.set_index("variant")

    assert vdf.loc["WT", "score_1"] == pytest.approx(1.0, abs=1e-6)
    assert vdf.loc["Q20*", "score_1"] == pytest.approx(0.0, abs=1e-6)
    # Intermediate missense sits cleanly between nonsense (0) and WT (1)
    assert 0.35 < vdf.loc["A10V", "score_1"] < 0.75
    assert vdf.loc["A10V", "score_1"] == pytest.approx(vdf.loc["A10V", "score_2"], abs=1e-6)
    assert vdf.loc["Q20*", "quant_barcodes_rep_1"] == 3
    assert res.metadata["aggregation"] == "variant_freq_sum"
    assert {"weighted_bin_1", "weighted_bin_2", "weighted_bin_mean"}.issubset(vdf.columns)
    assert not any(c.startswith(("ratio_", "raw_score_")) for c in vdf.columns)
    assert not any(c.startswith(("ratio_", "raw_score_")) for c in res.barcode_df.columns)

    # Depth-weighting check (variant-level frequency sum):
    # Variant D30A has 1 deep Q1 barcode (10,000 reads in Q1) + 2 shallow Q4 barcodes (20 reads in Q4).
    # Unweighted barcode mean/median would put D30A near 0.7-1.0, whereas variant-level frequency
    # summing naturally weights by read depth and keeps D30A near 0.0 (LoF).
    rows2 = list(rows)
    for b_idx, dist in enumerate([[10000, 100, 0, 0], [0, 0, 0, 20], [0, 0, 0, 20]]):
        rec = {
            "barcode": f"BC_DEEP_{b_idx}",
            "raw_variant": "D30A",
            "source": "library",
            "collision": False,
            "variant": "D30A",
            "hgvs_p": "p.Asp30Ala",
            "mutation_type": "missense",
            "variant_category": "missense",
            "wt_aa": "D",
            "mut_aa": "A",
            "position": 30,
        }
        for rep in (1, 2):
            for q_i, q in enumerate(("Q1", "Q2", "Q3", "Q4")):
                rec[f"raw_{q}_{rep}"] = dist[q_i]
        rows2.append(rec)
    res2 = get_scorer("weighted_bin").score(
        pd.DataFrame(rows2),
        assay_cfg,
        FilterConfig(min_count=10, outlier_enabled=False),
        [1, 2],
    )
    vdf2 = res2.variant_df.set_index("variant")
    assert vdf2.loc["D30A", "score_1"] < 0.15
    assert vdf2.loc["D30A", "quant_barcodes_rep_1"] == 3


def test_enrich2_ratio_and_rml_meta_analysis():
    from seqtoscore.config import AssayConfig, FilterConfig
    from seqtoscore.scoring.error_models import get_error_model
    from seqtoscore.scoring.scorers import get_scorer

    # Exact hand-verifiable counts: WT=100->100, GOF=100->400, LOF_dropout=100->0
    rows = []
    specs = [
        ("WT", "WT", [(100, 100), (200, 200)]),
        ("M918T", "missense", [(100, 400), (200, 760)]),
        ("W50*", "nonsense", [(100, 0), (100, 0)]),
    ]
    for v_idx, (var, cat, rep_pairs) in enumerate(specs):
        rec = {
            "barcode": f"E2_{v_idx}",
            "raw_variant": var,
            "source": "library",
            "collision": False,
            "variant": var,
            "hgvs_p": "p.=" if var == "WT" else f"p.{var}",
            "mutation_type": cat,
            "variant_category": cat,
            "wt_aa": None,
            "mut_aa": None,
            "position": None if var == "WT" else 50 + v_idx,
        }
        for rep_i, (c_in, c_out) in enumerate(rep_pairs, start=1):
            rec[f"raw_input_{rep_i}"] = c_in
            rec[f"raw_selected_{rep_i}"] = c_out
        rows.append(rec)

    bc_df = pd.DataFrame(rows)
    assay_cfg = AssayConfig(
        numerator="selected",
        denominator="input",
        scorer="enrich2_ratio",
        logr_method="wt",
        pseudocount=0.5,
    )
    res = get_scorer("enrich2_ratio").score(
        bc_df, assay_cfg, FilterConfig(min_count=10, outlier_enabled=False), [1, 2]
    )
    vdf = res.variant_df.set_index("variant")

    # Exact Rubin et al. (2017) Enrich2 log-ratio and Poisson SE
    assert vdf.loc["WT", "score_1"] == 0.0
    assert vdf.loc["WT", "se_1"] == 0.0

    exp_gof_r1 = (np.log(400.5) - np.log(100.5)) - (np.log(100.5) - np.log(100.5))
    exp_gof_se1 = np.sqrt(1 / 400.5 + 1 / 100.5 + 1 / 100.5 + 1 / 100.5)
    assert vdf.loc["M918T", "score_1"] == pytest.approx(exp_gof_r1, rel=1e-9)
    assert vdf.loc["M918T", "se_1"] == pytest.approx(exp_gof_se1, rel=1e-9)

    # Zero-count lethal dropout gets finite negative Enrich2 score via +0.5 pseudocount
    exp_lof_r1 = (np.log(0.5) - np.log(100.5)) - (np.log(100.5) - np.log(100.5))
    assert vdf.loc["W50*", "score_1"] == pytest.approx(exp_lof_r1, rel=1e-9)

    # Combine replicates via Enrich2 RML random-effects meta-analysis
    err_df = get_error_model("enrich2_rml").compute(
        res.variant_df,
        ["score_1", "score_2"],
        prefix="score",
        se_cols=["se_1", "se_2"],
    )
    err_df.index = res.variant_df["variant"]
    assert err_df.loc["WT", "score_mean"] == 0.0
    assert err_df.loc["WT", "score_se"] == 0.0
    assert err_df.loc["M918T", "score_mean"] == pytest.approx(np.log(3.9), abs=0.05)
    assert err_df.loc["M918T", "score_ci_low"] < err_df.loc["M918T", "score_mean"] < err_df.loc["M918T", "score_ci_high"]


def test_enrich2_wls_regression():
    from seqtoscore.scoring.scorers import vectorized_enrich2_wls

    # Exact synthetic exponential growth across 4 timepoints [0, 1, 2, 4]
    tps = np.array([0.0, 1.0, 2.0, 4.0])
    ref = np.array([1000.5, 1000.5, 1000.5, 1000.5])
    # Variant 0: flat (slope ~ 0), Variant 1: doubles every 2 timepoints (slope on x=t/4 is ln(4) = 1.3863)
    c_mat = np.array(
        [
            [100.0, 100.0, 100.0, 100.0],
            [100.0, 141.421356, 200.0, 400.0],
            [400.0, 250.0, 150.0, 60.0],
        ]
    )
    slope, se_slope, intercept = vectorized_enrich2_wls(c_mat, ref, tps, pseudocount=0.5)

    assert slope[0] == pytest.approx(0.0, abs=1e-9)
    assert se_slope[0] == pytest.approx(0.0, abs=1e-9)
    assert slope[1] == pytest.approx(np.log(4.0), abs=0.01)
    assert slope[2] < -1.5
    assert np.isfinite(se_slope[2]) and se_slope[2] > 0

    # Cross-check row 2 against explicit matrix WLS (X^T W X)^-1 X^T W y
    x = tps / 4.0
    y = np.log(c_mat[2] + 0.5) - np.log(ref)
    w = 1.0 / (1.0 / (c_mat[2] + 0.5) + 1.0 / ref)
    X = np.column_stack([np.ones_like(x), x])
    W = np.diag(w)
    beta = np.linalg.solve(X.T @ W @ X, X.T @ W @ y)
    resid = y - X @ beta
    mse = float(resid.T @ W @ resid) / (len(x) - 2)
    cov = mse * np.linalg.inv(X.T @ W @ X)
    assert intercept[2] == pytest.approx(beta[0], rel=1e-10)
    assert slope[2] == pytest.approx(beta[1], rel=1e-10)
    assert se_slope[2] == pytest.approx(np.sqrt(cov[1, 1]), rel=1e-10)


def test_count_only_and_mixed_orientation_shared_control(tmp_path: Path):
    from seqtoscore.config import AssayConfig, ExtractConfig, FilterConfig, PipelineConfig, load_manifest
    from seqtoscore.maps import load_registry, revcomp
    from seqtoscore.pipeline import run_pipeline

    # Build a small 16-bp barcode map
    bcs = [
        ("ACGTACGTACGTACGT", "WT"),
        ("TGCATGCATGCATGCA", "WT"),
        ("GGGGCCCCAAAATTTT", "A10V"),
        ("AAAATTTTGGGGCCCC", "A10V"),
        ("CGTACGTACGTACGTA", "Q20*"),
        ("ATCGATCGATCGATCG", "Q20*"),
    ]
    map_csv = tmp_path / "lib.csv"
    map_csv.write_text(
        "barcode,aaChanges,size\n" + "\n".join(f"{b},{v},10" for b, v in bcs) + "\n",
        encoding="utf-8",
    )

    def write_pe_2x18(prefix: str, counts_dict: dict[str, int], use_rc: bool):
        r1_recs, r2_recs = [], []
        idx = 0
        for bc, n in counts_dict.items():
            seq = revcomp(bc) if use_rc else bc
            r1 = seq + "TG"
            r2 = revcomp(seq) + "TG"
            for _ in range(n):
                idx += 1
                r1_recs.append((f"r{idx}", r1, "I" * 18))
                r2_recs.append((f"r{idx}", r2, "I" * 18))
        p1, p2 = tmp_path / f"{prefix}_R1.fastq.gz", tmp_path / f"{prefix}_R2.fastq.gz"
        _write_fq_gz(p1, r1_recs)
        _write_fq_gz(p2, r2_recs)
        return p1, p2

    # Control (gDNA) is fwd; treated (Halo) is revcomp!
    ctrl_cnt = {b: 40 for b, _ in bcs}
    trt_cnt = {
        "ACGTACGTACGTACGT": 40, "TGCATGCATGCATGCA": 40,
        "GGGGCCCCAAAATTTT": 120, "AAAATTTTGGGGCCCC": 120,
        "CGTACGTACGTACGTA": 5, "ATCGATCGATCGATCG": 5,
    }
    c_r1, c_r2 = write_pe_2x18("ctrl", ctrl_cnt, use_rc=False)
    t_r1, t_r2 = write_pe_2x18("trt", trt_cnt, use_rc=True)

    # Manifest with BOTH a count_only cell and a growth cell reusing the exact same ctrl sample_id!
    manifest = tmp_path / "manifest.csv"
    manifest.write_text(
        "library,assay,condition,replicate,channel,run_id,r1,r2,sample_id\n"
        f"lib1,growth,drugA,1,input,r1,{c_r1.name},{c_r2.name},shared_ctrl_r1\n"
        f"lib1,growth,drugA,1,selected,r1,{t_r1.name},{t_r2.name},drugA_sel_r1\n"
        f"lib1,count_only,baseline,1,input,r1,{c_r1.name},{c_r2.name},shared_ctrl_r1\n",
        encoding="utf-8",
    )
    samples = load_manifest(manifest, data_dir=tmp_path)
    # Shared sample_id preserved across both cells!
    assert samples[0].sample_id == "shared_ctrl_r1"
    assert samples[2].sample_id == "shared_ctrl_r1"

    reg = load_registry([("lib1", map_csv)])
    cfg = PipelineConfig(
        extract=ExtractConfig(mode="auto", orientation="auto"),
        filters=FilterConfig(min_count=5, min_mean_barcodes=1.0, outlier_enabled=False),
    )
    cfg.error.model = "auto"

    ws = tmp_path / "ws"
    res = run_pipeline(samples, reg, [("lib1", map_csv)], None, cfg, ws, cpus=2)
    assert res["n_cells"] == 2
    # Mixed orientation auto-detected per sample!
    growth_df = pd.read_csv(ws / "scores/lib1__growth__drugA/variant_scores.tsv", sep="\t").set_index("variant")
    assert growth_df.loc["WT", "score_mean"] == 0.0
    assert growth_df.loc["A10V", "score_mean"] > 0.9
    assert growth_df.loc["Q20*", "score_mean"] < -1.5
    assert (ws / "scores/lib1__count_only__baseline/qc/qc_report.html").exists()


def test_barcode_qc_mapfree_error_collapse(tmp_path: Path):
    from seqtoscore.barcode_qc import collapse_1mm_directional, run_barcode_qc_batch
    from seqtoscore.maps import revcomp

    # 3 real 16-bp barcodes + 1-bp error clouds around them
    real_bcs = [
        ("ACGTACGTACGTACGT", 100),
        ("TGCATGCATGCATGCA", 80),
        ("GGGGCCCCAAAATTTT", 50),
    ]
    err_bcs = [
        ("CCGTACGTACGTACGT", 3),  # 1-bp err of BC1
        ("AAGTACGTACGTACGT", 2),  # 1-bp err of BC1
        ("AGCATGCATGCATGCA", 1),  # 1-bp err of BC2
    ]
    r1_recs, r2_recs = [], []
    idx = 0
    for bc, n in real_bcs + err_bcs:
        for _ in range(n):
            idx += 1
            r1_recs.append((f"q{idx}", bc + "TG", "I" * 18))
            r2_recs.append((f"q{idx}", revcomp(bc) + "TG", "I" * 18))
    p1, p2 = tmp_path / "libqc_R1.fastq.gz", tmp_path / "libqc_R2.fastq.gz"
    _write_fq_gz(p1, r1_recs)
    _write_fq_gz(p2, r2_recs)

    out_dir = tmp_path / "bqc_out"
    summaries = run_barcode_qc_batch([("TestLib", p1, p2)], out_dir)
    assert len(summaries) == 1
    s = summaries[0]
    assert s["total_reads"] == 236
    assert s["raw_unique_barcodes"] == 6
    assert s["real_unique_barcodes"] == 3
    assert s["error_barcodes_collapsed"] == 3
    assert s["error_reads_rescued"] == 6
    assert (out_dir / "barcode_qc_report.html").exists()
    assert (out_dir / "barcode_qc_summary.tsv").exists()


def test_missing_replicate_channel_handled_cleanly():
    """Ensure a replicate missing one channel (tot_raw == 0) does not crash Option-B freq."""
    from seqtoscore.config import AssayConfig, FilterConfig
    from seqtoscore.scoring.scorers import get_scorer

    rows = []
    for var, cat, f_val in [("WT", "WT", 100), ("A10V", "missense", 50)]:
        for b in range(3):
            rows.append(
                {
                    "barcode": f"M_{var}_{b}",
                    "raw_variant": var,
                    "source": "library",
                    "collision": False,
                    "variant": var,
                    "hgvs_p": "p.=" if var == "WT" else f"p.{var}",
                    "mutation_type": cat,
                    "variant_category": cat,
                    "wt_aa": None,
                    "mut_aa": None,
                    "position": None if var == "WT" else 10,
                    "raw_Flag_1": f_val, "raw_HT_1": 100,
                    "raw_Flag_2": f_val, "raw_HT_2": 100,
                    "raw_Flag_3": f_val, "raw_HT_3": 0,  # missing HT_3!
                }
            )
    bc_df = pd.DataFrame(rows)
    assay_cfg = AssayConfig(numerator="Flag", denominator="HT", scorer="ratio")
    res = get_scorer("ratio").score(bc_df, assay_cfg, FilterConfig(min_count=10), [1, 2, 3])
    vdf = res.variant_df.set_index("variant")
    assert vdf.loc["A10V", "score_1"] == pytest.approx(0.5, abs=1e-6)
    assert vdf.loc["A10V", "score_2"] == pytest.approx(0.5, abs=1e-6)
    assert pd.isna(vdf.loc["A10V", "score_3"])
    assert pd.isna(vdf.loc["A10V", "freq_HT_3"])
    assert int(vdf.loc["A10V", "count_Flag_3"]) == 150


def test_sortseq_universal_standards_and_gain_guard(tmp_path: Path):
    """Verify standards.csv calibrates sortseq/VAMP-seq (linear fit) and gain_correction skips."""
    from seqtoscore.config import CalibrationConfig, ExtractConfig, FilterConfig, PipelineConfig, load_manifest
    from seqtoscore.maps import load_registry, revcomp
    from seqtoscore.pipeline import run_pipeline

    bcs = [
        ("ACGTACGTACGTACGT", "WT"),
        ("TGCATGCATGCATGCA", "WT"),
        ("GGGGCCCCAAAATTTT", "A10V"),
        ("AAAATTTTGGGGCCCC", "A10V"),
        ("CGTACGTACGTACGTA", "Q20*"),
        ("ATCGATCGATCGATCG", "Q20*"),
    ]
    map_csv = tmp_path / "f8.csv"
    map_csv.write_text(
        "barcode,aaChanges,size\n" + "\n".join(f"{b},{v},10" for b, v in bcs) + "\n",
        encoding="utf-8",
    )
    # Generic standards.csv with a single `assigned` column (works for any assay including sortseq!)
    std_csv = tmp_path / "standards.csv"
    std_csv.write_text(
        "barcode,name,role,assigned\n"
        "TTTTGGGGCCCCAAAA,StdHigh,standard,1.0\n"
        "CCCCTTTTAAAAGGGG,StdMid,standard,0.5\n"
        "GCTAGCTAGCTAGCTA,StdLow,standard,0.0\n",
        encoding="utf-8",
    )
    # Bin distributions across Q1..Q4 for each barcode (2 replicates)
    dists = {
        "ACGTACGTACGTACGT": [5, 10, 30, 155],
        "TGCATGCATGCATGCA": [5, 10, 30, 155],
        "GGGGCCCCAAAATTTT": [10, 90, 90, 10],
        "AAAATTTTGGGGCCCC": [10, 90, 90, 10],
        "CGTACGTACGTACGTA": [180, 20, 0, 0],
        "ATCGATCGATCGATCG": [180, 20, 0, 0],
        "TTTTGGGGCCCCAAAA": [5, 10, 30, 155],   # StdHigh ~ WT (1.0)
        "CCCCTTTTAAAAGGGG": [10, 90, 90, 10],   # StdMid ~ 0.5
        "GCTAGCTAGCTAGCTA": [180, 20, 0, 0],    # StdLow ~ nonsense (0.0)
    }
    m_rows = []
    for rep in (1, 2):
        for qi, q in enumerate(("Q1", "Q2", "Q3", "Q4")):
            recs = []
            idx = 0
            for bc, d in dists.items():
                for _ in range(d[qi]):
                    idx += 1
                    recs.append((f"r{idx}", bc, "I" * 16))
            p1 = tmp_path / f"f8_{q}_r{rep}_R1.fastq.gz"
            _write_fq_gz(p1, recs)
            m_rows.append(
                f"f8,sortseq,antiA2,{rep},{q},r1,{p1.name},,"
            )
    manifest = tmp_path / "manifest.csv"
    manifest.write_text(
        "library,assay,condition,replicate,channel,run_id,r1,r2,merge_mode\n"
        + "\n".join(m_rows)
        + "\n",
        encoding="utf-8",
    )
    reg = load_registry([("f8", map_csv)], standards_path=std_csv)
    cfg = PipelineConfig(
        extract=ExtractConfig(mode="single_end", orientation="fwd", standards_orientation="fwd", barcode_len=16),
        filters=FilterConfig(min_count=10, min_mean_barcodes=1.0, outlier_enabled=False),
        calibration=CalibrationConfig(gain_correction_enabled="auto", standard_curve_enabled="auto", standard_curve_fit="auto"),
    )
    ws = tmp_path / "ws_sort"
    run_pipeline(load_manifest(manifest, data_dir=tmp_path), reg, [("f8", map_csv)], std_csv, cfg, ws, cpus=1, skip_qc=True)

    cell = ws / "scores/f8__sortseq__antiA2"
    vdf = pd.read_csv(cell / "variant_scores.tsv", sep="\t").set_index("variant")
    summ = json.loads((cell / "qc/summary.json").read_text())

    # Standard curve applied to sortseq using linear fit!
    assert summ["standard_curve"]["applied"] is True
    assert summ["standard_curve"]["fit"] == "linear"
    assert vdf.loc["WT", "std_score_mean"] == pytest.approx(1.0, abs=0.05)
    assert vdf.loc["Q20*", "std_score_mean"] == pytest.approx(0.0, abs=0.05)
    assert vdf.loc["A10V", "std_score_mean"] == pytest.approx(0.5, abs=0.05)

    # Gain correction explicitly refused on sortseq scale!
    assert all("incompatible score scale" in g["status"] for g in summ["gain_correction"])


def test_growth_auto_dispatch_2tp_and_3tp(tmp_path: Path):
    """Verify `assay=growth` auto-dispatches 2 channels -> enrich2_ratio and >=3 -> enrich2_wls."""
    from seqtoscore.config import ExtractConfig, FilterConfig, PipelineConfig, load_manifest
    from seqtoscore.maps import load_registry
    from seqtoscore.pipeline import run_pipeline

    bcs = [("ACGTACGTACGTACGT", "WT"), ("GGGGCCCCAAAATTTT", "M918T"), ("CGTACGTACGTACGTA", "W50*")]
    map_csv = tmp_path / "g.csv"
    map_csv.write_text(
        "barcode,aaChanges,size\n" + "\n".join(f"{b},{v},10" for b, v in bcs) + "\n",
        encoding="utf-8",
    )

    def write_se(name: str, cnts: dict[str, int]) -> Path:
        recs, idx = [], 0
        for bc, n in cnts.items():
            for _ in range(n):
                idx += 1
                recs.append((f"g{idx}", bc, "I" * 16))
        p = tmp_path / f"{name}.fastq.gz"
        _write_fq_gz(p, recs)
        return p

    # 3-timepoint growth timecourse: TP0, TP1, TP4 (auto-inferred t=[0, 1, 4] -> enrich2_wls!)
    p_tp0 = write_se("tp0", {"ACGTACGTACGTACGT": 100, "GGGGCCCCAAAATTTT": 100, "CGTACGTACGTACGTA": 100})
    p_tp1 = write_se("tp1", {"ACGTACGTACGTACGT": 100, "GGGGCCCCAAAATTTT": 141, "CGTACGTACGTACGTA": 60})
    p_tp4 = write_se("tp4", {"ACGTACGTACGTACGT": 100, "GGGGCCCCAAAATTTT": 400, "CGTACGTACGTACGTA": 15})

    manifest = tmp_path / "m_wls.csv"
    manifest.write_text(
        "library,assay,condition,replicate,channel,run_id,r1\n"
        f"lib1,growth,timecourse,1,TP0,r1,{p_tp0.name}\n"
        f"lib1,growth,timecourse,1,TP1,r1,{p_tp1.name}\n"
        f"lib1,growth,timecourse,1,TP4,r1,{p_tp4.name}\n"
        f"lib1,growth,endpoint,1,input,r1,{p_tp0.name}\n"
        f"lib1,growth,endpoint,1,selected,r1,{p_tp4.name}\n",
        encoding="utf-8",
    )
    reg = load_registry([("lib1", map_csv)])
    cfg = PipelineConfig(
        extract=ExtractConfig(mode="single_end", orientation="fwd", barcode_len=16),
        filters=FilterConfig(min_count=10, min_mean_barcodes=1.0, outlier_enabled=False),
    )
    ws = tmp_path / "ws_growth"
    run_pipeline(load_manifest(manifest, data_dir=tmp_path), reg, [("lib1", map_csv)], None, cfg, ws, cpus=1, skip_qc=True)

    s_wls = json.loads((ws / "scores/lib1__growth__timecourse/qc/summary.json").read_text())
    s_rat = json.loads((ws / "scores/lib1__growth__endpoint/qc/summary.json").read_text())
    assert s_wls["scorer_metadata"]["scorer"] == "enrich2_wls"
    assert s_wls["scorer_metadata"]["timepoints"] == [0.0, 1.0, 4.0]
    assert s_wls["error_model"] == "enrich2_rml"
    assert s_rat["scorer_metadata"]["scorer"] == "enrich2_ratio"
    assert s_rat["error_model"] == "enrich2_rml"

    df_wls = pd.read_csv(ws / "scores/lib1__growth__timecourse/variant_scores.tsv", sep="\t").set_index("variant")
    assert df_wls.loc["WT", "score_mean"] == 0.0
    assert df_wls.loc["M918T", "score_mean"] == pytest.approx(np.log(4.0), abs=0.05)
    assert df_wls.loc["W50*", "score_mean"] < -1.5


def test_canonical_assay_presets_and_legacy_aliases():
    cfg = PipelineConfig()
    assert cfg.get_assay_config("labelseq_activity").scorer == "ratio"
    assert cfg.get_assay_config("labelseq_abundance").numerator == "Flag"
    assert cfg.get_assay_config("labelseq_interaction").numerator == "Strep"
    assert cfg.get_assay_config("sortseq").scorer == "weighted_bin"
    assert cfg.get_assay_config("growth").scorer == "enrich2"
    assert cfg.get_assay_config("count_only").scorer == "count_only"
    # Legacy aliases resolve transparently
    assert cfg.get_assay_config("activity").numerator == "pEM1"
    assert cfg.get_assay_config("abundance").denominator == "HT"
    assert cfg.get_assay_config("vampseq").scorer == "weighted_bin"
    assert cfg.get_assay_config("growth_wls").scorer == "enrich2"


def test_softfilter_vs_unresolved_collisions_and_stage2_toggle(tmp_path: Path):
    """Verify softfilter-resolved `collision='collision'` unique barcodes are kept by default,
    can be dropped via `drop_softfilter_collisions=True` in Stage 2 without recounting,
    and true duplicate barcodes (>1 variant in the map) are ALWAYS dropped."""
    from seqtoscore.config import ExtractConfig, FilterConfig, PipelineConfig, load_manifest
    from seqtoscore.maps import load_registry
    from seqtoscore.pipeline import run_pipeline, run_scoring

    # subassembly-lite softfilter-style LUT:
    # - BC_WT1: clean WT
    # - BC_SF1: unique barcode carrying softfilter provenance tag `collision="collision"` (dominant cluster)
    # - BC_DUP: TRUE unresolved duplicate barcode mapping to two distinct variants in the same map
    map_csv = tmp_path / "lib_clusters_transl_softfilter.csv"
    map_csv.write_text(
        "virtualBarcode,upBarcode,size,collision,aaChanges\n"
        "ACGTACGTACGTACGT,ACGTACGTACGTACGT,20,,WT\n"
        "GGGGCCCCAAAATTTT,GGGGCCCCAAAATTTT,25,collision,A10V\n"
        "TTTTAAAACCCCGGGG,TTTTAAAACCCCGGGG,15,,A10V\n"
        "CGTACGTACGTACGTA,CGTACGTACGTACGTA,12,collision,M20K\n"
        "CGTACGTACGTACGTA,CGTACGTACGTACGTA,10,collision,M20R\n",
        encoding="utf-8",
    )

    def write_fq(name: str, cnts: dict[str, int]) -> Path:
        recs, idx = [], 0
        for bc, n in cnts.items():
            for _ in range(n):
                idx += 1
                recs.append((f"r{idx}", bc, "I" * 16))
        p = tmp_path / f"{name}.fastq.gz"
        _write_fq_gz(p, recs)
        return p

    p_e40 = write_fq(
        "e40",
        {
            "ACGTACGTACGTACGT": 100,
            "GGGGCCCCAAAATTTT": 100,  # softfilter-tagged A10V (kept by default)
            "TTTTAAAACCCCGGGG": 100,  # clean A10V
            "CGTACGTACGTACGTA": 100,  # true duplicate M20K/M20R (always dropped)
        },
    )
    p_pem1 = write_fq(
        "pem1",
        {
            "ACGTACGTACGTACGT": 100,
            "GGGGCCCCAAAATTTT": 200,
            "TTTTAAAACCCCGGGG": 200,
            "CGTACGTACGTACGTA": 200,
        },
    )

    manifest = tmp_path / "manifest.csv"
    manifest.write_text(
        "library,assay,condition,replicate,channel,run_id,r1\n"
        f"lib1,labelseq_activity,No_treatment,1,E40,r1,{p_e40.name}\n"
        f"lib1,labelseq_activity,No_treatment,1,pEM1,r1,{p_pem1.name}\n",
        encoding="utf-8",
    )
    samples = load_manifest(manifest, data_dir=tmp_path)
    reg = load_registry([("lib1", map_csv)])

    # Check map loader separation
    ldf = reg.library_maps["lib1"].set_index("barcode")
    assert bool(ldf.loc["GGGGCCCCAAAATTTT", "softfilter_collision"]) is True
    assert bool(ldf.loc["GGGGCCCCAAAATTTT", "collision"]) is False
    assert (ldf.loc["CGTACGTACGTACGTA", "collision"]).all()

    ws = tmp_path / "ws_coll"
    cfg_keep = PipelineConfig(
        extract=ExtractConfig(mode="single_end", orientation="fwd", barcode_len=16),
        filters=FilterConfig(min_count=10, min_mean_barcodes=1.0, outlier_enabled=False),
    )
    run_pipeline(samples, reg, [("lib1", map_csv)], None, cfg_keep, ws, cpus=1, skip_qc=True)

    cell = ws / "scores/lib1__labelseq_activity__No_treatment"
    vdf_keep = pd.read_csv(cell / "variant_scores.tsv", sep="\t").set_index("variant")
    # Default keeps softfilter-tagged BC -> A10V has BOTH barcodes (2)
    assert vdf_keep.loc["A10V", "quant_barcodes_rep_1"] == 2
    assert vdf_keep.loc["A10V", "score_1"] == pytest.approx(2.0, abs=1e-6)
    # True unresolved duplicate M20K/M20R was dropped!
    assert "M20K" not in vdf_keep.index
    assert "M20R" not in vdf_keep.index

    # Re-run Stage 2 ONLY (from cached counts) with drop_softfilter_collisions=True -> A10V drops to 1 BC
    cfg_drop = PipelineConfig(
        extract=ExtractConfig(mode="single_end", orientation="fwd", barcode_len=16),
        filters=FilterConfig(
            min_count=10,
            min_mean_barcodes=1.0,
            outlier_enabled=False,
            drop_softfilter_collisions=True,
        ),
    )
    run_scoring(samples, reg, cfg_drop, ws, skip_qc=True)
    vdf_drop = pd.read_csv(cell / "variant_scores.tsv", sep="\t").set_index("variant")
    assert vdf_drop.loc["A10V", "quant_barcodes_rep_1"] == 1


def test_incomplete_replicate_dropped_with_warning(tmp_path: Path):
    """Verify structurally incomplete replicates (e.g. Flag_3 without Halo_3) are dropped
    before scoring with a warning and do not dilute mean_quant_barcodes."""
    from seqtoscore.config import ExtractConfig, FilterConfig, PipelineConfig, load_manifest
    from seqtoscore.maps import load_registry
    from seqtoscore.pipeline import run_pipeline

    bcs = _rand_bcs(10, length=16, seed=101)
    map_rows = [(bcs[i], "WT") for i in range(5)] + [(bcs[5 + i], "A10V") for i in range(5)]
    map_csv = tmp_path / "ret.csv"
    map_csv.write_text(
        "barcode,aaChanges,size\n" + "\n".join(f"{b},{v},10" for b, v in map_rows) + "\n",
        encoding="utf-8",
    )

    def write_fq(name: str, cnts: dict[str, int]) -> Path:
        recs, idx = [], 0
        for bc, n in cnts.items():
            for _ in range(n):
                idx += 1
                recs.append((f"r{idx}", bc, "I" * 16))
        p = tmp_path / f"{name}.fastq.gz"
        _write_fq_gz(p, recs)
        return p

    base_ht = {b: 100 for b in bcs}
    base_flag = {b: (100 if i < 5 else 200) for i, b in enumerate(bcs)}
    f_flag1 = write_fq("flag1", base_flag)
    f_ht1 = write_fq("ht1", base_ht)
    f_flag2 = write_fq("flag2", base_flag)
    f_ht2 = write_fq("ht2", base_ht)
    f_flag3 = write_fq("flag3", base_flag)  # Rep 3 has NO Halo/HT!

    manifest = tmp_path / "manifest.csv"
    manifest.write_text(
        "library,assay,condition,replicate,channel,run_id,r1\n"
        f"ret,labelseq_abundance,untreated,1,Flag,r1,{f_flag1.name}\n"
        f"ret,labelseq_abundance,untreated,1,Halo,r1,{f_ht1.name}\n"
        f"ret,labelseq_abundance,untreated,2,Flag,r1,{f_flag2.name}\n"
        f"ret,labelseq_abundance,untreated,2,Halo,r1,{f_ht2.name}\n"
        f"ret,labelseq_abundance,untreated,3,Flag,r1,{f_flag3.name}\n",
        encoding="utf-8",
    )
    samples = load_manifest(manifest, data_dir=tmp_path)
    reg = load_registry([("ret", map_csv)])
    cfg = PipelineConfig(
        extract=ExtractConfig(mode="single_end", orientation="fwd", barcode_len=16),
        filters=FilterConfig(min_count=10, min_mean_barcodes=5.0, min_reps=2, outlier_enabled=False),
    )
    logs: list[str] = []
    ws = tmp_path / "ws_incomp"
    run_pipeline(samples, reg, [("ret", map_csv)], None, cfg, ws, cpus=1, skip_qc=True, log_fn=logs.append)

    assert any("dropping incomplete replicate 3" in msg for msg in logs)
    cell = ws / "scores/ret__labelseq_abundance__untreated"
    summ = json.loads((cell / "qc/summary.json").read_text())
    assert summ["rep_ids"] == [1, 2]
    assert summ["dropped_incomplete_replicates"] == [
        {"replicate": 3, "present_channels": ["Flag"], "missing_channels": ["HT"]}
    ]
    vdf = pd.read_csv(cell / "variant_scores.tsv", sep="\t").set_index("variant")
    assert "score_3" not in vdf.columns
    # A10V has 5 BCs in rep 1 & rep 2 -> mean_quant_barcodes MUST be 5.0 (not 10/3=3.33!)
    assert vdf.loc["A10V", "mean_quant_barcodes"] == pytest.approx(5.0)
    assert vdf.loc["A10V", "score_mean"] == pytest.approx(2.0, abs=1e-6)


def test_partial_replicate_dropout_and_min_reps_filter(tmp_path: Path):
    """Verify partial-replicate dropout: 2-of-3 stays scored with widened CI, while 1-of-3
    (even when clearing min_mean_barcodes) is excluded by default `min_reps=2`."""
    from seqtoscore.config import ExtractConfig, FilterConfig, PipelineConfig, load_manifest
    from seqtoscore.maps import load_registry
    from seqtoscore.pipeline import run_pipeline, run_scoring

    bcs = _rand_bcs(12, length=16, seed=202)
    # WT: 3 BCs in all 3 reps; A10V: 3 BCs in reps 1 & 2 (drops out in rep 3);
    # D20A: 6 BCs in rep 1 ONLY (mean_quant_barcodes = 6/3 = 2.0, but score_n_reps = 1!)
    map_rows = (
        [(bcs[i], "WT") for i in range(3)]
        + [(bcs[3 + i], "A10V") for i in range(3)]
        + [(bcs[6 + i], "D20A") for i in range(6)]
    )
    map_csv = tmp_path / "lib.csv"
    map_csv.write_text(
        "barcode,aaChanges,size\n" + "\n".join(f"{b},{v},10" for b, v in map_rows) + "\n",
        encoding="utf-8",
    )

    def write_fq(name: str, cnts: dict[str, int]) -> Path:
        recs, idx = [], 0
        for bc, n in cnts.items():
            for _ in range(n):
                idx += 1
                recs.append((f"r{idx}", bc, "I" * 16))
        p = tmp_path / f"{name}.fastq.gz"
        _write_fq_gz(p, recs)
        return p

    m_rows = []
    for rep in (1, 2, 3):
        ht_cnts = {b: 100 for b in bcs[:3]}
        fl_cnts = {b: 100 for b in bcs[:3]}
        if rep in (1, 2):
            for b in bcs[3:6]:
                ht_cnts[b] = 100
                fl_cnts[b] = 50 if rep == 1 else 60
        if rep == 1:
            for b in bcs[6:12]:
                ht_cnts[b] = 100
                fl_cnts[b] = 30
        pf = write_fq(f"fl_{rep}", fl_cnts)
        ph = write_fq(f"ht_{rep}", ht_cnts)
        m_rows.append(f"lib1,labelseq_abundance,No_treatment,{rep},Flag,r1,{pf.name}")
        m_rows.append(f"lib1,labelseq_abundance,No_treatment,{rep},Halo,r1,{ph.name}")

    manifest = tmp_path / "manifest.csv"
    manifest.write_text(
        "library,assay,condition,replicate,channel,run_id,r1\n" + "\n".join(m_rows) + "\n",
        encoding="utf-8",
    )
    samples = load_manifest(manifest, data_dir=tmp_path)
    reg = load_registry([("lib1", map_csv)])
    ws = tmp_path / "ws_minreps"
    cfg = PipelineConfig(
        extract=ExtractConfig(mode="single_end", orientation="fwd", barcode_len=16),
        filters=FilterConfig(min_count=10, min_mean_barcodes=2.0, min_reps=2, outlier_enabled=False),
    )
    run_pipeline(samples, reg, [("lib1", map_csv)], None, cfg, ws, cpus=1, skip_qc=True)

    cell = ws / "scores/lib1__labelseq_abundance__No_treatment"
    vdf = pd.read_csv(cell / "variant_scores.tsv", sep="\t").set_index("variant")
    edf = pd.read_csv(cell / "excluded_variants.tsv", sep="\t").set_index("variant")

    # WT (3/3) and A10V (2/3) are scored with finite CIs
    assert vdf.loc["WT", "score_n_reps"] == 3
    assert vdf.loc["A10V", "score_n_reps"] == 2
    assert np.isfinite(vdf.loc["A10V", "score_ci_low"])
    assert np.isfinite(vdf.loc["A10V", "score_ci_high"])
    # D20A (1/3, mean_quant_barcodes=2.0) is excluded by min_reps=2!
    assert "D20A" not in vdf.index
    assert edf.loc["D20A", "exclusion_reason"] == "score_n_reps<2"

    # Setting min_reps=1 in Stage 2 brings D20A back into variant_scores.tsv
    cfg1 = PipelineConfig(
        extract=ExtractConfig(mode="single_end", orientation="fwd", barcode_len=16),
        filters=FilterConfig(min_count=10, min_mean_barcodes=2.0, min_reps=1, outlier_enabled=False),
    )
    run_scoring(samples, reg, cfg1, ws, skip_qc=True)
    vdf1 = pd.read_csv(cell / "variant_scores.tsv", sep="\t").set_index("variant")
    assert vdf1.loc["D20A", "score_n_reps"] == 1
    assert np.isnan(vdf1.loc["D20A", "score_ci_low"])


def test_provenance_verify_and_multiuser_catalog(tmp_path: Path):
    """Verify ExperimentConfig naming, automatic provenance.json, raw_data verify,
    and NFS-safe multi-user experiments.tsv + searchable experiments.html catalog."""
    from seqtoscore.barcode_qc import run_barcode_qc_batch
    from seqtoscore.config import (
        ExperimentConfig,
        ExtractConfig,
        FilterConfig,
        PipelineConfig,
        load_manifest,
        suggest_experiment_dir_name,
    )
    from seqtoscore.maps import load_registry
    from seqtoscore.pipeline import run_pipeline
    from seqtoscore.provenance import build_catalog, verify_workspace

    assert (
        suggest_experiment_dir_name("20261118", "sbg", "RET_SB1", "abundance", "HSP90i")
        == "20261118_sbg_RET_SB1_abundance_HSP90i"
    )

    raw_ill = tmp_path / "raw_data/illumina/261118/demux"
    outputs_root = tmp_path / "pipeline_outputs"
    subasm_pb = outputs_root / "SUBASSEMBLY/260910/runs/RET_SB1/m84046_RET_SB1_clustering"
    raw_ill.mkdir(parents=True)
    subasm_pb.mkdir(parents=True)

    bcs = _rand_bcs(6, length=16, seed=303)
    map_csv = subasm_pb / "clusters_transl_softfilter.csv"
    map_csv.write_text(
        "barcode,aaChanges,size\n"
        + "\n".join(f"{b},{'WT' if i < 3 else 'A10V'},10" for i, b in enumerate(bcs))
        + "\n",
        encoding="utf-8",
    )

    def write_fq(p: Path, cnts: dict[str, int]) -> Path:
        recs, idx = [], 0
        for bc, n in cnts.items():
            for _ in range(n):
                idx += 1
                recs.append((f"r{idx}", bc, "I" * 16))
        _write_fq_gz(p, recs)
        return p

    f_fl1 = write_fq(raw_ill / "RET_Flag_1_R1.fastq.gz", {b: (100 if i < 3 else 150) for i, b in enumerate(bcs)})
    f_ht1 = write_fq(raw_ill / "RET_Halo_1_R1.fastq.gz", {b: 100 for b in bcs})
    f_fl2 = write_fq(raw_ill / "RET_Flag_2_R1.fastq.gz", {b: (100 if i < 3 else 160) for i, b in enumerate(bcs)})
    f_ht2 = write_fq(raw_ill / "RET_Halo_2_R1.fastq.gz", {b: 100 for b in bcs})

    ws1 = outputs_root / "LABELSEQ/20261118_sbg_RET_SB1_abundance_HSP90i"
    ws1.mkdir(parents=True)
    manifest = ws1 / "manifest.csv"
    manifest.write_text(
        "library,assay,condition,replicate,channel,run_id,r1\n"
        f"RET_SB1,labelseq_abundance,HSP90i,1,Flag,261118,{f_fl1}\n"
        f"RET_SB1,labelseq_abundance,HSP90i,1,Halo,261118,{f_ht1}\n"
        f"RET_SB1,labelseq_abundance,HSP90i,2,Flag,261118,{f_fl2}\n"
        f"RET_SB1,labelseq_abundance,HSP90i,2,Halo,261118,{f_ht2}\n",
        encoding="utf-8",
    )
    reg = load_registry([("RET_SB1", map_csv)])
    cfg = PipelineConfig(
        experiment=ExperimentConfig(
            id="20261118_sbg_RET_SB1_abundance_HSP90i",
            owner="sbg",
            description="RET SB1 abundance HSP90i canonical run",
            status="canonical",
            tags=["RET", "HSP90i"],
        ),
        extract=ExtractConfig(mode="single_end", orientation="fwd", barcode_len=16),
        filters=FilterConfig(min_count=10, min_mean_barcodes=2.0, min_reps=2, outlier_enabled=False),
    )
    run_pipeline(
        load_manifest(manifest),
        reg,
        [("RET_SB1", map_csv)],
        None,
        cfg,
        ws1,
        cpus=1,
        manifest_path=manifest,
        skip_qc=True,
    )

    # Also run a second experiment by a different user (LibraryBuild barcode-qc)
    ws2 = outputs_root / "LibraryBuild/20261118_dfowler_barcode_qc_ETV6"
    run_barcode_qc_batch(
        [("ETV6_Act", f_ht1, None)],
        ws2,
        barcode_len=16,
        skip_plots=True,
        owner="dfowler",
        description="ETV6 plasmid barcode diversity QC",
    )

    # 1. Provenance JSON written and traceable
    prov1 = json.loads((ws1 / "provenance.json").read_text())
    assert prov1["experiment"]["owner"] == "sbg"
    assert prov1["experiment"]["status"] == "canonical"
    assert prov1["experiment"]["date"] == "20261118"
    assert prov1["inputs"]["illumina_runs"] == ["261118"]
    assert prov1["inputs"]["maps"]["RET_SB1"]["pacbio_run"] == "260910"

    # 2. verify_workspace passes cleanly against raw_data root (auto-allowing sibling pipeline_outputs/SUBASSEMBLY)
    v_ok = verify_workspace(ws1, raw_data_roots=[tmp_path / "raw_data"])
    assert v_ok["ok"] is True
    assert v_ok["errors"] == []
    assert v_ok["warnings"] == []

    # Legacy raw_data/pacbio/<run>/ paths also still infer pacbio_run cleanly
    from seqtoscore.provenance import _infer_pacbio_run
    assert _infer_pacbio_run(tmp_path / "raw_data/pacbio/260910/RET_SB1/clusters_transl_softfilter.csv.gz") == "260910"
    assert _infer_pacbio_run(map_csv) == "260910"

    # 3. build_catalog combines both users' experiments into experiments.tsv + experiments.html
    cat = build_catalog(outputs_root)
    assert cat["n_experiments"] == 2
    assert cat["n_cells"] == 2
    cat_df = pd.read_csv(outputs_root / "experiments.tsv", sep="\t")
    assert set(cat_df["owner"]) == {"sbg", "dfowler"}
    assert set(cat_df["assay_class"]) == {"LABELSEQ", "LibraryBuild"}
    assert set(cat_df["status"]) == {"canonical", "active"}
    html_txt = (outputs_root / "experiments.html").read_text()
    assert "20261118_sbg_RET_SB1_abundance_HSP90i" in html_txt
    assert "20261118_dfowler_barcode_qc_ETV6" in html_txt
    assert "badge-canonical" in html_txt

    # 4. Mutating/deleting a raw_data input is caught by verify_workspace
    f_ht2.unlink()
    v_bad = verify_workspace(ws1, raw_data_roots=[tmp_path / "raw_data"])
    assert v_bad["ok"] is False
    assert any("missing file on disk" in e for e in v_bad["errors"])


def test_f8_aa_construct_standards_and_std_suffix_disambiguation(tmp_path: Path):
    """Verify F8-style standards CSV (`aa_construct` column) appends `_std` to all spike-in
    standards (unless already suffixed) so none merge with endogenous library variants."""
    from seqtoscore.maps import load_standards

    std_csv = tmp_path / "20261217_F8_standards.csv"
    std_csv.write_text(
        "barcode,reads,aa_construct,kind,assigned\n"
        "GAATGTTTTTATGTTT,15193,WT,wild type,1.0\n"
        "AAGTTTTTATTTTTAC,27726,A415V,missense,0.0\n"
        "ATGCTGAGTAGTCTTA,29949,K1306del,in-frame deletion,0.95\n"
        "CCCCCCCCCCCCCCCC,10000,R1027C,missense,0.78\n"
        "GGGGGGGGGGGGGGGG,10000,empty_vector_std,negative_control,\n",
        encoding="utf-8",
    )
    std_df, assigned = load_standards(std_csv)
    by_bc = std_df.set_index("barcode")["name"].to_dict()
    assert by_bc["GAATGTTTTTATGTTT"] == "WT_std"
    assert by_bc["AAGTTTTTATTTTTAC"] == "A415V_std"
    assert by_bc["ATGCTGAGTAGTCTTA"] == "K1306del_std"
    assert by_bc["CCCCCCCCCCCCCCCC"] == "R1027C_std"
    assert by_bc["GGGGGGGGGGGGGGGG"] == "empty_vector_std"
    assert assigned["*"]["WT_std"] == 1.0
    assert assigned["*"]["R1027C_std"] == 0.78


def test_import_sheet_pipeline_notes_and_reseq_tag(tmp_path: Path):
    """Verify `import_pooling_sheet` parses `_reseq_<DATE>` / `_repeat_<DATE>` tags in Sample_ID
    without corrupting replicate numbers, and honors `pipeline_notes` overrides."""
    from seqtoscore.sge import import_pooling_sheet

    sheet = tmp_path / "12172026_p4_50.csv"
    sheet.write_text(
        "Sample_ID,Sample_Name,pipeline_notes\n"
        "RET_SB2_DMSO_Flag_2_reseq_20261125,RET_SB2_DMSO_Flag_2_reseq_20261125,\n"
        "RET_SB2_DMSO_Halo_3_repeat_20261125,RET_SB2_DMSO_Halo_3_repeat_20261125,\n"
        "F8_MAVE2_anti-C1_Q3_Rep2,F8_MAVE2_anti-C1_Q3_Rep2,pipeline=sortseq; library=F8_MAVE2; assay=sortseq; condition=anti-C1; bin=Q3; rep=2\n"
        "EGFR_pooled_pEM1_1,EGFR_pooled_pEM1_1,pipeline=labelseq; library=EGFR_SB1+EGFR_SB2; assay=labelseq_activity; condition=SerumStarve; channel=pEM1; rep=1; reseq_of=20261211\n"
        "Phix (seqwell),Phix,\n",
        encoding="utf-8",
    )
    rows = import_pooling_sheet(sheet, run_id="20261217")
    assert len(rows) == 4
    # 1) _reseq_20261125 -> rep=2 (NOT 20261125!), merge_mode=sum
    assert rows[0]["replicate"] == "2"
    assert rows[0]["channel"] == "Flag"
    assert rows[0]["condition"] == "DMSO"
    assert rows[0]["merge_mode"] == "sum"
    # 2) _repeat_20261125 -> rep=3, merge_mode=separate_rep
    assert rows[1]["replicate"] == "3"
    assert rows[1]["channel"] == "HT"
    assert rows[1]["merge_mode"] == "separate_rep"
    # 3) pipeline_notes sortseq row
    assert rows[2]["library"] == "F8_MAVE2"
    assert rows[2]["assay"] == "sortseq"
    assert rows[2]["condition"] == "anti-C1"
    assert rows[2]["channel"] == "Q3"
    assert rows[2]["replicate"] == "2"
    # 4) pooled library `+` -> `;` and reseq_of -> sum
    assert rows[3]["library"] == "EGFR_SB1;EGFR_SB2"
    assert rows[3]["condition"] == "SerumStarve"
    assert rows[3]["merge_mode"] == "sum"


def test_find_run_sample_sheet_retrospective_and_future_demux(tmp_path: Path):
    """Verify run-directory sample-sheet resolution handles both:
      - Future bcl-convert demux (SampleSheet.csv with pipeline_notes -> preferred)
      - Retrospective runs (bare SampleSheet.csv + archived gsheet_sample_sheet_*.csv -> prefers gsheet)
      - Legacy runs (bare SampleSheet.csv only -> falls back cleanly)."""
    from seqtoscore.sge import find_run_sample_sheet, import_pooling_sheet

    # 1. Future demux: SampleSheet.csv already has pipeline_notes
    d_future = tmp_path / "20261222_future"
    d_future.mkdir()
    (d_future / "SampleSheet.csv").write_text(
        "[Data]\nSample_ID,index,index2,pipeline_notes\n"
        "EGFR_SB2_DMSO_Flag_1,AAAA,TTTT,pipeline=labelseq; library=EGFR_SB2; assay=labelseq_abundance; condition=DMSO; channel=Flag; rep=1\n",
        encoding="utf-8",
    )
    (d_future / "gsheet_sample_sheet_20261222.csv").write_text(
        "Sample_ID,pipeline_notes\nEGFR_SB2_DMSO_Flag_1,pipeline=labelseq; library=OLD\n",
        encoding="utf-8",
    )
    assert find_run_sample_sheet(d_future).name == "SampleSheet.csv"

    # 2. Retrospective run: bare SampleSheet.csv + archived gsheet_sample_sheet_*.csv
    d_retro = tmp_path / "20261217_retro"
    d_retro.mkdir()
    (d_retro / "SampleSheet.csv").write_text(
        "[Data]\nSample_ID,index,index2\nRET_SB2_DMSO_Flag_1,AAAA,TTTT\n",
        encoding="utf-8",
    )
    (d_retro / "gsheet_sample_sheet_20261217.csv").write_text(
        "Sample_ID,pipeline_notes\n"
        "RET_SB2_DMSO_Flag_1,pipeline=labelseq; library=RET_SB2; assay=labelseq_abundance; condition=DMSO; channel=Flag; rep=1; reseq_of=20261125\n",
        encoding="utf-8",
    )
    assert find_run_sample_sheet(d_retro).name == "gsheet_sample_sheet_20261217.csv"
    rows = import_pooling_sheet(d_retro)
    assert len(rows) == 1
    assert rows[0]["library"] == "RET_SB2"
    assert rows[0]["run_id"] == "20261217_retro"

    # 3. Legacy fallback: bare SampleSheet.csv only
    d_legacy = tmp_path / "20261118_legacy"
    d_legacy.mkdir()
    (d_legacy / "SampleSheet.csv").write_text(
        "[Data]\nSample_ID,index,index2\nRET_SB1_HSp90_Flag_2,AAAA,TTTT\n",
        encoding="utf-8",
    )
    assert find_run_sample_sheet(d_legacy).name == "SampleSheet.csv"


def test_slack_token_and_channel_resolution(tmp_path: Path, monkeypatch):
    """Verify Slack bot token & channel lookup order and setup instructions."""
    from seqtoscore.slack import (
        DEFAULT_CHANNEL,
        resolve_slack_channel,
        resolve_slack_token,
        slack_setup_instructions,
    )

    monkeypatch.delenv("SEQTOSCORE_SLACK_BOT_TOKEN", raising=False)
    monkeypatch.delenv("SLACK_BOT_TOKEN", raising=False)
    monkeypatch.delenv("SEQTOSCORE_SLACK_TOKEN_FILE", raising=False)
    monkeypatch.delenv("SEQTOSCORE_SLACK_CHANNEL", raising=False)

    cfg_dir = tmp_path / "cfg"
    assert resolve_slack_token(config_dir=cfg_dir) is None
    assert resolve_slack_channel(config_dir=cfg_dir) == DEFAULT_CHANNEL

    cfg_dir.mkdir()
    (cfg_dir / "slack_bot_token").write_text("xoxb-from-file\n", encoding="utf-8")
    (cfg_dir / "slack_channel").write_text("C0123456789\n", encoding="utf-8")
    assert resolve_slack_token(config_dir=cfg_dir) == "xoxb-from-file"
    assert resolve_slack_channel(config_dir=cfg_dir) == "C0123456789"

    monkeypatch.setenv("SEQTOSCORE_SLACK_BOT_TOKEN", "xoxb-from-env")
    assert resolve_slack_token(config_dir=cfg_dir) == "xoxb-from-env"
    assert resolve_slack_token("xoxb-explicit", config_dir=cfg_dir) == "xoxb-explicit"

    msg = slack_setup_instructions("#ngs_sequencing")
    assert "xoxb-" in msg
    assert "#ngs_sequencing" in msg


def test_slack_summary_qc_pdf_and_mocked_upload(tmp_path: Path, monkeypatch):
    """Verify summary formatting, pure-Matplotlib QC PDF creation, and Slack v2 file upload."""
    import base64
    import io
    import json
    import urllib.request

    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    from seqtoscore.slack import build_qc_pdf, build_run_summary_message, post_slack_report

    # Build a tiny realistic experiment workspace with provenance + summary.json + qc_report.html
    ws = tmp_path / "20261217_dfowler_EGFR_SB1_abundance_HSP90i"
    qc_dir = ws / "scores" / "EGFR_SB1__labelseq_abundance__HSP90i" / "qc"
    qc_dir.mkdir(parents=True)
    (ws / "provenance.json").write_text(
        json.dumps({
            "experiment": {
                "id": "20261217_dfowler_EGFR_SB1_abundance_HSP90i",
                "owner": "dfowler",
                "description": "EGFR SB1 HSP90i test run",
            }
        }),
        encoding="utf-8",
    )
    (qc_dir / "summary.json").write_text(
        json.dumps({
            "cell": "EGFR_SB1__labelseq_abundance__HSP90i",
            "library": "EGFR_SB1",
            "assay": "labelseq_abundance",
            "condition": "HSP90i",
            "n_variants_scored": 4200,
            "n_variants_excluded": 310,
            "variant_categories": {"missense": 3800, "synonymous": 200, "3nt deletion": 200},
            "variant_recovery": {"lut_overall_fraction": 0.915},
            "replicate_correlations": {
                "rep1_vs_rep2": {"n": 4000, "pearson_r": 0.88, "spearman_rho": 0.86},
                "rep1_vs_rep3": {"n": 4000, "pearson_r": 0.90, "spearman_rho": 0.88},
            },
            "samples": [
                {"sample_id": "s1", "total_reads": 50_000_000, "mapped_reads": 41_000_000},
            ],
            "standard_curve": {"applied": False},
        }),
        encoding="utf-8",
    )

    # Embed a real 1-panel base64 PNG into qc_report.html
    fig, ax = plt.subplots(figsize=(3, 2))
    ax.plot([0, 1], [0, 1])
    buf = io.BytesIO()
    fig.savefig(buf, format="png", dpi=72)
    plt.close(fig)
    b64 = base64.b64encode(buf.getvalue()).decode("ascii")
    (qc_dir / "qc_report.html").write_text(
        f'<html><body><h2>Replicate Scatter</h2><img src="data:image/png;base64,{b64}"/></body></html>',
        encoding="utf-8",
    )

    # 1. Summary formatting (includes <!channel> by default; can be disabled)
    text, metas = build_run_summary_message([ws], run_label="20261217")
    assert text.startswith("<!channel> ")
    assert "20261217" in text
    assert "dfowler" in text
    assert "4,200" in text
    assert "91.5%" in text
    assert "0.890" in text
    # Local tmp_path does not emit an rsync command unless explicitly requested
    assert "rsync -avhP" not in text

    text_quiet, _ = build_run_summary_message([ws], run_label="20261217", mention_channel=False)
    assert "<!channel>" not in text_quiet

    # Cluster paths recorded in provenance.json automatically include copy-pasteable rsync incantations
    monkeypatch.delenv("SEQTOSCORE_RSYNC_HOST", raising=False)
    monkeypatch.delenv("FOWLERLAB_RSYNC_HOST", raising=False)
    monkeypatch.setattr("seqtoscore.slack.CONFIG_DIRS", (tmp_path / "empty_cfg",))
    cluster_ws = "/net/fowler/vol1/shared/pipeline_outputs/LABELSEQ/20261217_dfowler_EGFR_SB1_abundance_HSP90i"
    (ws / "provenance.json").write_text(
        json.dumps({
            "experiment": {
                "id": "20261217_dfowler_EGFR_SB1_abundance_HSP90i",
                "owner": "dfowler",
                "workspace": cluster_ws,
                "description": "EGFR SB1 HSP90i test run",
            },
        }),
        encoding="utf-8",
    )
    text_cluster, _ = build_run_summary_message([ws], run_label="20261217")
    assert f"rsync -avhP nexus.gs.washington.edu:{cluster_ws} ." in text_cluster
    assert "<netid>@" in text_cluster

    text_no_rsync, _ = build_run_summary_message([ws], run_label="20261217", include_rsync=False)
    assert "rsync -avhP" not in text_no_rsync
    assert f"`{cluster_ws}`" in text_no_rsync

    text_custom_host, _ = build_run_summary_message(
        [ws], run_label="20261217", rsync_host="dfowler@nexus.gs.washington.edu"
    )
    assert f"rsync -avhP dfowler@nexus.gs.washington.edu:{cluster_ws} ." in text_custom_host
    assert "<netid>@" not in text_custom_host

    # 2. Pure-Matplotlib QC PDF creation
    out_pdf = tmp_path / "run_qc.pdf"
    built = build_qc_pdf([ws], out_pdf, run_label="20261217")
    assert built == out_pdf
    assert out_pdf.is_file() and out_pdf.stat().st_size > 1000
    assert out_pdf.read_bytes().startswith(b"%PDF-")

    # 3. Mocked Slack v2 upload + chat.postMessage
    calls: list[str] = []

    class _FakeResp:
        def __init__(self, body: dict | str, status: int = 200):
            self._raw = (json.dumps(body) if isinstance(body, dict) else body).encode("utf-8")
            self.status = status
        def read(self):
            return self._raw
        def __enter__(self):
            return self
        def __exit__(self, *a):
            return False

    def fake_urlopen(req, timeout=30.0):
        url = req.full_url if hasattr(req, "full_url") else str(req)
        calls.append(url)
        if "conversations.list" in url:
            return _FakeResp({"ok": True, "channels": [{"id": "C999999999", "name": "ngs_sequencing"}]})
        if "chat.postMessage" in url:
            return _FakeResp({"ok": True, "ts": "1700000000.000100"})
        if "files.getUploadURLExternal" in url:
            return _FakeResp({"ok": True, "upload_url": "https://files.slack.com/upload/v1/abc", "file_id": "F12345"})
        if "files.slack.com/upload" in url:
            return _FakeResp("OK", status=200)
        if "files.completeUploadExternal" in url:
            return _FakeResp({"ok": True, "files": [{"id": "F12345"}]})
        raise AssertionError(f"Unexpected URL: {url}")

    monkeypatch.setattr(urllib.request, "urlopen", fake_urlopen)

    res = post_slack_report(
        [ws],
        token="xoxb-fake-token",
        channel="#ngs_sequencing",
        run_label="20261217",
        qc_pdf_path=out_pdf,
        dry_run=False,
    )
    assert res["dry_run"] is False
    assert res["channel_id"] == "C999999999"
    assert res["ts"] == "1700000000.000100"
    assert len(res["attachments"]) == 1 and res["attachments"][0]["ok"] is True
    assert any("conversations.list" in u for u in calls)
    assert any("chat.postMessage" in u for u in calls)
    assert any("files.getUploadURLExternal" in u for u in calls)
    assert any("files.completeUploadExternal" in u for u in calls)


def test_bclconvert_demux_subdir_and_custom_pipeline_notes(tmp_path: Path) -> None:
    """import_pooling_sheet auto-descends into <run>/demux/ and parses custom_pipeline_notes."""
    from seqtoscore.sge import find_run_sample_sheet, import_pooling_sheet

    run_dir = tmp_path / "261217_VH00123_45_AACDEFGM5"
    demux_dir = run_dir / "demux"
    demux_dir.mkdir(parents=True)
    (demux_dir / "EGFR_SB1_HSP90i_Flag_1_S1_R1_001.fastq.gz").write_bytes(b"")
    (demux_dir / "EGFR_SB1_HSP90i_Flag_1_S1_R2_001.fastq.gz").write_bytes(b"")
    (demux_dir / "Undetermined_S0_R1_001.fastq.gz").write_bytes(b"")

    ss = demux_dir / "SampleSheet.csv"
    ss.write_text(
        "[Header]\n"
        "FileFormatVersion,2\n"
        "\n"
        "[BCLConvert_Settings]\n"
        "SoftwareVersion,4.4.6\n"
        "\n"
        "[BCLConvert_Data]\n"
        "Sample_ID,Index,Index2,Sample_Project,custom_pipeline_notes\n"
        'EGFR_SB1_HSP90i_Flag_1,CAGGATAA,GAGTCTGT,EGFR_SB1,"pipeline=labelseq; library=EGFR_SB1; assay=labelseq_abundance; condition=HSP90i; channel=Flag; rep=1"\n',
        encoding="utf-8",
    )

    # Passing the parent native run directory resolves demux/SampleSheet.csv + FASTQs
    assert find_run_sample_sheet(run_dir) == ss
    rows = import_pooling_sheet(run_dir)
    assert len(rows) == 1
    assert rows[0]["run_id"] == "261217_VH00123_45_AACDEFGM5"
    assert rows[0]["library"] == "EGFR_SB1"
    assert rows[0]["assay"] == "labelseq_abundance"
    assert rows[0]["condition"] == "HSP90i"
    assert rows[0]["channel"] == "Flag"
    assert rows[0]["replicate"] == "1"
    assert rows[0]["r1"] == "EGFR_SB1_HSP90i_Flag_1_S1_R1_001.fastq.gz"
    assert rows[0]["r2"] == "EGFR_SB1_HSP90i_Flag_1_S1_R2_001.fastq.gz"

    # Passing <run>/demux directly preserves parent run_id
    rows_sub = import_pooling_sheet(demux_dir)
    assert len(rows_sub) == 1
    assert rows_sub[0]["run_id"] == "261217_VH00123_45_AACDEFGM5"


def test_position_offset_min_pos_and_outlier_rep_detection(tmp_path: Path) -> None:
    """Verify internal-deletion min_pos coordinate shifting, outlier-rep detection, and catalog guards."""
    from seqtoscore.config import PipelineConfig, load_config, save_config
    from seqtoscore.identity import canonicalize_variant
    from seqtoscore.provenance import build_catalog
    from seqtoscore.qc import compute_variant_recovery, detect_outlier_replicates

    # Internal-deletion BDD-F8 construct: pre-986 stays unshifted, >=986 shifts by +681
    cv_pre = canonicalize_variant("Q2fs", offset=681, min_pos=986)
    assert cv_pre.variant == "Q2fs" and cv_pre.position == 2
    cv_bdom = canonicalize_variant("P839A", offset=681, min_pos=986)
    assert cv_bdom.variant == "P839A" and cv_bdom.position == 839
    cv_a3 = canonicalize_variant("S1052A", offset=681, min_pos=986)
    assert cv_a3.variant == "S1733A" and cv_a3.hgvs_p == "p.Ser1733Ala" and cv_a3.position == 1733
    cv_di = canonicalize_variant("H1054L|V1055-", offset=681, min_pos=986)
    assert cv_di.variant == "H1735_V1736delinsL" and cv_di.hgvs_p == "p.His1735_Val1736delinsLeu"
    cv_multi = canonicalize_variant("A10V|G1079C", offset=681, min_pos=986)
    assert cv_multi.variant == "A10V|G1760C" and cv_multi.hgvs_p == "p.[Ala10Val;Gly1760Cys]"

    # Config round-trip for exclude_replicates and position_offset_min_pos
    cfg = PipelineConfig(
        position_offsets={"F8_MAVE2": 681},
        position_offset_min_pos={"F8_MAVE2": 986},
        exclude_replicates={"ETV6__labelseq_abundance__No_treatment": [3]},
    )
    cfg_p = tmp_path / "config.yaml"
    save_config(cfg, cfg_p)
    loaded = load_config(cfg_p)
    assert loaded.position_offset_for("F8_MAVE2") == (681, 986)
    assert loaded.excluded_replicates_for(
        "ETV6", "labelseq_abundance", "No_treatment", "ETV6__labelseq_abundance__No_treatment"
    ) == {3}
    assert loaded.excluded_replicates_for("SUFU", "labelseq_abundance", "No_treatment", "SUFU__labelseq_abundance__No_treatment") == set()

    # Outlier replicate detection (matches ETV6 Rep 3 failure pattern)
    rep_corrs = {
        "rep1_vs_rep2": {"pearson_r": 0.747, "spearman_rho": 0.592, "n": 8504},
        "rep1_vs_rep3": {"pearson_r": 0.246, "spearman_rho": 0.253, "n": 6902},
        "rep2_vs_rep3": {"pearson_r": 0.251, "spearman_rho": 0.264, "n": 6902},
    }
    assert detect_outlier_replicates(rep_corrs, [1, 2, 3]) == [3]
    assert detect_outlier_replicates({"rep1_vs_rep2": {"pearson_r": 0.20, "n": 500}}, [1, 2]) == []

    # Tiled theoretical missense uses assayed span when min_pos > 15
    tile_df = pd.DataFrame(
        [
            {"variant": f"A{p}V", "variant_category": "missense", "position": p}
            for p in range(1052, 1072)
        ]
    )
    rec = compute_variant_recovery(tile_df, None)
    assert rec["theoretical_missense"]["protein_length"] == 20
    assert rec["theoretical_missense"]["length_source"] == "inferred_tile_span"

    # build_catalog skips ASSEMBLED_DATASETS/ and non-seqtoscore provenance.json
    out_root = tmp_path / "pipeline_outputs"
    (out_root / "LABELSEQ" / "20261218_dfowler_ETV6").mkdir(parents=True)
    (out_root / "LABELSEQ" / "20261218_dfowler_ETV6" / "provenance.json").write_text(
        json.dumps({
            "software": {"name": "seqtoscore", "version": "0.2.0"},
            "experiment": {"id": "20261218_dfowler_ETV6", "owner": "dfowler", "date": "20261218", "assay_class": "LABELSEQ", "status": "active"},
            "inputs": {},
            "cells": [{"cell": "ETV6__labelseq_abundance__No_treatment", "library": "ETV6", "assay": "labelseq_abundance", "condition": "No_treatment", "n_reps": 2, "n_variants_scored": 8504}],
        }),
        encoding="utf-8",
    )
    (out_root / "ASSEMBLED_DATASETS" / "ETV6").mkdir(parents=True)
    (out_root / "ASSEMBLED_DATASETS" / "ETV6" / "provenance.json").write_text(
        json.dumps({"software": {"name": "dms_basic_analysis"}, "experiment": {"id": "FAKE"}, "cells": [{"cell": "X"}]}),
        encoding="utf-8",
    )
    cat = build_catalog(out_root)
    assert cat["n_cells"] == 1
    cat_df = pd.read_csv(out_root / "experiments.tsv", sep="\t")
    assert "cell_name" in cat_df.columns
    assert cat_df.iloc[0]["cell_name"] == "ETV6__labelseq_abundance__No_treatment"


def test_import_pooling_sheet_split_template_bclconvert_and_footer_skip(tmp_path: Path):
    """Verify raw template_bclconvert CSVs, bclconvert v2 SampleSheet.csv, and legacy pipeline_notes parity."""
    from seqtoscore.sge import _sheet_has_pipeline_notes, find_run_sample_sheet, import_pooling_sheet

    # 1. Raw template_bclconvert Google Sheet CSV export with split columns, PhiX, & footer guide rows
    raw_gsheet = tmp_path / "gsheet_20261222_P4_50.csv"
    raw_gsheet.write_text(
        "Run Calculator,,,Total Reads,400\n"
        "Sample_ID,Index,Index2,Sample_Project,Assay,Library,Condition,Channel_Bin,Rep,Extra_Notes\n"
        # labelseq_abundance with blank Library -> falls back to Sample_Project
        "EGFR_SB1_HSP90i_Flag_1,AAAAAAAA,TTTTTTTT,EGFR_SB1,labelseq_abundance,,HSP90i,Flag,1,\n"
        # sortseq with Channel_Bin=Q1 + explicit Library
        "F8_MAVE2_antiA2_Q1_1,CCCCCCCC,GGGGGGGG,F8,sortseq,F8_MAVE2,anti-A2,Q1,1,\n"
        # growth with Channel_Bin=TP4 + repeat_of in Extra_Notes
        "GRIN2A_Blocker_TP4_2,ACACACAC,GTGTGTGT,GRIN2A,growth,GRIN2A_lib,BlockerA,TP4,2,repeat_of=20261118\n"
        # barcode_qc with blank Condition/Channel_Bin/Rep and Extra_Notes
        "ETV6_Act_prePB,TATATATA,CGCGCGCG,ETV6_Act,barcode_qc,ETV6_Act,,,,stage=pre_pacbio_qc\n"
        # reseq_of in Extra_Notes + pooled library + -> ;
        "RET_SB1_DMSO_Halo_1_reseq_20261125,AGTCAGTC,TGACTGAC,RET,labelseq_abundance,RET_SB1+RET_SB2,DMSO,HT,1,reseq_of=20261125\n"
        # PhiX row + blank spacer + bottom wet-lab guide rows (no indexes)
        "PhiX,,,Controls,,,,,,\n"
        ",,,,,,,,,\n"
        "COLUMN GUIDE - DO NOT EDIT BELOW THIS LINE,,,,,,,,,\n"
        '"Assay: choose from dropdown (labelseq_abundance, sortseq, growth, barcode_qc)",,,,,,,,,\n'
        "GuideRow,i7_notes,i5_notes,Notes,,,,,,\n"
        "Extra_Notes: optional key=value overrides like reseq_of=YYYYMMDD,,,,,,,,,\n",
        encoding="utf-8",
    )
    assert _sheet_has_pipeline_notes(raw_gsheet) is True

    rows_raw = import_pooling_sheet(raw_gsheet, run_id="20261222_P4")
    assert len(rows_raw) == 5, f"Expected 5 sample rows (no PhiX/footer leaks), got {len(rows_raw)}: {rows_raw}"

    # Row 0: blank Library fell back to Sample_Project
    assert rows_raw[0]["library"] == "EGFR_SB1"
    assert rows_raw[0]["assay"] == "labelseq_abundance"
    assert rows_raw[0]["condition"] == "HSP90i"
    assert rows_raw[0]["channel"] == "Flag"
    assert rows_raw[0]["replicate"] == "1"
    assert rows_raw[0]["merge_mode"] == "sum"

    # Row 1: sortseq Q1
    assert rows_raw[1]["library"] == "F8_MAVE2"
    assert rows_raw[1]["assay"] == "sortseq"
    assert rows_raw[1]["condition"] == "anti-A2"
    assert rows_raw[1]["channel"] == "Q1"
    assert rows_raw[1]["replicate"] == "1"

    # Row 2: growth TP4 + repeat_of -> separate_rep
    assert rows_raw[2]["library"] == "GRIN2A_lib"
    assert rows_raw[2]["assay"] == "growth"
    assert rows_raw[2]["condition"] == "BlockerA"
    assert rows_raw[2]["channel"] == "TP4"
    assert rows_raw[2]["replicate"] == "2"
    assert rows_raw[2]["merge_mode"] == "separate_rep"

    # Row 3: barcode_qc
    assert rows_raw[3]["library"] == "ETV6_Act"
    assert rows_raw[3]["assay"] == "barcode_qc"

    # Row 4: reseq_of + pooled library + -> ;
    assert rows_raw[4]["library"] == "RET_SB1;RET_SB2"
    assert rows_raw[4]["condition"] == "DMSO"
    assert rows_raw[4]["channel"] == "HT"
    assert rows_raw[4]["merge_mode"] == "sum"

    # project_filter also searches split column values & Extra_Notes
    assert len(import_pooling_sheet(raw_gsheet, run_id="20261222_P4", project_filter="pre_pacbio_qc")) == 1
    assert len(import_pooling_sheet(raw_gsheet, run_id="20261222_P4", project_filter="BlockerA")) == 1

    # 2. bclconvert-rendered v2 SampleSheet.csv carrying both custom_* and custom_pipeline_notes + trailing section
    demux_dir = tmp_path / "run_v2" / "demux"
    demux_dir.mkdir(parents=True)
    v2_sheet = demux_dir / "SampleSheet.csv"
    v2_sheet.write_text(
        "[Header]\nFileFormatVersion,2\n\n"
        "[BCLConvert_Data]\n"
        "Sample_ID,Index,Index2,Sample_Project,custom_assay,custom_library,custom_condition,custom_channel_bin,custom_rep,custom_extra_notes,custom_pipeline_notes\n"
        "EGFR_SB1_HSP90i_Flag_1,AAAAAAAA,TTTTTTTT,EGFR_SB1,labelseq_abundance,,HSP90i,Flag,1,,pipeline=labelseq; library=EGFR_SB1; assay=labelseq_abundance; condition=HSP90i; channel=Flag; rep=1\n"
        "F8_MAVE2_antiA2_Q1_1,CCCCCCCC,GGGGGGGG,F8,sortseq,F8_MAVE2,anti-A2,Q1,1,,pipeline=sortseq; library=F8_MAVE2; assay=sortseq; condition=anti-A2; bin=Q1; rep=1\n"
        "GRIN2A_Blocker_TP4_2,ACACACAC,GTGTGTGT,GRIN2A,growth,GRIN2A_lib,BlockerA,TP4,2,repeat_of=20261118,pipeline=growth; library=GRIN2A_lib; assay=growth; condition=BlockerA; channel=TP4; rep=2; repeat_of=20261118\n"
        "ETV6_Act_prePB,TATATATA,CGCGCGCG,ETV6_Act,barcode_qc,ETV6_Act,,,,stage=pre_pacbio_qc,pipeline=barcode_qc; library=ETV6_Act; assay=barcode_qc; stage=pre_pacbio_qc\n"
        "RET_SB1_DMSO_Halo_1_reseq_20261125,AGTCAGTC,TGACTGAC,RET,labelseq_abundance,RET_SB1+RET_SB2,DMSO,HT,1,reseq_of=20261125,pipeline=labelseq; library=RET_SB1+RET_SB2; assay=labelseq_abundance; condition=DMSO; channel=HT; rep=1; reseq_of=20261125\n"
        "\n[Cloud_Data]\n"
        "NotASample,AAAA,TTTT,Ignored,,,,,,,\n",
        encoding="utf-8",
    )
    assert find_run_sample_sheet(tmp_path / "run_v2") == v2_sheet
    rows_v2 = import_pooling_sheet(v2_sheet, run_id="20261222_P4")
    assert rows_v2 == rows_raw

    # 3. Backwards compatibility: legacy single-column pipeline_notes (including timepoint= fallback)
    legacy_sheet = tmp_path / "legacy.csv"
    legacy_sheet.write_text(
        "Sample_ID,index,index2,pipeline_notes\n"
        "GRIN2A_T4_1,AAAA,TTTT,pipeline=growth; library=GRIN2A_lib; assay=growth; condition=BlockerA; timepoint=TP4; rep=1\n",
        encoding="utf-8",
    )
    rows_leg = import_pooling_sheet(legacy_sheet, run_id="20261222_leg")
    assert len(rows_leg) == 1
    assert rows_leg[0]["library"] == "GRIN2A_lib"
    assert rows_leg[0]["assay"] == "growth"
    assert rows_leg[0]["channel"] == "TP4"
    assert rows_leg[0]["condition"] == "BlockerA"


def test_missense_coverage_series_handles_non_1_based_tiles(tmp_path: Path):
    """Ensure Theoretical Missense Coverage plots across assayed tile coordinates (e.g. EGFR_SB2 345..670), not 1..L."""
    from seqtoscore.qc import _missense_coverage_series, compute_variant_recovery

    # 1. Non-1-based tile (positions 345..364, 2 missense per position) with inferred_tile_span
    tile_rows = []
    for p in range(345, 365):
        tile_rows.append({"variant": f"A{p}V", "variant_category": "missense", "position": p})
        tile_rows.append({"variant": f"A{p}G", "variant_category": "missense", "position": p})
    tile_df = pd.DataFrame(tile_rows)
    rec = compute_variant_recovery(tile_df, None)
    theo = rec["theoretical_missense"]
    assert theo["length_source"] == "inferred_tile_span"
    assert theo["assayed_min_pos"] == 345 and theo["assayed_max_pos"] == 364

    xs, cov, start_pos, end_pos = _missense_coverage_series(tile_df, theo)
    assert (start_pos, end_pos) == (345, 364)
    assert len(xs) == 20 and int(xs[0]) == 345 and int(xs[-1]) == 364
    assert np.allclose(cov, 2.0 / 19.0)

    # 2. Non-1-based tile when protein_length is explicitly configured to tile length (20)
    rec_cfg = compute_variant_recovery(tile_df, None, protein_length=20)
    theo_cfg = rec_cfg["theoretical_missense"]
    assert theo_cfg["assayed_min_pos"] == 345 and theo_cfg["assayed_max_pos"] == 364
    xs2, cov2, s2, e2 = _missense_coverage_series(tile_df, theo_cfg)
    assert (s2, e2) == (345, 364)
    assert np.allclose(cov2, 2.0 / 19.0)

    # 3. Standard 1-based library (positions 1..20) still plots 1..20
    nterm_df = pd.DataFrame(
        [{"variant": f"A{p}V", "variant_category": "missense", "position": p} for p in range(1, 21)]
    )
    rec_n = compute_variant_recovery(nterm_df, None)
    xs3, cov3, s3, e3 = _missense_coverage_series(nterm_df, rec_n["theoretical_missense"])
    assert (s3, e3) == (1, 20)
    assert np.allclose(cov3, 1.0 / 19.0)


def test_exclude_replicate_reasons_config_and_qc_report_banner(tmp_path: Path):
    """Verify exclude_replicate_reasons round-trip and prominent excluded-rep banner in qc_report.html."""
    from seqtoscore.config import PipelineConfig, load_config, save_config
    from seqtoscore.qc import generate_cell_qc

    cfg = PipelineConfig(
        exclude_replicates={"EGFR_SB2__labelseq_abundance__HSP90i": [3]},
        exclude_replicate_reasons={
            "EGFR_SB2__labelseq_abundance__HSP90i:rep3": "Outlier rep (r=0.23 vs rep1-rep2 r=0.53; right-shifted Flag_3 depth)"
        },
    )
    cfg_p = tmp_path / "config.yaml"
    save_config(cfg, cfg_p)
    loaded = load_config(cfg_p)
    reason = loaded.excluded_replicate_reason_for(
        "EGFR_SB2", "labelseq_abundance", "HSP90i", "EGFR_SB2__labelseq_abundance__HSP90i", rep=3
    )
    assert "Outlier rep" in reason

    qc_dir = tmp_path / "qc"
    vdf = pd.DataFrame([
        {"variant": "A346V", "variant_category": "missense", "position": 346, "score_1": 0.9, "score_2": 0.95, "score_mean": 0.925, "total_barcodes": 10, "mean_quant_barcodes": 8.0},
        {"variant": "A346=", "variant_category": "synonymous", "position": 346, "score_1": 1.0, "score_2": 1.02, "score_mean": 1.01, "total_barcodes": 12, "mean_quant_barcodes": 10.0},
    ])
    bdf = pd.DataFrame([{"barcode": "A" * 16, "variant": "A346V", "count_Flag_1": 50, "count_HT_1": 50}])
    generate_cell_qc(
        qc_dir,
        cell_name="EGFR_SB2__labelseq_abundance__HSP90i",
        library="EGFR_SB2",
        variant_df=vdf,
        excluded_df=pd.DataFrame(),
        barcode_df=bdf,
        sample_qcs=[],
        rep_ids=[1, 2],
        channels=["Flag", "HT"],
        cell_summary={
            "library": "EGFR_SB2",
            "assay": "labelseq_abundance",
            "condition": "HSP90i",
            "rep_ids": [1, 2],
            "excluded_replicates": [3],
            "excluded_replicate_reasons": {"3": reason},
        },
        skip_plots=True,
    )
    # skip_plots returns before HTML; call with skip_plots=False to verify HTML banner
    generate_cell_qc(
        qc_dir,
        cell_name="EGFR_SB2__labelseq_abundance__HSP90i",
        library="EGFR_SB2",
        variant_df=vdf,
        excluded_df=pd.DataFrame(),
        barcode_df=bdf,
        sample_qcs=[],
        rep_ids=[1, 2],
        channels=["Flag", "HT"],
        cell_summary={
            "library": "EGFR_SB2",
            "assay": "labelseq_abundance",
            "condition": "HSP90i",
            "rep_ids": [1, 2],
            "excluded_replicates": [3],
            "excluded_replicate_reasons": {"3": reason},
        },
        skip_plots=False,
    )
    html_txt = (qc_dir / "qc_report.html").read_text(encoding="utf-8")
    assert "Replicate(s) Excluded From Scoring:" in html_txt
    assert "Rep 3:" in html_txt
    assert "Outlier rep" in html_txt
    assert "(excl: 3)" in html_txt













