"""Comprehensive unit and end-to-end synthetic tests for labelseq-lite."""

from __future__ import annotations

import json
import random
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
from isal import igzip

from labelseq_lite.config import (
    CalibrationConfig,
    ExtractConfig,
    FilterConfig,
    PipelineConfig,
    SampleEntry,
    load_manifest,
    save_config,
)
from labelseq_lite.count import count_sample
from labelseq_lite.extract import ExtractionStats, extract_barcodes_chunk, rescue_1mm
from labelseq_lite.identity import canonicalize_variant
from labelseq_lite.maps import load_registry, revcomp
from labelseq_lite.pipeline import run_pipeline
from labelseq_lite.probe import probe_fastq
from labelseq_lite.scoring.calibration import apply_gain_correction
from labelseq_lite.sge import import_pooling_sheet, write_sge_scripts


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
        ("Y37*|K38-", 0, "Y37*", "p.Tyr37Ter", "nonsense"),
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

    # Separate standards.csv: assigned slope m = 2.0 relative to WT (so std_score = wt_score / 2.0)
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
    assert a10["wt_score_mean"] == pytest.approx(0.50, abs=0.05)

    # Check G12V outlier barcode was removed (true score ~0.25, NOT inflated by 25x outlier!)
    g12v = vdf[vdf["variant"] == "G12V"].iloc[0]
    assert g12v["wt_score_mean"] == pytest.approx(0.25, abs=0.05)
    assert g12v["wt_score_ci_low"] < g12v["wt_score_mean"] < g12v["wt_score_ci_high"]

    # Check dual score tracks: std_score should be ~wt_score / 2.0 (since standards had slope=2.0)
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
            "wt_score_1": r1,
            "wt_score_2": r2,
            "wt_score_3": r3,
        }
    )
    cfg = CalibrationConfig(gain_correction_enabled="auto", gain_min_variants=500)
    corr_df, log, maps = apply_gain_correction(df, [1, 2, 3], cfg)

    assert maps[1] is None
    assert maps[2] is not None
    assert maps[3] is None
    # Corrected rep 2 should now closely match true_log (RMSE dramatically reduced)
    rmse_before = float(np.sqrt(np.mean((np.log10(r2) - true_log) ** 2)))
    rmse_after = float(np.sqrt(np.mean((np.log10(corr_df["wt_score_2"]) - true_log) ** 2)))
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
