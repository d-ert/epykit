"""Tests for long-read QC, paired/covariate regional_gls, phased ASM, and 5mC+5hmC workflows."""

from __future__ import annotations

import gzip
from pathlib import Path

import numpy as np
import polars as pl
import pytest

import epykit as ep
from epykit._regional_gls_design import _fit_paired_masked, _fit_subspace
from epykit._regional_gls_native import _fit as _fit_unpaired


def _bm_row(
    chrom: str,
    start: int,
    mod_code: str,
    strand: str,
    cov: int,
    nmod: int,
    ncan: int,
    nother: int = 0,
    ndel: int = 0,
    nfail: int = 0,
    ndiff: int = 0,
    nnocall: int = 0,
    *,
    mixed: bool = False,
) -> str:
    pct = (100.0 * nmod / cov) if cov > 0 else 0.0
    head = "\t".join(
        [chrom, str(start), str(start + 1), mod_code, str(cov), strand, str(start), str(start + 1), "255,0,0"]
    )
    tail = [
        str(cov),
        f"{pct:.2f}",
        str(nmod),
        str(ncan),
        str(nother),
        str(ndel),
        str(nfail),
        str(ndiff),
        str(nnocall),
    ]
    sep = " " if mixed else "\t"
    return f"{head}\t{sep.join(tail)}\n"


def _write_store_sample(
    store_dir: Path,
    sample_id: str,
    chrom: str,
    pos: np.ndarray,
    meth: np.ndarray,
    cov: np.ndarray,
) -> None:
    part_dir = store_dir / f"sample={sample_id}" / f"chrom={chrom}"
    part_dir.mkdir(parents=True, exist_ok=True)
    n = len(pos)
    df = pl.DataFrame(
        {
            "chrom": pl.repeat(chrom, n, dtype=pl.Utf8, eager=True),
            "pos": pl.Series("pos", pos, dtype=pl.Int32),
            "strand": pl.repeat("*", n, dtype=pl.Utf8, eager=True),
            "context": pl.repeat("CpG", n, dtype=pl.Utf8, eager=True),
            "N_meth": pl.Series("N_meth", meth, dtype=pl.Int32),
            "N_unmeth": pl.Series("N_unmeth", cov - meth, dtype=pl.Int32),
            "coverage": pl.Series("coverage", cov, dtype=pl.Int32),
            "sample": pl.repeat(sample_id, n, dtype=pl.Utf8, eager=True),
        }
    )
    df.write_parquet(str(part_dir / "part-0.parquet"))


# ---------------------------------------------------------------------------
# 1. Long-read QC metrics from bedMethyl cols 10-18
# ---------------------------------------------------------------------------


def test_longread_qc_metrics_single_multifile_and_multimod(tmp_path: Path) -> None:
    p1 = tmp_path / "s1.p1.bedmethyl.gz"
    p2 = tmp_path / "s1.p2.bedmethyl.gz"
    with gzip.open(p1, "wt", encoding="utf-8") as fh:
        # m row: valid=20, mod=14, can=4, other=2, del=1, fail=5, diff=2, nocall=1
        fh.write(_bm_row("chr1", 100, "m", ".", 20, 14, 4, 2, ndel=1, nfail=5, ndiff=2, nnocall=1))
        fh.write(_bm_row("chr1", 100, "h", ".", 20, 2, 4, 14, ndel=1, nfail=5, ndiff=2, nnocall=1))
    with gzip.open(p2, "wt", encoding="utf-8") as fh:
        # Mixed tab+space part 2: valid=10, mod=6, can=3, other=1, del=0, fail=5, diff=0, nocall=1
        fh.write(_bm_row("chr1", 100, "m", ".", 10, 6, 3, 1, ndel=0, nfail=5, ndiff=0, nnocall=1, mixed=True))
        fh.write(_bm_row("chr1", 100, "h", ".", 10, 1, 3, 6, ndel=0, nfail=5, ndiff=0, nnocall=1, mixed=True))

    sheet = tmp_path / "sheet.csv"
    sheet.write_text(f"sample_id,group,path\ns1,case,{p1};{p2}\n", encoding="utf-8")

    # Single mod_code='m': totals across p1 + p2 -> valid=30, fail=10, other=3, diff=2, del=1, nocall=2
    md_m = ep.read_bedmethyl(str(sheet), groups=["case"], store_dir=str(tmp_path / "st_m"), mod_code="m")
    lr_df = md_m.uns["longread_qc"]
    assert lr_df.height == 1
    assert lr_df["n_valid_cov"][0] == 30
    assert lr_df["n_fail"][0] == 10
    assert lr_df["n_other_mod"][0] == 3
    assert lr_df["mod_fail_rate"][0] == pytest.approx(10.0 / 40.0)
    assert lr_df["other_mod_rate"][0] == pytest.approx(3.0 / 30.0)
    assert lr_df["mismatch_rate"][0] == pytest.approx(2.0 / 33.0)
    assert lr_df["deletion_rate"][0] == pytest.approx(1.0 / 33.0)
    assert lr_df["nocall_rate"][0] == pytest.approx(2.0 / 32.0)

    # tl.qc attaches rates onto md.obs cleanly (and is idempotent)
    ep.tl.qc(md_m)
    ep.tl.qc(md_m)
    assert "mod_fail_rate" in md_m.obs.columns
    assert md_m.obs["mod_fail_rate"][0] == pytest.approx(0.25)

    # Multi-mod 'm+h' must NOT double-count Nfail / Nvalid_cov across m and h rows
    md_mh = ep.read_bedmethyl(str(sheet), groups=["case"], store_dir=str(tmp_path / "st_mh"), mod_code="m+h")
    assert md_mh.uns["longread_qc"]["n_valid_cov"][0] == 30
    assert md_mh.uns["longread_qc"]["n_fail"][0] == 10


# ---------------------------------------------------------------------------
# 2. Paired & Covariate regional_gls numerical parity, power, and null control
# ---------------------------------------------------------------------------


def test_subspace_reml_matches_unpaired_and_masked_paired() -> None:
    rng = np.random.default_rng(123)
    k, s = 25, 6
    pos = np.cumsum(rng.integers(20, 80, size=k)).astype(np.float64)
    g = np.array([0.0, 0.0, 0.0, 1.0, 1.0, 1.0])
    cov = rng.integers(15, 40, size=(k, s)).astype(np.float64)
    true_p = np.clip(0.5 + 0.25 * g[None, :] + rng.normal(0, 0.05, size=(k, s)), 0.02, 0.98)
    meth = rng.binomial(cov.astype(int), true_p).astype(np.float64)
    y = np.arcsin(2.0 * (meth + 0.05) / (cov + 0.1) - 1.0).T  # (S, K)
    h = np.sqrt(np.median(cov, axis=1))
    yc = (y - y.mean(axis=0, keepdims=True)) * h

    # Unpaired _fit vs orthonormal subspace _fit_subspace (Z = intercept) must agree exactly
    l_u, c_u, e_u, se_u, _ = _fit_unpaired(pos, yc, h, g)
    z = np.ones((s, 1))
    q_full, _ = np.linalg.qr(z, mode="complete")
    u_basis = q_full[:, 1:]
    y_eff = (u_basis.T @ y) * h
    x_eff = u_basis.T @ g
    l_s, c_s, e_s, se_s, _ = _fit_subspace(pos, y_eff, h, x_eff)
    assert l_s == pytest.approx(l_u, rel=1e-4, abs=1e-4)
    assert c_s == pytest.approx(c_u, rel=1e-4, abs=1e-4)
    assert e_s == pytest.approx(e_u, rel=1e-5, abs=1e-5)
    assert se_s == pytest.approx(se_u, rel=1e-5, abs=1e-5)

    # Complete-support paired: _fit_subspace vs _fit_paired_masked must agree closely
    d_cnt = 5
    y_pair = rng.normal(0.5, 0.3, size=(d_cnt, k)) * h
    w = np.ones(d_cnt, dtype=np.float64)
    mask = np.ones((d_cnt, k), dtype=np.bool_)
    _l1, c1, e1, se1, _ = _fit_subspace(pos, y_pair, h, w)
    _l2, c2, e2, se2, _ = _fit_paired_masked(pos, y_pair, h, w, mask)
    assert e2 == pytest.approx(e1, rel=1e-3, abs=1e-3)
    assert se2 == pytest.approx(se1, rel=1e-2, abs=1e-2)
    assert abs(c2 - c1) < 0.03


def test_paired_regional_gls_beats_unpaired_under_donor_effects_and_controls_null(
    tmp_path: Path,
) -> None:
    rng = np.random.default_rng(7)
    n_cpgs = 500
    pos = np.cumsum(rng.integers(30, 70, size=n_cpgs)).astype(np.int32)
    n_pairs = 5  # 10 samples total -> 2^5 = 32 sign-flip assignments
    store_dir = tmp_path / "paired_store"

    # Large donor baseline offsets (+-0.30) obscure a +0.25 within-donor treatment shift
    donor_offsets = np.array([-0.30, -0.15, 0.0, 0.15, 0.30])
    dmr_windows = [(60, 85), (220, 245), (380, 405)]

    obs_rows = []
    for d in range(n_pairs):
        base = np.clip(0.50 + donor_offsets[d] + rng.normal(0, 0.04, size=n_cpgs), 0.05, 0.95)
        for trt, grp in ((0, "ctrl"), (1, "case")):
            sid = f"D{d}_{grp}"
            prob = base.copy()
            if trt == 1:
                for lo, hi in dmr_windows:
                    prob[lo:hi] = np.clip(prob[lo:hi] + 0.28, 0.02, 0.98)
            cov = rng.integers(25, 40, size=n_cpgs, dtype=np.int32)
            # Introduce realistic partial missingness in 1 donor on a few CpGs
            if d == 0 and trt == 1:
                cov[65:68] = 0
            meth = np.where(cov > 0, rng.binomial(cov, prob), 0).astype(np.int32)
            _write_store_sample(store_dir, sid, "chr1", pos, meth, cov)
            obs_rows.append({"sample_id": sid, "group": grp, "treatment": trt, "donor": f"D{d}"})

    md = ep.MethylData(obs=pl.DataFrame(obs_rows), store=str(store_dir), assembly="hg38")
    ep.tl.dmr(
        md,
        method="regional_gls",
        empirical_strata="donor",
        n_perm=32,
        min_cpgs=5,
        min_abs_meth_diff=0.15,
        tsv=False,
    )
    dmr_paired = md.uns["dmr"]
    assert md.uns["dmr_params"]["design_mode"] == "paired"
    assert dmr_paired.height >= 3
    # Every planted DMR must be recovered
    for lo, hi in dmr_windows:
        s0, e0 = int(pos[lo]), int(pos[hi - 1])
        ov = dmr_paired.filter((pl.col("end") >= s0) & (pl.col("start") <= e0))
        assert ov.height >= 1

    # Compare against unpaired regional_gls on the exact same noisy-donor data:
    # paired should have strictly smaller median SE across the planted DMRs
    md_unp = ep.MethylData(obs=pl.DataFrame(obs_rows), store=str(store_dir), assembly="hg38")
    ep.tl.dmr(
        md_unp,
        method="regional_gls",
        n_perm=30,
        min_cpgs=5,
        min_abs_meth_diff=0.15,
        min_mean_qvalue=None,
        tsv=False,
    )
    dmr_unp = md_unp.uns["dmr"]
    assert float(dmr_paired["standard_error"].median()) < float(dmr_unp["standard_error"].median())

    # Paired null check (no planted DMRs, same large donor offsets) -> 0 false positives
    null_store = tmp_path / "paired_null"
    for d in range(n_pairs):
        base = np.clip(0.50 + donor_offsets[d] + rng.normal(0, 0.04, size=n_cpgs), 0.05, 0.95)
        for _trt, grp in ((0, "ctrl"), (1, "case")):
            sid = f"D{d}_{grp}"
            cov = rng.integers(25, 40, size=n_cpgs, dtype=np.int32)
            meth = rng.binomial(cov, base).astype(np.int32)
            _write_store_sample(null_store, sid, "chr1", pos, meth, cov)
    md_null = ep.MethylData(obs=pl.DataFrame(obs_rows), store=str(null_store), assembly="hg38")
    ep.tl.dmr(
        md_null,
        method="regional_gls",
        empirical_strata="donor",
        n_perm=32,
        min_cpgs=5,
        min_abs_meth_diff=0.15,
        tsv=False,
    )
    assert md_null.uns["dmr"].height == 0


def test_covariate_regional_gls_removes_batch_confounder(tmp_path: Path) -> None:
    rng = np.random.default_rng(19)
    n_cpgs = 500
    pos = np.cumsum(rng.integers(30, 70, size=n_cpgs)).astype(np.int32)
    store_dir = tmp_path / "cov_store"

    # 8 samples with imbalanced batch (batch B is 3/4 cases and 1/4 controls)
    # Plant: 2 true treatment DMRs AND 2 pure batch-confounded regions
    sample_specs = [
        ("C1", "ctrl", 0, "A"),
        ("C2", "ctrl", 0, "A"),
        ("C3", "ctrl", 0, "A"),
        ("C4", "ctrl", 0, "B"),
        ("T1", "case", 1, "A"),
        ("T2", "case", 1, "B"),
        ("T3", "case", 1, "B"),
        ("T4", "case", 1, "B"),
    ]
    trt_dmrs = [(50, 75), (200, 225)]
    batch_dmrs = [(320, 345), (420, 445)]

    obs_rows = []
    for sid, grp, trt, batch in sample_specs:
        prob = np.full(n_cpgs, 0.40) + rng.normal(0, 0.03, size=n_cpgs)
        if trt == 1:
            for lo, hi in trt_dmrs:
                prob[lo:hi] += 0.35
        if batch == "B":
            for lo, hi in batch_dmrs:
                prob[lo:hi] += 0.40
        prob = np.clip(prob, 0.02, 0.98)
        cov = rng.integers(30, 45, size=n_cpgs, dtype=np.int32)
        meth = rng.binomial(cov, prob).astype(np.int32)
        _write_store_sample(store_dir, sid, "chr1", pos, meth, cov)
        obs_rows.append({"sample_id": sid, "group": grp, "treatment": trt, "batch": batch})

    md = ep.MethylData(obs=pl.DataFrame(obs_rows), store=str(store_dir), assembly="hg38")
    ep.tl.dmr(
        md,
        method="regional_gls",
        covariates=["batch"],
        n_perm=25,
        min_cpgs=5,
        min_abs_meth_diff=0.15,
        tsv=False,
    )
    dmr_cov = md.uns["dmr"]
    assert md.uns["dmr_params"]["design_mode"] == "covariate"
    # Both true treatment DMRs recovered
    for lo, hi in trt_dmrs:
        s0, e0 = int(pos[lo]), int(pos[hi - 1])
        assert dmr_cov.filter((pl.col("end") >= s0) & (pl.col("start") <= e0)).height >= 1
    # Neither pure batch-confounded region should be called as a treatment DMR
    for lo, hi in batch_dmrs:
        s0, e0 = int(pos[lo]), int(pos[hi - 1])
        assert dmr_cov.filter((pl.col("end") >= s0) & (pl.col("start") <= e0)).height == 0


# ---------------------------------------------------------------------------
# 3. Haplotype-resolved phased readers & tl.asm (oriented=False & True)
# ---------------------------------------------------------------------------


def test_phased_bedmethyl_and_asm_unoriented_and_oriented(tmp_path: Path) -> None:
    rng = np.random.default_rng(42)
    n_cpgs = 300
    pos = np.cumsum(rng.integers(30, 60, size=n_cpgs)).astype(np.int32)
    imprint_lo, imprint_hi = 100, 125

    # 3 donors with arbitrary read-backed phase block signs (+1, -1, +1) at the imprinted locus
    wide_lines = ["sample_id,hap1_path,hap2_path\n"]
    oriented_lines = ["sample_id,donor,haplotype,path\n"]
    for d, sign in enumerate((1, -1, 1)):
        p_h1 = tmp_path / f"D{d}.hap1.bedmethyl.gz"
        p_h2 = tmp_path / f"D{d}.hap2.bedmethyl.gz"
        p_h1_o = tmp_path / f"D{d}_o.hap1.bedmethyl.gz"
        p_h2_o = tmp_path / f"D{d}_o.hap2.bedmethyl.gz"

        b_base = np.clip(rng.normal(0.50, 0.04, size=n_cpgs), 0.05, 0.95)
        b1 = b_base.copy()
        b2 = b_base.copy()
        b1_o = b_base.copy()
        b2_o = b_base.copy()
        if sign > 0:
            b1[imprint_lo:imprint_hi] = 0.90
            b2[imprint_lo:imprint_hi] = 0.10
        else:
            b1[imprint_lo:imprint_hi] = 0.10
            b2[imprint_lo:imprint_hi] = 0.90
        # Oriented (trio-phased): always hap1=0.90, hap2=0.10
        b1_o[imprint_lo:imprint_hi] = 0.90
        b2_o[imprint_lo:imprint_hi] = 0.10

        for path_out, probs in ((p_h1, b1), (p_h2, b2), (p_h1_o, b1_o), (p_h2_o, b2_o)):
            cov = rng.integers(18, 28, size=n_cpgs)
            nmod = rng.binomial(cov, probs)
            with gzip.open(path_out, "wt", encoding="utf-8") as fh:
                for i in range(n_cpgs):
                    c = int(cov[i])
                    m = int(nmod[i])
                    fh.write(_bm_row("chr11", int(pos[i]), "m", ".", c, m, c - m))

        wide_lines.append(f"D{d},{p_h1},{p_h2}\n")
        oriented_lines.append(f"D{d}_mat,D{d},mat,{p_h1_o}\n")
        oriented_lines.append(f"D{d}_pat,D{d},pat,{p_h2_o}\n")

    wide_sheet = tmp_path / "phased_wide.csv"
    wide_sheet.write_text("".join(wide_lines), encoding="utf-8")
    md_phased = ep.read_phased_bedmethyl(str(wide_sheet), store_dir=str(tmp_path / "phased_store"))
    assert md_phased.uns["phased"] is True
    assert md_phased.n_samples == 6

    # Unoriented ASM recovers the imprinted locus across all 3/3 donors despite opposite signs!
    asm = ep.tl.asm(md_phased, oriented=False, min_coverage=5, min_cpgs=5, min_abs_diff=0.25)
    assert asm.height >= 1
    top = asm.row(0, named=True)
    assert top["n_donors_asm"] == 3
    assert top["mean_abs_diff"] > 0.65
    assert top["start"] <= int(pos[imprint_hi - 1]) and top["end"] >= int(pos[imprint_lo])

    # Oriented ASM (long samplesheet with mat/pat) uses paired regional_gls
    long_sheet = tmp_path / "phased_long.csv"
    long_sheet.write_text("".join(oriented_lines), encoding="utf-8")
    md_ori = ep.read_phased_bedmethyl(str(long_sheet), store_dir=str(tmp_path / "ori_store"))
    asm_ori = ep.tl.asm(md_ori, oriented=True, min_cpgs=5, min_abs_diff=0.25, n_perm=8)
    assert md_ori.uns["asm_params"]["oriented"] is True
    assert asm_ori.height >= 1
    assert asm_ori.filter(
        (pl.col("end") >= int(pos[imprint_lo])) & (pl.col("start") <= int(pos[imprint_hi - 1]))
    ).height >= 1


# ---------------------------------------------------------------------------
# 4. Joint 5mC + 5hmC workflow (read_bedmethyl_5mc_5hmc + tl.compare_5mc_5hmc)
# ---------------------------------------------------------------------------


def test_joint_5mc_5hmc_classification(tmp_path: Path) -> None:
    # 4 regions with distinct 5mC / 5hmC shift patterns between case and control:
    #   R1 (100..200): 5mc_only   (case: m=0.30, h=0.05; ctrl: m=0.70, h=0.05) -> dm=-0.40, dh=0.00
    #   R2 (1000..1100): 5hmc_only (case: m=0.50, h=0.30; ctrl: m=0.50, h=0.05) -> dm=0.00, dh=+0.25
    #   R3 (2000..2100): concordant (case: m=0.70, h=0.25; ctrl: m=0.35, h=0.05) -> dm=+0.35, dh=+0.20
    #   R4 (3000..3100): reciprocal (case: m=0.40, h=0.35; ctrl: m=0.75, h=0.05) -> dm=-0.35, dh=+0.30
    region_specs = [
        (100, (0.30, 0.05), (0.70, 0.05), "5mc_only"),
        (1000, (0.50, 0.30), (0.50, 0.05), "5hmc_only"),
        (2000, (0.70, 0.25), (0.35, 0.05), "concordant"),
        (3000, (0.40, 0.35), (0.75, 0.05), "reciprocal"),
    ]
    sheet_lines = ["sample_id,group,path\n"]
    for sid, grp in (("case1", "case"), ("case2", "case"), ("ctrl1", "ctrl"), ("ctrl2", "ctrl")):
        p = tmp_path / f"{sid}.bedmethyl.gz"
        with gzip.open(p, "wt", encoding="utf-8") as fh:
            for base_pos, case_mh, ctrl_mh, _pat in region_specs:
                pm, ph = case_mh if grp == "case" else ctrl_mh
                for offset in range(0, 100, 10):
                    cov = 100
                    nm = round(cov * pm)
                    nh = round(cov * ph)
                    nc = cov - nm - nh
                    fh.write(_bm_row("chr1", base_pos + offset, "m", ".", cov, nm, nc, nh))
                    fh.write(_bm_row("chr1", base_pos + offset, "h", ".", cov, nh, nc, nm))
        sheet_lines.append(f"{sid},{grp},{p}\n")

    sheet = tmp_path / "sheet_5mc_5hmc.csv"
    sheet.write_text("".join(sheet_lines), encoding="utf-8")

    md_5mc, md_5hmc = ep.read_bedmethyl_5mc_5hmc(
        str(sheet),
        treatment_group="case",
        control_group="ctrl",
        assembly="hg38",
        store_dir=str(tmp_path / "joint_store"),
    )
    regions = pl.DataFrame(
        {
            "chrom": ["chr1"] * 4,
            "start": [100, 1000, 2000, 3000],
            "end": [200, 1100, 2100, 3100],
        }
    )
    cmp_df = ep.tl.compare_5mc_5hmc(md_5mc, md_5hmc, regions=regions)
    assert cmp_df["pattern"].to_list() == ["5mc_only", "5hmc_only", "concordant", "reciprocal"]
    # Reciprocal TET oxidation region has large 5mC (-0.35) & 5hmC (+0.30) shifts that cancel in WGBS (-0.05)
    rec = cmp_df.row(3, named=True)
    assert rec["diff_5mc"] == pytest.approx(-0.35, abs=1e-6)
    assert rec["diff_5hmc"] == pytest.approx(0.30, abs=1e-6)
    assert rec["diff_total_mod"] == pytest.approx(-0.05, abs=1e-6)
