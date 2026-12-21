"""Calibration and regression tests for the robust BB-EB and spatial hybrid DMC engine."""

from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
import polars as pl
import pytest
from scipy.special import betaincinv, ndtr

import epykit as ep
from epykit import dmc as dmc_mod
from epykit.cli._dmc import _cmd_dmc, _smoothing_opts, register
from epykit.dmc import (
    _fdr_correct_finite,
    _score_finalize,
    _score_init_with_n2,
    _score_update,
    process_chromosomes_dmc,
)
from epykit.dmr import call_dmr_tile_based
from tests.fixtures.synth import SimConfig, generate


def _write_store_from_arrays(
    store_dir: Path,
    chrom: str,
    positions: np.ndarray,
    meth: np.ndarray,
    cov: np.ndarray,
    n_case: int,
) -> tuple[list[str], list[str]]:
    """Write a minimal Hive-partitioned methylstore from ``(n_sites, n_samples)`` arrays."""
    n_samples = meth.shape[1]
    case_ids = [f"case_{i + 1}" for i in range(n_case)]
    ctrl_ids = [f"ctrl_{i + 1}" for i in range(n_samples - n_case)]
    all_ids = case_ids + ctrl_ids
    for j, sid in enumerate(all_ids):
        part_dir = store_dir / f"sample={sid}" / f"chrom={chrom}"
        part_dir.mkdir(parents=True, exist_ok=True)
        df = pl.DataFrame(
            {
                "pos": positions.astype(np.int32),
                "strand": pl.Series(["+"] * len(positions), dtype=pl.Utf8),
                "N_meth": meth[:, j].astype(np.int32),
                "N_unmeth": (cov[:, j] - meth[:, j]).astype(np.int32),
                "coverage": cov[:, j].astype(np.int32),
            }
        )
        df.write_parquet(str(part_dir / "part-0.parquet"))
    return case_ids, ctrl_ids


def _draw_ou_beta_copula(
    positions: np.ndarray,
    mu: np.ndarray,
    phi: np.ndarray,
    n_samples: int,
    *,
    length_bp: float = 500.0,
    seed: int = 42,
) -> np.ndarray:
    """Draw spatially correlated Beta-copula probabilities along ``positions``."""
    rng = np.random.default_rng(seed)
    n_sites = len(positions)
    noise = rng.normal(size=(n_sites, n_samples))
    z = np.empty_like(noise)
    state = noise[0].copy()
    z[0] = state
    for i in range(1, n_sites):
        gap = float(positions[i] - positions[i - 1])
        rho = np.exp(-gap / length_bp)
        state = rho * state + np.sqrt(-np.expm1(-2.0 * gap / length_bp)) * noise[i]
        z[i] = state
    mu_b = np.broadcast_to(mu[:, None], (n_sites, n_samples)) if mu.ndim == 1 else mu
    p = mu_b.copy()
    mask = (phi[:, None] > 0.0) & (mu_b > 0.0) & (mu_b < 1.0)
    conc = np.divide(1.0 - phi, phi, out=np.ones_like(phi), where=phi > 0.0)[:, None]
    u = np.clip(ndtr(z), 1e-12, 1.0 - 1e-12)
    p[mask] = betaincinv((mu_b * conc)[mask], ((1.0 - mu_b) * conc)[mask], u[mask])
    return p


def test_one_group_boundary_outlier_is_protected() -> None:
    """A site fixed at 100% in ctrl with one 0% outlier donor in case must not fire."""
    n_sites = 400
    rng = np.random.default_rng(7)
    cov = np.full((n_sites, 10), 10, dtype=np.int32)
    meth = rng.binomial(cov, 0.5).astype(np.int32)
    # Site 0: ctrl=[10/10]*5 (den_ctrl==0), case=[10/10]*4 + [0/12]
    cov[0, :5] = np.array([10, 10, 10, 10, 12], dtype=np.int32)
    meth[0, :5] = np.array([10, 10, 10, 10, 0], dtype=np.int32)
    cov[0, 5:] = 10
    meth[0, 5:] = 10

    sn_c, sm_c, sm2n_c, sn2_c, nv_c = _score_init_with_n2(n_sites)
    sn_k, sm_k, sm2n_k, sn2_k, nv_k = _score_init_with_n2(n_sites)
    for j in range(5):
        _score_update(sn_c, sm_c, sm2n_c, nv_c, meth[:, j], cov[:, j], sum_n2=sn2_c)
    for j in range(5, 10):
        _score_update(sn_k, sm_k, sm2n_k, nv_k, meth[:, j], cov[:, j], sum_n2=sn2_k)

    pvals, _, _, _, _, phi_eff, _ = _score_finalize(
        sn_c,
        sm_c,
        sm2n_c,
        nv_c,
        sn_k,
        sm_k,
        sm2n_k,
        nv_k,
        chrom_name="chrTest",
        dispersion="eb",
        reference="adaptive",
        sn2_case=sn2_c,
        sn2_ctrl=sn2_k,
    )
    assert phi_eff[0] > 5.0
    assert pvals[0] > 0.05


@pytest.mark.parametrize("n_per_group", [2, 3, 5])
@pytest.mark.parametrize("smoothing", [False, True])
def test_heterogeneous_dispersion_snp_null_calibration(
    tmp_path: Path, n_per_group: int, smoothing: bool
) -> None:
    """Heterogeneous WGBS-like null with SNP outliers stays well-calibrated across n."""
    rng = np.random.default_rng(100 + n_per_group)
    n_sites = 20_000
    n_samples = 2 * n_per_group
    positions = 1_000 + np.cumsum(rng.integers(20, 140, size=n_sites)).astype(np.int64)
    # Bimodal WGBS-like baseline methylation (~70% near 0 or 1).
    mode = rng.random(n_sites)
    mu = np.where(
        mode < 0.25,
        rng.uniform(0.01, 0.12, n_sites),
        np.where(mode < 0.70, rng.uniform(0.85, 0.99, n_sites), rng.uniform(0.15, 0.85, n_sites)),
    )
    phi = np.clip(rng.lognormal(np.log(0.03), 0.7, size=n_sites), 0.001, 0.5)
    p_mat = _draw_ou_beta_copula(positions, mu, phi, n_samples, seed=200 + n_per_group)
    # Inject 0.5% SNP/mQTL outlier CpGs with 1-2 discordant donors.
    for idx in rng.choice(n_sites, size=100, replace=False):
        k = int(rng.integers(1, min(3, n_samples)))
        donors = rng.choice(n_samples, size=k, replace=False)
        p_mat[idx, donors] = rng.choice([0.0, 0.5], size=k)
    cov = np.maximum(3, rng.negative_binomial(5, 5.0 / 15.0, size=(n_sites, n_samples))).astype(
        np.int32
    )
    meth = rng.binomial(cov, p_mat).astype(np.int32)

    store_dir = tmp_path / f"store_n{n_per_group}_{int(smoothing)}"
    case_ids, ctrl_ids = _write_store_from_arrays(store_dir, "chr1", positions, meth, cov, n_per_group)
    res = process_chromosomes_dmc(
        str(store_dir),
        case_ids,
        ctrl_ids,
        test="lr",
        out_dir=tmp_path / f"out_n{n_per_group}_{int(smoothing)}",
        smoothing=smoothing,
    )
    pvals = res["pvalue"].to_numpy()
    rej, _, _ = _fdr_correct_finite(pvals, "fdr_bh")
    fin = np.isfinite(pvals)
    assert int(rej.sum()) <= 5
    assert float(np.mean(pvals[fin] < 0.05)) <= 0.075


def test_spatially_correlated_beta_copula_null_calibration(tmp_path: Path) -> None:
    """Default smoothing=True keeps exact null control under 500 bp OU correlation."""
    rng = np.random.default_rng(321)
    n_sites = 30_000
    n_per_group = 5
    positions = 1_000 + np.cumsum(rng.integers(20, 120, size=n_sites)).astype(np.int64)
    mu = np.clip(rng.beta(0.6, 0.4, size=n_sites), 0.01, 0.99)
    phi = np.full(n_sites, 0.038, dtype=np.float64)
    p_mat = _draw_ou_beta_copula(positions, mu, phi, 2 * n_per_group, length_bp=500.0, seed=322)
    cov = np.maximum(3, rng.negative_binomial(5, 5.0 / 15.0, size=(n_sites, 2 * n_per_group))).astype(
        np.int32
    )
    meth = rng.binomial(cov, p_mat).astype(np.int32)

    store_dir = tmp_path / "ou_null_store"
    case_ids, ctrl_ids = _write_store_from_arrays(store_dir, "chr1", positions, meth, cov, n_per_group)
    res = process_chromosomes_dmc(
        str(store_dir),
        case_ids,
        ctrl_ids,
        test="lr",
        out_dir=tmp_path / "ou_null_out",
        smoothing=True,
    )
    pvals = res["pvalue"].to_numpy()
    rej, _, _ = _fdr_correct_finite(pvals, "fdr_bh")
    fin = np.isfinite(pvals)
    assert int(rej.sum()) == 0
    assert float(np.mean(pvals[fin] < 0.05)) <= 0.065


def test_dmr_embedded_power_and_unsmoothed_effect_preservation(tmp_path: Path) -> None:
    """smoothing=True boosts DMR-CpG recall/F1 with high precision and keeps raw effects."""
    rng = np.random.default_rng(777)
    n_sites = 20_000
    n_per_group = 5
    positions = 1_000 + np.cumsum(rng.integers(25, 90, size=n_sites)).astype(np.int64)
    mu = np.full(n_sites, 0.5, dtype=np.float64)
    phi = np.full(n_sites, 0.038, dtype=np.float64)
    is_pos = np.zeros(n_sites, dtype=bool)
    mu_mat = np.broadcast_to(mu[:, None], (n_sites, 2 * n_per_group)).copy()
    for d in range(30):
        lo = 300 + d * 600
        hi = lo + 12
        delta = 0.25 if d % 2 == 0 else -0.25
        mu_mat[lo:hi, :n_per_group] = np.clip(mu[lo:hi] + delta, 0.02, 0.98)[:, None]
        is_pos[lo:hi] = True
    p_mat = _draw_ou_beta_copula(positions, mu_mat, phi, 2 * n_per_group, length_bp=500.0, seed=778)
    cov = np.maximum(3, rng.negative_binomial(5, 5.0 / 15.0, size=(n_sites, 2 * n_per_group))).astype(
        np.int32
    )
    meth = rng.binomial(cov, p_mat).astype(np.int32)

    store_dir = tmp_path / "dmr_sig_store"
    case_ids, ctrl_ids = _write_store_from_arrays(store_dir, "chr1", positions, meth, cov, n_per_group)
    res_sm = process_chromosomes_dmc(
        str(store_dir), case_ids, ctrl_ids, test="lr", out_dir=tmp_path / "sm", smoothing=True
    )
    res_raw = process_chromosomes_dmc(
        str(store_dir), case_ids, ctrl_ids, test="lr", out_dir=tmp_path / "raw", smoothing=False
    )

    # Effect sizes and CIs must remain identically unsmoothed.
    for col in ("mean_beta_case", "mean_beta_control", "meth_diff", "log2_odds_ratio_pooled", "meth_diff_ci_lo", "meth_diff_ci_hi"):
        np.testing.assert_allclose(res_sm[col].to_numpy(), res_raw[col].to_numpy(), equal_nan=True)

    rej_sm, _, _ = _fdr_correct_finite(res_sm["pvalue"].to_numpy(), "fdr_bh")
    rej_raw, _, _ = _fdr_correct_finite(res_raw["pvalue"].to_numpy(), "fdr_bh")

    tp_sm = int((rej_sm & is_pos).sum())
    fp_sm = int((rej_sm & ~is_pos).sum())
    prec_sm = tp_sm / max(tp_sm + fp_sm, 1)
    rec_sm = tp_sm / int(is_pos.sum())
    rec_raw = int((rej_raw & is_pos).sum()) / int(is_pos.sum())
    f1_sm = 2.0 * prec_sm * rec_sm / max(prec_sm + rec_sm, 1e-12)
    tp_raw = int((rej_raw & is_pos).sum())
    fp_raw = int((rej_raw & ~is_pos).sum())
    prec_raw = tp_raw / max(tp_raw + fp_raw, 1)
    f1_raw = 2.0 * prec_raw * rec_raw / max(prec_raw + rec_raw, 1e-12)

    assert prec_sm >= 0.85
    assert rec_sm > rec_raw
    assert f1_sm > f1_raw + 0.15


@pytest.mark.parametrize("smoothing", [False, True])
def test_synth_isolated_and_dmr_accuracy(tmp_path: Path, smoothing: bool) -> None:
    """Both default smoothing=True and smoothing=False excel on synth (83% isolated DMCs)."""
    bundle = generate(SimConfig(seed=42), tmp_path / f"synth_{int(smoothing)}")
    md = ep.read_bismark(
        bundle["samplesheet"],
        treatment_group="treatment",
        control_group="control",
        store_dir=str(tmp_path / f"synth_store_{int(smoothing)}"),
    )
    ep.pp.filter_coverage(md, lo_count=5, hi_perc=99.9)
    ep.pp.set_unite_type(md, type="intersect")
    ep.tl.dmc(md, test="lr", smoothing=smoothing, tsv=False)

    truth = pl.read_parquet(bundle["truth"])
    joined = md.dmc.with_columns(pl.col("pos").cast(pl.Int64)).join(
        truth, on=["chrom", "pos"], how="inner"
    )
    rej = joined["qvalue"].to_numpy() < 0.05
    is_dmc = joined["is_dmc"].to_numpy()
    is_iso = is_dmc & ~joined["in_dmr"].to_numpy()

    tp = int((rej & is_dmc).sum())
    fp = int((rej & ~is_dmc).sum())
    prec = tp / max(tp + fp, 1)
    rec = tp / max(int(is_dmc.sum()), 1)
    iso_rec = int((rej & is_iso).sum()) / max(int(is_iso.sum()), 1)

    assert prec >= 0.85
    assert rec >= 0.90
    assert iso_rec >= 0.88


def test_coverage_invariance_high_vs_low_depth(tmp_path: Path) -> None:
    """High-coverage (80x) null sites stay calibrated alongside 10x sites under rho=0.04."""
    rng = np.random.default_rng(555)
    n_sites = 10_000
    n_per_group = 5
    positions = 1_000 + np.cumsum(rng.integers(100, 300, size=n_sites)).astype(np.int64)
    mu = np.full(n_sites, 0.5, dtype=np.float64)
    phi = np.full(n_sites, 0.04, dtype=np.float64)
    p_mat = _draw_ou_beta_copula(positions, mu, phi, 2 * n_per_group, length_bp=500.0, seed=556)
    cov = np.full((n_sites, 2 * n_per_group), 10, dtype=np.int32)
    high_mask = np.zeros(n_sites, dtype=bool)
    high_mask[::5] = True
    cov[high_mask, :] = 80
    meth = rng.binomial(cov, p_mat).astype(np.int32)

    store_dir = tmp_path / "cov_inv_store"
    case_ids, ctrl_ids = _write_store_from_arrays(store_dir, "chr1", positions, meth, cov, n_per_group)
    res = process_chromosomes_dmc(
        str(store_dir), case_ids, ctrl_ids, test="lr", out_dir=tmp_path / "cov_inv_out", smoothing=False
    )
    pvals = res["pvalue"].to_numpy()
    p_high = pvals[high_mask]
    assert float(np.mean(p_high[np.isfinite(p_high)] < 0.05)) <= 0.075


def test_tiny_chrom_cache_isolation_and_tile_dmr(tmp_path: Path) -> None:
    """Tiny chroms work cleanly, smoothing caches stay isolated, and tile DMR passes smoothing=False."""
    rng = np.random.default_rng(999)
    n_sites = 15
    positions = 1_000 + np.cumsum(rng.integers(50, 200, size=n_sites)).astype(np.int64)
    cov = np.full((n_sites, 6), 12, dtype=np.int32)
    meth = rng.binomial(cov, 0.5).astype(np.int32)
    store_dir = tmp_path / "tiny_store"
    case_ids, ctrl_ids = _write_store_from_arrays(store_dir, "chr1", positions, meth, cov, 3)

    s_on = process_chromosomes_dmc(
        str(store_dir), case_ids, ctrl_ids, test="lr", return_store=True, smoothing=True
    )
    s_off = process_chromosomes_dmc(
        str(store_dir), case_ids, ctrl_ids, test="lr", return_store=True, smoothing=False
    )
    assert s_on.path != s_off.path
    assert len(s_on.to_dataframe()) == n_sites
    assert len(s_off.to_dataframe()) == n_sites

    # Tile DMR explicitly runs without spatial smoothing.
    tiled = call_dmr_tile_based(
        str(store_dir),
        case_ids,
        ctrl_ids,
        tile_size_bp=1000,
        min_cpgs_per_tile=2,
        test="lr",
        alpha=1.0,
        min_abs_meth_diff=0.0,
    )
    assert isinstance(tiled, pl.DataFrame)


def test_cli_smoothing_defaults_and_non_lr_refusal(monkeypatch: pytest.MonkeyPatch, tmp_path: Path) -> None:
    """CLI defaults smoothing=True for lr, supports --no-smoothing, and refuses --smoothing for welch_t."""
    parser = argparse.ArgumentParser()
    sub = parser.add_subparsers(dest="cmd")
    register(sub)

    ss = tmp_path / "samples.csv"
    ss.write_text("sample_id,group,path\nc1,treat,a\nc2,treat,b\nk1,ctrl,c\nk2,ctrl,d\n")

    captured: list[dict] = []

    class _DummyStore:
        path = tmp_path / "dummy_dmc"

        def to_dataframe(self) -> pl.DataFrame:
            return pl.DataFrame({"qvalue": [0.5]})

    def _fake_proc(*args, **kwargs):
        captured.append(dict(kwargs))
        return _DummyStore()

    monkeypatch.setattr(dmc_mod, "process_chromosomes_dmc", _fake_proc)
    monkeypatch.setattr(dmc_mod, "apply_multiple_testing_correction", lambda s, method="fdr_bh": s)

    base = [
        "dmc",
        "--methylstore",
        str(tmp_path),
        "--samplesheet",
        str(ss),
        "--treatment-group",
        "treat",
        "--control-group",
        "ctrl",
        "--output",
        str(tmp_path / "out.parquet"),
        "--no-tsv",
    ]
    # Default lr -> smoothing=True
    args_def = parser.parse_args(base)
    assert _smoothing_opts(args_def)[0] is None
    _cmd_dmc(args_def)
    assert captured[-1]["smoothing"] is True

    # Explicit --no-smoothing -> smoothing=False
    args_off = parser.parse_args([*base, "--no-smoothing"])
    assert _smoothing_opts(args_off)[0] is False
    _cmd_dmc(args_off)
    assert captured[-1]["smoothing"] is False

    # Non-lr default (no --smoothing) -> allowed with smoothing=False
    args_wt = parser.parse_args([*base, "--test", "welch_t"])
    _cmd_dmc(args_wt)
    assert captured[-1]["smoothing"] is False

    # Non-lr with explicit --smoothing -> SystemExit
    args_wt_sm = parser.parse_args([*base, "--test", "welch_t", "--smoothing"])
    with pytest.raises(SystemExit):
        _cmd_dmc(args_wt_sm)
