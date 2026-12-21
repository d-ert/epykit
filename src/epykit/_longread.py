"""Long-read epigenomics workflows: phased ASM calling and joint 5mC + 5hmC analysis."""

from __future__ import annotations

import logging
from pathlib import Path

import numpy as np
import polars as pl
from scipy import stats as sp_stats

logger = logging.getLogger(__name__)


# ---------------------------------------------------------------------------
# Allele-Specific Methylation (ASM) calling
# ---------------------------------------------------------------------------


def _resolve_donor_haplotype_pairs(
    md,
    donor_col: str,
    haplotype_col: str,
) -> list[tuple[str, str, str]]:
    """Return ``[(donor, hap1_sample_id, hap2_sample_id), ...]`` from ``md.obs``."""
    obs = md.obs
    if donor_col not in obs.columns:
        raise ValueError(
            f"donor_col={donor_col!r} not found in md.obs (columns: {obs.columns}). "
            "Use ep.read_phased_bedmethyl() / ep.read_phased_pbcpg() or add a donor column."
        )
    if haplotype_col not in obs.columns:
        raise ValueError(
            f"haplotype_col={haplotype_col!r} not found in md.obs (columns: {obs.columns})."
        )

    hap1_labels = {"hap1", "1", "h1", "mat", "maternal"}
    hap2_labels = {"hap2", "2", "h2", "pat", "paternal"}

    by_donor: dict[str, dict[str, str]] = {}
    for row in obs.iter_rows(named=True):
        donor = str(row[donor_col])
        sid = str(row["sample_id"])
        raw_hap = str(row[haplotype_col]).strip().lower()
        if raw_hap in hap1_labels:
            slot = "hap1"
        elif raw_hap in hap2_labels:
            slot = "hap2"
        else:
            raise ValueError(
                f"Unrecognised haplotype label {row[haplotype_col]!r} for sample {sid!r}; "
                "expected one of hap1/hap2, 1/2, h1/h2, or mat/pat."
            )
        entry = by_donor.setdefault(donor, {})
        if slot in entry:
            raise ValueError(
                f"Duplicate {slot} sample for donor {donor!r}: {entry[slot]!r} and {sid!r}"
            )
        entry[slot] = sid

    pairs: list[tuple[str, str, str]] = []
    for donor in sorted(by_donor):
        entry = by_donor[donor]
        if "hap1" not in entry or "hap2" not in entry:
            raise ValueError(
                f"Donor {donor!r} is missing a phased partner (found {sorted(entry)})."
            )
        pairs.append((donor, entry["hap1"], entry["hap2"]))
    if not pairs:
        raise ValueError("No phased donor pairs found in md.obs")
    return pairs


def _bh_adjust(pvals: np.ndarray) -> np.ndarray:
    """Standard Benjamini-Hochberg FDR adjustment preserving NaNs."""
    p = np.asarray(pvals, dtype=np.float64)
    q = np.full_like(p, np.nan)
    valid = np.isfinite(p)
    m = int(valid.sum())
    if m == 0:
        return q
    pv = p[valid]
    order = np.argsort(pv)
    ranked = pv[order] * m / np.arange(1, m + 1, dtype=np.float64)
    adj = np.minimum(1.0, np.minimum.accumulate(ranked[::-1])[::-1])
    out = np.empty_like(pv)
    out[order] = adj
    q[valid] = out
    return q


def _score_donor_asm_region(
    dy: np.ndarray,
    n1: np.ndarray,
    n2: np.ndarray,
) -> tuple[float, float]:
    """Spatial-autocorrelation-adjusted Student-t test on per-CpG haplotype differences.

    Combines empirical within-region variance with binomial arcsin variance and
    adjusts effective CpG count via lag-1 autocorrelation ``K_eff = K * (1 - rho) / (1 + rho)``,
    preventing pooled-read Fisher anti-conservatism on correlated CpG islands.
    """
    k = len(dy)
    if k < 2:
        return 0.0, 1.0
    mean_dy = float(np.mean(dy))
    s2_emp = float(np.var(dy, ddof=1))
    s2_binom = float(np.mean(1.0 / (n1 + 0.1) + 1.0 / (n2 + 0.1)))
    sigma2 = max(s2_emp, s2_binom, 1e-12)

    rho1 = 0.0
    if k >= 3:
        a = dy[:-1] - mean_dy
        b = dy[1:] - mean_dy
        denom = float(np.sqrt(np.dot(a, a) * np.dot(b, b)))
        if denom > 1e-12:
            rho1 = float(np.clip(np.dot(a, b) / denom, 0.0, 0.90))
    k_eff = max(1.0, k * (1.0 - rho1) / (1.0 + rho1))
    se = float(np.sqrt(sigma2 / k_eff))
    if se <= 0.0 or not np.isfinite(se):
        return 0.0, 1.0
    t_stat = mean_dy / se
    df = max(1.0, k_eff - 1.0)
    pval = float(2.0 * sp_stats.t.sf(abs(t_stat), df=df))
    return t_stat, pval


def _merge_consensus_asm(
    per_donor: pl.DataFrame,
    n_donors_total: int,
    merge_gap_bp: int = 500,
) -> pl.DataFrame:
    """Merge overlapping per-donor ASM intervals into a cohort consensus table."""
    schema = {
        "chrom": pl.Utf8,
        "start": pl.Int64,
        "end": pl.Int64,
        "n_donors_asm": pl.Int64,
        "n_donors_total": pl.Int64,
        "frac_donors_asm": pl.Float64,
        "mean_abs_diff": pl.Float64,
        "max_abs_diff": pl.Float64,
        "mean_cpgs": pl.Float64,
        "min_qvalue": pl.Float64,
        "donors": pl.Utf8,
    }
    if per_donor.is_empty():
        return pl.DataFrame(schema=schema)

    rows_out: list[dict] = []
    for chrom_df in per_donor.sort(["chrom", "start", "end"]).partition_by("chrom", maintain_order=True):
        chrom = str(chrom_df["chrom"][0])
        records = list(chrom_df.iter_rows(named=True))
        cur_start = int(records[0]["start"])
        cur_end = int(records[0]["end"])
        cluster = [records[0]]

        def _emit(c_chrom: str, c_start: int, c_end: int, items: list[dict]) -> None:
            # Collapse multiple overlapping segments from the same donor by max |diff|
            by_d: dict[str, dict] = {}
            for r in items:
                d = str(r["donor"])
                if d not in by_d or abs(r["meth_diff"]) > abs(by_d[d]["meth_diff"]):
                    by_d[d] = r
            donors_sorted = sorted(by_d)
            abs_diffs = [abs(by_d[d]["meth_diff"]) for d in donors_sorted]
            cpgs = [int(by_d[d]["n_cpgs"]) for d in donors_sorted]
            qvals = [float(by_d[d]["qvalue"]) for d in donors_sorted if np.isfinite(by_d[d]["qvalue"])]
            n_d = len(donors_sorted)
            rows_out.append(
                {
                    "chrom": c_chrom,
                    "start": c_start,
                    "end": c_end,
                    "n_donors_asm": n_d,
                    "n_donors_total": n_donors_total,
                    "frac_donors_asm": n_d / max(n_donors_total, 1),
                    "mean_abs_diff": float(np.mean(abs_diffs)),
                    "max_abs_diff": float(np.max(abs_diffs)),
                    "mean_cpgs": float(np.mean(cpgs)),
                    "min_qvalue": float(min(qvals)) if qvals else float("nan"),
                    "donors": ",".join(donors_sorted),
                }
            )

        for rec in records[1:]:
            r_start = int(rec["start"])
            r_end = int(rec["end"])
            if r_start <= cur_end + merge_gap_bp:
                cur_end = max(cur_end, r_end)
                cluster.append(rec)
            else:
                _emit(chrom, cur_start, cur_end, cluster)
                cur_start, cur_end, cluster = r_start, r_end, [rec]
        _emit(chrom, cur_start, cur_end, cluster)

    return pl.DataFrame(rows_out, schema=schema).sort(
        ["n_donors_asm", "mean_abs_diff"], descending=[True, True]
    )


def call_asm(
    md,
    *,
    donor_col: str | None = None,
    haplotype_col: str | None = None,
    oriented: bool = False,
    chromosomes: list[str] | None = None,
    canonical_only: bool = False,
    min_coverage: int = 5,
    window_bp: int = 500,
    min_cpgs: int = 5,
    max_gap: int = 500,
    min_length: int = 50,
    min_abs_diff: float = 0.25,
    alpha: float = 0.05,
    merge_gap_bp: int = 500,
    n_perm: int = 20,
    perm_seed: int = 42,
    n_workers: int | None = None,
) -> pl.DataFrame:
    """Call Allele-Specific Methylation (ASM) regions from phased ``hap1`` / ``hap2`` data.

    Two operating modes:

    * ``oriented=False`` *(default — read-backed phasing such as WhatsHap /
      LongPhase / ONT wf-human-variation)*: because ``hap1`` and ``hap2`` labels
      are arbitrary across phase blocks and donors, each donor is scanned
      independently with multiscale precision-weighted discovery and a spatial
      autocorrelation-adjusted regional ``t``-test. For ``D > 1`` donors,
      overlapping per-donor ASM regions are merged into a cohort consensus
      table (``md.uns["asm"]``) while retaining per-donor calls in
      ``md.uns["asm_per_donor"]``.
    * ``oriented=True`` *(trio-phased maternal vs. paternal cohorts with
      ``D >= 3`` donors)*: delegates directly to paired ``regional_gls`` with
      exact within-donor sign-flip permutation calibration.
    """
    d_col = donor_col or str(md.uns.get("donor_col", "donor"))
    h_col = haplotype_col or str(md.uns.get("haplotype_col", "haplotype"))
    pairs = _resolve_donor_haplotype_pairs(md, d_col, h_col)

    if oriented:
        from ._regional_gls_design import run_regional_gls_paired

        result, candidates, meta = run_regional_gls_paired(
            md,
            strata_col=d_col,
            chromosomes=chromosomes,
            canonical_only=canonical_only,
            window_bp=window_bp,
            min_cpgs=min_cpgs,
            max_gap=max_gap,
            min_length=min_length,
            min_effect=min_abs_diff,
            n_perm=n_perm,
            seed=perm_seed,
            q_cutoff=alpha,
            workers=n_workers,
        )
        md.uns["asm"] = result
        md.uns["asm_candidates"] = candidates
        md.uns["asm_params"] = {**meta, "oriented": True, "donor_col": d_col, "haplotype_col": h_col}
        return result

    from ._regional_gls_design import _resolve_chroms
    from ._regional_gls_discovery import discover_multiscale

    root = Path(md.store)
    all_samples = [sid for _, h1, h2 in pairs for sid in (h1, h2)]
    chroms = _resolve_chroms(root, all_samples, chromosomes, canonical_only)

    per_donor_rows: list[dict] = []
    for donor, h1_id, h2_id in pairs:
        donor_rows: list[dict] = []
        for chrom in chroms:
            p1 = root / f"sample={h1_id}" / f"chrom={chrom}"
            p2 = root / f"sample={h2_id}" / f"chrom={chrom}"
            if not p1.is_dir() or not p2.is_dir():
                continue
            f1 = (
                pl.scan_parquet(str(p1 / "*.parquet"))
                .select(["pos", "N_meth", "coverage"])
                .filter(pl.col("coverage") >= min_coverage)
                .rename({"N_meth": "m1", "coverage": "n1"})
            )
            f2 = (
                pl.scan_parquet(str(p2 / "*.parquet"))
                .select(["pos", "N_meth", "coverage"])
                .filter(pl.col("coverage") >= min_coverage)
                .rename({"N_meth": "m2", "coverage": "n2"})
            )
            joined = f1.join(f2, on="pos", how="inner").sort("pos").collect()
            if joined.height < min_cpgs:
                continue

            pos = joined["pos"].to_numpy().astype(np.int64, copy=False)
            m1 = joined["m1"].to_numpy().astype(np.float64, copy=False)
            n1 = joined["n1"].to_numpy().astype(np.float64, copy=False)
            m2 = joined["m2"].to_numpy().astype(np.float64, copy=False)
            n2 = joined["n2"].to_numpy().astype(np.float64, copy=False)

            b1 = m1 / n1
            b2 = m2 / n2
            dbeta = b1 - b2
            n_eff = 2.0 * n1 * n2 / (n1 + n2)

            bounds = discover_multiscale(
                pos, dbeta, n_eff, window_bp, min_abs_diff, min_cpgs, max_gap, min_length, 0.0
            )
            if len(bounds) == 0:
                continue

            y1 = np.arcsin(2.0 * (m1 + 0.05) / (n1 + 0.1) - 1.0)
            y2 = np.arcsin(2.0 * (m2 + 0.05) / (n2 + 0.1) - 1.0)
            dy = y1 - y2

            for lo, hi in bounds:
                lo_i, hi_i = int(lo), int(hi)
                mean_diff = float(dbeta[lo_i:hi_i].mean())
                if abs(mean_diff) < min_abs_diff:
                    continue
                t_stat, pval = _score_donor_asm_region(
                    dy[lo_i:hi_i], n1[lo_i:hi_i], n2[lo_i:hi_i]
                )
                donor_rows.append(
                    {
                        "chrom": chrom,
                        "start": int(pos[lo_i]),
                        "end": int(pos[hi_i - 1]) + 1,
                        "n_cpgs": hi_i - lo_i,
                        "mean_beta_hap1": float(b1[lo_i:hi_i].mean()),
                        "mean_beta_hap2": float(b2[lo_i:hi_i].mean()),
                        "meth_diff": mean_diff,
                        "abs_meth_diff": abs(mean_diff),
                        "mean_coverage_hap1": float(n1[lo_i:hi_i].mean()),
                        "mean_coverage_hap2": float(n2[lo_i:hi_i].mean()),
                        "statistic": t_stat,
                        "pvalue": pval,
                        "donor": donor,
                    }
                )

        if donor_rows:
            pvals = np.array([r["pvalue"] for r in donor_rows], dtype=np.float64)
            qvals = _bh_adjust(pvals)
            for r, qv in zip(donor_rows, qvals, strict=True):
                r["qvalue"] = float(qv)
                if qv <= alpha:
                    per_donor_rows.append(r)

    per_donor_schema = {
        "chrom": pl.Utf8,
        "start": pl.Int64,
        "end": pl.Int64,
        "n_cpgs": pl.Int64,
        "mean_beta_hap1": pl.Float64,
        "mean_beta_hap2": pl.Float64,
        "meth_diff": pl.Float64,
        "abs_meth_diff": pl.Float64,
        "mean_coverage_hap1": pl.Float64,
        "mean_coverage_hap2": pl.Float64,
        "statistic": pl.Float64,
        "pvalue": pl.Float64,
        "qvalue": pl.Float64,
        "donor": pl.Utf8,
    }
    per_donor_df = (
        pl.DataFrame(per_donor_rows, schema=per_donor_schema).sort(
            ["qvalue", "abs_meth_diff"], descending=[False, True]
        )
        if per_donor_rows
        else pl.DataFrame(schema=per_donor_schema)
    )

    params = {
        "oriented": False,
        "donor_col": d_col,
        "haplotype_col": h_col,
        "n_donors": len(pairs),
        "min_coverage": min_coverage,
        "min_cpgs": min_cpgs,
        "min_abs_diff": min_abs_diff,
        "alpha": alpha,
        "window_bp": window_bp,
        "max_gap": max_gap,
        "min_length": min_length,
        "chromosomes": chroms,
    }
    md.uns["asm_per_donor"] = per_donor_df
    md.uns["asm_params"] = params

    if len(pairs) == 1:
        md.uns["asm"] = per_donor_df
        return per_donor_df

    consensus = _merge_consensus_asm(per_donor_df, n_donors_total=len(pairs), merge_gap_bp=merge_gap_bp)
    md.uns["asm"] = consensus
    return consensus


# ---------------------------------------------------------------------------
# Joint 5mC + 5hmC Region Comparison
# ---------------------------------------------------------------------------


def _region_means_for_store(
    store_root: Path,
    samples: list[str],
    regions_by_chrom: dict[str, tuple[np.ndarray, np.ndarray, np.ndarray]],
) -> tuple[np.ndarray, np.ndarray]:
    """Compute weighted per-region mean beta and CpG counts across samples.

    ``regions_by_chrom`` maps ``chrom -> (orig_indices, starts, ends)``.
    Returns ``(beta_mat, cov_mat)`` of shape ``(n_regions, n_samples)``.
    """
    n_regions = sum(len(v[0]) for v in regions_by_chrom.values())
    n_samples = len(samples)
    beta_mat = np.full((n_regions, n_samples), np.nan, dtype=np.float64)
    cpg_mat = np.zeros((n_regions, n_samples), dtype=np.int64)

    for chrom, (orig_idx, starts, ends) in regions_by_chrom.items():
        for s_idx, sid in enumerate(samples):
            cdir = store_root / f"sample={sid}" / f"chrom={chrom}"
            if not cdir.is_dir():
                continue
            parts = sorted(cdir.glob("*.parquet"))
            if not parts:
                continue
            df = (
                pl.scan_parquet(str(cdir / "*.parquet"))
                .select(["pos", "N_meth", "coverage"])
                .sort("pos")
                .collect()
            )
            if df.is_empty():
                continue
            pos = df["pos"].to_numpy()
            meth = df["N_meth"].to_numpy().astype(np.float64, copy=False)
            cov = df["coverage"].to_numpy().astype(np.float64, copy=False)
            # Prefix sums give O(log N) exact region mean beta per region
            pref_m = np.empty(len(meth) + 1, dtype=np.float64)
            pref_c = np.empty(len(cov) + 1, dtype=np.float64)
            pref_m[0] = 0.0
            pref_c[0] = 0.0
            np.cumsum(meth, out=pref_m[1:])
            np.cumsum(cov, out=pref_c[1:])

            lo = np.searchsorted(pos, starts, side="left")
            hi = np.searchsorted(pos, ends, side="right")
            sum_m = pref_m[hi] - pref_m[lo]
            sum_c = pref_c[hi] - pref_c[lo]
            valid = sum_c > 0
            beta_mat[orig_idx[valid], s_idx] = sum_m[valid] / sum_c[valid]
            cpg_mat[orig_idx, s_idx] = hi - lo

    return beta_mat, cpg_mat


def compare_5mc_5hmc(
    md_5mc,
    md_5hmc,
    regions: pl.DataFrame | None = None,
    *,
    min_5mc_diff: float = 0.10,
    min_5hmc_diff: float = 0.05,
) -> pl.DataFrame:
    """Compare 5mC and 5hmC methylation levels and group shifts across genomic regions.

    Identifies whether differential regions reflect pure 5mC changes, pure 5hmC
    changes, concordant shifts, or **reciprocal TET-oxidation shifts** (where
    5mC drops while 5hmC rises, cancelling out in bisulfite sequencing).

    Parameters
    ----------
    md_5mc : MethylData
        5mC ``MethylData`` (e.g. from ``ep.read_bedmethyl(..., mod_code="m")``).
    md_5hmc : MethylData
        Matched 5hmC ``MethylData`` (from ``mod_code="h"``).
    regions : pl.DataFrame, optional
        Regions table with ``chrom``, ``start``, ``end`` columns. Defaults to
        ``md_5mc.uns["dmr"]``.
    min_5mc_diff : float, default 0.10
        Absolute ``|diff_5mc|`` threshold for classifying a 5mC shift.
    min_5hmc_diff : float, default 0.05
        Absolute ``|diff_5hmc|`` threshold for classifying a 5hmC shift.
    """
    reg_df = regions if regions is not None else md_5mc.uns.get("dmr")
    if not isinstance(reg_df, pl.DataFrame):
        raise ValueError(
            "Pass a regions DataFrame with (chrom, start, end) or run ep.tl.dmr(md_5mc) first."
        )
    required = {"chrom", "start", "end"}
    missing = required - set(reg_df.columns)
    if missing:
        raise ValueError(f"regions DataFrame missing required columns: {sorted(missing)}")

    # Align shared samples preserving md_5mc order
    s_5mc = md_5mc.obs.get_column("sample_id").to_list()
    s_5hmc_set = set(md_5hmc.obs.get_column("sample_id").to_list())
    samples = [s for s in s_5mc if s in s_5hmc_set]
    if not samples:
        raise ValueError("No overlapping sample_ids between md_5mc and md_5hmc")

    n_reg = reg_df.height
    if n_reg == 0:
        empty = pl.DataFrame(
            schema={
                "chrom": pl.Utf8,
                "start": pl.Int64,
                "end": pl.Int64,
                "mean_5mc_case": pl.Float64,
                "mean_5mc_control": pl.Float64,
                "diff_5mc": pl.Float64,
                "mean_5hmc_case": pl.Float64,
                "mean_5hmc_control": pl.Float64,
                "diff_5hmc": pl.Float64,
                "diff_total_mod": pl.Float64,
                "hmc_share_case": pl.Float64,
                "hmc_share_control": pl.Float64,
                "pattern": pl.Utf8,
            }
        )
        md_5mc.uns["dmr_5mc_5hmc"] = empty
        return empty

    regions_by_chrom: dict[str, tuple[np.ndarray, np.ndarray, np.ndarray]] = {}
    chrom_col = reg_df["chrom"].to_list()
    starts_all = reg_df["start"].to_numpy().astype(np.int64, copy=False)
    ends_all = reg_df["end"].to_numpy().astype(np.int64, copy=False)
    grouped_idx: dict[str, list[int]] = {}
    for idx, ch in enumerate(chrom_col):
        grouped_idx.setdefault(str(ch), []).append(idx)
    for ch, idxs in grouped_idx.items():
        arr = np.array(idxs, dtype=np.int64)
        regions_by_chrom[ch] = (arr, starts_all[arr], ends_all[arr])

    beta_m, _ = _region_means_for_store(Path(md_5mc.store), samples, regions_by_chrom)
    beta_h, _ = _region_means_for_store(Path(md_5hmc.store), samples, regions_by_chrom)

    trt_set = set(md_5mc.treatment_ids)
    ctrl_set = set(md_5mc.control_ids)
    has_two_groups = bool(trt_set & set(samples)) and bool(ctrl_set & set(samples))

    if has_two_groups:
        trt_mask = np.array([s in trt_set for s in samples], dtype=bool)
        ctrl_mask = np.array([s in ctrl_set for s in samples], dtype=bool)

        def _nanmean(arr: np.ndarray) -> np.ndarray:
            with np.errstate(all="ignore"):
                return np.nanmean(arr, axis=1)

        m_case = _nanmean(beta_m[:, trt_mask])
        m_ctrl = _nanmean(beta_m[:, ctrl_mask])
        h_case = _nanmean(beta_h[:, trt_mask])
        h_ctrl = _nanmean(beta_h[:, ctrl_mask])
        diff_m = m_case - m_ctrl
        diff_h = h_case - h_ctrl
        diff_tot = diff_m + diff_h
        tot_case = m_case + h_case
        tot_ctrl = m_ctrl + h_ctrl
        hmc_share_case = np.where(tot_case > 0, h_case / tot_case, np.nan)
        hmc_share_ctrl = np.where(tot_ctrl > 0, h_ctrl / tot_ctrl, np.nan)

        patterns: list[str] = []
        for dm, dh in zip(diff_m, diff_h, strict=True):
            if not (np.isfinite(dm) and np.isfinite(dh)):
                patterns.append("missing")
            elif abs(dm) >= min_5mc_diff and abs(dh) >= min_5hmc_diff:
                patterns.append("concordant" if (dm * dh > 0) else "reciprocal")
            elif abs(dm) >= min_5mc_diff:
                patterns.append("5mc_only")
            elif abs(dh) >= min_5hmc_diff:
                patterns.append("5hmc_only")
            else:
                patterns.append("minor")

        out = pl.DataFrame(
            {
                "chrom": reg_df["chrom"],
                "start": reg_df["start"].cast(pl.Int64),
                "end": reg_df["end"].cast(pl.Int64),
                "mean_5mc_case": m_case,
                "mean_5mc_control": m_ctrl,
                "diff_5mc": diff_m,
                "mean_5hmc_case": h_case,
                "mean_5hmc_control": h_ctrl,
                "diff_5hmc": diff_h,
                "diff_total_mod": diff_tot,
                "hmc_share_case": hmc_share_case,
                "hmc_share_control": hmc_share_ctrl,
                "pattern": patterns,
            }
        )
    else:
        with np.errstate(all="ignore"):
            m_mean = np.nanmean(beta_m, axis=1)
            h_mean = np.nanmean(beta_h, axis=1)
        tot = m_mean + h_mean
        out = pl.DataFrame(
            {
                "chrom": reg_df["chrom"],
                "start": reg_df["start"].cast(pl.Int64),
                "end": reg_df["end"].cast(pl.Int64),
                "mean_5mc": m_mean,
                "mean_5hmc": h_mean,
                "mean_total_mod": tot,
                "hmc_share": np.where(tot > 0, h_mean / tot, np.nan),
            }
        )

    md_5mc.uns["dmr_5mc_5hmc"] = out
    return out
