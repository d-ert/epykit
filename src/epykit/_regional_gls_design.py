"""Paired (within-donor sign-flip) and covariate-adjusted (Freedman-Lane) spatial GLS.

Extends :mod:`epykit._regional_gls` to:

1. **Paired designs** (``empirical_strata="donor"``): exact 1:1 matched pairs
   (e.g., tumor vs. matched normal, or trio-phased ``hap1`` vs. ``hap2`` across
   ``D >= 3`` donors). Differencing within each donor eliminates all donor-locus
   baselines exactly, leaving ``D`` independent spatial difference profiles
   calibrated by exact within-donor sign-flip permutations (``2^D`` group,
   fitted once per complementary ``(w, -w)`` orbit). Supports both complete
   and partial pair coverage via exact block-diagonal observed-data REML.

2. **Covariate / formula designs** (``design="~ treatment + age + batch"`` or
   ``covariates=["age", "batch"]``): projects out the reduced nuisance design
   matrix ``Z`` (rank ``p``) via an orthonormal complement basis ``U`` of shape
   ``(S, S - p)``. Because ``U'U = I_{S-p}``, the transformed profiles
   ``Y_eff = U' Y_h`` remain independent with the exact same spatial CAR +
   biological sample-offset covariance and analytical O(K) donor-REML. Null
   calibration replays full discovery + REML under Freedman-Lane residual
   permutations ``Y_eff^{(pi)} = (U' P_pi U) Y_eff``.

Unpaired two-group calls (no ``empirical_strata``, ``design``, or ``covariates``)
continue to execute the untouched core path in :mod:`epykit._regional_gls`.
"""

from __future__ import annotations

import logging
from itertools import product
from pathlib import Path

import numpy as np
import polars as pl
from numba import prange

from ._convert_kernels import _safe_njit

logger = logging.getLogger(__name__)


# ---------------------------------------------------------------------------
# Numba O(K) analytical REML kernels for orthogonal subspace / paired profiles
# ---------------------------------------------------------------------------


@_safe_njit(nogil=True)
def _prepare_subspace(y_eff: np.ndarray, h: np.ndarray, x_eff: np.ndarray):
    m_dim, k = y_eff.shape
    gram = 0.0
    for i in range(m_dim):
        gram += x_eff[i] * x_eff[i]
    diagonal = np.zeros(k)
    adjacent = np.zeros(k - 1)
    contrast = np.zeros(k)
    for i in range(m_dim):
        xi = x_eff[i]
        for j in range(k):
            v = y_eff[i, j]
            diagonal[j] += v * v
            contrast[j] += xi * v
            if j + 1 < k:
                adjacent[j] += v * y_eff[i, j + 1]
    median_depth = float(np.median(h * h))
    return diagonal, adjacent, contrast, gram, median_depth


@_safe_njit(nogil=True)
def _components_subspace(
    p: np.ndarray,
    y_eff: np.ndarray,
    h: np.ndarray,
    length: float,
    diagonal: np.ndarray,
    adjacent: np.ndarray,
    contrast: np.ndarray,
    gram: float,
):
    m_dim, k = y_eff.shape
    diag = np.ones(k)
    off = np.zeros(k - 1)
    logdet = 0.0
    for j in range(k - 1):
        if length == 0.0:
            a, den = 0.0, 1.0
        else:
            gap = (p[j + 1] - p[j]) / length
            a, den = np.exp(-gap), -np.expm1(-2.0 * gap)
        diag[j] += a * a / den
        diag[j + 1] += a * a / den
        off[j] = -a / den
        logdet += np.log(den)
    qh = diag * h
    for j in range(k - 1):
        qh[j] += off[j] * h[j + 1]
        qh[j + 1] += off[j] * h[j]
    information = np.dot(h, qh)
    total = np.dot(diag, diagonal) + 2.0 * np.dot(off, adjacent)
    projected = 0.0
    for i in range(m_dim):
        b = 0.0
        for j in range(k):
            b += y_eff[i, j] * qh[j]
        projected += b * b / information
    effect = np.dot(contrast, qh) / (gram * information)
    donor = projected - gram * information * effect * effect
    perpendicular = total - projected
    tol = 1e-10 * max(total, 1.0)
    if donor < -tol or perpendicular < -tol or information <= 0.0:
        return np.nan, np.nan, np.nan, np.nan, np.nan
    return information, max(perpendicular, 0.0), max(donor, 0.0), effect, logdet


@_safe_njit(nogil=True)
def _profile_subspace(p: np.ndarray, y_eff: np.ndarray, h: np.ndarray, length: float, prepared):
    diagonal, adjacent, contrast, gram, median_depth = prepared
    t, sp, sd, effect, logdet = _components_subspace(
        p, y_eff, h, length, diagonal, adjacent, contrast, gram
    )
    m_dim, k = y_eff.shape
    dfp = m_dim * (k - 1)
    dfd = m_dim - 1
    if not np.isfinite(t) or dfd <= 0 or dfp <= 0:
        return np.inf, 0.0, effect, np.nan
    if sp <= 0.0:
        c = 0.98 if sd > 0.0 else 0.0
    else:
        ratio = (sd / dfd) / (sp / dfp)
        c = min(0.98, (ratio - 1.0) / (ratio - 1.0 + t / median_depth)) if ratio > 1.0 else 0.0
    a = 1.0 - c
    b = a + c * t / median_depth
    rss = sp / a + sd / b
    df = dfp + dfd
    if rss <= 0.0 or not np.isfinite(rss):
        return np.inf, c, effect, np.nan
    value = (
        df * np.log(rss / df)
        + m_dim * logdet
        + dfp * np.log(a)
        + dfd * np.log(b)
        + np.log(t)
    )
    se = np.sqrt((rss / df) / (gram * t / b))
    return value, c, effect, se


@_safe_njit(nogil=True)
def _golden_subspace(p: np.ndarray, y_eff: np.ndarray, h: np.ndarray, prepared, left: float, right: float) -> float:
    golden = 0.6180339887498949
    a = right - golden * (right - left)
    b = left + golden * (right - left)
    fa = _profile_subspace(p, y_eff, h, np.exp(a), prepared)[0]
    fb = _profile_subspace(p, y_eff, h, np.exp(b), prepared)[0]
    for _ in range(48):
        if right - left < 1e-7:
            break
        if fa < fb:
            right, b, fb = b, a, fa
            a = right - golden * (right - left)
            fa = _profile_subspace(p, y_eff, h, np.exp(a), prepared)[0]
        else:
            left, a, fa = a, b, fb
            b = left + golden * (right - left)
            fb = _profile_subspace(p, y_eff, h, np.exp(b), prepared)[0]
    return a if fa < fb else b


@_safe_njit(nogil=True)
def _fit_subspace(p: np.ndarray, y_eff: np.ndarray, h: np.ndarray, x_eff: np.ndarray):
    prepared = _prepare_subspace(y_eff, h, x_eff)
    if prepared[3] <= 1e-12:
        return 0.0, 0.0, np.nan, np.nan, np.inf
    best, c, effect, se = _profile_subspace(p, y_eff, h, 0.0, prepared)
    best_length = 0.0
    grid = np.linspace(np.log(0.1), np.log(10000.0), 17)
    values = np.empty(len(grid))
    for j in range(len(grid)):
        length = np.exp(grid[j])
        value, cc, ee, ss = _profile_subspace(p, y_eff, h, length, prepared)
        values[j] = value
        if value < best:
            best, best_length, c, effect, se = value, length, cc, ee, ss
    for j in range(1, len(grid) - 1):
        if values[j] < values[j - 1] and values[j] < values[j + 1]:
            length = np.exp(_golden_subspace(p, y_eff, h, prepared, grid[j - 1], grid[j + 1]))
            value, cc, ee, ss = _profile_subspace(p, y_eff, h, length, prepared)
            if value < best:
                best, best_length, c, effect, se = value, length, cc, ee, ss
    return best_length, c, effect, se, best


# ---------------------------------------------------------------------------
# Exact block-diagonal observed-data REML for partially-observed paired regions
# ---------------------------------------------------------------------------


@_safe_njit(nogil=True)
def _pair_car_summary(p: np.ndarray, y_eff: np.ndarray, h: np.ndarray, mask: np.ndarray, length: float):
    """Per-donor O(K_d) CAR inverse sufficient statistics for fixed ``length``."""
    d_cnt, k = y_eff.shape
    t_arr = np.zeros(d_cnt)
    s_arr = np.zeros(d_cnt)
    r_arr = np.zeros(d_cnt)
    ld_arr = np.zeros(d_cnt)
    kd_arr = np.zeros(d_cnt, dtype=np.int64)

    for d in range(d_cnt):
        cnt = 0
        for j in range(k):
            if mask[d, j]:
                cnt += 1
        kd_arr[d] = cnt
        if cnt == 0:
            continue
        if cnt == 1:
            for j in range(k):
                if mask[d, j]:
                    hj = h[j]
                    yj = y_eff[d, j]
                    t_arr[d] = hj * hj
                    s_arr[d] = hj * yj
                    r_arr[d] = yj * yj
                    break
            continue

        pos_d = np.empty(cnt)
        h_d = np.empty(cnt)
        y_d = np.empty(cnt)
        idx = 0
        for j in range(k):
            if mask[d, j]:
                pos_d[idx] = p[j]
                h_d[idx] = h[j]
                y_d[idx] = y_eff[d, j]
                idx += 1

        diag = np.ones(cnt)
        off = np.zeros(cnt - 1)
        logdet = 0.0
        for j in range(cnt - 1):
            if length == 0.0:
                a, den = 0.0, 1.0
            else:
                gap = (pos_d[j + 1] - pos_d[j]) / length
                a, den = np.exp(-gap), -np.expm1(-2.0 * gap)
            diag[j] += a * a / den
            diag[j + 1] += a * a / den
            off[j] = -a / den
            logdet += np.log(den)

        qh = diag * h_d
        qy = diag * y_d
        for j in range(cnt - 1):
            qh[j] += off[j] * h_d[j + 1]
            qh[j + 1] += off[j] * h_d[j]
            qy[j] += off[j] * y_d[j + 1]
            qy[j + 1] += off[j] * y_d[j]

        t_arr[d] = np.dot(h_d, qh)
        s_arr[d] = np.dot(y_d, qh)
        r_arr[d] = np.dot(y_d, qy)
        ld_arr[d] = logdet

    return t_arr, s_arr, r_arr, ld_arr, kd_arr


@_safe_njit(nogil=True)
def _eval_paired_masked_c(
    t_arr: np.ndarray,
    s_arr: np.ndarray,
    r_arr: np.ndarray,
    ld_arr: np.ndarray,
    kd_arr: np.ndarray,
    w: np.ndarray,
    median_depth: float,
    c: float,
):
    a = 1.0 - c
    info = 0.0
    rhs = 0.0
    quad = 0.0
    logdet_sum = 0.0
    total_obs = 0
    for d in range(len(kd_arr)):
        kd = kd_arr[d]
        if kd <= 0:
            continue
        td = t_arr[d]
        sd = s_arr[d]
        rd = r_arr[d]
        bd = a + c * td / median_depth
        if td <= 0.0 or bd <= 0.0:
            return np.inf, np.nan, np.nan
        proj_d = (sd * sd) / td
        perp_d = max(rd - proj_d, 0.0)
        info += td / bd
        rhs += w[d] * sd / bd
        quad += perp_d / a + proj_d / bd
        logdet_sum += ld_arr[d] + (kd - 1) * np.log(a) + np.log(bd)
        total_obs += kd
    df = total_obs - 1
    if df <= 0 or info <= 0.0:
        return np.inf, np.nan, np.nan
    effect = rhs / info
    rss = quad - rhs * effect
    if rss <= 0.0 or not np.isfinite(rss):
        return np.inf, effect, np.nan
    val = df * np.log(rss / df) + logdet_sum + np.log(info)
    se = np.sqrt((rss / df) / info)
    return val, effect, se


@_safe_njit(nogil=True)
def _profile_paired_masked(
    p: np.ndarray,
    y_eff: np.ndarray,
    h: np.ndarray,
    w: np.ndarray,
    mask: np.ndarray,
    length: float,
    median_depth: float,
):
    t_arr, s_arr, r_arr, ld_arr, kd_arr = _pair_car_summary(p, y_eff, h, mask, length)
    # Coarse grid + golden-section refinement over c in [0, 0.98]
    c_grid = np.array([0.0, 0.02, 0.06, 0.15, 0.30, 0.50, 0.72, 0.88, 0.98])
    best_val = np.inf
    best_c = 0.0
    best_eff = np.nan
    best_se = np.nan
    vals = np.empty(len(c_grid))
    for i in range(len(c_grid)):
        v, eff, se = _eval_paired_masked_c(
            t_arr, s_arr, r_arr, ld_arr, kd_arr, w, median_depth, c_grid[i]
        )
        vals[i] = v
        if v < best_val:
            best_val, best_c, best_eff, best_se = v, c_grid[i], eff, se
    golden = 0.6180339887498949
    for i in range(len(c_grid)):
        if vals[i] == best_val:
            lo = c_grid[i - 1] if i > 0 else 0.0
            hi = c_grid[i + 1] if i + 1 < len(c_grid) else 0.98
            a = hi - golden * (hi - lo)
            b = lo + golden * (hi - lo)
            fa = _eval_paired_masked_c(t_arr, s_arr, r_arr, ld_arr, kd_arr, w, median_depth, a)[0]
            fb = _eval_paired_masked_c(t_arr, s_arr, r_arr, ld_arr, kd_arr, w, median_depth, b)[0]
            for _ in range(32):
                if hi - lo < 1e-6:
                    break
                if fa < fb:
                    hi, b, fb = b, a, fa
                    a = hi - golden * (hi - lo)
                    fa = _eval_paired_masked_c(t_arr, s_arr, r_arr, ld_arr, kd_arr, w, median_depth, a)[0]
                else:
                    lo, a, fa = a, b, fb
                    b = lo + golden * (hi - lo)
                    fb = _eval_paired_masked_c(t_arr, s_arr, r_arr, ld_arr, kd_arr, w, median_depth, b)[0]
            c_opt = a if fa < fb else b
            v, eff, se = _eval_paired_masked_c(
                t_arr, s_arr, r_arr, ld_arr, kd_arr, w, median_depth, c_opt
            )
            if v < best_val:
                best_val, best_c, best_eff, best_se = v, c_opt, eff, se
            break
    return best_val, best_c, best_eff, best_se


@_safe_njit(nogil=True)
def _fit_paired_masked(
    p: np.ndarray,
    y_eff: np.ndarray,
    h: np.ndarray,
    w: np.ndarray,
    mask: np.ndarray,
):
    median_depth = float(np.median(h * h))
    best, c, effect, se = _profile_paired_masked(p, y_eff, h, w, mask, 0.0, median_depth)
    best_length = 0.0
    grid = np.linspace(np.log(0.1), np.log(10000.0), 17)
    values = np.empty(len(grid))
    for j in range(len(grid)):
        length = np.exp(grid[j])
        value, cc, ee, ss = _profile_paired_masked(p, y_eff, h, w, mask, length, median_depth)
        values[j] = value
        if value < best:
            best, best_length, c, effect, se = value, length, cc, ee, ss
    golden = 0.6180339887498949
    for j in range(1, len(grid) - 1):
        if values[j] < values[j - 1] and values[j] < values[j + 1]:
            lo, hi = grid[j - 1], grid[j + 1]
            a = hi - golden * (hi - lo)
            b = lo + golden * (hi - lo)
            fa = _profile_paired_masked(p, y_eff, h, w, mask, np.exp(a), median_depth)[0]
            fb = _profile_paired_masked(p, y_eff, h, w, mask, np.exp(b), median_depth)[0]
            for _ in range(36):
                if hi - lo < 1e-6:
                    break
                if fa < fb:
                    hi, b, fb = b, a, fa
                    a = hi - golden * (hi - lo)
                    fa = _profile_paired_masked(p, y_eff, h, w, mask, np.exp(a), median_depth)[0]
                else:
                    lo, a, fa = a, b, fb
                    b = lo + golden * (hi - lo)
                    fb = _profile_paired_masked(p, y_eff, h, w, mask, np.exp(b), median_depth)[0]
            length = np.exp(a if fa < fb else b)
            value, cc, ee, ss = _profile_paired_masked(p, y_eff, h, w, mask, length, median_depth)
            if value < best:
                best, best_length, c, effect, se = value, length, cc, ee, ss
    return best_length, c, effect, se, best


@_safe_njit(parallel=True)
def _batch_subspace_parallel(
    pos: np.ndarray,
    y_eff: np.ndarray,
    h: np.ndarray,
    x_eff: np.ndarray,
    bounds: np.ndarray,
    mask: np.ndarray,
    use_mask: bool,
) -> np.ndarray:
    n_reg = len(bounds)
    out = np.empty((n_reg, 5), dtype=np.float64)
    for r in prange(n_reg):
        lo, hi = bounds[r, 0], bounds[r, 1]
        sub_p = pos[lo:hi]
        sub_y = y_eff[:, lo:hi]
        sub_h = h[lo:hi]
        if use_mask:
            sub_m = mask[:, lo:hi]
            if sub_m.all():
                l_val, c_val, eff, se, obj = _fit_subspace(sub_p, sub_y, sub_h, x_eff)
            else:
                l_val, c_val, eff, se, obj = _fit_paired_masked(sub_p, sub_y, sub_h, x_eff, sub_m)
        else:
            l_val, c_val, eff, se, obj = _fit_subspace(sub_p, sub_y, sub_h, x_eff)
        out[r, 0] = l_val
        out[r, 1] = c_val
        out[r, 2] = eff
        out[r, 3] = se
        out[r, 4] = obj
    return out


@_safe_njit(nogil=True)
def _batch_subspace_serial(
    pos: np.ndarray,
    y_eff: np.ndarray,
    h: np.ndarray,
    x_eff: np.ndarray,
    bounds: np.ndarray,
    mask: np.ndarray,
    use_mask: bool,
) -> np.ndarray:
    n_reg = len(bounds)
    out = np.empty((n_reg, 5), dtype=np.float64)
    for r in range(n_reg):
        lo, hi = bounds[r, 0], bounds[r, 1]
        sub_p = pos[lo:hi]
        sub_y = y_eff[:, lo:hi]
        sub_h = h[lo:hi]
        if use_mask:
            sub_m = mask[:, lo:hi]
            if sub_m.all():
                l_val, c_val, eff, se, obj = _fit_subspace(sub_p, sub_y, sub_h, x_eff)
            else:
                l_val, c_val, eff, se, obj = _fit_paired_masked(sub_p, sub_y, sub_h, x_eff, sub_m)
        else:
            l_val, c_val, eff, se, obj = _fit_subspace(sub_p, sub_y, sub_h, x_eff)
        out[r, 0] = l_val
        out[r, 1] = c_val
        out[r, 2] = eff
        out[r, 3] = se
        out[r, 4] = obj
    return out


def fit_subspace_regions(
    pos: np.ndarray,
    y_eff: np.ndarray,
    h: np.ndarray,
    x_eff: np.ndarray,
    bounds: np.ndarray,
    *,
    obs_mask: np.ndarray | None = None,
    workers: int | None = None,
) -> np.ndarray:
    """Batch-fit paired or covariate-orthogonalised regions with O(K) REML."""
    bounds_arr = np.asarray(bounds, dtype=np.int64).reshape(-1, 2)
    if len(bounds_arr) == 0:
        return np.empty((0, 5), dtype=np.float64)
    p_arr = np.ascontiguousarray(pos, dtype=np.float64)
    y_arr = np.ascontiguousarray(y_eff, dtype=np.float64)
    h_arr = np.ascontiguousarray(h, dtype=np.float64)
    x_arr = np.ascontiguousarray(x_eff, dtype=np.float64)
    use_mask = obs_mask is not None and not bool(np.all(obs_mask))
    mask_arr = (
        np.ascontiguousarray(obs_mask, dtype=np.bool_)
        if use_mask
        else np.empty((0, 0), dtype=np.bool_)
    )
    if (workers is not None and workers <= 1) or len(bounds_arr) < 16:
        return _batch_subspace_serial(p_arr, y_arr, h_arr, x_arr, bounds_arr, mask_arr, use_mask)
    return _batch_subspace_parallel(p_arr, y_arr, h_arr, x_arr, bounds_arr, mask_arr, use_mask)


# ---------------------------------------------------------------------------
# Exact sign-flip & Freedman-Lane permutation generators
# ---------------------------------------------------------------------------


def paired_sign_assignments(
    n_pairs: int,
    n_perm: int,
    seed: int,
) -> tuple[list[np.ndarray], list[tuple[int, float]], int]:
    """Generate within-donor sign-flip assignments in ``{-1, +1}^D``.

    Excludes the observed all-``+1`` vector and its all-``-1`` mirror, and
    collapses complementary ``(w, -w)`` pairs into a single representative fit
    while retaining both scans in the empirical null pool.

    Returns ``(representatives, scan_map, total_generated)``.
    """
    if n_pairs < 3:
        raise ValueError(
            f"Paired regional_gls requires at least 3 matched donor pairs (got {n_pairs}). "
            "With D < 3 pairs, the sign-flip randomization group has <= 2 non-self/mirror scans."
        )
    if n_perm < 2:
        raise ValueError("n_perm must be >= 2")

    total_space = 1 << n_pairs
    # Enumerate canonical half-space (first sign = +1) when small enough
    if n_pairs <= 14:
        half_orbits = [
            np.array([1, *rest], dtype=np.float64)
            for rest in product((-1, 1), repeat=n_pairs - 1)
            if not all(v == 1 for v in rest)
        ]
        if n_perm >= total_space:
            selected_orbits = half_orbits
            total_generated = total_space
        else:
            # Sample from the full space including observed/mirror so n_perm semantics match unpaired
            n_orbits = max(1, min(len(half_orbits), (n_perm + 1) // 2))
            rng = np.random.default_rng(seed)
            pick = sorted(rng.choice(len(half_orbits), size=n_orbits, replace=False).tolist())
            selected_orbits = [half_orbits[i] for i in pick]
            total_generated = min(total_space, n_orbits * 2 + 2)
    else:
        rng = np.random.default_rng(seed)
        n_orbits = max(1, (n_perm + 1) // 2)
        seen: set[tuple[int, ...]] = {tuple([1] * n_pairs)}
        selected_orbits = []
        while len(selected_orbits) < n_orbits:
            rest = rng.choice([-1, 1], size=n_pairs - 1).tolist()
            key = (1, *rest)
            if key not in seen:
                seen.add(key)
                selected_orbits.append(np.array(key, dtype=np.float64))
        total_generated = n_orbits * 2 + 2

    scan_map: list[tuple[int, float]] = []
    for idx in range(len(selected_orbits)):
        scan_map.append((idx, 1.0))
        scan_map.append((idx, -1.0))
    return selected_orbits, scan_map, total_generated


def freeman_lane_permutations(
    u_basis: np.ndarray,
    x_eff: np.ndarray,
    n_perm: int,
    seed: int,
) -> tuple[list[np.ndarray], int]:
    """Generate Freedman-Lane residual permutations ``Q_pi = U' P_pi U``.

    Excludes the identity permutation and any permutation whose projected
    contrast ``Q_pi' x_eff`` is collinear with ``+/- x_eff``.
    """
    n_samples = u_basis.shape[0]
    if n_perm < 2:
        raise ValueError("n_perm must be >= 2")
    rng = np.random.default_rng(seed)
    x_norm = float(np.linalg.norm(x_eff))
    q_mats: list[np.ndarray] = []
    seen: set[tuple[int, ...]] = {tuple(range(n_samples))}
    max_attempts = max(500, n_perm * 50)
    attempts = 0
    excluded_self_mirror = 1  # identity

    while len(q_mats) < n_perm and attempts < max_attempts:
        attempts += 1
        perm = tuple(rng.permutation(n_samples).tolist())
        if perm in seen:
            continue
        seen.add(perm)
        q_pi = u_basis.T @ u_basis[list(perm), :]
        proj_x = q_pi.T @ x_eff
        proj_norm = float(np.linalg.norm(proj_x))
        if proj_norm <= 1e-10:
            continue
        cos_sim = abs(float(np.dot(proj_x, x_eff))) / (proj_norm * x_norm)
        if cos_sim > 1.0 - 1e-7:
            excluded_self_mirror += 1
            continue
        q_mats.append(np.ascontiguousarray(q_pi, dtype=np.float64))

    if not q_mats:
        raise ValueError(
            "Could not generate non-trivial Freedman-Lane permutations for this design; "
            "increase sample size or reduce covariate dimensionality."
        )
    return q_mats, excluded_self_mirror


# ---------------------------------------------------------------------------
# Shared store loader & discovery helpers
# ---------------------------------------------------------------------------


def _resolve_chroms(root: Path, samples: list[str], chromosomes, canonical_only: bool) -> list[str]:
    if not root.is_dir() or any(not (root / f"sample={s}").is_dir() for s in samples):
        raise ValueError(
            "Regional count store must contain each sample partition; use md.store from ingestion"
        )
    available = {
        p.name.removeprefix("chrom=")
        for sample in samples
        for p in (root / f"sample={sample}").glob("chrom=*")
    }
    if not available:
        raise ValueError("Regional count store contains no chromosome partitions")
    chroms = sorted(available if chromosomes is None else set(chromosomes))
    if set(chroms) - available:
        raise ValueError("Requested chromosome is absent from count store")
    if canonical_only:
        canonical = {f"chr{x}" for x in [*range(1, 23), "X", "Y", "M", "MT"]}
        chroms = [c for c in chroms if c in canonical]
    return chroms


def _load_chrom_counts(
    root: Path, samples: list[str], chrom: str, min_total_obs: int
) -> tuple[np.ndarray, np.ndarray, np.ndarray] | None:
    frames = []
    for sample in samples:
        sample_dir = root / f"sample={sample}" / f"chrom={chrom}"
        parts = sorted(sample_dir.glob("*.parquet"))
        if not parts:
            frames.append(
                pl.DataFrame(schema={"pos": pl.Int64, "N_meth": pl.Int64, "coverage": pl.Int64})
            )
            continue
        frame = (
            pl.scan_parquet(str(sample_dir / "*.parquet"))
            .select(["pos", "N_meth", "coverage"])
            .filter(pl.col("coverage") > 0)
            .with_columns(pl.all().cast(pl.Int64))
            .collect()
        )
        if frame["pos"].n_unique() != len(frame):
            raise ValueError(f"Duplicate CpG coordinates in {sample}/{chrom}")
        frames.append(frame)

    renamed = [
        f.rename({"N_meth": f"m_{i}", "coverage": f"n_{i}"}) for i, f in enumerate(frames)
    ]
    res = renamed[0]
    for f in renamed[1:]:
        res = res.join(f, on="pos", how="full", coalesce=True)
    m_cols = [f"m_{i}" for i in range(len(samples))]
    n_cols = [f"n_{i}" for i in range(len(samples))]
    res = res.with_columns([pl.col(c).fill_null(0) for c in m_cols + n_cols])
    res = res.filter(pl.sum_horizontal([pl.col(c) > 0 for c in n_cols]) >= min_total_obs).sort("pos")
    if len(res) == 0:
        return None
    pos = res["pos"].to_numpy()
    m = res.select(m_cols).to_numpy().astype(np.float64)
    n = res.select(n_cols).to_numpy().astype(np.float64)
    return pos, m, n


def _discover_effect_vector(
    pos: np.ndarray,
    effects: np.ndarray,
    precision: np.ndarray,
    window_bp: int,
    min_cpgs: int,
    max_gap: int,
    min_length: int,
    min_effect: float,
    boundary: float,
    discovery_method: str,
) -> np.ndarray:
    if len(pos) < min_cpgs:
        return np.empty((0, 2), dtype=np.int64)
    if discovery_method == "precision_multiscale":
        from ._regional_gls_discovery import discover_multiscale

        return discover_multiscale(
            pos, effects, precision, window_bp, min_effect, min_cpgs, max_gap, min_length, boundary
        )
    from ._regional_gls_native import discover_prepared, prepare_discovery

    left, right, seg_starts, seg_stops = prepare_discovery(pos, window_bp, min_cpgs, max_gap)
    return discover_prepared(
        pos, effects, left, right, seg_starts, seg_stops, min_effect, min_cpgs, max_gap, min_length, boundary,
        boundary_effects=effects,
    )


def _assemble_regional_output(
    observed: list[dict],
    null_scans: list[list[float]],
    *,
    observed_copies: int,
    calibration: str,
    selection_method: str,
    q_cutoff: float | None,
    extra_meta: dict,
):
    from ._regional_gls import _attach_maximum_scores, calibrate_regions

    selection_column = "maxT_pvalue" if selection_method == "max_t" else "combined_qvalue"
    observed, meta = calibrate_regions(observed, null_scans, correction=calibration)
    _attach_maximum_scores(observed, null_scans, observed_copies, available=True)

    schema = {
        "chrom": pl.String,
        "start": pl.Int64,
        "end": pl.Int64,
        "n_cpgs": pl.Int64,
        "mean_meth_diff": pl.Float64,
        "effect_transformed": pl.Float64,
        "statistic": pl.Float64,
        "residual_df": pl.Int64,
        "length_scale": pl.Float64,
        "donor_fraction": pl.Float64,
        "standard_error": pl.Float64,
        "n_case": pl.Int64,
        "n_control": pl.Int64,
        "combined_pvalue": pl.Float64,
        "combined_qvalue": pl.Float64,
        "maxT_pvalue": pl.Float64,
        "dmr_type": pl.String,
    }
    all_regions = pl.DataFrame(observed, schema=schema) if observed else pl.DataFrame(schema=schema)
    result = (
        all_regions
        if q_cutoff is None
        else all_regions.filter(pl.col(selection_column) <= q_cutoff)
    )
    meta.update(extra_meta)
    return result, all_regions, meta


# ---------------------------------------------------------------------------
# 1. Paired regional_gls (exact within-donor differencing + sign flips)
# ---------------------------------------------------------------------------


def _resolve_matched_pairs(md, strata_col: str) -> tuple[list[tuple[str, str]], list[str]]:
    """Extract 1:1 matched ``(control_id, treatment_id)`` pairs from ``md.obs``."""
    obs = md.obs
    if strata_col not in obs.columns:
        raise ValueError(f"empirical_strata column {strata_col!r} not found in md.obs")
    if "treatment" not in obs.columns:
        raise ValueError("Paired regional_gls requires a binary 'treatment' column in md.obs")

    ctrl_set = set(md.control_ids)
    trt_set = set(md.treatment_ids)
    by_stratum: dict[object, tuple[list[str], list[str]]] = {}
    for row in obs.iter_rows(named=True):
        sid = str(row["sample_id"])
        st = row[strata_col]
        if st is None:
            raise ValueError(f"Sample {sid!r} has null value in empirical_strata={strata_col!r}")
        entry = by_stratum.setdefault(st, ([], []))
        if sid in ctrl_set:
            entry[0].append(sid)
        elif sid in trt_set:
            entry[1].append(sid)

    pairs: list[tuple[str, str]] = []
    strata_names: list[str] = []
    for st in sorted(by_stratum, key=str):
        ctrls, trts = by_stratum[st]
        if len(ctrls) != 1 or len(trts) != 1:
            raise ValueError(
                f"Paired regional_gls requires exactly 1 control and 1 treatment sample per "
                f"stratum; stratum {st!r} has {len(ctrls)} control and {len(trts)} treatment."
            )
        pairs.append((ctrls[0], trts[0]))
        strata_names.append(str(st))
    if len(pairs) < 3:
        raise ValueError(
            f"Paired regional_gls requires at least 3 matched donor pairs (got {len(pairs)})."
        )
    return pairs, strata_names


def run_regional_gls_paired(
    md,
    *,
    strata_col: str,
    chromosomes=None,
    canonical_only: bool = False,
    window_bp: int = 500,
    min_cpgs: int = 3,
    max_gap: int = 500,
    min_length: int = 50,
    min_effect: float = 0.1,
    boundary_min_effect: float | None = None,
    n_perm: int = 20,
    seed: int = 42,
    q_cutoff: float | None = 0.05,
    calibration: str = "permutation_fdp",
    discovery_method: str = "precision_multiscale",
    selection_method: str = "experimental_fdp",
    workers: int | None = None,
):
    """Run paired within-donor regional_gls with exact sign-flip calibration."""
    from ._regional_gls_native import _row_positive_median, resolve_workers

    pairs, strata_names = _resolve_matched_pairs(md, strata_col)
    n_pairs = len(pairs)
    # Ordered sample list: [ctrl_0, trt_0, ctrl_1, trt_1, ...]
    samples = [sid for pair in pairs for sid in pair]
    root = Path(md.store)
    chroms = _resolve_chroms(root, samples, chromosomes, canonical_only)

    representatives, scan_map, total_generated = paired_sign_assignments(n_pairs, n_perm, seed)
    eff_workers = resolve_workers(workers)
    b_eff = 0.0 if boundary_min_effect is None else float(boundary_min_effect)
    min_pairs_obs = max(2, int(np.ceil(0.5 * n_pairs)))
    w_obs = np.ones(n_pairs, dtype=np.float64)

    observed: list[dict] = []
    null_scans: list[list[float]] = [[] for _ in scan_map]
    common_support: dict[str, int] = {}

    for chrom in chroms:
        loaded = _load_chrom_counts(root, samples, chrom, min_total_obs=min_pairs_obs * 2)
        if loaded is None:
            common_support[chrom] = 0
            continue
        pos, m, n = loaded
        # Split into paired (K, D) arrays
        m_ctrl, n_ctrl = m[:, 0::2], n[:, 0::2]
        m_trt, n_trt = m[:, 1::2], n[:, 1::2]
        pair_valid = (n_ctrl > 0) & (n_trt > 0)  # (K, D)
        n_obs_pairs = pair_valid.sum(axis=1)
        keep = n_obs_pairs >= min_pairs_obs
        if int(keep.sum()) < min_cpgs:
            common_support[chrom] = int(keep.sum())
            continue

        pos = pos[keep]
        m_ctrl, n_ctrl = m_ctrl[keep], n_ctrl[keep]
        m_trt, n_trt = m_trt[keep], n_trt[keep]
        pair_valid = pair_valid[keep]
        n_obs_pairs_f = pair_valid.sum(axis=1).astype(np.float64)
        common_support[chrom] = len(pos)

        nc_safe = np.where(pair_valid, n_ctrl, 1.0)
        nt_safe = np.where(pair_valid, n_trt, 1.0)
        mc_safe = np.where(pair_valid, m_ctrl, 0.0)
        mt_safe = np.where(pair_valid, m_trt, 0.0)

        y_ctrl = np.arcsin(2.0 * (mc_safe + 0.05) / (nc_safe + 0.1) - 1.0)
        y_trt = np.arcsin(2.0 * (mt_safe + 0.05) / (nt_safe + 0.1) - 1.0)
        # Paired arcsin differences: (D, K)
        dy = np.where(pair_valid, y_trt - y_ctrl, 0.0).T
        dbeta = np.where(pair_valid, mt_safe / nt_safe - mc_safe / nc_safe, 0.0)  # (K, D)

        # Harmonic effective depth per observed pair at each CpG
        n_eff_pair = np.where(pair_valid, 2.0 * nc_safe * nt_safe / (nc_safe + nt_safe), 0.0)
        depth_med = _row_positive_median(n_eff_pair, pair_valid)
        h_full = np.sqrt(np.maximum(depth_med, 1.0))
        y_eff = dy * h_full  # (D, K)
        mask_t = pair_valid.T  # (D, K)
        precision = h_full * h_full * n_obs_pairs_f

        # Observed discovery + fit
        raw_obs = (dbeta @ w_obs) / n_obs_pairs_f
        obs_bounds = _discover_effect_vector(
            pos, raw_obs, precision, window_bp, min_cpgs, max_gap, min_length,
            min_effect, b_eff, discovery_method,
        )
        if len(obs_bounds) > 0:
            fits = fit_subspace_regions(
                pos, y_eff, h_full, w_obs, obs_bounds, obs_mask=mask_t, workers=eff_workers
            )
            for (lo, hi), (length, frac, eff, se, _obj) in zip(obs_bounds, fits, strict=True):
                if not np.isfinite(eff) or not np.isfinite(se) or se <= 0:
                    continue
                mean_diff = float(raw_obs[lo:hi].mean())
                observed.append(
                    dict(
                        chrom=chrom,
                        start=int(pos[lo]),
                        end=int(pos[hi - 1]) + 1,
                        n_cpgs=int(hi - lo),
                        mean_meth_diff=mean_diff,
                        effect_transformed=float(eff),
                        statistic=float(eff / se),
                        residual_df=int(mask_t[:, lo:hi].sum() - 1),
                        length_scale=float(length),
                        donor_fraction=float(frac),
                        standard_error=float(se),
                        n_case=n_pairs,
                        n_control=n_pairs,
                        dmr_type="hyper" if mean_diff > 0 else ("hypo" if mean_diff < 0 else "mixed"),
                    )
                )

        # Replay discovery + REML for each complementary sign-flip orbit
        rep_scores: list[np.ndarray] = []
        for w_rep in representatives:
            raw_rep = (dbeta @ w_rep) / n_obs_pairs_f
            rep_bounds = _discover_effect_vector(
                pos, raw_rep, precision, window_bp, min_cpgs, max_gap, min_length,
                min_effect, b_eff, discovery_method,
            )
            if len(rep_bounds) == 0:
                rep_scores.append(np.empty(0, dtype=np.float64))
                continue
            rep_fits = fit_subspace_regions(
                pos, y_eff, h_full, w_rep, rep_bounds, obs_mask=mask_t, workers=eff_workers
            )
            valid_scores = rep_fits[:, 2] / rep_fits[:, 3]
            rep_scores.append(valid_scores[np.isfinite(valid_scores)])

        for j, (orb_idx, sign) in enumerate(scan_map):
            null_scans[j].extend(float(v) for v in (sign * rep_scores[orb_idx]))

    return _assemble_regional_output(
        observed,
        null_scans,
        observed_copies=max(1, total_generated - len(scan_map)),
        calibration=calibration,
        selection_method=selection_method,
        q_cutoff=q_cutoff,
        extra_meta=dict(
            method="regional_gls",
            design_mode="paired",
            empirical_strata=strata_col,
            n_pairs=n_pairs,
            strata=strata_names,
            unique_null_fits=len(representatives),
            chromosomes=chroms,
            common_cpgs=common_support,
            discovery_method=discovery_method,
            window_bp=window_bp,
            min_cpgs=min_cpgs,
            dis_merge_bp=max_gap,
            minlen_bp=min_length,
            min_abs_meth_diff=min_effect,
            perm_seed=seed,
            requested_permutations=n_perm,
            min_mean_qvalue=q_cutoff,
            selection_method=selection_method,
            selection_column="maxT_pvalue" if selection_method == "max_t" else "combined_qvalue",
            covariance="paired-difference-CAR-plus-donor-heterogeneity-REML",
        ),
    )


# ---------------------------------------------------------------------------
# 2. Covariate / formula regional_gls (orthonormal subspace + Freedman-Lane)
# ---------------------------------------------------------------------------


def run_regional_gls_covariate(
    md,
    *,
    design: str | None = None,
    covariates: list[str] | None = None,
    treatment_col: str = "treatment",
    chromosomes=None,
    canonical_only: bool = False,
    window_bp: int = 500,
    min_cpgs: int = 3,
    max_gap: int = 500,
    min_length: int = 50,
    min_effect: float = 0.1,
    boundary_min_effect: float | None = None,
    n_perm: int = 20,
    seed: int = 42,
    q_cutoff: float | None = 0.05,
    calibration: str = "permutation_fdp",
    discovery_method: str = "precision_multiscale",
    selection_method: str = "experimental_fdp",
    workers: int | None = None,
):
    """Run covariate-adjusted regional_gls with orthonormal subspace REML + Freedman-Lane."""
    from ._glm import build_design
    from ._regional_gls_native import _row_positive_median, resolve_workers

    samples = md.obs.get_column("sample_id").to_list()
    if len(samples) != len(set(samples)):
        raise ValueError("Regional GLS requires unique biological sample IDs")
    if covariates:
        missing_cov = [c for c in covariates if c not in md.obs.columns]
        if missing_cov:
            raise ValueError(
                f"Covariate column(s) {missing_cov} not found in md.obs (available: {md.obs.columns})"
            )

    x_full, x_reduced, coef_idx, term_names, formula_used = build_design(
        md.obs,
        samples,
        formula=design,
        covariates=covariates,
        treatment_col=treatment_col,
        require_treatment_col=True,
    )
    if x_reduced is None:
        raise ValueError("Covariate regional_gls requires a reduced nuisance design matrix")

    n_samples = len(samples)
    rank_z = int(np.linalg.matrix_rank(x_reduced))
    m_dim = n_samples - rank_z
    if m_dim < 3:
        raise ValueError(
            f"Covariate regional_gls requires at least 3 residual sample degrees of freedom "
            f"(n_samples - rank(Z) >= 3); got n_samples={n_samples}, rank(Z)={rank_z} (df={m_dim})."
        )

    # Full QR of reduced design Z: columns [rank_z:] form orthonormal basis U of col(Z)^perp
    q_full, _ = np.linalg.qr(x_reduced, mode="complete")
    u_basis = np.ascontiguousarray(q_full[:, rank_z:], dtype=np.float64)  # (S, M)
    x_target = np.asarray(x_full[:, coef_idx], dtype=np.float64)
    x_eff = np.ascontiguousarray(u_basis.T @ x_target, dtype=np.float64)  # (M,)
    gram = float(np.dot(x_eff, x_eff))
    if gram <= 1e-10:
        raise ValueError(
            f"Target column {treatment_col!r} is collinear with nuisance covariates in {formula_used!r}."
        )

    root = Path(md.store)
    chroms = _resolve_chroms(root, samples, chromosomes, canonical_only)
    q_perms, excluded_self_mirror = freeman_lane_permutations(u_basis, x_eff, n_perm, seed)
    eff_workers = resolve_workers(workers)
    b_eff = 0.0 if boundary_min_effect is None else float(boundary_min_effect)

    n_case = int(np.sum(x_target > 0.5)) if set(np.unique(x_target)) <= {0.0, 1.0} else n_samples
    n_control = n_samples - n_case if set(np.unique(x_target)) <= {0.0, 1.0} else 0

    observed: list[dict] = []
    null_scans: list[list[float]] = [[] for _ in q_perms]
    common_support: dict[str, int] = {}

    for chrom in chroms:
        # Complete-sample support preserves exact U'U = I_M orthogonality across the chromosome
        loaded = _load_chrom_counts(root, samples, chrom, min_total_obs=n_samples)
        if loaded is None:
            common_support[chrom] = 0
            continue
        pos, m, n = loaded
        if len(pos) < min_cpgs:
            common_support[chrom] = len(pos)
            continue
        common_support[chrom] = len(pos)

        y_raw = np.arcsin(2.0 * (m + 0.05) / (n + 0.1) - 1.0).T  # (S, K)
        beta_t = (m / n).T  # (S, K)
        depth_med = _row_positive_median(n, np.ones(n.shape, dtype=np.bool_))
        h_full = np.sqrt(np.maximum(depth_med, 1.0))

        # Project into the (S - p)-dimensional covariate-free subspace
        y_eff = np.ascontiguousarray((u_basis.T @ y_raw) * h_full, dtype=np.float64)  # (M, K)
        b_eff_mat = np.ascontiguousarray(u_basis.T @ beta_t, dtype=np.float64)  # (M, K)
        precision = h_full * h_full * gram

        # Observed discovery + fit
        raw_obs = (x_eff @ b_eff_mat) / gram
        obs_bounds = _discover_effect_vector(
            pos, raw_obs, precision, window_bp, min_cpgs, max_gap, min_length,
            min_effect, b_eff, discovery_method,
        )
        if len(obs_bounds) > 0:
            fits = fit_subspace_regions(pos, y_eff, h_full, x_eff, obs_bounds, workers=eff_workers)
            for (lo, hi), (length, frac, eff, se, _obj) in zip(obs_bounds, fits, strict=True):
                if not np.isfinite(eff) or not np.isfinite(se) or se <= 0:
                    continue
                mean_diff = float(raw_obs[lo:hi].mean())
                observed.append(
                    dict(
                        chrom=chrom,
                        start=int(pos[lo]),
                        end=int(pos[hi - 1]) + 1,
                        n_cpgs=int(hi - lo),
                        mean_meth_diff=mean_diff,
                        effect_transformed=float(eff),
                        statistic=float(eff / se),
                        residual_df=int(m_dim * (hi - lo) - 1),
                        length_scale=float(length),
                        donor_fraction=float(frac),
                        standard_error=float(se),
                        n_case=n_case,
                        n_control=n_control,
                        dmr_type="hyper" if mean_diff > 0 else ("hypo" if mean_diff < 0 else "mixed"),
                    )
                )

        # Freedman-Lane permuted scans
        for j, q_pi in enumerate(q_perms):
            w_pi = (q_pi.T @ x_eff) / gram
            raw_pi = w_pi @ b_eff_mat
            pi_bounds = _discover_effect_vector(
                pos, raw_pi, precision, window_bp, min_cpgs, max_gap, min_length,
                min_effect, b_eff, discovery_method,
            )
            if len(pi_bounds) == 0:
                continue
            # Pack only candidate CpGs before applying Q_pi (O(n_cand) memory, not O(K))
            lengths = pi_bounds[:, 1] - pi_bounds[:, 0]
            total_cand = int(lengths.sum())
            packed_idx = np.empty(total_cand, dtype=np.int64)
            packed_bounds = np.empty_like(pi_bounds)
            cursor = 0
            for r_idx in range(len(pi_bounds)):
                lo_r, hi_r = int(pi_bounds[r_idx, 0]), int(pi_bounds[r_idx, 1])
                span = hi_r - lo_r
                packed_idx[cursor : cursor + span] = np.arange(lo_r, hi_r, dtype=np.int64)
                packed_bounds[r_idx, 0] = cursor
                packed_bounds[r_idx, 1] = cursor + span
                cursor += span
            y_perm = np.ascontiguousarray(q_pi @ y_eff[:, packed_idx], dtype=np.float64)
            pi_fits = fit_subspace_regions(
                pos[packed_idx], y_perm, h_full[packed_idx], x_eff, packed_bounds, workers=eff_workers
            )
            scores = pi_fits[:, 2] / pi_fits[:, 3]
            null_scans[j].extend(float(v) for v in scores[np.isfinite(scores)])

    return _assemble_regional_output(
        observed,
        null_scans,
        observed_copies=excluded_self_mirror,
        calibration=calibration,
        selection_method=selection_method,
        q_cutoff=q_cutoff,
        extra_meta=dict(
            method="regional_gls",
            design_mode="covariate",
            formula_used=formula_used,
            design_terms=term_names,
            treatment_col=treatment_col,
            nuisance_rank=rank_z,
            subspace_dim=m_dim,
            unique_null_fits=len(q_perms),
            chromosomes=chroms,
            common_cpgs=common_support,
            discovery_method=discovery_method,
            window_bp=window_bp,
            min_cpgs=min_cpgs,
            dis_merge_bp=max_gap,
            minlen_bp=min_length,
            min_abs_meth_diff=min_effect,
            perm_seed=seed,
            requested_permutations=n_perm,
            min_mean_qvalue=q_cutoff,
            selection_method=selection_method,
            selection_column="maxT_pvalue" if selection_method == "max_t" else "combined_qvalue",
            covariance="orthonormal-covariate-subspace-CAR-plus-donor-REML",
            permutation_method="freedman-lane",
        ),
    )
