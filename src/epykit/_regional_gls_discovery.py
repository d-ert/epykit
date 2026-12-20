"""Precision-weighted local discovery at predefined genomic bandwidths.

Every scale is independently seeded and raw-effect trimmed. Greedy score
competition removes overlapping scale duplicates rather than union-merging
their boundaries. Depth/support weights are approximate precision weights,
not a claim of independent CpGs or an estimated biological covariance.
"""

from __future__ import annotations

import numpy as np
from numba import njit

from ._regional_gls_native import discover_prepared


@njit(cache=True, nogil=True)
def _smooth_tricube(pos, effect, weights, radius, starts, stops):
    smooth = np.zeros(len(pos))
    for segment in range(len(starts)):
        lo, hi = starts[segment], stops[segment]
        left, right = lo, lo
        for j in range(lo, hi):
            while left < hi and pos[left] < pos[j]-radius:
                left += 1
            while right < hi and pos[right] <= pos[j]+radius:
                right += 1
            numerator, denominator = 0.0, 0.0
            for t in range(left, right):
                distance = abs(pos[t]-pos[j])/radius
                kernel = (1.0-distance**3)**3
                weight = kernel*weights[t]
                numerator += weight*effect[t]
                denominator += weight
            if denominator > 0:
                smooth[j] = numerator/denominator
    return smooth


@njit(cache=True, nogil=True)
def _distinct_candidates(bounds, effect, tau):
    n_bounds = len(bounds)
    if n_bounds == 0:
        return np.empty((0, 2), dtype=np.int64)
    scores = np.empty(n_bounds)
    for j in range(n_bounds):
        lo, hi = bounds[j]
        total = 0.0
        for p in range(lo, hi):
            total += effect[p]
        scores[j] = abs(total) - tau * (hi - lo)
    order = np.argsort(scores)[::-1]
    accepted = np.empty_like(bounds)
    occupied = np.zeros(len(effect), dtype=np.uint8)
    count = 0
    for index in order:
        if scores[index] <= 0:
            continue
        lo, hi = bounds[index]
        overlap = False
        for p in range(lo, hi):
            if occupied[p]:
                overlap = True
                break
        if not overlap:
            for p in range(lo, hi):
                occupied[p] = 1
            accepted[count, 0], accepted[count, 1] = lo, hi
            count += 1
    result = accepted[:count]
    return result[np.argsort(result[:, 0])]


def _prepare_segments(pos, min_cpgs, max_gap):
    """Split sorted positions into gap-bounded segments with at least min_cpgs."""
    cuts = np.r_[0, np.flatnonzero(np.diff(pos) > max_gap) + 1, len(pos)]
    sizes = np.diff(cuts)
    keep = sizes >= min_cpgs
    return cuts[:-1][keep], cuts[1:][keep]


def discover_multiscale(pos, effects, precision, window_bp, min_effect, min_cpgs,
                        max_gap, min_length, boundary_min_effect=0.0):
    pos = np.asarray(pos, dtype=np.int64)
    effects, precision = np.asarray(effects, float), np.asarray(precision, float)
    if effects.shape != pos.shape or precision.shape != pos.shape or not np.isfinite(effects).all() or not np.isfinite(precision).all() or np.any(precision <= 0):
        raise ValueError("Kernel effects and positive precision must match genomic coordinates")
    if len(pos) < min_cpgs:
        return np.empty((0, 2), dtype=np.int64)
    starts, stops = _prepare_segments(pos, min_cpgs, max_gap)
    if len(starts) == 0:
        return np.empty((0, 2), dtype=np.int64)
    empty_idx = np.empty(0, dtype=np.int64)
    weights = np.minimum(precision / np.median(precision), 4.0)
    radii = sorted({max(1, window_bp//4), max(1, window_bp//2), window_bp})
    candidates = []
    for radius in radii:
        smooth = _smooth_tricube(pos, effects, weights, radius, starts, stops)
        bounds = discover_prepared(pos, effects, empty_idx, empty_idx, starts, stops, min_effect,
                                   min_cpgs, max_gap, min_length, boundary_min_effect,
                                   smoothed=smooth, boundary_effects=effects)
        if len(bounds):
            candidates.append(bounds)
    if not candidates:
        return np.empty((0, 2), dtype=np.int64)
    tau = .55*min_effect
    return _distinct_candidates(np.concatenate(candidates), effects, tau)
