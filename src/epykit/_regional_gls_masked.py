"""Observed-data CAR/donor GLS through a small residual donor eigensystem.

Locus intercepts are eliminated with one normal-matrix Cholesky per CAR
length, exploiting the banded-plus-arrow sparsity of the observed locus normal
matrix. The residual donor covariance has rank at most S-2, so profiling its
variance needs only O(S) work per evaluation rather than repeated KxK solves.
Missing cells never enter the design, likelihood, or residual degrees of freedom.
"""

from __future__ import annotations

import numpy as np
from numba import njit


@njit(cache=True, nogil=True)
def _car_precision(p, length):
    n = len(p)
    diagonal = np.ones(n)
    off = np.zeros(max(n - 1, 0))
    logdet = 0.0
    if length > 0:
        for j in range(n - 1):
            gap = (p[j + 1] - p[j]) / length
            a, denominator = np.exp(-gap), -np.expm1(-2 * gap)
            diagonal[j] += a * a / denominator
            diagonal[j + 1] += a * a / denominator
            off[j] = -a / denominator
            logdet += np.log(denominator)
    return diagonal, off, logdet


@njit(cache=True, nogil=True)
def _apply_car(diagonal, off, values):
    result = diagonal * values
    for j in range(len(off)):
        result[j] += off[j] * values[j + 1]
        result[j + 1] += off[j] * values[j]
    return result


@njit(cache=True, nogil=True)
def _chol_solve(chol, rhs):
    n, columns = rhs.shape
    result = rhs.copy()
    for col in range(columns):
        for i in range(n):
            for j in range(i):
                result[i, col] -= chol[i, j] * result[j, col]
            result[i, col] /= chol[i, i]
        for i in range(n - 1, -1, -1):
            for j in range(i + 1, n):
                result[i, col] -= chol[j, i] * result[j, col]
            result[i, col] /= chol[i, i]
    return result


@njit(cache=True, nogil=True)
def _donor_products(diagonal, off, donor_residual, qr):
    """Apply the tridiagonal precision once to all contiguous donor columns."""
    donor = np.ascontiguousarray(donor_residual)
    applied = np.empty_like(donor)
    for a in range(len(diagonal)):
        for t in range(donor.shape[1]):
            value = diagonal[a] * donor[a, t]
            if a > 0:
                value += off[a - 1] * donor[a - 1, t]
            if a + 1 < len(diagonal):
                value += off[a] * donor[a + 1, t]
            applied[a, t] = value
    return donor.T @ applied, donor.T @ qr


@njit(cache=True, nogil=True)
def _exact_design_fit(y, h, g, mask):
    """Detect roundoff-zero residuals without a biological variance floor.

    The independent-error observed design has the same column space as every
    positive-definite CAR/donor covariance. Explicit residuals avoid subtracting
    two nearly equal quadratic forms. A 64-ulp relative response tolerance covers
    elementary centering/contrast roundoff and scales with the input response.
    """
    samples, k = y.shape
    means, group_means = np.zeros(k), np.zeros(k)
    numerator, denominator, response_energy = 0.0, 0.0, 0.0
    for j in range(k):
        count = 0
        for s in range(samples):
            if mask[s, j]:
                means[j] += y[s, j] / h[j]
                group_means[j] += g[s]
                count += 1
                response_energy += y[s, j] * y[s, j]
        means[j] /= count
        group_means[j] /= count
        for s in range(samples):
            if mask[s, j]:
                x = h[j] * (g[s] - group_means[j])
                numerator += x * (y[s, j] - h[j] * means[j])
                denominator += x * x
    if denominator <= 0:
        return False  # The likelihood reports the separate identifiability error.
    effect = numerator / denominator
    residual_energy = 0.0
    for j in range(k):
        for s in range(samples):
            if mask[s, j]:
                residual = y[s, j] - h[j] * (means[j] + (g[s] - group_means[j]) * effect)
                residual_energy += residual * residual
    return residual_energy <= (64 * np.finfo(np.float64).eps) ** 2 * response_energy


@njit(cache=True, nogil=True)
def _prepare_masked_layout(p, y, h, g, mask):
    """Precompute length-independent CSR observation layout, identifiability, and bandwidth."""
    samples, k = y.shape
    shared_locus = False
    n_observed = 0
    for j in range(k):
        control_seen = False
        case_seen = False
        for s in range(samples):
            if mask[s, j]:
                n_observed += 1
                if g[s] == 0.0:
                    control_seen = True
                else:
                    case_seen = True
        if control_seen and case_seen:
            shared_locus = True
    if not shared_locus:
        raise ValueError("Observed regional treatment contrast is not identifiable")
    df = n_observed - k - 1
    if df <= 0:
        raise ValueError("Observed regional design has no residual degrees of freedom")

    offsets = np.empty(samples + 1, dtype=np.int64)
    loci = np.empty(n_observed, dtype=np.int64)
    obs_h = np.empty(n_observed, dtype=np.float64)
    obs_y = np.empty(n_observed, dtype=np.float64)
    obs_gaps = np.empty(n_observed, dtype=np.float64)

    pos_idx = 0
    max_bw = 0
    max_sample_obs = 0
    for s in range(samples):
        offsets[s] = pos_idx
        prev_j = -1
        for j in range(k):
            if mask[s, j]:
                if prev_j >= 0:
                    obs_gaps[pos_idx - 1] = p[j] - p[prev_j]
                    diff = j - prev_j
                    if diff > max_bw:
                        max_bw = diff
                loci[pos_idx] = j
                obs_h[pos_idx] = h[j]
                obs_y[pos_idx] = y[s, j]
                prev_j = j
                pos_idx += 1
        sample_len = pos_idx - offsets[s]
        if sample_len > max_sample_obs:
            max_sample_obs = sample_len
        if sample_len > 0:
            obs_gaps[pos_idx - 1] = 0.0
    offsets[samples] = pos_idx
    median_sqrt = np.sqrt(np.median(h * h))
    return (
        offsets,
        loci,
        obs_h,
        obs_y,
        obs_gaps,
        max_bw,
        max_sample_obs,
        median_sqrt,
        df,
        samples,
        k,
    )


@njit(cache=True, nogil=True)
def _banded_arrow_factor_solve(band, bw, border, d_scalar, rhs):
    """Exact Cholesky factorization and solve of [[A, b], [b', d]] where A has bandwidth bw.

    Modifies ``band`` and ``rhs`` in place. Returns ``(logdet_normal, treatment_variance)``.
    """
    k = band.shape[0]
    n_cols = rhs.shape[1]

    # 1. Lower banded Cholesky of A (in place in band)
    for i in range(k):
        j_start = i - bw if i > bw else 0
        for j in range(j_start, i):
            s = band[i, i - j]
            for m in range(j_start, j):
                s -= band[i, i - m] * band[j, j - m]
            band[i, i - j] = s / band[j, 0]
        s = band[i, 0]
        d_max = i - j_start
        for d in range(1, d_max + 1):
            v = band[i, d]
            s -= v * v
        if s <= 0.0:
            raise ValueError("Normal matrix is not positive definite")
        band[i, 0] = np.sqrt(s)

    # 2. Solve L_A * ell = border and compute Schur scalar alpha
    ell = np.empty(k, dtype=np.float64)
    ell_norm_sq = 0.0
    logdet_half = 0.0
    for i in range(k):
        diag_i = band[i, 0]
        logdet_half += np.log(diag_i)
        s = border[i]
        d_max = bw if i > bw else i
        for d in range(1, d_max + 1):
            s -= band[i, d] * ell[i - d]
        val = s / diag_i
        ell[i] = val
        ell_norm_sq += val * val

    alpha_sq = d_scalar - ell_norm_sq
    if alpha_sq <= 0.0:
        raise ValueError("Normal matrix is not positive definite")
    alpha = np.sqrt(alpha_sq)
    logdet_normal = 2.0 * (logdet_half + np.log(alpha))
    treatment_variance = 1.0 / alpha_sq

    # 3. Forward solve L * Y = rhs
    for i in range(k):
        inv_diag = 1.0 / band[i, 0]
        d_max = bw if i > bw else i
        for col in range(n_cols):
            s = rhs[i, col]
            for d in range(1, d_max + 1):
                s -= band[i, d] * rhs[i - d, col]
            rhs[i, col] = s * inv_diag
    inv_alpha = 1.0 / alpha
    for col in range(n_cols):
        s = rhs[k, col]
        for i in range(k):
            s -= ell[i] * rhs[i, col]
        rhs[k, col] = s * inv_alpha

    # 4. Back solve L^T * X = Y
    for col in range(n_cols):
        rhs[k, col] *= inv_alpha
    for i in range(k):
        ei = ell[i]
        for col in range(n_cols):
            rhs[i, col] -= ei * rhs[k, col]
    for i in range(k - 1, -1, -1):
        inv_diag = 1.0 / band[i, 0]
        r_end = i + bw + 1
        if r_end > k:
            r_end = k
        for col in range(n_cols):
            s = rhs[i, col]
            for r in range(i + 1, r_end):
                s -= band[r, r - i] * rhs[r, col]
            rhs[i, col] = s * inv_diag

    return logdet_normal, treatment_variance


@njit(cache=True, nogil=True)
def _compute_car_buffers(offsets, obs_gaps, samples, length):
    n_observed = offsets[samples]
    diag_buf = np.ones(n_observed, dtype=np.float64)
    off_buf = np.zeros(n_observed, dtype=np.float64)
    logdet = 0.0
    if length > 0.0:
        inv_length = 1.0 / length
        for s in range(samples):
            start = offsets[s]
            stop = offsets[s + 1]
            for idx in range(start, stop - 1):
                gap = obs_gaps[idx] * inv_length
                a = np.exp(-gap)
                denominator = -np.expm1(-2.0 * gap)
                aa_den = a * a / denominator
                diag_buf[idx] += aa_den
                diag_buf[idx + 1] += aa_den
                off_buf[idx] = -a / denominator
                logdet += np.log(denominator)
    return diag_buf, off_buf, logdet


@njit(cache=True, nogil=True)
def _jacobi_eigh(mat):
    """Pure-Numba cyclic Jacobi eigensolver for small symmetric matrices (thread-safe, no LAPACK)."""
    n = mat.shape[0]
    a = mat.copy()
    v = np.eye(n, dtype=np.float64)
    for _ in range(60):
        diag_scale = 0.0
        max_off = 0.0
        for p in range(n):
            ap = abs(a[p, p])
            if ap > diag_scale:
                diag_scale = ap
        for p in range(n - 1):
            for q in range(p + 1, n):
                apq = abs(a[p, q])
                if apq > max_off:
                    max_off = apq
        thresh = 1e-15 * max(diag_scale, 1e-300)
        if max_off <= thresh:
            break
        for p in range(n - 1):
            for q in range(p + 1, n):
                apq = a[p, q]
                if abs(apq) <= thresh:
                    continue
                app = a[p, p]
                aqq = a[q, q]
                tau = (aqq - app) / (2.0 * apq)
                if tau >= 0.0:
                    t = 1.0 / (tau + np.sqrt(1.0 + tau * tau))
                else:
                    t = -1.0 / (-tau + np.sqrt(1.0 + tau * tau))
                c = 1.0 / np.sqrt(1.0 + t * t)
                s = t * c
                a[p, p] = app - t * apq
                a[q, q] = aqq + t * apq
                a[p, q] = 0.0
                a[q, p] = 0.0
                for r in range(n):
                    if r != p and r != q:
                        arp = a[r, p]
                        arq = a[r, q]
                        a[r, p] = c * arp - s * arq
                        a[p, r] = a[r, p]
                        a[r, q] = s * arp + c * arq
                        a[q, r] = a[r, q]
                for r in range(n):
                    vrp = v[r, p]
                    vrq = v[r, q]
                    v[r, p] = c * vrp - s * vrq
                    v[r, q] = s * vrp + c * vrq
    w = np.empty(n, dtype=np.float64)
    for i in range(n):
        w[i] = a[i, i]
    return w, v


@njit(cache=True, nogil=True)
def _solve_normal_banded(
    offsets, loci, obs_h, obs_y, diag_buf, off_buf, g, inv_median_sqrt, samples, k, bw
):
    band = np.zeros((k, bw + 1), dtype=np.float64)
    border = np.zeros(k, dtype=np.float64)
    rhs = np.zeros((k + 1, samples + 1), dtype=np.float64)
    d_scalar = 0.0
    for s in range(samples):
        start = offsets[s]
        stop = offsets[s + 1]
        if stop == start:
            continue
        gs = g[s]
        information = 0.0
        response = 0.0
        for idx in range(start, stop):
            j = loci[idx]
            hj = obs_h[idx]
            yj = obs_y[idx]
            dj = diag_buf[idx]
            qh_a = dj * hj
            qy_a = dj * yj
            if bw > 0:
                if idx > start:
                    om = off_buf[idx - 1]
                    qh_a += om * obs_h[idx - 1]
                    qy_a += om * obs_y[idx - 1]
                if idx + 1 < stop:
                    op = off_buf[idx]
                    qh_a += op * obs_h[idx + 1]
                    qy_a += op * obs_y[idx + 1]
                    next_locus = loci[idx + 1]
                    band[next_locus, next_locus - j] += hj * obs_h[idx + 1] * op
            band[j, 0] += hj * hj * dj
            if gs != 0.0:
                border[j] += gs * hj * qh_a
            rhs[j, 0] += hj * qy_a
            rhs[j, s + 1] += hj * qh_a * inv_median_sqrt
            information += hj * qh_a
            response += hj * qy_a
        if gs != 0.0:
            d_scalar += gs * gs * information
            rhs[k, 0] += gs * response
            rhs[k, s + 1] += gs * information * inv_median_sqrt
    logdet_normal, treatment_variance = _banded_arrow_factor_solve(
        band, bw, border, d_scalar, rhs
    )
    return rhs, logdet_normal, treatment_variance


@njit(cache=True, nogil=True)
def _accumulate_donor_quadratics(
    offsets,
    loci,
    obs_h,
    obs_y,
    diag_buf,
    off_buf,
    g,
    beta0,
    donor_coefficients,
    inv_median_sqrt,
    max_sample_obs,
    samples,
    k,
):
    donor_gram = np.zeros((samples, samples), dtype=np.float64)
    donor_response = np.zeros(samples, dtype=np.float64)
    residual = np.empty(max_sample_obs, dtype=np.float64)
    donor_residual = np.empty((max_sample_obs, samples), dtype=np.float64)
    qr = np.empty(max_sample_obs, dtype=np.float64)
    donor_k = donor_coefficients[k, :]
    rss0 = 0.0

    for s in range(samples):
        start = offsets[s]
        stop = offsets[s + 1]
        n_s = stop - start
        if n_s == 0:
            continue
        gs = g[s]
        gs_beta_k = gs * beta0[k]
        for a in range(n_s):
            idx = start + a
            j = loci[idx]
            hj = obs_h[idx]
            residual[a] = obs_y[idx] - hj * (beta0[j] + gs_beta_k)
            for t in range(samples):
                val = -donor_coefficients[j, t] - gs * donor_k[t]
                if s == t:
                    val += inv_median_sqrt
                donor_residual[a, t] = hj * val

        for a in range(n_s):
            idx = start + a
            da = diag_buf[idx]
            qra = da * residual[a]
            if a > 0:
                qra += off_buf[idx - 1] * residual[a - 1]
            if a + 1 < n_s:
                qra += off_buf[idx] * residual[a + 1]
            qr[a] = qra
            rss0 += residual[a] * qra

        for a in range(n_s):
            idx = start + a
            da = diag_buf[idx]
            om = off_buf[idx - 1] if a > 0 else 0.0
            op = off_buf[idx] if a + 1 < n_s else 0.0
            qra = qr[a]
            for t in range(samples):
                donor_response[t] += donor_residual[a, t] * qra
                qd_t = da * donor_residual[a, t]
                if a > 0:
                    qd_t += om * donor_residual[a - 1, t]
                if a + 1 < n_s:
                    qd_t += op * donor_residual[a + 1, t]
                for t1 in range(t + 1):
                    donor_gram[t1, t] += donor_residual[a, t1] * qd_t

    for t1 in range(samples):
        for t2 in range(t1 + 1, samples):
            donor_gram[t2, t1] = donor_gram[t1, t2]
    return donor_gram, donor_response, rss0


@njit(cache=True, nogil=True)
def _spectral_prepare_from_layout(layout, g, length):
    (
        offsets,
        loci,
        obs_h,
        obs_y,
        obs_gaps,
        max_bw,
        max_sample_obs,
        median_sqrt,
        df,
        samples,
        k,
    ) = layout

    diag_buf, off_buf, logdet = _compute_car_buffers(offsets, obs_gaps, samples, length)
    bw = max_bw if length > 0.0 else 0
    inv_median_sqrt = 1.0 / median_sqrt

    solved, logdet_normal, treatment_variance = _solve_normal_banded(
        offsets, loci, obs_h, obs_y, diag_buf, off_buf, g, inv_median_sqrt, samples, k, bw
    )
    logdet += logdet_normal

    beta0 = solved[:, 0]
    donor_coefficients = solved[:, 1 : samples + 1]
    donor_gram, donor_response, rss0 = _accumulate_donor_quadratics(
        offsets,
        loci,
        obs_h,
        obs_y,
        diag_buf,
        off_buf,
        g,
        beta0,
        donor_coefficients,
        inv_median_sqrt,
        max_sample_obs,
        samples,
        k,
    )

    if samples <= 32:
        eigenvalues, vectors = _jacobi_eigh(donor_gram)
    else:
        eigenvalues, vectors = np.linalg.eigh(donor_gram)
    tolerance = 1e-10 * max(1.0, np.max(np.abs(eigenvalues)))
    for t in range(samples):
        if eigenvalues[t] < -tolerance:
            raise ValueError("Residual donor information is not positive semidefinite")
        if eigenvalues[t] < tolerance:
            eigenvalues[t] = 0.0
    z = np.empty(samples, dtype=np.float64)
    weights = np.empty(samples, dtype=np.float64)
    donor_k = donor_coefficients[k, :]
    energy = np.zeros(samples, dtype=np.float64)
    energy_sum = 0.0
    for t in range(samples):
        zt = 0.0
        wt = 0.0
        for s in range(samples):
            v_st = vectors[s, t]
            zt += v_st * donor_response[s]
            wt += donor_k[s] * v_st
        weights[t] = wt
        if eigenvalues[t] > 0.0:
            z[t] = zt
            et = zt * zt / eigenvalues[t]
            energy[t] = et
            energy_sum += et
        else:
            z[t] = 0.0
    perpendicular = rss0 - energy_sum
    if perpendicular < -1e-8 * max(rss0, 1.0):
        raise ValueError("Residual spectral energy exceeds observed residual sum")
    perpendicular = max(perpendicular, 0.0)
    return eigenvalues, z, weights, energy, perpendicular, beta0[k], treatment_variance, logdet, df


@njit(cache=True, nogil=True)
def _spectral_prepare(p, y, h, g, mask, length):
    layout = _prepare_masked_layout(p, y, h, g, mask)
    return _spectral_prepare_from_layout(layout, g, length)


@njit(cache=True, nogil=True)
def _spectral_evaluate(prepared, c):
    eigenvalues, z, weights, energy, perpendicular, beta0, base_variance, logdet, df = prepared
    ratio = c / (1.0 - c)
    rss = perpendicular
    effect, variance, determinant = beta0, base_variance, logdet
    for t in range(len(eigenvalues)):
        denominator = 1.0 + ratio * eigenvalues[t]
        rss += energy[t] / denominator
        effect -= weights[t] * ratio * z[t] / denominator
        # Confounded donor modes (lambda=0) still contribute to coefficient
        # variance, even though the restricted likelihood cannot see them.
        variance += weights[t] * weights[t] * ratio / denominator
        determinant += np.log1p(ratio * eigenvalues[t])
    if rss <= 0 or variance <= 0:
        return np.inf, effect, np.nan
    return df * np.log(rss / df) + determinant, effect, np.sqrt(rss / df * variance)


@njit(cache=True, nogil=True)
def _donor_golden(prepared, left, right):
    golden = 0.6180339887498949
    a, b = right - golden * (right - left), left + golden * (right - left)
    fa, ea, sa = _spectral_evaluate(prepared, a)
    fb, eb, sb = _spectral_evaluate(prepared, b)
    for _ in range(48):
        if right - left < 1e-8:
            break
        if fa < fb:
            right, b, fb, eb, sb = b, a, fa, ea, sa
            a = right - golden * (right - left)
            fa, ea, sa = _spectral_evaluate(prepared, a)
        else:
            left, a, fa, ea, sa = a, b, fb, eb, sb
            b = left + golden * (right - left)
            fb, eb, sb = _spectral_evaluate(prepared, b)
    if fa < fb:
        return a, fa, ea, sa
    return b, fb, eb, sb


@njit(cache=True, nogil=True)
def _profile_masked_prepared(prepared):
    fractions = np.linspace(0.0, 0.98, 9)
    objectives = np.empty(len(fractions))
    best, effect, se = _spectral_evaluate(prepared, 0.0)
    best_c = 0.0
    objectives[0] = best
    for j in range(1, len(fractions)):
        value, ee, ss = _spectral_evaluate(prepared, fractions[j])
        objectives[j] = value
        if value < best:
            best, best_c, effect, se = value, fractions[j], ee, ss
    for j in range(len(fractions)):
        left, right = max(0, j - 1), min(len(fractions) - 1, j + 1)
        if objectives[j] <= objectives[left] and objectives[j] <= objectives[right]:
            c, value, ee, ss = _donor_golden(prepared, fractions[left], fractions[right])
            if value < best:
                best, best_c, effect, se = value, c, ee, ss
    return best, best_c, effect, se


@njit(cache=True, nogil=True)
def _profile_masked_layout(layout, g, length):
    prepared = _spectral_prepare_from_layout(layout, g, length)
    return _profile_masked_prepared(prepared)


@njit(cache=True, nogil=True)
def _profile_masked(p, y, h, g, mask, length):
    layout = _prepare_masked_layout(p, y, h, g, mask)
    return _profile_masked_layout(layout, g, length)


@njit(cache=True, nogil=True)
def _length_golden_layout(layout, g, left, right):
    golden = 0.6180339887498949
    a, b = right - golden * (right - left), left + golden * (right - left)
    fa, ca, ea, sa = _profile_masked_layout(layout, g, np.exp(a))
    fb, cb, eb, sb = _profile_masked_layout(layout, g, np.exp(b))
    for _ in range(36):
        if right - left < 1e-6:
            break
        if fa < fb:
            right, b, fb, cb, eb, sb = b, a, fa, ca, ea, sa
            a = right - golden * (right - left)
            fa, ca, ea, sa = _profile_masked_layout(layout, g, np.exp(a))
        else:
            left, a, fa, ca, ea, sa = a, b, fb, cb, eb, sb
            b = left + golden * (right - left)
            fb, cb, eb, sb = _profile_masked_layout(layout, g, np.exp(b))
    if fa < fb:
        return np.exp(a), fa, ca, ea, sa
    return np.exp(b), fb, cb, eb, sb


@njit(cache=True, nogil=True)
def _fit_masked(p, y, h, g, mask):
    if _exact_design_fit(y, h, g, mask):
        return 0.0, 0.0, np.nan, np.nan, np.inf
    layout = _prepare_masked_layout(p, y, h, g, mask)
    best, c, effect, se = _profile_masked_layout(layout, g, 0.0)
    best_length = 0.0
    grid = np.linspace(np.log(0.1), np.log(10000.0), 17)
    objectives = np.empty(len(grid))
    for j in range(len(grid)):
        length = np.exp(grid[j])
        value, cc, ee, ss = _profile_masked_layout(layout, g, length)
        objectives[j] = value
        if value < best:
            best, best_length, c, effect, se = value, length, cc, ee, ss
    for j in range(1, len(grid) - 1):
        if objectives[j] < objectives[j - 1] and objectives[j] < objectives[j + 1]:
            length, value, cc, ee, ss = _length_golden_layout(
                layout, g, grid[j - 1], grid[j + 1]
            )
            if value < best:
                best, best_length, c, effect, se = value, length, cc, ee, ss
    return best_length, c, effect, se, best
