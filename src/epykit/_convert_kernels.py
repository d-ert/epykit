"""Numba-accelerated kernels for streaming Parquet methylstore ingestion.

All kernels are compiled with ``@njit(cache=True, nogil=True)`` so per-chromosome
validation, CpG dyad merging, and reference-based strand lookup execute in linear
O(N) passes without holding the Python GIL.

Call :func:`_warmup_kernels` once on the main thread before dispatching worker
threads so Numba compilation / cache loading happens safely without concurrent
cold-JIT races.
"""

from __future__ import annotations

import threading
from collections.abc import Callable
from typing import Any

import numpy as np
from numba import njit


def _safe_njit(**kwargs: Any) -> Callable[[Any], Any]:
    """Compile with ``cache=True``, falling back to ``cache=False`` on read-only FS."""

    def _decorator(fn: Any) -> Any:
        try:
            return njit(cache=True, **kwargs)(fn)
        except RuntimeError:
            return njit(cache=False, **kwargs)(fn)

    return _decorator

_STRAND_STAR = np.uint8(ord("*"))
_STRAND_PLUS = np.uint8(ord("+"))
_STRAND_MINUS = np.uint8(ord("-"))
_BASE_C_UPPER = np.uint8(ord("C"))
_BASE_C_LOWER = np.uint8(ord("c"))
_BASE_G_UPPER = np.uint8(ord("G"))
_BASE_G_LOWER = np.uint8(ord("g"))

_WARMUP_LOCK = threading.Lock()
_WARMED_UP = False


@_safe_njit(nogil=True)
def _check_sorted_and_merge_needed(pos: np.ndarray) -> tuple[bool, bool]:
    """Single O(N) pass checking sortedness and whether any gap is <= 1.

    Returns ``(is_sorted, needs_merge)`` without allocating a diff array:

    * ``is_sorted`` is ``True`` iff ``pos[i] >= pos[i - 1]`` for all ``i``.
    * ``needs_merge`` is ``True`` if any adjacent pair has ``pos[i] - pos[i - 1] <= 1``
      (exact duplicate, adjacent CpG dyad, or unsorted pair).

    When ``is_sorted and not needs_merge``, the chromosome already contains
    strictly increasing positions with gap > 1 — no sorting, duplicate
    collapsing, or position-based dyad merging is needed.
    """
    n = len(pos)
    is_sorted = True
    needs_merge = False
    for i in range(1, n):
        d = np.int64(pos[i]) - np.int64(pos[i - 1])
        if d < 0:
            return False, True
        if d <= 1:
            needs_merge = True
    return is_sorted, needs_merge


@_safe_njit(nogil=True)
def _collapse_and_pair_sorted_cpgs(
    pos: np.ndarray,
    n_meth: np.ndarray,
    n_unmeth: np.ndarray,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, int]:
    """Single-pass O(N) duplicate collapsing + greedy ``(p, p + 1)`` dyad pairing.

    Input arrays MUST be sorted by ``pos`` (non-decreasing).

    Pass 1 collapses exact duplicate positions by summing ``n_meth`` and
    ``n_unmeth``. Pass 2 performs greedy left-to-right pairing of consecutive
    positions ``p`` and ``p + 1`` in place, retaining ``p`` as the site
    coordinate and summing both strands' counts.

    Returns ``(out_pos, out_meth, out_unmeth, n_paired)``.
    """
    n = len(pos)
    out_pos = np.empty(n, dtype=np.int32)
    out_meth = np.empty(n, dtype=np.int32)
    out_unmeth = np.empty(n, dtype=np.int32)

    if n == 0:
        return out_pos[:0], out_meth[:0], out_unmeth[:0], 0

    # Pass 1: collapse exact duplicate positions into out_* buffers
    u = 0
    out_pos[0] = pos[0]
    out_meth[0] = n_meth[0]
    out_unmeth[0] = n_unmeth[0]
    for i in range(1, n):
        p = pos[i]
        if p == out_pos[u]:
            out_meth[u] += n_meth[i]
            out_unmeth[u] += n_unmeth[i]
        else:
            u += 1
            out_pos[u] = p
            out_meth[u] = n_meth[i]
            out_unmeth[u] = n_unmeth[i]
    n_unique = u + 1

    # Pass 2: greedy left-to-right (p, p + 1) pairing in-place
    w = 0
    i = 0
    n_paired = 0
    while i < n_unique:
        if i + 1 < n_unique and np.int64(out_pos[i + 1]) == np.int64(out_pos[i]) + 1:
            out_pos[w] = out_pos[i]
            out_meth[w] = out_meth[i] + out_meth[i + 1]
            out_unmeth[w] = out_unmeth[i] + out_unmeth[i + 1]
            n_paired += 1
            i += 2
        else:
            out_pos[w] = out_pos[i]
            out_meth[w] = out_meth[i]
            out_unmeth[w] = out_unmeth[i]
            i += 1
        w += 1

    return out_pos[:w], out_meth[:w], out_unmeth[:w], n_paired


@_safe_njit(nogil=True)
def _infer_strand_from_seq(pos: np.ndarray, seq: np.ndarray) -> tuple[np.ndarray, int]:
    """Infer strand ASCII bytes (``+``/``-``/``*``) from 0-based ``pos`` and ``seq``.

    ``seq`` is a 1D ``uint8`` view of the chromosome ASCII sequence. An empty
    ``seq`` (e.g. chromosome absent from the reference FASTA) yields all ``*``.
    Returns ``(strand_u8, n_minus)``.
    """
    n = len(pos)
    seq_len = len(seq)
    out = np.empty(n, dtype=np.uint8)
    n_minus = 0

    for i in range(n):
        p = pos[i]
        if 0 <= p < seq_len:
            b = seq[p]
            if b == _BASE_C_UPPER or b == _BASE_C_LOWER:
                out[i] = _STRAND_PLUS
            elif b == _BASE_G_UPPER or b == _BASE_G_LOWER:
                out[i] = _STRAND_MINUS
                n_minus += 1
            else:
                out[i] = _STRAND_STAR
        else:
            out[i] = _STRAND_STAR

    return out, n_minus


@_safe_njit(nogil=True)
def _merge_strand_labeled_cpgs(
    pos: np.ndarray,
    strand_u8: np.ndarray,
    n_meth: np.ndarray,
    n_unmeth: np.ndarray,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, int, int, int]:
    """O(N) two-pointer merge of sorted ``+`` and shifted ``-`` (``pos - 1``) sites.

    Input arrays MUST be sorted by ``pos`` (non-decreasing). Since ``pos`` is
    non-decreasing, both the ``+`` subsequence and the ``pos - 1`` shifted
    ``-`` subsequence are already sorted, enabling a single linear merge with
    no hash tables or auxiliary sorts.

    Matches :func:`epykit.convert._merge_cpg_pairs` semantics: rows with
    ``strand == '*'`` are excluded when ``-`` rows are present; exact duplicate
    positions within a strand are summed into the same output site; output is
    sorted by ``pos``.

    Returns ``(out_pos, out_meth, out_unmeth, n_paired, n_unpaired_plus, n_unpaired_minus)``.
    """
    n = len(pos)
    out_pos = np.empty(n, dtype=np.int32)
    out_meth = np.empty(n, dtype=np.int32)
    out_unmeth = np.empty(n, dtype=np.int32)

    # Advance ip to the first '+' and im to the first '-'
    ip = 0
    while ip < n and strand_u8[ip] != _STRAND_PLUS:
        ip += 1
    im = 0
    while im < n and strand_u8[im] != _STRAND_MINUS:
        im += 1

    w = 0
    n_paired = 0
    n_unpaired_plus = 0
    n_unpaired_minus = 0

    while ip < n or im < n:
        if ip < n and im < n:
            pp = np.int64(pos[ip])
            pm = np.int64(pos[im]) - 1
            cur = pp if pp <= pm else pm
        elif ip < n:
            cur = np.int64(pos[ip])
        else:
            cur = np.int64(pos[im]) - 1

        sum_m = np.int32(0)
        sum_u = np.int32(0)
        c_plus = 0
        c_minus = 0

        while ip < n:
            if strand_u8[ip] != _STRAND_PLUS:
                ip += 1
                continue
            if np.int64(pos[ip]) != cur:
                break
            sum_m += n_meth[ip]
            sum_u += n_unmeth[ip]
            c_plus += 1
            ip += 1

        while im < n:
            if strand_u8[im] != _STRAND_MINUS:
                im += 1
                continue
            if np.int64(pos[im]) - 1 != cur:
                break
            sum_m += n_meth[im]
            sum_u += n_unmeth[im]
            c_minus += 1
            im += 1

        out_pos[w] = np.int32(cur)
        out_meth[w] = sum_m
        out_unmeth[w] = sum_u
        w += 1

        if c_plus > 0 and c_minus > 0:
            paired = c_plus if c_plus <= c_minus else c_minus
            n_paired += paired
            if c_plus > paired:
                n_unpaired_plus += c_plus - paired
            if c_minus > paired:
                n_unpaired_minus += c_minus - paired
        elif c_plus > 0:
            n_unpaired_plus += c_plus
        else:
            n_unpaired_minus += c_minus

    return out_pos[:w], out_meth[:w], out_unmeth[:w], n_paired, n_unpaired_plus, n_unpaired_minus


@_safe_njit(nogil=True)
def _collapse_duplicate_positions(
    pos: np.ndarray,
    n_meth: np.ndarray,
    n_unmeth: np.ndarray,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Collapse exact duplicate sorted ``pos`` rows without (p, p + 1) pairing.

    Used for formats that are already strand-combined (e.g., ``bedmethyl`` with
    ``.`` strand from ``modkit pileup --combine-strands``, or PacBio
    ``pb-CpG-tools``), where adjacent positions ``p`` and ``p + 1`` must NOT be
    heuristically merged as a CpG dyad.
    """
    n = len(pos)
    out_pos = np.empty(n, dtype=np.int32)
    out_meth = np.empty(n, dtype=np.int32)
    out_unmeth = np.empty(n, dtype=np.int32)
    if n == 0:
        return out_pos[:0], out_meth[:0], out_unmeth[:0]

    u = 0
    out_pos[0] = pos[0]
    out_meth[0] = n_meth[0]
    out_unmeth[0] = n_unmeth[0]
    for i in range(1, n):
        p = pos[i]
        if p == out_pos[u]:
            out_meth[u] += n_meth[i]
            out_unmeth[u] += n_unmeth[i]
        else:
            u += 1
            out_pos[u] = p
            out_meth[u] = n_meth[i]
            out_unmeth[u] = n_unmeth[i]
    k = u + 1
    return out_pos[:k], out_meth[:k], out_unmeth[:k]


@_safe_njit(nogil=True)
def _collapse_multi_mod_rows(
    pos: np.ndarray,
    strand_u8: np.ndarray,
    n_mod: np.ndarray,
    n_valid_cov: np.ndarray,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Collapse multiple modification-code rows (e.g., ``m`` + ``h``) per ``(pos, strand)``.

    Input arrays MUST be sorted by ``(pos, strand_u8)`` (non-decreasing).

    In ``modkit`` bedMethyl files, rows for ``m`` (5mC) and ``h`` (5hmC) at the
    same ``(chrom, pos, strand)`` share the same ``Nvalid_cov`` denominator.
    Collapsing them sums ``n_mod`` across the selected modification codes,
    retains ``max(n_valid_cov)`` as total coverage, and derives
    ``n_unmeth = max(cov - sum(n_mod), 0)``.

    Returns ``(out_pos, out_strand_u8, out_meth, out_unmeth)``.
    """
    n = len(pos)
    out_pos = np.empty(n, dtype=np.int32)
    out_strand = np.empty(n, dtype=np.uint8)
    out_meth = np.empty(n, dtype=np.int32)
    out_unmeth = np.empty(n, dtype=np.int32)
    if n == 0:
        return out_pos[:0], out_strand[:0], out_meth[:0], out_unmeth[:0]

    u = 0
    cur_pos = pos[0]
    cur_strand = strand_u8[0]
    cur_meth = np.int64(n_mod[0])
    cur_cov = np.int64(n_valid_cov[0])

    for i in range(1, n):
        p = pos[i]
        s = strand_u8[i]
        if p == cur_pos and s == cur_strand:
            cur_meth += np.int64(n_mod[i])
            c = np.int64(n_valid_cov[i])
            if c > cur_cov:
                cur_cov = c
        else:
            out_pos[u] = cur_pos
            out_strand[u] = cur_strand
            out_meth[u] = np.int32(cur_meth)
            rem = cur_cov - cur_meth
            out_unmeth[u] = np.int32(rem if rem > 0 else 0)
            u += 1
            cur_pos = p
            cur_strand = s
            cur_meth = np.int64(n_mod[i])
            cur_cov = np.int64(n_valid_cov[i])

    out_pos[u] = cur_pos
    out_strand[u] = cur_strand
    out_meth[u] = np.int32(cur_meth)
    rem = cur_cov - cur_meth
    out_unmeth[u] = np.int32(rem if rem > 0 else 0)
    k = u + 1
    return out_pos[:k], out_strand[:k], out_meth[:k], out_unmeth[:k]


@_safe_njit(nogil=True)
def _collapse_pos_strand_sum(
    pos: np.ndarray,
    strand_u8: np.ndarray,
    n_meth: np.ndarray,
    n_unmeth: np.ndarray,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Sum ``n_meth`` and ``n_unmeth`` across identical ``(pos, strand_u8)`` rows.

    Input arrays MUST be sorted by ``(pos, strand_u8)`` (non-decreasing).
    Used when combining multiple disjoint input files for the same sample
    (e.g., ONT ``wf-human-variation`` ``hap1 + hap2 + ungrouped`` or multiple
    flowcells).
    """
    n = len(pos)
    out_pos = np.empty(n, dtype=np.int32)
    out_strand = np.empty(n, dtype=np.uint8)
    out_meth = np.empty(n, dtype=np.int32)
    out_unmeth = np.empty(n, dtype=np.int32)
    if n == 0:
        return out_pos[:0], out_strand[:0], out_meth[:0], out_unmeth[:0]

    u = 0
    out_pos[0] = pos[0]
    out_strand[0] = strand_u8[0]
    out_meth[0] = n_meth[0]
    out_unmeth[0] = n_unmeth[0]
    for i in range(1, n):
        p = pos[i]
        s = strand_u8[i]
        if p == out_pos[u] and s == out_strand[u]:
            out_meth[u] += n_meth[i]
            out_unmeth[u] += n_unmeth[i]
        else:
            u += 1
            out_pos[u] = p
            out_strand[u] = s
            out_meth[u] = n_meth[i]
            out_unmeth[u] = n_unmeth[i]
    k = u + 1
    return out_pos[:k], out_strand[:k], out_meth[:k], out_unmeth[:k]


def _warmup_kernels() -> None:
    """Compile or load cached Numba kernels once on the calling thread."""
    global _WARMED_UP
    if _WARMED_UP:
        return
    with _WARMUP_LOCK:
        if _WARMED_UP:
            return
        dummy_i32 = np.empty(0, dtype=np.int32)
        dummy_u8 = np.empty(0, dtype=np.uint8)
        _check_sorted_and_merge_needed(dummy_i32)
        _collapse_and_pair_sorted_cpgs(dummy_i32, dummy_i32, dummy_i32)
        _collapse_duplicate_positions(dummy_i32, dummy_i32, dummy_i32)
        _collapse_multi_mod_rows(dummy_i32, dummy_u8, dummy_i32, dummy_i32)
        _collapse_pos_strand_sum(dummy_i32, dummy_u8, dummy_i32, dummy_i32)
        _infer_strand_from_seq(dummy_i32, dummy_u8)
        _merge_strand_labeled_cpgs(dummy_i32, dummy_u8, dummy_i32, dummy_i32)
        _WARMED_UP = True


__all__ = [
    "_check_sorted_and_merge_needed",
    "_collapse_and_pair_sorted_cpgs",
    "_collapse_duplicate_positions",
    "_collapse_multi_mod_rows",
    "_collapse_pos_strand_sum",
    "_infer_strand_from_seq",
    "_merge_strand_labeled_cpgs",
    "_warmup_kernels",
]
