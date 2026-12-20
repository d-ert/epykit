"""Bismark .cov / MethylDackel .bedGraph -> partitioned Parquet converter.

Coordinate system: the internal methylstore is **0-based** (``pos`` is the
0-based coordinate of the cytosine). Inputs differ in convention:

* Standard Bismark coverage (``.bismark.cov[.gz]`` from
  ``bismark_methylation_extractor`` / ``coverage2cytosine``) is **1-based**:
  each row is a single cytosine with ``start == end``.
* MethylDackel ``.bedGraph`` and the 12-column combined-strand BED are
  **0-based** half-open (``end == start + 1``).

``convert_sample(..., coordinate_base="auto")`` (the default) inspects
``start``/``end`` and shifts 1-based Bismark input by ``-1`` so every source
lands on the same 0-based ``pos``. Pass ``coordinate_base="one_based"`` or
``"zero_based"`` to force the convention. (Quick check: a 0-based file has
``start == end - 1``; a 1-based file has ``start == end``.)

Strand: not present in Bismark merged .cov files. When ``reference_fasta``
is provided, strand is inferred from the reference base; without a
reference it defaults to ``*``.

Streaming architecture: ``convert_sample`` projects only the 4 required input
columns, streams batches via Polars ``collect_batches`` (falling back to a
single ``collect`` on Polars <1.34), detects contiguous chromosome runs via
``chrom.rle()``, filters non-canonical contigs before buffering when
``canonical_only=True``, and overlaps chromosome merging (Numba ``@njit``) +
Zstd Parquet writing on background threads with decompression.
"""

from __future__ import annotations

import logging
import shutil
import tempfile
import threading
from collections.abc import Iterator
from concurrent.futures import Future, ThreadPoolExecutor
from dataclasses import dataclass
from pathlib import Path
from typing import Any

import numpy as np
import polars as pl

from . import _cache
from ._chroms import filter_canonical_logged, is_canonical_chrom
from ._convert_kernels import (
    _check_sorted_and_merge_needed,
    _collapse_and_pair_sorted_cpgs,
    _infer_strand_from_seq,
    _merge_strand_labeled_cpgs,
    _warmup_kernels,
)

RAW_MANIFEST_NAME = ".epykit_raw_manifest.json"

logger = logging.getLogger(__name__)

# Bumped to 2 when the Bismark .cov 1-based coordinate fix (C1) landed.
# Stores written under manifest_version < 2 may carry +1-shifted positions
# for real (1-based) Bismark .cov input, so they fail _can_reuse_sample and
# are rebuilt under the corrected, coordinate-aware converter.
_MANIFEST_VERSION = 2

# Bismark .cov column order. MethylDackel's extract --mergeContext output
# uses the same six columns (chrom, start, end, percent, M, U) but prepends
# a single ``track type="bedGraph" ...`` header line. _FORMAT_SKIP_ROWS
# encodes that difference so a polars scan_csv can ingest both without
# format-specific parsing logic.
_COV_COLUMNS = ["chrom", "start", "end", "methyl_percent", "N_meth", "N_unmeth"]

_COV_SCHEMA: dict[str, type[pl.DataType]] = {
    "chrom": pl.Utf8,
    "start": pl.Int32,
    "end": pl.Int32,
    "methyl_percent": pl.Float32,
    "N_meth": pl.Int32,
    "N_unmeth": pl.Int32,
}

_FORMAT_SKIP_ROWS: dict[str, int] = {
    "bismark": 0,
    "methyldackel": 1,
    # 12-col methylation BED (strand-collapsed CpG dyad summary)
    # Layout: chrom, start, end, fwd_M, fwd_T, fwd_%, rev_M, rev_T, rev_%, M, T, %
    "combined_strand_bed": 0,
}


# Wider schema for the 12-col combined-strand BED. We read the full 12
# columns then project to the canonical 4-col streaming layout.
_COMBINED_BED_COLUMNS = [
    "chrom",
    "start",
    "end",
    "fwd_M",
    "fwd_T",
    "fwd_pct",
    "rev_M",
    "rev_T",
    "rev_pct",
    "M",
    "T",
    "methyl_percent",
]
_COMBINED_BED_SCHEMA: dict[str, type[pl.DataType]] = {
    "chrom": pl.Utf8,
    "start": pl.Int32,
    "end": pl.Int32,
    "fwd_M": pl.Int32,
    "fwd_T": pl.Int32,
    "fwd_pct": pl.Float32,
    "rev_M": pl.Int32,
    "rev_T": pl.Int32,
    "rev_pct": pl.Float32,
    "M": pl.Int32,
    "T": pl.Int32,
    "methyl_percent": pl.Float32,
}

_STRAND_U8_TO_UTF8: dict[int, str] = {
    ord("+"): "+",
    ord("-"): "-",
    ord("*"): "*",
}

_STRAND_UTF8_TO_U8: dict[str, int] = {
    "+": ord("+"),
    "-": ord("-"),
    "*": ord("*"),
}

# Soft row ceiling for deferred buffers on adversarial interleaved files
# before spilling to staged Parquet and re-merging on reappearance.
_DEFERRED_ROW_LIMIT = 4_000_000


# Manifest helpers


@dataclass(frozen=True)
class _SampleManifest:
    sample_name: str
    source: dict[str, object]
    chroms: list[str]
    row_group_size: int
    format: str = "bismark"
    coordinate_base: str = "auto"  # requested convention
    resolved_coordinate_base: str = "zero_based"  # convention actually applied
    canonical_only: bool = False  # ingestion filter that shaped the partition set
    merge_strands: bool = True  # whether CpG dyads were merged at conversion time


_file_signature = _cache.file_signature
_load_json = _cache.load_json
_write_json = _cache.write_json
_sample_dir = _cache.sample_dir
_expected_chrom_dirs = _cache.expected_chrom_dirs
_sample_is_complete = _cache.sample_is_complete


def _manifest_path(sample_dir: Path) -> Path:
    return sample_dir / RAW_MANIFEST_NAME


def _manifest_payload(manifest: _SampleManifest) -> dict[str, object]:
    return {
        "manifest_version": _MANIFEST_VERSION,
        "sample_name": manifest.sample_name,
        "source": manifest.source,
        "chroms": manifest.chroms,
        "row_group_size": manifest.row_group_size,
        "format": manifest.format,
        "coordinate_base": manifest.coordinate_base,
        "resolved_coordinate_base": manifest.resolved_coordinate_base,
        "canonical_only": manifest.canonical_only,
        "merge_strands": manifest.merge_strands,
    }


def _can_reuse_sample(
    input_path: Path,
    sample_dir: Path,
    row_group_size: int,
    format: str = "bismark",
    coordinate_base: str = "auto",
    canonical_only: bool = False,
    merge_strands: bool = True,
) -> bool:
    manifest = _load_json(_manifest_path(sample_dir))
    if not manifest:
        return False
    # Reject stores written before the coordinate fix (C1): they may carry
    # +1-shifted positions for real 1-based Bismark .cov, so rebuild them.
    if manifest.get("manifest_version") != _MANIFEST_VERSION:
        return False
    if manifest.get("coordinate_base", "auto") != coordinate_base:
        return False
    # The filter decides which chromosome partitions exist on disk, so a
    # different setting means a different store. A manifest written before
    # the key existed was converted unfiltered: reusable for False only.
    if bool(manifest.get("canonical_only", False)) != canonical_only:
        return False
    # Stores written before merge_strands was recorded in the manifest were
    # always converted with merge_strands=True (the previous hard-coded value).
    if bool(manifest.get("merge_strands", True)) != merge_strands:
        return False
    if manifest.get("source") != _file_signature(input_path):
        return False
    if manifest.get("row_group_size") != row_group_size:
        return False
    # Reject cached conversions made under a different source format. The
    # default "bismark" preserves cache compatibility for stores converted
    # before the format key existed.
    if manifest.get("format", "bismark") != format:
        return False
    chroms = manifest.get("chroms")
    if not isinstance(chroms, list) or not all(isinstance(c, str) for c in chroms):
        return False
    return _sample_is_complete(sample_dir, chroms)


def _promote_sample_dir(temp_sample_dir: Path, final_sample_dir: Path) -> None:
    backup_dir = final_sample_dir.with_name(f"{final_sample_dir.name}.bak")
    if backup_dir.exists():
        shutil.rmtree(backup_dir)
    if final_sample_dir.exists():
        final_sample_dir.rename(backup_dir)
    try:
        temp_sample_dir.rename(final_sample_dir)
    except Exception:
        if backup_dir.exists() and not final_sample_dir.exists():
            backup_dir.rename(final_sample_dir)
        raise
    else:
        if backup_dir.exists():
            shutil.rmtree(backup_dir)


# Strand conversion helpers


def _strand_u8_to_series(strand_u8: np.ndarray, name: str = "strand") -> pl.Series:
    """Convert ASCII uint8 strand codes ('+'/'-'/'*') to a Polars Utf8 Series in Rust."""
    return pl.Series(name, strand_u8, dtype=pl.UInt8).replace_strict(
        _STRAND_U8_TO_UTF8, return_dtype=pl.Utf8
    )


def _strand_series_to_u8(series: pl.Series) -> np.ndarray:
    """Convert a Polars Utf8 strand Series to ASCII uint8 codes in Rust."""
    return (
        series.replace_strict(_STRAND_UTF8_TO_U8, default=ord("*"), return_dtype=pl.UInt8)
        .to_numpy()
    )


def _open_fasta(reference_fasta: str) -> Any:
    """Lazily import pyfaidx and open an indexed FASTA."""
    try:
        from pyfaidx import Fasta
    except ImportError as exc:
        raise ImportError(
            "pyfaidx is required for strand inference. Install it with: pip install pyfaidx"
        ) from exc
    return Fasta(reference_fasta, as_raw=True)


def _read_chrom_seq_u8(fasta: Any, chrom: str, lock: threading.Lock | None = None) -> np.ndarray:
    """Read a chromosome sequence from pyfaidx as a 1D uint8 ASCII buffer."""
    try:
        if lock is not None:
            with lock:
                seq_obj = fasta[chrom][:]
        else:
            seq_obj = fasta[chrom][:]
    except (KeyError, IndexError):
        return np.empty(0, dtype=np.uint8)
    seq_bytes = seq_obj.encode("ascii") if isinstance(seq_obj, str) else bytes(seq_obj)
    return np.frombuffer(seq_bytes, dtype=np.uint8)


# CpG strand merging (direct DataFrame helpers, kept fast for direct callers)


def _merge_cpg_pairs(df: pl.DataFrame) -> pl.DataFrame:
    """Merge + and - strand CpG pairs into single sites at the + strand position.

    When Bismark .cov files contain both strands, a CpG dinucleotide appears as:
      - + strand at position N (C position)
      - - strand at position N+1 (G position on reverse strand)

    This function merges them by:
      1. Shifting - strand positions back by 1 (N+1 -> N)
      2. Grouping by (chrom, pos) and summing counts
      3. Setting all merged sites to + strand

    Validates pairing and warns if unpaired sites are found (may indicate
    incomplete bisulfite conversion or quality issues).

    If the input already has strand-merged data (e.g., from bismark2bedGraph),
    this function is a no-op.
    """
    if df.is_empty() or "strand" not in df.columns:
        return df

    if not bool((df["strand"] == "-").any()):
        # No - strand data, already merged or only + strand present
        return df

    _warmup_kernels()
    per_chrom_frames: list[pl.DataFrame] = []
    n_paired_total = 0
    n_unpaired_plus_total = 0
    n_unpaired_minus_total = 0

    for sub in df.partition_by("chrom", maintain_order=True):
        chrom = str(sub["chrom"][0])
        sample_val = str(sub["sample"][0])
        context_val = str(sub["context"][0])

        pos = sub["pos"].to_numpy().astype(np.int32, copy=False)
        n_meth = sub["N_meth"].to_numpy().astype(np.int32, copy=False)
        n_unmeth = sub["N_unmeth"].to_numpy().astype(np.int32, copy=False)
        strand_u8 = _strand_series_to_u8(sub["strand"])

        is_sorted, _ = _check_sorted_and_merge_needed(pos)
        if not is_sorted:
            order = np.argsort(pos, kind="stable")
            pos = pos[order]
            n_meth = n_meth[order]
            n_unmeth = n_unmeth[order]
            strand_u8 = strand_u8[order]

        out_pos, out_meth, out_unmeth, n_p, n_up, n_um = _merge_strand_labeled_cpgs(
            pos, strand_u8, n_meth, n_unmeth
        )
        n_paired_total += n_p
        n_unpaired_plus_total += n_up
        n_unpaired_minus_total += n_um

        if len(out_pos) == 0:
            continue
        out_cov = out_meth + out_unmeth
        n = len(out_pos)
        per_chrom_frames.append(
            pl.DataFrame(
                {
                    "chrom": pl.repeat(chrom, n, dtype=pl.Utf8, eager=True),
                    "pos": pl.Series("pos", out_pos, dtype=pl.Int32),
                    "strand": pl.repeat("+", n, dtype=pl.Utf8, eager=True),
                    "context": pl.repeat(context_val, n, dtype=pl.Utf8, eager=True),
                    "N_meth": pl.Series("N_meth", out_meth, dtype=pl.Int32),
                    "N_unmeth": pl.Series("N_unmeth", out_unmeth, dtype=pl.Int32),
                    "coverage": pl.Series("coverage", out_cov, dtype=pl.Int32),
                    "sample": pl.repeat(sample_val, n, dtype=pl.Utf8, eager=True),
                }
            )
        )

    _log_strand_pairing_warning(n_paired_total, n_unpaired_plus_total, n_unpaired_minus_total)

    if not per_chrom_frames:
        return df.head(0)
    return pl.concat(per_chrom_frames)


def _log_strand_pairing_warning(
    n_paired: int, n_unpaired_plus: int, n_unpaired_minus: int
) -> None:
    if n_unpaired_plus or n_unpaired_minus:
        total_plus = n_paired + n_unpaired_plus
        total_minus = n_paired + n_unpaired_minus
        logger.warning(
            f"CpG strand pairing incomplete:\n"
            f"  Paired sites: {n_paired:,}\n"
            f"  Unpaired + strand: {n_unpaired_plus:,}/{total_plus:,}\n"
            f"  Unpaired - strand: {n_unpaired_minus:,}/{total_minus:,}\n"
            f"  Merging will sum paired sites and keep unpaired sites as-is.\n"
            f"  This may indicate incomplete bisulfite conversion or data quality issues."
        )


def _merge_cpg_pairs_by_position(df: pl.DataFrame) -> pl.DataFrame:
    """Merge CpG dyad rows by position when strand labels are unavailable.

    A two-strand Bismark ``.cov`` emits two rows per CpG dinucleotide — the
    + strand cytosine at position P and the - strand cytosine at position P+1.
    When no reference FASTA was supplied, all rows carry ``strand='*'`` and
    ``_merge_cpg_pairs`` cannot be used (it needs explicit +/- labels).

    This function recovers the dyad structure from position alone, operating
    **per chromosome** so positions are only compared within a chromosome:

    1. Sort positions (skipped if already sorted).
    2. Collapse exact duplicate positions, then greedy left-to-right scan:
       take the lowest unconsumed position ``p``. If ``p+1`` is present in
       the chromosome's position set, pair them and consume both; otherwise
       emit ``p`` alone.
    3. For a merged pair: sum ``N_meth``, ``N_unmeth``, ``coverage``; keep the
       lower position as the site coordinate; set ``strand='*'`` (genuinely
       unknown without a reference).

    This is **heuristic** — a leading unpaired - strand site (where the +
    strand row is absent or zero-coverage) can cause a mis-pair. A one-time
    warning advises users to pass ``reference_fasta=`` for guaranteed accuracy.
    """
    if df.is_empty():
        return df

    _warmup_kernels()
    n_paired_total = 0
    per_chrom_frames: list[pl.DataFrame] = []

    for sub in df.partition_by("chrom", maintain_order=True):
        pos = sub["pos"].to_numpy().astype(np.int32, copy=False)
        is_sorted, needs_merge = _check_sorted_and_merge_needed(pos)
        if is_sorted and not needs_merge:
            per_chrom_frames.append(
                sub.select(
                    [
                        "chrom",
                        "pos",
                        "strand",
                        "context",
                        "N_meth",
                        "N_unmeth",
                        "coverage",
                        "sample",
                    ]
                )
            )
            continue

        chrom = str(sub["chrom"][0])
        sample_val = str(sub["sample"][0])
        context_val = str(sub["context"][0])
        n_meth = sub["N_meth"].to_numpy().astype(np.int32, copy=False)
        n_unmeth = sub["N_unmeth"].to_numpy().astype(np.int32, copy=False)

        if not is_sorted:
            order = np.argsort(pos, kind="stable")
            pos = pos[order]
            n_meth = n_meth[order]
            n_unmeth = n_unmeth[order]

        out_pos, out_meth, out_unmeth, n_paired = _collapse_and_pair_sorted_cpgs(
            pos, n_meth, n_unmeth
        )
        n_paired_total += n_paired
        out_cov = out_meth + out_unmeth
        n = len(out_pos)
        per_chrom_frames.append(
            pl.DataFrame(
                {
                    "chrom": pl.repeat(chrom, n, dtype=pl.Utf8, eager=True),
                    "pos": pl.Series("pos", out_pos, dtype=pl.Int32),
                    "strand": pl.repeat("*", n, dtype=pl.Utf8, eager=True),
                    "context": pl.repeat(context_val, n, dtype=pl.Utf8, eager=True),
                    "N_meth": pl.Series("N_meth", out_meth, dtype=pl.Int32),
                    "N_unmeth": pl.Series("N_unmeth", out_unmeth, dtype=pl.Int32),
                    "coverage": pl.Series("coverage", out_cov, dtype=pl.Int32),
                    "sample": pl.repeat(sample_val, n, dtype=pl.Utf8, eager=True),
                }
            )
        )

    result = pl.concat(per_chrom_frames)

    if n_paired_total > 0:
        logger.warning(
            "convert: merge_strands=True but no reference_fasta given — "
            "CpG dyads are merged by position (strand-free heuristic). "
            "Paired %d dyads. "
            "For guaranteed strand-aware merging pass reference_fasta=.",
            n_paired_total,
        )

    return result


# Optional strand inference


def _infer_strand(df: pl.DataFrame, reference_fasta: str) -> pl.Series:
    """Infer strand from reference sequence for each CpG position.

    The lookup uses the internal **0-based ``pos``** coordinate (the
    cytosine's own position), NOT the raw input ``start``. Bismark ``.cov``
    is 1-based, so indexing the 0-based reference array by ``start`` would
    read the base one position 3' of the cytosine and systematically
    mislabel + strand CpGs as - (it would land on the forward G of the
    dinucleotide). Reading ``pos`` is correct for every source format
    because ``pos`` is normalised to 0-based at ingestion (see
    ``_resolve_coordinate_offset``).

    A cytosine measured on the + strand has reference base C at its own
    ``pos``; the cytosine measured on the - strand pairs with a forward G,
    so its forward reference base at ``pos`` is G.

    Requires pyfaidx:  pip install pyfaidx
    """
    if df.is_empty():
        return pl.Series("strand", [], dtype=pl.Utf8)

    _warmup_kernels()
    fasta = _open_fasta(reference_fasta)
    try:
        # Fast contiguous path via chrom.rle() avoids converting chrom to Python strings
        rle = df["chrom"].rle().struct.unnest()
        run_vals = rle["value"].to_list()
        run_lens = rle["len"].to_numpy()
        pos_arr = df["pos"].to_numpy().astype(np.int32, copy=False)
        out = np.empty(df.height, dtype=np.uint8)

        seq_cache: dict[str, np.ndarray] = {}
        start = 0
        for chrom, length in zip(run_vals, run_lens, strict=True):
            end = start + int(length)
            seq = seq_cache.get(chrom)
            if seq is None:
                seq = _read_chrom_seq_u8(fasta, chrom)
                seq_cache[chrom] = seq
            strand_u8, _ = _infer_strand_from_seq(pos_arr[start:end], seq)
            out[start:end] = strand_u8
            start = end
    finally:
        fasta.close()

    return _strand_u8_to_series(out, name="strand")


# Coordinate offset resolution


def _resolve_coordinate_offset(
    raw_lf: pl.LazyFrame, format: str, coordinate_base: str
) -> tuple[int, str]:
    """Resolve the ``start -> pos`` offset and the convention actually applied.

    ``pos = start + offset``. Standard Bismark .cov is 1-based (``start ==
    end``) and is shifted by ``-1``; MethylDackel bedGraph is 0-based
    half-open (no shift). With ``coordinate_base="auto"`` the convention is
    detected from a sample of ``start``/``end`` rows; ``"one_based"`` /
    ``"zero_based"`` force it. (C1)
    """
    if coordinate_base == "one_based":
        return -1, "one_based"
    if coordinate_base == "zero_based":
        return 0, "zero_based"
    if coordinate_base != "auto":
        raise ValueError(
            f"coordinate_base must be 'auto', 'one_based' or 'zero_based', got {coordinate_base!r}"
        )
    # auto-detect
    if format != "bismark":
        # MethylDackel bedGraph is 0-based half-open.
        return 0, "zero_based"
    sample = raw_lf.select(["start", "end"]).head(2000).collect()
    if sample.height == 0:
        return 0, "zero_based"
    n = sample.height
    frac_eq = int((sample["start"] == sample["end"]).sum()) / n
    frac_half = int((sample["end"] == sample["start"] + 1).sum()) / n
    if frac_eq >= 0.9:
        logger.info(
            "convert: detected 1-based Bismark .cov (start == end in %.0f%% "
            "of sampled rows); shifting pos by -1.",
            100 * frac_eq,
        )
        return -1, "one_based"
    if frac_half >= 0.9:
        logger.info(
            "convert: detected 0-based input (end == start + 1 in %.0f%% of "
            "sampled rows); no shift.",
            100 * frac_half,
        )
        return 0, "zero_based"
    logger.warning(
        "convert: ambiguous coordinate convention (%.0f%% start==end, "
        "%.0f%% end==start+1); assuming 0-based (no shift). Pass "
        "coordinate_base='one_based' or 'zero_based' to override.",
        100 * frac_eq,
        100 * frac_half,
    )
    return 0, "zero_based"


# Streaming per-chromosome processing


@dataclass(frozen=True)
class _ChromFlushResult:
    n_paired: int = 0
    n_unpaired_plus: int = 0
    n_unpaired_minus: int = 0


def _iter_batches(lf: pl.LazyFrame, chunk_size: int) -> Iterator[pl.DataFrame]:
    """Yield DataFrame batches using Polars streaming when available (>=1.34)."""
    if hasattr(lf, "collect_batches"):
        yield from lf.collect_batches(chunk_size=chunk_size)
    else:
        df = lf.collect()
        if df.height > 0:
            yield df


def _build_projected_lazyframe(
    input_path: Path,
    format: str,
    coordinate_base: str,
) -> tuple[pl.LazyFrame, str]:
    """Build a 4-column projected LazyFrame ``(chrom, pos, N_meth, N_unmeth)``.

    Skips unused columns (``end``, ``methyl_percent``, and the per-strand
    triplets in ``combined_strand_bed``) so Polars never parses unused floats.
    """
    skip_rows = _FORMAT_SKIP_ROWS[format]
    if format == "combined_strand_bed":
        resolved_base = "zero_based"
        raw_lf = pl.scan_csv(
            str(input_path),
            separator="\t",
            has_header=False,
            skip_rows=skip_rows,
            schema=_COMBINED_BED_SCHEMA,
            raise_if_empty=False,
        )
        lf = raw_lf.select(
            [
                pl.col("chrom"),
                pl.col("start").alias("pos"),
                pl.col("M").alias("N_meth"),
                (pl.col("T") - pl.col("M")).cast(pl.Int32).alias("N_unmeth"),
            ]
        )
        return lf, resolved_base

    raw_lf = pl.scan_csv(
        str(input_path),
        separator="\t",
        has_header=False,
        skip_rows=skip_rows,
        schema=_COV_SCHEMA,
        raise_if_empty=False,
    )
    offset, resolved_base = _resolve_coordinate_offset(raw_lf, format, coordinate_base)
    pos_expr = (pl.col("start") + offset).cast(pl.Int32) if offset != 0 else pl.col("start")
    lf = raw_lf.select(
        [
            pl.col("chrom"),
            pos_expr.alias("pos"),
            pl.col("N_meth"),
            pl.col("N_unmeth"),
        ]
    )
    return lf, resolved_base


def _flush_chrom_arrays(
    chrom: str,
    p_chunks: list[np.ndarray],
    m_chunks: list[np.ndarray],
    u_chunks: list[np.ndarray],
    *,
    sample_name: str,
    context: str,
    row_group_size: int,
    merge_strands: bool,
    fasta: Any | None,
    fasta_lock: threading.Lock | None,
    temp_sample_dir: Path,
    prior_future: Future[_ChromFlushResult] | None,
) -> _ChromFlushResult:
    """Process one chromosome's accumulated arrays and write ``part-0.parquet``.

    If ``prior_future`` is set (a chromosome reappeared in an interleaved
    multi-batch file), waits for the prior write, reads back the staged
    ``part-0.parquet``, concatenates, re-sorts/re-merges, and overwrites it.
    """
    part_dir = temp_sample_dir / f"chrom={chrom}"
    part_path = part_dir / "part-0.parquet"
    prior_strand_u8: np.ndarray | None = None

    if prior_future is not None:
        prior_future.result()
        cols = ["pos", "strand", "N_meth", "N_unmeth"] if fasta is not None else ["pos", "N_meth", "N_unmeth"]
        prev = pl.read_parquet(str(part_path), columns=cols)
        p_chunks = [prev["pos"].to_numpy().astype(np.int32, copy=False), *p_chunks]
        m_chunks = [prev["N_meth"].to_numpy().astype(np.int32, copy=False), *m_chunks]
        u_chunks = [prev["N_unmeth"].to_numpy().astype(np.int32, copy=False), *u_chunks]
        if fasta is not None:
            prior_strand_u8 = _strand_series_to_u8(prev["strand"])

    p = p_chunks[0] if len(p_chunks) == 1 else np.concatenate(p_chunks)
    m = m_chunks[0] if len(m_chunks) == 1 else np.concatenate(m_chunks)
    u = u_chunks[0] if len(u_chunks) == 1 else np.concatenate(u_chunks)

    if len(p) == 0:
        return _ChromFlushResult()

    p = np.ascontiguousarray(p, dtype=np.int32)
    m = np.ascontiguousarray(m, dtype=np.int32)
    u = np.ascontiguousarray(u, dtype=np.int32)

    if fasta is None:
        is_sorted, needs_merge = _check_sorted_and_merge_needed(p)
        if not is_sorted:
            order = np.argsort(p, kind="stable")
            p = p[order]
            m = m[order]
            u = u[order]
        n_paired = 0
        if merge_strands and needs_merge:
            p, m, u, n_paired = _collapse_and_pair_sorted_cpgs(p, m, u)
        strand_col = pl.repeat("*", len(p), dtype=pl.Utf8, eager=True)
        stats = _ChromFlushResult(n_paired=n_paired)
    else:
        seq = _read_chrom_seq_u8(fasta, chrom, fasta_lock)
        if prior_strand_u8 is not None:
            new_pos_start = len(prior_strand_u8)
            new_strand_u8, new_minus = _infer_strand_from_seq(p[new_pos_start:], seq)
            strand_u8 = np.concatenate([prior_strand_u8, new_strand_u8])
            n_minus = int(np.count_nonzero(prior_strand_u8 == ord("-"))) + new_minus
        else:
            strand_u8, n_minus = _infer_strand_from_seq(p, seq)

        is_sorted, _ = _check_sorted_and_merge_needed(p)
        if not is_sorted:
            order = np.argsort(p, kind="stable")
            p = p[order]
            m = m[order]
            u = u[order]
            strand_u8 = strand_u8[order]

        if merge_strands and n_minus > 0:
            p, m, u, n_p, n_up, n_um = _merge_strand_labeled_cpgs(p, strand_u8, m, u)
            strand_col = pl.repeat("+", len(p), dtype=pl.Utf8, eager=True)
            stats = _ChromFlushResult(
                n_paired=n_p,
                n_unpaired_plus=n_up,
                n_unpaired_minus=n_um,
            )
        else:
            strand_col = _strand_u8_to_series(strand_u8)
            stats = _ChromFlushResult()

    if len(p) == 0:
        return stats

    cov = m + u
    n = len(p)
    sub = pl.DataFrame(
        {
            "chrom": pl.repeat(chrom, n, dtype=pl.Utf8, eager=True),
            "pos": pl.Series("pos", p, dtype=pl.Int32),
            "strand": strand_col,
            "context": pl.repeat(context, n, dtype=pl.Utf8, eager=True),
            "N_meth": pl.Series("N_meth", m, dtype=pl.Int32),
            "N_unmeth": pl.Series("N_unmeth", u, dtype=pl.Int32),
            "coverage": pl.Series("coverage", cov, dtype=pl.Int32),
            "sample": pl.repeat(sample_name, n, dtype=pl.Utf8, eager=True),
        }
    )
    part_dir.mkdir(exist_ok=True)
    sub.write_parquet(
        str(part_path),
        compression="zstd",
        row_group_size=row_group_size,
    )
    return stats


# Public API


def convert_sample(
    input_path: str,
    sample_name: str,
    output_dir: str,
    row_group_size: int = 1_000_000,
    context: str = "CpG",
    reference_fasta: str | None = None,
    merge_strands: bool = True,
    format: str = "bismark",
    coordinate_base: str = "auto",
    canonical_only: bool = False,
    *,
    _write_workers: int = 2,
    _chunk_size: int = 1_000_000,
) -> str:
    """Convert a Bismark .cov or MethylDackel .bedGraph file into a
    partitioned Parquet store.

    Parameters
    ----------
    input_path : str
        Path to the .cov / .cov.gz / .bedGraph / .bedGraph.gz file.
    sample_name : str
        Sample identifier written into the `sample` column
    output_dir : str
        Directory where Parquet partitions will be written. A completed
        conversion replaces this sample's directory, including old partitions.
    row_group_size : int
        Approximate Parquet row-group size (default 1 000 000)
    context : str
        Methylation context label stored in the `context` column
        ("CpG", "CHG", "CHH"). Default "CpG".
    reference_fasta : str, optional
        Path to an indexed reference FASTA. When provided, strand is inferred
        from the reference base at each position. Without this argument,
        strand defaults to "*".
    merge_strands : bool
        If True (default), merge + and - strand CpG pairs into single sites
        at the + strand position. This is appropriate for .cov files
        from bismark_methylation_extractor with both strands. Files from
        bismark2bedGraph are typically already strand-merged.
    format : {"bismark", "methyldackel", "combined_strand_bed"}
        Source format. Bismark and MethylDackel use the same 6-column layout
        (chrom, start, end, methylation_percent, count_methylated,
        count_unmethylated); MethylDackel prepends a one-line ``track``
        header that is skipped automatically. Default "bismark".
    coordinate_base : {"auto", "one_based", "zero_based"}
        Input coordinate convention. ``"auto"`` (default) detects 1-based
        Bismark .cov (``start == end``) vs 0-based bedGraph and shifts so
        ``pos`` is always 0-based. Override to force the convention. (C1)
    canonical_only : bool
        If True, keep only the fixed human-style chromosome set (``1``-``22``,
        ``X``, ``Y``, ``M``/``MT``, with or without a ``chr`` prefix; see
        :mod:`epykit._chroms`) and drop every other contig before strand
        handling and the partition write. One INFO line names the dropped
        contigs. Default False keeps every contig in the input.

    Returns
    -------
    str
        The coordinate convention actually applied
        ("one_based" / "zero_based").

    Output schema
    -------------
    chrom   Utf8
    pos     Int32   (0-based; 1-based Bismark .cov start is shifted -1)
    strand  Utf8    ("+" | "-" | "*")
    context Utf8    ("CpG" | "CHG" | "CHH")
    N_meth  Int32
    N_unmeth Int32
    coverage Int32
    sample  Utf8
    """
    if format not in _FORMAT_SKIP_ROWS:
        raise ValueError(f"Unknown format {format!r}; expected one of {sorted(_FORMAT_SKIP_ROWS)}")

    p = Path(input_path)
    out = Path(output_dir)
    out.mkdir(parents=True, exist_ok=True)

    lf, resolved_base = _build_projected_lazyframe(p, format, coordinate_base)

    fasta = _open_fasta(reference_fasta) if reference_fasta is not None else None
    fasta_lock = threading.Lock() if fasta is not None else None

    _warmup_kernels()

    seen_chroms: set[str] = set()
    cur_chrom: str | None = None
    p_buf: list[np.ndarray] = []
    m_buf: list[np.ndarray] = []
    u_buf: list[np.ndarray] = []
    deferred: dict[str, tuple[list[np.ndarray], list[np.ndarray], list[np.ndarray]]] = {}
    deferred_rows = 0

    chrom_futures: dict[str, Future[_ChromFlushResult]] = {}
    all_futures: list[Future[_ChromFlushResult]] = []

    # Stage on the destination filesystem so promotion uses a rename.
    # Replace the whole sample, even when filtering leaves no chromosomes.
    # A failed write leaves the previous sample intact.
    try:
        with tempfile.TemporaryDirectory(prefix=".epykit_convert_", dir=out) as temp_root:
            temp_sample_dir = _sample_dir(Path(temp_root), sample_name)
            temp_sample_dir.mkdir(parents=True)

            workers = max(1, int(_write_workers))
            with ThreadPoolExecutor(max_workers=workers) as writer_pool:

                def _submit_chrom(
                    chrom: str,
                    pc: list[np.ndarray],
                    mc: list[np.ndarray],
                    uc: list[np.ndarray],
                ) -> None:
                    prior = chrom_futures.get(chrom)
                    fut = writer_pool.submit(
                        _flush_chrom_arrays,
                        chrom,
                        pc,
                        mc,
                        uc,
                        sample_name=sample_name,
                        context=context,
                        row_group_size=row_group_size,
                        merge_strands=merge_strands,
                        fasta=fasta,
                        fasta_lock=fasta_lock,
                        temp_sample_dir=temp_sample_dir,
                        prior_future=prior,
                    )
                    chrom_futures[chrom] = fut
                    all_futures.append(fut)

                def _flush_current() -> None:
                    nonlocal cur_chrom, p_buf, m_buf, u_buf
                    if cur_chrom is None:
                        return
                    _submit_chrom(cur_chrom, p_buf, m_buf, u_buf)
                    cur_chrom = None
                    p_buf = []
                    m_buf = []
                    u_buf = []

                def _flush_deferred() -> None:
                    nonlocal deferred_rows
                    for ch, (pc, mc, uc) in list(deferred.items()):
                        _submit_chrom(ch, pc, mc, uc)
                    deferred.clear()
                    deferred_rows = 0

                for batch in _iter_batches(lf, chunk_size=_chunk_size):
                    if batch.height == 0:
                        continue
                    rle = batch["chrom"].rle().struct.unnest()
                    run_vals = rle["value"].to_list()
                    run_lens = rle["len"].to_numpy()
                    seen_chroms.update(run_vals)

                    pos_np = batch["pos"].to_numpy()
                    meth_np = batch["N_meth"].to_numpy()
                    unmeth_np = batch["N_unmeth"].to_numpy()

                    multi_run = len(run_vals) > 1
                    batch_interleaved = len(run_vals) != len(set(run_vals))

                    if not batch_interleaved and not deferred:
                        start = 0
                        for chrom, length in zip(run_vals, run_lens, strict=True):
                            end = start + int(length)
                            if canonical_only and not is_canonical_chrom(chrom):
                                start = end
                                continue
                            if cur_chrom is not None and chrom != cur_chrom:
                                _flush_current()
                            cur_chrom = chrom
                            if multi_run:
                                p_buf.append(pos_np[start:end].copy())
                                m_buf.append(meth_np[start:end].copy())
                                u_buf.append(unmeth_np[start:end].copy())
                            else:
                                p_buf.append(pos_np)
                                m_buf.append(meth_np)
                                u_buf.append(unmeth_np)
                            start = end
                    else:
                        if cur_chrom is not None:
                            deferred[cur_chrom] = (p_buf, m_buf, u_buf)
                            deferred_rows += sum(len(a) for a in p_buf)
                            cur_chrom = None
                            p_buf = []
                            m_buf = []
                            u_buf = []
                        start = 0
                        for chrom, length in zip(run_vals, run_lens, strict=True):
                            end = start + int(length)
                            if canonical_only and not is_canonical_chrom(chrom):
                                start = end
                                continue
                            entry = deferred.get(chrom)
                            if entry is None:
                                entry = ([], [], [])
                                deferred[chrom] = entry
                            entry[0].append(pos_np[start:end].copy())
                            entry[1].append(meth_np[start:end].copy())
                            entry[2].append(unmeth_np[start:end].copy())
                            deferred_rows += end - start
                            start = end
                        if deferred_rows >= _DEFERRED_ROW_LIMIT:
                            _flush_deferred()

                _flush_current()
                if deferred:
                    _flush_deferred()

            # Gather all futures (propagating any worker exception) and aggregate stats.
            results = [fut.result() for fut in all_futures]

            if canonical_only and seen_chroms:
                filter_canonical_logged(sorted(seen_chroms), context=f"convert/{sample_name}")

            if merge_strands and reference_fasta is None:
                n_paired_total = sum(r.n_paired for r in results)
                if n_paired_total > 0:
                    logger.warning(
                        "convert: merge_strands=True but no reference_fasta given — "
                        "CpG dyads are merged by position (strand-free heuristic). "
                        "Paired %d dyads. "
                        "For guaranteed strand-aware merging pass reference_fasta=.",
                        n_paired_total,
                    )
            elif merge_strands and reference_fasta is not None:
                n_paired_total = sum(r.n_paired for r in results)
                n_up_total = sum(r.n_unpaired_plus for r in results)
                n_um_total = sum(r.n_unpaired_minus for r in results)
                _log_strand_pairing_warning(n_paired_total, n_up_total, n_um_total)

            _promote_sample_dir(temp_sample_dir, _sample_dir(out, sample_name))
    finally:
        if fasta is not None:
            fasta.close()

    return resolved_base


def ensure_converted_sample(
    input_path: str,
    sample_name: str,
    output_dir: str,
    row_group_size: int = 1_000_000,
    context: str = "CpG",
    reference_fasta: str | None = None,
    format: str = "bismark",
    coordinate_base: str = "auto",
    canonical_only: bool = False,
    merge_strands: bool = True,
    *,
    _write_workers: int = 2,
) -> bool:
    """Convert a sample unless a valid on-disk conversion already exists.

    Returns True when a fresh conversion was performed, False when the
    existing partitioned store was reused without changes. The conversion
    settings, including ``canonical_only`` and ``merge_strands``, are part of
    the per-sample manifest; a sample cached under different settings is
    rebuilt and its whole partition directory replaced, so no stale contig
    survives.
    """
    source_path = Path(input_path)
    output_root = Path(output_dir)
    output_root.mkdir(parents=True, exist_ok=True)

    final_sample_dir = _sample_dir(output_root, sample_name)
    if _can_reuse_sample(
        source_path,
        final_sample_dir,
        row_group_size,
        format=format,
        coordinate_base=coordinate_base,
        canonical_only=canonical_only,
        merge_strands=merge_strands,
    ):
        return False

    temp_root = output_root.parent / f".{output_root.name}.{sample_name}.tmp"
    if temp_root.exists():
        shutil.rmtree(temp_root)

    try:
        resolved_base = convert_sample(
            input_path,
            sample_name,
            str(temp_root),
            row_group_size=row_group_size,
            context=context,
            reference_fasta=reference_fasta,
            merge_strands=merge_strands,
            format=format,
            coordinate_base=coordinate_base,
            canonical_only=canonical_only,
            _write_workers=_write_workers,
        )
        temp_sample_dir = _sample_dir(temp_root, sample_name)
        chroms = _expected_chrom_dirs(temp_sample_dir)
        manifest = _SampleManifest(
            sample_name=sample_name,
            source=_file_signature(source_path),
            chroms=chroms,
            row_group_size=row_group_size,
            format=format,
            coordinate_base=coordinate_base,
            resolved_coordinate_base=resolved_base,
            canonical_only=canonical_only,
            merge_strands=merge_strands,
        )
        _write_json(_manifest_path(temp_sample_dir), _manifest_payload(manifest))
        _promote_sample_dir(temp_sample_dir, final_sample_dir)
    finally:
        if temp_root.exists():
            shutil.rmtree(temp_root)

    return True


if __name__ == "__main__":
    import argparse

    ap = argparse.ArgumentParser(description="Convert Bismark .cov to partitioned Parquet")
    ap.add_argument("--input", required=True)
    ap.add_argument("--sample-id", required=True)
    ap.add_argument("--output-dir", required=True)
    ap.add_argument(
        "--context",
        default="CpG",
        choices=["CpG", "CHG", "CHH"],
        help="Methylation context (default: CpG)",
    )
    ap.add_argument(
        "--reference-fasta",
        default=None,
        help="Optional reference FASTA for strand inference (requires pyfaidx)",
    )
    args = ap.parse_args()
    convert_sample(
        args.input,
        args.sample_id,
        args.output_dir,
        context=args.context,
        reference_fasta=args.reference_fasta,
    )
