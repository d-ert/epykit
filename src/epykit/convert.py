"""Methylation call files -> partitioned Parquet methylstore converter.

Supported input formats:

* ``bismark``: 6-column Bismark ``.cov[.gz]`` (1-based ``start == end``,
  auto-shifted by ``-1`` to 0-based ``pos``).
* ``methyldackel``: 6-column MethylDackel ``.bedGraph[.gz]`` (0-based
  half-open, 1 leading ``track`` header line).
* ``combined_strand_bed``: 12-column strand-collapsed methylation BED
  (0-based half-open).
* ``bedmethyl``: 18-column Oxford Nanopore ``modkit pileup`` / ENCODE
  bedMethyl (0-based half-open, supports pure-tab and legacy mixed
  tab+space delimiters, optional ``modkit --header`` lines, explicit
  ``+``/``-``/``.`` strands, and ``mod_code`` filtering including ``"m"``,
  ``"h"``, and WGBS-equivalent ``"m+h"``).
* ``pbcpg``: PacBio ``pb-CpG-tools`` (``aligned_bam_to_cpg_scores``) 9-column
  ``model`` or 10-column ``count`` BED (0-based half-open, strand-combined,
  with ``##``/``#`` metadata/header lines).

Coordinate system: the internal methylstore is **0-based** (``pos`` is the
0-based coordinate of the cytosine). ``convert_sample(...,
coordinate_base="auto")`` inspects ``start``/``end`` for Bismark inputs and
shifts 1-based rows by ``-1`` so every source lands on the same 0-based
``pos``. Pass ``coordinate_base="one_based"`` or ``"zero_based"`` to force
the convention.

Strand: for ``bedmethyl``, strand is read directly from column 6 (``+``/``-``
or ``.`` mapped to ``*``). For formats without a strand column, passing
``reference_fasta`` infers strand from the reference base; without a
reference it defaults to ``*``.

Streaming architecture: ``convert_sample`` projects only the required input
columns, streams batches via Polars ``collect_batches`` (falling back to a
single ``collect`` on Polars <1.34), detects contiguous chromosome runs via
``chrom.rle()``, filters non-canonical contigs before buffering when
``canonical_only=True``, and overlaps chromosome merging (Numba ``@njit``) +
Zstd Parquet writing on background threads with decompression.
"""

from __future__ import annotations

import gzip
import logging
import shutil
import tempfile
import threading
from collections.abc import Iterator, Sequence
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
    _collapse_duplicate_positions,
    _collapse_multi_mod_rows,
    _collapse_pos_strand_sum,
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
    # 18-col ONT modkit / ENCODE bedMethyl (header/delimiter sniffed dynamically)
    "bedmethyl": 0,
    # 9-col (model) or 10-col (count) PacBio pb-CpG-tools BED (headers sniffed dynamically)
    "pbcpg": 0,
}

# Formats whose unlabelled sites are already strand-combined and must NOT
# undergo heuristic (p, p + 1) CpG dyad pairing when strand is '*'.
_PRECOMBINED_NO_HEURISTIC_FORMATS = frozenset({"bedmethyl", "pbcpg"})

_BEDMETHYL_TAB_SCHEMA: dict[str, type[pl.DataType]] = {
    "chrom": pl.Utf8,
    "start": pl.Int32,
    "end": pl.Utf8,
    "mod_code": pl.Utf8,
    "score": pl.Utf8,
    "strand": pl.Utf8,
    "thick_start": pl.Utf8,
    "thick_end": pl.Utf8,
    "item_rgb": pl.Utf8,
    "Nvalid_cov": pl.Int32,
    "percent_modified": pl.Utf8,
    "Nmod": pl.Int32,
    "Ncanonical": pl.Int32,
    "Nother_mod": pl.Int32,
    "Ndelete": pl.Int32,
    "Nfail": pl.Int32,
    "Ndiff": pl.Int32,
    "Nnocall": pl.Int32,
}

_BEDMETHYL_MIXED_SCHEMA: dict[str, type[pl.DataType]] = {
    "chrom": pl.Utf8,
    "start": pl.Int32,
    "end": pl.Utf8,
    "mod_code": pl.Utf8,
    "score": pl.Utf8,
    "strand": pl.Utf8,
    "thick_start": pl.Utf8,
    "thick_end": pl.Utf8,
    "item_rgb": pl.Utf8,
    "rest": pl.Utf8,
}

_PBCPG_MODEL_SCHEMA: dict[str, type[pl.DataType]] = {
    "chrom": pl.Utf8,
    "start": pl.Int32,
    "end": pl.Utf8,
    "mod_score": pl.Utf8,
    "type": pl.Utf8,
    "cov": pl.Int32,
    "est_mod_count": pl.Float64,
    "est_unmod_count": pl.Float64,
    "discretized_mod_score": pl.Utf8,
}

_PBCPG_COUNT_SCHEMA: dict[str, type[pl.DataType]] = {
    "chrom": pl.Utf8,
    "start": pl.Int32,
    "end": pl.Utf8,
    "mod_score": pl.Utf8,
    "type": pl.Utf8,
    "cov": pl.Int32,
    "modified_site_count": pl.Int32,
    "unmodified_site_count": pl.Int32,
    "average_mod_score": pl.Utf8,
    "average_unmod_score": pl.Utf8,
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
    ".": ord("*"),
}

# Soft row ceiling for deferred buffers on adversarial interleaved files
# before spilling to staged Parquet and re-merging on reappearance.
_DEFERRED_ROW_LIMIT = 4_000_000


# Manifest helpers


@dataclass(frozen=True)
class _SampleManifest:
    sample_name: str
    source: dict[str, object] | list[dict[str, object]]
    chroms: list[str]
    row_group_size: int
    format: str = "bismark"
    coordinate_base: str = "auto"  # requested convention
    resolved_coordinate_base: str = "zero_based"  # convention actually applied
    canonical_only: bool = False  # ingestion filter that shaped the partition set
    merge_strands: bool = True  # whether CpG dyads were merged at conversion time
    mod_code: str | None = None  # bedMethyl modification code filter (e.g. 'm', 'h', 'm+h')
    longread_qc: dict[str, object] | None = None  # bedMethyl cols 10-18 QC totals & rates


def _finalize_longread_qc(counts: dict[str, int]) -> dict[str, object] | None:
    """Compute derived bedMethyl QC rates from accumulated raw column sums."""
    if not counts or counts.get("n_rows", 0) <= 0:
        return None
    n_valid = int(counts.get("n_valid_cov", 0))
    n_mod = int(counts.get("n_mod", 0))
    n_can = int(counts.get("n_canonical", 0))
    n_other = int(counts.get("n_other_mod", 0))
    n_del = int(counts.get("n_delete", 0))
    n_fail = int(counts.get("n_fail", 0))
    n_diff = int(counts.get("n_diff", 0))
    n_nocall = int(counts.get("n_nocall", 0))
    fail_denom = n_valid + n_fail
    base_denom = n_valid + n_diff + n_del
    nocall_denom = n_valid + n_nocall
    return {
        "n_rows": int(counts["n_rows"]),
        "n_valid_cov": n_valid,
        "n_mod": n_mod,
        "n_canonical": n_can,
        "n_other_mod": n_other,
        "n_delete": n_del,
        "n_fail": n_fail,
        "n_diff": n_diff,
        "n_nocall": n_nocall,
        "mod_fail_rate": float(n_fail / fail_denom) if fail_denom > 0 else float("nan"),
        "other_mod_rate": float(n_other / n_valid) if n_valid > 0 else float("nan"),
        "mismatch_rate": float(n_diff / base_denom) if base_denom > 0 else float("nan"),
        "deletion_rate": float(n_del / base_denom) if base_denom > 0 else float("nan"),
        "nocall_rate": float(n_nocall / nocall_denom) if nocall_denom > 0 else float("nan"),
    }


def _accumulate_bedmethyl_qc(
    batch: pl.DataFrame,
    canonical_only: bool,
    qc_counts: dict[str, int],
) -> None:
    """Sum bedMethyl QC columns (cols 10-18) on the current batch into ``qc_counts``."""
    if "_qc_fail" not in batch.columns:
        return
    sub = batch
    if "_qc_keep" in sub.columns:
        sub = sub.filter(pl.col("_qc_keep"))
    if canonical_only and sub.height > 0:
        chroms = sub["chrom"].unique().to_list()
        keep_chroms = [c for c in chroms if is_canonical_chrom(c)]
        if len(keep_chroms) < len(chroms):
            sub = sub.filter(pl.col("chrom").is_in(keep_chroms))
    if sub.height == 0:
        return
    qc_counts["n_rows"] = qc_counts.get("n_rows", 0) + sub.height
    for dst, src in (
        ("n_valid_cov", "_qc_valid_cov"),
        ("n_mod", "N_meth"),
        ("n_canonical", "_qc_canonical"),
        ("n_other_mod", "_qc_other_mod"),
        ("n_delete", "_qc_delete"),
        ("n_fail", "_qc_fail"),
        ("n_diff", "_qc_diff"),
        ("n_nocall", "_qc_nocall"),
    ):
        val = sub[src].sum()
        qc_counts[dst] = qc_counts.get(dst, 0) + (int(val) if val is not None else 0)


_file_signature = _cache.file_signature
_load_json = _cache.load_json
_write_json = _cache.write_json
_sample_dir = _cache.sample_dir
_expected_chrom_dirs = _cache.expected_chrom_dirs
_sample_is_complete = _cache.sample_is_complete


def _normalize_input_paths(input_path: str | Path | Sequence[str | Path]) -> list[Path]:
    """Normalise a single path, semicolon-separated paths, or path sequence.

    Semicolon-separated paths (e.g. ``"hap1.bedmethyl.gz;hap2.bedmethyl.gz;ungrouped.bedmethyl.gz"``)
    are split whenever ``";"`` appears and the literal string is not an existing path.
    """
    if isinstance(input_path, (str, Path)):
        raw = str(input_path)
        if ";" in raw and not Path(raw).exists():
            paths = [Path(part.strip()) for part in raw.split(";") if part.strip()]
        else:
            paths = [Path(raw)] if raw.strip() else []
    else:
        paths = [Path(p) for p in input_path]
    if not paths:
        raise ValueError("input_path must contain at least one file path")
    return paths


def _source_signature(paths: list[Path]) -> dict[str, object] | list[dict[str, object]]:
    """Build manifest source signature (single dict for 1 file, list for multi-file)."""
    if len(paths) == 1:
        return _file_signature(paths[0])
    return [_file_signature(p) for p in paths]


def _normalize_mod_code(format: str, mod_code: str | None) -> tuple[str | None, list[str]]:
    """Validate and normalise ``mod_code`` for the given ``format``."""
    if format != "bedmethyl":
        if mod_code is not None:
            raise ValueError(
                f"mod_code={mod_code!r} is only supported for format='bedmethyl', got format={format!r}"
            )
        return None, []
    effective = "m" if mod_code is None else mod_code.strip()
    codes = [c.strip() for c in effective.split("+") if c.strip()]
    if not codes:
        raise ValueError(
            f"mod_code must be a non-empty modification code (e.g. 'm', 'h', 'm+h'), got {mod_code!r}"
        )
    # Canonicalise whitespace around '+' (e.g. 'm + h' -> 'm+h') while preserving order
    canonical = "+".join(dict.fromkeys(codes))
    return canonical, list(dict.fromkeys(codes))


def _manifest_path(sample_dir: Path) -> Path:
    return sample_dir / RAW_MANIFEST_NAME


def _manifest_payload(manifest: _SampleManifest) -> dict[str, object]:
    payload: dict[str, object] = {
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
    if manifest.mod_code is not None:
        payload["mod_code"] = manifest.mod_code
    if manifest.longread_qc is not None:
        payload["longread_qc"] = manifest.longread_qc
    return payload


def _can_reuse_sample(
    input_path: str | Path | Sequence[str | Path],
    sample_dir: Path,
    row_group_size: int,
    format: str = "bismark",
    coordinate_base: str = "auto",
    canonical_only: bool = False,
    merge_strands: bool = True,
    mod_code: str | None = None,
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
    paths = _normalize_input_paths(input_path)
    if manifest.get("source") != _source_signature(paths):
        return False
    if manifest.get("row_group_size") != row_group_size:
        return False
    # Reject cached conversions made under a different source format. The
    # default "bismark" preserves cache compatibility for stores converted
    # before the format key existed.
    if manifest.get("format", "bismark") != format:
        return False
    expected_mod_code, _ = _normalize_mod_code(format, mod_code)
    if manifest.get("mod_code") != expected_mod_code:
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
    has_minus: bool = False


def _iter_batches(lf: pl.LazyFrame, chunk_size: int) -> Iterator[pl.DataFrame]:
    """Yield DataFrame batches using Polars streaming when available (>=1.34)."""
    if hasattr(lf, "collect_batches"):
        yield from lf.collect_batches(chunk_size=chunk_size)
    else:
        df = lf.collect()
        if df.height > 0:
            yield df


def _open_text_auto(path: Path):
    """Open plain or gzip/bgzip text files based on gzip magic bytes."""
    with open(path, "rb") as raw:
        magic = raw.read(2)
    if magic == b"\x1f\x8b":
        return gzip.open(path, "rt", encoding="utf-8", errors="replace")
    return open(path, encoding="utf-8", errors="replace")


def _is_int_token(token: str) -> bool:
    if not token:
        return False
    if token[0] in "+-":
        return token[1:].isdigit()
    return token.isdigit()


def _sniff_bedmethyl(path: Path) -> tuple[int, str, int]:
    """Sniff leading header rows, delimiter layout, and column count of bedMethyl.

    Returns ``(skip_rows, layout, n_cols)`` where ``layout`` is one of:

    * ``"empty"``: file has no data rows
    * ``"tab"``: 18+ tab-separated columns (modern ``modkit`` / ``--only-tabs``)
    * ``"mixed"``: 9 tab-separated BED9 columns + space-separated tail in col 10
      (legacy default ``modkit pileup`` output)
    * ``"space"``: 18+ whitespace-separated columns
    """
    skip_rows = 0
    with _open_text_auto(path) as fh:
        for line in fh:
            stripped = line.strip()
            if (
                not stripped
                or stripped.startswith("#")
                or stripped.startswith("track ")
                or stripped.startswith("track\t")
                or stripped.startswith("browser ")
                or stripped.startswith("browser\t")
            ):
                skip_rows += 1
                continue

            tab_parts = line.rstrip("\r\n").split("\t")
            # Skip optional header line (e.g. `modkit pileup --header`)
            if len(tab_parts) >= 2 and not _is_int_token(tab_parts[1]):
                skip_rows += 1
                continue
            if len(tab_parts) == 1:
                ws_parts = stripped.split()
                if len(ws_parts) >= 2 and not _is_int_token(ws_parts[1]):
                    skip_rows += 1
                    continue
                if len(ws_parts) >= 18:
                    return skip_rows, "space", len(ws_parts)
                raise ValueError(
                    f"Unsupported bedMethyl layout in {path}: expected 18 columns "
                    f"(tab-delimited or legacy modkit 9-tab + 9-space), got {len(ws_parts)} fields."
                )

            if len(tab_parts) >= 18:
                return skip_rows, "tab", len(tab_parts)
            if len(tab_parts) == 10 and len(tab_parts[9].split()) >= 9:
                return skip_rows, "mixed", 10
            raise ValueError(
                f"Unsupported bedMethyl layout in {path}: expected 18 columns "
                f"(tab-delimited or legacy modkit 9-tab + 9-space), got {len(tab_parts)} "
                f"tab-separated fields."
            )
    return skip_rows, "empty", 0


def _sniff_pbcpg(path: Path) -> tuple[int, int]:
    """Sniff leading comment/header rows and column count of a pb-CpG-tools BED.

    Returns ``(skip_rows, n_cols)`` where ``n_cols`` is 0 (empty), 9
    (``--pileup-mode model``), or 10 (``--pileup-mode count``).
    """
    skip_rows = 0
    with _open_text_auto(path) as fh:
        for line in fh:
            stripped = line.strip()
            if (
                not stripped
                or stripped.startswith("#")
                or stripped.startswith("track ")
                or stripped.startswith("track\t")
                or stripped.startswith("browser ")
                or stripped.startswith("browser\t")
            ):
                skip_rows += 1
                continue
            tab_parts = line.rstrip("\r\n").split("\t")
            if len(tab_parts) >= 2 and not _is_int_token(tab_parts[1]):
                skip_rows += 1
                continue
            if len(tab_parts) not in (9, 10):
                raise ValueError(
                    f"Unsupported pb-CpG-tools BED layout in {path}: expected 9 columns "
                    f"(model mode) or 10 columns (count mode), got {len(tab_parts)}."
                )
            return skip_rows, len(tab_parts)
    return skip_rows, 0


def _build_bedmethyl_lazyframe(
    input_path: Path,
    mod_codes: list[str],
) -> tuple[pl.LazyFrame, bool]:
    """Build a projected LazyFrame for 18-column ``modkit`` bedMethyl input.

    Returns ``(lf, is_multi_mod)`` with columns:
    ``(chrom, pos, strand, N_meth, N_unmeth)`` for single ``mod_code``, or
    ``(chrom, pos, strand, N_meth, N_cov)`` for multi-code (e.g. ``"m+h"``)
    where ``N_cov`` carries ``Nvalid_cov`` for exact per-site collapsing.
    """
    is_multi_mod = len(mod_codes) > 1
    skip_rows, layout, n_cols = _sniff_bedmethyl(input_path)
    if layout == "empty":
        empty = pl.DataFrame(
            schema={
                "chrom": pl.Utf8,
                "pos": pl.Int32,
                "strand": pl.Utf8,
                "N_meth": pl.Int32,
                "N_unmeth": pl.Int32,
            }
        ).lazy()
        return empty, is_multi_mod

    mod_filter = (
        pl.col("mod_code").is_in(mod_codes)
        if is_multi_mod
        else (pl.col("mod_code") == mod_codes[0])
    )

    if layout == "tab":
        schema = dict(_BEDMETHYL_TAB_SCHEMA)
        for idx in range(18, n_cols):
            schema[f"_extra_{idx}"] = pl.Utf8
        raw_lf = pl.scan_csv(
            str(input_path),
            separator="\t",
            has_header=False,
            skip_rows=skip_rows,
            schema=schema,
            raise_if_empty=False,
        )
        filtered = raw_lf.filter(mod_filter & (pl.col("Nvalid_cov") > 0))
        second_expr = (
            pl.col("Nvalid_cov").alias("N_unmeth")
            if is_multi_mod
            else (pl.col("Nvalid_cov") - pl.col("Nmod")).clip(lower_bound=0).cast(pl.Int32).alias("N_unmeth")
        )
        qc_exprs: list[pl.Expr] = [
            pl.col("Nvalid_cov").alias("_qc_valid_cov"),
            pl.col("Ncanonical").alias("_qc_canonical"),
            pl.col("Nother_mod").alias("_qc_other_mod"),
            pl.col("Ndelete").alias("_qc_delete"),
            pl.col("Nfail").alias("_qc_fail"),
            pl.col("Ndiff").alias("_qc_diff"),
            pl.col("Nnocall").alias("_qc_nocall"),
        ]
        if is_multi_mod:
            qc_exprs.append((pl.col("mod_code") == mod_codes[0]).alias("_qc_keep"))
        lf = filtered.select(
            [
                pl.col("chrom"),
                pl.col("start").alias("pos"),
                pl.col("strand"),
                pl.col("Nmod").alias("N_meth"),
                second_expr,
                *qc_exprs,
            ]
        )
        return lf, is_multi_mod

    if layout == "mixed":
        raw_lf = pl.scan_csv(
            str(input_path),
            separator="\t",
            has_header=False,
            skip_rows=skip_rows,
            schema=_BEDMETHYL_MIXED_SCHEMA,
            raise_if_empty=False,
        )
        tokens = pl.col("rest").str.strip_chars().str.replace_all(r" +", " ").str.split(" ")
        parsed = raw_lf.filter(mod_filter).select(
            [
                pl.col("chrom"),
                pl.col("start").alias("pos"),
                pl.col("strand"),
                pl.col("mod_code"),
                tokens.list.get(0).cast(pl.Int32).alias("Nvalid_cov"),
                tokens.list.get(2).cast(pl.Int32).alias("Nmod"),
                tokens.list.get(3).cast(pl.Int32).alias("Ncanonical"),
                tokens.list.get(4).cast(pl.Int32).alias("Nother_mod"),
                tokens.list.get(5).cast(pl.Int32).alias("Ndelete"),
                tokens.list.get(6).cast(pl.Int32).alias("Nfail"),
                tokens.list.get(7).cast(pl.Int32).alias("Ndiff"),
                tokens.list.get(8).cast(pl.Int32).alias("Nnocall"),
            ]
        ).filter(pl.col("Nvalid_cov") > 0)
        second_expr = (
            pl.col("Nvalid_cov").alias("N_unmeth")
            if is_multi_mod
            else (pl.col("Nvalid_cov") - pl.col("Nmod")).clip(lower_bound=0).cast(pl.Int32).alias("N_unmeth")
        )
        qc_exprs = [
            pl.col("Nvalid_cov").alias("_qc_valid_cov"),
            pl.col("Ncanonical").alias("_qc_canonical"),
            pl.col("Nother_mod").alias("_qc_other_mod"),
            pl.col("Ndelete").alias("_qc_delete"),
            pl.col("Nfail").alias("_qc_fail"),
            pl.col("Ndiff").alias("_qc_diff"),
            pl.col("Nnocall").alias("_qc_nocall"),
        ]
        if is_multi_mod:
            qc_exprs.append((pl.col("mod_code") == mod_codes[0]).alias("_qc_keep"))
        lf = parsed.select(
            [
                pl.col("chrom"),
                pl.col("pos"),
                pl.col("strand"),
                pl.col("Nmod").alias("N_meth"),
                second_expr,
                *qc_exprs,
            ]
        )
        return lf, is_multi_mod

    # Pure space-delimited 18+ column file
    schema = dict(_BEDMETHYL_TAB_SCHEMA)
    for idx in range(18, n_cols):
        schema[f"_extra_{idx}"] = pl.Utf8
    raw_lf = pl.scan_csv(
        str(input_path),
        separator=" ",
        has_header=False,
        skip_rows=skip_rows,
        schema=schema,
        raise_if_empty=False,
    )
    filtered = raw_lf.filter(mod_filter & (pl.col("Nvalid_cov") > 0))
    second_expr = (
        pl.col("Nvalid_cov").alias("N_unmeth")
        if is_multi_mod
        else (pl.col("Nvalid_cov") - pl.col("Nmod")).clip(lower_bound=0).cast(pl.Int32).alias("N_unmeth")
    )
    qc_exprs = [
        pl.col("Nvalid_cov").alias("_qc_valid_cov"),
        pl.col("Ncanonical").alias("_qc_canonical"),
        pl.col("Nother_mod").alias("_qc_other_mod"),
        pl.col("Ndelete").alias("_qc_delete"),
        pl.col("Nfail").alias("_qc_fail"),
        pl.col("Ndiff").alias("_qc_diff"),
        pl.col("Nnocall").alias("_qc_nocall"),
    ]
    if is_multi_mod:
        qc_exprs.append((pl.col("mod_code") == mod_codes[0]).alias("_qc_keep"))
    lf = filtered.select(
        [
            pl.col("chrom"),
            pl.col("start").alias("pos"),
            pl.col("strand"),
            pl.col("Nmod").alias("N_meth"),
            second_expr,
            *qc_exprs,
        ]
    )
    return lf, is_multi_mod


def _build_pbcpg_lazyframe(input_path: Path) -> pl.LazyFrame:
    """Build a 4-column projected LazyFrame for PacBio ``pb-CpG-tools`` BED."""
    skip_rows, n_cols = _sniff_pbcpg(input_path)
    if n_cols == 0:
        return pl.DataFrame(
            schema={
                "chrom": pl.Utf8,
                "pos": pl.Int32,
                "N_meth": pl.Int32,
                "N_unmeth": pl.Int32,
            }
        ).lazy()

    if n_cols == 10:
        raw_lf = pl.scan_csv(
            str(input_path),
            separator="\t",
            has_header=False,
            skip_rows=skip_rows,
            schema=_PBCPG_COUNT_SCHEMA,
            raise_if_empty=False,
        )
        return raw_lf.select(
            [
                pl.col("chrom"),
                pl.col("start").alias("pos"),
                pl.col("modified_site_count").alias("N_meth"),
                pl.col("unmodified_site_count").alias("N_unmeth"),
            ]
        ).filter((pl.col("N_meth") + pl.col("N_unmeth")) > 0)

    raw_lf = pl.scan_csv(
        str(input_path),
        separator="\t",
        has_header=False,
        skip_rows=skip_rows,
        schema=_PBCPG_MODEL_SCHEMA,
        raise_if_empty=False,
    )
    return raw_lf.select(
        [
            pl.col("chrom"),
            pl.col("start").alias("pos"),
            pl.col("est_mod_count").round(0).cast(pl.Int32).alias("N_meth"),
            pl.col("est_unmod_count").round(0).cast(pl.Int32).alias("N_unmeth"),
        ]
    ).filter((pl.col("N_meth") + pl.col("N_unmeth")) > 0)


def _build_projected_lazyframe(
    input_path: Path,
    format: str,
    coordinate_base: str,
    mod_codes: list[str] | None = None,
) -> tuple[pl.LazyFrame, str, bool, bool]:
    """Build a projected LazyFrame for streaming conversion.

    Returns ``(lf, resolved_base, has_input_strand, is_multi_mod)``.
    Skips unused columns so Polars never parses unused floats or metadata.
    """
    skip_rows = _FORMAT_SKIP_ROWS[format]
    if format == "bedmethyl":
        resolved_base = "one_based" if coordinate_base == "one_based" else "zero_based"
        offset = -1 if resolved_base == "one_based" else 0
        lf, is_multi_mod = _build_bedmethyl_lazyframe(input_path, mod_codes or ["m"])
        if offset != 0:
            lf = lf.with_columns((pl.col("pos") + offset).cast(pl.Int32).alias("pos"))
        return lf, resolved_base, True, is_multi_mod

    if format == "pbcpg":
        resolved_base = "one_based" if coordinate_base == "one_based" else "zero_based"
        offset = -1 if resolved_base == "one_based" else 0
        lf = _build_pbcpg_lazyframe(input_path)
        if offset != 0:
            lf = lf.with_columns((pl.col("pos") + offset).cast(pl.Int32).alias("pos"))
        return lf, resolved_base, False, False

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
        return lf, resolved_base, False, False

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
    return lf, resolved_base, False, False


def _flush_chrom_arrays(
    chrom: str,
    p_chunks: list[np.ndarray],
    m_chunks: list[np.ndarray],
    u_chunks: list[np.ndarray],
    s_chunks: list[np.ndarray] | None = None,
    *,
    sample_name: str,
    context: str,
    row_group_size: int,
    merge_strands: bool,
    fasta: Any | None,
    fasta_lock: threading.Lock | None,
    temp_sample_dir: Path,
    prior_future: Future[_ChromFlushResult] | None,
    is_multi_mod: bool = False,
    allow_positional_dyad_merge: bool = True,
    defer_strand_merge: bool = False,
) -> _ChromFlushResult:
    """Process one chromosome's accumulated arrays and write ``part-0.parquet``.

    If ``prior_future`` is set (a chromosome reappeared in an interleaved
    multi-batch file), waits for the prior write, reads back the staged
    ``part-0.parquet``, concatenates, re-sorts/re-merges, and overwrites it.
    """
    part_dir = temp_sample_dir / f"chrom={chrom}"
    part_path = part_dir / "part-0.parquet"
    prior_strand_u8: np.ndarray | None = None
    has_input_strand = s_chunks is not None

    if prior_future is not None:
        prior_future.result()
        need_strand = has_input_strand or (fasta is not None)
        u_col = "coverage" if is_multi_mod else "N_unmeth"
        cols = ["pos", "strand", "N_meth", u_col] if need_strand else ["pos", "N_meth", u_col]
        prev = pl.read_parquet(str(part_path), columns=cols)
        p_chunks = [prev["pos"].to_numpy().astype(np.int32, copy=False), *p_chunks]
        m_chunks = [prev["N_meth"].to_numpy().astype(np.int32, copy=False), *m_chunks]
        u_chunks = [prev[u_col].to_numpy().astype(np.int32, copy=False), *u_chunks]
        if has_input_strand:
            assert s_chunks is not None
            s_chunks = [_strand_series_to_u8(prev["strand"]), *s_chunks]
        elif fasta is not None:
            prior_strand_u8 = _strand_series_to_u8(prev["strand"])

    p = p_chunks[0] if len(p_chunks) == 1 else np.concatenate(p_chunks)
    m = m_chunks[0] if len(m_chunks) == 1 else np.concatenate(m_chunks)
    u = u_chunks[0] if len(u_chunks) == 1 else np.concatenate(u_chunks)

    if len(p) == 0:
        return _ChromFlushResult()

    p = np.ascontiguousarray(p, dtype=np.int32)
    m = np.ascontiguousarray(m, dtype=np.int32)
    u = np.ascontiguousarray(u, dtype=np.int32)

    if has_input_strand:
        assert s_chunks is not None
        strand_u8 = s_chunks[0] if len(s_chunks) == 1 else np.concatenate(s_chunks)
        strand_u8 = np.ascontiguousarray(strand_u8, dtype=np.uint8)

        if is_multi_mod:
            # Sort by (pos, strand) so identical (pos, strand) mod rows are contiguous.
            is_sorted, _ = _check_sorted_and_merge_needed(p)
            if not is_sorted or (
                len(p) > 1 and bool(np.any((p[1:] == p[:-1]) & (strand_u8[1:] < strand_u8[:-1])))
            ):
                order = np.lexsort((strand_u8, p))
                p = p[order]
                strand_u8 = strand_u8[order]
                m = m[order]
                u = u[order]
            p, strand_u8, m, u = _collapse_multi_mod_rows(p, strand_u8, m, u)
        else:
            is_sorted, needs_merge = _check_sorted_and_merge_needed(p)
            if not is_sorted:
                order = np.argsort(p, kind="stable")
                p = p[order]
                strand_u8 = strand_u8[order]
                m = m[order]
                u = u[order]
            elif merge_strands and needs_merge and not bool(np.any(strand_u8 == ord("-"))):
                # Collapse exact duplicates only (never heuristic (p, p + 1) pairing)
                # when all rows share the same strand (e.g. '*' from --combine-strands).
                if bool(np.all(strand_u8 == strand_u8[0])):
                    first_strand = strand_u8[0]
                    p, m, u = _collapse_duplicate_positions(p, m, u)
                    strand_u8 = np.full(len(p), first_strand, dtype=np.uint8)

        n_minus = int(np.count_nonzero(strand_u8 == ord("-")))
        if merge_strands and n_minus > 0 and not defer_strand_merge:
            p, m, u, n_p, n_up, n_um = _merge_strand_labeled_cpgs(p, strand_u8, m, u)
            strand_col = pl.repeat("+", len(p), dtype=pl.Utf8, eager=True)
            stats = _ChromFlushResult(
                n_paired=n_p,
                n_unpaired_plus=n_up,
                n_unpaired_minus=n_um,
                has_minus=True,
            )
        else:
            strand_col = _strand_u8_to_series(strand_u8)
            stats = _ChromFlushResult(has_minus=n_minus > 0)
    elif fasta is None:
        is_sorted, needs_merge = _check_sorted_and_merge_needed(p)
        if not is_sorted:
            order = np.argsort(p, kind="stable")
            p = p[order]
            m = m[order]
            u = u[order]
        n_paired = 0
        if merge_strands and needs_merge:
            if allow_positional_dyad_merge:
                p, m, u, n_paired = _collapse_and_pair_sorted_cpgs(p, m, u)
            else:
                p, m, u = _collapse_duplicate_positions(p, m, u)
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


def _finalize_chrom_strand_merge(
    chrom: str,
    *,
    sample_name: str,
    context: str,
    row_group_size: int,
    temp_sample_dir: Path,
) -> _ChromFlushResult:
    """Merge ``+`` and ``-`` strands on a staged multi-mod chromosome partition."""
    part_path = temp_sample_dir / f"chrom={chrom}" / "part-0.parquet"
    df = pl.read_parquet(str(part_path), columns=["pos", "strand", "N_meth", "N_unmeth"])
    if df.is_empty():
        return _ChromFlushResult()
    p = np.ascontiguousarray(df["pos"].to_numpy(), dtype=np.int32)
    m = np.ascontiguousarray(df["N_meth"].to_numpy(), dtype=np.int32)
    u = np.ascontiguousarray(df["N_unmeth"].to_numpy(), dtype=np.int32)
    strand_u8 = np.ascontiguousarray(_strand_series_to_u8(df["strand"]), dtype=np.uint8)
    is_sorted, _ = _check_sorted_and_merge_needed(p)
    if not is_sorted:
        order = np.argsort(p, kind="stable")
        p = p[order]
        m = m[order]
        u = u[order]
        strand_u8 = strand_u8[order]
    p, m, u, n_p, n_up, n_um = _merge_strand_labeled_cpgs(p, strand_u8, m, u)
    if len(p) == 0:
        return _ChromFlushResult()
    cov = m + u
    n = len(p)
    sub = pl.DataFrame(
        {
            "chrom": pl.repeat(chrom, n, dtype=pl.Utf8, eager=True),
            "pos": pl.Series("pos", p, dtype=pl.Int32),
            "strand": pl.repeat("+", n, dtype=pl.Utf8, eager=True),
            "context": pl.repeat(context, n, dtype=pl.Utf8, eager=True),
            "N_meth": pl.Series("N_meth", m, dtype=pl.Int32),
            "N_unmeth": pl.Series("N_unmeth", u, dtype=pl.Int32),
            "coverage": pl.Series("coverage", cov, dtype=pl.Int32),
            "sample": pl.repeat(sample_name, n, dtype=pl.Utf8, eager=True),
        }
    )
    sub.write_parquet(
        str(part_path),
        compression="zstd",
        row_group_size=row_group_size,
    )
    return _ChromFlushResult(
        n_paired=n_p,
        n_unpaired_plus=n_up,
        n_unpaired_minus=n_um,
        has_minus=True,
    )


def _merge_multi_part_chrom(
    chrom: str,
    part_paths: list[Path],
    *,
    sample_name: str,
    context: str,
    row_group_size: int,
    merge_strands: bool,
    allow_positional_dyad_merge: bool,
    used_strand_labeled: bool,
    temp_sample_dir: Path,
) -> _ChromFlushResult:
    """Sum counts across multiple disjoint input parts for one chromosome."""
    p_list: list[np.ndarray] = []
    s_list: list[np.ndarray] = []
    m_list: list[np.ndarray] = []
    u_list: list[np.ndarray] = []
    for pp in part_paths:
        df = pl.read_parquet(str(pp), columns=["pos", "strand", "N_meth", "N_unmeth"])
        if df.is_empty():
            continue
        p_list.append(df["pos"].to_numpy().astype(np.int32, copy=False))
        s_list.append(_strand_series_to_u8(df["strand"]))
        m_list.append(df["N_meth"].to_numpy().astype(np.int32, copy=False))
        u_list.append(df["N_unmeth"].to_numpy().astype(np.int32, copy=False))

    if not p_list:
        return _ChromFlushResult()

    p = np.ascontiguousarray(p_list[0] if len(p_list) == 1 else np.concatenate(p_list), dtype=np.int32)
    strand_u8 = np.ascontiguousarray(
        s_list[0] if len(s_list) == 1 else np.concatenate(s_list), dtype=np.uint8
    )
    m = np.ascontiguousarray(m_list[0] if len(m_list) == 1 else np.concatenate(m_list), dtype=np.int32)
    u = np.ascontiguousarray(u_list[0] if len(u_list) == 1 else np.concatenate(u_list), dtype=np.int32)

    if len(p) > 1:
        order = np.lexsort((strand_u8, p))
        p = np.ascontiguousarray(p[order], dtype=np.int32)
        strand_u8 = np.ascontiguousarray(strand_u8[order], dtype=np.uint8)
        m = np.ascontiguousarray(m[order], dtype=np.int32)
        u = np.ascontiguousarray(u[order], dtype=np.int32)

    p, strand_u8, m, u = _collapse_pos_strand_sum(p, strand_u8, m, u)

    n_minus = int(np.count_nonzero(strand_u8 == ord("-")))
    if merge_strands and n_minus > 0:
        p, m, u, n_p, n_up, n_um = _merge_strand_labeled_cpgs(p, strand_u8, m, u)
        strand_col = pl.repeat("+", len(p), dtype=pl.Utf8, eager=True)
        stats = _ChromFlushResult(
            n_paired=n_p,
            n_unpaired_plus=n_up,
            n_unpaired_minus=n_um,
            has_minus=True,
        )
    elif merge_strands and not used_strand_labeled and allow_positional_dyad_merge:
        _, needs_merge = _check_sorted_and_merge_needed(p)
        n_paired = 0
        if needs_merge:
            p, m, u, n_paired = _collapse_and_pair_sorted_cpgs(p, m, u)
        strand_col = pl.repeat("*", len(p), dtype=pl.Utf8, eager=True)
        stats = _ChromFlushResult(n_paired=n_paired)
    else:
        strand_col = _strand_u8_to_series(strand_u8)
        stats = _ChromFlushResult()

    if len(p) == 0:
        return stats

    cov = m + u
    n = len(p)
    part_dir = temp_sample_dir / f"chrom={chrom}"
    part_dir.mkdir(exist_ok=True)
    pl.DataFrame(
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
    ).write_parquet(
        str(part_dir / "part-0.parquet"),
        compression="zstd",
        row_group_size=row_group_size,
    )
    return stats


def _convert_multi_file_sample(
    paths: list[Path],
    sample_name: str,
    output_dir: str,
    *,
    row_group_size: int,
    context: str,
    reference_fasta: str | None,
    merge_strands: bool,
    format: str,
    coordinate_base: str,
    canonical_only: bool,
    mod_code: str | None,
    _write_workers: int,
    _chunk_size: int,
    _qc_out: dict[str, int] | None = None,
) -> str:
    """Convert and sum multiple disjoint input files into one sample store."""
    out = Path(output_dir)
    out.mkdir(parents=True, exist_ok=True)
    _warmup_kernels()

    allow_positional_dyad_merge = format not in _PRECOMBINED_NO_HEURISTIC_FORMATS
    used_strand_labeled = (format == "bedmethyl") or (reference_fasta is not None)

    with tempfile.TemporaryDirectory(prefix=".epykit_convert_multi_", dir=out) as temp_root:
        temp_root_path = Path(temp_root)
        part_sample_dirs: list[Path] = []
        resolved_base = "zero_based"
        for idx, path in enumerate(paths):
            part_out = temp_root_path / f"part_{idx}"
            part_qc: dict[str, int] | None = {} if _qc_out is not None else None
            resolved_base = convert_sample(
                str(path),
                sample_name,
                str(part_out),
                row_group_size=row_group_size,
                context=context,
                reference_fasta=reference_fasta,
                merge_strands=False,
                format=format,
                coordinate_base=coordinate_base,
                canonical_only=canonical_only,
                mod_code=mod_code,
                _write_workers=_write_workers,
                _chunk_size=_chunk_size,
                _qc_out=part_qc,
            )
            if _qc_out is not None and part_qc:
                for k, v in part_qc.items():
                    _qc_out[k] = _qc_out.get(k, 0) + v
            part_sample_dirs.append(_sample_dir(part_out, sample_name))

        chrom_to_parts: dict[str, list[Path]] = {}
        for sdir in part_sample_dirs:
            for cdir in sorted(sdir.glob("chrom=*")):
                chrom = cdir.name.split("=", 1)[1]
                part_file = cdir / "part-0.parquet"
                if part_file.exists():
                    chrom_to_parts.setdefault(chrom, []).append(part_file)

        temp_sample_dir = _sample_dir(temp_root_path / "merged", sample_name)
        temp_sample_dir.mkdir(parents=True)

        workers = max(1, int(_write_workers))
        with ThreadPoolExecutor(max_workers=workers) as pool:
            futs = [
                pool.submit(
                    _merge_multi_part_chrom,
                    chrom,
                    part_files,
                    sample_name=sample_name,
                    context=context,
                    row_group_size=row_group_size,
                    merge_strands=merge_strands,
                    allow_positional_dyad_merge=allow_positional_dyad_merge,
                    used_strand_labeled=used_strand_labeled,
                    temp_sample_dir=temp_sample_dir,
                )
                for chrom, part_files in sorted(chrom_to_parts.items())
            ]
            results = [f.result() for f in futs]

        if merge_strands and not used_strand_labeled:
            n_paired_total = sum(r.n_paired for r in results)
            if n_paired_total > 0:
                logger.warning(
                    "convert: merge_strands=True but no reference_fasta given — "
                    "CpG dyads are merged by position (strand-free heuristic). "
                    "Paired %d dyads. "
                    "For guaranteed strand-aware merging pass reference_fasta=.",
                    n_paired_total,
                )
        elif merge_strands and used_strand_labeled:
            n_paired_total = sum(r.n_paired for r in results)
            n_up_total = sum(r.n_unpaired_plus for r in results)
            n_um_total = sum(r.n_unpaired_minus for r in results)
            _log_strand_pairing_warning(n_paired_total, n_up_total, n_um_total)

        _promote_sample_dir(temp_sample_dir, _sample_dir(out, sample_name))

    return resolved_base


# Public API


def convert_sample(
    input_path: str | Path | Sequence[str | Path],
    sample_name: str,
    output_dir: str,
    row_group_size: int = 1_000_000,
    context: str = "CpG",
    reference_fasta: str | None = None,
    merge_strands: bool = True,
    format: str = "bismark",
    coordinate_base: str = "auto",
    canonical_only: bool = False,
    mod_code: str | None = None,
    *,
    _write_workers: int = 2,
    _chunk_size: int = 1_000_000,
    _qc_out: dict[str, int] | None = None,
) -> str:
    """Convert a methylation call file into a partitioned Parquet methylstore.

    Parameters
    ----------
    input_path : str
        Path to the input ``.cov`` / ``.bedGraph`` / ``.bed`` / ``.bedmethyl``
        (plain or ``.gz``) file.
    sample_name : str
        Sample identifier written into the ``sample`` column.
    output_dir : str
        Directory where Parquet partitions will be written. A completed
        conversion replaces this sample's directory, including old partitions.
    row_group_size : int
        Approximate Parquet row-group size (default 1 000 000).
    context : str
        Methylation context label stored in the ``context`` column
        ("CpG", "CHG", "CHH"). Default "CpG".
    reference_fasta : str, optional
        Path to an indexed reference FASTA. For formats without an explicit
        strand column, strand is inferred from the reference base at each
        position; without it, strand defaults to ``"*"``. Ignored for
        ``format="bedmethyl"``, which carries explicit strands in column 6.
    merge_strands : bool
        If True (default), merge ``+`` and ``-`` strand CpG pairs into single
        sites at the ``+`` strand position. Pre-combined inputs (e.g.
        ``bedmethyl`` with ``.`` strand from ``modkit --combine-strands``, or
        PacBio ``pbcpg``) are never heuristically re-paired.
    format : {"bismark", "methyldackel", "combined_strand_bed", "bedmethyl", "pbcpg"}
        Source format:

        * ``"bismark"`` (default): 6-column Bismark ``.cov[.gz]``.
        * ``"methyldackel"``: 6-column MethylDackel ``.bedGraph[.gz]`` (skips
          the leading ``track`` header).
        * ``"combined_strand_bed"``: 12-column strand-collapsed BED.
        * ``"bedmethyl"``: 18-column ONT ``modkit pileup`` / ENCODE bedMethyl
          (tab-delimited or legacy mixed tab+space, optional header).
        * ``"pbcpg"``: PacBio ``pb-CpG-tools`` 9-column (``model``) or
          10-column (``count``) BED.
    coordinate_base : {"auto", "one_based", "zero_based"}
        Input coordinate convention. ``"auto"`` (default) detects 1-based
        Bismark ``.cov`` (``start == end``) vs 0-based inputs and shifts so
        ``pos`` is always 0-based. Override to force the convention.
    canonical_only : bool
        If True, keep only the fixed human-style chromosome set (``1``-``22``,
        ``X``, ``Y``, ``M``/``MT``, with or without a ``chr`` prefix; see
        :mod:`epykit._chroms`) and drop every other contig before strand
        handling and the partition write. One INFO line names the dropped
        contigs. Default False keeps every contig in the input.
    mod_code : str, optional
        Modification code filter for ``format="bedmethyl"`` (default ``"m"``
        for 5mC when ``format="bedmethyl"``; must be ``None`` for other
        formats). Pass ``"h"`` for 5hmC, or ``"m+h"`` to sum 5mC + 5hmC
        against ``Nvalid_cov`` for WGBS-equivalent total modified cytosine.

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

    _, mod_codes = _normalize_mod_code(format, mod_code)
    allow_positional_dyad_merge = format not in _PRECOMBINED_NO_HEURISTIC_FORMATS

    paths = _normalize_input_paths(input_path)
    if len(paths) > 1:
        return _convert_multi_file_sample(
            paths,
            sample_name,
            output_dir,
            row_group_size=row_group_size,
            context=context,
            reference_fasta=reference_fasta,
            merge_strands=merge_strands,
            format=format,
            coordinate_base=coordinate_base,
            canonical_only=canonical_only,
            mod_code=mod_code,
            _write_workers=_write_workers,
            _chunk_size=_chunk_size,
            _qc_out=_qc_out,
        )

    p = paths[0]
    out = Path(output_dir)
    out.mkdir(parents=True, exist_ok=True)

    lf, resolved_base, has_input_strand, is_multi_mod = _build_projected_lazyframe(
        p, format, coordinate_base, mod_codes=mod_codes
    )

    fasta = (
        _open_fasta(reference_fasta)
        if (reference_fasta is not None and not has_input_strand)
        else None
    )
    fasta_lock = threading.Lock() if fasta is not None else None

    _warmup_kernels()

    seen_chroms: set[str] = set()
    cur_chrom: str | None = None
    p_buf: list[np.ndarray] = []
    m_buf: list[np.ndarray] = []
    u_buf: list[np.ndarray] = []
    s_buf: list[np.ndarray] = []
    deferred: dict[
        str, tuple[list[np.ndarray], list[np.ndarray], list[np.ndarray], list[np.ndarray]]
    ] = {}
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

            defer_strand_merge = is_multi_mod and merge_strands
            workers = max(1, int(_write_workers))
            with ThreadPoolExecutor(max_workers=workers) as writer_pool:

                def _submit_chrom(
                    chrom: str,
                    pc: list[np.ndarray],
                    mc: list[np.ndarray],
                    uc: list[np.ndarray],
                    sc: list[np.ndarray] | None,
                ) -> None:
                    prior = chrom_futures.get(chrom)
                    fut = writer_pool.submit(
                        _flush_chrom_arrays,
                        chrom,
                        pc,
                        mc,
                        uc,
                        sc,
                        sample_name=sample_name,
                        context=context,
                        row_group_size=row_group_size,
                        merge_strands=merge_strands,
                        fasta=fasta,
                        fasta_lock=fasta_lock,
                        temp_sample_dir=temp_sample_dir,
                        prior_future=prior,
                        is_multi_mod=is_multi_mod,
                        allow_positional_dyad_merge=allow_positional_dyad_merge,
                        defer_strand_merge=defer_strand_merge,
                    )
                    chrom_futures[chrom] = fut
                    all_futures.append(fut)

                def _flush_current() -> None:
                    nonlocal cur_chrom, p_buf, m_buf, u_buf, s_buf
                    if cur_chrom is None:
                        return
                    _submit_chrom(
                        cur_chrom,
                        p_buf,
                        m_buf,
                        u_buf,
                        s_buf if has_input_strand else None,
                    )
                    cur_chrom = None
                    p_buf = []
                    m_buf = []
                    u_buf = []
                    s_buf = []

                def _flush_deferred() -> None:
                    nonlocal deferred_rows
                    for ch, (pc, mc, uc, sc) in list(deferred.items()):
                        _submit_chrom(ch, pc, mc, uc, sc if has_input_strand else None)
                    deferred.clear()
                    deferred_rows = 0

                for batch in _iter_batches(lf, chunk_size=_chunk_size):
                    if batch.height == 0:
                        continue
                    if _qc_out is not None:
                        _accumulate_bedmethyl_qc(batch, canonical_only, _qc_out)
                    rle = batch["chrom"].rle().struct.unnest()
                    run_vals = rle["value"].to_list()
                    run_lens = rle["len"].to_numpy()
                    seen_chroms.update(run_vals)

                    pos_np = batch["pos"].to_numpy()
                    meth_np = batch["N_meth"].to_numpy()
                    unmeth_np = batch["N_unmeth"].to_numpy()
                    strand_np = _strand_series_to_u8(batch["strand"]) if has_input_strand else None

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
                                if strand_np is not None:
                                    s_buf.append(strand_np[start:end].copy())
                            else:
                                p_buf.append(pos_np)
                                m_buf.append(meth_np)
                                u_buf.append(unmeth_np)
                                if strand_np is not None:
                                    s_buf.append(strand_np)
                            start = end
                    else:
                        if cur_chrom is not None:
                            deferred[cur_chrom] = (p_buf, m_buf, u_buf, s_buf)
                            deferred_rows += sum(len(a) for a in p_buf)
                            cur_chrom = None
                            p_buf = []
                            m_buf = []
                            u_buf = []
                            s_buf = []
                        start = 0
                        for chrom, length in zip(run_vals, run_lens, strict=True):
                            end = start + int(length)
                            if canonical_only and not is_canonical_chrom(chrom):
                                start = end
                                continue
                            entry = deferred.get(chrom)
                            if entry is None:
                                entry = ([], [], [], [])
                                deferred[chrom] = entry
                            entry[0].append(pos_np[start:end].copy())
                            entry[1].append(meth_np[start:end].copy())
                            entry[2].append(unmeth_np[start:end].copy())
                            if strand_np is not None:
                                entry[3].append(strand_np[start:end].copy())
                            deferred_rows += end - start
                            start = end
                        if deferred_rows >= _DEFERRED_ROW_LIMIT:
                            _flush_deferred()

                _flush_current()
                if deferred:
                    _flush_deferred()

                # Gather all flush futures first (propagating any worker exception).
                results = [fut.result() for fut in all_futures]

                # For multi-mod bedMethyl (e.g. 'm+h') with explicit +/- strands,
                # run CpG dyad merging once per chromosome after all mod rows
                # have been collapsed so interleaved batches stay exact.
                if defer_strand_merge:
                    chroms_to_merge = [
                        ch
                        for ch, fut in chrom_futures.items()
                        if fut.result().has_minus
                    ]
                    if chroms_to_merge:
                        merge_futs = [
                            writer_pool.submit(
                                _finalize_chrom_strand_merge,
                                ch,
                                sample_name=sample_name,
                                context=context,
                                row_group_size=row_group_size,
                                temp_sample_dir=temp_sample_dir,
                            )
                            for ch in chroms_to_merge
                        ]
                        results = [mf.result() for mf in merge_futs]

            if canonical_only and seen_chroms:
                filter_canonical_logged(sorted(seen_chroms), context=f"convert/{sample_name}")

            used_strand_labeled = has_input_strand or (reference_fasta is not None)
            if merge_strands and not used_strand_labeled:
                n_paired_total = sum(r.n_paired for r in results)
                if n_paired_total > 0:
                    logger.warning(
                        "convert: merge_strands=True but no reference_fasta given — "
                        "CpG dyads are merged by position (strand-free heuristic). "
                        "Paired %d dyads. "
                        "For guaranteed strand-aware merging pass reference_fasta=.",
                        n_paired_total,
                    )
            elif merge_strands and used_strand_labeled:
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
    input_path: str | Path | Sequence[str | Path],
    sample_name: str,
    output_dir: str,
    row_group_size: int = 1_000_000,
    context: str = "CpG",
    reference_fasta: str | None = None,
    format: str = "bismark",
    coordinate_base: str = "auto",
    canonical_only: bool = False,
    merge_strands: bool = True,
    mod_code: str | None = None,
    *,
    _write_workers: int = 2,
) -> bool:
    """Convert a sample unless a valid on-disk conversion already exists.

    Returns True when a fresh conversion was performed, False when the
    existing partitioned store was reused without changes. The conversion
    settings, including ``canonical_only``, ``merge_strands``, and
    ``mod_code``, are part of the per-sample manifest; a sample cached under
    different settings is rebuilt and its whole partition directory replaced,
    so no stale contig survives.
    """
    source_paths = _normalize_input_paths(input_path)
    output_root = Path(output_dir)
    output_root.mkdir(parents=True, exist_ok=True)

    canonical_mod_code, _ = _normalize_mod_code(format, mod_code)

    final_sample_dir = _sample_dir(output_root, sample_name)
    if _can_reuse_sample(
        source_paths,
        final_sample_dir,
        row_group_size,
        format=format,
        coordinate_base=coordinate_base,
        canonical_only=canonical_only,
        merge_strands=merge_strands,
        mod_code=canonical_mod_code,
    ):
        return False

    temp_root = output_root.parent / f".{output_root.name}.{sample_name}.tmp"
    if temp_root.exists():
        shutil.rmtree(temp_root)

    try:
        qc_counts: dict[str, int] | None = {} if format == "bedmethyl" else None
        resolved_base = convert_sample(
            source_paths,
            sample_name,
            str(temp_root),
            row_group_size=row_group_size,
            context=context,
            reference_fasta=reference_fasta,
            merge_strands=merge_strands,
            format=format,
            coordinate_base=coordinate_base,
            canonical_only=canonical_only,
            mod_code=canonical_mod_code,
            _write_workers=_write_workers,
            _qc_out=qc_counts,
        )
        temp_sample_dir = _sample_dir(temp_root, sample_name)
        chroms = _expected_chrom_dirs(temp_sample_dir)
        longread_qc = _finalize_longread_qc(qc_counts) if qc_counts is not None else None
        manifest = _SampleManifest(
            sample_name=sample_name,
            source=_source_signature(source_paths),
            chroms=chroms,
            row_group_size=row_group_size,
            format=format,
            coordinate_base=coordinate_base,
            resolved_coordinate_base=resolved_base,
            canonical_only=canonical_only,
            merge_strands=merge_strands,
            mod_code=canonical_mod_code,
            longread_qc=longread_qc,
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
