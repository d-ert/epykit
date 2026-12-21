from __future__ import annotations

import csv
import logging
import os
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import polars as pl

from ._cache import count_store_rows as _count_store_rows
from ._cache import sample_dir as _sample_dir
from ._convert_kernels import _warmup_kernels
from .convert import _can_reuse_sample, ensure_converted_sample
from .methyldata import MethylData

logger = logging.getLogger(__name__)

_DEFAULT_ROW_GROUP_SIZE = 1_000_000
_AUTO_MAX_SAMPLE_JOBS = 8


def _resolve_n_jobs(n_jobs: int | None, n_tasks: int) -> int:
    """Resolve sample-level concurrency.

    * ``None`` (default): bounded CPU-scaled auto-parallelism
      ``min(max(1, cpu_count // 3), 8, n_tasks)``.
    * ``-1``: up to ``min(cpu_count, n_tasks)``.
    * ``>= 1``: explicit cap ``min(n_jobs, n_tasks)``.
    """
    if n_jobs is not None and n_jobs != -1 and n_jobs < 1:
        raise ValueError(f"n_jobs must be None, -1, or >= 1; got {n_jobs!r}")
    if n_tasks <= 1:
        return 1
    cpus = os.cpu_count() or 1
    if n_jobs is None:
        return min(max(1, cpus // 3), _AUTO_MAX_SAMPLE_JOBS, n_tasks)
    if n_jobs == -1:
        return min(cpus, n_tasks)
    return min(int(n_jobs), n_tasks)


def _convert_samples_batch(
    files: list[tuple[str, str]],
    cache_store_dir: str,
    *,
    context: str,
    reference_fasta: str | None,
    source_format: str,
    coordinate_base: str,
    canonical_only: bool,
    merge_strands: bool,
    n_jobs: int | None,
    mod_code: str | None = None,
) -> None:
    """Convert a batch of samples into ``cache_store_dir`` with bounded parallelism."""
    store_root = Path(cache_store_dir)
    store_root.mkdir(parents=True, exist_ok=True)

    # Identify uncached samples up front so cached runs never spin up a pool
    # or warm up Numba kernels unnecessarily.
    uncached_indices: list[int] = []
    for idx, (path, sample_id) in enumerate(files):
        sample_path = _sample_dir(store_root, sample_id)
        if not _can_reuse_sample(
            path,
            sample_path,
            _DEFAULT_ROW_GROUP_SIZE,
            format=source_format,
            coordinate_base=coordinate_base,
            canonical_only=canonical_only,
            merge_strands=merge_strands,
            mod_code=mod_code,
        ):
            uncached_indices.append(idx)

    # Guard against duplicate sample_ids racing on the same output directory.
    sample_ids = [sid for _, sid in files]
    has_duplicate_ids = len(sample_ids) != len(set(sample_ids))
    effective_jobs = (
        1 if has_duplicate_ids else _resolve_n_jobs(n_jobs, len(uncached_indices))
    )

    converted_flags: dict[int, bool] = {idx: False for idx in range(len(files))}

    if effective_jobs <= 1:
        for idx in uncached_indices:
            path, sample_id = files[idx]
            converted_flags[idx] = ensure_converted_sample(
                path,
                sample_id,
                cache_store_dir,
                context=context,
                reference_fasta=reference_fasta,
                format=source_format,
                coordinate_base=coordinate_base,
                canonical_only=canonical_only,
                merge_strands=merge_strands,
                mod_code=mod_code,
                _write_workers=2,
            )
    else:
        _warmup_kernels()

        def _convert_one(idx: int) -> tuple[int, bool]:
            path, sample_id = files[idx]
            converted = ensure_converted_sample(
                path,
                sample_id,
                cache_store_dir,
                context=context,
                reference_fasta=reference_fasta,
                format=source_format,
                coordinate_base=coordinate_base,
                canonical_only=canonical_only,
                merge_strands=merge_strands,
                mod_code=mod_code,
                _write_workers=1,
            )
            return idx, converted

        with ThreadPoolExecutor(max_workers=effective_jobs) as pool:
            futures = [pool.submit(_convert_one, idx) for idx in uncached_indices]
            for fut in futures:
                idx, converted = fut.result()
                converted_flags[idx] = converted

    for idx, (_, sample_id) in enumerate(files):
        status = "converted" if converted_flags[idx] else "cached"
        logger.info("  %s: %s", sample_id, status)


def _epykit_version() -> str:
    try:
        from . import __version__

        return __version__
    except ImportError:
        return "0.0.0+unknown"


def _build_obs_from_samplesheet(
    samplesheet: str,
    treatment_group: str | None,
    control_group: str | None,
    groups: list[str] | None,
) -> tuple[list[dict], list[tuple[str, str]]]:
    """Parse the samplesheet CSV into obs rows and (path, sample_id) pairs.

    Shared by every read_* entry point so format-specific code can focus
    on the conversion step.
    """
    try:
        with open(samplesheet) as handle:
            rows = list(csv.DictReader(handle))
    except FileNotFoundError as exc:
        raise FileNotFoundError(f"samplesheet not found: {samplesheet}") from exc

    required = {"sample_id", "group", "path"}
    if not rows:
        raise ValueError("samplesheet contains no rows")
    missing_cols = required - set(rows[0].keys())
    if missing_cols:
        raise ValueError(f"samplesheet missing required columns: {sorted(missing_cols)}")

    if groups is not None:
        allowed = set(groups)
    elif treatment_group is not None and control_group is not None:
        allowed = {treatment_group, control_group}
    else:
        raise ValueError(
            "Either pass (treatment_group, control_group) for binary mode "
            "or groups=[...] for multi-group mode."
        )

    obs_rows: list[dict] = []
    files: list[tuple[str, str]] = []
    for row in rows:
        group = row["group"]
        if group not in allowed:
            continue
        obs_row = {
            "sample_id": row["sample_id"],
            "group": group,
            "path": row["path"],
        }
        if treatment_group is not None:
            obs_row["treatment"] = 1 if group == treatment_group else 0
        for key, value in row.items():
            if key not in {"sample_id", "group", "path"}:
                obs_row[key] = value
        obs_rows.append(obs_row)
        files.append((row["path"], row["sample_id"]))

    if not obs_rows:
        raise ValueError(
            f"No samples matched the requested groups from samplesheet. groups={sorted(allowed)}"
        )
    return obs_rows, files


def _read_methylation_samplesheet(
    samplesheet: str,
    *,
    pipeline: str,
    source_format: str,
    treatment_group: str | None,
    control_group: str | None,
    groups: list[str] | None,
    assembly: str,
    store_dir: str,
    context: str,
    reference_fasta: str | None,
    coordinate_base: str = "auto",
    canonical_only: bool = False,
    merge_strands: bool = True,
    n_jobs: int | None = None,
    mod_code: str | None = None,
    assay: str = "wgbs",
) -> MethylData:
    """Backend shared by samplesheet readers (Bismark, MethylDackel, bedMethyl, pb-CpG-tools)."""
    obs_rows, files = _build_obs_from_samplesheet(
        samplesheet,
        treatment_group,
        control_group,
        groups,
    )

    analysis_root = Path(store_dir)
    cache_store_dir = str(analysis_root / ".cache" / "raw")
    _convert_samples_batch(
        files,
        cache_store_dir,
        context=context,
        reference_fasta=reference_fasta,
        source_format=source_format,
        coordinate_base=coordinate_base,
        canonical_only=canonical_only,
        merge_strands=merge_strands,
        n_jobs=n_jobs,
        mod_code=mod_code,
    )

    n_sites_raw = _count_store_rows(cache_store_dir)
    uns: dict = {
        "samplesheet": samplesheet,
        "pipeline": pipeline,
        "source_format": source_format,
        "assay": assay,
        "epykit_version": _epykit_version(),
    }
    if mod_code is not None:
        uns["mod_code"] = mod_code
    if source_format == "bedmethyl":
        from .qc import longread_qc_report

        sample_ids = [sid for _, sid in files]
        lr_qc_df = longread_qc_report(cache_store_dir, sample_ids)
        if lr_qc_df.height > 0:
            uns["longread_qc"] = lr_qc_df
    if n_sites_raw is not None:
        uns["n_sites_raw"] = n_sites_raw
    uns["_store_history"] = [{"step": "raw", "path": cache_store_dir, "n_sites": n_sites_raw}]

    md = MethylData(
        obs=pl.DataFrame(obs_rows),
        store=cache_store_dir,
        assembly=assembly,
        context=context,
        uns=uns,
    )
    md.analysis_root = str(analysis_root)
    return md


def read_bismark(
    samplesheet: str,
    treatment_group: str | None = None,
    control_group: str | None = None,
    assembly: str = "unknown",
    store_dir: str = "methyl_store",
    context: str = "CpG",
    reference_fasta: str | None = None,
    groups: list[str] | None = None,
    coordinate_base: str = "auto",
    canonical_only: bool = False,
    merge_strands: bool = True,
    n_jobs: int | None = None,
) -> MethylData:
    """Read a samplesheet of Bismark ``.cov[.gz]`` files into a MethylData.

    Expected samplesheet columns: sample_id, group, path

    Two operating modes:

    * Binary (legacy, default): pass ``treatment_group`` and
      ``control_group``. Only those two groups are kept; ``obs.treatment``
      is set to 1 for treatment-group samples and 0 for control.
    * Multi-group : pass ``groups=[g1, g2, ...]`` to load any
      subset of groups. ``obs.treatment`` is added only if
      ``treatment_group`` is also supplied; otherwise the column is
      omitted and downstream code falls back to formula-based contrasts.

    Parameters
    ----------
    reference_fasta : str, optional
        Path to an indexed FASTA file (a ``.fai`` index must exist alongside
        it).  When supplied, strand is inferred from the reference base at
        each position (C → ``+``; G → ``-``) and CpG-dyad merging uses
        exact strand labels — this is the **recommended** path for two-strand
        ``bismark_methylation_extractor`` output.

        Without a reference, strand defaults to ``"*"`` for all rows and
        CpG-dyad merging (``merge_strands=True``, which is the default in the
        converter) falls back to a **position-based heuristic**: each position
        P is paired with P+1 using a greedy left-to-right pass per chromosome.
        This correctly handles the common case (well-separated dyads, both
        strands present) but can mis-pair sites when a leading - strand row
        has no corresponding + strand row.  A warning is emitted; pass
        ``reference_fasta=`` to guarantee correct strand-aware merging.
        Files that are already strand-collapsed (e.g. from ``bismark2bedGraph``
        or ``coverage2cytosine``) are unaffected by either path.
    canonical_only : bool, default False
        Keep only the fixed human-style chromosome set (``1``-``22``, ``X``,
        ``Y``, ``M``/``MT``, with or without a ``chr`` prefix) at conversion
        time, so unplaced / alt contigs never reach the store. The setting
        is part of the per-sample conversion cache: changing it rebuilds
        the sample. Not a species-aware check; see :mod:`epykit._chroms`.
    merge_strands : bool, default True
        If True, merge symmetric CpG dyads (+/- strand) into a single site.
        Recorded in the per-sample conversion manifest so toggling rebuilds
        the sample cleanly.
    n_jobs : int or None, default None
        Number of samples to convert concurrently via threads. ``None`` uses
        bounded CPU-scaled auto-parallelism
        ``min(max(1, cpu_count // 3), 8, n_uncached)``; pass ``1`` for
        strictly sequential conversion or ``-1`` to use up to ``cpu_count``.
    """
    return _read_methylation_samplesheet(
        samplesheet,
        pipeline="bismark",
        source_format="bismark",
        canonical_only=canonical_only,
        treatment_group=treatment_group,
        control_group=control_group,
        groups=groups,
        assembly=assembly,
        store_dir=store_dir,
        context=context,
        reference_fasta=reference_fasta,
        coordinate_base=coordinate_base,
        merge_strands=merge_strands,
        n_jobs=n_jobs,
    )


def read_methyldackel(
    samplesheet: str,
    treatment_group: str | None = None,
    control_group: str | None = None,
    assembly: str = "unknown",
    store_dir: str = "methyl_store",
    context: str = "CpG",
    reference_fasta: str | None = None,
    groups: list[str] | None = None,
    coordinate_base: str = "auto",
    canonical_only: bool = False,
    merge_strands: bool = True,
    n_jobs: int | None = None,
) -> MethylData:
    """Read a samplesheet of MethylDackel ``.bedGraph[.gz]`` files into a
    MethylData.

    MethylDackel's ``extract`` output uses the same 6-column layout as
    Bismark ``.cov`` (``chrom, start, end, percent, M, U``) with one
    ``track`` header line at the top; that header is skipped automatically.

    Parameters are identical to :func:`read_bismark`; ``path`` entries in
    the samplesheet point at MethylDackel ``.bedGraph[.gz]`` files instead
    of Bismark ``.cov[.gz]``.
    """
    return _read_methylation_samplesheet(
        samplesheet,
        pipeline="methyldackel",
        source_format="methyldackel",
        canonical_only=canonical_only,
        treatment_group=treatment_group,
        control_group=control_group,
        groups=groups,
        assembly=assembly,
        store_dir=store_dir,
        context=context,
        reference_fasta=reference_fasta,
        coordinate_base=coordinate_base,
        merge_strands=merge_strands,
        n_jobs=n_jobs,
    )


def read_combined_strand_bed(
    samplesheet: str,
    treatment_group: str | None = None,
    control_group: str | None = None,
    assembly: str = "unknown",
    store_dir: str = "methyl_store",
    context: str = "CpG",
    reference_fasta: str | None = None,
    groups: list[str] | None = None,
    canonical_only: bool = False,
    merge_strands: bool = True,
    n_jobs: int | None = None,
) -> MethylData:
    """Read a samplesheet of 12-column strand-collapsed methylation BEDs.

    File schema (one row per CpG, tab-separated, no header)::

        chrom  start  end  fwd_M  fwd_T  fwd_pct  rev_M  rev_T  rev_pct  M  T  pct

    Columns 4-6 are the forward-strand counts ``(N_meth, coverage, %)``;
    7-9 are reverse-strand; 10-12 are the strand-collapsed total used
    when the upstream pipeline merged the two Cs of each CpG dyad
    onto a single position. epykit consumes the combined triplet:

      * ``N_meth``     = col 10 (M)
      * ``coverage``   = col 11 (T)
      * ``N_unmeth``   = col 11 - col 10
      * ``methylation_percent`` = col 12

    This is the format emitted by a number of in-house WGBS pipelines
    that merge CpG dyads before downstream analysis (e.g. the ``.bed.gz``
    files distributed under GEO accession GSE263850).

    Parameters are identical to :func:`read_bismark`; ``path`` entries
    in the samplesheet point at ``.bed`` / ``.bed.gz`` files in the
    12-column layout.
    """
    return _read_methylation_samplesheet(
        samplesheet,
        pipeline="combined_strand_bed",
        source_format="combined_strand_bed",
        canonical_only=canonical_only,
        treatment_group=treatment_group,
        control_group=control_group,
        groups=groups,
        assembly=assembly,
        store_dir=store_dir,
        context=context,
        reference_fasta=reference_fasta,
        merge_strands=merge_strands,
        n_jobs=n_jobs,
    )


def read_bedmethyl(
    samplesheet: str,
    treatment_group: str | None = None,
    control_group: str | None = None,
    assembly: str = "unknown",
    store_dir: str = "methyl_store",
    context: str = "CpG",
    mod_code: str = "m",
    groups: list[str] | None = None,
    canonical_only: bool = False,
    merge_strands: bool = True,
    n_jobs: int | None = None,
) -> MethylData:
    """Read a samplesheet of ONT ``modkit pileup`` / ENCODE bedMethyl files.

    Supports both modern 18-column tab-delimited bedMethyl (including
    ``wf-human-variation`` / ``modkit pileup --only-tabs`` and optional
    ``--header`` rows) and legacy mixed tab+space ``modkit`` output (tabs
    for columns 1-9, spaces for columns 10-18).

    Because ``modkit`` outputs with Dorado ``5mCG_5hmCG`` (or ``6mA``) models
    interleave multiple modification codes at the same coordinate, rows are
    filtered by ``mod_code``:

    * ``mod_code="m"`` (default): 5mC only (``N_meth = Nmod``,
      ``N_unmeth = Nvalid_cov - Nmod``).
    * ``mod_code="h"``: 5hmC only.
    * ``mod_code="m+h"``: **WGBS-equivalent** total modified cytosine
      (sums ``Nmod`` across ``m`` and ``h`` at each ``(chrom, pos, strand)``
      against ``Nvalid_cov``).

    Explicit ``+`` / ``-`` strand labels in column 6 are merged directly
    without needing a ``reference_fasta``; already strand-combined inputs
    (``strand == "."``, from ``modkit pileup --combine-strands``) are stored
    with ``strand="*"`` without heuristic dyad pairing.

    To combine split files belonging to the same sample (for example, ONT
    ``wf-human-variation`` outputs ``hap1`` + ``hap2`` + ``ungrouped``, or
    multiple flowcells), join their paths with ``";"`` in the samplesheet's
    ``path`` column (e.g. ``"s1.1.bedmethyl.gz;s1.2.bedmethyl.gz;s1.ungrouped.bedmethyl.gz"``).
    Disjoint read counts are summed per site after per-file ``mod_code``
    resolution.

    Parameters are otherwise identical to :func:`read_bismark`.
    """
    return _read_methylation_samplesheet(
        samplesheet,
        pipeline="bedmethyl",
        source_format="bedmethyl",
        assay="ont",
        mod_code=mod_code,
        canonical_only=canonical_only,
        treatment_group=treatment_group,
        control_group=control_group,
        groups=groups,
        assembly=assembly,
        store_dir=store_dir,
        context=context,
        reference_fasta=None,
        coordinate_base="auto",
        merge_strands=merge_strands,
        n_jobs=n_jobs,
    )


def read_pbcpg(
    samplesheet: str,
    treatment_group: str | None = None,
    control_group: str | None = None,
    assembly: str = "unknown",
    store_dir: str = "methyl_store",
    context: str = "CpG",
    reference_fasta: str | None = None,
    groups: list[str] | None = None,
    canonical_only: bool = False,
    merge_strands: bool = True,
    n_jobs: int | None = None,
) -> MethylData:
    """Read a samplesheet of PacBio ``pb-CpG-tools`` BED files.

    Ingests output from ``aligned_bam_to_cpg_scores`` (``combined``, ``hap1``,
    or ``hap2`` BED / ``.bed.gz`` files), skipping ``##`` metadata and ``#``
    header lines automatically and auto-detecting:

    * **10-column ``--pileup-mode count``**: uses exact integer
      ``modified_site_count`` and ``unmodified_site_count`` (columns 7-8).
    * **9-column ``--pileup-mode model``**: rounds ``est_mod_count`` and
      ``est_unmod_count`` (columns 7-8) to ``Int32``.

    ``pb-CpG-tools`` outputs are 0-based and already strand-combined, so
    heuristic ``(p, p + 1)`` dyad pairing is never applied.

    Parameters are otherwise identical to :func:`read_bismark`.
    """
    return _read_methylation_samplesheet(
        samplesheet,
        pipeline="pbcpg",
        source_format="pbcpg",
        assay="pacbio",
        canonical_only=canonical_only,
        treatment_group=treatment_group,
        control_group=control_group,
        groups=groups,
        assembly=assembly,
        store_dir=store_dir,
        context=context,
        reference_fasta=reference_fasta,
        coordinate_base="auto",
        merge_strands=merge_strands,
        n_jobs=n_jobs,
    )


def _build_phased_obs_from_samplesheet(
    samplesheet: str,
) -> tuple[list[dict], list[tuple[str, str]]]:
    """Parse a phased samplesheet (wide or long layout) into obs rows and files.

    Supported CSV layouts:

    * **Wide layout**: ``sample_id, hap1_path, hap2_path`` (plus optional
      ``group`` and covariate columns). Expands each donor row into two
      haplotype entries (``<sample_id>_hap1`` with ``treatment=1`` and
      ``<sample_id>_hap2`` with ``treatment=0``), preserving ``donor=sample_id``.
    * **Long layout**: ``sample_id, donor, haplotype, path`` (where
      ``haplotype`` is one of ``hap1``/``hap2``, ``1``/``2``, ``h1``/``h2``,
      or ``mat``/``pat``).
    """
    try:
        with open(samplesheet) as handle:
            rows = list(csv.DictReader(handle))
    except FileNotFoundError as exc:
        raise FileNotFoundError(f"samplesheet not found: {samplesheet}") from exc
    if not rows:
        raise ValueError("samplesheet contains no rows")

    cols = set(rows[0].keys())
    obs_rows: list[dict] = []
    files: list[tuple[str, str]] = []

    if {"sample_id", "hap1_path", "hap2_path"} <= cols:
        for row in rows:
            donor = row["sample_id"]
            extras = {
                k: v for k, v in row.items() if k not in {"sample_id", "hap1_path", "hap2_path"}
            }
            for hap, path_col, trt in (("hap1", "hap1_path", 1), ("hap2", "hap2_path", 0)):
                sid = f"{donor}_{hap}"
                obs_row = {
                    "sample_id": sid,
                    "donor": donor,
                    "haplotype": hap,
                    "group": hap,
                    "treatment": trt,
                    "path": row[path_col],
                    **extras,
                }
                obs_rows.append(obs_row)
                files.append((row[path_col], sid))
        return obs_rows, files

    if {"sample_id", "donor", "haplotype", "path"} <= cols:
        hap1_labels = {"hap1", "1", "h1", "mat", "maternal"}
        hap2_labels = {"hap2", "2", "h2", "pat", "paternal"}
        for row in rows:
            raw_hap = row["haplotype"].strip().lower()
            if raw_hap in hap1_labels:
                hap_norm, trt = "hap1", 1
            elif raw_hap in hap2_labels:
                hap_norm, trt = "hap2", 0
            else:
                raise ValueError(
                    f"Unrecognised haplotype {row['haplotype']!r} for sample {row['sample_id']!r}; "
                    "expected hap1/hap2, 1/2, h1/h2, or mat/pat."
                )
            obs_row = {
                "sample_id": row["sample_id"],
                "donor": row["donor"],
                "haplotype": hap_norm,
                "group": row.get("group", hap_norm),
                "treatment": trt,
                "path": row["path"],
            }
            for k, v in row.items():
                if k not in {"sample_id", "donor", "haplotype", "group", "path"}:
                    obs_row[k] = v
            obs_rows.append(obs_row)
            files.append((row["path"], row["sample_id"]))
        return obs_rows, files

    raise ValueError(
        "Phased samplesheet must have either wide columns (sample_id, hap1_path, hap2_path) "
        f"or long columns (sample_id, donor, haplotype, path); got {sorted(cols)}."
    )


def _read_phased_samplesheet(
    samplesheet: str,
    *,
    pipeline: str,
    source_format: str,
    assay: str,
    assembly: str,
    store_dir: str,
    context: str,
    mod_code: str | None,
    canonical_only: bool,
    merge_strands: bool,
    n_jobs: int | None,
) -> MethylData:
    obs_rows, files = _build_phased_obs_from_samplesheet(samplesheet)
    analysis_root = Path(store_dir)
    cache_store_dir = str(analysis_root / ".cache" / "raw")
    _convert_samples_batch(
        files,
        cache_store_dir,
        context=context,
        reference_fasta=None,
        source_format=source_format,
        coordinate_base="auto",
        canonical_only=canonical_only,
        merge_strands=merge_strands,
        n_jobs=n_jobs,
        mod_code=mod_code,
    )
    n_sites_raw = _count_store_rows(cache_store_dir)
    uns: dict = {
        "samplesheet": samplesheet,
        "pipeline": pipeline,
        "source_format": source_format,
        "assay": assay,
        "phased": True,
        "donor_col": "donor",
        "haplotype_col": "haplotype",
        "epykit_version": _epykit_version(),
    }
    if mod_code is not None:
        uns["mod_code"] = mod_code
    if source_format == "bedmethyl":
        from .qc import longread_qc_report

        lr_qc_df = longread_qc_report(cache_store_dir, [sid for _, sid in files])
        if lr_qc_df.height > 0:
            uns["longread_qc"] = lr_qc_df
    if n_sites_raw is not None:
        uns["n_sites_raw"] = n_sites_raw
    uns["_store_history"] = [{"step": "raw", "path": cache_store_dir, "n_sites": n_sites_raw}]

    md = MethylData(
        obs=pl.DataFrame(obs_rows),
        store=cache_store_dir,
        assembly=assembly,
        context=context,
        uns=uns,
    )
    md.analysis_root = str(analysis_root)
    return md


def read_phased_bedmethyl(
    samplesheet: str,
    assembly: str = "unknown",
    store_dir: str = "methyl_store_phased",
    context: str = "CpG",
    mod_code: str = "m",
    canonical_only: bool = False,
    merge_strands: bool = True,
    n_jobs: int | None = None,
) -> MethylData:
    """Read phased ``hap1`` / ``hap2`` ONT ``modkit`` bedMethyl files for ASM analysis.

    Accepts either a wide samplesheet (``sample_id, hap1_path, hap2_path``) or
    a long samplesheet (``sample_id, donor, haplotype, path``). Populates
    ``md.obs`` with ``donor``, ``haplotype`` (``"hap1"``/``"hap2"``), and
    ``treatment`` (1 for ``hap1``, 0 for ``hap2``), ready for ``ep.tl.asm(md)``
    or paired ``ep.tl.dmr(md, method="regional_gls", empirical_strata="donor")``.
    """
    return _read_phased_samplesheet(
        samplesheet,
        pipeline="bedmethyl_phased",
        source_format="bedmethyl",
        assay="ont",
        assembly=assembly,
        store_dir=store_dir,
        context=context,
        mod_code=mod_code,
        canonical_only=canonical_only,
        merge_strands=merge_strands,
        n_jobs=n_jobs,
    )


def read_phased_pbcpg(
    samplesheet: str,
    assembly: str = "unknown",
    store_dir: str = "methyl_store_phased",
    context: str = "CpG",
    canonical_only: bool = False,
    merge_strands: bool = True,
    n_jobs: int | None = None,
) -> MethylData:
    """Read phased ``hap1`` / ``hap2`` PacBio ``pb-CpG-tools`` BED files for ASM analysis.

    Accepts wide (``sample_id, hap1_path, hap2_path``) or long
    (``sample_id, donor, haplotype, path``) samplesheets; see
    :func:`read_phased_bedmethyl`.
    """
    return _read_phased_samplesheet(
        samplesheet,
        pipeline="pbcpg_phased",
        source_format="pbcpg",
        assay="pacbio",
        assembly=assembly,
        store_dir=store_dir,
        context=context,
        mod_code=None,
        canonical_only=canonical_only,
        merge_strands=merge_strands,
        n_jobs=n_jobs,
    )


def read_bedmethyl_5mc_5hmc(
    samplesheet: str,
    treatment_group: str | None = None,
    control_group: str | None = None,
    assembly: str = "unknown",
    store_dir: str = "methyl_store",
    context: str = "CpG",
    groups: list[str] | None = None,
    canonical_only: bool = False,
    merge_strands: bool = True,
    n_jobs: int | None = None,
) -> tuple[MethylData, MethylData]:
    """Read both 5mC (``mod_code="m"``) and 5hmC (``mod_code="h"``) from one bedMethyl samplesheet.

    Stores 5mC under ``<store_dir>/5mc`` and 5hmC under ``<store_dir>/5hmc``
    and returns ``(md_5mc, md_5hmc)`` ready for ``ep.tl.compare_5mc_5hmc(md_5mc, md_5hmc)``.
    """
    root = Path(store_dir)
    md_5mc = read_bedmethyl(
        samplesheet,
        treatment_group=treatment_group,
        control_group=control_group,
        assembly=assembly,
        store_dir=str(root / "5mc"),
        context=context,
        mod_code="m",
        groups=groups,
        canonical_only=canonical_only,
        merge_strands=merge_strands,
        n_jobs=n_jobs,
    )
    md_5hmc = read_bedmethyl(
        samplesheet,
        treatment_group=treatment_group,
        control_group=control_group,
        assembly=assembly,
        store_dir=str(root / "5hmc"),
        context=context,
        mod_code="h",
        groups=groups,
        canonical_only=canonical_only,
        merge_strands=merge_strands,
        n_jobs=n_jobs,
    )
    return md_5mc, md_5hmc


def load(path: str) -> MethylData:
    """Load a previously saved MethylData analysis directory."""
    return MethylData.load(path)


def _candidate_sample_ids_from_filename(name: str) -> list[str]:
    candidates = {name}
    suffixes = [
        ".deduplicated.bismark.cov.gz",
        ".bismark.cov.gz",
        ".deduplicated.cov.gz",
        ".cov.gz",
        ".deduplicated.bismark.cov",
        ".bismark.cov",
        ".deduplicated.cov",
        ".cov",
    ]
    for suf in suffixes:
        if name.endswith(suf):
            candidates.add(name[: -len(suf)])
    if "." in name:
        candidates.add(name.split(".")[0])
    return sorted(candidates, key=len, reverse=True)


def read_nfcore_methylseq(
    run_dir: str,
    treatment_group: str,
    control_group: str,
    assembly: str = "unknown",
    store_dir: str = "methyl_store",
    context: str = "CpG",
    samplesheet_name: str = "samplesheet.csv",
    reference_fasta: str | None = None,
    coordinate_base: str = "auto",
    canonical_only: bool = False,
    merge_strands: bool = True,
    n_jobs: int | None = None,
) -> MethylData:
    """Load methylation data directly from an nf-core/methylseq run directory."""
    run = Path(run_dir).resolve()
    cov_dir = run / "results" / "bismark" / "deduplicated"
    samplesheet_path = run / samplesheet_name

    if not cov_dir.exists():
        raise FileNotFoundError(f"Expected nf-core/methylseq bismark directory at: {cov_dir}")
    if not samplesheet_path.exists():
        raise FileNotFoundError(f"Expected samplesheet at: {samplesheet_path}")

    cov_files = sorted(cov_dir.glob("*.cov.gz")) + sorted(cov_dir.glob("*.cov"))
    if not cov_files:
        raise FileNotFoundError(f"No .cov/.cov.gz files found in {cov_dir}")

    sample_to_cov: dict[str, str] = {}
    for p in cov_files:
        for candidate in _candidate_sample_ids_from_filename(p.name):
            sample_to_cov.setdefault(candidate, str(p))

    with open(samplesheet_path) as handle:
        rows = list(csv.DictReader(handle))

    if not rows:
        raise ValueError(f"Samplesheet '{samplesheet_path}' is empty")

    if "sample_id" not in rows[0].keys() or "group" not in rows[0].keys():
        raise ValueError("nf-core samplesheet requires at least 'sample_id' and 'group' columns")

    obs_rows: list[dict] = []
    files: list[tuple[str, str]] = []
    # Organize stores under a .cache subdirectory for a cleaner output layout
    analysis_root = Path(store_dir)
    cache_store_dir = str(analysis_root / ".cache" / "raw")

    for row in rows:
        group = row["group"]
        if group not in (treatment_group, control_group):
            continue

        sample_id = row["sample_id"]
        cov_path = sample_to_cov.get(sample_id)
        if cov_path is None:
            raise FileNotFoundError(
                f"Could not match sample '{sample_id}' to .cov file in {cov_dir}. "
                f"Detected candidates: {sorted(sample_to_cov.keys())[:15]}"
            )

        obs_row = {
            "sample_id": sample_id,
            "group": group,
            "treatment": 1 if group == treatment_group else 0,
            "path": cov_path,
        }
        for key, value in row.items():
            if key not in {"sample_id", "group"}:
                obs_row[key] = value
        obs_rows.append(obs_row)
        files.append((cov_path, sample_id))

        logger.info("  %s (%s) <- %s", sample_id, group, cov_path)

    if not obs_rows:
        raise ValueError(
            "No samples matched treatment/control groups from nf-core samplesheet. "
            f"treatment_group={treatment_group}, control_group={control_group}"
        )

    _convert_samples_batch(
        files,
        cache_store_dir,
        context=context,
        reference_fasta=reference_fasta,
        source_format="bismark",
        coordinate_base=coordinate_base,
        canonical_only=canonical_only,
        merge_strands=merge_strands,
        n_jobs=n_jobs,
    )

    n_sites_raw = _count_store_rows(cache_store_dir)
    uns = {
        "pipeline": "nf-core/methylseq",
        "nfcore_run": str(run),
        "samplesheet": str(samplesheet_path),
        "epykit_version": _epykit_version(),
        "n_sites_raw": n_sites_raw,
        "_store_history": [{"step": "raw", "path": cache_store_dir, "n_sites": n_sites_raw}],
    }
    md = MethylData(
        obs=pl.DataFrame(obs_rows),
        store=cache_store_dir,
        assembly=assembly,
        context=context,
        uns=uns,
    )
    md.analysis_root = str(analysis_root)
    return md
