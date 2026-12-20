# Changelog

The full version history is maintained in
[`CHANGELOG.md`](https://github.com/d-ert/epykit/blob/main/CHANGELOG.md) at the
repository root. Active deprecated names and replacements are listed on the
[Deprecations](deprecations.md) page.

## Unreleased / Current Highlights

- **Promoted `regional_gls` (`min_cpgs=3, n_perm=20`) to the default DMR caller.**
  `ep.tl.dmr()` and `epykit dmr` now default to `method="regional_gls"`, which
  operates directly on `md.store` without requiring a prior DMC pass, runs
  precision-weighted multiscale tricube discovery and analytical donor-REML
  spatial GLS, calibrates via full-discovery label permutations, caches full
  candidates under `.cache/regional_gls/`, and stores filtered calls in
  `md.uns["dmr"]` alongside all pre-filter candidates in
  `md.uns["dmr_candidates"]`.
- **`regional_gls` schema & CLI parity.** Added `dmr_type`
  (`"hyper"` / `"hypo"` / `"mixed"`) to `regional_gls` output tables for full
  parity with `ep.pl.*`, `md.report()`, and CLI summaries. `epykit dmr` now
  exposes `--method regional_gls` (default), `--boundary-min-effect`,
  `--n-workers`, `--fdr-method {region,max_t}`, and `--canonical-only`;
  `epykit annotate` exposes `--refgene` and `--gene-type-filter`.
- **Streaming chromosome-by-chromosome ingestion & Numba kernels.**
  `convert.py` and `_convert_kernels.py` stream `.cov` / `.bedGraph` /
  12-column combined-strand BED batches via Polars `collect_batches()`, run
  Numba `@njit` kernels for FASTA strand inference and CpG-dyad merging,
  overlap merging and Zstd Parquet writes with decompression, and record
  `merge_strands` in the per-sample raw manifest.
- **Bounded sample-level auto-parallelism & CLI coordinate flag.**
  `read_bismark()`, `read_methyldackel()`, `read_combined_strand_bed()`, and
  `read_nfcore_methylseq()` accept `merge_strands=True` and `n_jobs=None`
  (bounded auto-parallelism `min(max(1, cpu_count // 3), 8, n_uncached)`).
  `epykit convert` exposes `--coordinate-base {auto,one_based,zero_based}`.
- **Read-only HPC Numba cache safeguard.** `_ensure_numba_cache_dir()` in
  `src/epykit/_config.py` redirects `NUMBA_CACHE_DIR` to a writable temporary
  directory before importing `@njit(cache=True)` modules when `site-packages`
  and `$HOME/.cache` are read-only (e.g. Singularity/Apptainer/SLURM).

## 1.2.0 Highlights (2026-09-09)

1.2 landed refactor, empirical FDR, and chromosome-filtering additions with no
public API removals:

- **Deprecations retained.** Retained deprecated surfaces (`pp.unite`,
  `log2_odds_ratio`, `csv*` aliases, top-level DMC `__getattr__` shim,
  `_analysis_root`, `use_smoothed=True`) with updated schedules on
  [Deprecations](deprecations.md).
- **Opt-in region empirical FDR & `chain_merge` permutations.** Added
  `fdr_method="region"` (count-ratio target-decoy FDR) alongside `"max_t"`,
  and wired permutation empirical FDR for `method="chain_merge"`.
- **Opt-in canonical chromosome filtering.** Added `canonical_only=True` at
  ingestion, in `tl.dmc`, and in DMR calling, plus `--canonical-only` on the
  CLI (`convert`, `dmc`, `dmr`).
- **DSS-style count smoothing on the CLI.** Added `epykit dmc --smoothing
  --smoothing-span-bp` for `test="lr"`.
- **Modular internals.** Split the CLI into `src/epykit/cli/`, staged
  `tl.dmc` into `_dmc_stages.py` / `_dmc_config.py`, centralised engine
  metadata in `_dmc_engines.py`, and split per-engine runners in `dmc.py`.
- **Correctness fixes.** Resume fingerprints key on `smoothing` and
  `canonical_only`; sample conversion promotes partition directories atomically
  only after all writes succeed; permutation FDR excludes missing statistics
  and mirrors the observed `min_mean_qvalue` cutoff.

## 1.1.0 Highlights (2026-09-05)

- **Python >= 3.10.** Dropped Python 3.9; contributor tooling moved to
  `[dependency-groups]` (`uv sync --group dev` / `pip install -e . --group dev`).
- **Bismark `.cov` coordinate fix (manifest v2).** `coordinate_base="auto"`
  detects 1-based Bismark `.cov` input (`start == end`) and shifts to 0-based
  store coordinates automatically.
- **Redesigned HTML report.** `md.report()` / `epykit report` render a
  MultiQC-style dashboard (`self_contained=True` default).
- **Region-level annotation.** `tl.annotate()` annotates both DMCs and DMRs
  with gene features and CpG-island context; `pl.genomic_context_bar()` and
  `pl.cpg_island_pie()` support `level="dmr"`.
- **Statistical & I/O fixes.** Exact non-central *t* `qc.power()` with
  `dispersion` and `n_tests`; chromosome-name overlap checks in annotation;
  Welch *t* CI uses *t*(Satterthwaite df); `aggregate_regions` uses range joins
  for overlapping BEDs; streaming per-chromosome BedGraph/BigWig exports.

## 1.0.0 Highlights (2026-06-02)

- **SemVer-stable release.** Renamed `pp.unite()` to `pp.set_unite_type()`,
  demoted 5 low-level DMC functions to `epykit.dmc` (with `__getattr__` shim),
  added `MethylData.analysis_root`, added CLI `chain_merge` support, and
  enabled default sibling TSV auto-export (`--tsv` / `--no-tsv` /
  `EPYKIT_NO_AUTO_TSV`).

For the full historical breakdown (including pre-1.0 releases), see the root
[`CHANGELOG.md`](https://github.com/d-ert/epykit/blob/main/CHANGELOG.md).
