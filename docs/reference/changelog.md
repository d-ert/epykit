# Changelog

The full development history is maintained in
[`CHANGELOG.md`](https://github.com/d-ert/epykit/blob/main/CHANGELOG.md) at the
repository root. Active deprecated names and replacements are listed on the
[Deprecations](deprecations.md) page.

## 1.0.0 Highlights

- **Streaming chromosome-by-chromosome Parquet ingestion & Numba kernels.**
  `convert.py` and `_convert_kernels.py` project only the 4 required columns,
  stream `.cov[.gz]` / `.bedGraph[.gz]` / 12-column combined-strand BED batches
  via Polars `collect_batches()`, run Numba `@njit` kernels for FASTA strand
  inference and CpG-dyad merging, overlap merging and Zstd Parquet writes with
  decompression, and record `merge_strands` in `.epykit_raw_manifest.json`.
- **Bounded sample-level auto-parallelism & coordinate auto-detection.**
  `read_bismark()`, `read_methyldackel()`, `read_combined_strand_bed()`, and
  `read_nfcore_methylseq()` accept `coordinate_base="auto"` (detecting 1-based
  Bismark `.cov` vs 0-based bedGraph), `canonical_only=False`,
  `merge_strands=True`, and `n_jobs=None` (bounded auto-parallelism
  `min(max(1, cpu_count // 3), 8, n_uncached)`). `epykit convert` exposes
  `--coordinate-base`, `--canonical-only`, and `--merge-cpg`/`--no-merge-cpg`.
- **Read-only HPC Numba cache safeguard.** `_ensure_numba_cache_dir()` in
  `src/epykit/_config.py` redirects `NUMBA_CACHE_DIR` to a writable tempdir
  before importing `@njit(cache=True)` modules on locked-down HPC containers
  where `site-packages` and `$HOME` are read-only, with an in-memory fallback.
- **`regional_gls` default DMR caller.** `ep.tl.dmr()` and `epykit dmr` default
  to `method="regional_gls"` (`min_cpgs=3, n_perm=20`), operating directly on
  `md.store` via precision-weighted multiscale tricube discovery, analytical
  donor-REML spatial GLS, and balanced full-discovery label permutations,
  alongside `chain_merge` (with `strict`/`default`/`permissive` presets and
  optional `fdr_method="region"` / `"max_t"`), `tile`, and `sliding_window`.
- **Four DMC backends & covariate contrasts.** `lr` (default at n ≥ 2, Smyth
  log-F EB dispersion moderation, optional DSS-style `smoothing=True`), `glm`
  (IRLS binomial GLM with patsy `formula`/`contrast`/`covariates`), `welch_t`,
  and `fisher` (n = 1 fallback), backed by persistent per-chromosome `DMCStore`
  caching and checkpoint/resume (`resumable=True`).
- **Annotation, QC, 24 plots & interactive HTML report.** HOMER-style 8-category
  gene-feature and CpG-island annotation for both DMCs and DMRs (`tl.annotate`),
  QC + exact non-central *t* power analysis (`tl.qc`, `ep.power_calc`), 24
  matplotlib/seaborn plotting functions with a mosaic `figure_grid` composer,
  BedGraph/BigWig/BED6 genome-browser exports, default sibling TSV auto-export,
  and a self-contained MultiQC-style HTML report (`md.report()` / `epykit report`).
- **Python >= 3.10 & modular architecture.** Contributor tooling (`pytest`,
  `ruff`, `mypy`) and docs (`mkdocs`, `mkdocs-material`) live in PEP 735
  `[dependency-groups]`.
