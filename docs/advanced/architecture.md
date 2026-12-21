# Engine Architecture Map

This page is the canonical reference for epykit's DMC and DMR engine
dispatchers, orchestration stages, and source layout.

## DMC Engines

`ep.tl.dmc(md, test=...)` runs a staged pipeline defined in
`src/epykit/_dmc_stages.py`, validated by `DMCConfig` (`_dmc_config.py`) and
the engine registry in `_dmc_engines.py`. Four public engines (plus the
internal `glm_contrast` engine for `formula=` / `contrast=`) are implemented in
`src/epykit/dmc.py`:

| `test=` | Engine | Effect column | Recommended use |
|---|---|---|---|
| `"lr"` (default at $n \ge 2$) | Quasi-binomial likelihood-ratio with McCullagh-Nelder dispersion | `log2_odds_ratio_pooled` | Default two-group per-CpG engine |
| `"glm"` | Batched CPU IRLS binomial GLM (full vs. reduced deviance LR) | `coef_treatment_log2` | Covariate-adjusted binary designs (`formula=` / `contrast=` routes to `glm_contrast`) |
| `"welch_t"` | Welch *t*-test on per-replicate raw $\beta$ (Welford accumulators) | `log2_odds_ratio_pooled` | Fast exploratory pass; ignores depth uncertainty and has boundary caveats |
| `"fisher"` (fallback at $n < 2$) | Vectorized pooled Fisher exact test | `log2_odds_ratio_pooled` | Exploratory single-replicate fallback (`allow_n1=True`) |
| `"auto"` | Resolves to `"glm_contrast"` with `formula=`/`contrast=`, `"fisher"` at $n < 2$, `"lr"` at $n \ge 2$ | -- | Default convenience dispatcher |

All engines emit the canonical per-site schema in `_finalise_chromosome`:
`chrom`, `pos`, `strand` (`+`/`-`/`*`), `n_case`, `n_control`, `n_valid_case`,
`n_valid_control`, `mean_beta_case`, `mean_beta_control`, `pvalue`, the
engine's effect column (`log2_odds_ratio_pooled` or `coef_treatment_log2`),
deprecated NaN-filled `log2_odds_ratio`, `meth_diff`, `meth_diff_ci_lo`, and
`meth_diff_ci_hi`, followed by `qvalue` and `reject` from
`apply_multiple_testing_correction`. Single-coefficient GLM contrasts add
`coef_treatment` and dispersion-scaled `coef_se`; multi-group contrasts
($k > 1$) add `f_stat`, `df1`, `df2`, `mean_beta_<level>`, and
`meth_diff_max`.

Per-chromosome outputs stream to disk via `DMCStore` (`_dmc_store.py`) and
`run_chrom_pipeline` (`_compute.py`).

## DMC Dispersion & Post-Processing Extensions

| Knob | Implementation site | What it does |
|---|---|---|
| `dispersion="eb"` (default) | `_smyth_eb_moderation` in `dmc.py` | Smyth (2004) empirical-Bayes moderation: fits a scaled inverse-chi-square prior to per-site Pearson dispersions via corrected log-chi-square moments (log-*F* moderation), yielding moderated $\hat\phi_i$ and degrees of freedom $d_i + d_0$. |
| `neighbour_combine=True` (`neighbour_bp=500`) | `combine_neighbour_pvalues` in `dmc.py` | Signed Stouffer p-value combination across nearby CpGs on the same chromosome. Preserves raw `pvalue` / `qvalue` / `reject` and appends `pvalue_combined`, `pvalue_combined_n_neighbours`, `qvalue_combined`, `qvalue_combined_reject`. |
| `fdr_method` | `apply_multiple_testing_correction` in `dmc.py` | Supports 5 procedures: `"fdr_bh"` (default), `"fdr_by"`, `"fdr_tsbh"`, `"fdr_tsbky"`, and `"fdr_storey"`. |
| `sep_fallback=True` (`sep_threshold=0.9`) | `_score_finalize` in `dmc.py` | Falls back to pooled Fisher exact (`min(p_LR, p_Fisher)`) on quasi-complete-separation sites with $|\Delta\beta| \ge \text{sep\_threshold}$. |
| `smoothing=True` (`smoothing_span_bp=500`) | `_smooth_box_kernel_py` in `dmc.py` | DSS-style per-sample uniform-box moving average over raw counts before `test="lr"`. |

## DMR Engines

`ep.tl.dmr(md, method=...)` dispatches among four DMR callers:

| `method=` | Implementation | Input | Calibration / Multiplicity |
|---|---|---|---|
| `"regional_gls"` (**default**) | `_regional_gls.py`, `_regional_gls_discovery.py`, `_regional_gls_masked.py`, `_regional_gls_native.py` | Direct from `md.store` (no DMC needed) | Precision-weighted multiscale tricube discovery + analytical REML spatial GLS + complementary-orbit full-discovery label permutations (`combined_qvalue` FDP and `maxT_pvalue`). |
| `"chain_merge"` | `call_dmr_chain_merge` in `dmr.py` + `_region_search.py` | Upstream `md.dmc_store` / `md.dmc` | Spatially adjusted signed Stouffer + Benjamini-Yekutieli (BY) over the complete geometry-admissible interval family (`combined_qvalue`, `combined_qvalue_reject`). Presets in `DMR_PRESETS`. |
| `"tile"` | `call_dmr_tile_based` in `dmr.py` | Direct from `md.store` (no DMC needed) | Fixed-width read-pooled testing (supports covariates via `design=` / `covariates=`), tile-level BH (`qvalue`), optional adjacent merge. |
| `"sliding_window"` | `call_dmr_sliding_window` in `dmr.py` | Upstream `md.dmc_store` / `md.dmc` | Legacy two-pointer CpG-anchored window sweep with signed Stouffer + BH (`combined_qvalue`). |

### Permutation Empirical FDR in DMR Calling

- **`regional_gls`** performs full-discovery label permutations natively
  (`n_perm=20` default), caching complete candidate tables under
  `<analysis_root>/.cache/regional_gls/`. Passing
  `empirical_fdr=True, fdr_method="max_t"` switches selection from
  `combined_qvalue` to `maxT_pvalue`.
- **`tile`** and **`chain_merge`** support `empirical_fdr=True` via
  `empirical_fdr_for_dmr` and `empirical_fdr_for_chain_merge`, sharing
  `_aggregate_region_perm_results` in `dmr.py`:
  - `fdr_method="max_t"` (default): takes one minimum p-value per complete
    label-shuffled scan (`+inf` for clean empty scans), aborts with
    `RuntimeError` on any failed scan, computes
    `empirical_pvalue = (1 + #{minima <= obs_p}) / (n_perm + 1)`, and sets
    `empirical_qvalue = empirical_pvalue` (no second BH).
  - `fdr_method="region"`: count-ratio target-decoy FDR in
    `_region_count_ratio_fdr` (excludes self/mirror and failed permutations;
    clean empty scans contribute zero decoys; emits `empirical_fdr_set`).
- `sliding_window` raises `NotImplementedError` on `empirical_fdr=True`.

## Canonical Chromosome Filter

`src/epykit/_chroms.py` defines the single human-style canonical chromosome
predicate (`1`--`22`, `X`, `Y`, `M`/`MT`, with optional case-insensitive `chr`
prefix). Every `canonical_only` option defaults to `False` and audits dropped
contigs via `filter_canonical_logged`.

| Surface | Scope |
|---|---|
| `read_bismark`, `read_methyldackel`, `read_combined_strand_bed`, `read_nfcore_methylseq`, `convert_sample` | Drops non-canonical contigs before writing partitions; recorded in the per-sample raw manifest. |
| `tl.dmc`, `process_chromosomes_dmc` | Filters auto-detected partitions via `resolve_dmc_chromosomes` before testing and FDR correction on both binary and contrast paths; shared across all `empirical_fdr` permutations. Explicit `chromosomes=` wins. |
| `tl.dmr(method="regional_gls")`, `tl.dmr(method="tile")`, `call_dmr_tile_based` | Filters auto-detected partitions once and shares the resolved list across observed and permuted runs. Explicit `chromosomes=` wins. |
| `chain_merge`, `sliding_window` | Inherit the upstream DMC chromosome universe and raise `ValueError` on `canonical_only=True`. Filter at ingestion or in `tl.dmc(canonical_only=True)`. |
| `epykit convert`, `epykit dmc`, `epykit dmr --method regional_gls\|tile` | `--canonical-only` mirrors the Python API; DMC-derived `dmr` methods exit with an error pointing to `epykit dmc --canonical-only`. |
| `pl.manhattan` | Uses `CANONICAL_CHROMS_UCSC` for axis order (hides non-canonical contigs unless `canonical_only=False`). |

## Source Tree Map (`src/epykit/`)

| Path | Role |
|---|---|
| `methyldata.py` | `MethylData` container, `save()`/`load()`, `get_dmc()`, `dmc_store`, `region_beta()`, export wrappers |
| `io.py` | Samplesheet readers (`read_bismark`, `read_methyldackel`, `read_combined_strand_bed`, `read_bedmethyl`, `read_pbcpg`, `read_phased_bedmethyl`, `read_phased_pbcpg`, `read_bedmethyl_5mc_5hmc`, `read_nfcore_methylseq`) and bounded parallel batch conversion |
| `convert.py`, `_convert_kernels.py` | Streaming chromosome-by-chromosome `.cov`/`.bedGraph`/BED/`bedMethyl`/`pb-CpG-tools` ingestion, `;`-joined multi-file summing, coordinate-base detection, bedMethyl QC accumulation, and Numba `@njit` strand-inference / CpG-dyad / multi-mod merging kernels |
| `filter.py`, `pp.py` | Coverage filtering, normalization, `set_unite_type()`, `aggregate_regions()`, and `smooth()` |
| `tl.py` | High-level orchestrators (`qc`, `dmc`, `dmr`, `diagnose_dmr_calling`, `annotate`) |
| `_dmc_config.py`, `_dmc_engines.py`, `_dmc_stages.py`, `_dmc_store.py` | Frozen `DMCConfig`, engine registry, 9-stage `tl.dmc` pipeline, and streaming per-chromosome `DMCStore` |
| `dmc.py` | All four per-CpG engines (`lr`, `glm`, `welch_t`, `fisher`) + `glm_contrast`, Smyth log-F EB dispersion, 5 FDR methods, `combine_neighbour_pvalues`, `shrink_meth_diff`, `empirical_fdr_for_dmc` |
| `_glm.py` | Wilkinson-formula `build_design`, `resolve_contrast`, batched CPU IRLS, dispersion-scaled `wald_test`, Newcombe / delta-method / Welch CIs |
| `_regional_gls.py`, `_regional_gls_discovery.py`, `_regional_gls_masked.py`, `_regional_gls_native.py`, `_regional_gls_design.py` | Default `regional_gls` DMR caller: multiscale tricube discovery, observed-mask & complete-support Numba REML spatial GLS, paired sign-flip & Freedman-Lane covariate subspace extensions, and permutation calibration |
| `_longread.py` | Long-read workflows: haplotype-resolved ASM calling (`tl.asm`, unoriented consensus & oriented paired `regional_gls`) and joint 5mC vs 5hmC region comparison (`tl.compare_5mc_5hmc`) |
| `dmr.py`, `_region_search.py` | `chain_merge` (with complete-interval-family BY in `_region_search.py`), `tile`, `sliding_window`, `empirical_fdr_for_dmr`, `empirical_fdr_for_chain_merge`, `smooth_methylation_gaussian`, `smooth_methylation_bsmooth` |
| `_smoothed_store.py` | Temporary pseudo-count methylstore builder used only by deprecated `tl.dmc(use_smoothed=True)` |
| `qc.py` | Bisulfite conversion rate, global methylation, coverage uniformity, sex check, intermediate-beta score, sample correlation, and non-central *t* `power()` |
| `annotate.py` | GTF / UCSC refGene gene-feature annotation (8 HOMER categories + multi-annotation) and CpG-island context |
| `export.py`, `report.py`, `query.py` | Streaming BedGraph/BigWig/BED/TSV exporters, MultiQC-style HTML dashboard, and region queries |
| `_cache.py`, `_compute.py`, `_chroms.py`, `_config.py` | Manifest/fingerprinting helpers, sequential/Dask/Ray chromosome dispatcher, canonical chromosome predicates, temp-dir and read-only HPC Numba cache configuration |
| `cli/` | CLI package (`__init__.py`, `_common.py`, `_ingest.py`, `_dmc.py`, `_dmr.py`, `_downstream.py`) |
| `pl/` | Matplotlib/Plotly visualization modules (`volcano`, `manhattan`, `pca`, `dmr_boxplot`, `qc_dashboard`, etc.) |
