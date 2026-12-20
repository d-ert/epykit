# Low-level Engines

The `ep.tl.*` wrappers (`ep.tl.dmc()`, `ep.tl.dmr()`, `ep.tl.qc()`,
`ep.tl.annotate()`) are the recommended entry points for standard workflows.
This page documents the lower-level engines they call internally, for custom
pipelines, benchmarking, or direct store-level control.

!!! warning "1.0 import paths (retained with deprecation shim)"
    Five low-level DMC functions (`process_chromosomes_dmc`,
    `apply_multiple_testing_correction`, `empirical_fdr_for_dmc`,
    `fisher_exact_vectorized`, `shrink_meth_diff`) were demoted from the
    top-level `epykit.*` namespace in 1.0. Import them from `epykit.dmc`:

    ```python
    from epykit.dmc import (
        process_chromosomes_dmc,
        apply_multiple_testing_correction,
        empirical_fdr_for_dmc,
        fisher_exact_vectorized,
        shrink_meth_diff,
    )
    ```

    Top-level `epykit.<name>` access still resolves via a `__getattr__` shim
    with `DeprecationWarning`; the shim is **retained in 1.0 and scheduled for
    removal in a future major release**.

## DMC Engines (`epykit.dmc`)

### `process_chromosomes_dmc`

Per-chromosome streaming DMC engine. Runs one of `lr`, `glm`, `welch_t`,
`fisher` (or internal `glm_contrast`) and returns either a `pl.DataFrame`
(`return_store=False`, default) or a streaming `DMCStore`
(`return_store=True`).

```python
from epykit.dmc import process_chromosomes_dmc

dmc_store = process_chromosomes_dmc(
    methylstore_path="methylstore/.cache/filtered",
    samples_treatment=["t1", "t2", "t3"],
    samples_control=["c1", "c2", "c3"],
    test="lr",
    chromosomes=["chr1", "chr2"],
    unite=False,
    dispersion="eb",
    reference="adaptive",
    canonical_only=False,
    out_dir="methylstore/.cache/dmc/lr",
    return_store=True,
)
```

Key keyword-only options: `backend="sequential"`, `n_workers=None`,
`glm_backend="cpu"`, `out_dir=None`, `return_store=False`, `smoothing=False`,
`smoothing_span_bp=500`, `sep_fallback=False`, `sep_threshold=0.9`,
`canonical_only=False`.

### `apply_multiple_testing_correction`

Multiple-testing correction for a **Polars `pl.DataFrame`** or a **`DMCStore`**
(matching return type).

```python
from epykit.dmc import apply_multiple_testing_correction

# Streaming on a DMCStore (loads p-values into a 1D float64 array, writes qvalue/reject back per chrom)
dmc_store = apply_multiple_testing_correction(dmc_store, method="fdr_bh")

# In-memory on a Polars DataFrame
corrected_df = apply_multiple_testing_correction(
    dmc_df,
    method="fdr_tsbh",
    pvalue_col="pvalue",
    qvalue_col="qvalue",
)
```

Supported `method` values (5 choices): `"fdr_bh"` (default), `"fdr_by"`,
`"fdr_tsbh"`, `"fdr_tsbky"`, and `"fdr_storey"`.

### `empirical_fdr_for_dmc`

Westfall-Young min-P permutation empirical FDR for two-group binary DMC runs.
Replays the observed engine knobs (including `smoothing` and `sep_fallback`)
across `n_perm` shuffled label assignments and appends `empirical_pvalue` and
`empirical_qvalue`.

```python
from epykit.dmc import empirical_fdr_for_dmc

dmc_with_emp = empirical_fdr_for_dmc(
    methylstore_path="methylstore/.cache/filtered",
    samples_treatment=["t1", "t2", "t3"],
    samples_control=["c1", "c2", "c3"],
    observed_dmc=dmc_df,
    n_perm=100,
    seed=42,
    n_jobs=4,
    test="lr",
    dispersion="eb",
)
```

### `fisher_exact_vectorized`

Vectorized two-sided Fisher exact test on 2x2 contingency tables. Returns
`(pvals, log2_or)`, where `log2_or` is the Haldane-Anscombe (`+0.5`)
corrected $\log_2$ odds ratio:

```python
import numpy as np
from epykit.dmc import fisher_exact_vectorized

meth_a = np.array([10, 20, 5])
unmeth_a = np.array([5, 10, 15])
meth_b = np.array([3, 8, 12])
unmeth_b = np.array([12, 2, 8])

pvalues, log2_or = fisher_exact_vectorized(meth_a, unmeth_a, meth_b, unmeth_b)
```

## DMR Engines (`epykit.dmr` and `epykit._regional_gls`)

### `epykit._regional_gls` (Default `regional_gls` Engine)

Low-level primitives backing `ep.tl.dmr(md, method="regional_gls")`:

```python
from epykit._regional_gls import (
    run_regional_gls,
    fit_region,
    discover_regions,
    calibrate_regions,
    transform_counts,
    covariance_precision,
)

# Full pipeline directly on a MethylData object -> (filtered_df, all_candidates_df, params_dict)
dmrs, candidates, params = run_regional_gls(
    md,
    window_bp=500,
    min_cpgs=3,
    max_gap=500,
    min_length=50,
    min_effect=0.1,
    n_perm=20,
    seed=42,
    q_cutoff=0.05,
)
```

### `call_dmr_chain_merge` and `DMR_PRESETS`

DSS-style directional chain-merging with complete-interval-family BY
correction. Accepts a `pl.DataFrame`, a `DMCStore`, or a `DMCStore` path:

```python
import epykit as ep

dmr_df = ep.call_dmr_chain_merge(
    dmc_store,
    preset="default",  # or explicit alpha, min_abs_meth_diff, dis_merge_bp, min_cpgs, pct_sig, minlen_bp
)

# Inspect presets
print(ep.DMR_PRESETS.keys())  # dict_keys(['strict', 'default', 'permissive'])
```

### `call_dmr_tile_based`

Direct count-store fixed-width tile caller (also supports covariate design
matrices `design_full`, `design_reduced`, `coef_idx`):

```python
from epykit.dmr import call_dmr_tile_based

tile_dmrs = call_dmr_tile_based(
    methylstore_path="methylstore/.cache/filtered",
    samples_treatment=["t1", "t2", "t3"],
    samples_control=["c1", "c2", "c3"],
    tile_size_bp=1000,
    test="lr",
    min_cpgs_per_tile=5,
    alpha=0.05,
    min_abs_meth_diff=0.1,
    unite=False,
    merge_adjacent=True,
    canonical_only=False,
)
```

### `call_dmr_sliding_window`

Legacy two-pointer CpG-anchored sliding-window caller over a `pl.DataFrame`,
`DMCStore`, or `DMCStore` path:

```python
dmr_df = ep.call_dmr_sliding_window(
    dmc_store,
    window_bp=500,
    step_bp=250,
    min_cpgs=5,
    min_sites_significant=3,
    alpha=0.05,
    min_abs_meth_diff=0.1,
)
```

### `empirical_fdr_for_dmr` and `empirical_fdr_for_chain_merge`

Permutation FDR harnesses for `tile` and `chain_merge` (`fdr_method="max_t"` or
`"region"`):

```python
from epykit.dmr import empirical_fdr_for_dmr, empirical_fdr_for_chain_merge

tile_emp = empirical_fdr_for_dmr(
    methylstore_path="methylstore/.cache/filtered",
    samples_treatment=["t1", "t2", "t3"],
    samples_control=["c1", "c2", "c3"],
    observed_dmr=tile_dmrs,
    n_perm=100,
    seed=42,
    n_jobs=4,
    fdr_method="region",
    tile_size_bp=1000,
    test="lr",
)

cm_emp = empirical_fdr_for_chain_merge(
    methylstore_path="methylstore/.cache/filtered",
    samples_treatment=["t1", "t2", "t3"],
    samples_control=["c1", "c2", "c3"],
    observed_dmr=dmr_df,
    chromosomes=["chr1", "chr2"],
    dmc_kwargs={"test": "lr", "unite": False, "dispersion": "eb"},
    chain_merge_kwargs={"preset": "default"},
    dmc_fdr_method="fdr_bh",
    min_mean_qvalue=0.05,
    n_perm=100,
    seed=42,
    n_jobs=4,
    fdr_method="region",
)
```

## Smoothing Engines (`epykit.dmr`)

### `ep.smooth_methylation_gaussian`

Coverage-weighted Gaussian-kernel smoother. Writes a Hive-partitioned sidecar
Parquet store when `output_path` is provided (returns `None`), or returns a
`pl.DataFrame` when `output_path=None`:

```python
ep.smooth_methylation_gaussian(
    methylstore_path="methylstore/.cache/filtered",
    samples=["t1", "t2", "c1", "c2"],
    bandwidth=1000,
    grid_resolution_bp=None,
    output_path="methylstore/.cache/smoothed",
)
```

### `ep.smooth_methylation_bsmooth`

Hansen et al. (2012) local weighted-polynomial regression smoother (Numba
accelerated):

```python
ep.smooth_methylation_bsmooth(
    methylstore_path="methylstore/.cache/filtered",
    samples=["t1", "t2", "c1", "c2"],
    ns=70,
    h_bp=1000,
    degree=2,
    min_cpgs_for_smooth=3,
    output_path="methylstore/.cache/smoothed",
)
```

## Utility Engines

### `ep.build_design`

Construct full and reduced patsy design matrices aligned row-for-row with
`samples_ordered`:

```python
import polars as pl
import epykit as ep

obs = pl.DataFrame(
    {
        "sample_id": ["t1", "t2", "c1", "c2"],
        "treatment": [1, 1, 0, 0],
        "age": [55, 62, 48, 71],
    }
)

X_full, X_reduced, coef_idx, term_names, formula_used = ep.build_design(
    obs,
    samples_ordered=["t1", "t2", "c1", "c2"],
    formula="~ treatment + age",
)

# Multi-group / contrast mode (returns 6-tuple with patsy DesignInfo):
X_full, X_reduced, coef_idx, term_names, formula_used, design_info = ep.build_design(
    obs,
    samples_ordered=["t1", "t2", "c1", "c2"],
    formula="~ treatment + age",
    require_treatment_col=False,
    return_design_info=True,
    reference_level=None,
)
```

### `ep.DMCStore`

Persistent per-chromosome DMC result store handle (see
[Methylstore Internals](methylstore.md#dmcstore)):

```python
import epykit as ep

dmc_store = ep.DMCStore.open("methylstore/.cache/dmc/lr")
print(f"{len(dmc_store):,} total sites across {len(dmc_store.chroms())} chroms")

# Stream one chromosome at a time
for chrom, chrom_df in dmc_store.iter_chroms():
    print(chrom, chrom_df.shape)

# Or materialize the entire table
df = dmc_store.to_dataframe()
```
