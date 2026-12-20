# Effect-size Shrinkage

!!! warning "Experimental"
    This feature is implemented as a post-processing helper and has not been
    validated across all biological study designs. The API may evolve in future
    releases.

`shrink_meth_diff(dmc_df)` (in `epykit.dmc`) applies Normal-prior
empirical-Bayes shrinkage to the `meth_diff` column of a DMC result DataFrame.
This stabilises noisy effect estimates at low-coverage sites for ranking and
visualisation without altering p-values or q-values.

## Basic Usage

```python
import epykit as ep
from epykit.dmc import shrink_meth_diff

md = ep.read_bismark(
    "samples.csv",
    treatment_group="tumor",
    control_group="normal",
    assembly="hg38",
)
ep.pp.filter_coverage(md)
ep.pp.set_unite_type(md)
ep.tl.dmc(md)

# Shrink meth_diff values into a new column (original meth_diff is preserved)
dmc = md.dmc
dmc_shrunk = shrink_meth_diff(dmc)

print(
    dmc_shrunk.select(
        ["chrom", "pos", "meth_diff", "meth_diff_shrunk", "meth_diff_se", "shrinkage_factor"]
    ).head()
)
```

## How It Works

`shrink_meth_diff` fits the Normal-prior empirical-Bayes model (the Gaussian
special case of the `ashr` / `apeglm` family):

$$\text{meth\_diff}_i \sim \mathcal{N}(\theta_i,\, \text{SE}_i^2), \qquad \theta_i \sim \mathcal{N}(0,\, \tau^2)$$

1. Per-site standard errors $\text{SE}_i$ are derived from either the 95%
   confidence interval (`se_from="ci"`, default:
   $(\text{ci\_hi} - \text{ci\_lo}) / (2 \times 1.96)$) or directly from
   `coef_se` (`se_from="coef_se"`, GLM logit scale).
2. The between-site prior variance is estimated by method of moments across all
   finite sites:

   $$\hat\tau^2 = \max\!\left(0,\; \text{Var}(\text{meth\_diff}) - \overline{\text{SE}^2}\right)$$

3. Each site's posterior mean shrinks toward zero in proportion to its
   uncertainty:

   $$\theta_i^{\text{shrunk}} = \text{meth\_diff}_i \cdot \frac{\hat\tau^2}{\hat\tau^2 + \text{SE}_i^2}$$

High-coverage sites with small $\text{SE}_i$ have a `shrinkage_factor` close to
`1.0` and barely move; low-coverage noisy sites have a `shrinkage_factor` close
to `0.0` and collapse toward zero. If $\hat\tau^2 = 0$, all finite estimates
shrink to `0.0`.

## Input and Output

**Input**: A Polars DataFrame with DMC results containing `meth_diff` and:

- `meth_diff_ci_lo` and `meth_diff_ci_hi` when `se_from="ci"` (default), or
- `coef_se` when `se_from="coef_se"` (GLM backend, logit scale).

**Output**: A new Polars DataFrame containing every original column unchanged
(including `meth_diff`), plus three appended columns:

| Column | Type | Description |
|--------|------|-------------|
| `meth_diff_shrunk` (or `out_col`) | `Float64` | Empirical-Bayes shrunk effect estimate |
| `meth_diff_se` | `Float64` | Per-site standard error used for shrinkage |
| `shrinkage_factor` | `Float64` | $\hat\tau^2 / (\hat\tau^2 + \text{SE}_i^2) \in [0, 1]$ (`0` = strong shrinkage, `1` = untouched) |

## Signature & Parameters

```python
from epykit.dmc import shrink_meth_diff

shrink_meth_diff(
    dmc_df: pl.DataFrame,
    *,
    se_from: str = "ci",
    out_col: str = "meth_diff_shrunk",
) -> pl.DataFrame
```

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `dmc_df` | `pl.DataFrame` | required | DMC result DataFrame from `ep.tl.dmc()` |
| `se_from` | `"ci"` \| `"coef_se"` | `"ci"` | Keyword-only. Source of per-site SE (`"ci"` uses 95% CI width on the $\Delta\beta$ scale; `"coef_se"` uses GLM `coef_se` on the logit scale) |
| `out_col` | `str` | `"meth_diff_shrunk"` | Keyword-only. Name of the appended shrunk-effect column |

## Visualizing Original vs. Shrunk Volcano Plots

Because `md.dmc` is a read-only property backed by `md.varm[last_key]` and
`ep.pl.volcano(md)` plots the `meth_diff` column, compare the two by updating
`md.varm[key]` (or plotting on a temporary copy) and setting titles on the
matplotlib axes:

```python
import matplotlib.pyplot as plt
import polars as pl
from epykit.dmc import shrink_meth_diff

dmc_key = md.uns["dmc"]["last_key"]
orig_df = md.varm[dmc_key]
shrunk_df = shrink_meth_diff(orig_df)

fig, axes = plt.subplots(1, 2, figsize=(12, 5))

# Original
ep.pl.volcano(md, ax=axes[0])
axes[0].set_title("Original meth_diff")

# Temporarily swap meth_diff with meth_diff_shrunk for plotting
md.varm[dmc_key] = shrunk_df.with_columns(pl.col("meth_diff_shrunk").alias("meth_diff"))
ep.pl.volcano(md, ax=axes[1])
axes[1].set_title("Shrunk meth_diff")

# Restore original table
md.varm[dmc_key] = orig_df

plt.tight_layout()
plt.savefig("shrinkage_comparison.png", dpi=150)
```

## Notes

- Shrinkage does **not** alter `pvalue`, `qvalue`, or `reject` -- significance
  calls are unchanged.
- `shrink_meth_diff()` returns a new DataFrame and does not mutate `md` in
  place.
- Run shrinkage after `ep.tl.dmc()` as a post-processing step for ranking,
  visualisation, or downstream regression on effect sizes.
