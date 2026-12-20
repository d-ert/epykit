# Covariate & Multi-group Contrasts

`ep.tl.dmc()` supports covariate-adjusted designs, multi-group joint tests,
and continuous-covariate primary effects via Wilkinson-style formulas. When
`formula=` or `contrast=` is supplied, epykit routes to the `glm_contrast`
engine, fits a batched CPU IRLS binomial GLM at every CpG, and stores results
in `md.varm["dmc_glm_contrast"]` (also accessible via `md.dmc` / `md.get_dmc()`).

## Covariate-Adjusted Binary Contrast

Adjust for nuisance variables (batch, donor, age) while testing a binary
treatment effect:

```python
ep.tl.dmc(md, formula="~ group + donor", contrast="group")
```

This fits `logit(beta) ~ group + donor` at every CpG and tests the `group`
contrast using a dispersion-scaled Wald $\chi^2_1$ / $F(1, \text{df}_\phi)$
test (`reference="adaptive"` uses $F$ where $\hat\phi > 1$ and $\chi^2$
otherwise). Including `donor` or `batch` absorbs structured variance that
would otherwise inflate the residual dispersion.

!!! tip "When to adjust for covariates"
    Covariate adjustment is most impactful when the nuisance variable
    explains substantial variance (e.g. batch effects across sequencing
    runs or matched tumor/normal pairs from the same donor). If all samples
    come from a single batch and independent donors, the unadjusted `lr`
    test is usually sufficient.

## Multi-group Joint F-test

Test whether methylation differs across 3 or more groups simultaneously:

```python
ep.tl.dmc(md, formula="~ group", contrast="group")
```

When `group` is a categorical column with 3+ levels (e.g. `"WT"`, `"KO"`,
`"HET"`), epykit constructs the dummy-coded design matrix and runs a joint
dispersion-scaled Wald $F(k, \text{df}_\phi)$ / $\chi^2_k$ test across all
$k$ group dummy coefficients. This identifies CpGs where at least one group
differs from the others.

## Continuous Covariate as Primary Effect

Test whether methylation changes with a continuous variable (age, dose):

```python
ep.tl.dmc(md, formula="~ age", contrast="age")
```

This fits a linear effect of `age` on `logit(beta)` and tests the slope via a
single-coefficient dispersion-scaled Wald test.

## Auto-Selection of the GLM Contrast Path

When `formula=` or `contrast=` is supplied, `ep.tl.dmc()` automatically uses
the `glm_contrast` engine (`md.uns["dmc"]["test_used"] == "glm_contrast"`)
regardless of `test=`, because the closed-form two-group engines (`lr`,
`welch_t`, `fisher`) do not accept arbitrary design matrices:

```python
# Equivalent calls -- both write to md.varm["dmc_glm_contrast"]:
ep.tl.dmc(md, formula="~ group + batch", contrast="group")
ep.tl.dmc(md, formula="~ group + batch", contrast="group", test="glm")
```

To override patsy's default alphabetical reference level for the primary
categorical factor, pass `reference_level=`:

```python
ep.tl.dmc(
    md,
    formula="~ genotype + batch",
    contrast="genotype",
    reference_level="WT",
)
```

`reference_level` wraps the first string/categorical term in the formula as
`C(term, Treatment(reference='<level>'))`.

## Output Columns (`md.varm["dmc_glm_contrast"]`)

### Single-Coefficient Contrast (`k = 1`)

Alongside the standard DMC columns (`chrom`, `pos`, `strand`, `n_case`,
`n_control`, `n_valid_case`, `n_valid_control`, `mean_beta_case`,
`mean_beta_control`, `meth_diff`, `meth_diff_ci_lo`, `meth_diff_ci_hi`,
`pvalue`, `qvalue`, `reject`), single-coefficient contrasts emit:

| Column | Description |
|--------|-------------|
| `coef_treatment_log2` | Logit contrast coefficient converted to $\log_2$ units (`coef_treatment / ln(2)`) |
| `coef_treatment` | Estimated contrast coefficient $C\hat\beta$ on the logit scale |
| `coef_se` | Dispersion-scaled standard error $\sqrt{\hat\phi \cdot C \hat\Sigma C^\top}$ |

When a binary `treatment_col` split exists on `md.obs`, `meth_diff` and its
95% CI (`meth_diff_ci_lo`, `meth_diff_ci_hi`) are computed via the delta method
from the covariate-adjusted logit coefficient evaluated at the control-group
mean (so `meth_diff` and the CI agree with the adjusted p-value, while
`mean_beta_case` / `mean_beta_control` remain raw marginal group means). For
pure continuous-covariate designs with no binary split, `mean_beta_case`,
`mean_beta_control`, `meth_diff`, and the CI columns are `NaN`.

### Multi-group Joint Contrast (`k > 1`)

When `contrast` spans $k > 1$ degrees of freedom (e.g. a 3-level factor), the
scalar `coef_treatment` / `coef_se` columns are omitted and the table adds:

| Column | Description |
|--------|-------------|
| `f_stat` | Joint dispersion-scaled Wald $F$-statistic ($W / k$) |
| `df1` | Numerator degrees of freedom ($k$) |
| `df2` | Residual degrees of freedom ($\max(n_{\text{eff}} - p, 1)$) |
| `mean_beta_<level>` | Equal-weight mean beta for each factor level (e.g. `mean_beta_WT`, `mean_beta_KO`, `mean_beta_HET`) |
| `meth_diff_max` | Maximum pairwise methylation difference across levels ($\max \bar\beta_\ell - \min \bar\beta_\ell$) |

## Example: Adjusting for Batch Effects

```python
import epykit as ep

md = ep.read_bismark(
    "samples.csv",
    treatment_group="tumor",
    control_group="normal",
    assembly="hg38",
)

# Ensure batch info is present in md.obs (loaded from samplesheet columns)
print(md.obs.select(["sample_id", "group", "batch"]))

ep.pp.filter_coverage(md)
ep.pp.set_unite_type(md)

# Adjust for batch while testing group
ep.tl.dmc(md, formula="~ group + batch", contrast="group", reference_level="normal")

results = md.varm["dmc_glm_contrast"]  # or md.dmc
sig = results.filter(results["qvalue"] < 0.05)
print(f"{len(sig):,} significant DMCs after batch adjustment")
```

## Example: Three-Group Comparison

Pass `groups=[...]` to `ep.read_bismark()` so all three groups are ingested
(passing only `treatment_group` and `control_group` would filter out the third
group):

```python
import epykit as ep

md = ep.read_bismark(
    "samples.csv",
    groups=["WT", "KO", "HET"],
    assembly="hg38",
)

ep.pp.filter_coverage(md)
ep.pp.set_unite_type(md)

ep.tl.dmc(md, formula="~ group", contrast="group", reference_level="WT")

results = md.varm["dmc_glm_contrast"]
print(
    results.select(
        [
            "chrom",
            "pos",
            "f_stat",
            "pvalue",
            "qvalue",
            "mean_beta_WT",
            "mean_beta_KO",
            "mean_beta_HET",
            "meth_diff_max",
        ]
    )
)
```

## Covariate-Adjusted DMR Calling (`method="tile"`)

When you need covariate adjustment at the region level, use the tile DMR
caller with `design=` and/or `covariates=`:

```python
ep.tl.dmr(
    md,
    method="tile",
    tile_size_bp=1000,
    design="~ treatment + batch + age",
)
# Equivalent shorthand:
ep.tl.dmr(
    md,
    method="tile",
    tile_size_bp=1000,
    covariates=["batch", "age"],
)
```

Passing `design=` or `covariates=` to `ep.tl.dmr(..., method="tile")` forces
the tile engine onto the `glm` backend, fits a full vs. reduced deviance LR
test for `treatment_col` on pooled tile counts, and adds `coef_treatment` and
`coef_se` to `md.uns["dmr"]`. Note that `method="regional_gls"` requires
independent exchangeable samples and does not yet support covariate designs.

## Formula Syntax

Formulas follow Wilkinson notation as implemented by
[patsy](https://patsy.readthedocs.io/). The methylation response is implicit;
specify only the right-hand side:

| Formula | Meaning |
|---------|---------|
| `"~ group"` | Single factor (binary or multi-group) |
| `"~ group + batch"` | Factor with nuisance covariate |
| `"~ group + donor"` | Paired/matched design |
| `"~ age"` | Continuous primary effect |
| `"~ age + sex"` | Continuous effect adjusted for a categorical covariate |
| `"~ group + age + sex"` | Factor adjusted for mixed covariates |

## Contrast Specification

| Form | Example | Effect |
|------|---------|--------|
| Column name (continuous or binary) | `contrast="age"` | Single-coefficient dispersion-scaled Wald $\chi^2_1$ / $F$ test |
| Factor name (categorical, 3+ levels) | `contrast="group"` | Joint dispersion-scaled Wald $F$-test over all dummies |
| Patsy linear combination | `contrast="group[T.KO] - group[T.WT]"` | Single pairwise contrast |
| Raw NumPy matrix | `contrast=np.array([[0, 1, -1]])` | Custom `(k, p)` contrast matrix |

!!! note "Limitations on the contrast path"
    `empirical_fdr=True` and `materialize=False` raise `ValueError` on the
    `formula=` / `contrast=` path.

## Parameters

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `formula` | str \| None | `None` | Patsy formula on `md.obs` columns |
| `contrast` | str \| ndarray \| None | `None` | Contrast specification (defaults to `treatment_col` when omitted) |
| `covariates` | list[str] \| None | `None` | Convenience list of nuisance column names appended to the formula |
| `treatment_col` | str | `"treatment"` | Binary 0/1 column in `md.obs` |
| `reference_level` | str \| None | `None` | Keyword-only. Override patsy's alphabetical reference level for the first categorical factor in `formula` |
