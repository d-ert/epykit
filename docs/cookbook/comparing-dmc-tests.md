# Choosing a DMC Test

epykit ships 4 public statistical backends for per-CpG differential methylation
calling (plus an `"auto"` dispatcher and the internal `glm_contrast` path for
formulas/contrasts). This guide helps you pick the right one for your analysis.

## Decision Guide

### Default: auto-selection

```python
ep.tl.dmc(md, test="auto")
```

`test="auto"` inspects your design and selects the appropriate engine:

- **`formula=` or `contrast=` supplied** -- routes to `glm_contrast` (stored in
  `md.varm["dmc_glm_contrast"]`).
- **`n >= 2` per group** -- selects `lr` (quasi-binomial likelihood-ratio).
- **`n = 1` per group** -- selects `fisher` (pooled Fisher exact; requires
  `allow_n1=True`).

For most two-group analyses, `test="auto"` (resolving to `lr`) is the right
choice.

### Opt-in sensitivity extensions on `lr`

```python
ep.tl.dmc(
    md,
    test="lr",
    fdr_method="fdr_tsbh",
    neighbour_combine=True,
    sep_fallback=True,
    dispersion="eb",
)
```

These opt-in knobs (neighbour-aware signed Stouffer p-value combining,
two-stage adaptive Benjamini-Hochberg FDR, separation-aware Fisher fallback,
and empirical-Bayes dispersion moderation) can be toggled individually when
you want higher sensitivity.

### Covariates or multi-group designs: GLM contrast

```python
ep.tl.dmc(md, formula="~ group + age + sex", contrast="group")
# Stored at md.varm["dmc_glm_contrast"] (also accessible via md.dmc)
```

When `formula=` or `contrast=` is specified, epykit runs batched CPU IRLS
binomial GLM (`glm_contrast`) at every CpG, adjusting for all covariates in
the formula. Use this whenever confounders (age, sex, batch, donor) or 3+
groups are present.

### Conservative baseline: bare `lr`

```python
ep.tl.dmc(md, test="lr")
```

Bare `lr` with default settings (`dispersion="eb"`, `fdr_method="fdr_bh"`, no
post-processing extensions) provides a well-calibrated baseline with controlled
FPR.

### Quick exploration: `welch_t`

```python
ep.tl.dmc(md, test="welch_t")
```

`welch_t` compares per-replicate raw beta values using a Welch *t*-test
accumulated via Welford's algorithm. It is very fast because it skips count
modelling entirely, but it ignores read-depth uncertainty and **can be
anti-conservative near boundary methylation values ($\beta \approx 0$ or $1$)
or at small $n$** when one group has zero between-replicate variance. Prefer
`test="lr"` for formal inference.

### Single replicate: `fisher`

```python
ep.tl.dmc(md, test="auto", allow_n1=True)
# auto-selects fisher at n=1
```

When you have only one sample per group, `fisher` runs a vectorized Fisher
exact test on pooled reads. It ignores between-replicate biological variance
and produces anti-conservative p-values.

!!! warning "n=1 limitations"
    Fisher exact at `n = 1` ignores biological variance. P-values should not be
    reported as evidence of differential methylation; use only for exploration.

### Cross-validation with R packages

- `ep.tl.dmc(md, test="lr")` is comparable to **methylKit**'s overdispersed
  logistic regression test.
- `ep.tl.dmc(md, test="lr", smoothing=True, smoothing_span_bp=500)` matches
  **DSS**'s `DMLfit.multiFactor(smoothing=TRUE)` uniform-box count smoothing.

!!! note "Engines removed in 0.7.5"
    `cmh` (use `formula="~ group + batch", contrast="group"`), `bb_lr` (use
    `lr`), `score` (use `lr`), and `logit_t` (use `welch_t`). All four raise
    `ValueError` with a migration hint.

## Comparison Table

| Test | `varm` key | Speed | Power | FPR Control | Covariate Support | Min Replicates |
|------|------------|-------|-------|-------------|-------------------|----------------|
| `lr` | `dmc_lr` | Fast | High | Good | No (use `formula=`) | 2 |
| `glm` / `glm_contrast` | `dmc_glm` / `dmc_glm_contrast` | Moderate | High | Good | Yes (full Wilkinson formula) | 2 |
| `welch_t` | `dmc_welch_t` | Very fast | Moderate | Caveated near $\beta \in \{0, 1\}$ / small $n$ | No | 2 |
| `fisher` | `dmc_fisher` | Fast | Low (no bio variance) | Anti-conservative | No | 1 |

## Recipes by Scenario

| Scenario | Recommended Call | Key Parameters |
|----------|-----------------|----------------|
| Standard two-group WGBS (`n >= 3`) | `ep.tl.dmc(md, test="lr")` | Defaults (or opt in to `neighbour_combine=True`) |
| Two-group with confounders | `ep.tl.dmc(md, formula="~ group + age + sex", contrast="group")` | Writes `md.varm["dmc_glm_contrast"]` |
| Batch-stratified design | `ep.tl.dmc(md, formula="~ group + batch", contrast="group")` | Writes `md.varm["dmc_glm_contrast"]` |
| Multi-group (3+ levels) | `ep.tl.dmc(md, formula="~ group", contrast="group")` | Ingest with `groups=[...]` |
| Small sample size (`n = 2`) | `ep.tl.dmc(md, test="lr")` | Default `dispersion="eb"` stabilises small-$n$ estimates |
| DSS-style smoothed counts | `ep.tl.dmc(md, test="lr", smoothing=True)` | `smoothing_span_bp=500` |
| Single replicate (`n = 1`) | `ep.tl.dmc(md, test="auto", allow_n1=True)` | Exploratory only (`fisher`) |
| Quick exploratory look | `ep.tl.dmc(md, test="welch_t")` | Fast; not for final boundary-CpG calls |
| Publication with strict FDR | `ep.tl.dmc(md, test="lr", fdr_method="fdr_bh")` | Bare `lr` defaults |
