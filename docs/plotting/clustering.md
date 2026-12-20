# Clustering and Embedding Plots

Three functions for exploring sample-level relationships using dimensionality
reduction and pairwise correlation analysis. These help identify batch effects,
sample swaps, and outliers, and verify that biological replicates cluster
together.

```python
import epykit as ep

md = ep.load("methyl_store/results/analysis")
```

---

## PCA

`ep.pl.pca()` performs 2-component principal component analysis (`scikit-learn`)
on a single-pass, hash-subsampled sample-by-CpG beta matrix (`n_sites` common
CpGs with no NaN across samples) and plots PC1 vs PC2 with explained variance
percentages on the axes. Samples are colored automatically by `md.obs["group"]`
(falling back to `"treatment"` or `"condition"`). The computed result is cached
in `md.uns["_report_cache"]`.

```python
ep.pl.pca(
    md,
    *,
    n_sites: int = 10000,
    ax=None,
    figsize=(6, 5),
    save: str | None = None,
) -> tuple[Figure, Axes]
```

### Parameters

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `md` | `MethylData` | *required* | Methylation data object with at least 2 samples in `md.store` |
| `n_sites` *(kw-only)* | `int` | `10000` | Maximum number of common CpG sites to sample for PCA |
| `ax` *(kw-only)* | `Axes \| None` | `None` | Existing axes to draw on; creates a new figure if `None` |
| `figsize` *(kw-only)* | `tuple[float, float]` | `(6, 5)` | Figure size in inches when `ax` is `None` |
| `save` *(kw-only)* | `str \| None` | `None` | Filename stem (writes `figures/<save>.png` at 150 dpi and closes the figure) |

### Returns

`(fig, ax)` — `tuple[matplotlib.figure.Figure, matplotlib.axes.Axes]`.

### Example

```python
# Default 10,000 subsampled CpGs -> figures/pca.png
fig, ax = ep.pl.pca(md, save="pca")

# Larger site basis -> figures/pca_50k.png
fig, ax = ep.pl.pca(md, n_sites=50_000, figsize=(7, 6), save="pca_50k")
```

---

## UMAP

`ep.pl.umap()` computes a UMAP embedding of the subsampled per-sample beta
matrix and renders a 2D scatter plot. This can reveal nonlinear structure when
PCA does not cleanly separate sample groups.

!!! info "External dependency required"
    `ep.pl.umap()` lazy-imports `umap-learn`, which is not bundled with
    `epykit`. Install it directly before calling `ep.pl.umap()`:

    ```bash
    pip install umap-learn
    ```

```python
ep.pl.umap(
    md,
    *,
    n_sites: int = 10_000,
    n_neighbors: int = 15,
    min_dist: float = 0.1,
    n_components: int = 2,
    metric: str = "euclidean",
    color: str | None = None,
    seed: int = 42,
    ax=None,
    figsize=(6, 5),
    save: str | None = None,
) -> tuple[Figure, Axes]
```

### Parameters

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `md` | `MethylData` | *required* | Methylation data object with at least 2 samples in `md.store` |
| `n_sites` *(kw-only)* | `int` | `10_000` | Maximum number of common CpG sites to sample |
| `n_neighbors` *(kw-only)* | `int` | `15` | UMAP neighborhood size (clamped internally to `min(n_neighbors, max(n_samples - 1, 2))`) |
| `min_dist` *(kw-only)* | `float` | `0.1` | Minimum distance between embedded points (`umap.UMAP`) |
| `n_components` *(kw-only)* | `int` | `2` | Embedding dimensionality passed to `umap.UMAP` (scatter plots components 0 and 1) |
| `metric` *(kw-only)* | `str` | `"euclidean"` | Distance metric passed to `umap.UMAP` |
| `color` *(kw-only)* | `str \| None` | `None` | `md.obs` column used to color points; defaults to `"group"` if present, else `"treatment"` |
| `seed` *(kw-only)* | `int` | `42` | Random seed (`random_state`) for reproducible embeddings |
| `ax` *(kw-only)* | `Axes \| None` | `None` | Existing axes to draw on; creates a new figure if `None` |
| `figsize` *(kw-only)* | `tuple[float, float]` | `(6, 5)` | Figure size in inches when `ax` is `None` |
| `save` *(kw-only)* | `str \| None` | `None` | Filename stem (writes `figures/<save>.png` at 150 dpi and closes the figure) |

### Returns

`(fig, ax)` — `tuple[matplotlib.figure.Figure, matplotlib.axes.Axes]`.

### Example

```python
fig, ax = ep.pl.umap(
    md,
    n_sites=20_000,
    n_neighbors=10,
    min_dist=0.2,
    color="batch",
    seed=42,
    save="umap_batch",
)
```

---

## Sample Correlation

`ep.pl.sample_correlation()` renders the all-vs-all sample correlation matrix as
a heatmap (`RdBu_r`, scale `-1.0` to `1.0`). When `cluster=True` (default) and
there are at least 3 samples, rows and columns are reordered by average-linkage
hierarchical clustering on correlation distance (`1 - r`).

**Caching behavior:** If `md.uns["qc_sample_correlation"]` already exists (for
example from `ep.tl.qc(md, run_sample_correlation=True)`), `sample_correlation()`
plots the cached table directly. Otherwise, it **computes the correlation matrix
inline** using the requested `method` and caches it in
`md.uns["qc_sample_correlation"]`.

```python
ep.pl.sample_correlation(
    md,
    *,
    method: str = "spearman",
    cluster: bool = True,
    ax=None,
    figsize=(7, 6),
    save: str | None = None,
) -> tuple[Figure, Axes]
```

### Parameters

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `md` | `MethylData` | *required* | Methylation data object |
| `method` *(kw-only)* | `str` | `"spearman"` | Correlation method used when computing inline (`"spearman"` or `"pearson"`); also labels the colorbar |
| `cluster` *(kw-only)* | `bool` | `True` | Reorder samples by average-linkage hierarchical clustering (applied when `n_samples >= 3`) |
| `ax` *(kw-only)* | `Axes \| None` | `None` | Existing axes to draw on; creates a new figure if `None` |
| `figsize` *(kw-only)* | `tuple[float, float]` | `(7, 6)` | Figure size in inches when `ax` is `None` |
| `save` *(kw-only)* | `str \| None` | `None` | Filename stem (writes `figures/<save>.png` at 150 dpi and closes the figure) |

### Returns

`(fig, ax)` — `tuple[matplotlib.figure.Figure, matplotlib.axes.Axes]`.

### Example: complete clustering workflow

```python
import epykit as ep

md = ep.load("methyl_store/results/analysis")

# Optionally pre-compute via tl.qc (or let sample_correlation compute inline)
ep.tl.qc(md, run_sample_correlation=True, correlation_method="spearman")

fig, ax = ep.pl.pca(md, save="pca")
fig, ax = ep.pl.umap(md, save="umap")
fig, ax = ep.pl.sample_correlation(md, method="spearman", cluster=True, save="sample_corr")
```

### Interpreting the heatmap

- Diagonal values are `1.0` (self-correlation).
- Off-diagonal blocks of high correlation confirm consistent replicate grouping
  or reveal batch structure.
- Isolated samples with uniformly low off-diagonal correlation may indicate
  technical outliers, low coverage, or sample swaps.
