# Annotation Plots

Four `annotatr`-style visualization functions for exploring how differential
methylation distributes across genomic features and CpG island contexts. All
four default to `level="dmr"` (reading `md.uns["dmr"]`), so run `ep.tl.dmr(md)`
**before** `ep.tl.annotate(md, ...)` so that the DMR region table is annotated.
Pass `level="dmc"` to plot the annotated per-CpG table (`md.dmc`) instead.

```python
import epykit as ep

md = ep.load("methyl_store/results/analysis")
ep.tl.dmc(md)
ep.tl.dmr(md)
ep.tl.annotate(
    md,
    gtf="reference/gencode.gtf",
    cpg_islands="reference/cpg_islands.bed",
    multi_annotation=True,  # default; required for plot_coannotations()
)
```

---

## Annotation Counts

`ep.pl.plot_annotation_counts()` displays a bar or pie chart of region (or CpG)
counts per annotation class (`annotatr`'s `plot_annotation` equivalent). When
passed a list-valued multi-annotation column such as
`annot_col="all_overlapping_features"`, each region contributes once to every
feature class it overlaps.

```python
ep.pl.plot_annotation_counts(
    md,
    *,
    level: str = "dmr",
    annot_col: str = "feature_type",
    kind: str = "bar",
    autopct: str | None = "%1.1f%%",
    title: str | None = None,
    ax=None,
    figsize: tuple | None = None,
    save: str | None = None,
) -> tuple[Figure, Axes]
```

### Parameters

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `md` | `MethylData` | *required* | Data with annotations from `ep.tl.annotate()` |
| `level` *(kw-only)* | `str` | `"dmr"` | `"dmr"` (`md.uns["dmr"]`) or `"dmc"` (`md.dmc`) |
| `annot_col` *(kw-only)* | `str` | `"feature_type"` | Scalar or list-valued annotation column (e.g., `"feature_type"`, `"cpg_context"`, `"all_overlapping_features"`) |
| `kind` *(kw-only)* | `str` | `"bar"` | `"bar"` (vertical bar chart) or `"pie"` (pie chart with right-hand legend) |
| `autopct` *(kw-only)* | `str \| None` | `"%1.1f%%"` | Pie-only percentage label format string; `None` hides slice percentages |
| `title` *(kw-only)* | `str \| None` | `None` | Custom plot title; defaults to `f"Annotation counts ({level})"` |
| `ax` *(kw-only)* | `Axes \| None` | `None` | Existing axes to draw on; creates a new figure if `None` |
| `figsize` *(kw-only)* | `tuple[float, float] \| None` | `None` | Figure size in inches; defaults to `(7, 4)` for `"bar"` and `(6, 5)` for `"pie"` |
| `save` *(kw-only)* | `str \| None` | `None` | Filename stem (writes `figures/<save>.png` at 150 dpi and closes the figure) |

### Returns

`(fig, ax)` — `tuple[matplotlib.figure.Figure, matplotlib.axes.Axes]`.

### Examples

```python
# Per-DMR feature counts (default) -> figures/dmr_features.png
fig, ax = ep.pl.plot_annotation_counts(md, save="dmr_features")

# Per-DMC CpG-island pie chart -> figures/dmc_cpg_pie.png
fig, ax = ep.pl.plot_annotation_counts(
    md,
    level="dmc",
    annot_col="cpg_context",
    kind="pie",
    title="DMC CpG Island Context",
    save="dmc_cpg_pie",
)

# Multi-annotation exploded counts
fig, ax = ep.pl.plot_annotation_counts(
    md,
    annot_col="all_overlapping_features",
    save="dmr_all_overlaps",
)
```

---

## Numerical by Annotation

`ep.pl.plot_numerical_by_annotation()` draws a faceted grid of histograms
showing the distribution of a numeric column (`value`, default `"meth_diff"`)
within each annotation class (`annotatr`'s `plot_numerical` equivalent). When
`background=True` (default), a red step-histogram of all regions is overlaid on
every facet for visual comparison against the genome-wide distribution.

!!! note "No `ax` parameter"
    Because `plot_numerical_by_annotation()` creates a multi-panel facet grid,
    it **does not accept `ax`**.

```python
ep.pl.plot_numerical_by_annotation(
    md,
    *,
    value: str = "meth_diff",
    annot_col: str = "feature_type",
    level: str = "dmr",
    bins: int = 30,
    background: bool = True,
    density: bool = True,
    ncols: int = 3,
    figsize: tuple | None = None,
    sharex: bool = True,
    save: str | None = None,
) -> tuple[Figure, np.ndarray]
```

### Parameters

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `md` | `MethylData` | *required* | Data with annotations from `ep.tl.annotate()` |
| `value` *(kw-only)* | `str` | `"meth_diff"` | Numeric column on the annotated table to histogram |
| `annot_col` *(kw-only)* | `str` | `"feature_type"` | Annotation column defining the facets (supports scalar or list-valued columns) |
| `level` *(kw-only)* | `str` | `"dmr"` | `"dmr"` (`md.uns["dmr"]`) or `"dmc"` (`md.dmc`) |
| `bins` *(kw-only)* | `int` | `30` | Number of shared histogram bins across all facets |
| `background` *(kw-only)* | `bool` | `True` | Overlay an `"All"` step-histogram background across every facet |
| `density` *(kw-only)* | `bool` | `True` | Normalize histograms to density (`True`) or raw counts (`False`) |
| `ncols` *(kw-only)* | `int` | `3` | Number of columns in the facet grid |
| `figsize` *(kw-only)* | `tuple[float, float] \| None` | `None` | Figure size in inches; defaults to `(3.4 * ncols, 2.4 * nrows)` |
| `sharex` *(kw-only)* | `bool` | `True` | Share x-axis limits across facets |
| `save` *(kw-only)* | `str \| None` | `None` | Filename stem (writes `figures/<save>.png` at 150 dpi and closes the figure) |

### Returns

`(fig, axes)` — `tuple[matplotlib.figure.Figure, numpy.ndarray]`, where `axes`
is a 2D array of shape `(nrows, ncols)` containing the subplot `Axes`.

### Example

```python
# DMR methylation difference across CpG island contexts
fig, axes = ep.pl.plot_numerical_by_annotation(
    md,
    value="meth_diff",
    annot_col="cpg_context",
    level="dmr",
    bins=25,
    ncols=2,
    save="meth_diff_by_cpg_context",
)

# Case-group mean beta across gene features
fig, axes = ep.pl.plot_numerical_by_annotation(
    md,
    value="mean_beta_case",
    annot_col="feature_type",
    background=True,
    save="beta_case_by_feature",
)
```

---

## Co-annotations

`ep.pl.plot_coannotations()` displays a pairwise co-occurrence matrix showing
how often pairs of annotation classes occur on the same region (or CpG).
Requires a list-valued column such as `"all_overlapping_features"` produced by
`ep.tl.annotate(md, ..., multi_annotation=True)` (the default).

```python
ep.pl.plot_coannotations(
    md,
    *,
    annot_col: str = "all_overlapping_features",
    level: str = "dmr",
    mode: str = "heatmap",
    annot_log: bool = False,
    cmap: str = "viridis",
    ax=None,
    figsize=(6, 5),
    save: str | None = None,
) -> tuple[Figure, Axes]
```

### Parameters

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `md` | `MethylData` | *required* | Data annotated with `multi_annotation=True` |
| `annot_col` *(kw-only)* | `str` | `"all_overlapping_features"` | List-valued (`List[Utf8]`) multi-annotation column |
| `level` *(kw-only)* | `str` | `"dmr"` | `"dmr"` (`md.uns["dmr"]`) or `"dmc"` (`md.dmc`) |
| `mode` *(kw-only)* | `str` | `"heatmap"` | `"heatmap"` (raw pairwise co-occurrence counts; diagonal = class totals) or `"proportion"` (row-normalized fraction of class `i` also hitting class `j`) |
| `annot_log` *(kw-only)* | `bool` | `False` | When `mode="heatmap"`, color cells by `log10(count + 1)` while still printing raw counts in each cell |
| `cmap` *(kw-only)* | `str` | `"viridis"` | Matplotlib colormap |
| `ax` *(kw-only)* | `Axes \| None` | `None` | Existing axes to draw on; creates a new figure if `None` |
| `figsize` *(kw-only)* | `tuple[float, float]` | `(6, 5)` | Figure size in inches when `ax` is `None` |
| `save` *(kw-only)* | `str \| None` | `None` | Filename stem (writes `figures/<save>.png` at 150 dpi and closes the figure) |

### Returns

`(fig, ax)` — `tuple[matplotlib.figure.Figure, matplotlib.axes.Axes]`.

### Example

```python
# Log-scaled count heatmap -> figures/coannotations_log.png
fig, ax = ep.pl.plot_coannotations(md, mode="heatmap", annot_log=True, save="coannotations_log")

# Row-normalized co-occurrence proportions -> figures/coannotations_prop.png
fig, ax = ep.pl.plot_coannotations(md, mode="proportion", save="coannotations_prop")
```

---

## Categorical Annotations

`ep.pl.plot_categorical()` draws a stacked bar chart of annotation classes
(`annot_col`) broken down across groups (`group_col`, default `"dmr_type"`,
which automatically falls back to `"DM_status"` if present). By default it
normalizes each bar to 100% (`position="fill"`) and prepends an `"all"` bar
summarizing all regions (`include_all_group=True`).

```python
ep.pl.plot_categorical(
    md,
    *,
    group_col: str = "dmr_type",
    annot_col: str = "feature_type",
    level: str = "dmr",
    position: str = "fill",
    include_all_group: bool = True,
    annotation_order: Sequence[str] | None = None,
    ax=None,
    figsize=(6, 5),
    save: str | None = None,
) -> tuple[Figure, Axes]
```

### Parameters

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `md` | `MethylData` | *required* | Data with annotations from `ep.tl.annotate()` |
| `group_col` *(kw-only)* | `str` | `"dmr_type"` | Categorical column on the annotated table driving the x-axis (falls back to `"DM_status"` if absent) |
| `annot_col` *(kw-only)* | `str` | `"feature_type"` | Scalar or list-valued annotation column driving the stacked fill |
| `level` *(kw-only)* | `str` | `"dmr"` | `"dmr"` (`md.uns["dmr"]`) or `"dmc"` (`md.dmc`) |
| `position` *(kw-only)* | `str` | `"fill"` | `"fill"` (proportions summing to 1.0) or `"stack"` (raw counts) |
| `include_all_group` *(kw-only)* | `bool` | `True` | Prepend an `"all"` aggregate bar before the individual group bars |
| `annotation_order` *(kw-only)* | `Sequence[str] \| None` | `None` | Explicit bottom-to-top ordering of annotation stacks; defaults to alphabetical |
| `ax` *(kw-only)* | `Axes \| None` | `None` | Existing axes to draw on; creates a new figure if `None` |
| `figsize` *(kw-only)* | `tuple[float, float]` | `(6, 5)` | Figure size in inches when `ax` is `None` |
| `save` *(kw-only)* | `str \| None` | `None` | Filename stem (writes `figures/<save>.png` at 150 dpi and closes the figure) |

### Returns

`(fig, ax)` — `tuple[matplotlib.figure.Figure, matplotlib.axes.Axes]`.

### Example: composing single-axes annotation plots

The three single-axes annotation functions (`plot_annotation_counts`,
`plot_coannotations`, and `plot_categorical`) accept `ax` and can be combined
with [`ep.pl.figure_grid()`](figure-grid.md). Render
`plot_numerical_by_annotation()` as its own figure since it manages its own
facet grid.

```python
fig, axes = ep.pl.figure_grid(
    panels={
        "A": (ep.pl.plot_annotation_counts, dict(md=md, kind="bar")),
        "B": (ep.pl.plot_coannotations, dict(md=md, mode="heatmap", annot_log=True)),
        "C": (
            ep.pl.plot_categorical,
            dict(
                md=md,
                group_col="dmr_type",
                annot_col="feature_type",
                position="fill",
                annotation_order=["promoter", "5utr", "exon", "intron", "3utr", "intergenic"],
            ),
        ),
    },
    layout="A B / C C",
    figsize=(12, 9),
    save="annotation_summary",
    md=md,
)

# Faceted numerical plot as a standalone figure
fig_num, axes_num = ep.pl.plot_numerical_by_annotation(
    md,
    value="meth_diff",
    annot_col="feature_type",
    save="annotation_numerical",
)
```
