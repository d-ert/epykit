# DMR Plots

Four functions for visualizing differentially methylated regions (DMRs).
`dmr_boxplot`, `dmr_violin`, and `dmr_heatmap` read `md.uns["dmr"]` from a prior
`ep.tl.dmr(md)` call; `dmr_overlap` compares 2–6 named Polars DataFrames (from
different DMR methods, contrasts, or parameter presets).

```python
import epykit as ep

md = ep.load("methyl_store/results/analysis")
ep.tl.dmc(md)
ep.tl.dmr(md)
```

!!! note "Multi-axes functions and `ax`"
    `dmr_boxplot`, `dmr_violin`, and `dmr_heatmap` create their own multi-axes
    figure layouts and **do not accept `ax`**. Only `dmr_overlap` accepts `ax`.

---

## DMR Boxplot

`ep.pl.dmr_boxplot()` renders a multi-panel grid (up to 5 columns, capped at 25
panels) of **jittered strip plots** showing per-sample mean methylation
(`md.region_beta()`) for the top `top_n` DMRs ranked ascending by `by`. Samples
are grouped and colored by `md.obs[group_by]`.

```python
ep.pl.dmr_boxplot(
    md,
    *,
    top_n: int = 10,
    by: str = "qvalue",
    group_by: str = "group",
    figsize=None,
    save: str | None = None,
) -> tuple[Figure, list[Axes]]
```

### Parameters

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `md` | `MethylData` | *required* | Data with DMR results on `md.uns["dmr"]` |
| `top_n` *(kw-only)* | `int` | `10` | Number of top DMRs to display, ranked ascending by `by` (capped at `25` or `len(dmr)`) |
| `by` *(kw-only)* | `str` | `"qvalue"` | DMR-table column used for ascending ranking; falls back to `"pvalue"` (then the first column) if absent |
| `group_by` *(kw-only)* | `str` | `"group"` | `md.obs` column used to group and color samples |
| `figsize` *(kw-only)* | `tuple[float, float] \| None` | `None` | Figure size in inches; defaults to `(3.4 * cols, 3.0 * rows)` |
| `save` *(kw-only)* | `str \| None` | `None` | Filename stem (writes `figures/<save>.png` at 150 dpi and closes the figure) |

### Returns

`(fig, axes)` — `tuple[matplotlib.figure.Figure, list[matplotlib.axes.Axes]]`
(one `Axes` per DMR panel).

### Example

```python
# Top 10 DMRs ranked by combined_qvalue -> figures/dmr_strip_top10.png
fig, axes = ep.pl.dmr_boxplot(
    md,
    top_n=10,
    by="combined_qvalue",
    group_by="group",
    save="dmr_strip_top10",
)
```

---

## DMR Violin Plot

`ep.pl.dmr_violin()` draws a **faceted aggregate violin plot** summarizing
per-DMR mean beta across entire DMR sets. It creates one facet per unique
value of `split` (default `"dmr_type"`, producing `"Hyper DMRs"` and
`"Hypo DMRs"` facets), with two violins per facet comparing control
(`value_control`) vs case (`value_case`) distributions, optionally overlaid
with a white box-and-whisker (`show_box=True`).

```python
ep.pl.dmr_violin(
    md,
    *,
    split: str = "dmr_type",
    value_case: str = "mean_beta_case",
    value_control: str = "mean_beta_control",
    case_label: str | None = None,
    control_label: str | None = None,
    show_box: bool = True,
    figsize: tuple | None = None,
    save: str | None = None,
) -> tuple[Figure, list[Axes]]
```

### Parameters

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `md` | `MethylData` | *required* | Data with DMR results on `md.uns["dmr"]` |
| `split` *(kw-only)* | `str` | `"dmr_type"` | Categorical DMR-table column defining the facets (e.g., `"dmr_type"`, `"feature_type"`, `"cpg_context"`) |
| `value_case` *(kw-only)* | `str` | `"mean_beta_case"` | DMR-table column holding case-group per-DMR methylation level |
| `value_control` *(kw-only)* | `str` | `"mean_beta_control"` | DMR-table column holding control-group per-DMR methylation level |
| `case_label` *(kw-only)* | `str \| None` | `None` | Display label for the case violin; inferred from `md.obs["group"]` and `md.treatment_ids` when `None` |
| `control_label` *(kw-only)* | `str \| None` | `None` | Display label for the control violin; inferred from `md.obs["group"]` and `md.control_ids` when `None` |
| `show_box` *(kw-only)* | `bool` | `True` | Overlay a median/IQR box-and-whisker inside each violin |
| `figsize` *(kw-only)* | `tuple[float, float] \| None` | `None` | Figure size in inches; defaults to `(3.4 * n_facets, 4.2)` |
| `save` *(kw-only)* | `str \| None` | `None` | Filename stem (writes `figures/<save>.png` at 150 dpi and closes the figure) |

### Returns

`(fig, axes)` — `tuple[matplotlib.figure.Figure, list[matplotlib.axes.Axes]]`
(one `Axes` per `split` facet).

### Example

```python
# Hyper and hypo DMR aggregate violins with custom labels
fig, axes = ep.pl.dmr_violin(
    md,
    control_label="WT",
    case_label="KO",
    show_box=True,
    save="dmr_violin",
)

# Facet by genomic feature (requires prior ep.tl.annotate(md, gtf=...))
fig, axes = ep.pl.dmr_violin(md, split="feature_type", save="dmr_violin_features")
```

---

## DMR Heatmap

`ep.pl.dmr_heatmap()` builds a per-DMR mean beta matrix (rows = top `n_top`
DMRs ranked ascending by `by`; columns = samples) and renders a heatmap with
optional **hierarchical row clustering** and a left-hand dendrogram. Columns are
**not** hierarchically clustered; instead, when `group_by` is set, samples are
sorted by group with a labeled bracket drawn above each group. If the DMR table
has been annotated (`gene_name` or `gene_id` column), up to `label_genes` gene
names (selected by largest `|meth_diff|`) are printed along the right margin
with non-overlapping leader lines.

```python
ep.pl.dmr_heatmap(
    md,
    *,
    n_top: int = 200,
    by: str = "qvalue",
    cluster_rows: bool = True,
    cluster_method: str = "average",
    cluster_metric: str = "euclidean",
    group_by: str | None = "group",
    label_genes: int | bool = 20,
    cmap: str = "RdYlBu_r",
    vmin: float = 0.0,
    vmax: float = 1.0,
    figsize: tuple | None = None,
    save: str | None = None,
) -> tuple[Figure, dict[str, Axes]]
```

### Parameters

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `md` | `MethylData` | *required* | Data with DMR results on `md.uns["dmr"]` |
| `n_top` *(kw-only)* | `int` | `200` | Number of DMRs to include, ranked ascending by `by` |
| `by` *(kw-only)* | `str` | `"qvalue"` | DMR-table column for ranking; falls back to `"pvalue"` then the first column if absent |
| `cluster_rows` *(kw-only)* | `bool` | `True` | Hierarchically cluster complete (non-NaN) rows and draw a left dendrogram |
| `cluster_method` *(kw-only)* | `str` | `"average"` | Linkage method forwarded to `scipy.cluster.hierarchy.linkage` |
| `cluster_metric` *(kw-only)* | `str` | `"euclidean"` | Distance metric forwarded to `scipy.cluster.hierarchy.linkage` |
| `group_by` *(kw-only)* | `str \| None` | `"group"` | `md.obs` column used to sort columns and draw group brackets; `None` keeps `md.obs` order |
| `label_genes` *(kw-only)* | `int \| bool` | `20` | Number of gene labels on the right margin (by largest `\|meth_diff\|`); `True` uses `20`, `False`/`0` disables |
| `cmap` *(kw-only)* | `str` | `"RdYlBu_r"` | Matplotlib colormap for beta values |
| `vmin` *(kw-only)* | `float` | `0.0` | Lower colormap clipping limit |
| `vmax` *(kw-only)* | `float` | `1.0` | Upper colormap clipping limit |
| `figsize` *(kw-only)* | `tuple[float, float] \| None` | `None` | Figure size in inches; auto-scaled from sample count, row count, and `label_genes` when `None` |
| `save` *(kw-only)* | `str \| None` | `None` | Filename stem (writes `figures/<save>.png` at 150 dpi and closes the figure) |

### Returns

`(fig, axes_dict)` — `tuple[matplotlib.figure.Figure, dict[str, matplotlib.axes.Axes]]`
with keys `"heatmap"`, `"dendrogram"`, `"group_bracket"`, `"labels"`, and
`"colorbar"`.

### Example

```python
ep.tl.annotate(md, gtf="reference/gencode.gtf")

fig, axes = ep.pl.dmr_heatmap(
    md,
    n_top=150,
    by="combined_qvalue",
    cluster_rows=True,
    cluster_method="ward",
    label_genes=25,
    save="dmr_heatmap",
)
```

---

## DMR Overlap

`ep.pl.dmr_overlap()` visualizes intersections across **2 to 6** named DMR (or
DMC) tables passed as a mapping `sets: Mapping[str, pl.DataFrame]` — it does
**not** take `md` as its first argument:

- **2 sets:** draws a 2-circle Venn diagram.
- **3–6 sets:** draws a matplotlib-only UpSet plot (intersection bar chart on
  top, membership dot matrix below, and set-total horizontal bars on the right).
  If a pre-made `ax` is supplied for 3+ sets, it falls back to a compact
  single-axes bar chart of intersection sizes.

```python
ep.pl.dmr_overlap(
    sets: Mapping[str, pl.DataFrame],
    *,
    key_cols: tuple[str, ...] = ("chrom", "start", "end"),
    min_size: int = 1,
    sort_by: str = "size",
    figsize=(8, 5),
    ax=None,
    save: str | None = None,
    md=None,
) -> tuple[Figure, Axes | tuple[Axes, Axes, Axes]]
```

### Parameters

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `sets` | `Mapping[str, pl.DataFrame]` | *required* | Dictionary mapping set labels to Polars DataFrames (2 to 6 entries) |
| `key_cols` *(kw-only)* | `tuple[str, ...]` | `("chrom", "start", "end")` | Columns identifying matching entries across tables; pass `("chrom", "pos")` for DMC tables |
| `min_size` *(kw-only)* | `int` | `1` | Minimum exclusive intersection size to include (UpSet only) |
| `sort_by` *(kw-only)* | `str` | `"size"` | UpSet ordering: `"size"` (descending) or `"degree"` (number of participating sets, then size) |
| `figsize` *(kw-only)* | `tuple[float, float]` | `(8, 5)` | Figure size in inches when `ax` is `None` |
| `ax` *(kw-only)* | `Axes \| None` | `None` | Optional axes; renders Venn (2 sets) or single-axes intersection bar chart (3+ sets) |
| `save` *(kw-only)* | `str \| None` | `None` | Filename stem; **only writes `figures/<save>.png` when `md` is also passed** |
| `md` *(kw-only)* | `MethylData \| None` | `None` | Required alongside `save` to write the figure and record it in `md.uns["figures"]` |

### Returns

- **2 sets:** `(fig, ax)` (`tuple[Figure, Axes]`)
- **3–6 sets with `ax=None`:** `(fig, (ax_bar, ax_mat, ax_tot))` (`tuple[Figure, tuple[Axes, Axes, Axes]]`)
- **3–6 sets with `ax` provided:** `(fig, ax)` (`tuple[Figure, Axes]`)

### Example: comparing DMR callers

```python
import epykit as ep

md = ep.load("methyl_store/results/analysis")
ep.tl.dmc(md)

ep.tl.dmr(md, method="regional_gls")
dmr_gls = md.uns["dmr"]

ep.tl.dmr(md, method="tile")
dmr_tile = md.uns["dmr"]

ep.tl.dmr(md, method="chain_merge")
dmr_chain = md.uns["dmr"]

# 2-set Venn diagram (pass md=md so save writes figures/dmr_venn.png)
fig, ax = ep.pl.dmr_overlap(
    {"regional_gls": dmr_gls, "tile": dmr_tile},
    save="dmr_venn",
    md=md,
)

# 3-set UpSet plot
fig, (ax_bar, ax_mat, ax_tot) = ep.pl.dmr_overlap(
    {"regional_gls": dmr_gls, "tile": dmr_tile, "chain_merge": dmr_chain},
    min_size=5,
    sort_by="size",
    save="dmr_upset",
    md=md,
)
```

!!! tip "Coordinate-exact vs interval overlap"
    `key_cols=("chrom", "start", "end")` matches identical coordinates (e.g.,
    fixed tiles or identical regions across contrasts). To compare overlapping
    intervals of differing boundaries (such as `regional_gls` vs `chain_merge`),
    first cluster intervals (for example with `bioframe.cluster`) and pass the
    shared cluster ID column as `key_cols=("cluster_id",)`.
