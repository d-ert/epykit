# QC Plots

Four plotting functions for quality control of methylation data: global
coverage distribution, top-DMC beta heatmap, Bismark M-bias curves, and a
7-panel composite QC dashboard.

```python
import epykit as ep

md = ep.load("methyl_store/results/analysis")
```

---

## Coverage Histogram

`ep.pl.coverage_histogram()` plots a pooled histogram of read coverage across
all CpG sites in `md.store`. For large methylstores, sites are deterministically
subsampled down to `max_points` rows before materializing.

```python
ep.pl.coverage_histogram(
    md,
    bins: int = 100,
    *,
    max_points: int = 1_000_000,
    ax=None,
    figsize=(6, 4),
    save: str | None = None,
) -> tuple[Figure, Axes]
```

### Parameters

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `md` | `MethylData` | *required* | Methylation data object with an on-disk `md.store` |
| `bins` | `int` | `100` | Number of histogram bins |
| `max_points` *(kw-only)* | `int` | `1_000_000` | Maximum number of coverage observations to materialize (deterministic modulo subsampling above this cap) |
| `ax` *(kw-only)* | `Axes \| None` | `None` | Existing axes to draw on; creates a new figure if `None` |
| `figsize` *(kw-only)* | `tuple[float, float]` | `(6, 4)` | Figure size in inches when `ax` is `None` |
| `save` *(kw-only)* | `str \| None` | `None` | Filename stem (writes `figures/<save>.png` at 150 dpi and closes the figure) |

### Returns

`(fig, ax)` — `tuple[matplotlib.figure.Figure, matplotlib.axes.Axes]`.

### Example

```python
fig, ax = ep.pl.coverage_histogram(md, bins=80, max_points=500_000, save="coverage_hist")
```

---

## Methylation Heatmap

`ep.pl.methylation_heatmap()` selects the top `n_top` differentially methylated
CpGs from `md.dmc` ranked by `|meth_diff|` descending, pulls per-sample beta
values from `md.store`, and renders a `seaborn.heatmap` (`cmap="viridis"`) with
CpG sites as rows and samples as columns. Unlike [`ep.pl.dmr_heatmap()`](dmr-plots.md#dmr-heatmap),
this function **does not perform hierarchical clustering**.

**Prerequisites:**

- `ep.tl.dmc(md)` must be run first so `md.dmc` is populated.
- `seaborn` must be installed (included in epykit's core dependencies).

```python
ep.pl.methylation_heatmap(
    md,
    n_top: int = 1000,
    ax=None,
    figsize=(8, 6),
    save: str | None = None,
) -> tuple[Figure, Axes]
```

### Parameters

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `md` | `MethylData` | *required* | Data object with DMC results on `md.dmc` |
| `n_top` | `int` | `1000` | Number of top DMCs (by `\|meth_diff\|` descending) to include as rows |
| `ax` | `Axes \| None` | `None` | Existing axes to draw on; creates a new figure if `None` |
| `figsize` | `tuple[float, float]` | `(8, 6)` | Figure size in inches when `ax` is `None` |
| `save` | `str \| None` | `None` | Filename stem (writes `figures/<save>.png` at 150 dpi and closes the figure) |

### Returns

`(fig, ax)` — `tuple[matplotlib.figure.Figure, matplotlib.axes.Axes]`.

### Example

```python
ep.tl.dmc(md)
fig, ax = ep.pl.methylation_heatmap(md, n_top=500, figsize=(8, 6), save="meth_heatmap")
```

---

## M-bias Plot

`ep.pl.mbias_plot()` plots percent methylation vs read position (bp) for one or
more samples on a **single panel** for the selected cytosine `context`
(`"CpG"`, `"CHG"`, or `"CHH"`). Each sample gets a distinct color, with solid
lines for read 1 (`R1`) and dashed lines for read 2 (`R2`).

The first argument `mbias_data` is a dictionary mapping `sample_id` to either a
pre-parsed Polars DataFrame or a file path (`str` or `Path`) to a raw Bismark
M-bias text report (parsed inline automatically).

```python
ep.pl.mbias_plot(
    mbias_data,
    *,
    context: str = "CpG",
    ax=None,
    figsize=(7, 4),
    save: str | None = None,
    md: MethylData | None = None,
) -> tuple[Figure, Axes]
```

### Parameters

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `mbias_data` | `dict[str, pl.DataFrame \| str \| Path]` | *required* | Mapping from sample ID to either a parsed M-bias DataFrame or a raw Bismark M-bias file path |
| `context` *(kw-only)* | `str` | `"CpG"` | Cytosine context to plot: `"CpG"`, `"CHG"`, or `"CHH"` (one context per call) |
| `ax` *(kw-only)* | `Axes \| None` | `None` | Existing axes to draw on; creates a new figure if `None` |
| `figsize` *(kw-only)* | `tuple[float, float]` | `(7, 4)` | Figure size in inches when `ax` is `None` |
| `save` *(kw-only)* | `str \| None` | `None` | Filename stem; **only writes `figures/<save>.png` when `md` is also passed** |
| `md` *(kw-only)* | `MethylData \| None` | `None` | Required alongside `save` to write the figure and record it in `md.uns["figures"]` |

### Returns

`(fig, ax)` — `tuple[matplotlib.figure.Figure, matplotlib.axes.Axes]`.

### Example

```python
mbias_files = {
    "ctrl_1": "bismark/ctrl_1.M-bias.txt",
    "ctrl_2": "bismark/ctrl_2.M-bias.txt",
    "trt_1": "bismark/trt_1.M-bias.txt",
    "trt_2": "bismark/trt_2.M-bias.txt",
}

# Plot CpG context and save (md=md is required for save to write)
fig, ax = ep.pl.mbias_plot(mbias_files, context="CpG", save="mbias_cpg", md=md)

# Plot all three contexts side by side using figure_grid
fig, axes = ep.pl.figure_grid(
    panels={
        "A": (ep.pl.mbias_plot, dict(mbias_data=mbias_files, context="CpG")),
        "B": (ep.pl.mbias_plot, dict(mbias_data=mbias_files, context="CHG")),
        "C": (ep.pl.mbias_plot, dict(mbias_data=mbias_files, context="CHH")),
    },
    layout="A B C",
    figsize=(15, 4),
    save="mbias_all_contexts",
    md=md,
)
```

---

## QC Dashboard

`ep.pl.qc_dashboard()` creates a 3×3 GridSpec composite figure with **7 panels**
reading only cached metrics already written to `md.obs` and `md.uns` (no extra
methylstore scans):

1. **Bisulfite conversion** — requires `tl.qc(md, chh_context_store=...)`
2. **Coverage** (mean coverage per sample) — populated by `tl.qc(md)`
3. **Global methylation** (colored by group) — populated by `tl.qc(md)`
4. **Sample correlation heatmap** — requires `tl.qc(md, run_sample_correlation=True)`
5. **Sex check** (`mean_chrx_beta`) — requires `tl.qc(md, run_sex_check=True)`
6. **Coverage flags** (`low_coverage_flag`) — populated by `tl.qc(md)`
7. **Cohort summary text** — sample count, raw/filtered site counts, DMC/DMR
   metadata, sex mismatches, and highest contamination scores

Any metric that has not been computed degrades gracefully to a captioned
placeholder panel rather than raising an error. This function creates its own
multi-panel layout and **does not accept `ax`**.

```python
ep.pl.qc_dashboard(
    md,
    *,
    figsize=(15, 9),
    save: str | None = None,
) -> tuple[Figure, list[Axes]]
```

### Parameters

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `md` | `MethylData` | *required* | Methylation data object (run `ep.tl.qc(md, ...)` first to populate panels) |
| `figsize` *(kw-only)* | `tuple[float, float]` | `(15, 9)` | Figure size in inches |
| `save` *(kw-only)* | `str \| None` | `None` | Filename stem (writes `figures/<save>.png` at 150 dpi and closes the figure) |

### Returns

`(fig, axes)` — `tuple[matplotlib.figure.Figure, list[matplotlib.axes.Axes]]`
containing `[ax1, ax2, ax3, ax4, ax5, ax6, ax7]`.

### Example: full QC workflow

```python
import epykit as ep

md = ep.load("methyl_store/results/analysis")

# Populate QC metrics (enable optional checks for a complete dashboard)
ep.tl.qc(
    md,
    run_sample_correlation=True,
    run_sex_check=True,
    run_contamination=True,
)
ep.tl.dmc(md)

# Individual QC plots
ep.pl.coverage_histogram(md, save="coverage_hist")
ep.pl.methylation_heatmap(md, n_top=1000, save="meth_heatmap")

# Composite 7-panel dashboard
fig, axes = ep.pl.qc_dashboard(md, save="qc_dashboard")
```
