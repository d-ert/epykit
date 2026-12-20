# Figure Grid

`ep.pl.figure_grid()` assembles publication-ready multi-panel figures using
matplotlib's `subplot_mosaic`. You describe the layout with letters (such as
`"A B / C D"` or `"A A B / C C C"`), map each letter in `panels` to a plot
specification or table, and `figure_grid()` renders the panels with uppercase
journal-style corner labels (`A`, `B`, `C`, ...).

## Signature

```python
ep.pl.figure_grid(
    panels: dict,
    *,
    layout: str | Sequence[Sequence[str]] = "A B / C D",
    figsize: tuple = (11, 7),
    label_fontsize: float = 14,
    label_weight: str = "bold",
    label_offset: tuple = (-0.08, 1.02),
    theme: str | None = "publication",
    width_ratios: Sequence[float] | None = None,
    height_ratios: Sequence[float] | None = None,
    save: str | None = None,
    md=None,
) -> tuple[Figure, dict[str, Axes]]
```

## Parameters

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `panels` | `dict` | *required* | Mapping from layout letters (`"A"`, `"B"`, ...) to panel specifications (see [Panel Entry Formats](#panel-entry-formats) below); omitted letters are turned off |
| `layout` *(kw-only)* | `str \| Sequence[Sequence[str]]` | `"A B / C D"` | Mosaic specification: a `/`‑separated string of space-separated row letters (repeat a letter to span cells) or a 2D sequence like `[["A", "B"], ["C", "C"]]` |
| `figsize` *(kw-only)* | `tuple[float, float]` | `(11, 7)` | Overall figure size in inches |
| `label_fontsize` *(kw-only)* | `float` | `14` | Font size of the corner panel letters |
| `label_weight` *(kw-only)* | `str` | `"bold"` | Font weight of the corner panel letters |
| `label_offset` *(kw-only)* | `tuple[float, float]` | `(-0.08, 1.02)` | `(x, y)` axes-fraction coordinates for each panel letter (`va="top"`, `ha="right"`) |
| `theme` *(kw-only)* | `str \| None` | `"publication"` | Theme passed to `ep.pl.apply_theme(theme)` before drawing (`"paper"`, `"publication"`, `"talk"`, `"poster"`); pass `None` to keep current `rcParams` |
| `width_ratios` *(kw-only)* | `Sequence[float] \| None` | `None` | Relative column widths forwarded to `gridspec_kw` |
| `height_ratios` *(kw-only)* | `Sequence[float] \| None` | `None` | Relative row heights forwarded to `gridspec_kw` |
| `save` *(kw-only)* | `str \| None` | `None` | Filename stem. When `md` is also given, writes `figures/<save>.png` at 150 dpi via `_save_fig` and tracks it in `md.uns["figures"]`; when `md` is `None`, writes `figures/<save>.png` at 300 dpi directly. Closes the figure in both cases |
| `md` *(kw-only)* | `MethylData \| None` | `None` | Optional `MethylData` object used to track `save` output in `md.uns["figures"]` |

## Returns

`(fig, axes_dict)` — `tuple[matplotlib.figure.Figure, dict[str, matplotlib.axes.Axes]]`,
mapping each layout letter (`"A"`, `"B"`, ...) to its `Axes` for any post-hoc
adjustments before saving manually.

## Panel Entry Formats

Each value in `panels` can be one of four forms:

1. **`(plot_fn, kwargs)`** *(recommended)* — `figure_grid()` injects `ax=ax`
   into a copy of `kwargs` and calls `plot_fn(**kwargs)`. Works with any
   epykit plotting function that accepts `ax`.
2. **`("table", df)`** — renders a Polars DataFrame, Pandas DataFrame, or list
   of dicts as a static matplotlib table inside that slot (truncated to at most
   20 rows and 8 columns).
3. **Bare `callable`** — called as `fn(ax=ax)`.
4. **Pre-built `(fig, ax)`** — replays common matplotlib artists (lines,
   scatter collections, bar rectangles, images, text, labels, legend) from the
   donor `ax` onto the mosaic slot and closes `fig` automatically. For complex
   plots, prefer `(plot_fn, kwargs)` so the plot draws directly into the slot.

!!! warning "Functions that do not accept `ax`"
    Multi-axes plotting functions (`dmr_boxplot`, `dmr_violin`, `dmr_heatmap`,
    `qc_dashboard`, `plot_numerical_by_annotation`, and nested `figure_grid`)
    create their own figure layouts and do not accept `ax`, so they cannot be
    passed as `(plot_fn, kwargs)` entries to `figure_grid()`.

## Examples

### Standard 2×2 publication figure

```python
import epykit as ep

md = ep.load("methyl_store/results/analysis")
ep.tl.dmc(md)
ep.tl.dmr(md)
ep.tl.annotate(md, gtf="reference/gencode.gtf")

fig, axes = ep.pl.figure_grid(
    panels={
        "A": (ep.pl.volcano, dict(md=md, alpha=0.05, min_abs_diff=0.1)),
        "B": (ep.pl.tss_metaplot, dict(md=md, gtf_path="reference/gencode.gtf")),
        "C": (ep.pl.plot_categorical, dict(md=md)),
        "D": (ep.pl.plot_coannotations, dict(md=md, annot_log=True)),
    },
    layout="A B / C D",
    figsize=(11, 8),
    theme="publication",
    save="figure1",
    md=md,
)
```

### Asymmetric mosaic layout (`"A A B / C C C"`)

Repeat letters in `layout` to span multiple columns or rows, and use
`width_ratios` / `height_ratios` to tune proportions:

```python
fig, axes = ep.pl.figure_grid(
    panels={
        "A": (ep.pl.volcano, dict(md=md)),
        "B": (ep.pl.pca, dict(md=md)),
        "C": (ep.pl.manhattan, dict(md=md)),
    },
    layout="A A B / C C C",
    figsize=(13, 8),
    height_ratios=[1.2, 1.0],
    theme="publication",
)

# Tweak individual axes before saving as a vector PDF
axes["A"].set_title("Differentially methylated CpGs")
fig.savefig("manuscript/figure1.pdf", bbox_inches="tight")
```

### Including a summary table panel (`("table", df)`)

Embed top DMRs or QC summaries directly beside plots using the `("table", df)`
entry form:

```python
top_dmrs = (
    md.uns["dmr"]
    .sort("combined_qvalue")
    .head(10)
    .select(["chrom", "start", "end", "n_cpgs", "meth_diff", "combined_qvalue"])
)

fig, axes = ep.pl.figure_grid(
    panels={
        "A": (ep.pl.volcano, dict(md=md)),
        "B": (ep.pl.sample_correlation, dict(md=md)),
        "C": ("table", top_dmrs),
    },
    layout="A B / C C",
    figsize=(12, 8),
    height_ratios=[1.2, 0.9],
    save="summary_with_table",
    md=md,
)
```

### Using a 2D sequence layout and bare callables

```python
fig, axes = ep.pl.figure_grid(
    panels={
        "A": lambda ax: ep.pl.coverage_histogram(md, bins=60, ax=ax),
        "B": (ep.pl.pca, dict(md=md)),
        "C": (ep.pl.karyogram, dict(md=md, value="meth_diff")),
    },
    layout=[
        ["A", "B"],
        ["C", "C"],
    ],
    figsize=(12, 8),
    theme=None,  # keep existing matplotlib rcParams
    save="qc_and_karyogram",
    md=md,
)
```
