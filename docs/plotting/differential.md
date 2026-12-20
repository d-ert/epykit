# Differential Plots

Three plotting functions for visualizing differentially methylated cytosine
(DMC) results. All three read from `md.dmc` and require that `ep.tl.dmc(md)`
has been run beforehand.

```python
import epykit as ep

md = ep.load("methyl_store/results/analysis")
ep.tl.dmc(md)
```

For multi-group or covariate-adjusted designs, pass `formula` and `contrast` to
`ep.tl.dmc(md, formula="~ group + batch", contrast="group[T.tumor]")`.

---

## Volcano Plot

`ep.pl.volcano()` plots methylation difference (`meth_diff`, treatment minus
control) on the x-axis against `-log10(qvalue)` (falling back to `pvalue` if
`qvalue` is absent) on the y-axis. Dashed guide lines are drawn at
`-log10(alpha)` and `±min_abs_diff`, and the title reports the hyper- and
hypo-methylated DMC counts.

```python
ep.pl.volcano(
    md,
    *,
    alpha: float = 0.05,
    min_abs_diff: float = 0.1,
    ax=None,
    figsize=(6, 5),
    save: str | None = None,
) -> tuple[Figure, Axes]
```

### Parameters

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `md` | `MethylData` | *required* | Data object with DMC results on `md.dmc` |
| `alpha` *(kw-only)* | `float` | `0.05` | Significance threshold on `qvalue` (or `pvalue`) |
| `min_abs_diff` *(kw-only)* | `float` | `0.1` | Minimum `\|meth_diff\|` required to highlight a site |
| `ax` *(kw-only)* | `Axes \| None` | `None` | Existing axes to draw on; creates a new figure if `None` |
| `figsize` *(kw-only)* | `tuple[float, float]` | `(6, 5)` | Figure size in inches when `ax` is `None` |
| `save` *(kw-only)* | `str \| None` | `None` | Filename stem (writes `figures/<save>.png` at 150 dpi and closes the figure) |

### Returns

`(fig, ax)` — `tuple[matplotlib.figure.Figure, matplotlib.axes.Axes]`.

### Color scheme

Colors are read dynamically from `ep.pl.PALETTE`:

- **`PALETTE["hyper"]`** (default coral/red): `qvalue < alpha` and `meth_diff >= min_abs_diff`
- **`PALETTE["hypo"]`** (default blue): `qvalue < alpha` and `meth_diff <= -min_abs_diff`
- **`PALETTE["neutral"]`** (default grey): non-significant sites

### Example

```python
# Default thresholds -> figures/volcano.png
fig, ax = ep.pl.volcano(md, save="volcano")

# Stricter thresholds -> figures/volcano_strict.png
fig, ax = ep.pl.volcano(
    md,
    alpha=0.01,
    min_abs_diff=0.2,
    save="volcano_strict",
)
```

---

## MA Plot

`ep.pl.ma_plot()` plots the average methylation level across groups
(`(mean_beta_case + mean_beta_control) / 2`) on the x-axis against `meth_diff`
on the y-axis. Points are highlighted with the same significance and effect-size
criteria as `volcano()`, with horizontal lines at `0` and `±min_abs_diff`.

```python
ep.pl.ma_plot(
    md,
    *,
    alpha: float = 0.05,
    min_abs_diff: float = 0.1,
    ax=None,
    figsize=(7, 5),
    save: str | None = None,
) -> tuple[Figure, Axes]
```

### Parameters

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `md` | `MethylData` | *required* | Data object with DMC results on `md.dmc` |
| `alpha` *(kw-only)* | `float` | `0.05` | Significance threshold on `qvalue` (or `pvalue`) |
| `min_abs_diff` *(kw-only)* | `float` | `0.1` | Minimum `\|meth_diff\|` required to highlight a site |
| `ax` *(kw-only)* | `Axes \| None` | `None` | Existing axes to draw on; creates a new figure if `None` |
| `figsize` *(kw-only)* | `tuple[float, float]` | `(7, 5)` | Figure size in inches when `ax` is `None` |
| `save` *(kw-only)* | `str \| None` | `None` | Filename stem (writes `figures/<save>.png` at 150 dpi and closes the figure) |

### Returns

`(fig, ax)` — `tuple[matplotlib.figure.Figure, matplotlib.axes.Axes]`.

### Example

```python
fig, ax = ep.pl.ma_plot(md, alpha=0.01, min_abs_diff=0.15, figsize=(8, 5), save="ma_plot")
```

---

## Manhattan Plot

`ep.pl.manhattan()` arranges tested CpG sites along the genome across canonical
chromosomes (`chr1`–`chr22`, `chrX`, `chrY`, `chrM`) in alternating
`PALETTE["hypo"]` / `PALETTE["hyper"]` colors, plotting `-log10(qvalue)` (or
`-log10(pvalue)` if `qvalue` is absent) on the y-axis with a horizontal dashed
red threshold line at `-log10(alpha)`.

```python
ep.pl.manhattan(
    md,
    *,
    alpha: float = 0.05,
    ax=None,
    figsize=(14, 4),
    save: str | None = None,
) -> tuple[Figure, Axes]
```

### Parameters

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `md` | `MethylData` | *required* | Data object with DMC results on `md.dmc` (`chrom` and `pos` required) |
| `alpha` *(kw-only)* | `float` | `0.05` | Threshold for the horizontal significance line (`-log10(alpha)`) |
| `ax` *(kw-only)* | `Axes \| None` | `None` | Existing axes to draw on; creates a new figure if `None` |
| `figsize` *(kw-only)* | `tuple[float, float]` | `(14, 4)` | Figure size in inches when `ax` is `None` |
| `save` *(kw-only)* | `str \| None` | `None` | Filename stem (writes `figures/<save>.png` at 150 dpi and closes the figure) |

### Returns

`(fig, ax)` — `tuple[matplotlib.figure.Figure, matplotlib.axes.Axes]`.

### Example: composing differential plots

All three differential plots accept `ax`, so they compose directly with
[`ep.pl.figure_grid()`](figure-grid.md) or standard matplotlib subplots:

```python
fig, axes = ep.pl.figure_grid(
    panels={
        "A": (ep.pl.volcano, dict(md=md, alpha=0.05, min_abs_diff=0.1)),
        "B": (ep.pl.ma_plot, dict(md=md, alpha=0.05, min_abs_diff=0.1)),
        "C": (ep.pl.manhattan, dict(md=md, alpha=0.05)),
    },
    layout="A B / C C",
    figsize=(12, 8),
    save="differential_panel",
    md=md,
)
```
