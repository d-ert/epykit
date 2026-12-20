# Genomic Context Plots

Three functions for visualizing the genomic distribution of methylation changes:
feature-type counts, CpG island context proportions, and a genome-wide binned
chromosome karyogram.

```python
import epykit as ep

md = ep.load("methyl_store/results/analysis")
```

---

## Genomic Context Bar Chart

`ep.pl.genomic_context_bar()` displays a bar chart of `feature_type` counts
(e.g., promoter, 5' UTR, exon, intron, 3' UTR, TTS, intergenic) on the
annotated DMC or DMR table.

### DMC vs DMR (`level`)

- `level="dmc"` *(default)* counts the per-CpG annotated table on `md.dmc`
  (density-weighted across CpGs).
- `level="dmr"` counts the per-region table on `md.uns["dmr"]` (one count per
  DMR, independent of region length or CpG count).

For a richer level-aware API with bar/pie toggle, custom titles, and
multi-annotation support, see
[`ep.pl.plot_annotation_counts()`](annotation-plots.md#annotation-counts).

```python
ep.pl.genomic_context_bar(
    md,
    ax=None,
    figsize=(7, 4),
    save: str | None = None,
    *,
    level: str = "dmc",
) -> tuple[Figure, Axes]
```

### Prerequisite

Run `ep.tl.dmc(md)` (or `ep.tl.dmr(md)` for `level="dmr"`) and then
`ep.tl.annotate(md, gtf=...)` (or `refgene=...`) so the target table contains a
`feature_type` column.

### Parameters

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `md` | `MethylData` | *required* | Data with feature annotations from `ep.tl.annotate()` |
| `ax` | `Axes \| None` | `None` | Existing axes to draw on; creates a new figure if `None` |
| `figsize` | `tuple[float, float]` | `(7, 4)` | Figure size in inches when `ax` is `None` |
| `save` | `str \| None` | `None` | Filename stem (writes `figures/<save>.png` at 150 dpi and closes the figure) |
| `level` *(kw-only)* | `str` | `"dmc"` | `"dmc"` (per-CpG, `md.dmc`) or `"dmr"` (per-region, `md.uns["dmr"]`) |

### Returns

`(fig, ax)` — `tuple[matplotlib.figure.Figure, matplotlib.axes.Axes]`.

### Example

```python
ep.tl.dmc(md)
ep.tl.dmr(md)
ep.tl.annotate(md, gtf="reference/gencode.gtf")

# DMC-level (default) -> figures/genomic_context_dmc.png
fig, ax = ep.pl.genomic_context_bar(md, save="genomic_context_dmc")

# DMR-level -> figures/genomic_context_dmr.png
fig, ax = ep.pl.genomic_context_bar(md, level="dmr", save="genomic_context_dmr")
```

---

## CpG Island Pie Chart

`ep.pl.cpg_island_pie()` draws a pie chart of `cpg_context` proportions on the
annotated DMC (`level="dmc"`, default) or DMR (`level="dmr"`) table:

- **island** — within a CpG island
- **shore** — within 2 kb flanking a CpG island
- **shelf** — within 2–4 kb flanking a CpG island
- **open_sea** — more than 4 kb from any CpG island

```python
ep.pl.cpg_island_pie(
    md,
    ax=None,
    figsize=(5, 5),
    save: str | None = None,
    *,
    level: str = "dmc",
) -> tuple[Figure, Axes]
```

### Prerequisite

Run `ep.tl.annotate(md, cpg_islands=...)` after `ep.tl.dmc(md)` (and after
`ep.tl.dmr(md)` when using `level="dmr"`).

### Parameters

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `md` | `MethylData` | *required* | Data with CpG island annotations from `ep.tl.annotate(cpg_islands=...)` |
| `ax` | `Axes \| None` | `None` | Existing axes to draw on; creates a new figure if `None` |
| `figsize` | `tuple[float, float]` | `(5, 5)` | Figure size in inches when `ax` is `None` |
| `save` | `str \| None` | `None` | Filename stem (writes `figures/<save>.png` at 150 dpi and closes the figure) |
| `level` *(kw-only)* | `str` | `"dmc"` | `"dmc"` (per-CpG, `md.dmc`) or `"dmr"` (per-region, `md.uns["dmr"]`) |

### Returns

`(fig, ax)` — `tuple[matplotlib.figure.Figure, matplotlib.axes.Axes]`.

### Example

```python
ep.tl.annotate(
    md,
    gtf="reference/gencode.gtf",
    cpg_islands="reference/cpg_islands.bed",
)
fig, ax = ep.pl.cpg_island_pie(md, level="dmr", save="cpg_island_dmr")
```

---

## Karyogram

`ep.pl.karyogram()` draws a genome-wide chromosome-painter heatmap by binning a
numeric column of `md.dmc` into fixed-width `bin_size_bp` tiles (default `1 Mb`)
along each chromosome and coloring each tile by the mean value over CpGs in
that bin (empty tiles render as white). This makes megabase-scale patterns such
as whole-arm hypomethylation immediately visible.

**Prerequisite:** Requires `md.dmc` from a prior `ep.tl.dmc(md)` call (with
`chrom`, `pos`, and `value` columns). Passing `value="-log10_qvalue"`
automatically computes `-log10(qvalue)` if `qvalue` is present on `md.dmc`.

```python
ep.pl.karyogram(
    md,
    value: str = "meth_diff",
    *,
    bin_size_bp: int = 1_000_000,
    chromosomes: Sequence[str] | None = None,
    cmap: str = "RdBu_r",
    vmin: float | None = None,
    vmax: float | None = None,
    only_significant: bool = False,
    alpha: float = 0.05,
    ax=None,
    figsize=(10, 6),
    save: str | None = None,
) -> tuple[Figure, Axes]
```

### Parameters

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `md` | `MethylData` | *required* | Data object with DMC results on `md.dmc` |
| `value` | `str` | `"meth_diff"` | Column on `md.dmc` to average per bin (e.g., `"meth_diff"`, `"mean_beta_case"`, or auto-derived `"-log10_qvalue"`) |
| `bin_size_bp` *(kw-only)* | `int` | `1_000_000` | Tile size in base pairs along each chromosome (default 1 Mb) |
| `chromosomes` *(kw-only)* | `Sequence[str] \| None` | `None` | Subset and ordering of chromosomes on the y-axis; defaults to all chromosomes in `md.dmc` sorted naturally (`chr1`–`chr22`, `chrX`, `chrY`, `chrM`, others) |
| `cmap` *(kw-only)* | `str` | `"RdBu_r"` | Matplotlib colormap (`"RdBu_r"` for signed `meth_diff`; consider `"viridis"` or `"magma"` for unsigned metrics) |
| `vmin` *(kw-only)* | `float \| None` | `None` | Lower color-scale limit; defaults to symmetric around `0` for `meth_diff`/signed data, or 1st percentile otherwise |
| `vmax` *(kw-only)* | `float \| None` | `None` | Upper color-scale limit; defaults to symmetric around `0` for `meth_diff`/signed data, or 99th percentile otherwise |
| `only_significant` *(kw-only)* | `bool` | `False` | Filter `md.dmc` to `qvalue < alpha` before binning |
| `alpha` *(kw-only)* | `float` | `0.05` | `qvalue` cutoff used when `only_significant=True` |
| `ax` *(kw-only)* | `Axes \| None` | `None` | Existing axes to draw on; creates a new figure if `None` |
| `figsize` *(kw-only)* | `tuple[float, float]` | `(10, 6)` | Figure size in inches when `ax` is `None` |
| `save` *(kw-only)* | `str \| None` | `None` | Filename stem (writes `figures/<save>.png` at 150 dpi and closes the figure) |

### Returns

`(fig, ax)` — `tuple[matplotlib.figure.Figure, matplotlib.axes.Axes]`.

### Example: genomic context workflow

```python
import epykit as ep

md = ep.load("methyl_store/results/analysis")
ep.tl.dmc(md)
ep.tl.dmr(md)
ep.tl.annotate(
    md,
    gtf="reference/gencode.gtf",
    cpg_islands="reference/cpg_islands.bed",
)

# Feature and CpG-island summaries
ep.pl.genomic_context_bar(md, level="dmr", save="feature_bar_dmr")
ep.pl.cpg_island_pie(md, level="dmr", save="cpg_pie_dmr")

# Genome-wide 1 Mb mean methylation-difference karyogram
ep.pl.karyogram(md, value="meth_diff", bin_size_bp=1_000_000, save="karyogram_diff")

# Significance-density karyogram on autosomes only
autosomes = [f"chr{i}" for i in range(1, 23)]
ep.pl.karyogram(
    md,
    value="-log10_qvalue",
    chromosomes=autosomes,
    cmap="magma",
    only_significant=True,
    alpha=0.05,
    save="karyogram_sig",
)
```
