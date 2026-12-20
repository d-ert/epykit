# Plotting Overview

`epykit` provides **24 plotting functions** through the `ep.pl` namespace, plus
three styling exports (`apply_theme`, `set_palette`, and `PALETTE` — 27 exports
in total). All plotting functions produce matplotlib figures suitable for
interactive exploration or publication manuscripts.

## Common Conventions

### Return values

Every plotting function returns a 2-tuple `(fig, ax)` or `(fig, axes)`:

- **Single-axes plots** return `(fig, ax)` (`tuple[Figure, Axes]`).
- **Multi-axes plots** return `(fig, axes)`, where `axes` is:
  - `list[Axes]` for `dmr_boxplot`, `dmr_violin`, and `qc_dashboard`
  - `dict[str, Axes]` for `dmr_heatmap` and `figure_grid`
  - 2D `numpy.ndarray` of `Axes` for `plot_numerical_by_annotation`
  - `Axes` (2 sets, or 3+ sets with `ax` supplied) or a 3-tuple `(ax_bar, ax_mat, ax_tot)` (3–6 sets with `ax=None`) for `dmr_overlap`

### Drawing onto an existing `ax`

Most single-axes functions accept `ax=None` so you can draw onto a pre-made
matplotlib `Axes` or compose panels with [`ep.pl.figure_grid()`](figure-grid.md).

Six multi-panel functions create their own figure layout and **do not accept `ax`**:

- [`ep.pl.dmr_boxplot()`](dmr-plots.md#dmr-boxplot)
- [`ep.pl.dmr_violin()`](dmr-plots.md#dmr-violin-plot)
- [`ep.pl.dmr_heatmap()`](dmr-plots.md#dmr-heatmap)
- [`ep.pl.qc_dashboard()`](qc-plots.md#qc-dashboard)
- [`ep.pl.plot_numerical_by_annotation()`](annotation-plots.md#numerical-by-annotation)
- [`ep.pl.figure_grid()`](figure-grid.md)

### Saving figures (`save`)

Every plotting function accepts `save: str | None = None`:

- `save` is a **filename stem** without an extension (for example,
  `save="volcano"`, **not** `save="volcano.png"`). Passing an extension produces
  a double suffix such as `figures/volcano.png.png`.
- When `save` is set, the figure is written to `figures/<save>.png` as a
  150 dpi PNG (`bbox_inches="tight"`), its path is recorded in
  `md.uns["figures"][f"{save}.png"]`, and matplotlib closes the figure
  (`plt.close(fig)`).
- For [`ep.pl.mbias_plot()`](qc-plots.md#m-bias-plot) and
  [`ep.pl.dmr_overlap()`](dmr-plots.md#dmr-overlap) (which do not take `md` as
  their first argument), `save` **only writes to disk when `md=md` is also
  passed**.
- For [`ep.pl.figure_grid()`](figure-grid.md), passing `md=md` saves through
  the same helper (150 dpi PNG, tracked in `md.uns["figures"]`); omitting `md`
  writes directly to `figures/<save>.png` at 300 dpi and closes the figure.

!!! tip "Custom paths, vector formats (PDF/SVG), or custom DPI"
    Omit `save` and save the returned `Figure` directly with matplotlib:

    ```python
    fig, ax = ep.pl.volcano(md)
    fig.savefig("manuscript/fig1_volcano.pdf", bbox_inches="tight")
    ```

### Quick example

```python
import matplotlib.pyplot as plt
import epykit as ep

md = ep.load("methyl_store/results/analysis")

# Create a new figure and save to figures/volcano.png (closes fig)
fig, ax = ep.pl.volcano(md, save="volcano")

# Draw onto an existing axes for custom composition
fig, ax = plt.subplots(figsize=(6, 5))
ep.pl.volcano(md, ax=ax)
fig.savefig("custom_volcano.pdf", bbox_inches="tight")
```

## Styling

Importing `epykit.pl` automatically applies the default `"paper"` theme. You can
switch themes or palettes at any time; all plots read `ep.pl.PALETTE`
dynamically at call time.

### Themes (`ep.pl.apply_theme`)

```python
ep.pl.apply_theme(context="paper")
```

| Context | DPI | Description |
|---------|-----|-------------|
| `"paper"` *(default)* | 150 | Clean sans-serif defaults without top/right spines; suited for notebooks |
| `"publication"` | 300 | Vector-friendly manuscript preset (`pdf.fonttype=42`, `ps.fonttype=42`, `svg.fonttype="none"`), bold titles, frameless legends |
| `"talk"` | 120 | Larger fonts (~14–15 pt) and thicker lines (`linewidth=2.0`) for slides |
| `"poster"` | 200 | Largest fonts (~18–20 pt) and thickest lines (`linewidth=2.5`) |

```python
ep.pl.apply_theme("publication")
```

### Color Palettes (`ep.pl.set_palette` and `ep.pl.PALETTE`)

`ep.pl.set_palette(name)` switches the active color dictionary in place. Three
named presets are built in:

| Preset | Description |
|--------|-------------|
| `"default"` | Standard epykit palette (coral/blue hyper/hypo, Okabe-Ito-derived feature colors) |
| `"publication"` | Higher-contrast print colors for `hyper`, `hypo`, `neutral`, `treatment`, `control` |
| `"colorblind"` | Vermilion (`#D55E00`) / blue (`#0072B2`) hyper/hypo and treatment/control contrast |

```python
ep.pl.set_palette("colorblind")
```

For per-session custom colors, mutate `ep.pl.PALETTE` directly:

```python
ep.pl.PALETTE.update(hyper="#440154", hypo="#fde725")
```

Default keys in `ep.pl.PALETTE`:

- **Differential / groups:** `"hyper"`, `"hypo"`, `"neutral"`, `"treatment"`, `"control"`
- **CpG island context:** `"island"`, `"shore"`, `"shelf"`, `"open_sea"`
- **Genomic features:** `"promoter"`, `"5utr"`, `"exon"`, `"intron"`, `"3utr"`, `"intergenic"`, `"enhancer"`, `"lncRNA"`, `"insulator"`

## Plot Catalog

All 24 plotting functions organized by category:

### QC (4 plots)

| Function | Description | Prerequisite | Accepts `ax` |
|----------|-------------|--------------|--------------|
| [`ep.pl.coverage_histogram(md)`](qc-plots.md#coverage-histogram) | Pooled histogram of CpG read coverage | Methylstore (`md.store`) | Yes |
| [`ep.pl.methylation_heatmap(md)`](qc-plots.md#methylation-heatmap) | Beta heatmap of top DMCs by `\|meth_diff\|` | `tl.dmc()` (and `seaborn`) | Yes |
| [`ep.pl.mbias_plot(mbias_data)`](qc-plots.md#m-bias-plot) | Per-read-position M-bias for one context | M-bias dict (DataFrames or file paths) | Yes |
| [`ep.pl.qc_dashboard(md)`](qc-plots.md#qc-dashboard) | 7-panel composite QC summary figure | `tl.qc()` (missing panels show placeholders) | No |

### Differential (3 plots)

| Function | Description | Prerequisite | Accepts `ax` |
|----------|-------------|--------------|--------------|
| [`ep.pl.volcano(md)`](differential.md#volcano-plot) | Volcano plot of DMCs (`meth_diff` vs `-log10(q/p)`) | `tl.dmc()` | Yes |
| [`ep.pl.ma_plot(md)`](differential.md#ma-plot) | MA plot of DMCs (mean beta vs `meth_diff`) | `tl.dmc()` | Yes |
| [`ep.pl.manhattan(md)`](differential.md#manhattan-plot) | Genome-wide Manhattan plot across canonical chromosomes | `tl.dmc()` | Yes |

### Clustering and Embedding (3 plots)

| Function | Description | Prerequisite | Accepts `ax` |
|----------|-------------|--------------|--------------|
| [`ep.pl.pca(md)`](clustering.md#pca) | 2D PCA of subsampled per-sample beta matrix | Methylstore (`>=2` samples) | Yes |
| [`ep.pl.umap(md)`](clustering.md#umap) | UMAP embedding of subsampled per-sample beta matrix | Methylstore + `pip install umap-learn` | Yes |
| [`ep.pl.sample_correlation(md)`](clustering.md#sample-correlation) | Sample-to-sample correlation heatmap | Uses `tl.qc(run_sample_correlation=True)` if cached, else computes inline | Yes |

### Metaplots (2 plots)

| Function | Description | Prerequisite | Accepts `ax` |
|----------|-------------|--------------|--------------|
| [`ep.pl.tss_metaplot(md, gtf_path)`](metaplots.md#tss-metaplot) | Strand-aware mean beta profile around TSS | Methylstore + GTF/GFF3 file | Yes |
| [`ep.pl.gene_body_metaplot(md, gtf_path)`](metaplots.md#gene-body-metaplot) | Strand-aware mean beta across flanked, scaled gene bodies | Methylstore + GTF/GFF3 file | Yes |

### Genomic Context (3 plots)

| Function | Description | Prerequisite | Accepts `ax` |
|----------|-------------|--------------|--------------|
| [`ep.pl.genomic_context_bar(md)`](genomic.md#genomic-context-bar-chart) | Bar chart of `feature_type` counts (`level="dmc"` or `"dmr"`) | `tl.annotate(md, gtf=...)` | Yes |
| [`ep.pl.cpg_island_pie(md)`](genomic.md#cpg-island-pie-chart) | Pie chart of `cpg_context` (`level="dmc"` or `"dmr"`) | `tl.annotate(md, cpg_islands=...)` | Yes |
| [`ep.pl.karyogram(md)`](genomic.md#karyogram) | Chromosome-painter binned heatmap of a DMC column | `tl.dmc()` | Yes |

### DMR (4 plots)

| Function | Description | Prerequisite | Accepts `ax` |
|----------|-------------|--------------|--------------|
| [`ep.pl.dmr_boxplot(md)`](dmr-plots.md#dmr-boxplot) | Per-DMR jittered strip plots of sample mean beta | `tl.dmr()` | No |
| [`ep.pl.dmr_violin(md)`](dmr-plots.md#dmr-violin-plot) | Faceted aggregate violins of per-DMR mean beta | `tl.dmr()` | No |
| [`ep.pl.dmr_heatmap(md)`](dmr-plots.md#dmr-heatmap) | Row-clustered per-DMR beta heatmap with gene labels | `tl.dmr()` (and `tl.annotate()` for gene labels) | No |
| [`ep.pl.dmr_overlap(sets)`](dmr-plots.md#dmr-overlap) | 2-set Venn or 3–6-set UpSet intersection plot | Dict of 2–6 Polars DataFrames | Yes |

### Annotation (4 plots)

| Function | Description | Prerequisite | Accepts `ax` |
|----------|-------------|--------------|--------------|
| [`ep.pl.plot_annotation_counts(md)`](annotation-plots.md#annotation-counts) | Level-aware bar or pie chart of annotation counts | `tl.dmr()` + `tl.annotate()` (for default `level="dmr"`) | Yes |
| [`ep.pl.plot_numerical_by_annotation(md)`](annotation-plots.md#numerical-by-annotation) | Faceted histograms of a numeric metric by annotation | `tl.dmr()` + `tl.annotate()` (for default `level="dmr"`) | No |
| [`ep.pl.plot_coannotations(md)`](annotation-plots.md#co-annotations) | Pairwise annotation co-occurrence heatmap | `tl.dmr()` + `tl.annotate(..., multi_annotation=True)` | Yes |
| [`ep.pl.plot_categorical(md)`](annotation-plots.md#categorical-annotations) | Stacked proportion/count bars of annotations by group | `tl.dmr()` + `tl.annotate()` (for default `level="dmr"`) | Yes |

### Multi-panel Composition (1 plot)

| Function | Description | Prerequisite | Accepts `ax` |
|----------|-------------|--------------|--------------|
| [`ep.pl.figure_grid(panels)`](figure-grid.md) | Mosaic-based multi-panel figure composer with A/B/C labels | -- | No |

## Interactive HTML Reports

The `md.report()` method (wrapping `ep.generate_report()`) renders a
self-contained HTML report with interactive Plotly versions of many of the
plots above.

```python
md.report("methylation_report.html")
```
