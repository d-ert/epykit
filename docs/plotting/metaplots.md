# Metaplots

Two strand-aware metaplot functions for visualizing mean CpG methylation
profiles relative to transcription start sites (TSS) and scaled gene bodies.
Both stream directly from `md.store` and require a GTF/GFF3 annotation file
(plain or `.gz`), using epykit's cached streaming GTF parser.

```python
import epykit as ep

md = ep.load("methyl_store/results/analysis")
gtf_path = "reference/gencode.v44.annotation.gtf.gz"
```

---

## TSS Metaplot

`ep.pl.tss_metaplot()` pools CpGs within `±window_bp` of every gene TSS in
`gtf_path`, sign-flips minus-strand genes so 5'→3' always runs left→right, and
averages beta values into `n_bins` equal-width bins. When `group_by` matches a
column on `md.obs`, each sample is plotted as a faint line with a bold group
mean overlaid; pass `group_by=None` to plot per-sample lines only. The computed
bins are cached in `md.uns["_report_cache"]`.

```python
ep.pl.tss_metaplot(
    md,
    gtf_path: str,
    *,
    window_bp: int = 2000,
    n_bins: int = 100,
    group_by: str | None = "group",
    max_genes: int | None = None,
    ax=None,
    figsize=(7, 4),
    save: str | None = None,
) -> tuple[Figure, Axes]
```

### Parameters

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `md` | `MethylData` | *required* | Methylation data object with an on-disk `md.store` |
| `gtf_path` | `str` | *required* | Path to a GTF or GFF3 file (`.gz` supported) |
| `window_bp` *(kw-only)* | `int` | `2000` | Half-window width in base pairs (`±window_bp` around each TSS) |
| `n_bins` *(kw-only)* | `int` | `100` | Number of bins across the `[-window_bp, +window_bp]` window |
| `group_by` *(kw-only)* | `str \| None` | `"group"` | `md.obs` column for per-group mean lines; pass `None` for per-sample lines only |
| `max_genes` *(kw-only)* | `int \| None` | `None` | Optional cap on the number of genes from the GTF (useful for fast smoke tests); `None` uses all genes |
| `ax` *(kw-only)* | `Axes \| None` | `None` | Existing axes to draw on; creates a new figure if `None` |
| `figsize` *(kw-only)* | `tuple[float, float]` | `(7, 4)` | Figure size in inches when `ax` is `None` |
| `save` *(kw-only)* | `str \| None` | `None` | Filename stem (writes `figures/<save>.png` at 150 dpi and closes the figure) |

### Returns

`(fig, ax)` — `tuple[matplotlib.figure.Figure, matplotlib.axes.Axes]`.

### Examples

```python
# Default ±2 kb window, 100 bins -> figures/tss_metaplot.png
fig, ax = ep.pl.tss_metaplot(md, gtf_path, save="tss_metaplot")

# Wider ±5 kb window with 200 bins -> figures/tss_wide.png
fig, ax = ep.pl.tss_metaplot(
    md,
    gtf_path=gtf_path,
    window_bp=5000,
    n_bins=200,
    group_by="group",
    save="tss_wide",
)

# Per-sample lines without group aggregation
fig, ax = ep.pl.tss_metaplot(md, gtf_path, group_by=None, save="tss_per_sample")
```

---

## Gene Body Metaplot

`ep.pl.gene_body_metaplot()` computes strand-oriented mean beta across three
zones for every gene of length at least `min_gene_bp`:

1. **Upstream flank:** `-flank_bp` to `TSS` (`n_bins_flank` bins)
2. **Scaled gene body:** `TSS` to `TES`, length-normalized into `n_bins_body` bins
3. **Downstream flank:** `TES` to `+flank_bp` (`n_bins_flank` bins)

Dashed vertical markers indicate the TSS and TES boundaries.

```python
ep.pl.gene_body_metaplot(
    md,
    gtf_path: str,
    *,
    flank_bp: int = 2000,
    n_bins_flank: int = 30,
    n_bins_body: int = 40,
    min_gene_bp: int = 500,
    group_by: str | None = "group",
    max_genes: int | None = None,
    ax=None,
    figsize=(8, 4),
    save: str | None = None,
) -> tuple[Figure, Axes]
```

### Parameters

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `md` | `MethylData` | *required* | Methylation data object with an on-disk `md.store` |
| `gtf_path` | `str` | *required* | Path to a GTF or GFF3 file (`.gz` supported) |
| `flank_bp` *(kw-only)* | `int` | `2000` | Upstream (before TSS) and downstream (after TES) flank length in base pairs |
| `n_bins_flank` *(kw-only)* | `int` | `30` | Number of bins in each flank (upstream and downstream) |
| `n_bins_body` *(kw-only)* | `int` | `40` | Number of length-normalized bins across the gene body (`TSS` → `TES`) |
| `min_gene_bp` *(kw-only)* | `int` | `500` | Minimum gene length in bp; shorter genes are excluded |
| `group_by` *(kw-only)* | `str \| None` | `"group"` | `md.obs` column for per-group mean lines; pass `None` for per-sample lines only |
| `max_genes` *(kw-only)* | `int \| None` | `None` | Optional cap on the number of genes used; `None` uses all qualifying genes |
| `ax` *(kw-only)* | `Axes \| None` | `None` | Existing axes to draw on; creates a new figure if `None` |
| `figsize` *(kw-only)* | `tuple[float, float]` | `(8, 4)` | Figure size in inches when `ax` is `None` |
| `save` *(kw-only)* | `str \| None` | `None` | Filename stem (writes `figures/<save>.png` at 150 dpi and closes the figure) |

### Returns

`(fig, ax)` — `tuple[matplotlib.figure.Figure, matplotlib.axes.Axes]`.

### Example: combining both metaplots

```python
fig, axes = ep.pl.figure_grid(
    panels={
        "A": (ep.pl.tss_metaplot, dict(md=md, gtf_path=gtf_path, window_bp=2000)),
        "B": (ep.pl.gene_body_metaplot, dict(md=md, gtf_path=gtf_path, flank_bp=2000)),
    },
    layout="A B",
    figsize=(13, 4.5),
    save="metaplots_combined",
    md=md,
)
```

### Notes on GTF files

- Standard GENCODE or Ensembl GTF/GFF3 files (plain or `.gz`) are supported.
- Both functions share epykit's bounded LRU GTF cache, so calling
  `tss_metaplot` followed by `gene_body_metaplot` with the same `gtf_path`
  avoids re-parsing the file.
