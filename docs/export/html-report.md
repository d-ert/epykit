# HTML Report

Generate a single-file, MultiQC-style interactive HTML dashboard from a `MethylData`
object. The report features a fixed sidebar table of contents (with per-section status
indicators and scroll-spy), sortable/searchable tables with CSV download, interactive
Plotly figures, light/dark theme toggle, and a copyable methods paragraph.

## Installation

```bash
pip install 'epykit[report]'
```

This installs `jinja2` and `plotly` as optional dependencies.

---

## Function Signature

Call either `ep.generate_report()` or the convenience wrapper `md.report(output, **kwargs)`:

```python
ep.generate_report(
    md: MethylData,
    output: str,
    *,
    title: str | None = None,
    gtf_path: str | None = None,
    alpha: float = 0.05,
    min_abs_diff: float = 0.1,
    dmc_top_n: int = 50,
    dmr_top_n: int = 50,
    metaplot_max_genes: int | None = 5000,
    pca_n_sites: int = 10_000,
    coverage_max_points: int = 200_000,
    dmc_max_points: int = 200_000,
    clear_cache: bool = False,
    self_contained: bool = True,
    qc_thresholds: dict | None = None,
) -> str
```

Returns the resolved absolute path of the written HTML file.

### Parameters

All options after `output` are **keyword-only**:

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `md` | `MethylData` | required | `MethylData` object to render. |
| `output` | `str` | required | Output `.html` path (parent directories created if needed). |
| `title` | `str \| None` | `None` | Report heading. Defaults to `"epykit report -- <assembly>"`. |
| `gtf_path` | `str \| None` | `None` | Path to a GTF file. When provided, renders the **07 TSS metaplot** section. |
| `alpha` | `float` | `0.05` | DMC significance threshold (`qvalue < alpha`, or `pvalue` if unadjusted) used for KPIs and volcano/MA/Manhattan highlighting. |
| `min_abs_diff` | `float` | `0.1` | Minimum `abs(meth_diff)` threshold for KPI counts and volcano/MA highlighting. |
| `dmc_top_n` | `int` | `50` | Number of top DMCs (sorted by significance) included in the interactive DMC table. |
| `dmr_top_n` | `int` | `50` | Number of top DMRs (sorted by significance) included in the interactive DMR table. |
| `metaplot_max_genes` | `int \| None` | `5000` | Maximum genes sampled for the TSS metaplot when `gtf_path` is provided (`None` = all genes). |
| `pca_n_sites` | `int` | `10_000` | Cap on CpG sites entering PCA computation. Lower values reduce RAM/runtime on huge stores. |
| `coverage_max_points` | `int` | `200_000` | Cap on points sampled for the coverage histogram. |
| `dmc_max_points` | `int` | `200_000` | Cap on points rendered in volcano, MA, and Manhattan scatter plots. **All significant CpGs are always kept**; only the non-significant background is subsampled. |
| `clear_cache` | `bool` | `False` | Drop cached report computations in `md.uns["_report_cache"]` before rendering (use after re-running upstream steps in the same session). |
| `self_contained` | `bool` | `True` | When `True`, embeds Plotly.js inline once (~3--4 MB file, works completely offline). When `False`, loads Plotly.js from CDN (smaller file, requires internet). |
| `qc_thresholds` | `dict \| None` | `None` | Override default QC `(pass, warn)` threshold tuples. Keys: `"bisulfite_conversion_rate"` `(0.99, 0.98)`, `"frac_ge_10x"` `(0.70, 0.50)`, `"mean_coverage"` `(10.0, 5.0)`, `"min_pairwise_corr"` `(0.85, 0.75)`. |

---

## Report Sections

The dashboard always includes the same 11 numbered sections (`00`--`10`) in the sidebar.
Sections whose upstream step has not been run yet are **not** silently dropped -- instead,
they display a short "not run yet" notice and a hollow sidebar status dot (`skip`), so you
can generate a partial report at any stage of an analysis without crashing.

| # | Section | Triggered By | Contents |
|---|---------|--------------|----------|
| `00` | **Summary** | Always populated | Auto-generated summary narrative, KPI cards (samples, retained sites, hyper/hypo DMCs, % significant, DMRs), and pipeline completeness checklist |
| `01` | **Samples** | Always populated | Sortable/searchable sample metadata table with group chips, source files, and QC summary columns (when `tl.qc` has run) |
| `02` | **Preprocessing** | Store history (`_store_history`) | Site-retention flow across stages (`raw` -> `filtered` -> ...) plus filter and region-aggregation parameters |
| `03` | **Quality control** | `ep.tl.qc()` (plus store data) | Per-sample pass/warn/fail QC table, coverage histogram, global methylation bar chart, and sample correlation heatmap (when `run_sample_correlation=True`) |
| `04` | **Diff. methylation (DMC)** | `ep.tl.dmc()` | Volcano plot, p-value histogram, MA plot, Manhattan plot, and top-`dmc_top_n` searchable DMC table |
| `05` | **Diff. regions (DMR)** | `ep.tl.dmr()` | DMR size distribution histogram and top-`dmr_top_n` searchable DMR table |
| `06` | **Annotation** | `ep.tl.annotate()` | Gene-feature and CpG-island pies at both DMC and DMR levels (whichever are annotated), plus a hyper/hypo-by-feature stacked bar chart |
| `07` | **TSS metaplot** | `gtf_path=...` argument | Mean methylation profile around transcription start sites across groups |
| `08` | **Sample similarity** | Store with `>= 2` samples | PCA scatter plot colored by group and scree plot of variance explained |
| `09` | **Methods & citations** | Always populated | Auto-generated methods paragraph (with one-click copy button) and key parameter summary table |
| `10` | **Provenance** | Always populated | epykit version, assembly/context, store path, preprocessing state trail, and expandable JSON provenance payload |

---

## Example

```python
import epykit as ep

md = ep.read_bismark(
    "samplesheet.csv",
    treatment_group="tumor",
    control_group="normal",
    assembly="hg38",
    store_dir="results/methyl_store",
)

# Preprocessing
ep.pp.filter_coverage(md, lo_count=10, hi_perc=99.9)
ep.pp.set_unite_type(md, type="union")

# QC & differential analysis
ep.tl.qc(md, run_sample_correlation=True)
ep.tl.dmc(md, min_samples_treatment=2, min_samples_control=2)
ep.tl.dmr(md, method="regional_gls")
ep.tl.annotate(md, gtf="gencode.v44.gtf.gz", cpg_islands="cpg_islands.bed")

# Save and render full report (including TSS metaplot)
md.save("results/full_analysis")
md.report(
    "results/methylation_report.html",
    title="Tumor vs Normal WGBS",
    gtf_path="gencode.v44.gtf.gz",
    alpha=0.05,
    min_abs_diff=0.1,
)
```

---

## From the CLI

The `epykit report` subcommand loads a directory previously saved with `md.save(...)`:

```bash
epykit report \
    --md results/full_analysis \
    --output results/methylation_report.html \
    --title "Tumor vs Normal WGBS" \
    --gtf gencode.v44.gtf.gz
```

See the [CLI Reference](../cli/index.md#report) for all `epykit report` flags.
