# Core Concepts

## MethylData

`MethylData` is the central dataclass that holds everything about an analysis
session. It is the single object passed to every `ep.pp.*`, `ep.tl.*`, and
`ep.pl.*` function.

```python
@dataclass
class MethylData:
    obs: pl.DataFrame                         # sample metadata (one row per sample)
    store: str                                # path to the active partitioned Parquet methylstore
    assembly: str = "unknown"                 # genome assembly, e.g. "hg38"
    context: str = "CpG"                      # methylation context, e.g. "CpG"
    varm: dict[str, pl.DataFrame]             # per-site result tables (DMC, annotated DMC)
    uns: dict[str, Any]                       # unstructured results (DMR, QC, config, manifests)
    analysis_root: str | None = None          # root directory for .cache/ and results/
```

### Key slots

| Slot | Contents |
|------|----------|
| `obs` | One row per sample. Columns from `ep.read_*` include `sample_id`, `group`, `path`, plus `treatment` (`0`/`1`) when binary `treatment_group`/`control_group` mode is used (omitted in multi-group `groups=[...]` mode unless `treatment_group` is also given), plus any user covariates and QC metrics added by `ep.tl.qc()`. |
| `store` | Filesystem path to the active methylstore. Initially `<store_dir>/.cache/raw`; updated by `filter_coverage()`, `normalize_coverage()`, and `aggregate_regions()`. |
| `varm` | Dictionary of per-site Polars DataFrames. DMC results land here as `"dmc_lr"`, `"dmc_glm"`, `"dmc_glm_contrast"`, etc., and annotated variants as `"dmc_<test>_annotated"`. |
| `uns` | Dictionary of unstructured results: DMR tables (`"dmr"`, `"dmr_candidates"`, `"dmr_params"`), QC summaries, preprocessing markers, and provenance metadata. |
| `analysis_root` | Top-level analysis directory (set from `store_dir` by `ep.read_*`). Used to locate `.cache/`, auto-emitted `results/*.tsv` tables, and `figures/*.png` plots. |

### Useful properties and methods

```python
md.dmc                  # most-recently-written DMC table (annotated if available; pl.DataFrame | None)
md.dmc_store            # backing DMCStore handle (if available)
md.significant_dmcs     # md.dmc filtered to qvalue < 0.05 (property)
md.get_dmc(test=None, annotated=True)  # fetch a specific DMC table
md.treatment_ids        # list of sample_id values where treatment == 1
md.control_ids          # list of sample_id values where treatment == 0
md.n_samples            # number of samples
md.state                # ordered list of steps applied, e.g. ["filtered", "united"]
md.completed_stages     # resumable stages recorded in .epykit_manifest.json
md.resume_from("dmc_lr")  # re-hydrate a completed resumable stage
md.region_beta("chr17", 43_044_295, 43_170_245)  # per-sample mean beta in a region
```

### Save and load

```python
md.save("results/my_analysis")        # persist to disk
md = ep.load("results/my_analysis")   # restore from disk
```

Saving writes `obs.parquet`, per-`varm` Parquet files (or hard-linked
per-chromosome `varm_<name>/` directories for `DMCStore`-backed tables),
`uns_<key>.parquet` for DataFrame entries in `uns`, and `methyldata.json`.

### Exports

`MethylData` provides convenience methods for tabular, genome-browser, and HTML exports:

```python
md.export_tables("results/tables")          # TSV/CSV tables for DMC, DMR, QC
md.report("report.html")                    # interactive HTML report ([report] extra)
md.to_bedgraph("sample_1", "out.bedgraph")  # single-sample BedGraph track
md.to_bigwig("sample_1", "out.bw")          # single-sample BigWig track ([export] extra)
md.dmcs_to_bed("dmcs.bed")                  # significant DMCs as BED6
md.dmrs_to_bed("dmrs.bed")                  # DMRs as BED6
```

---

## Methylstore

`ep.read_*` converts input coverage files into a Hive-partitioned Parquet store
under `<store_dir>/.cache/raw/`:

```
methyl_store/
  .cache/
    raw/
      sample=tumor_1/
        .epykit_raw_manifest.json
        chrom=chr1/
          part-0.parquet
        chrom=chr2/
          part-0.parquet
        ...
      sample=tumor_2/
        ...
```

Each `part-0.parquet` file stores per-CpG rows with an 8-column schema:

| Column | Polars dtype | Description |
|--------|--------------|-------------|
| `chrom` | `Utf8` | Chromosome name |
| `pos` | `Int32` | 0-based cytosine coordinate (sorted ascending) |
| `strand` | `Utf8` | `"+"`, `"-"`, or `"*"` (default without `reference_fasta`) |
| `context` | `Utf8` | Context label (`"CpG"`, `"CHG"`, or `"CHH"`) |
| `N_meth` | `Int32` | Methylated read count |
| `N_unmeth` | `Int32` | Unmethylated read count |
| `coverage` | `Int32` | Total read count (`N_meth + N_unmeth`) |
| `sample` | `Utf8` | Sample identifier |

### Design principles

- **Streaming chromosome-by-chromosome I/O.** Ingestion, filtering, QC, DMC, and
  DMR engines process data one chromosome at a time so peak RAM stays small even
  on whole-genome human WGBS cohorts.
- **Predicate pushdown.** Polars lazy scans read Parquet row-group `min(pos)` /
  `max(pos)` statistics and prune non-overlapping row groups without a separate
  tabix index.
- **Partition pruning.** Selecting a sample and chromosome is O(1) via direct
  path construction (`sample=X/chrom=Y/part-0.parquet`).

---

## Scanpy-style API

epykit organises its public functions into four namespaces:

### `ep.pp.*` -- Preprocessing

Functions that transform the methylstore or record alignment state on `md` in place:

| Function | Description |
|----------|-------------|
| `ep.pp.filter_coverage(md)` | Per-sample filtering by minimum coverage, upper coverage percentile, and optional BED blacklist. |
| `ep.pp.normalize_coverage(md)` | Optional per-sample median/mean coverage scaling (mainly for `tile` DMR; generally skip before per-CpG `tl.dmc()`). |
| `ep.pp.set_unite_type(md)` | State marker recording `"union"` or `"intersect"` alignment for downstream DMC/DMR calls (was `pp.unite()`, now a deprecated alias). |
| `ep.pp.smooth(md)` | Per-sample methylation smoothing (`"gaussian"` or `"bsmooth"` local polynomial regression). |
| `ep.pp.aggregate_regions(md, regions_bed)` | Aggregate per-CpG counts within user-supplied BED regions into a region-level store compatible with `ep.tl.dmc()`. |

### `ep.tl.*` -- Tools / Analysis

Functions that run statistical analyses and deposit results in `md.varm` or `md.uns`:

| Function | Description |
|----------|-------------|
| `ep.tl.qc(md)` | Per-sample QC metrics (coverage, global methylation, conversion rate) plus optional sex, intermediate-beta, and correlation checks. |
| `ep.tl.dmc(md)` | Per-CpG differential methylation calling (`lr`, `glm`, `welch_t`, `fisher`; `auto` selects `lr` at n ≥ 2); supports covariates via patsy formulas. |
| `ep.tl.dmr(md)` | Region-level DMR calling across 4 methods: `regional_gls` (default), `chain_merge`, `tile`, and `sliding_window`. |
| `ep.tl.diagnose_dmr_calling(md)` | Diagnostic summary when DMR calling yields fewer regions than expected. |
| `ep.tl.annotate(md)` | HOMER-style gene-feature and CpG-island annotation of DMC and DMR results. |

### `ep.pl.*` -- Plotting

24 static matplotlib/seaborn plotting functions (plus `apply_theme`,
`set_palette`, and `PALETTE`). Every plotting function returns `(fig, ax)` (or
`(fig, axes)` for multi-panel layouts).

| Category | Functions |
|----------|-----------|
| Differential | `volcano`, `ma_plot`, `manhattan` |
| DMR | `dmr_boxplot`, `dmr_violin`, `dmr_heatmap`, `dmr_overlap` |
| Clustering & similarity | `pca`, `umap` (requires `umap-learn`), `sample_correlation` |
| Genomic & metaplots | `genomic_context_bar`, `cpg_island_pie`, `karyogram`, `tss_metaplot`, `gene_body_metaplot` |
| QC | `coverage_histogram`, `methylation_heatmap`, `mbias_plot`, `qc_dashboard` |
| Annotation | `plot_annotation_counts`, `plot_numerical_by_annotation`, `plot_coannotations`, `plot_categorical` |
| Composition | `figure_grid` |

### `ep.query.*` -- Random-access queries

Fetch methylation data at specific genomic loci directly from the Parquet store:

| Function | Description |
|----------|-------------|
| `ep.query.query_region(store, chrom, start, end)` | Fetch all CpG rows within a half-open `[start, end)` interval |
| `ep.query.query_regions(store, regions)` | Batch query across a Polars DataFrame of intervals |
| `ep.query.query_sites(store, sites)` | Fetch data at exact `(chrom, pos)` coordinates |

```python
df = ep.query.query_region(md.store, "chr17", 43_044_295, 43_170_245)
```

---

## DMCStore

`DMCStore` is a persistent, per-chromosome DMC result container. When
`ep.tl.dmc()` runs, it writes one `chrom=<name>.parquet` file per chromosome
under `<analysis_root>/.cache/dmc/<bucket>/` and wraps them in a `DMCStore`.

- **Per-chromosome persistence** -- results stay partitioned on disk with a
  `.epykit_dmc_manifest.json` fingerprint so unchanged reruns are reused.
- **Optional deferred materialisation** -- pass `materialize=False` to
  `ep.tl.dmc()` to avoid loading the full genome-wide DMC table into `md.varm`
  until needed (access via `md.dmc_store.iter_chroms()`).
- **Zero-copy save** -- `md.save()` hard-links the per-chromosome Parquet files
  into `varm_<name>/` rather than re-encoding a multi-gigabyte DataFrame.

---

## Caching

epykit caches intermediate stages under `<analysis_root>/.cache/`:

| Cache path | Contents |
|------------|----------|
| `.cache/raw/` | Ingested per-sample Parquet partitions + `.epykit_raw_manifest.json` |
| `.cache/filtered/` | Coverage-filtered methylstore + `.epykit_filter_manifest.json` |
| `.cache/normalized/` | Coverage-normalised methylstore + `.epykit_normalize_manifest.json` |
| `.cache/smoothed/` | Per-sample smoothed methylation tables |
| `.cache/regions/` | Region-aggregated methylstore (from `pp.aggregate_regions`) |
| `.cache/dmc/` | Per-chromosome `DMCStore` directories |
| `.cache/regional_gls/` | Cached `regional_gls` per-chromosome summaries and results |

Passing `resumable=True` to `ep.tl.dmc()` additionally records completed stages
in `<analysis_root>/.epykit_manifest.json`, enabling `md.completed_stages` and
`md.resume_from(stage)`.
