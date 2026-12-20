# Quickstart

This page walks through a complete WGBS analysis, from raw Bismark coverage
files to annotated DMRs, plots, and an interactive HTML report.

## 1. Prepare a samplesheet

Create a CSV file (`samples.csv`) with at least three columns: `sample_id`,
`group`, and `path`. Each row points to one Bismark `.cov` or `.cov.gz` file.

```csv
sample_id,group,path
tumor_1,tumor,/data/bismark/tumor_1.cov.gz
tumor_2,tumor,/data/bismark/tumor_2.cov.gz
tumor_3,tumor,/data/bismark/tumor_3.cov.gz
normal_1,normal,/data/bismark/normal_1.cov.gz
normal_2,normal,/data/bismark/normal_2.cov.gz
normal_3,normal,/data/bismark/normal_3.cov.gz
```

See [Samplesheet Format](samplesheet.md) for covariates and multi-group designs.

## 2. Read input

```python
import epykit as ep

md = ep.read_bismark(
    "samples.csv",
    treatment_group="tumor",
    control_group="normal",
    assembly="hg38",
    store_dir="methyl_store",
    canonical_only=True,  # optional: drop unplaced/alt contigs at ingestion
)
```

This streams each `.cov.gz` file into a partitioned Parquet methylstore under
`methyl_store/.cache/raw/` (with bounded automatic multi-sample parallelism via
`n_jobs=None` and per-sample cache manifests) and returns a `MethylData` object
with `md.analysis_root = "methyl_store"`.

For other input formats, use `ep.read_methyldackel()`,
`ep.read_combined_strand_bed()`, or `ep.read_nfcore_methylseq()`. If your input
is unmerged two-strand Bismark data, pass `reference_fasta="hg38.fa"` for exact
strand-aware CpG dyad merging.

## 3. Preprocess

Filter out low-coverage and extreme-depth artifact sites:

```python
# Remove sites with coverage < 10 or above the 99.9th percentile (per sample)
ep.pp.filter_coverage(md, lo_count=10, hi_perc=99.9)
```

`filter_coverage()` writes a filtered Parquet store to
`methyl_store/.cache/filtered/` and updates `md.store`.

Optional preprocessing steps:

```python
# Record site-alignment policy ("union" or "intersect") for downstream DMC calls.
# State marker only -- does not rewrite md.store.
ep.pp.set_unite_type(md, type="intersect")

# Optional depth normalisation (useful mainly for tile-based DMR; skip for
# per-CpG tl.dmc() since count scaling/rounding alters raw binomial weights).
# ep.pp.normalize_coverage(md, method="median")
```

## 4. Quality control

```python
ep.tl.qc(md)
```

This populates `md.obs` with per-sample metrics (`global_methylation`,
`mean_coverage`, coverage breadth at `1x`/`5x`/`10x`, low-coverage flags) and
stores summary tables in `md.uns` (auto-emitting `methyl_store/results/qc.tsv`).

Optional additional QC checks:

```python
ep.tl.qc(
    md,
    run_sex_check=True,
    run_contamination=True,
    run_sample_correlation=True,
)
```

## 5. Differential methylation -- CpG level (DMC)

```python
ep.tl.dmc(md, test="auto")
```

`test="auto"` selects the quasi-binomial likelihood-ratio test (`lr`) when you
have 2+ replicates per group, or `fisher` when n = 1 (requires `allow_n1=True`).
If you set `set_unite_type(md, type="union")`, also pass
`min_samples_treatment=2, min_samples_control=2` to avoid testing sparsely
covered sites.

Results are stored in `md.varm["dmc_lr"]` (accessible via `md.dmc`) and
significant DMCs are auto-emitted to `methyl_store/results/dmc.significant.tsv`.

Available DMC tests: `lr` (default at n ≥ 2), `glm` (IRLS binomial GLM),
`welch_t` (Welch *t* on raw beta), `fisher` (pooled Fisher exact, n = 1
fallback).

For covariate-adjusted or multi-group contrasts:

```python
ep.tl.dmc(md, formula="~ group + age + sex", contrast="group")
```

## 6. Differential methylation -- region level (DMR)

```python
ep.tl.dmr(md)
```

The default method is `regional_gls` (`min_cpgs=3, n_perm=20`), which operates
directly on `md.store` via Kadane boundary-refined region discovery, CpG-level
analytical donor-REML GLS scoring, and balanced label-permutation FDR
calibration. No prior `tl.dmc()` run is required. Results are stored in
`md.uns["dmr"]` (and all pre-filter candidates in `md.uns["dmr_candidates"]`)
and auto-emitted to `methyl_store/results/dmr.tsv`.

Alternative DMR methods:

```python
# DSS-style chain-merge from precomputed DMCs (presets: strict, default, permissive)
ep.tl.dmr(md, method="chain_merge", preset="default")

# Fixed-width genomic tiles
ep.tl.dmr(md, method="tile", tile_size_bp=1000)

# Sliding windows combining per-CpG p-values with signed Stouffer's Z
ep.tl.dmr(md, method="sliding_window", window_bp=500, step_bp=250)
```

## 7. Annotate

```python
ep.tl.annotate(
    md,
    gtf="gencode.v44.annotation.gtf.gz",
    cpg_islands="cpg_islands_hg38.bed",
)
```

This adds HOMER-style gene-feature context (`promoter`, `5UTR`, `3UTR`, `TTS`,
`exon`, `intron`, `noncoding`, `intergenic` in `feature_type`) and CpG island
context (`island`, `shore`, `shelf`, `open_sea` in `cpg_context`) to both DMC
and DMR tables. Annotated DMC tables are stored as `md.varm["dmc_lr_annotated"]`
and auto-emitted to `methyl_store/results/dmc_annotated.tsv`.

## 8. Save and generate report

```python
md.save("results/my_analysis")
md.report("results/report.html")  # requires `pip install 'epykit[report]'`
```

Saving writes `obs.parquet`, per-`varm` Parquet tables (or zero-copy
hard-linked `DMCStore` directories), `uns_*.parquet` tables, and
`methyldata.json`.

## 9. Plotting

```python
import matplotlib.pyplot as plt

# Differential methylation plots
ep.pl.volcano(md)
ep.pl.ma_plot(md)
ep.pl.manhattan(md)

# Sample-level overview & QC
ep.pl.pca(md)
ep.pl.qc_dashboard(md)

plt.show()
```

All 24 plotting functions return `(fig, ax)` (or `(fig, axes)` for multi-panel
figures) and accept `save="stem"` to write `figures/<stem>.png` (150 dpi PNG,
relative to the current working directory). Additional plots include `tss_metaplot`,
`gene_body_metaplot`, `umap` (requires `umap-learn`), `karyogram`,
`genomic_context_bar`, `cpg_island_pie`, `dmr_boxplot`, `dmr_violin`,
`dmr_heatmap`, `dmr_overlap`, `sample_correlation`, `methylation_heatmap`,
`coverage_histogram`, `mbias_plot`, annotation charts, and `figure_grid`.

## 10. Load a saved analysis

```python
md = ep.load("results/my_analysis")
print(md)
```

All `obs`, `varm`, `uns`, and preprocessing state flags are restored cleanly.
To redirect transient staging directories (e.g. on an HPC scratch volume), call
`ep.set_tmp_dir("/scratch/epykit_tmp")` before running analyses.
