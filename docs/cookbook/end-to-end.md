# End-to-end Pipeline Walkthrough

This tutorial walks through a complete WGBS analysis from samplesheet
preparation to exported results. Each step builds on the previous one. By the
end you will have annotated DMCs and DMRs, publication-ready plots, genome
browser tracks, and a self-contained HTML report.

## 1. Prepare the Samplesheet

Create a CSV with at least `sample_id`, `group`, and `path`. Any extra columns
(`age`, `sex`, `batch`) are carried onto `md.obs` and are available for
covariate-adjusted modelling.

```csv
sample_id,group,path,age,sex,batch
tumor_1,tumor,/data/bismark/tumor_1.cov.gz,55,M,batch1
tumor_2,tumor,/data/bismark/tumor_2.cov.gz,62,F,batch1
tumor_3,tumor,/data/bismark/tumor_3.cov.gz,48,M,batch2
normal_1,normal,/data/bismark/normal_1.cov.gz,57,F,batch1
normal_2,normal,/data/bismark/normal_2.cov.gz,71,M,batch2
normal_3,normal,/data/bismark/normal_3.cov.gz,44,F,batch2
```

See [Samplesheet Format](../getting-started/samplesheet.md) for the full
specification.

## 2. Ingest

```python
import epykit as ep

md = ep.read_bismark(
    "samples.csv",
    treatment_group="tumor",
    control_group="normal",
    assembly="hg38",
    store_dir="methylstore",
)
```

This converts each Bismark coverage file into partitioned Parquet files under
`methylstore/.cache/raw/` and returns a `MethylData` object. For MethylDackel
or 12-column combined-strand BED output, use `ep.read_methyldackel()` or
`ep.read_combined_strand_bed()` with the same interface.

## 3. Preprocessing

Filter low- and extreme-coverage sites and record the site-alignment strategy:

```python
# Remove low- and extreme-coverage sites -> writes methylstore/.cache/filtered/
ep.pp.filter_coverage(md, lo_count=10, hi_perc=99.9)

# Optional: equalise per-sample depth -> writes methylstore/.cache/normalized/
# (mainly useful before tile-based DMR calling when depth is strongly imbalanced)
# ep.pp.normalize_coverage(md)

# Record lazy site-alignment strategy for downstream DMC calling
ep.pp.set_unite_type(md, type="union")
```

Each store-transforming preprocessing step writes a new stage under
`<analysis_root>/.cache/<stage>/` (`raw/`, `filtered/`, `normalized/`) and
updates `md.store` to point to the active stage, leaving `.cache/raw/`
immutable. `ep.pp.set_unite_type()` writes a lightweight state marker in
`md.uns["unite"]` without copying data.

## 4. Quality Control

```python
ep.tl.qc(md)
```

This populates `md.obs` with per-sample QC metrics (`global_methylation`,
`mean_coverage`, `frac_ge_1x`, `frac_ge_5x`, `frac_ge_10x`,
`low_coverage_flag`) and stores detailed tables in
`md.uns["qc_global_methylation"]` and `md.uns["qc_coverage_uniformity"]`.

Enable opt-in clinical checks as needed:

```python
ep.tl.qc(
    md,
    run_sex_check=True,
    run_contamination=True,
    run_sample_correlation=True,
)
```

Review the summary columns:

```python
print(
    md.obs.select(
        ["sample_id", "global_methylation", "mean_coverage", "inferred_sex", "contamination_score"]
    )
)
```

For power/sample-size planning, use the standalone `ep.power_calc()` helper
(see [Quality Control](../analysis/qc.md#power-calculator)).

## 5. DMC Calling

Run per-CpG differential methylation calling using the default `lr` test
(pass `resumable=True` to record checkpoints in `.epykit_manifest.json` so
`md.completed_stages` tracks completed stages):

```python
ep.tl.dmc(md, test="lr", resumable=True)
```

```python
dmc = md.dmc  # shorthand for md.varm["dmc_lr"]
sig = dmc.filter(dmc["qvalue"] < 0.05)
print(f"Tested {len(dmc):,} CpGs, {len(sig):,} significant at q < 0.05")
```

## 6. DMR Calling with `regional_gls` (Default) or `chain_merge`

Call differentially methylated regions directly from `md.store` using the
default `regional_gls` backend (`min_cpgs=3, n_perm=20`):

```python
ep.tl.dmr(md)
```

```python
dmrs = md.uns["dmr"]
candidates = md.uns["dmr_candidates"]
print(f"Found {len(dmrs):,} DMRs ({len(candidates):,} pre-filter candidates)")
print(dmrs.head())
```

Alternatively, to aggregate precomputed DMCs using DSS-style chain-merging,
pass `method="chain_merge"` with `preset="default"`, `"strict"`, or
`"permissive"`. See [DMR Calling](../analysis/dmr.md) for tuning guidance.

## 7. Annotation

Add gene-feature and CpG-island context to both the DMC and DMR results:

```python
ep.tl.annotate(
    md,
    gtf="gencode.v44.annotation.gtf.gz",
    cpg_islands="cpg_islands_hg38.bed",
)
```

This adds `gene_id`, `gene_name`, `feature_type` (all 8 HOMER categories:
`promoter`, `5UTR`, `3UTR`, `TTS`, `exon`, `intron`, `noncoding`,
`intergenic`), `distance_to_tss`, multi-annotation columns, and `cpg_context`
(`island`, `shore`, `shelf`, `open_sea`) to both `md.varm["dmc_lr_annotated"]`
and `md.uns["dmr"]`.

```python
# Check annotation distribution
annotated_dmc = md.varm["dmc_lr_annotated"]
print(annotated_dmc["feature_type"].value_counts())
```

## 8. Visualization

```python
import matplotlib.pyplot as plt

# Volcano plot
ep.pl.volcano(md)

# Manhattan plot
ep.pl.manhattan(md)

# PCA of sample-level methylation
ep.pl.pca(md)

# DMR boxplots for the top 6 DMRs
ep.pl.dmr_boxplot(md, top_n=6)

# QC dashboard
ep.pl.qc_dashboard(md)

plt.show()
```

Additional plots available: `ma_plot`, `umap`, `karyogram`, `tss_metaplot`,
`gene_body_metaplot`, `dmr_violin`, `dmr_heatmap`, `dmr_overlap`,
`genomic_context_bar`, `cpg_island_pie`, `sample_correlation`,
`coverage_histogram`, `mbias_plot`, `methylation_heatmap`, and `figure_grid`
for multi-panel layouts. See [Plotting](../plotting/index.md).

## 9. Export

### HTML Report

```python
md.report("results/report.html")
```

Generates a self-contained interactive MultiQC-style HTML report with summary
statistics, QC checks, plots, methods text, and downloadable tables.

### Tabular Exports (TSV / CSV)

```python
md.export_tables("results/tables")              # significant DMC + DMR + QC (.tsv)
md.export_tables("results/tables", full=True)   # also include full DMC table
```

### Genome Browser Tracks (BED, BedGraph, BigWig)

```python
# BED tracks of significant DMCs and DMRs
md.dmcs_to_bed("results/dmcs.bed", alpha=0.05)
md.dmrs_to_bed("results/dmrs.bed")

# Per-sample BigWig tracks (requires `pip install 'epykit[export]'`;
# on Windows use ep.export.to_bedgraph instead)
for sample in md.obs["sample_id"].to_list():
    ep.export.to_bigwig(md, sample=sample, output=f"results/bigwig/{sample}.bw")
```

## 10. Save, Load, and Continue

Save the full analysis state:

```python
md.save("results/my_analysis")
```

This writes `obs.parquet`, per-`varm` Parquet files (or hardlinked `DMCStore`
partitions), serialized `uns` tables, and `methyldata.json`.

Load it back in a new session:

```python
md = ep.load("results/my_analysis")

# Everything is restored -- continue from where you left off
print(md.state)
print(md.completed_stages)  # populated when stages ran with resumable=True
print(f"DMC results: {len(md.dmc):,} sites")
print(f"DMR results: {len(md.uns['dmr']):,} regions")
```

You can re-run any downstream step (e.g. with different DMR parameters) without
repeating preprocessing:

```python
# Try stricter chain-merge DMR calling on the same DMC results
ep.tl.dmr(md, method="chain_merge", preset="strict")
```
