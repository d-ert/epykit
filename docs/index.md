# epykit

**Parquet-backed WGBS methylation analysis pipeline.**

epykit is a Python-native whole-genome bisulfite sequencing (WGBS) analysis toolkit
that takes you from Bismark, MethylDackel, or combined-strand BED coverage files
to annotated differentially methylated regions and shareable HTML reports in a
single, scriptable pipeline. It is built on a streaming, chromosome-partitioned
Parquet methylstore designed to keep peak memory low on whole-genome data.

## Highlights

- **Fast streaming Parquet ingestion** -- chromosome-by-chromosome streaming conversion with Numba-accelerated dyad merging, bounded auto-parallel multi-sample ingestion (`n_jobs`), and per-sample cache manifests.
- **Partitioned Parquet methylstore** -- Hive-partitioned by `sample=*/chrom=*`, enabling O(1) partition pruning, row-group predicate pushdown (`ep.query.*`), and chromosome-streaming analysis.
- **4 DMC backends** -- `lr` (quasi-binomial likelihood-ratio, default at n ≥ 2), `glm` (IRLS binomial GLM with covariates), `welch_t` (Welch *t* on raw beta), and `fisher` (pooled Fisher exact, n = 1 fallback). `test="auto"` resolves to `lr` at n ≥ 2 and `fisher` at n = 1 (with `allow_n1=True`). Multi-group and continuous-covariate contrasts via patsy formulas.
- **4 DMR methods** -- `regional_gls` (default, runs directly on the count store with analytical donor-REML GLS and balanced permutation FDR), `chain_merge` (with `strict`/`default`/`permissive` presets), `tile`, and `sliding_window`.
- **24 plotting functions** -- volcano, MA, Manhattan, PCA, UMAP, QC dashboard, karyogram, TSS/gene-body metaplots, DMR strip/violin/heatmap/overlap plots, annotation charts, and a declarative `figure_grid` composer.
- **QC & power** -- bisulfite conversion rate, coverage uniformity, sex check, intermediate-beta check, sample correlation, and non-central *t* power analysis.
- **Export & reporting** -- tab-separated / CSV tables (auto-emitted by default), BedGraph, BigWig, BED6 tracks for IGV/UCSC, and self-contained interactive HTML reports.
- **Scanpy-style API** -- `ep.pp.*` (preprocessing), `ep.tl.*` (analysis tools), `ep.pl.*` (plotting), `ep.query.*` (random-access queries), plus the `epykit` CLI.

## Documentation

| Section | Description |
|---------|-------------|
| [Installation](getting-started/installation.md) | Install epykit and optional extras |
| [Quickstart](getting-started/quickstart.md) | End-to-end pipeline walkthrough |
| [Core Concepts](getting-started/concepts.md) | MethylData, methylstore, API namespaces, caching |
| [Samplesheet Format](getting-started/samplesheet.md) | How to prepare your input CSV |

## Minimal example

```python
import epykit as ep

md = ep.read_bismark(
    "samples.csv",
    treatment_group="tumor",
    control_group="normal",
    assembly="hg38",
    store_dir="my_store",
)
ep.pp.filter_coverage(md, lo_count=10)
ep.tl.qc(md)
ep.tl.dmc(md)                               # default test="auto" -> "lr" at n >= 2
ep.tl.dmr(md)                               # default method="regional_gls"
ep.tl.annotate(md, gtf="gencode.v44.gtf.gz")
md.save("results/my_analysis")
md.report("results/report.html")
```
