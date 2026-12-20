# nf-core/methylseq Integration

This guide covers analysing output from the
[nf-core/methylseq](https://nf-co.re/methylseq) pipeline with epykit: ingesting
Bismark deduplicated coverage files, running QC, DMC/DMR calling, and
annotation, and exporting reports and tables.

## 1. Expected Directory Layout

`ep.read_nfcore_methylseq()` expects an nf-core/methylseq run directory
containing a samplesheet CSV (default `samplesheet.csv`) and deduplicated
Bismark `.cov` / `.cov.gz` files under `results/bismark/deduplicated/`:

```
<run_dir>/
├── samplesheet.csv                    # at least columns: sample_id, group (+ optional covariates)
└── results/
    └── bismark/
        └── deduplicated/
            ├── tumor_1.deduplicated.bismark.cov.gz
            ├── tumor_2.deduplicated.bismark.cov.gz
            ├── normal_1.deduplicated.bismark.cov.gz
            └── ...
```

The samplesheet must contain at least `sample_id` and `group` columns. Any
additional columns (`age`, `sex`, `batch`, etc.) are carried onto `md.obs` for
covariate-adjusted analysis. Sample IDs are matched automatically against
standard Bismark filename suffixes (`.deduplicated.bismark.cov.gz`,
`.bismark.cov.gz`, `.deduplicated.cov.gz`, `.cov.gz`, and uncompressed `.cov`
equivalents).

## 2. Ingest Bismark Output

```python
import epykit as ep

md = ep.read_nfcore_methylseq(
    run_dir="/data/nfcore_methylseq",
    treatment_group="tumor",
    control_group="normal",
    assembly="hg38",
    store_dir="methylstore",
    samplesheet_name="samplesheet.csv",
    canonical_only=True,
)
```

Exact signature:

```python
ep.read_nfcore_methylseq(
    run_dir: str,
    treatment_group: str,
    control_group: str,
    assembly: str = "unknown",
    store_dir: str = "methyl_store",
    context: str = "CpG",
    samplesheet_name: str = "samplesheet.csv",
    reference_fasta: str | None = None,
    coordinate_base: str = "auto",
    canonical_only: bool = False,
    merge_strands: bool = True,
    n_jobs: int | None = None,
) -> MethylData
```

The returned `MethylData` object is identical to what `ep.read_bismark()`
produces (raw partitions are cached under `<store_dir>/.cache/raw/`) and works
with the entire epykit pipeline. Pass `reference_fasta="hg38.fa"` for exact
strand-aware CpG dyad merging when using two-strand Bismark output.

## 3. Standard Analysis Pipeline

```python
# Preprocessing
ep.pp.filter_coverage(md, lo_count=10, hi_perc=99.9)
ep.pp.set_unite_type(md, type="union")

# Per-sample QC (global methylation, coverage breadth, optional clinical checks)
ep.tl.qc(
    md,
    run_sex_check=True,
    run_contamination=True,
    run_sample_correlation=True,
)
print(md.obs.select(["sample_id", "group", "global_methylation", "mean_coverage", "inferred_sex"]))

# DMR calling: default regional_gls operates directly on md.store
ep.tl.dmr(md, canonical_only=True)

# Optional: per-CpG DMC calling (also needed if you use method="chain_merge")
ep.tl.dmc(md, test="lr", canonical_only=True)

# Annotation (gene features + CpG islands on both DMCs and DMRs)
ep.tl.annotate(
    md,
    gtf="gencode.v44.annotation.gtf.gz",
    cpg_islands="cpg_islands_hg38.bed",
)

# Visualisation
ep.pl.volcano(md)
ep.pl.manhattan(md)
ep.pl.pca(md)
ep.pl.dmr_boxplot(md, top_n=6)
```

See the [End-to-end Pipeline Walkthrough](end-to-end.md) for a detailed
explanation of each step.

## 4. Export Results and Save State

```python
# Self-contained interactive HTML dashboard
md.report("results/report.html")

# Tabular summaries (DMC significant, DMR, QC)
md.export_tables("results/tables")

# Genome browser tracks
md.dmcs_to_bed("results/dmcs.bed", alpha=0.05)
md.dmrs_to_bed("results/dmrs.bed")

# Persist MethylData state for later sessions
md.save("results/analysis")
```

## Complete Example

```python
import epykit as ep

# 1. Ingest from nf-core/methylseq run directory
md = ep.read_nfcore_methylseq(
    run_dir="/data/nfcore_methylseq",
    treatment_group="tumor",
    control_group="normal",
    assembly="hg38",
    store_dir="methylstore",
    canonical_only=True,
)

# 2. Preprocess & QC
ep.pp.filter_coverage(md, lo_count=10, hi_perc=99.9)
ep.pp.set_unite_type(md)
ep.tl.qc(md, run_sex_check=True, run_sample_correlation=True)

# 3. Call DMRs (regional_gls default) and DMCs
ep.tl.dmr(md, canonical_only=True)
ep.tl.dmc(md, test="lr", canonical_only=True)

# 4. Annotate
ep.tl.annotate(
    md,
    gtf="gencode.v44.annotation.gtf.gz",
    cpg_islands="cpg_islands_hg38.bed",
)

# 5. Export and save
md.report("results/report.html")
md.export_tables("results/tables")
md.save("results/analysis")
```
