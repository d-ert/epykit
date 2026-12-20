# Aggregate Regions

`ep.pp.aggregate_regions()` collapses per-CpG methylation counts into region-level counts
over a user-supplied BED file. After aggregation, `md.store` points to the new region-level
Parquet store with a schema compatible with the rest of the pipeline, so `ep.tl.dmc(md)`
tests differential methylation at the region level without any API changes.

## Function Signature

```python
ep.pp.aggregate_regions(
    md: MethylData,
    regions_bed: str,
    *,
    region_id_col: str | None = None,
    output_store: str | None = None,
    min_cpgs_per_region: int = 1,
) -> None
```

`region_id_col`, `output_store`, and `min_cpgs_per_region` are **keyword-only**.

## Parameters

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `md` | `MethylData` | required | The `MethylData` object whose store will be aggregated. |
| `regions_bed` | `str` | required | Path to a 3-, 4-, 6-, or 12-column tab-separated BED file (0-based half-open `[start, end)`). Comment (`#`), `track`, and `browser` lines are skipped automatically. |
| `region_id_col` | `str \| None` | `None` | BED column name to use as `region_id` (e.g. `"name"`). Defaults to `"name"` (column 4) if present, otherwise `"{chrom}:{start}-{end}"`. |
| `output_store` | `str \| None` | `None` | Override the output store path. Defaults to `<analysis_root>/.cache/regions` when `md.analysis_root` is set, else `<md.store>_regions`. |
| `min_cpgs_per_region` | `int` | `1` | Minimum number of overlapping CpGs required per sample for a region to be emitted. |

## How It Works

1. **Parse BED** -- Reads `regions_bed` into `(chrom, start, end, region_id)` (0-based
   half-open coordinates).
2. **Range-join overlaps** -- For each sample and chromosome, performs a Polars inequality
   join (`pos >= start` and `pos < end`) so every CpG is assigned to **every** region it
   overlaps, handling nested and overlapping BED features (such as overlapping promoters
   and gene bodies) accurately.
3. **Sum counts & filter** -- Groups by `region_id`, sums `N_meth` and `N_unmeth`, computes
   `coverage = N_meth + N_unmeth` and `n_cpgs`, and drops region rows with
   `n_cpgs < min_cpgs_per_region`.
4. **Write region store** -- Writes Zstd-compressed `part-0.parquet` partitions under
   `sample=<id>/chrom=<c>/` with columns:

| Column | Type | Description |
|--------|------|-------------|
| `chrom` | `Utf8` | Chromosome name |
| `pos` | `Int32` | Region midpoint `(start + end) // 2` |
| `strand` | `Utf8` | `"*"` |
| `context` | `Utf8` | Inherited from `md.context` (default `"CpG"`) |
| `N_meth` | `Int32` | Sum of methylated reads across overlapping CpGs |
| `N_unmeth` | `Int32` | Sum of unmethylated reads across overlapping CpGs |
| `coverage` | `Int32` | Rebuilt as `N_meth + N_unmeth` |
| `sample` | `Utf8` | Sample identifier |
| `region_id` | `Utf8` | Region identifier (from `region_id_col`, column 4 `name`, or `chrom:start-end`) |
| `start` | `Int64` | Region 0-based start |
| `end` | `Int64` | Region 0-based exclusive end |
| `n_cpgs` | `Int32` | Number of overlapping CpGs in that sample |

5. **Update `MethylData`** -- Repoints `md.store` to the new region store, records
   `md.uns["regions"]` and `md.uns["n_sites_regions"]`, and appends `"regions"` to
   `md.uns["_store_history"]`.

!!! note "Zero-CpG regions and re-aggregation"
    - Regions with zero overlapping CpGs in a sample are not emitted for that sample. Use
      `ep.pp.set_unite_type(md, type="union")` (and `min_samples_treatment` /
      `min_samples_control` in `tl.dmc()`) if you want union semantics across samples.
    - Calling `aggregate_regions()` clears any stale output directory first, and raises a
      `ValueError` if `output_store` resolves to the current `md.store` (re-aggregate from
      the pre-region filtered store instead).

## Usage

### Promoter-level analysis

```python
import epykit as ep

md = ep.read_bismark(
    "samplesheet.csv",
    treatment_group="tumor",
    control_group="normal",
    assembly="hg38",
    store_dir="results/methyl_store",
)
ep.pp.filter_coverage(md, lo_count=10, hi_perc=99.9)
ep.pp.set_unite_type(md, type="union")

# Aggregate CpGs into promoter regions
ep.pp.aggregate_regions(
    md,
    regions_bed="/references/hg38_promoters.bed",
    min_cpgs_per_region=3,
)

# tl.dmc now tests each promoter region
ep.tl.dmc(md, min_samples_treatment=2, min_samples_control=2)
```

### Enhancers or CpG islands with custom output path

```python
ep.pp.aggregate_regions(
    md,
    regions_bed="/references/hg38_cpg_islands.bed",
    region_id_col="name",
    output_store="results/cgi_store",
    min_cpgs_per_region=5,
)
```

## BED File Format

Tab-separated, no header, 0-based half-open intervals. At least 3 columns (`chrom`, `start`,
`end`) are required; column 4 (`name`) is used automatically as `region_id` when present:

```
chr1    9873    16357   PROM_0001
chr1    28735   29810   PROM_0002
chr1    29320   30081   PROM_0003
```

## Choosing `min_cpgs_per_region`

| Value | Effect |
|-------|--------|
| `1` (default) | Keep every region overlapped by at least one CpG. |
| `3` | Moderate filter; drops sparse regions with only 1--2 CpGs. |
| `5--10` | Stricter filter suited to CpG islands or broad enhancers. |

## Running Both Per-CpG and Region-Level Analyses

Because `aggregate_regions()` repoints `md.store` to the region store, save a checkpoint
before aggregating if you want both per-CpG and region-level results:

```python
ep.pp.filter_coverage(md, lo_count=10, hi_perc=99.9)
ep.pp.set_unite_type(md, type="union")
md.save("results/filtered_checkpoint")

# Per-CpG analysis
ep.tl.dmc(md, min_samples_treatment=2, min_samples_control=2)
md.save("results/per_cpg_analysis")

# Region-level analysis starting from the filtered checkpoint
md_reg = ep.load("results/filtered_checkpoint")
ep.pp.aggregate_regions(
    md_reg,
    regions_bed="promoters.bed",
    min_cpgs_per_region=3,
)
ep.tl.dmc(md_reg, min_samples_treatment=2, min_samples_control=2)
md_reg.save("results/promoter_analysis")
```
