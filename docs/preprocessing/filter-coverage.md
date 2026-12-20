# Filter Coverage

`ep.pp.filter_coverage()` filters each sample independently to remove CpG sites with too
few reads (noisy methylation estimates), extreme coverage outliers (PCR amplification or
repeat-mapping artifacts), and optional blacklisted genomic intervals.

## Function Signature

```python
ep.pp.filter_coverage(
    md: MethylData,
    lo_count: int = 10,
    hi_perc: float = 99.9,
    blacklist_bed: str | None = None,
    output_store: str | None = None,
) -> None
```

## Parameters

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `md` | `MethylData` | required | The `MethylData` object to filter in place. |
| `lo_count` | `int` | `10` | Minimum total read coverage (`coverage >= lo_count`) required for a site within each sample. |
| `hi_perc` | `float` | `99.9` | Upper coverage cap per sample. Values `> 1` are treated as percentiles (e.g. `99.9` -> quantile `0.999`); values in `(0, 1]` are used directly as quantiles. |
| `blacklist_bed` | `str \| None` | `None` | Path to a 3+ column BED file of regions to exclude (e.g. ENCODE blacklist). Overlaps are computed via `bioframe`. |
| `output_store` | `str \| None` | `None` | Override the output directory path. Defaults to `<analysis_root>/.cache/filtered` when `md.analysis_root` is set, else `<md.store>_filtered`. |

## How It Works

Each sample in `md.store` is filtered **independently**:

1. **Per-sample cache check** -- If `<output_store>/sample=<id>/.epykit_filter_manifest.json`
   matches the upstream sample signature and filter parameters (`lo_count`,
   `max_coverage_quantile`, `blacklist_bed` signature), that sample is reused as cached.
2. **Pass 1 (coverage-only scan)** -- Reads only the `coverage` column across all
   chromosomes of that sample to compute its genome-wide upper cutoff `max_cov` at the
   requested quantile.
3. **Pass 2 (per-chromosome filter & write)** -- Reads each chromosome partition once,
   retains rows satisfying `lo_count <= coverage <= max_cov`, removes sites overlapping
   `blacklist_bed` (if supplied), and writes Zstd-compressed `part-0.parquet`.
4. **Update `MethylData`** -- Repoints `md.store` to the filtered store, records filter
   parameters in `md.uns["filter"]`, stores the total filtered row count in
   `md.uns["n_sites_filtered"]`, and appends a `"filtered"` entry to
   `md.uns["_store_history"]` (which sets `md._filtered` to `True`).

!!! note "Per-sample filtering vs. cross-sample alignment"
    A site that fails coverage filtering in one sample is dropped **only from that sample**,
    not automatically from other samples. Cross-sample site inclusion is controlled later
    by [`ep.pp.set_unite_type()`](unite.md) (`"union"` vs. `"intersect"`) and the
    `min_samples_treatment` / `min_samples_control` parameters on `ep.tl.dmc()`.

## Usage

### Basic filtering

```python
import epykit as ep

md = ep.read_bismark(
    "samplesheet.csv",
    treatment_group="tumor",
    control_group="normal",
    assembly="hg38",
    store_dir="results/methyl_store",
)

# Keep sites with >= 10 reads and <= 99.9th percentile coverage (per sample)
ep.pp.filter_coverage(md, lo_count=10, hi_perc=99.9)
```

### With an ENCODE blacklist and custom output store

```python
ep.pp.filter_coverage(
    md,
    lo_count=10,
    hi_perc=99.9,
    blacklist_bed="/references/hg38-blacklist.v2.bed",
    output_store="results/custom_filtered_store",
)
```

### Shallower sequencing

```python
ep.pp.filter_coverage(md, lo_count=5, hi_perc=99.5)
```

## Choosing Parameters

- **`lo_count=10`** is a standard WGBS threshold ensuring methylation fractions are based
  on at least 10 reads. For shallow WGBS (~5x) you can lower this to `5`; for high-depth
  targeted panels you can raise it.
- **`hi_perc=99.9`** removes the top 0.1% coverage tail per sample to suppress PCR
  duplication and repeat-region pileups. Lower to `99.5` or `99.0` if duplication is heavy.
- **`blacklist_bed`** removes known problematic regions (such as ENCODE blacklists for
  hg38/mm10) in a single vectorized `bioframe.overlap` call per chromosome.

## Next Steps

After filtering, set the site-alignment strategy with [`ep.pp.set_unite_type()`](unite.md)
(or run optional [`ep.pp.normalize_coverage()`](normalize-coverage.md) first if you plan
to run tile-based DMR calling on samples with uneven depth):

```python
ep.pp.set_unite_type(md, type="union")
```
