# Preprocessing Overview

The `ep.pp` module prepares raw methylation stores for differential analysis. Store-mutating
steps read from the current `md.store`, write a new cached partition tree under
`<store_dir>/.cache/`, and repoint `md.store` (except `pp.smooth()`, which writes a sidecar
smoothed store and leaves `md.store` unchanged). Preprocessing is non-destructive: the raw
data stays intact on disk.

## Recommended Call Order

```python
import epykit as ep

md = ep.read_bismark(
    "samplesheet.csv",
    treatment_group="tumor",
    control_group="normal",
    assembly="hg38",
    store_dir="results/methyl_store",
)

# 1. Remove low-coverage and extreme-coverage sites (per sample)
ep.pp.filter_coverage(md, lo_count=10, hi_perc=99.9)

# 2. (Optional) Normalize coverage across samples -- mainly useful before tl.dmr(method="tile");
#    generally skipped before per-CpG tl.dmc()
# ep.pp.normalize_coverage(md, method="median")

# 3. Mark the site-alignment strategy ("union" or "intersect")
ep.pp.set_unite_type(md, type="union")

# Optional additional steps
ep.pp.smooth(md, method="gaussian", bandwidth=1000)
ep.pp.aggregate_regions(md, regions_bed="promoters.bed", min_cpgs_per_region=3)
```

## Functions at a Glance

| Function | Purpose | Mutates `md.store`? | When to Use |
|----------|---------|---------------------|-------------|
| [`ep.pp.filter_coverage()`](filter-coverage.md) | Filter low/extreme coverage & blacklist regions per sample | Yes (`.cache/filtered/`) | Always -- first step after reading |
| [`ep.pp.normalize_coverage()`](normalize-coverage.md) | Rescale per-sample read counts to a common median/mean depth | Yes (`.cache/normalized/`) | Optional -- primarily for pooled-count `tl.dmr(method="tile")`; generally skip before per-CpG `tl.dmc()` |
| [`ep.pp.set_unite_type()`](unite.md) | Record `"union"` or `"intersect"` alignment strategy in `md.uns["unite"]` | No (state marker only) | Recommended before `tl.dmc()` / `tl.dmr(method="tile")` |
| [`ep.pp.smooth()`](smooth.md) | Smooth per-sample beta values along each chromosome | No (writes sidecar `.cache/smoothed/`, sets `md.uns["smooth_path"]`) | Optional -- visualization, exploratory analysis, or `tl.dmc(use_smoothed=True)` |
| [`ep.pp.aggregate_regions()`](aggregate-regions.md) | Collapse per-CpG counts into user-supplied BED regions | Yes (`.cache/regions/`) | Optional -- promoter / enhancer / CpG-island level differential testing |

## Cache Layout

When `md.analysis_root` is set (true for every `ep.read_*` reader), each store-writing
step writes into `<store_dir>/.cache/`:

```
<store_dir>/
└── .cache/
    ├── raw/            # Written by ep.read_*()
    ├── filtered/       # Written by ep.pp.filter_coverage()
    ├── normalized/     # Written by ep.pp.normalize_coverage() (if run)
    ├── smoothed/       # Sidecar store written by ep.pp.smooth() (if run)
    └── regions/        # Written by ep.pp.aggregate_regions() (if run)
```

There is **no** `united/` directory: `ep.pp.set_unite_type()` is a metadata-only state
marker stored in `md.uns["unite"]`, and the alignment is performed lazily per chromosome
during `ep.tl.dmc()` / `ep.tl.dmr(method="tile")`.

When `md.analysis_root` is `None`, the fallback output directories are
`<md.store>_filtered`, `<md.store>_normalized`, `<md.store>_smoothed`, and
`<md.store>_regions`.

Both `filter_coverage()` and `normalize_coverage()` maintain manifest files
(`.epykit_filter_manifest.json` / `.epykit_normalize_manifest.json`), so re-running with
the same upstream data and parameters reuses the cached partitions immediately.

## Minimal Working Example

```python
import epykit as ep

md = ep.read_bismark(
    samplesheet="samplesheet.csv",
    treatment_group="tumor",
    control_group="normal",
    assembly="hg38",
    store_dir="results/methyl_store",
)

ep.pp.filter_coverage(md, lo_count=10, hi_perc=99.9)
ep.pp.set_unite_type(md, type="union")

ep.tl.dmc(md, min_samples_treatment=2, min_samples_control=2)
ep.tl.dmr(md)
```

## Next Steps

- [Filter Coverage](filter-coverage.md)
- [Normalize Coverage](normalize-coverage.md)
- [Unite Sites (`set_unite_type`)](unite.md)
- [Smoothing](smooth.md)
- [Aggregate Regions](aggregate-regions.md)
