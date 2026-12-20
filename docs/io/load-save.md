# Save and Load

epykit can persist a `MethylData` object to disk with `md.save()` and reload it later with
`ep.load()` (or `MethylData.load()`), preserving sample metadata, analysis tables,
configuration, and the pointer to the underlying Parquet methylstore.

## Saving

### `md.save(path)`

```python
md.save("results/my_analysis")
```

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `path` | `str` | required | Target directory name or path (created if absent) |

#### Path Resolution Rules

`md.save()` interprets `path` according to whether it contains directory separators:

- **Path with separators (relative or absolute)** -- e.g. `"results/my_analysis"`,
  `"./checkpoint"`, or `"/data/run1"`: written **verbatim** to that path, so
  `ep.load(path)` is always symmetric.
- **Bare name (no separators) with `md.analysis_root` set** -- e.g. `md.save("final")`:
  written under `<analysis_root>/results/final` as a project-layout convenience.
- **Bare name with no `md.analysis_root`** -- written to `./<path>` in the current working
  directory.

### What Gets Saved

```
results/my_analysis/
├── obs.parquet                         # Sample metadata (sample_id, group, covariates, QC)
├── varm_dmc_lr/                        # DMCStore-backed varm entry (chrom=*.parquet + manifest)
│   ├── .epykit_dmc_manifest.json
│   ├── chrom=chr1.parquet
│   └── ...
├── varm_dmc_lr_annotated.parquet       # Single-file Parquet for annotated / other varm tables
├── uns_dmr.parquet                     # Polars DataFrames stored in md.uns
├── uns_qc_global_methylation.parquet   # (any DataFrame in md.uns -> uns_<key>.parquet)
└── methyldata.json                     # store path, assembly, context, varm_format, uns
```

- **`obs.parquet`** -- The `md.obs` table (sample IDs, group labels, covariates, and any
  per-sample QC metrics added by `ep.tl.qc()`).
- **`varm_<name>/` (directory format)** -- When a `varm` table is backed by an on-disk
  `DMCStore` (the most recent `ep.tl.dmc()` run, unless `neighbour_combine` added in-memory
  `pvalue_combined` columns), `save()` hardlinks (or copies across filesystems) the
  per-chromosome `chrom=*.parquet` files and `.epykit_dmc_manifest.json` directly into
  `varm_<name>/` and records `"dmcstore"` in `varm_format`. This avoids re-encoding a
  whole-genome DataFrame in RAM.
- **`varm_<name>.parquet` (single-file format)** -- Used for annotated DMC tables,
  neighbour-combined DMC tables, and any other `varm` DataFrames (`varm_format[name] == "parquet"`).
- **`uns_<key>.parquet`** -- Any Polars DataFrame stored in `md.uns` (such as `dmr`,
  `qc_global_methylation`, or `qc_coverage_uniformity`) is serialized as
  `uns_<key>.parquet` and referenced by a `{"__parquet__": "uns_<key>.parquet"}` marker in
  `methyldata.json`. Transient report caches (`_report_cache`) are omitted on save and
  recomputed on demand.
- **`methyldata.json`** -- Stores `store`, `assembly`, `context`, `_analysis_root`,
  `varm_keys`, `varm_format`, and the JSON-serializable entries of `uns`. Derived state
  flags (`_filtered`, `_united`, `_smoothed`, `md.state`) are recomputed automatically from
  `uns` on load.

The underlying Parquet methylstore (`md.store`) is **not** duplicated; `methyldata.json`
records its path, so the store directory must remain accessible when reloading.

## Loading

### `ep.load(path)`

```python
import epykit as ep

md = ep.load("results/my_analysis")
```

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `path` | `str` | required | Path to a directory previously written by `md.save()` |

`ep.load()` (equivalent to `MethylData.load(path)`) restores `md.obs`, `md.store`,
`md.assembly`, `md.context`, `md.analysis_root`, `md.varm` (scanning `varm_<name>/chrom=*.parquet`
for `"dmcstore"` entries and reading `varm_<name>.parquet` for single-file entries), and
`md.uns` (reloading every `uns_<key>.parquet` DataFrame).

## Example Workflow

```python
import epykit as ep

# Initial session
md = ep.read_bismark(
    samplesheet="samplesheet.csv",
    treatment_group="tumor",
    control_group="normal",
    assembly="hg38",
    store_dir="results/methyl_store",
)

ep.pp.filter_coverage(md, lo_count=10, hi_perc=99.9)
ep.pp.set_unite_type(md, type="union")

# Save a checkpoint before differential analysis
md.save("results/preprocessed")

# Later, in a new session
md = ep.load("results/preprocessed")

ep.tl.dmc(md, min_samples_treatment=2, min_samples_control=2)
ep.tl.dmr(md)
ep.tl.annotate(md, gtf="gencode.v44.gtf.gz", cpg_islands="cpg_islands.bed")

# Save the full analysis (bare name -> results/methyl_store/results/full_analysis)
md.save("full_analysis")

# Or save to an explicit path (symmetric with ep.load)
md.save("results/full_analysis")
```

!!! tip "CLI integration"
    The `epykit report`, `epykit aggregate-regions`, and `epykit export` CLI subcommands
    all take `--md <saved_dir>` pointing at a directory created by `md.save()`.

## Notes

- **Store path stability** -- `md.store` is stored as-is in `methyldata.json`. If you move
  the methylstore directory, update `"store"` in `methyldata.json` accordingly.
- **Overwriting** -- Calling `md.save()` on an existing directory overwrites the saved
  metadata and tables in place. Use distinct directory names to keep stage snapshots.
- **Portability** -- To transfer a saved analysis to another machine, copy both the saved
  `MethylData` directory and the methylstore directory referenced by `methyldata.json`.
