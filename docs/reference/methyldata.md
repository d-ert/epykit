# MethylData API

`MethylData` is the central data container in epykit. It is a lightweight
dataclass holding sample metadata, a pointer to the on-disk Parquet
methylstore, and all downstream analysis results. Every `ep.pp.*` and `ep.tl.*`
function mutates a `MethylData` object in place.

## Slots

| Slot | Type | Default | Description |
|------|------|---------|-------------|
| `obs` | `pl.DataFrame` | required | Per-sample metadata (one row per sample: `sample_id`, `group`, optional `treatment`, plus any samplesheet covariates and QC metrics added by `ep.tl.qc()`). |
| `store` | `str` | required | Path to the active partitioned Parquet methylstore stage (updated by preprocessing steps). |
| `assembly` | `str` | `"unknown"` | Reference genome assembly label (e.g. `"hg38"`, `"mm10"`). |
| `context` | `str` | `"CpG"` | Cytosine context (`"CpG"`, `"CHG"`, or `"CHH"`). |
| `varm` | `dict[str, pl.DataFrame]` | `{}` | Per-CpG result tables keyed by name (e.g. `"dmc_lr"`, `"dmc_glm_contrast"`, `"dmc_lr_annotated"`). |
| `uns` | `dict[str, Any]` | `{}` | Unstructured storage for DMR tables (`"dmr"`, `"dmr_candidates"`), QC tables, run parameters, and store history. |
| `analysis_root` | `str \| None` | `None` | Optional root directory anchoring `.cache/`, `.epykit_manifest.json`, and default `results/` outputs. Public attribute since 1.0 (`_analysis_root` is a deprecated alias scheduled for removal in 2.0). |

## Properties

| Property | Type | Description |
|----------|------|-------------|
| `dmc` | `pl.DataFrame \| None` | Shortcut to `md.get_dmc(test=None, annotated=True)` (most recently written DMC table, preferring the `*_annotated` copy if present; materialises on demand from `dmc_store` when `materialize=False` was used). |
| `dmc_store` | `DMCStore \| None` | Streaming `DMCStore` handle for the most recent DMC run (`uns["dmc"]["store_path"]`), regardless of `materialize=`. |
| `significant_dmcs` | `pl.DataFrame \| None` | Read-only property returning `md.dmc` filtered to `qvalue < 0.05` (or `pvalue < 0.05` if no `qvalue` column exists), or `None` if no DMC has run. |
| `treatment_ids` | `list[str]` | Sample IDs where `obs["treatment"] == 1`. |
| `control_ids` | `list[str]` | Sample IDs where `obs["treatment"] == 0`. |
| `n_samples` | `int` | Total number of samples (`len(md.obs)`). |
| `state` | `list[str]` | Ordered list of preprocessing steps derived from `uns["_store_history"]`, `uns["unite"]`, and `uns["smooth_path"]` (e.g. `["raw", "filtered", "united"]`). |
| `completed_stages` | `list[str]` | Stage names recorded on disk in `<analysis_root>/.epykit_manifest.json` (populated by `resumable=True` runs). |

## Methods

### `save` and `MethylData.load`

```python
md.save(path: str) -> None
md = MethylData.load(path: str)   # or ep.load(path)
```

`save()` writes `obs.parquet`, per-`varm` Parquet files (hardlinking
`DMCStore` per-chromosome files directly when unmodified to keep memory
constant), serialized `uns` tables (`uns_<key>.parquet`), and
`methyldata.json`. If `path` is a bare name without directory separators and
`analysis_root` is set, output goes under `<analysis_root>/results/<path>`;
any path with directory components is written verbatim so `save(p)` /
`load(p)` are symmetric.

### `resume_from`

```python
md.resume_from(stage: str) -> bool
```

Looks up `stage` in `<analysis_root>/.epykit_manifest.json` and restores its
sidecar Parquet into `md.varm` / `md.uns` (or repoints `md.store` for store
directories). Returns `True` if restored, `False` if not recorded.

### `get_dmc`

```python
md.get_dmc(test: str | None = None, annotated: bool = True) -> pl.DataFrame | None
```

Retrieve a DMC table by test name (default `None` uses
`md.uns["dmc"]["last_key"]`). When `annotated=True` (default), prefers
`dmc_<test>_annotated` if present; pass `annotated=False` for the full
un-annotated table. If `tl.dmc(..., materialize=False)` was used, `get_dmc()`
materialises the last-written table on demand from `md.dmc_store`.

```python
dmc_ann = md.get_dmc()                         # most recent (annotated if present)
dmc_raw = md.get_dmc(annotated=False)          # full un-annotated table
dmc_glm = md.get_dmc(test="glm_contrast")      # specific test key
```

### `region_beta`

```python
md.region_beta(chrom: str, start: int, end: int) -> pl.DataFrame
```

Compute per-sample coverage-weighted mean beta within `chrom:start-end`
(inclusive bounds on `pos`). Returns one row per sample with columns:
`sample`, `mean_beta`, `n_cpgs`, `mean_coverage`.

```python
region = md.region_beta("chr1", 1_000_000, 1_010_000)
print(region)
```

### `report`

```python
md.report(output: str, **kwargs) -> str
```

Thin wrapper around `ep.generate_report(md, output, **kwargs)` rendering a
self-contained interactive MultiQC-style HTML dashboard.

### `export_tables`

```python
md.export_tables(
    out_dir: str,
    *,
    alpha: float = 0.05,
    full: bool = False,
    fmt: Literal["tsv", "csv"] = "tsv",
    dmc: bool = True,
    dmr: bool = True,
    qc: bool = True,
) -> dict[str, str]
```

Write all available result tables (DMC, DMR, and QC summary) to `out_dir` in
one call, skipping missing tables silently. Returns `{logical_name: path}`.
See [Tabular Exports](../export/tables.md).

```python
md.export_tables("results/tables")             # significant DMC + DMR + QC (.tsv)
md.export_tables("results/tables", full=True)  # + full DMC table
```

### Genome Browser Track Methods

Convenience wrappers around `epykit.export`:

```python
md.to_bedgraph(sample: str, output: str, *, value: Literal["beta", "coverage", "N_meth"] = "beta") -> str
md.to_bigwig(sample: str, output: str, *, value: Literal["beta", "coverage", "N_meth"] = "beta", chrom_sizes: dict | None = None) -> str
md.dmcs_to_bed(output: str, *, alpha: float = 0.05, min_abs_diff: float = 0.0, test: str | None = None) -> str
md.dmrs_to_bed(output: str) -> str
```

## Result Storage Conventions

| Output | Location / Access |
|--------|-------------------|
| Per-sample metadata & QC summary | `md.obs` |
| Detailed QC tables | `md.uns["qc_global_methylation"]`, `md.uns["qc_coverage_uniformity"]`, `md.uns["qc_sex_check"]`, `md.uns["qc_sample_correlation"]` |
| DMC table | `md.varm["dmc_<test>"]` (or `md.dmc` / `md.get_dmc()`) |
| Streaming DMC handle | `md.dmc_store` |
| Significant DMCs (`q < 0.05`) | `md.significant_dmcs` (property) |
| Annotated DMC table | `md.varm["dmc_<test>_annotated"]` |
| Filtered DMR table | `md.uns["dmr"]` |
| All `regional_gls` candidate regions | `md.uns["dmr_candidates"]` |
| DMR / DMC / annotation metadata | `md.uns["dmr_params"]`, `md.uns["dmc"]`, `md.uns["annotation"]` |

`ep.tl.annotate()` adds `gene_id`, `gene_name`, `feature_type`,
`distance_to_tss`, multi-annotation columns, and `cpg_context` to
`md.varm["dmc_<test>_annotated"]` (preserving the un-annotated table) and
applies the same columns in place to `md.uns["dmr"]`.

## Creating a `MethylData` Object

Use the reader functions in `epykit`:

```python
import epykit as ep

# From Bismark .cov[.gz]
md = ep.read_bismark(
    "samples.csv",
    treatment_group="tumor",
    control_group="normal",
    assembly="hg38",
)

# From MethylDackel .bedGraph[.gz]
md = ep.read_methyldackel(
    "samples.csv",
    treatment_group="tumor",
    control_group="normal",
    assembly="hg38",
)

# From 12-column combined-strand BED
md = ep.read_combined_strand_bed(
    "samples.csv",
    treatment_group="tumor",
    control_group="normal",
    assembly="hg38",
)

# From an nf-core/methylseq run directory
md = ep.read_nfcore_methylseq(
    run_dir="/data/nfcore_methylseq",
    treatment_group="tumor",
    control_group="normal",
    assembly="hg38",
)

# Load a previously saved analysis
md = ep.load("results/my_analysis")
```

## Printing

```python
print(md)
# MethylData [raw, filtered, united]
#   assembly : hg38
#   n_samples: 6 (normal (n=3)  tumor (n=3))
#   n_sites  : 21,873,452
#   context  : CpG
#   store    : methylstore/.cache/filtered
#   varm     : dmc_lr, dmc_lr_annotated
#   uns      : _store_history, annotation, dmc, dmr, dmr_candidates, dmr_params, filter, n_sites_filtered, n_sites_raw, pipeline, samplesheet, source_format, unite
```
