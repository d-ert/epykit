# read_nfcore_methylseq

`ep.read_nfcore_methylseq()` ingests Bismark coverage files directly from an
`nf-core/methylseq` run directory, matching each sample in the run's samplesheet against
its deduplicated `.cov[.gz]` file and writing the partitioned Parquet methylstore.

## Function Signature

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

## Expected Directory Layout

`read_nfcore_methylseq()` expects two locations inside `run_dir`:

```
<run_dir>/
├── samplesheet.csv                        # or custom samplesheet_name
└── results/
    └── bismark/
        └── deduplicated/
            ├── tumor_1.deduplicated.bismark.cov.gz
            ├── tumor_2.deduplicated.bismark.cov.gz
            ├── normal_1.deduplicated.bismark.cov.gz
            └── normal_2.deduplicated.bismark.cov.gz
```

- **Coverage directory**: `<run_dir>/results/bismark/deduplicated/` containing `*.cov.gz`
  or `*.cov` files.
- **Samplesheet**: `<run_dir>/<samplesheet_name>` (default `samplesheet.csv`) with at
  least `sample_id` and `group` columns. Any additional columns are preserved in `md.obs`.
  A `path` column is **not** required because coverage files are discovered automatically
  by matching `sample_id` against candidate prefixes of each `.cov[.gz]` filename (stripping
  standard suffixes such as `.deduplicated.bismark.cov.gz`, `.bismark.cov.gz`,
  `.deduplicated.cov.gz`, `.cov.gz`, `.cov`, or the prefix before the first `.`).

## Parameters

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `run_dir` | `str` | required | Path to the nf-core/methylseq run directory containing `results/bismark/deduplicated/` and the samplesheet. |
| `treatment_group` | `str` | required | Group label for treatment samples (`obs.treatment = 1`). |
| `control_group` | `str` | required | Group label for control samples (`obs.treatment = 0`). |
| `assembly` | `str` | `"unknown"` | Genome assembly name stored on `md.assembly` (e.g. `"hg38"`, `"mm10"`). |
| `store_dir` | `str` | `"methyl_store"` | Root analysis directory (`md.analysis_root`). Raw partitions land in `<store_dir>/.cache/raw/`. |
| `context` | `str` | `"CpG"` | Cytosine context label written into the `context` column and `md.context` (not a row filter). |
| `samplesheet_name` | `str` | `"samplesheet.csv"` | Filename of the samplesheet inside `run_dir`. |
| `reference_fasta` | `str \| None` | `None` | Indexed reference FASTA for strand inference and exact CpG dyad merging. |
| `coordinate_base` | `str` | `"auto"` | Input coordinate convention (`"auto"`, `"one_based"`, or `"zero_based"`). `"auto"` detects 1-based Bismark `.cov` and shifts `pos` by `-1`. |
| `canonical_only` | `bool` | `False` | Keep only the fixed human-style chromosome set at conversion time; see [read_bismark](read-bismark.md#canonical-chromosomes-only). |
| `merge_strands` | `bool` | `True` | Merge symmetric CpG dyads (`+`/`-`) into a single site. |
| `n_jobs` | `int \| None` | `None` | Concurrent sample conversion workers via `ThreadPoolExecutor`. `None` uses `min(max(1, cpu_count // 3), 8, n_uncached)`. |

## Usage

### 1. Ensure the samplesheet has `sample_id` and `group`

```csv
sample_id,group,sex
tumor_1,tumor,F
tumor_2,tumor,M
normal_1,normal,F
normal_2,normal,M
```

### 2. Ingest the run

```python
import epykit as ep

md = ep.read_nfcore_methylseq(
    run_dir="/data/nfcore_methylseq",
    treatment_group="tumor",
    control_group="normal",
    assembly="hg38",
    store_dir="results/methyl_store",
    samplesheet_name="samplesheet.csv",
    reference_fasta="/references/hg38.fa",
)
```

### 3. Run QC and preprocessing

Once loaded, compute per-sample QC metrics (global methylation, coverage uniformity,
optional bisulfite conversion / correlation / sex check) with `ep.tl.qc(md)` and proceed to
preprocessing:

```python
ep.pp.filter_coverage(md, lo_count=10, hi_perc=99.9)
ep.pp.set_unite_type(md, type="union")
ep.tl.qc(md, run_sample_correlation=True)
```

## Output

Returns a `MethylData` object backed by `<store_dir>/.cache/raw/` with the same 8-column
Parquet schema as [`ep.read_bismark()`](read-bismark.md#what-it-produces), plus
`md.uns["pipeline"] == "nf-core/methylseq"` and `md.uns["nfcore_run"]` recording the
resolved run directory.

## Next Steps

See [Preprocessing](../preprocessing/index.md) and the
[nf-core Integration Cookbook](../cookbook/nfcore-integration.md) for a full walkthrough.
