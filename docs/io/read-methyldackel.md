# read_methyldackel

`ep.read_methyldackel()` reads a samplesheet of MethylDackel (formerly PileOMeth)
`.bedGraph[.gz]` files, streams them into a partitioned Parquet methylstore, and returns a
`MethylData` object.

## Function Signature

```python
ep.read_methyldackel(
    samplesheet: str,
    treatment_group: str | None = None,
    control_group: str | None = None,
    assembly: str = "unknown",
    store_dir: str = "methyl_store",
    context: str = "CpG",
    reference_fasta: str | None = None,
    groups: list[str] | None = None,
    coordinate_base: str = "auto",
    canonical_only: bool = False,
    merge_strands: bool = True,
    n_jobs: int | None = None,
) -> MethylData
```

## Input Format

MethylDackel `extract` output uses the same six tab-separated columns as Bismark `.cov`,
with **0-based half-open** coordinates (`end == start + 1`) and a single leading UCSC
`track` header line:

```
track type="bedGraph" description="CpG methylation levels"
chr1    10468    10469    100    4    0
chr1    10470    10471    100    4    0
```

| Column | Type | Description |
|--------|------|-------------|
| `chrom` | `Utf8` | Chromosome name (e.g. `chr1`) |
| `start` | `Int32` | 0-based cytosine position (`pos = start`) |
| `end` | `Int32` | 0-based exclusive end (`start + 1`) |
| `methyl_percent` | `Float32` | Methylation percentage (0--100; skipped during streaming projection) |
| `N_meth` | `Int32` | Methylated read count |
| `N_unmeth` | `Int32` | Unmethylated read count |

`ep.read_methyldackel()` skips the first line (`skip_rows=1`) unconditionally and keeps
coordinates as 0-based (`coordinate_base="auto"` resolves to `"zero_based"` with no shift).

## Parameters

Parameters are identical to [`ep.read_bismark()`](read-bismark.md#parameters):

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `samplesheet` | `str` | required | Path to a CSV file with required columns `sample_id`, `group`, `path` (plus optional covariates). |
| `treatment_group` | `str \| None` | `None` | Group label for treatment samples (`obs.treatment = 1`). |
| `control_group` | `str \| None` | `None` | Group label for control samples (`obs.treatment = 0`). |
| `assembly` | `str` | `"unknown"` | Genome assembly name stored on `md.assembly` (e.g. `"hg38"`, `"mm10"`). |
| `store_dir` | `str` | `"methyl_store"` | Root analysis directory (`md.analysis_root`). Raw partitions land in `<store_dir>/.cache/raw/`. |
| `context` | `str` | `"CpG"` | Cytosine context label (`"CpG"`, `"CHG"`, or `"CHH"`) written into the `context` column and `md.context` (not a row filter). |
| `reference_fasta` | `str \| None` | `None` | Indexed reference FASTA for strand inference and exact CpG dyad merging. |
| `groups` | `list[str] \| None` | `None` | Multi-group mode: list of group labels to load instead of binary `(treatment_group, control_group)`. |
| `coordinate_base` | `str` | `"auto"` | Input coordinate convention (`"auto"`, `"one_based"`, or `"zero_based"`). `"auto"` resolves to `"zero_based"` for MethylDackel. |
| `canonical_only` | `bool` | `False` | Keep only the fixed human-style chromosome set at conversion time; see [read_bismark](read-bismark.md#canonical-chromosomes-only). |
| `merge_strands` | `bool` | `True` | Merge symmetric CpG dyads (`+`/`-`) into a single site. Files already created with `MethylDackel extract --mergeContext` are unaffected. |
| `n_jobs` | `int \| None` | `None` | Concurrent sample conversion workers via `ThreadPoolExecutor`. `None` uses `min(max(1, cpu_count // 3), 8, n_uncached)`. |

## Usage

### 1. Prepare a samplesheet

```csv
sample_id,group,path
treated_1,treated,/data/methyldackel/treated_1_CpG.bedGraph.gz
treated_2,treated,/data/methyldackel/treated_2_CpG.bedGraph.gz
control_1,control,/data/methyldackel/control_1_CpG.bedGraph.gz
control_2,control,/data/methyldackel/control_2_CpG.bedGraph.gz
```

### 2. Read the data

```python
import epykit as ep

md = ep.read_methyldackel(
    samplesheet="samplesheet.csv",
    treatment_group="treated",
    control_group="control",
    assembly="hg38",
    store_dir="results/methyl_store",
)
```

## Output

Produces the same `<store_dir>/.cache/raw/sample=<id>/chrom=<c>/part-0.parquet` store,
`.epykit_raw_manifest.json` cache manifests, and 8-column Parquet schema as
[`ep.read_bismark()`](read-bismark.md#what-it-produces).

## When to Use This Reader

Use `ep.read_methyldackel()` for standard MethylDackel / PileOMeth `.bedGraph[.gz]` files
that begin with a `track type="bedGraph"` header line. If your `.bedGraph` files had their
header line stripped manually, use `ep.read_bismark(..., coordinate_base="zero_based")` so
the first data row is not skipped.

## Next Steps

After reading, proceed to [Preprocessing](../preprocessing/index.md):

```python
ep.pp.filter_coverage(md, lo_count=10, hi_perc=99.9)
ep.pp.set_unite_type(md, type="union")
```
