# read_combined_strand_bed

`ep.read_combined_strand_bed()` reads a samplesheet of 12-column strand-collapsed
methylation BED files (`.bed` or `.bed.gz`), projects the combined counts into a
partitioned Parquet methylstore, and returns a `MethylData` object.

## Function Signature

```python
ep.read_combined_strand_bed(
    samplesheet: str,
    treatment_group: str | None = None,
    control_group: str | None = None,
    assembly: str = "unknown",
    store_dir: str = "methyl_store",
    context: str = "CpG",
    reference_fasta: str | None = None,
    groups: list[str] | None = None,
    canonical_only: bool = False,
    merge_strands: bool = True,
    n_jobs: int | None = None,
) -> MethylData
```

## Input Format

Combined-strand BED files are tab-separated with **no header**, **0-based half-open**
coordinates, and 12 columns (one row per CpG dyad, such as the `.bed.gz` files distributed
under GEO accession GSE263850):

```
chrom  start  end  fwd_M  fwd_T  fwd_pct  rev_M  rev_T  rev_pct  M  T  methyl_percent
```

| # | Column | Type | Description |
|---|--------|------|-------------|
| 1 | `chrom` | `Utf8` | Chromosome name |
| 2 | `start` | `Int32` | 0-based start coordinate (stored as `pos`) |
| 3 | `end` | `Int32` | 0-based exclusive end coordinate |
| 4 | `fwd_M` | `Int32` | Forward-strand methylated read count |
| 5 | `fwd_T` | `Int32` | Forward-strand total read count |
| 6 | `fwd_pct` | `Float32` | Forward-strand methylation percentage |
| 7 | `rev_M` | `Int32` | Reverse-strand methylated read count |
| 8 | `rev_T` | `Int32` | Reverse-strand total read count |
| 9 | `rev_pct` | `Float32` | Reverse-strand methylation percentage |
| 10 | `M` | `Int32` | Strand-collapsed methylated read count |
| 11 | `T` | `Int32` | Strand-collapsed total read coverage |
| 12 | `methyl_percent` | `Float32` | Strand-collapsed methylation percentage |

During streaming ingestion, epykit projects directly from the combined columns (skipping
the per-strand triplets and `methyl_percent`):

- `pos` = `start` (0-based, `Int32`)
- `N_meth` = `M` (col 10, `Int32`)
- `N_unmeth` = `T - M` (col 11 − col 10, `Int32`)
- `coverage` = `N_meth + N_unmeth` (`= T`, `Int32`)

## Parameters

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `samplesheet` | `str` | required | Path to a CSV file with required columns `sample_id`, `group`, `path` (plus optional covariates). |
| `treatment_group` | `str \| None` | `None` | Group label for treatment samples (`obs.treatment = 1`). |
| `control_group` | `str \| None` | `None` | Group label for control samples (`obs.treatment = 0`). |
| `assembly` | `str` | `"unknown"` | Genome assembly name stored on `md.assembly` (e.g. `"hg38"`, `"mm10"`). |
| `store_dir` | `str` | `"methyl_store"` | Root analysis directory (`md.analysis_root`). Raw partitions land in `<store_dir>/.cache/raw/`. |
| `context` | `str` | `"CpG"` | Cytosine context label written into the `context` column and `md.context` (not a row filter). |
| `reference_fasta` | `str \| None` | `None` | Optional indexed reference FASTA for strand inference. |
| `groups` | `list[str] \| None` | `None` | Multi-group mode: list of group labels to load instead of binary `(treatment_group, control_group)`. |
| `canonical_only` | `bool` | `False` | Keep only the fixed human-style chromosome set at conversion time; see [read_bismark](read-bismark.md#canonical-chromosomes-only). |
| `merge_strands` | `bool` | `True` | Merge adjacent CpG dyad rows if present (already-collapsed rows with gaps > 1 bp are left untouched). |
| `n_jobs` | `int \| None` | `None` | Concurrent sample conversion workers via `ThreadPoolExecutor`. `None` uses `min(max(1, cpu_count // 3), 8, n_uncached)`. |

Coordinates are always interpreted as 0-based (`resolved_coordinate_base = "zero_based"`),
so `read_combined_strand_bed()` does not expose a `coordinate_base` parameter.

## Usage

### 1. Prepare a samplesheet

```csv
sample_id,group,path
case_1,case,/data/beds/case_1.combined.bed.gz
case_2,case,/data/beds/case_2.combined.bed.gz
ctrl_1,control,/data/beds/ctrl_1.combined.bed.gz
ctrl_2,control,/data/beds/ctrl_2.combined.bed.gz
```

### 2. Read the data

```python
import epykit as ep

md = ep.read_combined_strand_bed(
    samplesheet="samplesheet.csv",
    treatment_group="case",
    control_group="control",
    assembly="hg38",
    store_dir="results/methyl_store",
)
```

## Output

Produces the same `<store_dir>/.cache/raw/sample=<id>/chrom=<c>/part-0.parquet` store,
`.epykit_raw_manifest.json` cache manifests, and 8-column Parquet schema as
[`ep.read_bismark()`](read-bismark.md#what-it-produces).

## Next Steps

After reading, proceed to [Preprocessing](../preprocessing/index.md):

```python
ep.pp.filter_coverage(md, lo_count=10, hi_perc=99.9)
ep.pp.set_unite_type(md, type="union")
```
