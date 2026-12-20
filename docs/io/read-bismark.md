# read_bismark

`ep.read_bismark()` reads a samplesheet of Bismark `.cov[.gz]` coverage files, streams them
into a partitioned Parquet methylstore, and returns a `MethylData` object.

## Function Signature

```python
ep.read_bismark(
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

Standard Bismark `.cov` / `.cov.gz` files (from `bismark_methylation_extractor`,
`bismark2bedGraph`, or `coverage2cytosine`) have six tab-separated columns with no header
and **1-based** coordinates (`start == end` for each cytosine):

```
chrom    start    end    methyl_percent    N_meth    N_unmeth
```

| Column | Type | Description |
|--------|------|-------------|
| `chrom` | `Utf8` | Chromosome name (e.g. `chr1`) |
| `start` | `Int32` | 1-based cytosine position (`start == end` in standard Bismark `.cov`) |
| `end` | `Int32` | 1-based end position (equals `start` in 1-based Bismark `.cov`; `start + 1` in 0-based half-open files) |
| `methyl_percent` | `Float32` | Methylation percentage (0--100; skipped during streaming projection) |
| `N_meth` | `Int32` | Methylated read count |
| `N_unmeth` | `Int32` | Unmethylated read count |

With `coordinate_base="auto"` (default), epykit inspects up to 2,000 rows of `start`/`end`:
if `start == end` in at least 90% of sampled rows, it shifts `pos = start - 1` so the
internal store is always **0-based**. Pass `coordinate_base="one_based"` or `"zero_based"`
to force the convention explicitly.

## Parameters

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `samplesheet` | `str` | required | Path to a CSV file with required columns `sample_id`, `group`, `path` (plus optional covariate columns). |
| `treatment_group` | `str \| None` | `None` | Group label for treatment samples (`obs.treatment = 1`). Required in binary mode (together with `control_group`). |
| `control_group` | `str \| None` | `None` | Group label for control samples (`obs.treatment = 0`). Required in binary mode. |
| `assembly` | `str` | `"unknown"` | Genome assembly name stored on `md.assembly` (e.g. `"hg38"`, `"mm10"`). |
| `store_dir` | `str` | `"methyl_store"` | Root analysis directory (`md.analysis_root`). Raw partitions are written to `<store_dir>/.cache/raw/`. |
| `context` | `str` | `"CpG"` | Cytosine context label (`"CpG"`, `"CHG"`, or `"CHH"`) written into the `context` column and `md.context`. Does **not** filter rows. |
| `reference_fasta` | `str \| None` | `None` | Path to an indexed reference FASTA (with `.fai`). Infers strand from the reference base at 0-based `pos` (`C` -> `"+"`, `G` -> `"-"`) for exact strand-aware CpG dyad merging. Without it, strand defaults to `"*"` and `merge_strands=True` falls back to a greedy `(p, p+1)` position heuristic. |
| `groups` | `list[str] \| None` | `None` | Multi-group mode: list of group labels to load. `obs.treatment` is only added if `treatment_group` is also supplied. Either `(treatment_group, control_group)` or `groups` must be provided. |
| `coordinate_base` | `str` | `"auto"` | Input coordinate convention: `"auto"`, `"one_based"`, or `"zero_based"`. Recorded in the per-sample conversion manifest. |
| `canonical_only` | `bool` | `False` | Keep only the fixed human-style chromosome set at conversion time; see [Canonical Chromosomes Only](#canonical-chromosomes-only). |
| `merge_strands` | `bool` | `True` | Merge symmetric CpG dyads (`+`/`-` strands) into a single site. Recorded in the per-sample conversion manifest so toggling rebuilds the sample cleanly. |
| `n_jobs` | `int \| None` | `None` | Concurrent sample conversion workers via `ThreadPoolExecutor`. `None` uses bounded CPU-scaled auto-parallelism `min(max(1, cpu_count // 3), 8, n_uncached)`; `1` runs sequentially; `-1` uses up to `min(cpu_count, n_uncached)`. |

## Usage

### 1. Prepare a samplesheet

```csv
sample_id,group,path
tumor_1,tumor,/data/bismark/tumor_1.cov.gz
tumor_2,tumor,/data/bismark/tumor_2.cov.gz
normal_1,normal,/data/bismark/normal_1.cov.gz
normal_2,normal,/data/bismark/normal_2.cov.gz
```

Extra columns (such as `age`, `sex`, `batch`) are automatically preserved in `md.obs`.

### 2. Read in binary mode

```python
import epykit as ep

md = ep.read_bismark(
    samplesheet="samplesheet.csv",
    treatment_group="tumor",
    control_group="normal",
    assembly="hg38",
    store_dir="results/methyl_store",
    context="CpG",
    reference_fasta="/references/hg38.fa",
)
```

### 3. Read in multi-group mode

```python
md = ep.read_bismark(
    samplesheet="samplesheet.csv",
    groups=["WT", "KO_A", "KO_B"],
    assembly="hg38",
    store_dir="results/methyl_store",
)
```

## What It Produces

Raw Parquet partitions and per-sample cache manifests are written under
`<store_dir>/.cache/raw/`:

```
results/methyl_store/.cache/raw/
├── sample=tumor_1/
│   ├── .epykit_raw_manifest.json
│   ├── chrom=chr1/
│   │   └── part-0.parquet
│   ├── chrom=chr2/
│   │   └── part-0.parquet
│   └── ...
└── sample=normal_1/
    ├── .epykit_raw_manifest.json
    └── ...
```

Each `part-0.parquet` file is Zstd-compressed and has the canonical 8-column schema:

| Column | Type | Description |
|--------|------|-------------|
| `chrom` | `Utf8` | Chromosome name |
| `pos` | `Int32` | 0-based cytosine coordinate |
| `strand` | `Utf8` | `"+"`, `"-"`, or `"*"` |
| `context` | `Utf8` | Context label from `context` parameter |
| `N_meth` | `Int32` | Methylated read count |
| `N_unmeth` | `Int32` | Unmethylated read count |
| `coverage` | `Int32` | Total coverage (`N_meth + N_unmeth`) |
| `sample` | `Utf8` | Sample identifier |

The returned `MethylData` object (`md`) holds:

- `md.obs` -- Polars DataFrame with `sample_id`, `group`, `path`, `treatment` (when
  `treatment_group` is set), and any extra samplesheet columns.
- `md.store` -- Path to `<store_dir>/.cache/raw`.
- `md.analysis_root` -- Path to `store_dir`.
- `md.assembly` / `md.context` -- Assembly name and cytosine context string (stored as
  direct attributes on `MethylData`, not inside `md.uns`).
- `md.uns` -- Dictionary holding `samplesheet`, `pipeline`, `source_format`,
  `epykit_version`, `n_sites_raw`, and `_store_history`.

## Streaming Architecture & Caching

`convert_sample()` projects only the 4 required columns (`chrom`, `pos`, `N_meth`,
`N_unmeth`), streams batches via Polars `collect_batches`, detects contiguous chromosome
runs via `chrom.rle()`, filters non-canonical contigs before buffering when
`canonical_only=True`, and overlaps Numba `@njit(nogil=True)` merging/strand lookup and
Zstd Parquet writing on background threads with decompression.

On read-only HPC containers where `site-packages` and `$HOME` are not writable, epykit
automatically redirects `NUMBA_CACHE_DIR` to a writable temporary directory before Numba
initializes (and falls back to `cache=False` if needed).

## Canonical Chromosomes Only

`canonical_only=True` drops every contig outside a fixed human-style set before the sample
is written to the store: autosomes `1` to `22`, `X`, `Y`, and the mitochondrion as `M` or
`MT`, with or without a `chr` prefix (`chr1` and `1` both match). Unplaced, unlocalised,
and alt contigs (`chrUn_*`, `*_random`, `GL000216v2`, `KI270722.1`) never reach the store,
so QC, smoothing, DMC, and DMR calling all work on the canonical set. The list is not a
species-aware assembly check: assemblies with roman-numeral or named chromosomes must keep
the default `False`.

`canonical_only` is part of `.epykit_raw_manifest.json`: toggling it rebuilds the sample
and atomically replaces its partition directory. Each conversion that drops contigs logs
one `INFO` line naming them.

```python
md = ep.read_bismark(
    samplesheet="samplesheet.csv",
    treatment_group="tumor",
    control_group="normal",
    assembly="hg38",
    store_dir="results/methyl_store",
    canonical_only=True,
)
```

The same option exists on `ep.read_methyldackel()`, `ep.read_combined_strand_bed()`,
`ep.read_nfcore_methylseq()`, `ep.convert_sample()`, and `epykit convert --canonical-only`.
For a store that already holds every contig, `ep.tl.dmc(canonical_only=True)` and
`ep.tl.dmr(method="regional_gls" | "tile", canonical_only=True)` filter at analysis time.

## Low-Level Single-Sample Conversion

For programmatic single-sample conversion (for example, in pipeline wrappers or when
samples arrive asynchronously), call `ep.convert_sample()` directly:

```python
ep.convert_sample(
    input_path: str,
    sample_name: str,
    output_dir: str,
    row_group_size: int = 1_000_000,
    context: str = "CpG",
    reference_fasta: str | None = None,
    merge_strands: bool = True,
    format: str = "bismark",
    coordinate_base: str = "auto",
    canonical_only: bool = False,
) -> str
```

Example:

```python
import epykit as ep

resolved_base = ep.convert_sample(
    input_path="tumor_1.cov.gz",
    sample_name="tumor_1",
    output_dir="results/methyl_store/.cache/raw",
    format="bismark",          # "bismark" | "methyldackel" | "combined_strand_bed"
    context="CpG",
    coordinate_base="auto",    # "auto" | "one_based" | "zero_based"
    canonical_only=False,
)
# Returns the coordinate convention actually applied: "one_based" or "zero_based"
```

`convert_sample()` writes `<output_dir>/sample=<sample_name>/chrom=<c>/part-0.parquet`
atomically via a staging directory on the destination filesystem and returns the resolved
coordinate base (`"one_based"` or `"zero_based"`).

## Next Steps

After reading, proceed to [Preprocessing](../preprocessing/index.md):

```python
ep.pp.filter_coverage(md, lo_count=10, hi_perc=99.9)
ep.pp.set_unite_type(md, type="union")
```
