# I/O Overview

epykit provides reader functions for ingesting whole-genome bisulfite sequencing (WGBS)
data from common methylation callers. Each reader parses the samplesheet, streams raw
methylation calls chromosome-by-chromosome into a partitioned Parquet methylstore, and
returns a `MethylData` object for downstream analysis.

## Supported Readers

| Function | Input Format | Description |
|----------|-------------|-------------|
| [`ep.read_bismark()`](read-bismark.md) | Bismark `.cov[.gz]` | 6-column Bismark coverage files (1-based `start == end`, auto-shifted by `-1` to 0-based `pos`) |
| [`ep.read_methyldackel()`](read-methyldackel.md) | MethylDackel `.bedGraph[.gz]` | 6-column MethylDackel bedGraph output (0-based half-open; skips 1 leading `track` header line) |
| [`ep.read_combined_strand_bed()`](read-combined-strand-bed.md) | 12-column combined-strand BED | 0-based half-open strand-collapsed methylation BED files |
| [`ep.read_bedmethyl()`](read-bedmethyl.md) | ONT `modkit` / ENCODE bedMethyl | 18-column long-read bedMethyl (pure-tab or legacy tab+space, `mod_code` `"m"`/`"h"`/`"m+h"`, explicit strands, `;`-joined multi-file summing, QC cols 10–18) |
| [`ep.read_phased_bedmethyl()`](read-bedmethyl.md#companion-helpers) | Phased ONT bedMethyl | Wide (`hap1_path`, `hap2_path`) or long (`donor`, `haplotype`) phased samplesheets for ASM |
| [`ep.read_bedmethyl_5mc_5hmc()`](read-bedmethyl.md#companion-helpers) | Dual 5mC + 5hmC bedMethyl | Reads both `mod_code="m"` and `"h"` from one samplesheet into `(md_5mc, md_5hmc)` |
| [`ep.read_pbcpg()`](read-pbcpg.md) | PacBio `pb-CpG-tools` BED | 9-column (`model`) or 10-column (`count`) PacBio HiFi CpG BED files |
| [`ep.read_phased_pbcpg()`](read-pbcpg.md) | Phased PacBio `pb-CpG-tools` | Wide or long phased `hap1`/`hap2` samplesheets for ASM |
| [`ep.read_nfcore_methylseq()`](read-nfcore.md) | nf-core/methylseq run directory | Direct ingestion from `<run_dir>/results/bismark/deduplicated/*.cov[.gz]` and `<run_dir>/<samplesheet_name>` |
| [`ep.convert_sample()`](read-bismark.md#low-level-single-sample-conversion) | Single or `;`-joined call files | Low-level single-sample converter used by the readers and `epykit convert` |
| [`ep.load()`](load-save.md) | Saved `MethylData` directory | Reconstruct a previously saved `MethylData` object |

## How Readers Work

All samplesheet-based readers share the same streaming ingestion architecture:

1. **Parse the samplesheet** -- Reads a CSV with `sample_id`, `group`, and `path` (plus any
   extra covariate columns such as `sex`, `age`, or `batch`, which are preserved in `md.obs`).
2. **Check per-sample conversion caches** -- Each sample directory carries a
   `.epykit_raw_manifest.json` recording the source file signature and conversion settings
   (`format`, `coordinate_base`, `canonical_only`, `merge_strands`, `row_group_size`).
   Unchanged samples are reused immediately without re-reading raw files.
3. **Stream chromosome-by-chromosome** -- Uncached samples are projected to the 4 required
   input columns (`chrom`, `pos`, `N_meth`, `N_unmeth`), streamed in batches via Polars
   (`collect_batches`), split into contiguous chromosome runs via `chrom.rle()`, and
   processed with Numba `@njit(nogil=True)` kernels for sorting checks, strand inference
   (when `reference_fasta` is provided), and CpG-dyad merging, overlapped with Zstd Parquet
   writes on background threads. Multiple uncached samples convert concurrently via a
   `ThreadPoolExecutor` controlled by `n_jobs` (default: bounded CPU-scaled auto-parallelism
   `min(max(1, cpu_count // 3), 8, n_uncached)`).
4. **Return a `MethylData` object** -- Holds `md.obs` (sample table), `md.store` (pointing
   to `<store_dir>/.cache/raw`), `md.assembly`, `md.context`, `md.analysis_root`, and
   `md.uns`.

!!! note "Coordinate convention & cytosine context"
    - **Internal coordinates are always 0-based**: `convert_sample(..., coordinate_base="auto")`
      inspects `start` and `end` for Bismark `.cov` inputs and shifts 1-based rows
      (`start == end`) by `-1` so all sources land on the same 0-based `pos`. MethylDackel
      `.bedGraph` and combined-strand BED are already 0-based half-open (`end == start + 1`).
    - **`context` is a label, not a filter**: the `context` parameter (default `"CpG"`) is
      written verbatim into the `context` column of the Parquet store; it does not filter
      rows out of the input file.

!!! tip "Read-only HPC containers"
    Numba caches compiled conversion kernels with `@njit(cache=True)`. On locked-down HPC
    containers (Singularity/Apptainer/SLURM) where `site-packages` and `$HOME` are
    read-only, epykit automatically redirects `NUMBA_CACHE_DIR` to a writable temporary
    directory (`$TMPDIR` / `$SLURM_TMPDIR`) at import time and falls back to `cache=False`
    if caching is still unavailable.

## Samplesheet Format

`read_bismark()`, `read_methyldackel()`, and `read_combined_strand_bed()` require a CSV
samplesheet with at least three columns (`sample_id`, `group`, `path`):

```csv
sample_id,group,path
tumor_1,tumor,/data/bismark/tumor_1.cov.gz
tumor_2,tumor,/data/bismark/tumor_2.cov.gz
normal_1,normal,/data/bismark/normal_1.cov.gz
normal_2,normal,/data/bismark/normal_2.cov.gz
```

- `sample_id` -- Unique identifier for each sample.
- `group` -- Group label used by `(treatment_group, control_group)` in binary mode or
  `groups=[...]` in multi-group mode.
- `path` -- Absolute or relative path to the methylation calls file.
- Any additional columns (e.g., `age`, `sex`, `batch`) are retained on `md.obs` for
  covariate-adjusted GLM contrasts.

## Raw Store Layout and Schema

Converted samples are written under `<store_dir>/.cache/raw/`:

```
<store_dir>/.cache/raw/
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

Every `part-0.parquet` file uses the same 8-column schema:

| Column | Polars Type | Description |
|--------|-------------|-------------|
| `chrom` | `Utf8` | Chromosome name (e.g. `chr1`) |
| `pos` | `Int32` | 0-based cytosine coordinate |
| `strand` | `Utf8` | `"+"`, `"-"`, or `"*"` (unknown / strand-collapsed without `reference_fasta`) |
| `context` | `Utf8` | Cytosine context label (`"CpG"`, `"CHG"`, or `"CHH"`) |
| `N_meth` | `Int32` | Methylated read count |
| `N_unmeth` | `Int32` | Unmethylated read count |
| `coverage` | `Int32` | Total read depth (`N_meth + N_unmeth`) |
| `sample` | `Utf8` | Sample identifier |

## Choosing a Reader

- **Bismark pipeline** -- Use [`ep.read_bismark()`](read-bismark.md).
- **MethylDackel / PileOMeth** -- Use [`ep.read_methyldackel()`](read-methyldackel.md).
- **12-column strand-collapsed BED** -- Use [`ep.read_combined_strand_bed()`](read-combined-strand-bed.md).
- **ONT `modkit` / EPI2ME `wf-human-variation`** -- Use [`ep.read_bedmethyl()`](read-bedmethyl.md) (join `hap1;hap2;ungrouped` with `;` to sum split outputs into one sample).
- **PacBio HiFi `pb-CpG-tools`** -- Use [`ep.read_pbcpg()`](read-pbcpg.md).
- **nf-core/methylseq** -- Use [`ep.read_nfcore_methylseq()`](read-nfcore.md) to match
  `sample_id` rows from `<run_dir>/samplesheet.csv` directly against
  `<run_dir>/results/bismark/deduplicated/*.cov[.gz]`.
- **Resuming saved work** -- Use [`ep.load()`](load-save.md).

## Next Steps

After ingesting data, proceed to [Preprocessing](../preprocessing/index.md) to filter
coverage and configure site alignment before differential analysis.
