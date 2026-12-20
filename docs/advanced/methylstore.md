# Methylstore Internals

The methylstore is the on-disk Parquet structure that backs every `MethylData`
object. It is designed around two principles: keep whole-genome count data on
disk rather than in RAM, and make chromosome-streaming execution the default
path.

## Partitioned Parquet Layout

Each preprocessing stage stores Hive-partitioned Parquet files keyed by
`sample=` and `chrom=`:

```
<analysis_root>/.cache/raw/
├── sample=tumor_1/
│   ├── .epykit_raw_manifest.json
│   ├── chrom=chr1/
│   │   └── part-0.parquet
│   ├── chrom=chr2/
│   │   └── part-0.parquet
│   └── ...
├── sample=tumor_2/
│   └── ...
└── sample=normal_1/
    └── ...
```

Each `part-0.parquet` holds one sample's data for one chromosome compressed
with Zstd. This enables:

- **Partition pruning** -- reading one sample and chromosome touches only its
  single Parquet file.
- **Predicate pushdown** -- Parquet row-group statistics skip non-matching
  coordinate ranges (e.g. `pos >= start & pos < end`).

## Per-CpG Schema (8 Columns)

Every per-CpG partition stores one row per cytosine site (0-based coordinate)
with these 8 columns:

| Column | Polars dtype | Description |
|--------|--------------|-------------|
| `chrom` | `Utf8` | Chromosome / contig name |
| `pos` | `Int32` | Genomic position (0-based) |
| `strand` | `Utf8` | Strand (`"+"`, `"-"`, or `"*"` when unknown / position-merged without a reference FASTA) |
| `context` | `Utf8` | Cytosine context (`"CpG"`, `"CHG"`, `"CHH"`) |
| `N_meth` | `Int32` | Methylated read count |
| `N_unmeth` | `Int32` | Unmethylated read count |
| `coverage` | `Int32` | Total read count (`N_meth + N_unmeth`) |
| `sample` | `Utf8` | Sample identifier |

`Int32` halves storage and I/O compared to `Int64` for positions and read
counts.

## Streaming Ingestion & Bounded Parallelism

`convert.py` and `_convert_kernels.py` stream input files (`.cov[.gz]`,
`.bedGraph[.gz]`, 12-column combined-strand BED) without materialising a full
sample in memory:

- Projects only the required columns, streams batches via Polars
  `collect_batches()`, detects contiguous chromosome runs via `chrom.rle()`,
  and drops non-canonical contigs before buffering when `canonical_only=True`.
- Auto-detects 1-based vs 0-based coordinates (`coordinate_base="auto"`),
  shifting 1-based Bismark `.cov` rows by `-1` onto the 0-based store.
- Runs Numba `@njit` kernels (`_convert_kernels.py`) for FASTA strand
  inference and CpG-dyad merging, overlapping chromosome merging and Zstd
  Parquet writes on background threads with decompression.
- Across multiple uncached samples, `read_bismark()` / `read_methyldackel()` /
  `read_combined_strand_bed()` / `read_nfcore_methylseq()` default to bounded
  CPU-scaled auto-parallelism (`n_jobs=None` -> `min(max(1, cpu_count // 3),
  8, n_uncached)`). Pass `n_jobs=1` for strictly sequential conversion or
  `n_jobs=-1` for up to `cpu_count` workers.
- Each sample is written to a staging directory and atomically promoted on
  completion so failed writes never corrupt existing cached partitions.

## Cache Hierarchy

Under `<analysis_root>` (`store_dir` passed to `read_*`), epykit organises
stages under `.cache/`, sidecar resume outputs under `.epykit_results/`, and
the pipeline manifest at the root:

```
<analysis_root>/
├── .cache/
│   ├── raw/                    # Immutable ingested partitions (sample=*/chrom=*/part-0.parquet)
│   ├── filtered/               # After ep.pp.filter_coverage()
│   ├── normalized/             # After ep.pp.normalize_coverage()
│   ├── smoothed/               # Sidecar beta_smooth partitions from ep.pp.smooth()
│   ├── regions/                # Region-aggregated store from ep.pp.aggregate_regions()
│   ├── dmc/
│   │   ├── lr/                 # DMCStore for test="lr" (chrom=*.parquet + manifest)
│   │   ├── lr_smooth/          # DMCStore for test="lr", smoothing=True
│   │   └── glm/                # DMCStore for test="glm"
│   └── regional_gls/           # Cached complete candidate tables & metadata for regional_gls
├── .epykit_results/            # Resumable sidecar parquets (tl.dmc(..., resumable=True))
├── results/                    # Default auto-emitted TSVs & md.save() targets
└── .epykit_manifest.json       # Top-level checkpoint/resume manifest
```

`md.store` always points to the active count stage (starting at
`<analysis_root>/.cache/raw`, moving to `.cache/filtered`, `.cache/normalized`,
or `.cache/regions`).

## `DMCStore`

`ep.DMCStore` is an immutable handle to a persistent per-chromosome DMC result
directory:

```
.cache/dmc/lr/
├── chrom=chr1.parquet
├── chrom=chr2.parquet
├── ...
└── .epykit_dmc_manifest.json
```

The manifest (`.epykit_dmc_manifest.json`) records `test`, `chroms` (`name` and
`n_sites` in submission order), `total_sites`, `input_sig` (SHA-256 of store,
samples, chromosomes, and parameters), `bh_qvalues_applied`, `bh_qvalue_col`,
`bh_method`, `epykit_version`, and `completed_at`.

### `DMCStore` API

| Member | Description |
|--------|-------------|
| `DMCStore.open(path)` | Classmethod to open an existing populated DMC store directory from its manifest |
| `path`, `test` | Root `Path` of the store and test name (`"lr"`, `"glm"`, ...) |
| `manifest` | Shallow copy of the parsed manifest dict |
| `chroms()` | List of chromosome names in manifest order |
| `total_sites`, `len(store)` | Total number of CpG rows across all chromosomes |
| `bh_applied` | Whether multiple-testing q-values have been written back to the store |
| `iter_chroms(columns=None)` | Yield `(chrom, pl.DataFrame)` pairs one chromosome at a time |
| `read_chrom(chrom, columns=None)` | Eagerly read one chromosome's Parquet file |
| `scan_chrom(chrom)` | Return a Polars `LazyFrame` for one chromosome |
| `update_chrom(chrom, df)` | Atomically rewrite one chromosome Parquet (used by FDR write-back) |
| `write_manifest(payload)` / `mark_bh_applied(...)` | Atomically persist manifest updates |
| `to_dataframe(columns=None, preserve_enum_dtypes=False)` | Concatenate all chromosomes into one in-memory DataFrame |
| `cleanup()` | Recursively delete the store directory (used for temporary permutation stores) |

### Streaming Memory Contract (`materialize=False` and FDR Correction)

1. **Per-chromosome DMC compute**: runs one chromosome at a time and writes
   `chrom=<name>.parquet` directly to disk.
2. **Genome-global FDR correction**: multiple testing is inherently
   genome-global. `apply_multiple_testing_correction(dmc_store, ...)` reads
   only the `pvalue` column across chromosomes into a single 1D `float64`
   NumPy array (~176 MB at 22M CpGs; ~0.8--1.2 GB transient peak during
   `statsmodels.multipletests` argsort and temporaries), then streams the
   computed `qvalue` and `reject` columns back one chromosome at a time via
   `update_chrom()` without ever holding a full-genome DataFrame.
3. **Optional materialisation**: by default `ep.tl.dmc(md)` calls
   `store.to_dataframe()` so `md.varm["dmc_<test>"]` is immediately ready
   (~700 MB at 22M CpGs). Passing `materialize=False` skips that step and
   keeps only the on-disk `DMCStore` handle (`md.dmc_store`), which
   `ep.tl.dmr(method="chain_merge")` and `sliding_window` stream directly
   chromosome-by-chromosome.

## Manifests

Two manifest layers live alongside the data (`src/epykit/_cache.py`):

1. **Per-sample, per-step manifests** (`.epykit_raw_manifest.json`,
   `.epykit_filter_manifest.json`, `.epykit_normalize_manifest.json` inside
   each `sample=<id>/` directory): fingerprint the upstream input, format,
   `coordinate_base`, `canonical_only`, `merge_strands`, and step parameters so
   unchanged samples are reused automatically (raw manifest version `2` since
   the 1-based Bismark coordinate fix).
2. **Pipeline checkpoint manifest** (`.epykit_manifest.json` at
   `<analysis_root>`): read and written when `resumable=True` is passed to
   `ep.tl.dmc()`, recording stage name, parameters, `input_sig`, and sidecar
   path under `.epykit_results/`. Inspected via `md.completed_stages` and
   restored via `md.resume_from(stage)`.
