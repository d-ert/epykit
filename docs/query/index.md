# Query

Tabix-style random-access queries on the partitioned Parquet methylstore. No separate
index file is required -- epykit constructs the `sample=*/chrom=*/part-0.parquet` paths
directly and uses Polars predicate pushdown on Parquet row-group `min(pos)` / `max(pos)`
statistics to skip non-overlapping row groups before reading data.

All query functions take `store` (a `str` or `Path` pointing at a partitioned methylstore
such as `md.store`), not a `MethylData` object, so you can query a store directly without
loading a saved analysis into memory.

---

## `ep.query.query_region`

Retrieve all CpG measurements within a single genomic region.

```python
ep.query.query_region(
    store: str | Path,
    chrom: str,
    start: int,
    end: int,
    *,
    samples: Iterable[str] | None = None,
) -> pl.DataFrame
```

**Parameters**

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `store` | `str \| Path` | required | Path to a partitioned Parquet methylstore (e.g. `md.store`). |
| `chrom` | `str` | required | Chromosome name matching the partition key (e.g. `"chr7"`). |
| `start` | `int` | required | 0-based inclusive start coordinate. |
| `end` | `int` | required | 0-based exclusive end coordinate (must satisfy `end > start`). |
| `samples` | `Iterable[str] \| None` | `None` | Keyword-only subset of sample IDs. `None` queries all `sample=*` directories in `store`. |

**Returns**

A Polars DataFrame sorted by `["sample_id", "pos"]` with columns:

| Column | Polars Type | Description |
|--------|-------------|-------------|
| `sample_id` | `Utf8` | Sample identifier |
| `chrom` | `Utf8` | Chromosome name |
| `pos` | `Int32` | 0-based CpG coordinate |
| `strand` | `Utf8` | `"+"`, `"-"`, or `"*"` |
| `N_meth` | `Int32` | Methylated read count |
| `coverage` | `Int32` | Total read coverage |
| `beta` | `Float64` | Methylation fraction (`N_meth / coverage`; `null` where `coverage == 0`) |

Returns an empty DataFrame with the same schema when no rows overlap the region.

**Example**

```python
import epykit as ep

md = ep.read_bismark(
    "samplesheet.csv",
    treatment_group="tumor",
    control_group="normal",
    assembly="hg38",
    store_dir="results/methyl_store",
)

# Query a region around BRAF
df = ep.query.query_region(md.store, "chr7", 140_453_000, 140_500_000)

# Query specific samples only (samples is keyword-only)
df_sub = ep.query.query_region(
    md.store,
    "chr7",
    140_453_000,
    140_500_000,
    samples=["tumor_1", "normal_1"],
)
```

---

## `ep.query.query_regions`

Batch query over multiple genomic intervals. Iterates over the rows of `regions`, calling
`query_region()` for each interval and concatenating the results.

```python
ep.query.query_regions(
    store: str | Path,
    regions: pl.DataFrame,
    *,
    samples: Iterable[str] | None = None,
) -> pl.DataFrame
```

**Parameters**

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `store` | `str \| Path` | required | Path to a partitioned Parquet methylstore. |
| `regions` | `pl.DataFrame` | required | Polars DataFrame with at least columns `chrom`, `start`, `end`. Any extra columns are ignored. |
| `samples` | `Iterable[str] \| None` | `None` | Keyword-only subset of sample IDs (`None` = all samples). |

**Returns**

A Polars DataFrame with the same 7 columns as `query_region()`, plus:

| Column | Polars Type | Description |
|--------|-------------|-------------|
| `region_id` | `Int32` | Always the 0-based row index of the matching row in `regions`. |

**Example**

```python
import polars as pl
import epykit as ep

md = ep.load("results/my_analysis")

regions = pl.DataFrame({
    "chrom": ["chr7", "chr17", "chr1"],
    "start": [140_453_000, 7_571_000, 11_166_000],
    "end":   [140_500_000, 7_590_000, 11_195_000],
    "gene":  ["BRAF", "TP53", "MTOR"],  # extra columns are ignored by query_regions
})

df = ep.query.query_regions(md.store, regions, samples=["tumor_1", "normal_1"])
# region_id is 0, 1, 2 corresponding to row index in `regions`
print(df.group_by("region_id").len())

# Attach custom labels by joining on row index
labeled = df.join(
    regions.with_row_index("region_id").with_columns(pl.col("region_id").cast(pl.Int32)),
    on="region_id",
    how="left",
)
```

---

## `ep.query.query_sites`

Exact-position lookup returning rows at specified `(chrom, pos)` coordinates. Useful for
epigenetic clock CpGs, targeted validation panels, or checking specific loci from a
publication.

```python
ep.query.query_sites(
    store: str | Path,
    sites: pl.DataFrame,
    *,
    samples: Iterable[str] | None = None,
) -> pl.DataFrame
```

**Parameters**

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `store` | `str \| Path` | required | Path to a partitioned Parquet methylstore. |
| `sites` | `pl.DataFrame` | required | Polars DataFrame with required columns `chrom` and `pos`. |
| `samples` | `Iterable[str] \| None` | `None` | Keyword-only subset of sample IDs (`None` = all samples). |

**Returns**

A Polars DataFrame with the same 7-column schema as `query_region()`, sorted by
`["sample_id", "chrom", "pos"]`, restricted to exactly the requested positions.

**Example**

```python
import polars as pl
import epykit as ep

md = ep.load("results/my_analysis")

clock_sites = pl.DataFrame({
    "chrom": ["chr1", "chr2", "chr6", "chr11"],
    "pos":   [15_865_264, 107_050_538, 11_044_894, 67_418_096],
})

df = ep.query.query_sites(md.store, clock_sites)
```

---

## Use Cases

### Targeted validation

```python
published_sites = pl.read_csv("published_dmcs.csv")  # columns: chrom, pos
df = ep.query.query_sites(md.store, published_sites)
```

### Per-region mean beta

```python
df = ep.query.query_regions(md.store, promoter_regions, samples=["tumor_1", "normal_1"])
means = df.group_by(["region_id", "sample_id"]).agg(pl.col("beta").mean())
```

### Lightweight lookup without loading `MethylData`

```python
df = ep.query.query_region(
    "results/methyl_store/.cache/filtered",
    "chr7",
    140_453_000,
    140_500_000,
)
```

---

## Performance Notes

- **Partition pruning**: Every query reads only `sample=<id>/chrom=<chrom>/part-0.parquet`,
  skipping all other chromosomes in $O(1)$.
- **Row-group pruning**: Polars predicate pushdown filters `pos` against Parquet row-group
  min/max statistics. Stores converted with a smaller `row_group_size` (e.g. `10_000` vs.
  the default `1_000_000`) yield faster single-locus lookups.
- **Per-chromosome grouping**: `query_sites()` groups requested positions by chromosome and
  pre-filters on `[min(pos), max(pos) + 1)` so each `(sample, chrom)` partition is opened
  at most once. `query_regions()` iterates over input rows calling `query_region()` for
  each interval.
