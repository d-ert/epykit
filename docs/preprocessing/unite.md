# Unite Sites

`ep.pp.set_unite_type()` records how CpG sites should be aligned across samples during
downstream differential testing. Different samples often cover slightly different sets of
CpGs; this step chooses whether to test the union of sites or only the strict intersection.

It is a **metadata-only state marker**: it writes `md.uns["unite"] = {"type": type}` and
appends `"united"` to `md.uns["_store_history"]` without writing any Parquet files or
creating a `united/` directory. `ep.tl.dmc()` and `ep.tl.dmr(method="tile")` read this
marker and apply the join lazily per chromosome in $O(n_{\text{sites}})$ memory.

## Function Signature

```python
ep.pp.set_unite_type(md: MethylData, type: str = "union") -> None
```

## Parameters

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `md` | `MethylData` | required | The `MethylData` object to mark. |
| `type` | `str` | `"union"` | Site-alignment strategy: `"union"` or `"intersect"`. |

## Strategies

### Union (default)

```python
ep.pp.set_unite_type(md, type="union")
```

Includes every site covered in **at least one** sample. Pair `"union"` with
`min_samples_treatment` and `min_samples_control` in `ep.tl.dmc()` (for example, `>= 2`
per group) so sites covered in only a single sample per group are masked before FDR.

- **Advantages**: maximizes genome-wide CpG coverage, especially in larger cohorts or
  samples with uneven depth.
- **Trade-offs**: sample size varies slightly across sites.

### Intersect

```python
ep.pp.set_unite_type(md, type="intersect")
```

Retains only sites covered in **every** sample.

- **Advantages**: complete data at every tested site; uniform replicate counts across the
  genome.
- **Trade-offs**: can drop a large fraction of CpGs as cohort size increases or depth
  varies across samples.

## Usage

```python
import epykit as ep

md = ep.read_bismark(
    "samplesheet.csv",
    treatment_group="tumor",
    control_group="normal",
    assembly="hg38",
    store_dir="results/methyl_store",
)

ep.pp.filter_coverage(md, lo_count=10, hi_perc=99.9)

# Default: union, paired with per-group replicate guards in tl.dmc
ep.pp.set_unite_type(md, type="union")
ep.tl.dmc(md, min_samples_treatment=2, min_samples_control=2)

# Or strict intersection across all samples
ep.pp.set_unite_type(md, type="intersect")
ep.tl.dmc(md)
```

## Choosing a Strategy

| Scenario | Recommended Strategy |
|----------|---------------------|
| High-depth WGBS with uniform coverage | `"intersect"` |
| Variable depth or larger cohorts | `"union"` with `min_samples_treatment >= 2`, `min_samples_control >= 2` |
| Small cohort ($n = 2$--$3$ per group) | `"intersect"` or `"union"` with `min_samples_*=2` |

## Call Order

```python
ep.pp.filter_coverage(md)       # Step 1 (required)
# ep.pp.normalize_coverage(md)  # Optional (mainly for tile DMRs)
ep.pp.set_unite_type(md)        # Step 2 (state marker)
```

## Deprecated Alias: `ep.pp.unite`

In epykit 1.0, `ep.pp.unite()` was renamed to `ep.pp.set_unite_type()` to reflect that it
only records metadata in `md.uns["unite"]` rather than materializing a store. `ep.pp.unite()`
remains as a deprecated alias emitting `DeprecationWarning` through 1.x and is scheduled
for removal in 2.0.

```python
# Deprecated alias (emits DeprecationWarning; removed in 2.0)
ep.pp.unite(md, type="union")
```

## Next Steps

After setting the unite type, run differential analysis (`ep.tl.dmc(md)` / `ep.tl.dmr(md)`)
or explore optional preprocessing in [Smoothing](smooth.md) and
[Aggregate Regions](aggregate-regions.md).
