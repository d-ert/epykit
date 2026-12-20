# Normalize Coverage

`ep.pp.normalize_coverage()` computes a per-sample coverage scaling factor so all samples
share a common central coverage (median or mean), rescales integer read counts, and writes
a normalized store to `<analysis_root>/.cache/normalized` (or `<md.store>_normalized`).

!!! warning "Optional step -- generally skip before per-CpG `tl.dmc()`"
    `normalize_coverage()` rescales `N_meth` and `N_unmeth` by a per-sample factor and
    rounds back to integers, which **fabricates or discards reads**: a shallower sample
    (`factor > 1`) has its counts scaled *up*, inflating the apparent precision seen by
    binomial / quasi-binomial count models (the same trade-off as `methylKit`'s
    `normalizeCoverage`).

    - **Skip for per-CpG `ep.tl.dmc()`**: the default `lr` and `glm` engines already weight
      by coverage and are little affected by sequencing-depth imbalance.
    - **Use when needed for `ep.tl.dmr(method="tile")`**: pooled-count tile tests can be
      dominated by deeper-sequenced samples, so normalizing between `filter_coverage()` and
      tile aggregation removes that depth bias.

## Function Signature

```python
ep.pp.normalize_coverage(md: MethylData, method: str = "median") -> None
```

## Parameters

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `md` | `MethylData` | required | `MethylData` object that has already been filtered with `ep.pp.filter_coverage()` (raises `ValueError` otherwise). |
| `method` | `str` | `"median"` | Central coverage statistic to align: `"median"` (default, robust to heavy tails) or `"mean"`. |

## How It Works

1. **Cohort cache check** -- Reads `.epykit_normalize_manifest.json` in the output
   directory; if all upstream sample signatures and `method` match, the cached normalized
   store is reused without recomputing.
2. **Pass 1 (per-sample central coverage)** -- Scans only the `coverage` column per sample
   and computes each sample's central statistic, then derives the cohort target and scaling
   factor $s_i$:
   - **`method="median"`**:
     $\text{target} = \text{median}_j(\text{median}(\text{cov}_j))$,
     $s_i = \text{target} / \text{median}(\text{cov}_i)$
   - **`method="mean"`**:
     $\text{target} = \text{mean}_j(\text{mean}(\text{cov}_j))$,
     $s_i = \text{target} / \text{mean}(\text{cov}_i)$
3. **Pass 2 (rescale counts and rebuild coverage)** -- For each sample and chromosome:
   - Computes original unmethylated counts `coverage - N_meth`.
   - Scales both `N_meth` and `N_unmeth` by $s_i$ and rounds to `Int32`.
   - Rebuilds `coverage = N_meth + N_unmeth` (`Int32`) so the store invariant holds exactly
     after rounding.
   - Writes Zstd-compressed `part-0.parquet` partitions.
4. **Update `MethylData`** -- Repoints `md.store` to the normalized store, records
   `md.uns["normalize"] = {"method": method, "factors": factors}`, sets
   `md.uns["n_sites_normalized"]`, and appends `"normalized"` to `md.uns["_store_history"]`.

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

# Step 1: Filter first (required before normalize_coverage)
ep.pp.filter_coverage(md, lo_count=10, hi_perc=99.9)

# Step 2: Optional normalization (recommended primarily before tile-based DMR calling)
ep.pp.normalize_coverage(md, method="median")

# Inspect per-sample scaling factors
print(md.uns["normalize"]["factors"])

# Step 3: Set unite strategy and run tile DMRs
ep.pp.set_unite_type(md, type="union")
ep.tl.dmr(md, method="tile")
```

## Choosing a Method

| Scenario | Recommended Method |
|----------|-------------------|
| General WGBS with variable depth / heavy upper tail | `"median"` (default) |
| Uniform-depth targeted sequencing | `"median"` or `"mean"` |

## Call Order

Always call `normalize_coverage()` **after** `filter_coverage()` (required; raises
`ValueError` otherwise) and **before** `set_unite_type()` (calling after `set_unite_type()`
logs a warning):

```python
ep.pp.filter_coverage(md)       # Required first
ep.pp.normalize_coverage(md)    # Optional
ep.pp.set_unite_type(md)        # State marker for downstream DMC/DMR
```

## Next Steps

Proceed to [Unite Sites (`set_unite_type`)](unite.md).
