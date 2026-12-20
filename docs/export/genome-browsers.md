# Genome Browser Exports

Export per-sample methylation tracks and differential methylation calls for visualization
in IGV, the UCSC Genome Browser, or JBrowse. All writers stream chromosome-by-chromosome
where applicable so peak memory stays $O(\text{largest chromosome})$, and every function is
available both on the top-level `ep` module and as a method on `MethylData`.

---

## `ep.to_bedgraph`

Write a single sample's methylation beta, coverage, or methylated count as a 4-column
BedGraph (`chrom`, `start`, `end`, `value`; 0-based half-open 1 bp intervals `end = start + 1`)
preceded by a UCSC `track type=bedGraph` header line.

```python
ep.to_bedgraph(
    md: MethylData,
    sample: str,
    output: str,
    *,
    value: Literal["beta", "coverage", "N_meth"] = "beta",
) -> str
```

**Parameters**

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `md` | `MethylData` | required | `MethylData` object whose store will be streamed. |
| `sample` | `str` | required | Sample ID (must appear in `md.obs["sample_id"]`). |
| `output` | `str` | required | Output file path (parent directories created if needed). |
| `value` | `"beta" \| "coverage" \| "N_meth"` | `"beta"` | Keyword-only value to emit. `"beta"` (`N_meth / coverage` in `[0, 1]`, excluding `coverage == 0`), `"coverage"`, or `"N_meth"`. |

Returns the resolved absolute path of the written file.

**Example**

```python
import epykit as ep

md = ep.load("results/full_analysis")

# Export beta values for one sample
ep.to_bedgraph(md, sample="tumor_1", output="tracks/tumor_1_beta.bedgraph")

# Export coverage or methylated-read tracks
md.to_bedgraph("tumor_1", "tracks/tumor_1_cov.bedgraph", value="coverage")
ep.to_bedgraph(md, "tumor_1", "tracks/tumor_1_meth.bedgraph", value="N_meth")
```

---

## `ep.to_bigwig`

Write a single sample's `beta`, `coverage`, or `N_meth` track as a compressed, indexed
BigWig file.

```python
ep.to_bigwig(
    md: MethylData,
    sample: str,
    output: str,
    *,
    value: Literal["beta", "coverage", "N_meth"] = "beta",
    chrom_sizes: dict[str, int] | None = None,
) -> str
```

**Parameters**

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `md` | `MethylData` | required | `MethylData` object whose store will be streamed. |
| `sample` | `str` | required | Sample ID (must appear in `md.obs["sample_id"]`). |
| `output` | `str` | required | Output `.bw` file path. |
| `value` | `"beta" \| "coverage" \| "N_meth"` | `"beta"` | Keyword-only value to emit (`"beta"`, `"coverage"`, or `"N_meth"`). |
| `chrom_sizes` | `dict[str, int] \| None` | `None` | Keyword-only mapping `{chrom: length}`. If `None`, sizes are inferred as `max(pos) + 1` per chromosome across `md.store`. |

**Installation**

Requires `pyBigWig`:

```bash
pip install 'epykit[export]'
```

!!! note "Platform support"
    `pyBigWig` does not provide a Windows wheel on PyPI. Use `ep.to_bedgraph()` on Windows.

**Example**

```python
import epykit as ep

md = ep.load("results/full_analysis")

# Auto-inferred chromosome sizes
ep.to_bigwig(md, sample="tumor_1", output="tracks/tumor_1_beta.bw")

# Explicit chromosome sizes + coverage track
chrom_sizes = {"chr1": 248_956_422, "chr2": 242_193_529}
md.to_bigwig(
    "tumor_1",
    "tracks/tumor_1_cov.bw",
    value="coverage",
    chrom_sizes=chrom_sizes,
)
```

---

## `ep.dmcs_to_bed`

Export significant DMCs as a 6-column BED file (`chrom`, `start`, `end`, `name`, `score`,
`strand`) preceded by `track name=epykit_dmcs description="epykit DMC calls"`.

```python
ep.dmcs_to_bed(
    md: MethylData,
    output: str,
    *,
    alpha: float = 0.05,
    min_abs_diff: float = 0.0,
    test: str | None = None,
) -> str
```

**Parameters**

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `md` | `MethylData` | required | `MethylData` with DMC results from `ep.tl.dmc()`. |
| `output` | `str` | required | Output `.bed` file path. |
| `alpha` | `float` | `0.05` | Keyword-only `qvalue` (or `pvalue` if no `qvalue` column) significance threshold (`< alpha`). |
| `min_abs_diff` | `float` | `0.0` | Keyword-only minimum `abs(meth_diff)` threshold (`>= min_abs_diff`). |
| `test` | `str \| None` | `None` | Keyword-only DMC test backend name (e.g. `"lr"`, `"glm"`). `None` uses the most recent DMC run. |

**BED6 Columns**

- `chrom`, `start` (`pos`), `end` (`pos + 1`) -- 0-based half-open 1 bp interval.
- `name` -- `"dmc_1"`, `"dmc_2"`, ... in sorted `(chrom, pos)` order.
- `score` -- `int(max(0, min(1000, 1000 * (1 - q))))` where `q` is `qvalue` (or `pvalue`),
  clipped to `[0, 1000]`.
- `strand` -- `"+"` if `meth_diff > 0` (hypermethylated), `"-"` otherwise (hypomethylated),
  allowing IGV to color directions distinctly.

**Example**

```python
ep.dmcs_to_bed(md, output="tracks/dmcs.bed")
ep.dmcs_to_bed(md, output="tracks/dmcs_strict.bed", alpha=0.01, min_abs_diff=0.2)
```

---

## `ep.dmrs_to_bed`

Export DMR calls (`md.uns["dmr"]`) as a 6-column BED file preceded by
`track name=epykit_dmrs description="epykit DMR calls"`.

```python
ep.dmrs_to_bed(md: MethylData, output: str) -> str
```

**Parameters**

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `md` | `MethylData` | required | `MethylData` with DMR results from `ep.tl.dmr()`. |
| `output` | `str` | required | Output `.bed` file path. |

**BED6 Columns**

- `chrom`, `start`, `end` -- sorted by `(chrom, start)`.
- `name` -- `"dmr_1"`, `"dmr_2"`, ... in sorted genomic order.
- `score` -- `int(max(0, min(1000, -100 * log10(q))))` using `qvalue` (or
  `combined_qvalue`, or `combined_pvalue`), clipped to `[0, 1000]` (`0` if unavailable).
- `strand` -- `"+"` for `hyper`, `"-"` for `hypo`, `"."` for `mixed` (falls back to the
  sign of `meth_diff` / `mean_meth_diff` when `dmr_type` is absent).

**Example**

```python
ep.dmrs_to_bed(md, output="tracks/dmrs.bed")
```

---

## Typical Workflow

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
ep.pp.set_unite_type(md, type="union")

ep.tl.dmc(md, min_samples_treatment=2, min_samples_control=2)
ep.tl.dmr(md, method="regional_gls")

# Per-sample BedGraph tracks
for sample in md.obs.get_column("sample_id").to_list():
    ep.to_bedgraph(md, sample=sample, output=f"tracks/{sample}.bedgraph")

# Differential calls as BED6
ep.dmcs_to_bed(md, output="tracks/dmcs.bed", alpha=0.05, min_abs_diff=0.1)
ep.dmrs_to_bed(md, output="tracks/dmrs.bed")
```
