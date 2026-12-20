# Smoothing

`ep.pp.smooth()` computes spatially smoothed per-sample beta values along each chromosome
and writes them to a sidecar Parquet store (`<analysis_root>/.cache/smoothed` or
`<md.store>_smoothed`), recording the location in `md.uns["smooth_path"]` and parameters in
`md.uns["smooth_params"]`. It leaves `md.store` (the raw/filtered read counts) untouched.

## Function Signature

```python
ep.pp.smooth(
    md: MethylData,
    *,
    method: str = "gaussian",
    bandwidth: int = 1000,
    grid_resolution_bp: int | None = None,
    ns: int = 70,
    h_bp: int = 1000,
    degree: int = 2,
    min_cpgs_for_smooth: int = 3,
) -> None
```

All options after `md` are **keyword-only**. `ep.pp.filter_coverage(md)` must be run first
(otherwise `ValueError` is raised).

## Parameters

### Common parameters

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `md` | `MethylData` | required | Filtered `MethylData` object (`md._filtered` must be `True`). |
| `method` | `str` | `"gaussian"` | Smoothing backend: `"gaussian"` or `"bsmooth"`. |

### Gaussian-only parameters (`method="gaussian"`)

Ignored when `method="bsmooth"`.

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `bandwidth` | `int` | `1000` | Gaussian kernel standard deviation ($\sigma$) in base pairs. Larger values produce smoother curves. |
| `grid_resolution_bp` | `int \| None` | `None` | Spacing of the regular interpolation grid in base pairs. Defaults to `max(1, bandwidth // 20)`. |

### BSmooth-only parameters (`method="bsmooth"`)

Ignored when `method="gaussian"`.

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `ns` | `int` | `70` | Target number of CpGs per local window (Hansen et al. 2012 default: `70`). Must be `>= 2`. |
| `h_bp` | `int` | `1000` | Minimum half-window width in base pairs (Hansen et al. 2012 default: `1000`). Must be `> 0`. |
| `degree` | `int` | `2` | Local-polynomial degree: `2` (canonical quadratic BSmooth fit) or `1` (faster linear fallback). |
| `min_cpgs_for_smooth` | `int` | `3` | Fall back to raw `beta` when fewer than this many valid neighbors contribute positive weight. |

## Methods

### Gaussian kernel smoothing (`method="gaussian"`, default)

```python
ep.pp.smooth(md, method="gaussian", bandwidth=1000)
```

Projects per-chromosome raw beta values and coverage weights onto a regular genomic grid
(`grid_resolution_bp`), applies `scipy.ndimage.gaussian_filter1d` to the coverage-weighted
numerator and denominator separately, and interpolates back to each CpG position. Runs in
$O(G)$ time per chromosome (where $G$ is grid length), making it a fast BSmooth
approximation for visualization and exploratory work.

### BSmooth local weighted polynomial regression (`method="bsmooth"`)

```python
ep.pp.smooth(md, method="bsmooth", ns=70, h_bp=1000, degree=2, min_cpgs_for_smooth=3)
```

Implements the spec-faithful **BSmooth** algorithm (Hansen et al., 2012): for each CpG,
fits a **local weighted polynomial regression** (NOT B-splines) over neighboring CpGs with:

- **Adaptive half-window**: $h_i = \max(\text{distance to } n_s\text{-th nearest CpG},\; h_{\text{bp}})$,
  widening in CpG-sparse regions and floored at `h_bp` in dense CpG islands.
- **Tricube × coverage weights**:
  $w_j = \bigl(1 - (|x_j - x_i| / h_i)^3\bigr)^3 \cdot N_j$.
- **Polynomial fit**: degree `2` (quadratic) or `1` (linear); the smoothed beta is the
  fitted intercept at $x_i$, clipped to $[0, 1]$.

The inner loop is compiled with Numba (`@njit`), matching Bioconductor `bsseq` / DSS
behavior while staying fast on whole-genome data.

## Output Store Schema

Smoothed partitions are written to `<analysis_root>/.cache/smoothed/sample=<id>/chrom=<c>/part-0.parquet`
with columns:

| Column | Type | Description |
|--------|------|-------------|
| `chrom` | `Utf8` | Chromosome name |
| `pos` | `Int32` | 0-based CpG coordinate |
| `sample` | `Utf8` | Sample identifier |
| `beta_raw` | `Float32` | Unsmoothed `N_meth / coverage` |
| `beta_smooth` | `Float32` | Smoothed beta value in `[0, 1]` |

## Interaction with `ep.tl.dmc()`

- By default (`use_smoothed=False`, `smoothing=False`), `ep.tl.dmc(md)` operates on raw
  counts in `md.store` and does **not** read `md.uns["smooth_path"]`.
- Passing **`ep.tl.dmc(md, use_smoothed=True)`** *does* consume the `ep.pp.smooth()` output:
  it builds pseudo-counts $N_{\text{meth}}' = \text{round}(\beta_{\text{smooth}} \cdot \text{coverage})$
  and stores results under `md.varm["dmc_<test>_smoothed"]`.
- **Recommended for DSS-style smoothed DMC calling**: prefer
  **`ep.tl.dmc(md, smoothing=True, smoothing_span_bp=500)`** on the `lr` engine instead of
  `pp.smooth()` + `use_smoothed=True`. `use_smoothed=True` replaces every CpG's counts with
  the heavily regularised curve (which can wash out sharp local signals at `ns=70, h_bp=1000`),
  whereas `tl.dmc(smoothing=True)` applies DSS-style local box count smoothing directly
  within the `lr` engine without an intermediate smoothed store.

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
ep.pp.set_unite_type(md, type="union")

# Fast Gaussian smoothing for visualization
ep.pp.smooth(md, method="gaussian", bandwidth=1000)

# Spec-faithful BSmooth local-polynomial smoothing
ep.pp.smooth(md, method="bsmooth", ns=70, h_bp=1000, degree=2)

# Optional: feed smoothed betas into DMC via pseudo-counts
ep.tl.dmc(md, use_smoothed=True)
```

## Choosing a Method

| Scenario | Recommended Option |
|----------|-------------------|
| Quick visualization of regional methylation profiles | `ep.pp.smooth(md, method="gaussian", bandwidth=1000)` |
| Faithful Hansen et al. (2012) smoothed profiles | `ep.pp.smooth(md, method="bsmooth", ns=70, h_bp=1000, degree=2)` |
| DSS-style smoothed DMC calling | `ep.tl.dmc(md, smoothing=True, smoothing_span_bp=500)` (no `pp.smooth` needed) |

## Next Steps

See [Aggregate Regions](aggregate-regions.md) for collapsing CpGs into custom BED regions,
or proceed to [DMC Calling](../analysis/dmc.md).
