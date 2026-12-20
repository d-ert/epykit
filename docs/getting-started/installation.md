# Installation

## Requirements

- Python `>= 3.10` (tested on Python 3.10–3.13).
- A C compiler is **not** required for the core install; all heavy lifting uses pre-built wheels (`polars`, `numba`, `pyarrow`).

## Core dependencies

The base install pulls in:

| Package | Version | Purpose |
|---------|---------|---------|
| `polars` | `>=1.0,<2` | DataFrame engine (streaming CSV scans, lazy Parquet predicate pushdown) |
| `pyarrow` | `>=11.0.0` | Parquet I/O and row-group metadata |
| `numpy` | `>=1.23,<3` | Numeric arrays |
| `scipy` | `>=1.11` | Statistical distributions and tests |
| `numba` | `>=0.60` | JIT-compiled inner loops (ingestion dyad merging, regional GLS, smoothing) |
| `bioframe` | `>=0.7` | Genomic interval operations (annotation, blacklists) |
| `pandas` | `>=2.0` | Interop with `bioframe` and `statsmodels` |
| `pyfaidx` | `>=0.7` | Indexed FASTA random access (strand inference) |
| `statsmodels` | `>=0.14` | Multiple-testing correction and statistical helpers |
| `patsy` | `>=0.5` | Design-matrix formula language for covariate contrasts |
| `psutil` | `>=7.2.2` | Memory-aware scheduling |
| `matplotlib` | `>=3.9.4` | Static plotting backend |
| `seaborn` | `>=0.13.2` | Statistical plot themes and heatmaps |
| `scikit-learn` | `>=1.6.1` | PCA and preprocessing utilities |

## Install from source

With [uv](https://docs.astral.sh/uv/) (recommended):

```bash
uv pip install -e .
```

Or with `pip`:

```bash
pip install -e .
```

## Optional extras

Install extras with bracket syntax, e.g. `pip install -e ".[report,export]"`:

| Extra | Packages | Purpose |
|-------|----------|---------|
| `report` | `jinja2>=3.1`, `plotly>=5.20` | Interactive HTML reports (`md.report()`, `epykit report`) |
| `export` | `pyBigWig>=0.3.22` (Linux/macOS only) | BigWig track export (`md.to_bigwig()`, `epykit export bigwig`) |
| `distributed` | `dask[distributed]>=2024.1` | Distributed per-chromosome compute via Dask (`backend="dask"`) |
| `ray` | `ray>=2.9` | Distributed per-chromosome compute via Ray (`backend="ray"`) |
| `qc` | `diptest` | Optional Hartigan dip-test support for QC checks |
| `parallel` | `joblib>=1.3` | Process-based permutation parallelism (`perm_n_jobs`) |
| `all` | `report` + `export` + `distributed` + `qc` + `parallel` | Full optional feature set (excludes `ray`) |

To install the standard full extra bundle:

```bash
uv pip install -e ".[all]"
```

To install `ep.pl.umap()` support, install `umap-learn` separately (`pip install umap-learn`).

### Development & documentation groups

Contributor tools (`pytest`, `pytest-cov`, `mypy`, `ruff`) and docs tooling (`mkdocs`, `mkdocs-material`) live in PEP 735 `[dependency-groups]`, not in user extras:

```bash
# Install dev group + all optional extras with uv
uv sync --group dev --extra all

# Or with pip >= 25.1
pip install -e . --group dev

# Build documentation strictly
uv run --only-group docs mkdocs build --strict
```

!!! note "Platform notes"
    - **`pyBigWig` on Windows**: `pyBigWig` does not ship Windows wheels, so the `export` extra skips it on `win32`. BedGraph and BED6 exports (`to_bedgraph`, `dmcs_to_bed`, `dmrs_to_bed`) work on all platforms with no extra dependencies.
    - **Read-only HPC / containers**: On locked-down HPC clusters or Singularity/Apptainer containers where both `site-packages` and `$HOME` are read-only, epykit automatically redirects `NUMBA_CACHE_DIR` to a writable tempdir (`$TMPDIR` / `$SLURM_TMPDIR`) at import time (and falls back to in-memory JIT if no writable directory exists). You can also redirect all transient staging files with `ep.set_tmp_dir("/scratch/tmp")`.

## CLI

Installing epykit registers the `epykit` console script:

```bash
epykit --help
```

See the [CLI reference](../cli/index.md) for all subcommands and options.

## Verify installation

```python
import epykit as ep
print(ep.__version__)
```
