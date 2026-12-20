<p align="center">
  <img src="docs/assets/logo.png" alt="epykit logo" width="340">
</p>

<p align="center">
  <strong>A Python-native WGBS methylation analysis pipeline.</strong><br>
  Bismark / MethylDackel / combined-strand BED → DMC → DMR → annotation → shareable HTML reports,<br>
  over a streaming, chromosome-partitioned Parquet methylstore.
</p>

<p align="center">
  <img src="https://img.shields.io/badge/version-1.0.0-success" alt="version 1.0.0">
  <img src="https://img.shields.io/badge/python-3.10%E2%80%933.13-blue" alt="Python 3.10–3.13">
  <a href="LICENSE"><img src="https://img.shields.io/badge/license-AGPL--3.0-blue.svg" alt="License: AGPL-3.0"></a>
  <a href="https://d-ert.github.io/epykit/"><img src="https://img.shields.io/badge/docs-d--ert.github.io-informational" alt="Documentation"></a>
</p>

<p align="center">
  <a href="https://d-ert.github.io/epykit/">Documentation</a> ·
  <a href="CHANGELOG.md">Changelog</a>
</p>

---

**Fast, laptop-friendly whole-genome bisulfite sequencing (WGBS) methylation analysis in Python.**

Analyze full human WGBS cohorts—from raw `.cov.gz` files to 23M+ CpG differential tests, spatially calibrated DMRs, gene/CpG-island annotations, publication figures, and interactive HTML reports—in minutes and under 6 GB RAM.

## Highlights

- **Streaming Parquet ingestion** — chromosome-by-chromosome Polars batch streaming, Numba-accelerated CpG dyad merging, bounded auto-parallel multi-sample conversion (`n_jobs`), and per-sample cache manifests.
- **Zero-index random access** — Hive-partitioned Parquet (`sample=*/chrom=*`) with row-group statistics enables millisecond locus queries (`ep.query.*`) without tabix indexes.
- **Statistically grounded DMC & DMR engines** — quasi-binomial LR with Smyth empirical-Bayes dispersion moderation (`lr`), covariate/multi-group IRLS `glm` via patsy formulas, and `regional_gls` (default DMR caller with analytical donor-REML spatial covariance and balanced permutation FDR).
- **24 built-in plots & HTML reports** — volcano, MA, Manhattan, PCA, UMAP, karyogram, TSS/gene-body metaplots, DMR summaries, a mosaic `figure_grid` composer, and self-contained MultiQC-style HTML reports.
- **Python API + CLI** — Scanpy-style namespaces (`ep.pp.*`, `ep.tl.*`, `ep.pl.*`, `ep.query.*`) alongside the `epykit` command-line tool.

## Performance Benchmark

End-to-end run on **GSE263850** (6 human hg38 WGBS samples, 3 vs 3, **1.01 GB** compressed `.cov.gz` / **~5.0 GB** uncompressed, **142.9M** CpG records, `canonical_only=True`) on an **Apple Silicon laptop (10 CPU cores, 16 GB RAM)**, with peak RSS sampled every 50 ms:

| Stage | Wall Time | Peak RAM (RSS) | Effective CPU | Output |
|---|---:|---:|---:|---|
| `ep.read_bismark()` *(6 samples, auto `n_jobs`)* | **5.6 s** | 2.10 GB | 8.8 / 10 cores | 142.9M CpG rows → Parquet |
| `ep.read_bismark()` *(cached rerun)* | **0.02 s** | — | — | Instant manifest reuse |
| `ep.pp.filter_coverage(md, lo_count=10)` | **7.2 s** | 1.42 GB | 3.4 / 10 cores | Per-sample `≥10×`, `≤99.9%` |
| `ep.tl.qc(md)` | **0.8 s** | 1.62 GB | 5.0 / 10 cores | Global β, coverage, outlier QC |
| `ep.tl.dmc(md)` *(`test="lr"`, default)* | **3m 04s** | 4.49 GB | 1.2 / 10 cores | 23.56M CpGs tested (206,151 `q < 0.05`) |
| `ep.tl.dmr(md)` *(`regional_gls`, 20 perms)* | **35.3 s** | 5.63 GB* | 5.5 / 10 cores | 185,216 candidates → 1,218 DMRs |
| `ep.query.query_region()` *(50 kb locus)* | **13.5 ms** | — | — | 4,207 rows across 6 samples |
| **Total end-to-end (raw `.cov.gz` → DMCs + DMRs)** | **3m 53s** | **5.63 GB** | — | Complete 6-sample hg38 study |

*\*Peak RAM during `tl.dmr` includes the already-materialized 23.56M-row `md.dmc` table retained in memory in the same session. Because `regional_gls` reads directly from `md.store` (no prior `tl.dmc` required), a DMR-only workflow completes from raw `.cov.gz` in ~50 seconds with lower memory, and `ep.tl.dmc(md, materialize=False)` keeps DMC results streamed on disk.*

## Install

Requires Python 3.10 or newer. With [uv](https://docs.astral.sh/uv/):

```bash
uv pip install -e .
```

To include optional features (interactive HTML reports, BigWig export, Dask distributed compute, dip-test QC, and joblib parallelism — everything except Ray):

```bash
uv pip install -e ".[all]"
```

Or with `pip`:

```bash
pip install -e .
```

See the [installation guide](https://d-ert.github.io/epykit/getting-started/installation/) for individual extras (`report`, `export`, `distributed`, `ray`, `qc`, `parallel`) and HPC/container notes.

## Quick start

Create a CSV samplesheet with one row per sample:

```csv
sample_id,group,path
ctrl_1,control,data/ctrl_1.bismark.cov.gz
ctrl_2,control,data/ctrl_2.bismark.cov.gz
case_1,case,data/case_1.bismark.cov.gz
case_2,case,data/case_2.bismark.cov.gz
```

Run a complete analysis in Python:

```python
import epykit as ep

md = ep.read_bismark(
    "samplesheet.csv",
    treatment_group="case",
    control_group="control",
    assembly="hg38",
    store_dir="methyl_store",
    canonical_only=True,
)

ep.pp.filter_coverage(md, lo_count=10)
ep.tl.qc(md)
ep.tl.dmc(md)
ep.tl.dmr(md)
ep.tl.annotate(md, gtf="gencode.v44.annotation.gtf.gz")

md.save("methyl_store/results/analysis")
md.report("methylation_report.html")
```

Results are auto-emitted as TSV files under `methyl_store/results/` by default. Explore results with `ep.pl.volcano(md)`, `ep.pl.pca(md)`, `ep.pl.dmr_heatmap(md)`, or query specific loci directly with `ep.query.query_region(md.store, "chr7", 140_450_000, 140_500_000)`.

## Command line

The `epykit` CLI mirrors the core workflow for shell scripts and HPC pipelines:

```bash
epykit --help
epykit convert --help
epykit dmr --help
```

Available subcommands: `convert`, `filter`, `summary`, `dmc`, `dmr`, `annotate`, `qc-report`, `smooth`, `report`, `aggregate-regions`, and `export`.

## Learn more

- [Full documentation and guides](https://d-ert.github.io/epykit/)
- [Changelog](CHANGELOG.md)

## License

[AGPL-3.0-or-later](LICENSE).
