# Tabular Exports (TSV / CSV)

Every result table epykit produces -- DMCs, DMRs, and the per-sample QC summary -- can be
written to a plain-text **TSV** (or CSV) for opening in Excel, R, or pandas. There are
three ways to write them, from most automatic to most explicit.

!!! tip "Why TSV by default?"
    epykit writes **tab-delimited** files by default (matching BED, GTF, VCF, and
    bedGraph conventions) because gene symbols and annotation fields can contain commas.
    Any path ending in `.csv` (case-insensitive) automatically switches to comma-delimited
    output.

## 1. Auto-emit from the analysis call

`ep.tl.dmc()`, `ep.tl.dmr()`, and `ep.tl.annotate()` write a TSV to
`<analysis_root>/results/` automatically when `md.analysis_root` is set:

```python
import epykit as ep

md = ep.read_bismark(
    "samplesheet.csv",
    treatment_group="tumor",
    control_group="normal",
    assembly="hg38",
    store_dir="methyl_store",   # sets md.analysis_root
)
ep.pp.filter_coverage(md, lo_count=10)
ep.pp.set_unite_type(md, type="union")

ep.tl.dmc(md, test="lr", min_samples_treatment=2, min_samples_control=2)
# -> methyl_store/results/dmc.significant.tsv

ep.tl.dmr(md)
# -> methyl_store/results/dmr.tsv

ep.tl.annotate(md, gtf="gencode.v44.gtf.gz")
# -> methyl_store/results/dmc_annotated.tsv
```

Control auto-emit per call with `tsv=`:

| `tsv=` value | Effect |
|--------------|--------|
| `None` *(default)* / `True` | Auto-emit to `<analysis_root>/results/<default_name>` |
| `False` | Do not write a TSV |
| `"path.tsv"` / `"path.csv"` | Write to that exact path (`.csv` suffix selects comma delimiter) |

For `ep.tl.dmc()` you can also pass:

| Argument | Default | Effect |
|----------|---------|--------|
| `tsv_full` | `False` | Also write the full (every tested CpG) table alongside the significant table |
| `tsv_alpha` | `0.05` | Significance threshold for the significant-only table |

Set `EPYKIT_NO_AUTO_TSV=1` in the environment to disable auto-emit globally.

!!! note "`ep.tl.qc()` is opt-in"
    `ep.tl.qc(md)` does not auto-emit by default; pass `tsv="qc.tsv"` to write `md.obs`
    immediately, or export everything at once via `md.export_tables()`.

!!! warning "`csv=` is deprecated"
    Legacy `csv=` / `csv_full=` / `csv_alpha=` keyword arguments still work through the
    same code path but emit a `DeprecationWarning` and will be removed in a future release.
    Use `tsv=` / `tsv_full=` / `tsv_alpha=`.

## 2. `md.export_tables()` / `ep.export_tables()` -- dump everything at once

Write whichever of the DMC, DMR, and QC tables exist on `md` in a single call (missing
tables are skipped silently):

```python
ep.export_tables(
    md: MethylData,
    out_dir: str,
    *,
    alpha: float = 0.05,
    full: bool = False,
    fmt: Literal["tsv", "csv"] = "tsv",
    dmc: bool = True,
    dmr: bool = True,
    qc: bool = True,
) -> dict[str, str]
```

The method `md.export_tables(out_dir, ...)` has the exact same keyword arguments:

```python
written = md.export_tables("results/tables")             # significant DMC + DMR + QC (.tsv)
written = md.export_tables("results/tables", full=True)  # + full DMC table
written = md.export_tables("results/tables", fmt="csv")  # comma-delimited .csv files
written = md.export_tables("results/tables", qc=False)   # skip QC table
```

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `out_dir` | `str` | required | Destination directory (created if absent). |
| `alpha` | `float` | `0.05` | Significance threshold for the significant DMC table. |
| `full` | `bool` | `False` | Also write the full (all-rows) DMC table alongside the significant one. |
| `fmt` | `"tsv" \| "csv"` | `"tsv"` | Output format and delimiter (`"tsv"` -> tab, `"csv"` -> comma). |
| `dmc` | `bool` | `True` | Export DMC table(s) if present. |
| `dmr` | `bool` | `True` | Export DMR table if present. |
| `qc` | `bool` | `True` | Export per-sample QC summary (`md.obs`) if non-empty. |

Files written (for each table present on `md`):

| Return Dict Key | Filename | Source |
|-----------------|----------|--------|
| `"dmc_significant"` | `<dmc_key>.significant.<ext>` | Significant DMCs (`qvalue < alpha`, or `qvalue_combined < alpha` when present) |
| `"dmc_full"` | `<dmc_key>.<ext>` | All rows of the resolved DMC table (only when `full=True`) |
| `"dmr"` | `dmr.<ext>` | Full DMR table (`md.uns["dmr"]`) |
| `"qc"` | `qc_summary.<ext>` | Per-sample metadata & QC summary (`md.obs`) |

Returns a `dict[str, str]` mapping each logical key above to its resolved absolute path.

!!! note "`full=True` on whole-genome data"
    The full DMC table contains every tested CpG (tens of millions of rows for human WGBS).
    Keep `full=False` (the default) unless you specifically need an unfiltered text dump.

## 3. Individual Writers (`epykit.export`)

For single-table exports with explicit control:

```python
from epykit import export

export.dmc_to_tsv(md, "dmc.tsv", alpha=0.05, full=False, test=None)
export.dmc_to_tsv(md, "dmc_all.tsv", full=True)
export.dmr_to_tsv(md, "dmr.tsv")
export.qc_to_tsv(md, "qc.tsv")
```

### Exact Signatures

```python
export.dmc_to_tsv(
    md: MethylData,
    path: str,
    *,
    alpha: float = 0.05,
    full: bool = False,
    test: str | None = None,
) -> str

export.dmr_to_tsv(md: MethylData, path: str) -> str

export.qc_to_tsv(md: MethylData, path: str) -> str
```

Behavior details:

- **`dmc_to_tsv()`** resolves `md.get_dmc(test=test, annotated=True)`, preferring the
  annotated table if present. When `full=False`, it filters and sorts on the highest
  available significance column in order: `qvalue_combined` -> `qvalue` ->
  `pvalue_combined` -> `pvalue`. When `full=True`, it sorts by `["chrom", "pos"]`.
- **Nested column flattening** -- All table writers automatically stringify Polars `List`
  columns (such as `all_overlapping_genes` and `all_overlapping_features`, joined with
  `"; "`) and JSON-encode `Struct` columns so annotated tables serialize cleanly to TSV/CSV.
- **Delimiter detection** -- Every writer derives the delimiter from the path suffix
  (`.csv` -> comma, anything else -> tab) and returns the resolved absolute path.

## From the CLI

`epykit dmc`, `epykit dmr`, `epykit annotate`, and `epykit qc-report` auto-emit sibling
TSVs next to their Parquet outputs by default:

```bash
epykit dmc --output dmc.parquet ...        # also writes dmc.significant.tsv
epykit dmr --output dmr.parquet ...        # also writes dmr.tsv
epykit annotate --output ann.parquet ...   # also writes ann.tsv
epykit qc-report --output-dir qc/ ...      # writes global_methylation.tsv & coverage_uniformity.tsv
```

| Flag / Environment Variable | Effect |
|-----------------------------|--------|
| `--tsv PATH` | Override sibling path (`.csv` suffix -> comma) |
| `--tsv-full` *(dmc)* | Also write the full unfiltered DMC table |
| `--tsv-alpha FLOAT` *(dmc)* | Significance threshold for the significant table (default `0.05`) |
| `--no-tsv` | Suppress sibling TSV auto-emit |
| `EPYKIT_NO_AUTO_TSV=1` | Suppress auto-emit globally |

The older `--csv*` flags and `EPYKIT_NO_AUTO_CSV` remain as deprecated aliases.
