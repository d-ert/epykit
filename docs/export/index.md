# Export Overview

epykit exports methylation data and differential analysis results to plain-text tables,
genome browser tracks (IGV / UCSC / JBrowse), and self-contained interactive HTML reports.

## Export Functions

| Function | Target | Description |
|----------|--------|-------------|
| `md.export_tables()` / `ep.export_tables()` | TSV / CSV | Dump all available result tables (DMC / DMR / QC) in one call |
| `ep.export.dmc_to_tsv()` | TSV / CSV | DMC table (significant or full, with neighbour-combine & annotation support) |
| `ep.export.dmr_to_tsv()` | TSV / CSV | Full DMR table sorted by `(chrom, start)` |
| `ep.export.qc_to_tsv()` | TSV / CSV | Per-sample QC summary (`md.obs`) |
| `ep.to_bedgraph()` / `md.to_bedgraph()` | BedGraph | Per-sample `beta`, `coverage`, or `N_meth` track |
| `ep.to_bigwig()` / `md.to_bigwig()` | BigWig | Compressed, indexed per-sample BigWig track (requires `pyBigWig`) |
| `ep.dmcs_to_bed()` / `md.dmcs_to_bed()` | BED6 | Significant DMCs as 6-column BED |
| `ep.dmrs_to_bed()` / `md.dmrs_to_bed()` | BED6 | DMR calls as 6-column BED |
| `md.report()` / `ep.generate_report()` | HTML | Single-file interactive Plotly/MultiQC-style dashboard report |

The main analyses (`ep.tl.dmc`, `ep.tl.dmr`, `ep.tl.annotate`) also auto-emit a
human-readable TSV to `<analysis_root>/results/` by default (`tsv=False` to disable);
`ep.tl.qc` takes an opt-in `tsv=` path. See [Tabular Exports](tables.md).

## Quick Start

```python
import epykit as ep

md = ep.load("results/full_analysis")

# Result tables (DMC / DMR / QC) as TSV -- all at once...
md.export_tables("results/tables")
# ...or individually with fine-grained control
ep.export.dmc_to_tsv(md, "results/dmc.tsv", alpha=0.05)
ep.export.dmr_to_tsv(md, "results/dmr.tsv")
ep.export.qc_to_tsv(md, "results/qc.tsv")

# Genome browser tracks
ep.to_bedgraph(md, sample="tumor_1", output="tumor_1.bedgraph")
ep.to_bigwig(md, sample="tumor_1", output="tumor_1.bw")

# Differential calls as BED6
ep.dmcs_to_bed(md, output="dmcs.bed", alpha=0.05, min_abs_diff=0.1)
ep.dmrs_to_bed(md, output="dmrs.bed")

# Interactive HTML report
md.report("report.html")
```

## Optional Dependencies

BedGraph, BED6, and TSV/CSV exports work with the base install. BigWig and HTML reports
use optional dependency groups:

```bash
pip install 'epykit[export]'    # pyBigWig (BigWig export; Linux and macOS only)
pip install 'epykit[report]'    # jinja2, plotly (HTML report)
```

## Pages in This Section

- [Tabular Exports](tables.md) -- DMC / DMR / QC result tables as TSV / CSV
- [Genome Browser Exports](genome-browsers.md) -- BedGraph, BigWig, BED6
- [HTML Report](html-report.md) -- Interactive HTML dashboard report
