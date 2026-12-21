# Analysis Overview

The `ep.tl.*` namespace contains all analysis tools in epykit. Functions operate
on a `MethylData` object and store results in `md.obs`, `md.varm`, or `md.uns`
depending on the output type (except `diagnose_dmr_calling()`, which returns a
diagnostic dictionary).

## Analysis Functions

| Function | Description |
|----------|-------------|
| [`tl.qc()`](qc.md) | Per-sample QC metrics (global methylation, coverage uniformity, opt-in clinical checks) |
| [`tl.dmc()`](dmc.md) | Per-CpG differential methylation calling |
| [`tl.dmr()`](dmr.md) | Differentially methylated region calling (`regional_gls` default, plus `chain_merge`, `tile`, `sliding_window`) |
| [`tl.diagnose_dmr_calling()`](dmr.md#dmr-calling-diagnostics) | Classify missed reference DMRs into actionable root-cause buckets |
| [`tl.annotate()`](annotate.md) | Gene-feature and CpG-island annotation for DMCs and DMRs |
| [`tl.asm()`](longread.md#haplotype-resolved-asm-calling-eptlasm) | Haplotype-resolved Allele-Specific Methylation (ASM) calling from phased ONT/PacBio data |
| [`tl.compare_5mc_5hmc()`](longread.md#joint-5mc-5hmc-analysis) | Decompose DMRs into 5mC vs 5hmC shifts (including reciprocal TET oxidation) |

## Typical Pipeline

```
QC  -->  DMR (regional_gls / tile)  -->  annotate
     \-> DMC  -->  DMR (chain_merge / sliding_window)  -->  annotate
```

1. **QC** -- Assess data quality (global methylation, coverage breadth,
   optional conversion rate and clinical checks).
2. **DMC** -- Identify individual CpG sites with significant methylation
   differences between groups (or across multi-group / covariate designs).
3. **DMR** -- Identify differentially methylated regions. The default caller
   (`method="regional_gls"`) and `method="tile"` operate directly on `md.store`
   without requiring a prior `ep.tl.dmc()` call; DMC-derived callers
   (`method="chain_merge"` and `method="sliding_window"`) consume the DMC table
   or streaming `DMCStore`.
4. **Annotate** -- Map DMCs and DMRs to gene features (promoters, UTRs, exons,
   introns, TTS, noncoding, intergenic) and CpG-island context (island, shore,
   shelf, open-sea).

```python
import epykit as ep

md = ep.read_bismark(
    "samples.csv",
    treatment_group="tumor",
    control_group="normal",
    assembly="hg38",
)
ep.pp.filter_coverage(md)
ep.pp.set_unite_type(md)

ep.tl.qc(md)
ep.tl.dmc(md)
ep.tl.dmr(md)  # default: regional_gls (operates directly on md.store)
ep.tl.annotate(md, gtf="gencode.v44.gtf.gz")
```

## Where Results Are Stored

| Result | Location | Type |
|--------|----------|------|
| Per-sample QC summary | `md.obs` | Polars DataFrame |
| Global methylation report | `md.uns["qc_global_methylation"]` | Polars DataFrame |
| Coverage uniformity report | `md.uns["qc_coverage_uniformity"]` | Polars DataFrame |
| Sex check results (opt-in) | `md.uns["qc_sex_check"]` | Polars DataFrame |
| Sample correlations (opt-in) | `md.uns["qc_sample_correlation"]` | Polars DataFrame |
| DMC table | `md.varm["dmc_<test>"]` (shortcut: `md.dmc`) | Polars DataFrame |
| Annotated DMC table | `md.varm["dmc_<test>_annotated"]` | Polars DataFrame |
| DMC run metadata & store path | `md.uns["dmc"]` | dict |
| Filtered DMR calls | `md.uns["dmr"]` | Polars DataFrame |
| All `regional_gls` candidate regions | `md.uns["dmr_candidates"]` | Polars DataFrame |
| DMR parameters & provenance | `md.uns["dmr_params"]` | dict |
| Annotation metadata | `md.uns["annotation"]` | dict |
| Long-read bedMethyl QC summary | `md.uns["longread_qc"]` | Polars DataFrame |
| ASM consensus / per-donor regions | `md.uns["asm"]`, `md.uns["asm_per_donor"]` | Polars DataFrame |
| Joint 5mC vs 5hmC comparison | `md_5mc.uns["dmr_5mc_5hmc"]` | Polars DataFrame |
