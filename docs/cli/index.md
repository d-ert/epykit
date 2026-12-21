# CLI Reference

The `epykit` command-line interface provides access to the core WGBS analysis pipeline
from the shell. It is installed as the `epykit` console script with the package.

```bash
epykit --version
epykit [-v | -q] <subcommand> [options]
```

## Global Flags

| Flag | Description |
|------|-------------|
| `--version` | Print the installed `epykit` version and exit. |
| `-v`, `--verbose` | Increase logging verbosity (default level is `INFO`; `-v` sets `DEBUG`). |
| `-q`, `--quiet` | Decrease logging verbosity (`-q` sets `WARNING` and above). |

---

## Subcommands

| Subcommand | Purpose |
|------------|---------|
| [`convert`](#convert) | Convert Bismark, MethylDackel, combined-strand BED, ONT bedMethyl, or PacBio pb-CpG-tools files to Parquet |
| [`filter`](#filter) | Per-sample coverage and blacklist filtering |
| [`summary`](#summary) | Per-chromosome summary statistics for one sample |
| [`dmc`](#dmc) | Per-CpG differential methylation calling |
| [`dmr`](#dmr) | Differentially methylated region calling (`regional_gls`, `chain_merge`, `tile`, `sliding_window`) |
| [`annotate`](#annotate) | Gene-feature (`--gtf` / `--refgene`) and CpG-island annotation of a DMC/DMR Parquet |
| [`qc-report`](#qc-report) | Global methylation and coverage uniformity report |
| [`smooth`](#smooth) | Gaussian-kernel beta smoothing |
| [`report`](#report) | Render an interactive HTML report from a saved `MethylData` directory |
| [`aggregate-regions`](#aggregate-regions) | Aggregate CpG counts into BED regions on a saved `MethylData` directory |
| [`export`](#export) | Export from a saved `MethylData` directory to BedGraph, BigWig, or BED6 |

---

## Sibling TSV Auto-Emit

`dmc`, `dmr`, `annotate`, and `qc-report` automatically write a human-readable sibling
TSV next to their Parquet output by default (for example, `epykit dmc ... --output dmc.parquet`
also writes `dmc.significant.tsv`).

| Flag / Environment Variable | Effect |
|-----------------------------|--------|
| `--tsv PATH` *(`dmc`, `dmr`, `annotate`)* | Override the sibling table path. A `.csv` suffix selects comma delimiter; anything else uses tab. |
| `--no-tsv` *(`dmc`, `dmr`, `annotate`, `qc-report`)* | Suppress sibling TSV auto-emit. |
| `--tsv-alpha FLOAT` *(`dmc`)* | `qvalue` threshold for the significant-only TSV (default `0.05`). |
| `--tsv-full` *(`dmc`)* | Also write the full unfiltered DMC table alongside the significant one. |
| `EPYKIT_NO_AUTO_TSV=1` *(env var)* | Suppress sibling TSV auto-emit globally for the shell session. |

The legacy `--csv` / `--no-csv` / `--csv-alpha` / `--csv-full` flags and
`EPYKIT_NO_AUTO_CSV` are deprecated aliases (hidden from `--help`; emit a warning when
used). See [Deprecations](../reference/deprecations.md).

---

## `convert`

Convert one Bismark `.cov[.gz]`, MethylDackel `.bedGraph[.gz]`, 12-column
combined-strand BED, ONT `modkit` bedMethyl, or PacBio `pb-CpG-tools` BED file
into the partitioned Parquet store (`sample=<id>/chrom=<c>/part-0.parquet`).
Pass `;`-separated paths to `--input` to sum split files (e.g. ONT
`wf-human-variation` `hap1;hap2;ungrouped`) into a single sample.

```bash
epykit convert \
    --input tumor_1.cov.gz \
    --sample-id tumor_1 \
    --output-dir methyl_store/ \
    --format bismark \
    --coordinate-base auto

# ONT bedMethyl (combining split hap1/hap2/ungrouped outputs)
epykit convert \
    --input "s1.1.bedmethyl.gz;s1.2.bedmethyl.gz;s1.ungrouped.bedmethyl.gz" \
    --sample-id s1 \
    --output-dir ont_store/ \
    --format bedmethyl \
    --mod-code m \
    --canonical-only
```

| Option | Default | Description |
|--------|---------|-------------|
| `--input PATH` | *required* | Input file path, or `;`-separated paths to sum into one sample (e.g. `hap1;hap2;ungrouped`). |
| `--sample-id ID` | *required* | Sample identifier written into the `sample` column and partition. |
| `--output-dir PATH` | *required* | Output Parquet store directory. |
| `--format {bismark,methyldackel,combined_strand_bed,bedmethyl,pbcpg}` | `bismark` | Input format. `methyldackel` skips the leading `track` header; `bedmethyl` handles pure-tab and legacy mixed tab+space 18-col ONT files; `pbcpg` handles 9-col (`model`) and 10-col (`count`) PacBio files. |
| `--mod-code CODE` | `None` (`"m"` for `bedmethyl`) | Modification code filter for `--format bedmethyl` (`"m"`, `"h"`, or WGBS-equivalent `"m+h"`). |
| `--context {CpG,CHG,CHH}` | `CpG` | Cytosine context label written into the `context` column (not a row filter). |
| `--reference-fasta PATH` | `None` | Indexed reference FASTA (`.fai`) for strand inference and exact CpG dyad merging. |
| `--merge-cpg` / `--no-merge-cpg` | merge enabled | Merge symmetric CpG dyads (`+`/`-`, matching `merge_strands=True`) or keep per-strand records (`--no-merge-cpg`). |
| `--coordinate-base {auto,one_based,zero_based}` | `auto` | Input coordinate convention. `auto` inspects `start`/`end` and shifts 1-based Bismark `.cov` by `-1` so internal `pos` is 0-based. |
| `--canonical-only` | `False` | Keep only the fixed human-style chromosome set (`1`--`22`, `X`, `Y`, `M`/`MT`, with or without `chr`) and drop all other contigs before writing; see [Canonical chromosomes only](../io/read-bismark.md#canonical-chromosomes-only). |

---

## `filter`

Apply per-sample coverage and optional BED blacklist filters to a Parquet methylstore.

```bash
epykit filter \
    --methylstore methyl_store/ \
    --output-dir methyl_store_filtered/ \
    --min-coverage 10 \
    --max-coverage-quantile 0.999 \
    --blacklist-bed hg38-blacklist.v2.bed
```

| Option | Default | Description |
|--------|---------|-------------|
| `--methylstore PATH` | *required* | Input Parquet methylstore directory. |
| `--output-dir PATH` | *required* | Destination directory for the filtered Parquet store. |
| `--min-coverage INT` | `10` | Minimum per-site read coverage within each sample. |
| `--max-coverage-quantile FLOAT` | `0.999` | Upper coverage quantile cap computed per sample. |
| `--blacklist-bed PATH` | `None` | BED file of intervals to exclude (via `bioframe`). |
| `--sample ID` | `None` | Filter only this sample ID instead of all samples in the store. |

---

## `summary`

Compute per-chromosome summary statistics (`chrom`, `n_CpGs`, `mean_coverage`,
`median_coverage`, `global_methylation`) for a single sample. Prints the table to stdout
unless `--output` is given.

```bash
epykit summary --methylstore methyl_store_filtered/ --sample tumor_1
epykit summary --methylstore methyl_store_filtered/ --sample tumor_1 --output tumor_1_summary.parquet
```

| Option | Default | Description |
|--------|---------|-------------|
| `--methylstore PATH` | *required* | Path to the Parquet methylstore. |
| `--sample ID` | *required* | Sample identifier to summarize. |
| `--output PATH` | `None` | Optional Parquet path to write the summary table instead of printing. |

---

## `dmc`

Run per-CpG differential methylation calling. The default binary path streams the engine
chromosome-by-chromosome through a `DMCStore`; passing `--formula` or `--contrast` switches
to the GLM-contrast path across all groups in the samplesheet.

```bash
# Default binary path: quasi-binomial LR with empirical-Bayes dispersion
epykit dmc \
    --methylstore methyl_store_filtered/ \
    --samplesheet samplesheet.csv \
    --treatment-group tumor \
    --control-group normal \
    --min-samples-treatment 2 \
    --min-samples-control 2 \
    --output dmc.parquet

# Covariate-adjusted GLM contrast
epykit dmc \
    --methylstore methyl_store_filtered/ \
    --samplesheet samplesheet.csv \
    --treatment-group tumor \
    --control-group normal \
    --formula "~ group + age" \
    --contrast group \
    --output dmc_glm.parquet
```

| Option | Default | Description |
|--------|---------|-------------|
| `--methylstore PATH` | *required* | Path to the Parquet methylstore. |
| `--samplesheet PATH` | *required* | CSV with columns `sample_id`, `group`, `path` (plus any covariates). |
| `--treatment-group GROUP` | *required* | Group label for treatment samples. |
| `--control-group GROUP` | *required* | Group label for control samples. |
| `--output PATH` | *required* | Output Parquet file path. |
| `--test {lr,glm,welch_t,fisher}` | `lr` | Statistical test backend (`lr` quasi-binomial LR, `glm` binomial GLM, `welch_t`, or `fisher` pooled exact). |
| `--formula TEXT` | `None` | Patsy formula on samplesheet columns (e.g. `"~ group + age"`). Triggers the GLM-contrast path; pair with `--contrast`. |
| `--contrast SPEC` | `None` | Column name (continuous covariate), factor name (joint F-test), or patsy linear combination (`"group[T.KO] - group[T.WT]"`). |
| `--covariates a,b` | `None` | Comma-separated nuisance covariate columns from the samplesheet. |
| `--unite` / `--no-unite` | union (`--no-unite`) | `--unite` restricts to sites covered in ALL samples (intersect); default is union (sites in at least one sample). |
| `--min-samples-treatment INT` | `0` | Per-site minimum treatment samples with non-zero coverage. |
| `--min-samples-control INT` | `0` | Per-site minimum control samples with non-zero coverage. |
| `--allow-n1` | `False` | Permit $n=1$ per group (resolves `lr` to anti-conservative pooled `fisher`). Refused by default. |
| `--dispersion {site,eb,shrink,chrom}` | `eb` | Dispersion estimator for `lr`/`glm` (matches `ep.tl.dmc`). |
| `--reference {adaptive,F,chi2}` | `adaptive` | Reference distribution for the `lr` test statistic. |
| `--fdr-method NAME` | `fdr_bh` | Multiple-testing correction procedure. |
| `--smoothing` | `False` | DSS-style per-sample uniform-box count smoothing for `--test lr` (binary path only; rejected on other engines or `--formula`/`--contrast`). |
| `--smoothing-span-bp INT` | `500` | Full smoothing window in bp when `--smoothing` is set (must be `> 0`). |
| `--canonical-only` | `False` | Test only the fixed human-style chromosome set (`1`--`22`, `X`, `Y`, `M`/`MT`, with or without `chr`) before testing and FDR. |
| `--no-tsv` / `--tsv PATH` / `--tsv-alpha FLOAT` / `--tsv-full` | auto-emit (`alpha=0.05`) | Sibling TSV controls (see [Sibling TSV Auto-Emit](#sibling-tsv-auto-emit)). |

---

## `dmr`

Call differentially methylated regions. The default method is **`regional_gls`** (direct
count-store region discovery, CpG-level analytical donor-REML GLS scoring, and balanced
label-permutation FDR calibration -- no precomputed DMC Parquet required). Also supports
`chain_merge`, `tile`, and `sliding_window`.

```bash
# Default: regional_gls directly from the filtered methylstore
epykit dmr \
    --method regional_gls \
    --methylstore methyl_store_filtered/ \
    --samplesheet samplesheet.csv \
    --treatment-group tumor \
    --control-group normal \
    --canonical-only \
    --n-perm 20 \
    --output dmrs.parquet

# DSS-style chain_merge from a precomputed DMC Parquet
epykit dmr \
    --method chain_merge \
    --dmc-results dmc.parquet \
    --preset strict \
    --output dmrs_chain.parquet

# Fixed-width tile pooling directly from the methylstore
epykit dmr \
    --method tile \
    --methylstore methyl_store_filtered/ \
    --samplesheet samplesheet.csv \
    --treatment-group tumor \
    --control-group normal \
    --tile-size-bp 1000 \
    --canonical-only \
    --empirical-fdr --n-perm 100 \
    --output dmrs_tile.parquet
```

### Method & Output

| Option | Default | Description |
|--------|---------|-------------|
| `--method {regional_gls,chain_merge,tile,sliding_window}` | `regional_gls` | DMR calling algorithm. `regional_gls` and `tile` read `--methylstore` + `--samplesheet`; `chain_merge` and `sliding_window` read `--dmc-results`. |
| `--output PATH` | *required* | Output Parquet file path. |

### Count-Store Options (`regional_gls` and `tile`)

| Option | Default | Scope | Description |
|--------|---------|-------|-------------|
| `--methylstore PATH` | `None` | `regional_gls`, `tile` | Filtered Parquet methylstore path. |
| `--samplesheet PATH` | `None` | `regional_gls`, `tile` | CSV with `sample_id`, `group`, `path`. |
| `--treatment-group GROUP` | `None` | `regional_gls`, `tile` | Treatment group label. |
| `--control-group GROUP` | `None` | `regional_gls`, `tile` | Control group label. |
| `--canonical-only` | `False` | `regional_gls`, `tile` | Restrict to canonical human-style chromosomes (`1`--`22`, `X`, `Y`, `M`/`MT`). Rejected on `chain_merge` / `sliding_window` (run `epykit dmc --canonical-only` upstream instead). |
| `--empirical-fdr` | `False` | `regional_gls`, `tile` | Enable permutation-based empirical FDR / FWER mode (rejected on `chain_merge` / `sliding_window`). |
| `--fdr-method {region,max_t}` | `region` | `regional_gls` | Selection rule when `--empirical-fdr` is set (`max_t` vs. default `experimental_fdp` region calibration). |
| `--n-perm INT` | `20` | `regional_gls`, `tile` | Number of balanced label permutations. |
| `--perm-seed INT` | `42` | `regional_gls`, `tile` | Random seed for label permutations. |
| `--boundary-min-effect FLOAT` | `None` | `regional_gls` | Optional CpG boundary floor for Kadane edge refinement. |
| `--n-workers INT` | `None` | `regional_gls` | Worker threads for discovery and regional fitting. |
| `--tile-size-bp INT` | `1000` | `tile` | Fixed tile width in bp. |
| `--min-cpgs-per-tile INT` | `5` | `tile` | Minimum CpGs per tile per sample. |
| `--test {lr,glm,welch_t,fisher}` | `lr` | `tile` | Statistical test applied to pooled tile counts. |
| `--unite` / `--no-unite` | union | `tile` | Intersect (`--unite`) or union (default) across samples. |
| `--min-samples-treatment INT` / `--min-samples-control INT` | `0` | `tile` | Per-tile minimum sample coverage guards per group. |
| `--allow-n1` | `False` | `tile` | Permit $n=1$ per group (pooled `fisher` fallback). |

### DMC-Based & Shared Options

| Option | Default | Scope | Description |
|--------|---------|-------|-------------|
| `--dmc-results PATH` | `None` | `chain_merge`, `sliding_window` | Precomputed DMC Parquet from `epykit dmc`. |
| `--window-bp INT` | `500` | `regional_gls`, `sliding_window` | Window width in bp. |
| `--step-bp INT` | `250` | `sliding_window` | Sliding-window step size in bp. |
| `--min-cpgs INT` | `None` | `regional_gls`, `chain_merge`, `sliding_window` | Minimum CpGs per DMR. When unset: `3` for `regional_gls`; active `--preset` value or `5` for `chain_merge` and `sliding_window`. |
| `--min-sites-significant INT` | `3` | `sliding_window` | Minimum significant CpGs per window. |
| `--preset {strict,default,permissive}` | `None` | `chain_merge` | Parameter bundle from `DMR_PRESETS`; explicit flags override bundled values. |
| `--dis-merge-bp INT` | `500` | `chain_merge`, `regional_gls` | Maximum gap in bp between consecutive CpGs merged into a region (`max_gap` in `regional_gls`). |
| `--pct-sig FLOAT` | `0.5` | `chain_merge` | Minimum fraction of CpGs in a span that must be significant. |
| `--minlen-bp INT` | `50` | `chain_merge`, `regional_gls` | Minimum DMR span length in bp (`min_length` in `regional_gls`). |
| `--use-q-for-sig` | `False` | `chain_merge` | Gate CpG significance on `qvalue` instead of `pvalue`. |
| `--alpha FLOAT` | `0.05` | `chain_merge`, `tile`, `sliding_window` | Significance threshold. |
| `--min-abs-meth-diff FLOAT` | `0.1` | all methods | Minimum absolute methylation difference (`min_effect` in `regional_gls`). |
| `--min-mean-qvalue FLOAT` | `0.05` | all methods | Region-level q-value cutoff (`q < cutoff`; set `> 1.0`, e.g. `1.1`, to disable). |
| `--no-tsv` / `--tsv PATH` | auto-emit | all methods | Sibling TSV controls. |

---

## `annotate`

Annotate a DMC or DMR Parquet file with gene features (`--gtf` or `--refgene`, mutually
exclusive) and/or CpG island context (`--cpg-islands`).

```bash
epykit annotate \
    --input dmrs.parquet \
    --output dmrs_annotated.parquet \
    --gtf gencode.v44.gtf.gz \
    --gene-type-filter protein_coding \
    --cpg-islands cpg_islands.bed
```

| Option | Default | Description |
|--------|---------|-------------|
| `--input PATH` | *required* | Input Parquet file from `epykit dmc` or `epykit dmr`. |
| `--output PATH` | *required* | Annotated Parquet output path. |
| `--gtf PATH` | `None` | Ensembl / GENCODE / UCSC GTF/GFF3 file for gene-feature annotation. Mutually exclusive with `--refgene`. |
| `--refgene PATH` | `None` | UCSC `refGene.txt[.gz]` file for gene-feature annotation. Mutually exclusive with `--gtf`. |
| `--gene-type-filter STR` | `None` | Optional gene biotype filter (e.g. `protein_coding`) when annotating with `--gtf`. |
| `--cpg-islands PATH` | `None` | UCSC CpG-island BED file for island/shore/shelf/open-sea annotation. |
| `--promoter-upstream-bp INT` | `2000` | Promoter window upstream of TSS in bp. |
| `--promoter-downstream-bp INT` | `200` | Promoter window downstream of TSS in bp. |
| `--no-tsv` / `--tsv PATH` | auto-emit | Sibling TSV controls. |

---

## `qc-report`

Compute global methylation and per-sample coverage uniformity reports from a Parquet
methylstore. Prints both tables to stdout; when `--output-dir` is given, also writes
`global_methylation.parquet`, `coverage_uniformity.parquet`, and sibling `.tsv` files.

```bash
epykit qc-report \
    --methylstore methyl_store_filtered/ \
    --samples tumor_1,tumor_2,normal_1,normal_2 \
    --output-dir qc_out/
```

| Option | Default | Description |
|--------|---------|-------------|
| `--methylstore PATH` | *required* | Path to the Parquet methylstore. |
| `--samples s1,s2,...` | *required* | Comma-separated list of sample IDs. |
| `--output-dir PATH` | `None` | Optional directory for Parquet (and sibling `.tsv`) QC output files. |
| `--no-tsv` | `False` | Suppress sibling `.tsv` emission alongside the Parquet files. |

---

## `smooth`

Run fast Gaussian-kernel beta smoothing (`smooth_methylation_gaussian`) on a methylstore
and write per-sample/per-chromosome smoothed Parquet chunks to `--output`.

```bash
epykit smooth \
    --methylstore methyl_store_filtered/ \
    --samples tumor_1,tumor_2,normal_1,normal_2 \
    --output methyl_store_smoothed/ \
    --bandwidth 1000
```

| Option | Default | Description |
|--------|---------|-------------|
| `--methylstore PATH` | *required* | Path to the Parquet methylstore. |
| `--samples s1,s2,...` | *required* | Comma-separated list of sample IDs. |
| `--output PATH` | *required* | Output directory for smoothed beta Parquet chunks. |
| `--bandwidth INT` | `1000` | Gaussian smoothing bandwidth in base pairs. |

---

## `report`

Render a self-contained interactive HTML report from a `MethylData` directory previously
saved with `md.save(...)`.

```bash
epykit report \
    --md results/full_analysis \
    --output results/methylation_report.html \
    --title "Tumor vs Normal WGBS" \
    --gtf gencode.v44.gtf.gz
```

| Option | Default | Description |
|--------|---------|-------------|
| `--md PATH` | *required* | Path to a saved `MethylData` directory written by `md.save(...)`. |
| `--output PATH` | *required* | Output HTML file path. |
| `--title TEXT` | `None` | Report title (defaults to `"epykit report -- <assembly>"`). |
| `--gtf PATH` | `None` | Optional GTF path to render the TSS metaplot section. |
| `--alpha FLOAT` | `0.05` | DMC significance threshold for KPIs and highlight plots. |
| `--min-abs-diff FLOAT` | `0.1` | Minimum `abs(meth_diff)` threshold for KPIs and highlight plots. |
| `--self-contained` / `--no-self-contained` | `--self-contained` | Embed Plotly inline (offline HTML) or load from CDN (`--no-self-contained`). |

---

## `aggregate-regions`

Aggregate per-CpG counts into BED regions on a saved `MethylData` directory and save the
updated `MethylData` back in place to `--md`.

```bash
epykit aggregate-regions \
    --md results/filtered_checkpoint \
    --bed promoters.bed \
    --min-cpgs-per-region 3
```

| Option | Default | Description |
|--------|---------|-------------|
| `--md PATH` | *required* | Path to a saved `MethylData` directory written by `md.save(...)`. |
| `--bed PATH` | *required* | BED file defining target regions (0-based half-open). |
| `--output-store PATH` | `None` | Override the output Parquet store path (defaults to `<analysis_root>/.cache/regions`). |
| `--region-id-col NAME` | `None` | BED column name to use as `region_id` (default: column 4 `name` or `chrom:start-end`). |
| `--min-cpgs-per-region INT` | `1` | Minimum overlapping CpGs per region per sample. |

---

## `export`

Export tracks or differential calls from a saved `MethylData` directory (`--md`). Four
sub-commands are available:

```bash
epykit export bedgraph --md results/full_analysis --sample tumor_1 --output tumor_1.bedgraph --value beta
epykit export bigwig   --md results/full_analysis --sample tumor_1 --output tumor_1.bw --value beta
epykit export dmcs-bed --md results/full_analysis --output dmcs.bed --alpha 0.05 --min-abs-diff 0.1
epykit export dmrs-bed --md results/full_analysis --output dmrs.bed
```

### `export bedgraph` / `export bigwig`

| Option | Default | Description |
|--------|---------|-------------|
| `--md PATH` | *required* | Saved `MethylData` directory. |
| `--sample ID` | *required* | Sample ID from `md.obs["sample_id"]`. |
| `--output PATH` | *required* | Output `.bedgraph` or `.bw` file path. |
| `--value {beta,coverage,N_meth}` | `beta` | Track value to export. |

### `export dmcs-bed`

| Option | Default | Description |
|--------|---------|-------------|
| `--md PATH` | *required* | Saved `MethylData` directory with DMC results. |
| `--output PATH` | *required* | Output `.bed` file path. |
| `--alpha FLOAT` | `0.05` | Significance threshold (`qvalue < alpha`). |
| `--min-abs-diff FLOAT` | `0.0` | Minimum `abs(meth_diff)`. |
| `--test NAME` | `None` | Specific DMC test backend (`None` = most recent). |

### `export dmrs-bed`

| Option | Default | Description |
|--------|---------|-------------|
| `--md PATH` | *required* | Saved `MethylData` directory with DMR results. |
| `--output PATH` | *required* | Output `.bed` file path. |

---

## End-to-End CLI Pipeline Example

A complete shell workflow from Bismark `.cov.gz` files through filtering, QC, DMC/DMR
calling, and annotation:

```bash
# 1. Convert each sample's Bismark .cov.gz (canonical chromosomes only)
for sample in tumor_1 tumor_2 normal_1 normal_2; do
    epykit convert \
        --input "raw/${sample}.cov.gz" \
        --sample-id "${sample}" \
        --output-dir methyl_store/raw/ \
        --format bismark \
        --canonical-only
done

# 2. Filter low-coverage and extreme-coverage CpGs per sample
epykit filter \
    --methylstore methyl_store/raw/ \
    --output-dir methyl_store/filtered/ \
    --min-coverage 10 \
    --max-coverage-quantile 0.999

# 3. QC summary tables (global methylation + coverage uniformity)
epykit qc-report \
    --methylstore methyl_store/filtered/ \
    --samples tumor_1,tumor_2,normal_1,normal_2 \
    --output-dir results/qc/

# 4. Per-CpG DMC calling (auto-emits results/dmc.significant.tsv)
epykit dmc \
    --methylstore methyl_store/filtered/ \
    --samplesheet samplesheet.csv \
    --treatment-group tumor \
    --control-group normal \
    --min-samples-treatment 2 \
    --min-samples-control 2 \
    --output results/dmc.parquet

# 5. Direct regional_gls DMR calling (auto-emits results/dmrs.tsv)
epykit dmr \
    --method regional_gls \
    --methylstore methyl_store/filtered/ \
    --samplesheet samplesheet.csv \
    --treatment-group tumor \
    --control-group normal \
    --n-perm 20 \
    --output results/dmrs.parquet

# 6. Annotate DMRs with gene features and CpG islands (auto-emits results/dmrs_annotated.tsv)
epykit annotate \
    --input results/dmrs.parquet \
    --output results/dmrs_annotated.parquet \
    --gtf gencode.v44.gtf.gz \
    --gene-type-filter protein_coding \
    --cpg-islands cpg_islands.bed
```

!!! note "Commands requiring a saved `MethylData` (`--md`)"
    `epykit report`, `epykit export`, and `epykit aggregate-regions` operate on a
    `MethylData` directory created via `md.save("results/my_analysis")` in Python, since
    they read `obs.parquet`, `methyldata.json`, and attached `varm`/`uns` results.

---

## Python-API-Only Features

The following capabilities are available through the Python API rather than the CLI:

- **Ingestion**: `ep.read_combined_strand_bed()`, `ep.read_nfcore_methylseq()`, and
  samplesheet-level parallel `n_jobs` conversion.
- **Preprocessing**: `ep.pp.normalize_coverage()` and BSmooth local-polynomial smoothing
  (`ep.pp.smooth(md, method="bsmooth")`).
- **DMC options**: `neighbour_combine`, `neighbour_bp`, `sep_fallback`, `sep_threshold`,
  `use_smoothed`, `resumable=True`, `materialize=False`, and distributed backends
  (`backend="dask"` / `"ray"`).
- **QC checks**: `ep.tl.qc()` opt-in checks (bisulfite conversion rate from CHH stores,
  `run_sex_check`, `run_contamination`, `run_sample_correlation`) and `ep.power_calc()`.
- **Random-access queries**: `ep.query.query_region()`, `query_regions()`, `query_sites()`.
- **Plotting & bulk export**: all static `ep.pl.*` figures and `md.export_tables()`.
