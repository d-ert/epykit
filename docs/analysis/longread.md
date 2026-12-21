# Long-Read Epigenomics (ONT & PacBio)

Beyond standard two-group differential methylation, epykit provides dedicated
workflows for **Oxford Nanopore Technologies (ONT)** and **PacBio HiFi** data:

1. **Long-read QC metrics** extracted from `modkit` bedMethyl columns 10–18.
2. **Paired and covariate-adjusted `regional_gls`** (without altering the
   default unpaired engine).
3. **Haplotype-resolved Allele-Specific Methylation (ASM)** from phased
   `hap1` / `hap2` BEDs.
4. **Joint 5mC + 5hmC region comparison** to distinguish pure 5mC, pure 5hmC,
   concordant, and reciprocal TET-oxidation shifts.

For raw file ingestion formats, see [`ep.read_bedmethyl()`](../io/read-bedmethyl.md)
and [`ep.read_pbcpg()`](../io/read-pbcpg.md).

---

## Haplotype-Resolved ASM Calling (`ep.tl.asm`)

Both ONT (`modkit pileup --partition-tag HP` / `wf-human-variation`
`*.1.bedmethyl.gz`, `*.2.bedmethyl.gz`) and PacBio (`pb-CpG-tools`
`*.hap1.bed.gz`, `*.hap2.bed.gz`) emit per-haplotype methylation tables.

### 1. Prepare a Phased Samplesheet

`ep.read_phased_bedmethyl()` and `ep.read_phased_pbcpg()` accept either a
**wide** or **long** CSV samplesheet:

=== "Wide layout"

    ```csv
    sample_id,hap1_path,hap2_path,sex
    HG001,/data/HG001.1.bedmethyl.gz,/data/HG001.2.bedmethyl.gz,female
    HG002,/data/HG002.1.bedmethyl.gz,/data/HG002.2.bedmethyl.gz,male
    HG003,/data/HG003.1.bedmethyl.gz,/data/HG003.2.bedmethyl.gz,male
    ```

    Each donor row expands into `<sample_id>_hap1` (`treatment=1`) and
    `<sample_id>_hap2` (`treatment=0`), with `donor=sample_id`.

=== "Long layout"

    ```csv
    sample_id,donor,haplotype,path
    HG001_mat,HG001,mat,/data/HG001.mat.bedmethyl.gz
    HG001_pat,HG001,pat,/data/HG001.pat.bedmethyl.gz
    HG002_mat,HG002,mat,/data/HG002.mat.bedmethyl.gz
    HG002_pat,HG002,pat,/data/HG002.pat.bedmethyl.gz
    ```

    Recognised haplotype labels: `hap1`/`hap2`, `1`/`2`, `h1`/`h2`, or
    `mat`/`pat` (`maternal`/`paternal`).

### 2. Ingest and Call ASM Regions

```python
import epykit as ep

md = ep.read_phased_bedmethyl(
    "phased_samplesheet.csv",
    assembly="hg38",
    store_dir="results/phased_ont",
    canonical_only=True,
    mod_code="m",
)
# For PacBio HiFi pb-CpG-tools outputs:
# md = ep.read_phased_pbcpg("phased_pacbio.csv", assembly="hg38", store_dir="results/phased_pb")

# Default (oriented=False): read-backed phasing where hap1/hap2 flip arbitrarily
# across phase blocks and donors
consensus = ep.tl.asm(
    md,
    oriented=False,
    min_coverage=8,
    min_cpgs=5,
    min_abs_diff=0.30,
    alpha=0.05,
)
per_donor = md.uns["asm_per_donor"]
```

### Operating Modes

| Mode | When to use | Statistical method | Output |
|---|---|---|---|
| `oriented=False` *(default)* | Read-backed phasing (`WhatsHap`, `LongPhase`, `wf-human-variation`) | Per-donor multiscale precision-weighted discovery + spatial autocorrelation-adjusted regional *t*-test ($K_{\text{eff}} = K \frac{1-\hat{\rho}_1}{1+\hat{\rho}_1}$), then cohort recurrence merge across donors | `md.uns["asm"]` (consensus when $D > 1$) and `md.uns["asm_per_donor"]` |
| `oriented=True` | Trio-phased maternal vs paternal cohorts ($D \ge 3$ donors) | Delegates directly to paired `regional_gls` with exact within-donor sign-flip permutation calibration | `md.uns["asm"]` and `md.uns["asm_candidates"]` |

---

## Joint 5mC + 5hmC Analysis

Native ONT `5mCG_5hmCG` bedMethyl files distinguish **5mC (`m`)** from
**5hmC (`h`)**, whereas bisulfite sequencing collapses both into a single signal.

```python
import epykit as ep

# Read both mod_code="m" and mod_code="h" from one samplesheet
md_5mc, md_5hmc = ep.read_bedmethyl_5mc_5hmc(
    "samplesheet.csv",
    treatment_group="case",
    control_group="control",
    assembly="hg38",
    store_dir="results/ont_joint",
    canonical_only=True,
)

# Call DMRs on 5mC (or any custom regions DataFrame with chrom, start, end)
ep.pp.filter_coverage(md_5mc, lo_count=10)
ep.tl.dmr(md_5mc, method="regional_gls")

# Decompose each DMR into 5mC vs 5hmC shifts
comparison = ep.tl.compare_5mc_5hmc(
    md_5mc,
    md_5hmc,
    regions=md_5mc.uns["dmr"],  # default
    min_5mc_diff=0.10,
    min_5hmc_diff=0.05,
)
```

Results are stored in `md_5mc.uns["dmr_5mc_5hmc"]` and returned. In two-group
designs, each region is classified into:

| `pattern` | Condition | Interpretation |
|---|---|---|
| `"5mc_only"` | `|diff_5mc| >= min_5mc_diff` only | Classical 5mC shift |
| `"5hmc_only"` | `|diff_5hmc| >= min_5hmc_diff` only | Pure 5hmC remodeling |
| `"concordant"` | Both cross thresholds, same sign | Co-directional 5mC and 5hmC change |
| `"reciprocal"` | Both cross thresholds, opposite signs | Active TET oxidation signature (can cancel out in WGBS) |
| `"minor"` | Neither crosses threshold | Small/sub-threshold difference |
| `"missing"` | Missing coverage in one or both groups | Insufficient support |

---

## Paired & Covariate-Adjusted `regional_gls`

`ep.tl.dmr(md, method="regional_gls")` now supports paired and covariate
designs while keeping the default unpaired two-group code path untouched:

- **Paired within-donor design** (`empirical_strata="donor"`, $D \ge 3$ matched
  pairs such as tumor vs matched normal or trio-phased `hap1` vs `hap2`):
  ```python
  ep.tl.dmr(md, method="regional_gls", empirical_strata="donor", n_perm=32)
  ```
  Differences within each donor cancel donor-locus baselines identically and
  calibrate via exact within-donor sign-flip orbits ($2^D$, fitted once per
  complementary `(w, -w)` pair).
- **Covariate / formula design** (`covariates=[...]` or `design="~ treatment + age + batch"`):
  ```python
  ep.tl.dmr(md, method="regional_gls", covariates=["ancestry"], n_perm=20)
  ```
  Projects out the reduced nuisance design matrix $Z$ via an orthonormal
  complement basis $U$ ($U^\top U = I_{S-p}$), preserving analytical
  $O(K)$ CAR + biological sample-offset REML and calibrating with
  Freedman-Lane residual permutations (`Q_pi = U' P_pi U`).

See [DMR Calling](dmr.md#paired-and-covariate-designs) for full parameter notes.

---

## Long-Read QC Metrics

During `bedmethyl` ingestion, epykit accumulates columns 10–18 (`Nvalid_cov`,
`Nmod`, `Ncanonical`, `Nother_mod`, `Ndelete`, `Nfail`, `Ndiff`, `Nnocall`) in
each sample's `.epykit_raw_manifest.json` (summing cleanly across `;`-joined
split files and avoiding double-counting when `mod_code="m+h"`).

`ep.tl.qc(md)` joins the derived rates onto `md.obs` and stores the full table
in `md.uns["longread_qc"]` (also available standalone via
`ep.longread_qc_report(raw_store_path, samples)`):

- `mod_fail_rate` (`Nfail / (Nvalid_cov + Nfail)`)
- `other_mod_rate` (`Nother_mod / Nvalid_cov`)
- `mismatch_rate` (`Ndiff / (Nvalid_cov + Ndiff + Ndelete)`)
- `deletion_rate` (`Ndelete / (Nvalid_cov + Ndiff + Ndelete)`)
- `nocall_rate` (`Nnocall / (Nvalid_cov + Nnocall)`)

`ep.pl.qc_dashboard()` and `md.report()` automatically display
`mod_fail_rate` and treat bisulfite/CHH conversion as not applicable for
`assay="ont"` and `assay="pacbio"`.

---

## GIAB ONT Benchmark Summary

Evaluated on 7 public **GIAB 2025.01 R10.4.1** human ONT genomes (`HG001`–`HG007`,
3 female vs 4 male, 21 split `wf-human-variation` bedMethyl files, **9.74 GB**
compressed, **202.49M** CpG records after summing `hap1 + hap2 + ungrouped` per
sample) on Apple Silicon:

| Stage | Wall Time | Peak RSS | Result |
|---|---:|---:|---|
| `ep.read_bedmethyl()` *(7 samples × 3 files, `mod_code="m"`)* | **56.36 s** | 3.51 GB | 202.49M CpG rows → Parquet |
| `ep.read_bedmethyl()` *(cached rerun)* | **0.027 s** | — | Manifest reuse |
| `ep.pp.filter_coverage(md, lo_count=10)` | **9.55 s** | 1.72 GB | 195.43M CpGs (24.3×–42.6× mean) |
| `ep.tl.qc(md)` | **1.01 s** | 2.08 GB | Global 5mC: 53.5%–66.7% |
| `ep.tl.dmc(md, test="lr", materialize=False)` *(23 chroms)* | **54.10 s** | 2.98 GB | 28.57M CpGs; autosomal $\lambda_{\text{GC}} = 0.925$ |
| `ep.tl.dmr(md, method="regional_gls", n_perm=20)` *(23 chroms)* | **153.49 s** | 4.56 GB | 1,643 DMRs (**1,625 / 1,643 = 98.9%** on `chrX`; 6/6 X-inactivation loci) |
| Autosomal null `regional_gls` *(3v3 mixed-sex, 22 autosomes)* | **69.89 s** | 4.38 GB | **0** false-positive DMRs |
| `ep.read_phased_bedmethyl()` *(7 donors, 14 hap files)* | **42.71 s** | — | 380.33M phased CpGs + QC rates |
| `ep.tl.asm()` *(7 donors, 8 imprinted chroms)* | **11.61 s** | — | **11 / 12** canonical imprinted DMRs recovered across 5–7/7 donors |
