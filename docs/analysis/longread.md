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

---

## Head-to-Head Benchmark: epykit vs DSS & modkit

To measure real-world DMR accuracy on Oxford Nanopore data, we took **6 real
GIAB R10.4.1 ONT genomes** (3 vs 3, sex-balanced, **5.59M CpGs** across `chr1`,
`chr7`, `chr19`, and `chr22`) and ran two tests:

1. **Planted-signal test:** We inserted **1,200 known DMRs** (ranging from 5 to
   150 CpGs and 10% to 30% methylation shifts) directly into the real ONT read
   counts while keeping per-site coverage unchanged — evaluated at both native
   **~30×** depth and downsampled **10×** depth.
2. **Null (no-signal) test:** We compared the same real ONT genomes with **zero**
   planted differences to count how many false alarms each tool produces.

### Plain-Language Takeaways

- **Much faster:** `epykit regional_gls` finishes in **~10 seconds** — over
  **40× faster than `DSS`** (~7 minutes) and **4× faster than `modkit dmr`**
  (~41 seconds).
- **Zero false alarms when there is no real signal:** On the real ONT null test
  (3 different balanced splits), `regional_gls` called **0 false DMRs** every
  time. By contrast, `DSS` called **644–3,426 false DMRs** and `modkit dmr`
  called **3,584–26,302 false DMRs** because `modkit` pools replicates without
  modeling donor-to-donor biological variation.
- **High precision and sharp boundaries:** **87%** of `regional_gls` calls
  strictly match a true planted DMR (and **98%** overlap one), with region
  boundaries typically within **~71 bp (1 CpG)** of the true edges — about **5×
  tighter than `DSS`** (~345 bp) and **3× tighter than `modkit`** (~207–249 bp).
- **Why recall is conservative at 3 vs 3:** With only 3 samples per group across
  genetically diverse donors, `regional_gls` stays deliberately strict so it
  does not flood results with false positives. Even so, it still outperforms
  `DSS (delta=0.1)` on both recall and precision.
- **Covariates & Phased ASM:** Adding `covariates=["batch"]` to `regional_gls`
  blocked **100% of planted batch decoys (0 FPs)** while keeping **86%
  precision** on true treatment DMRs. On a 50/50 random read-split null across
  all 7 phased donors (`chr19+chr20`), `ep.tl.asm()` produced only **3**
  single-donor false calls and **0** multi-donor false calls.

### Native ~30× ONT & Null Comparison

| Tool | Runtime | Total Calls | Precision | Recall | F1 | Median Boundary Error | False Alarms on Null |
|---|---:|---:|---:|---:|---:|---:|---:|
| **`epykit regional_gls` *(default)*** | **9.8 s** | 141 | **87.2%** | 10.2% | **0.183** | **71 bp** | **0** |
| `epykit lr(smooth) + chain_merge` | 27.0 s | 582 | 47.1% | 22.8% | 0.308 | 289 bp | 198 |
| `DSS 2.62.0` *(delta=0.1, p=1e-4)* | 427.5 s | 962 | 12.1% | 9.7% | 0.107 | 344 bp | 644 |
| `DSS 2.62.0` *(delta=0, p=1e-5)* | 427.5 s | 4,003 | 6.1% | 20.5% | 0.095 | 348 bp | 3,426 |
| `modkit 0.6.4` *(≥5 CpGs, \|diff\|≥15%)* | 41.0 s | 4,147 | 8.2% | 28.2% | 0.127 | 249 bp | 3,584 |
| `modkit 0.6.4` *(all `different` segments)* | 41.0 s | 27,326 | 1.7% | 38.7% | 0.033 | 207 bp | 26,302 |
| `epykit tile_1kb` *(fixed 1 kb windows)* | 2.1 s | 433 | 6.5% | 2.3% | 0.034 | 586 bp | 392 |

### Downsampled 10× ONT Comparison

| Tool | Runtime | Total Calls | Precision | Recall | F1 | Median Boundary Error |
|---|---:|---:|---:|---:|---:|---:|
| **`epykit regional_gls` *(default)*** | **11.9 s** | 84 | **86.9%** | 6.1% | **0.114** | **93 bp** |
| `epykit lr(smooth) + chain_merge` | 29.1 s | 398 | 54.0% | 17.9% | 0.269 | 322 bp |
| `DSS 2.62.0` *(delta=0, p=1e-5)* | 390.3 s | 1,746 | 8.3% | 12.1% | 0.098 | 306 bp |
| `DSS 2.62.0` *(delta=0.1, p=1e-4)* | 390.3 s | 521 | 10.0% | 4.3% | 0.060 | 294 bp |
| `modkit 0.6.4` *(all `different` segments)* | 39.5 s | 902 | 2.9% | 2.2% | 0.025 | 200 bp |
| `modkit 0.6.4` *(≥5 CpGs, \|diff\|≥10%)* | 39.5 s | 194 | 7.2% | 1.2% | 0.020 | 174 bp |

*A called region counts as a match when it shares at least 50% reciprocal CpG
overlap with a planted DMR (one-to-one matching). Boundary error is the median
total start + end offset in base pairs for matched regions.*
