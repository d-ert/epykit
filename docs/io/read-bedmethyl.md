# read_bedmethyl

`ep.read_bedmethyl()` reads a samplesheet of Oxford Nanopore Technologies (ONT)
`modkit pileup` / ENCODE 18-column **bedMethyl** files (`.bed`, `.bedmethyl`, or `.gz`),
filters or combines modification codes (`5mC`, `5hmC`, or WGBS-equivalent `5mC+5hmC`),
streams counts into a partitioned Parquet methylstore, and returns a `MethylData` object.

## Function Signature

```python
ep.read_bedmethyl(
    samplesheet: str,
    treatment_group: str | None = None,
    control_group: str | None = None,
    assembly: str = "unknown",
    store_dir: str = "methyl_store",
    context: str = "CpG",
    mod_code: str = "m",
    groups: list[str] | None = None,
    canonical_only: bool = False,
    merge_strands: bool = True,
    n_jobs: int | None = None,
) -> MethylData
```

## Input Format

`modkit pileup` outputs an 18-column **0-based half-open** bedMethyl file. epykit
automatically sniffs and handles:

- **Modern pure-tab files** (18 tab-separated columns, e.g. `wf-human-variation` or `modkit pileup --only-tabs`).
- **Legacy mixed tab+space files** (tabs for columns 1–9, spaces for columns 10–18 — older default `modkit` output).
- **Optional header / comment lines** (including `modkit pileup --header`, `#` comments, and `track` lines).
- **Zero-coverage rows** (`Nvalid_cov == 0`), which are dropped during streaming ingestion.

| # | Column | Used by epykit | Description |
|---|--------|----------------|-------------|
| 1 | `chrom` | Yes | Reference chromosome / contig name |
| 2 | `start` | Yes (`pos`) | 0-based cytosine coordinate |
| 4 | `mod_code` | Yes (filter) | Modification code (`m` = 5mC, `h` = 5hmC, `a` = 6mA, …) |
| 6 | `strand` | Yes | `+`, `-`, or `.` (already strand-combined via `--combine-strands`) |
| 10 | `Nvalid_cov` | Yes | Valid coverage (`Nmod + Ncanonical + Nother_mod`) |
| 12 | `Nmod` | Yes (`N_meth`) | Modified read count for this `mod_code` |

## Modification Codes (`mod_code`)

Dorado `5mCG_5hmCG` (and `6mA`) models emit multiple rows at the exact same genomic
coordinate. `mod_code` controls how rows are projected into `N_meth` and `N_unmeth`:

| `mod_code` | Meaning | `N_meth` | `N_unmeth` |
|------------|---------|----------|------------|
| `"m"` *(default)* | 5mC only | `Nmod` (`m`) | `Nvalid_cov - Nmod` |
| `"h"` | 5hmC only | `Nmod` (`h`) | `Nvalid_cov - Nmod` |
| `"m+h"` | **WGBS-equivalent** total modified cytosine | `Nmod(m) + Nmod(h)` | `max(Nvalid_cov - N_meth, 0)` |

`mod_code` is recorded in `.epykit_raw_manifest.json`, so switching between `"m"`, `"h"`,
and `"m+h"` cleanly invalidates and rebuilds the cached sample partitions.

## Strand Handling

- **Uncombined files (`+` and `-` in column 6):** when `merge_strands=True` (default),
  epykit merges CpG dyads directly using the file's explicit strand column — no
  `reference_fasta` is required.
- **Pre-combined files (`.` in column 6, from `modkit pileup --combine-strands`):**
  stored with `strand="*"` without heuristic `(p, p + 1)` pairing.

## Combining Split Files (`wf-human-variation` / Multi-Flowcell)

ONT's `wf-human-variation` pipeline splits methylation calls into three files per run
(`*.1.bedmethyl.gz`, `*.2.bedmethyl.gz`, and `*.ungrouped.bedmethyl.gz`). Join multiple
paths for the same sample with `;` in the samplesheet's `path` column to sum their
disjoint read counts into one sample:

```csv
sample_id,group,path
HG001,female,/data/HG001.1.bedmethyl.gz;/data/HG001.2.bedmethyl.gz;/data/HG001.ungrouped.bedmethyl.gz
HG002,male,/data/HG002.1.bedmethyl.gz;/data/HG002.2.bedmethyl.gz;/data/HG002.ungrouped.bedmethyl.gz
```

Per-file `mod_code` collapsing (including `"m+h"`) runs *before* summing disjoint files
so `Nvalid_cov` is never double-counted within a file or under-counted across files.

## Usage

```python
import epykit as ep

md = ep.read_bedmethyl(
    samplesheet="samplesheet.csv",
    treatment_group="case",
    control_group="control",
    assembly="hg38",
    store_dir="results/ont_store",
    mod_code="m",
    canonical_only=True,
)
```

Sets `md.uns["assay"] = "ont"` and `md.uns["mod_code"] = mod_code` so QC dashboards and
HTML reports recognize native modification calling (no bisulfite conversion step).

During streaming ingestion, epykit also accumulates bedMethyl QC totals and rates
from columns 10–18 (`Nvalid_cov`, `Nmod`, `Ncanonical`, `Nother_mod`, `Ndelete`,
`Nfail`, `Ndiff`, `Nnocall`) into each sample's `.epykit_raw_manifest.json` and
exposes them in `md.uns["longread_qc"]` (joined onto `md.obs` by `ep.tl.qc(md)`).

## Companion Helpers

- **`ep.read_phased_bedmethyl()`** — ingests phased `hap1` / `hap2` bedMethyl files
  (wide `sample_id,hap1_path,hap2_path` or long `sample_id,donor,haplotype,path`
  samplesheets) for [`ep.tl.asm()`](../analysis/longread.md#haplotype-resolved-asm-calling-eptlasm)
  or paired `regional_gls`.
- **`ep.read_bedmethyl_5mc_5hmc()`** — reads both `mod_code="m"` and `mod_code="h"`
  from one samplesheet into `(md_5mc, md_5hmc)` for
  [`ep.tl.compare_5mc_5hmc()`](../analysis/longread.md#joint-5mc-5hmc-analysis).
