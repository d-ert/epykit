# read_pbcpg

`ep.read_pbcpg()` reads a samplesheet of PacBio HiFi **`pb-CpG-tools`**
(`aligned_bam_to_cpg_scores`) BED files (`combined`, `hap1`, or `hap2` `.bed` / `.bed.gz`),
streams counts into a partitioned Parquet methylstore, and returns a `MethylData` object.

## Function Signature

```python
ep.read_pbcpg(
    samplesheet: str,
    treatment_group: str | None = None,
    control_group: str | None = None,
    assembly: str = "unknown",
    store_dir: str = "methyl_store",
    context: str = "CpG",
    reference_fasta: str | None = None,
    groups: list[str] | None = None,
    canonical_only: bool = False,
    merge_strands: bool = True,
    n_jobs: int | None = None,
) -> MethylData
```

## Input Format

`pb-CpG-tools` writes 0-based half-open, strand-combined BED files with leading `##`
metadata and `#` column-header lines. epykit skips comment/header lines automatically and
detects both pileup modes:

- **10-column `--pileup-mode count`:** uses exact integer `modified_site_count` (col 7)
  and `unmodified_site_count` (col 8).
- **9-column `--pileup-mode model` (default `pb-CpG-tools` mode):** rounds
  `est_mod_count` (col 7) and `est_unmod_count` (col 8) to `Int32`.

Rows with zero total coverage are dropped. Because `pb-CpG-tools` outputs are already
strand-combined, heuristic `(p, p + 1)` CpG dyad pairing is never applied.

Multiple split files per sample (for example combining multiple SMRT cells or
haplotype files) can be summed by joining paths with `;` in the samplesheet's `path`
column.

## Usage

```python
import epykit as ep

md = ep.read_pbcpg(
    samplesheet="pacbio_samplesheet.csv",
    treatment_group="case",
    control_group="control",
    assembly="hg38",
    store_dir="results/pacbio_store",
    canonical_only=True,
)
```

Sets `md.uns["assay"] = "pacbio"` so QC dashboards and HTML reports recognize native
modification calling (no bisulfite conversion step).

For phased haplotype-resolved ASM analysis (`hap1` / `hap2` BEDs), use
`ep.read_phased_pbcpg()` with either a wide (`sample_id,hap1_path,hap2_path`) or
long (`sample_id,donor,haplotype,path`) samplesheet, then run
[`ep.tl.asm()`](../analysis/longread.md#haplotype-resolved-asm-calling-eptlasm).
