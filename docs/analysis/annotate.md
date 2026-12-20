# Annotation

`ep.tl.annotate(md)` maps DMC and DMR results to gene features and CpG-island
context. It annotates every `dmc*` table in `md.varm` and the DMR table in
`md.uns["dmr"]` in a single call.

## Basic Usage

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
ep.tl.dmc(md)
ep.tl.dmr(md)

# Annotate with GENCODE GTF and CpG islands
ep.tl.annotate(
    md,
    gtf="gencode.v44.annotation.gtf.gz",
    cpg_islands="cpg_islands.bed",
)

# Annotated DMC results
ann_dmc = md.varm["dmc_lr_annotated"]
print(
    ann_dmc.select(
        ["chrom", "pos", "meth_diff", "qvalue", "feature_type", "gene_name", "nearest_tss_gene"]
    )
)
```

## Gene Feature Annotation

Provide either a GTF file (GENCODE / Ensembl) via `gtf=` or a UCSC
`refGene.txt[.gz]` file via `refgene=` (keyword-only) to assign each CpG or
DMR to gene features.

### From GTF (GENCODE / Ensembl)

```python
ep.tl.annotate(md, gtf="gencode.v44.annotation.gtf.gz")
```

### From UCSC `refGene.txt`

UCSC `refGene.txt` is HOMER's default gene catalog. It is curated and
protein-coding-biased, which often yields high gene-name recall for
methylation studies:

```python
ep.tl.annotate(md, refgene="refGene.txt.gz")
```

!!! note "Provide one source, not both"
    Pass either `gtf=` or `refgene=`, not both (providing both raises
    `ValueError`). Note that UCSC `refGene` does not carry GTF-style UTR
    records or gene biotypes, so `5UTR`, `3UTR`, and `noncoding` intervals
    fall through to `exon` / `intron` on `refgene=` inputs.

### Gene Features (8 HOMER Categories)

By default, `annotate_features()` builds all 7 overlap classes in
`ep.HOMER_FEATURES` plus the `"intergenic"` fallback, yielding 8 categories in
strict HOMER-style priority order (lowest number wins when multiple features
overlap a site):

| Priority | `feature_type` | Definition |
|----------|----------------|------------|
| 0 | `promoter` | Within `promoter_upstream_bp` upstream to `promoter_downstream_bp` downstream of TSS (default `-2000` to `+200` bp) |
| 1 | `5UTR` | 5' untranslated region (`five_prime_utr` in GTF) |
| 2 | `3UTR` | 3' untranslated region (`three_prime_utr` in GTF) |
| 3 | `TTS` | Transcription termination site window (`-100` to `+1000` bp around TES) |
| 4 | `exon` | Exonic region |
| 5 | `intron` | Intronic region (complement of unioned exons within a gene body) |
| 6 | `noncoding` | Non-coding gene body (non-`protein_coding` biotype in GTF) |
| 7 | `intergenic` | Fallback for sites/regions not overlapping any feature interval |

Pass `features=("promoter", "exon", "intron")` (keyword-only) if you want a
narrower feature set instead of the full HOMER catalog.

### Gene Type Filter

Restrict the gene catalog to specific biotypes before building feature
intervals and the nearest-TSS index:

```python
# Keep only protein-coding genes (drop lincRNAs, pseudogenes, etc.)
ep.tl.annotate(md, gtf="gencode.v44.gtf.gz", gene_type_filter="protein_coding")
```

Works with both GTF (`gene_type` / `gene_biotype`) and refGene (`NM_*` as
`protein_coding`, `NR_*` as non-coding).

## CpG-Island Context

Provide a UCSC CpG-island BED file to classify each site or region by
proximity to CpG islands:

```python
ep.tl.annotate(md, gtf="gencode.v44.gtf.gz", cpg_islands="cpg_islands.bed")
```

| `cpg_context` | Definition |
|---------------|------------|
| `island` | Inside a CpG island |
| `shore` | Within 2 kb flanking a CpG island |
| `shelf` | 2--4 kb flanking a CpG island |
| `open_sea` | More than 4 kb from any CpG island |

!!! note "Chromosome-name validation"
    Both `annotate_features()` and `annotate_cpg_islands()` raise `ValueError`
    if zero chromosome names overlap between the sites and the annotation file
    (e.g. `chr1` vs `1`), and warn if fewer than 50% of site chromosomes are
    covered.

## Output Columns

### Core Annotation Columns

| Column | Polars dtype | Description |
|--------|--------------|-------------|
| `gene_id` | `Utf8` | Gene identifier of the highest-priority overlapping feature (`""` if intergenic) |
| `gene_name` | `Utf8` | Gene symbol of the highest-priority overlapping feature (`""` if intergenic) |
| `feature_type` | `Utf8` | Highest-priority overlapping feature (one of the 8 HOMER categories above) |
| `distance_to_tss` | `Float32` | Signed distance in bp from site/region midpoint to the assigned gene's TSS (`-` strand flipped so positive = downstream; `NaN` if intergenic) |
| `cpg_context` | `Utf8` | Added when `cpg_islands=` is supplied: `"island"`, `"shore"`, `"shelf"`, or `"open_sea"` |

### Multi-Annotation Columns (`multi_annotation=True`, default)

By default, epykit also adds four annotatr/HOMER-style columns:

| Column | Polars dtype | Description |
|--------|--------------|-------------|
| `nearest_tss_gene` | `Utf8` | Gene symbol of the nearest TSS on the same chromosome |
| `nearest_tss_distance` | `Int32` | Signed bp distance to the nearest TSS (negative = upstream, flipped for `-` strand) |
| `all_overlapping_genes` | `List(Utf8)` | List of all gene names whose feature interval overlaps this position |
| `all_overlapping_features` | `List(Utf8)` | List of all feature types overlapping this position (e.g. `["intron", "promoter"]`) |

When exported to TSV/CSV (via `tsv=` auto-emit or `ep.export.dmc_to_tsv` /
`dmr_to_tsv`), `List(Utf8)` columns are flattened into strings joined by
`"; "`.

```python
# Disable multi-annotation for the narrow 4-column feature output
ep.tl.annotate(md, gtf="gencode.v44.gtf.gz", multi_annotation=False)
```

## Significant-Only Annotation

By default (`significant_only=True`), only DMCs with `qvalue < alpha` (default
`0.05`) are annotated to avoid excessive memory usage on whole-genome tables:

```python
# Annotate all CpGs regardless of significance (targeted panels / subsets)
ep.tl.annotate(md, gtf="gencode.v44.gtf.gz", significant_only=False)

# Custom significance threshold
ep.tl.annotate(md, gtf="gencode.v44.gtf.gz", alpha=0.01)
```

## Where Results Are Stored & TSV Auto-Emit

- **DMC annotations**: stored in `md.varm["dmc_<test>_annotated"]`; the
  original un-annotated table in `md.varm["dmc_<test>"]` is preserved.
- **DMR annotations**: applied in place to `md.uns["dmr"]` using each region's
  `start`--`end` span, adding both gene features and CpG-island context so
  region-level charts (`ep.pl.genomic_context_bar(md, level="dmr")`,
  `ep.pl.cpg_island_pie(md, level="dmr")`) work directly.
- **Metadata**: stored in `md.uns["annotation"]`.
- **Auto-emitted TSV**: by default, `ep.tl.annotate()` writes the annotated
  DMC table to `<analysis_root>/results/dmc_annotated.tsv` (with `List(Utf8)`
  columns joined by `"; "`). Pass `tsv=False` to disable, or `tsv="path.tsv"`
  / `tsv="path.csv"` to override.

## Parameters

Parameters after `multi_annotation` are **keyword-only**.

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `md` | MethylData | required | Analysis object |
| `gtf` | str \| None | `None` | Path to GENCODE / Ensembl GTF file |
| `cpg_islands` | str \| None | `None` | Path to CpG-island BED file |
| `significant_only` | bool | `True` | Annotate only DMCs with `qvalue < alpha` |
| `alpha` | float | `0.05` | Significance threshold when `significant_only=True` |
| `promoter_upstream_bp` | int | `2000` | Promoter window upstream of TSS |
| `promoter_downstream_bp` | int | `200` | Promoter window downstream of TSS |
| `clear_gtf_cache` | bool | `True` | Clear in-memory GTF cache and run GC after annotation |
| `multi_annotation` | bool | `True` | Add `nearest_tss_*` and `all_overlapping_*` columns |
| `refgene` | str \| None | `None` | Keyword-only. Path to UCSC `refGene.txt[.gz]` file |
| `gene_type_filter` | str \| list[str] \| tuple[str, ...] \| None | `None` | Keyword-only. Restrict gene catalog to specific biotypes |
| `features` | list[str] \| tuple[str, ...] \| None | `None` | Keyword-only. Override feature classes (default: all 7 in `HOMER_FEATURES`, plus `"intergenic"` fallback) |
| `tsv` | str \| bool \| None | `None` | Keyword-only. Auto-emits `<analysis_root>/results/dmc_annotated.tsv` when `None`/`True`; `False` disables; path overrides (`.csv` switches delimiter to commas) |
| `csv` | str \| None | `None` | Keyword-only. Deprecated alias for `tsv` (emits `DeprecationWarning`) |

## Full Example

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
ep.tl.dmc(md)
ep.tl.dmr(md)

ep.tl.annotate(
    md,
    gtf="gencode.v44.annotation.gtf.gz",
    cpg_islands="cpg_islands.bed",
    gene_type_filter="protein_coding",
    significant_only=True,
    alpha=0.05,
)

# Inspect annotated DMCs
ann = md.varm["dmc_lr_annotated"]
print(ann.group_by("feature_type").len().sort("len", descending=True))

# Inspect annotated DMRs
dmrs = md.uns["dmr"]
print(
    dmrs.select(
        ["chrom", "start", "end", "mean_meth_diff", "feature_type", "nearest_tss_gene", "nearest_tss_distance"]
    )
)
```
