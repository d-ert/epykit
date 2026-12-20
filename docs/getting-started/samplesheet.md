# Samplesheet Format

The three file-list readers (`ep.read_bismark()`, `ep.read_methyldackel()`, and
`ep.read_combined_strand_bed()`) take a samplesheet CSV as their first argument.
(`ep.read_nfcore_methylseq()` takes an nf-core run directory and reads a
two-column `sample_id,group` samplesheet inside it; see
[Read nf-core/methylseq](../io/read-nfcore.md).)

## Required columns

| Column | Type | Description |
|--------|------|-------------|
| `sample_id` | string | Unique identifier for each sample. Used as the partition key in the methylstore (`sample=<sample_id>/`). |
| `group` | string | Group label (e.g. `"tumor"`, `"normal"`, `"KO"`, `"WT"`). Used for treatment/control assignment and multi-group contrasts. |
| `path` | string | Filesystem path to the input coverage file (Bismark `.cov[.gz]`, MethylDackel `.bedGraph[.gz]`, or 12-column combined-strand `.bed[.gz]`). Absolute or relative to the working directory. |

## Minimal example

```csv
sample_id,group,path
tumor_1,tumor,/data/bismark/tumor_1.cov.gz
tumor_2,tumor,/data/bismark/tumor_2.cov.gz
normal_1,normal,/data/bismark/normal_1.cov.gz
normal_2,normal,/data/bismark/normal_2.cov.gz
```

A larger example with relative paths is checked in as
[`samplesheet.example.csv`](samplesheet.example.csv). Column order does not
matter; columns are matched by header name.

## Extra columns (covariates)

Any column beyond `sample_id`, `group`, and `path` is preserved on `md.obs` and
can be used as a covariate in `ep.tl.dmc()` or tile-based `ep.tl.dmr()`.

```csv
sample_id,group,path,sex,batch,age,donor
tumor_1,tumor,/data/tumor_1.cov.gz,M,batch_1,62,D001
tumor_2,tumor,/data/tumor_2.cov.gz,F,batch_2,55,D002
tumor_3,tumor,/data/tumor_3.cov.gz,M,batch_1,71,D003
normal_1,normal,/data/normal_1.cov.gz,M,batch_1,62,D001
normal_2,normal,/data/normal_2.cov.gz,F,batch_2,55,D002
normal_3,normal,/data/normal_3.cov.gz,M,batch_1,71,D003
```

Use these covariates via `formula` or `covariates`:

```python
ep.tl.dmc(md, formula="~ group + age + sex", contrast="group")
# Or in binary mode:
ep.tl.dmc(md, covariates=["age", "sex"])
# Or for tile-based DMRs:
ep.tl.dmr(md, method="tile", design="~ group + batch", covariates=["batch"])
```

## Treatment and control groups

### Binary mode (two groups)

Pass `treatment_group` and `control_group` to designate case (`treatment=1`)
and control (`treatment=0`):

```python
md = ep.read_bismark(
    "samples.csv",
    treatment_group="tumor",
    control_group="normal",
    assembly="hg38",
)
```

Only rows whose `group` column matches one of these two values are included, and
an integer `treatment` (`0`/`1`) column is added to `md.obs`.

### Multi-group mode (3+ groups)

Pass `groups=[...]` instead of `(treatment_group, control_group)`:

```python
md = ep.read_bismark(
    "samples.csv",
    groups=["WT", "KO", "rescue"],
    assembly="hg38",
)
```

When `groups=[...]` is passed without `treatment_group`, no `treatment` column
is created (if `treatment_group` is also passed, `treatment` is set to `1` for
that group and `0` for all others). Use `formula` and `contrast` in
`ep.tl.dmc()` for joint or pairwise tests:

```python
# Joint F-test across all three groups
ep.tl.dmc(md, formula="~ group", contrast="group")

# Pairwise contrast: KO vs WT
ep.tl.dmc(md, formula="~ group", contrast="group[T.KO] - group[T.WT]")
```

## Validation

On load, `ep.read_*` validates the samplesheet:

- Raises `FileNotFoundError` if the samplesheet path does not exist.
- Raises `ValueError` if the file has no data rows or is missing any of `sample_id`, `group`, `path`.
- Raises `ValueError` if neither `(treatment_group, control_group)` nor `groups` is provided.
- Raises `ValueError` if no rows match the requested groups.
- Rows whose `group` does not match the requested groups are skipped.

## File format notes

- The CSV must have a header row (standard Python `csv.DictReader` parsing).
- Paths may be absolute or relative to the current working directory.
- Plain and `.gz`-compressed coverage files are both supported automatically.
