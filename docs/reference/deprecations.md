# Deprecations

Every deprecated name below still works and emits a warning naming its
replacement. A deprecated surface stays until a future release explicitly
removes it.

## Retained Names and Replacements

| Deprecated | Use instead | Warning | Schedule |
|---|---|---|---|
| `ep.pp.unite(md, type=...)` | `ep.pp.set_unite_type(md, type=...)`. Same semantics; the name reflects that it writes a lazy state marker rather than materialising a join. | `DeprecationWarning` on call | Announced for 2.0 |
| `log2_odds_ratio` column in `md.varm["dmc_<test>"]` (NaN-filled since 0.7.5) | `log2_odds_ratio_pooled` for `lr`, `fisher`, and `welch_t`; `coef_treatment_log2` for `glm` and `glm_contrast`. | `FutureWarning` on every `tl.dmc` call | A future major release |
| `csv`, `csv_full`, `csv_alpha` keywords on `tl.qc`, `tl.dmc`, `tl.dmr`, and `tl.annotate` | `tsv`, `tsv_full`, `tsv_alpha`. When both are given the `tsv*` value wins. | `DeprecationWarning` when any `csv*` value is passed | A future release |
| `--csv`, `--no-csv`, `--csv-alpha`, `--csv-full` CLI flags and `EPYKIT_NO_AUTO_CSV` | `--tsv`, `--no-tsv`, `--tsv-alpha`, `--tsv-full`, and `EPYKIT_NO_AUTO_TSV`; see the [CLI Reference](../cli/index.md). | Logged warning when any `csv` flag or env var is used | A future release |
| Top-level `epykit.process_chromosomes_dmc`, `epykit.apply_multiple_testing_correction`, `epykit.empirical_fdr_for_dmc`, `epykit.fisher_exact_vectorized`, `epykit.shrink_meth_diff` | `from epykit.dmc import ...`, or `ep.tl.dmc`. | `DeprecationWarning` on attribute access (`__getattr__`) | A future major release |
| `MethylData._analysis_root` | `MethylData.analysis_root` | `DeprecationWarning` on read or write | Announced for 2.0 |
| `tl.dmc(use_smoothed=True)` pseudo-count path | `tl.dmc(smoothing=True)`, the DSS-style moving average over raw counts. | `DeprecationWarning` on call | A future minor release |

The `log2_odds_ratio` column is the only retained deprecation that appears in
result tables. It is always `NaN`; read `log2_odds_ratio_pooled` or
`coef_treatment_log2` instead (see [DMC Output Columns](../analysis/dmc.md#output-columns)).

## Keyword Names and File Formats Are Separate

`tsv` names the keyword, not the delimiter. The path suffix selects the
delimiter: `tsv="out.tsv"` writes tab-delimited text and `tsv="out.csv"`
writes comma-delimited text. The deprecated `csv` keyword follows the same
rule (`csv="out.tsv"` still writes tabs). See [Tabular Exports](../export/tables.md).

## Schedule History

- `log2_odds_ratio` was previously announced for 0.8, 1.1, and 1.2; 1.2
  retains it and its warning now says "a future major release".
- The five top-level DMC names demoted in 1.0 were previously announced for
  removal in 1.2; 1.2 retains the `__getattr__` shim and schedules removal for
  "a future major release".
- `pp.unite()` and `MethylData._analysis_root` are scheduled for 2.0.
- The `csv*` keyword/CLI aliases and `tl.dmc(use_smoothed=True)` are scheduled
  for future releases.

Full historical release notes are preserved in the root
[`CHANGELOG.md`](https://github.com/d-ert/epykit/blob/main/CHANGELOG.md).
