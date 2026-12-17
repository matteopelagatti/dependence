# Brain-injury application with polynomial mid-ranks

`07_brain_injury.R` defines `run_brain_injury()`; sourcing it does not run an analysis.
It preserves the original 145-row input, ten row exclusions, language-specific
fluency pooling, 135 observations, eleven variables, order ceiling 3 and
separate BenjaminiÃ¢â‚¬â€œHochberg adjustment over all 55 pairs for each procedure.
The Bartlett and Pillai statistics are requested explicitly. Numeric and ordinal
variables remain numeric and use `ties="average"` explicitly. GOSE has three
observed levels, so its effective order is 2; the other variables use order 3.
Every pair's effective orders are saved. A common order 3 for GOSE is not
available with genuine mid-ranks.

## Package prerequisite

The repository version inspected on 28 October 2026 defaults to random ties.
It also truncated fractional mid-ranks to integer grid indices. The accompanying
correction in `R/indeptest.R` fixes polynomial scores in numeric/numeric and
factor/numeric tests. The application checks the exact order-one Spearman
identity and refuses to run with an affected installation. The fix does not
claim to correct spline scores, `indepscan()` or `depanalysis()`.

Install the corrected checkout (with the usual Windows R build tools), or load
the checkout in a development session with `pkgload::load_all()` before running.
Do not assume version number 1.0 alone identifies the correction. The results
record the loaded method body, package path, versions and session information.

```r
# In a development session; otherwise install the corrected package first.
pkgload::load_all("C:/GitHub/dependence", export_all = FALSE)
source("C:/GitHub/dependence/inst/paper/07_brain_injury.R")

result <- run_brain_injury(
  data_file = "C:/Users/Matteo/Il mio Drive/Articoli e seminari/autodep/R/Code/May2026/data/BrainInjury.csv",
  output_dir = "C:/Users/Matteo/brain_midrank_results"
)
```

Choose a new or empty output directory. The full run requires `dependence`,
`MixedIndTests`, `energy` and `xtable`; it retains 1,000 multiplier replicates
for Genest and 199 permutations for BRS, with explicit per-pair seeds and RNG
kinds. MixedIndTests' `Tn2` p-values are percentages and are divided by 100.
For a fast Bartlett/Pillai-only run, set `run_comparators=FALSE`; its comparison
table then contains only those two procedures. Do not use a low-replicate
pipeline check as the final empirical comparison.

## Outputs and interpretation

- `brain_pairwise.csv`: all p-values, BH-adjusted p-values and decisions.
- `brain_Bn_qvalues.csv` and `table_brain_qvalues.tex`: the updated application table.
- `brain_comparison.csv` and `table_brain_comparison.tex`: discoveries and agreement.
- `brain_tie_comparison.csv`: mid-rank versus first-rank Bn results, recomputed
  using the same current implementation. This is not a reconstruction of an
  unrecorded historical package environment.
- `BrainInjury_heatmap.pdf`, `brain_results.rds`, `run_metadata.txt`.

The RDS contains analysis summaries and metadata, not subject-level records.
Keep all empirical outputs in a private local directory until their sharing
status has been assessed. Do not commit the restricted input data. This script
does not alter manuscript tables automatically: review new results first.

## Validation on 28 October 2026

The corrected checkout passed the new mid-rank regression checks and the
existing order-cap, basis-scale and spline-order checks. On all 55 empirical
pairs, Bartlett and Pillai statistics agreed with an independent `cancor()`
calculation on powers of exact mid-ranks; the largest absolute discrepancy
was 1.4e-12. The mid-rank analysis selected 26 pairs for each statistic at
BH-adjusted 0.05. These counts are new results, not confirmation of the old
manuscript numbers. Empirical output files are kept outside the repository.
The complete comparator run also finished at the configured 1,000 multiplier
replicates and 199 permutations: Genest and BRS each selected 30 pairs, of
which 24 were also selected by Bn. These resampling results are specific to
the recorded seeds, software versions and replicate counts.
