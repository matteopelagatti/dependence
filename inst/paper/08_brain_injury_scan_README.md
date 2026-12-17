# Conditional permutation order scan for brain-injury data

This exploratory extension uses exact polynomial mid-ranks and the paper's
Pillai square-order path `(k,k)`, uniform weights, and ceiling
`floor(n^0.31)+1 = 5` at n=135. The ceiling is reduced to the smaller number
of distinct values minus one: pairs involving the three-level GOSE variable
scan orders 1 and 2. This is not a rectangular path that continues expanding
the other variable after GOSE reaches saturation.

The reusable continuous-margin null table from `indepscan_null()` is not used.
Each pair receives its own conditional permutation calibration, preserving
its observed marginal values and ties. This companion application implements
that calibration; it does not modify the exported `indepscan()` API.

For each pair:

1. Form orthonormal polynomial bases of the observed mid-ranks. Their nested
   leading columns yield each Pillai statistic from one cross-product.
   Verify every observed order against the corrected `dependence::indeptest()`.
2. Draw 20,000 random permutations to estimate the per-order upper-tail maps.
   Include equality and use a plus-one correction.
3. Independently draw 49,999 more permutations. Evaluate the minimum mapped
   p-value for the observed data and every calibration permutation using the
   same fixed pilot maps. The scan p-value is `(1 + count)/(49999 + 1)`, with
   the count including ties at the observed minimum. Uniform weighting changes
   the statistic by a common factor only and does not change this p-value.
4. Apply BH separately to the resulting family of 55 scan p-values.

The second stage calibrates order selection, not just the chosen order. The
plus-one permutation p-value is conservative in the presence of atoms; neither
the smallest cell p-value nor an uncorrected selected-order p-value is reported
as the scan p-value. Stored Monte Carlo standard errors describe second-stage
simulation error conditional on the pilot maps; they do not quantify clinical
uncertainty or variability from estimating those maps.

## Running

Load/install the corrected checkout as described in `07_brain_injury_README.md`.

```r
source("C:/GitHub/dependence/inst/paper/07_brain_injury.R")
source("C:/GitHub/dependence/inst/paper/08_brain_injury_scan.R")
run_brain_scan(
  data_file = "path/to/restricted/BrainInjury.csv",
  output_dir = "path/to/new/private/scan_results",
  fixed_results = "path/to/private/fixed_results/brain_results.rds"
)
```

Input identity is checked against the fixed-order run. Seeds, RNG settings,
effective ceilings and package session information are recorded. Outputs contain
summary results, not patient records. The manuscript is not edited by this script.

The comparison with the fixed-order Bartlett test changes both the statistic
(a Pillai scan) and calibration (conditional permutation rather than asymptotic
chi-squared). More discoveries alone cannot establish that scanning improves
power. This analysis was conducted after examining the fixed-order results and
should be identified as exploratory if reported.

## Run on 28 October 2026

The full run (20,000 pilot and 49,999 calibration permutations per pair)
selected 30 pairs after BH adjustment, compared with 26 for the corrected
fixed-order Bartlett analysis; 24 pairs were shared. Its selected set matched
the 30 pairs in the saved Genest run and shared 29 with the saved BRS run.
All 55 observed profiles passed the per-order comparison with the corrected
package. A small tied-data pipeline check also verified reproducibility from
the same seed and the distinct-value ceiling. The last selected adjusted
p-value was approximately 0.0384 and the first nonselected one was 0.0587;
these are Monte Carlo estimates, not exact enumerations.
