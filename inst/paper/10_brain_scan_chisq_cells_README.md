# Chi-squared component scores in the conditional permutation scan

This experiment replaces pilot-based component tail probabilities by
`pchisq(P_n(k,k), df=k^2, lower.tail=FALSE)`. It retains polynomial mid-ranks,
uniform weights, the same square-order ceiling (5, or 2 for GOSE pairs), and
49,999 permutations to calibrate the final minimum. BH adjustment is applied
to the 55 final permutation p-values.

The chi-squared values provide an order-specific transformation of each
component statistic. They are not the final scan p-value. Conditional on the
observed marginal values, the same deterministic transformation is applied
to the observed pairing and every calibration permutation. Thus the final
plus-one permutation test remains valid even when the component chi-squared
approximations are imperfect. Its power and minimizing order can differ from
those of the empirical-map scan. This calibration argument does not establish
the paper's growing-order consistency theorem for the new variant.

## Functions and comparison design

Source `07_brain_injury.R`, `08_brain_injury_scan.R`, then
`10_brain_scan_chisq_cells.R`, with the corrected package loaded.

- `brain_scan_chisq_pair(x, y, K=5, B=49999, seed=...)` runs the new variant
  directly, without drawing or discarding a pilot batch. Log chi-squared tails
  avoid underflow. Equality is included in the final permutation comparison.
- `run_brain_scan_cell_comparison(data_file, previous_scan, output_dir)`
  performs the paired assessment on all 55 brain-injury pairs. `previous_scan`
  is the saved `brain_scan_results.rds` from script 08. Restricted input
  records are read in place; outputs contain only summaries and metadata.

The paired experiment reproduces the original 20,000-draw pilot and uses
identical 49,999 outer permutations for both scoring rules. It checks that
all original empirical-map p-values are reproduced before saving results.
Differences therefore reflect the scoring rules on the shared simulated
sample, rather than independent simulation noise. The paired Monte Carlo
standard errors for the differences are conditional on the estimated pilot
maps; they do not include variability in estimating those maps.

Stage timings are recorded separately. The empirical total comprises setup,
pilot generation/sorting, outer simulation and empirical scoring. The
chi-squared total comprises the same setup and outer simulation plus
chi-squared scoring. These are sums of measured stages from a shared run,
not two independently timed complete executions. The standalone chi-squared
function omits the pilot, reducing generated permutations from 69,999 to
49,999 per pair (28.6% fewer).

Output `brain_scan_cell_comparison.csv` contains both final p-values and
BH-adjusted p-values, minimizing orders, decision changes and timings.
No manuscript text or default analysis is changed by this experiment.

## Results inspected on 29 October 2026

The completed run passed the single-order permutation identity check and
empirical-map compatibility check. All 55 empirical-map scan p-values
reproduced the preceding analysis using the same seeds and settings.

| Quantity | Empirical component tails | Chi-squared component tails |
|---|---:|---:|
| BH discoveries at 0.05 | 30 | 30 |
| Largest selected adjusted p-value | 0.03843 | 0.03535 |
| Smallest nonselected adjusted p-value | 0.05869 | 0.06078 |
| Sum of measured stages, seconds | 96.74 | 72.45 |

The selected sets are identical, so both also reproduce the 30 pairs selected
by the saved Genest run. Estimated computation falls by 25.1%, corresponding
to a speed ratio of 1.34. P-values are not identical: the largest absolute
adjusted-p-value difference is approximately 0.0556 (BDAE-GCS). The minimizing
order differs for seven pairs. These findings support the simpler component
calibration for this dataset; they are not evidence of unchanged power or
identical numerical results across other designs.

The manuscript still describes the empirical component-tail calibration.
Timing information has not been added to the manuscript.
