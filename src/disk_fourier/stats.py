"""Statistical tests for the science analysis.

Will do:
- Spearman correlation with bootstrap CIs: at least 5000 resamples of galaxies,
  each resample also perturbing every measurement within its errors.
- Permutation p-values.
- Partial Spearman: rank-transform the variables, then regress out the
  controls.
- Mass-matched control samples by nearest neighbour in log M*, z and b/a with a
  caliper, plus a match-quality report.
- Mann-Whitney and Anderson-Darling tests with Cliff delta as the effect size.
- ROC AUC with a bootstrap CI.

Every function gets a pytest test on synthetic input with a known answer.

Nothing here is implemented yet.
"""
