# rcrbounds 3.1.0

## Breaking changes

* Python 3.11 or later is required (3.9 and 3.10 are no longer supported).
  The minimum versions of the dependencies are now numpy 1.26, pandas 2.0,
  scipy 1.11 and matplotlib 3.7.
* `cov_type="nonrobust"` is renamed `cov_type="robust"`, which is the
  default. These standard errors have always been
  heteroskedasticity-robust; only the name has changed. The old name still
  works, with a `FutureWarning`.
* With weights, the default standard errors use the sandwich
  (linearization) estimator, so `cov_type="robust"` and
  `cov_type="cluster"` with no `groupvar` now agree (#114). Weighted
  clustered standard errors also change. Unweighted standard errors do not
  change.
* The Imbens-Manski confidence interval uses the bound itself when its
  standard error is zero, and gives `nan` when it is `nan`, as the other
  interval types do (#110).

## New features

* `rc_curve()` calculates the rc(effect) function from a moment vector, and
  `RCR.moment_vector()` returns the moment vector used in estimation.
* `COV_TYPES` lists the supported values of `cov_type`.
* Controls that are exact linear functions of the other controls are
  dropped with a warning, rather than giving silently wrong estimates.
* A warning when the identified set is empty.
* Clear errors for missing, infinite or non-numeric data and for negative
  weights.

## Bug fixes

* Standard errors no longer depend on the units or means of the variables:
  data are centered before the moments are computed (#11), and numerical
  derivatives are scaled to the data.
* Correct bounds and standard errors when `rc_range` is unbounded (#10),
  and near `effect_inf` with a single control (#86).
* No crash when the treatment is uncorrelated with the controls, or with
  `cov_type="cluster"` and no `groupvar`.
* `fit()` with new arguments (such as `rc_range`) no longer fails on models
  with weights or groups.
* The example data are loaded over https.

# rcrbounds 3.0.1

* Last release before this file was started.
