# rcrbounds (development version)

First release on CRAN, planned as version 1.0.0.

## Breaking changes

* `rcr()` no longer keeps the Python object by default (`pyobj = FALSE`),
  since no method needs it. Use `pyobj = TRUE` for direct access to the
  Python package's results.
* `summary()` labels its test statistics "z value" and "Pr(>|z|)" rather
  than "t value" and "Pr(>|t|)", since the p-values are based on the
  normal distribution.
* `confint()` labels its columns as `stats::confint()` does (for example
  "2.5 %" rather than "2.5  %").
* `plot()` stops with an error if the result has no Python object (it was
  estimated with `pyobj = FALSE`, or loaded from a file), rather than
  re-estimating the model.
* `install_rcrpy()` is deprecated and will be removed in a future version
  (#88); see below. It now takes `pip` and `...`, which are passed on to
  `reticulate::py_install()`, instead of `method` and `conda`.

## New features and improvements

* `rcr()` stores the moment vector (`moments`), and `plot()` and
  `rc_curve()` calculate the `lambda(beta_x)` function from it, so they
  work on `rcr` objects loaded from a file or estimated with
  `pyobj = FALSE`. No method needs the Python object any more. This needs
  a version of the rcrbounds Python package released after 3.0.1.
* `confint()`, `summary()` and `effect_test()` compute the confidence
  interval and test for the causal effect with the rcrbounds Python
  package's own code, rather than a copy in R, so the R and Python
  results always agree (#111). They still work on `rcr` objects that
  have no Python object (loaded from a file, or estimated with
  `pyobj = FALSE`), since they need only the coefficients and their
  covariance matrix. `effect_test()` checks that `h0` is a single number.
* New `rc_curve()` returns the `lambda(beta_x)` function as a data frame,
  for plotting with other graphics packages such as ggplot2. It is the
  counterpart of the `details` option in Stata (#109).
* `plot()` can shade the range of `rc` and the identified set for the
  effect (`idset = TRUE`), leave out the `effectInf` and `rcInf` lines
  (`effect_inf_line`, `rc_inf_line`), and add a legend (`legend`, with
  options for `legend()` in `legend_args`), like
  `rcrplot()` in Python (#109). A title can be added with `main`, as
  before.
* The package declares its Python requirement with
  `reticulate::py_require()`, so reticulate sets up a Python environment
  with the rcrbounds Python package automatically. Users who manage their
  own Python environment can install the package with
  `reticulate::py_install("rcrbounds")`. This requires reticulate 1.41 or
  later.
* The package declares which versions of the rcrbounds Python package it
  supports (currently >= 3.0.1 and < 4.0), and gives a clear error if an
  unsupported version is installed in a Python environment you manage
  yourself.
* New `nobs()` method. `rcr()` results now include the number of
  observations, the number of clusters and the `rc_range` used, and
  `summary()` reports them (#108).
* Warnings from the Python code (such as "Inaccurate SE") are now issued
  as R warnings, so they can be caught with `suppressWarnings()` or
  `tryCatch()`. Before, Python printed them to the console directly.
* The documentation now says that the default standard errors are robust
  to heteroskedasticity, as they always have been, and that `cluster`
  also makes them robust to correlation within clusters (#104, #107).
  `rcr_fit()`'s `cov_type` is now `"robust"` by default; `"nonrobust"`,
  the old name for the same standard errors, is deprecated.
* `rcr()` checks its formula and `rc_range` and gives clear error messages.
* `confint()` and `summary()` check `level` and `citype`. In particular,
  `level = 95` is now an error rather than a table of `NaN`.

## Bug fixes

* With weights, the standard errors now use the sandwich (linearization)
  estimator, which treats the weights as sampling weights, with or
  without `cluster` (#114). Before, the standard errors without `cluster`
  used a different formula, and those with both `cluster` and `weights`
  did not add up the weighted scores within each cluster. This fix is in
  the rcrbounds Python package, so it needs a version released after
  3.0.1.
* `cluster` is now evaluated like `weights`: it can name a column of
  `data`, and it is subject to `subset` and `na.action`. Before,
  `cluster = id` failed unless `id` existed outside `data`, and clustering
  failed whenever observations were dropped.
* The Imbens-Manski confidence interval no longer becomes `(-Inf, Inf)`
  when the standard errors are zero.

# rcrbounds 0.2.0

* Development version, installed from GitHub.
