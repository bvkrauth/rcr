# rcr 3.01.00 (Stata)

## Changes in results

* Variables are centered at their (weighted) means before estimation, so
  standard errors no longer depend on adding constants to the data (#11).
  Standard errors also no longer depend on the units of the variables.
* Correct bounds and standard errors when the `lambda()` range is
  unbounded (#10), and near betaxInf with a single control (#86).
* `rcrplot` works for values of betax outside (-50, 50) (#13).

## Changes in behaviour

* `details` saves its data in the frame `rcr_details` (Stata 16+) and
  leaves the data in memory alone. Older versions of Stata replace the
  data in memory, as before, with a note.
* When the treatment is uncorrelated with the controls, betaxInf and
  lambda0 are reported as omitted instead of failing with r(504).
* When the identified set is empty or the model is not identified, `rcr`
  stops with r(498) and an explanation, rather than reporting bounds of
  zero.
* Warnings are shown once, below the results, and stored in
  `e(warnings)`. Notes below the results explain undefined estimates,
  infinite bounds and use of the Fortran version. New `e(exe)`.
* An unsupported `citype()` or `exe()` stops with r(198) before any
  calculation. With no usable external program, `rcr` stops with r(498)
  and points to `rcr_config`.
* `test_betax` handles infinite bounds.
* `rescale()` accepts `auto`.

## Bug fixes

* `rcr` works when the ado folder or Stata's temporary folder has a space
  in its path. If Stata's Python integration cannot be used because of
  such a space, `rcr` says so and falls back to the Fortran version.
* Replaying `rcr` after another estimation command now stops with r(301).

## Other

* `rcr_config` recommends installing missing Python modules with pip into
  the Python that Stata uses, rather than installing Anaconda (#79).
* The help files document that the default standard errors are
  heteroskedasticity-robust.
* The Python version of the external program needs Python 3.11 or later.

# rcr 3.00.01 (Stata)

* Last release before this file was started.
