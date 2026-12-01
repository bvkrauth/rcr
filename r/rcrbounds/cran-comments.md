## Submission

This is the first CRAN submission of rcrbounds.

The package is an R interface to the 'rcrbounds' Python module, called
through 'reticulate'. Following the reticulate guidance for packages:

* The Python requirement is declared with `reticulate::py_require()` in
  `.onLoad()`, and the module is imported with `delay_load = TRUE`, so
  loading the package does not start Python.
* Examples are wrapped in `@examplesIf reticulate::py_module_available("rcrbounds")`,
  and tests are skipped when the module is not available.

## R CMD check results

0 errors | 0 warnings | 1 note

* This is a new submission.

The package is checked on GitHub Actions (Linux, macOS and Windows with
R release; Linux with R oldrel-1 and R devel), with the Python module
installed so that the examples and tests run.
