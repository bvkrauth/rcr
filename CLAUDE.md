# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## What this repo is

Implements the estimator from Krauth (2016), "Bounding a linear causal effect using relative
correlation restrictions" (*Journal of Econometric Methods*), in three languages that all share
one computational core:

- **`python/`** — the `rcrbounds` module (`rcrbounds.py`). This is the canonical implementation;
  everything else calls into it.
- **`stata/`** — the Stata package `rcr` (`rcr.ado` + helpers). At runtime it shells out to either
  the Python module (`rcrbounds.py`, preferred on Stata ≥16 with Python configured) or a legacy
  Fortran executable (`rcr.exe` / `rcr`), communicating via plain text input/output files. See
  "Cross-language architecture" below.
- **`r/rcrbounds/`** — the R package `rcrbounds`. It calls the Python module through `reticulate`
  (see `r/rcrbounds/R/rcr.R`); it has no independent computation of its own.
- **`src/`** — deprecated Fortran 95 source for the legacy `rcr`/`rcr.exe` executable, kept only
  for Stata versions without Python support. Not under active development.
- **`bin/`** — prebuilt deprecated Fortran executable `rcr` for Linux. The Windows executable
  `rcr.exe` is only in `stata/` (with its own copy of the Linux `rcr`, which differs from
  `bin/rcr`). There is no macOS build.

Each folder has its own `README.md` (or `readme.md`) with installation/usage details — read the
relevant one before working in that folder.

## Cross-language architecture

- The Python `rcrbounds.py` module serves double duty: as an importable module (`RCR` →
  `.fit()` → `RCRResults`, with `.summary()` / `.rcrplot()`), and as a standalone script invoked
  by Stata (entry point `stata_exe()` near the bottom of the file). When run as a script it reads
  a moment-vector input file and writes result/log/detail files — see `read_data`,
  `write_results`, `write_details` in `rcrbounds.py`.
- `stata/rcr.ado` decides at runtime whether to call Python (`python script rcrbounds.py ...`) or
  the Fortran executable (`winexec`/`shell`), based on Stata version and Python availability. Use
  `rcr_config` (Stata command, `stata/rcr_config.ado`) to diagnose which backend will be used.
- The R package never reimplements the math — it declares the Python `rcrbounds` package with
  `reticulate::py_require()` (in `.onLoad`), and `rcr()` calls into it directly.
- Because of this, a change to the core estimation logic almost always belongs in
  `python/rcrbounds.py`; the Stata and R layers are thin wrappers plus argument/result marshaling.

## Branching/release workflow (see `local-notes.md`)

- Day-to-day work happens on `devel`; `master` is the stable/release branch.
- Before pushing to `devel`: run the full local test and lint suites (Python).
- Before merging `devel` → `master`: rely on the remote GitHub Actions test/lint runs.
- Releases are cut per-language (see "Creating distributions" in `local-notes.md` for the full
  Python PyPI / Stata install procedure) — these are manual, human-driven steps, not something to
  automate unprompted.

## Common commands

### Python (`python/`)

```
cd python
pip install --editable ".[test]" # editable install of rcrbounds, plus pytest and patsy
python -m pytest                  # run the full test suite (settings in pyproject.toml)
python -m pytest --cov            # same, with coverage; fails below the gate in pyproject.toml
pre-commit run --all-files --hook-stage manual  # all lint checks, as CI runs them
ruff check ..                     # lint only (settings in the repo's ruff.toml)
ruff format ..                    # reformat code (line length 88, ruff's default style)
pylint $(git ls-files '*.py')     # must be run from python/ so python/.pylintrc is used
```

Lint checks are defined in `.pre-commit-config.yaml` at the repo root: ruff (replacing flake8,
same rules: pycodestyle, pyflakes, complexity ≤ 10, line length 88), `ruff format` (code is
formatted by the tool, not by hand), a check that `stata/rcrbounds.py` is identical to
`python/rcrbounds.py`, and pylint. Run `pre-commit install` once to run them on
every commit, except pylint, which is in the `manual` stage: it runs only with
`--hook-stage manual` (as CI does). pre-commit installs every hook's tools in its own environments, pylint
included, so the hooks also work from GUI clients such as GitHub Desktop.

Packaging metadata is all in `python/pyproject.toml` (PEP 621); the version is read from
`__version__` in `rcrbounds.py`. Warnings issued by `rcrbounds` itself (its own UserWarnings,
and deprecation warnings it triggers) are turned into test failures (see
`[tool.pytest.ini_options]`); a test that expects a warning must catch it with `pytest.warns`.
`testing/test_doc.py` runs the docstring examples against the local example data.

Run a single test file with `pytest testing/test_rc.py`, or a single test with
`pytest testing/test_rc.py::test_name`. Tests live in `python/testing/`; test file names are
abbreviations of the function/feature under test (e.g. `test_em.py` → `estimate_model`,
`test_rc.py` → `read_data`/`rc_*`). Tests that use the example data read the local copy
`python/testing/rcr_example.dta`, and fall back to downloading it from `sfu.ca` only if that file is missing.

CI runs on pushes, pull requests, manual dispatch, and monthly on `master` (scheduled runs
open a GitHub issue if they fail):
- `.github/workflows/test-python-package.yml` runs pytest on Windows/macOS/Linux across
  Python 3.11, 3.13 and 3.15, plus one job on Python 3.11 with the oldest supported
  dependency versions (the lower bounds in `pyproject.toml`; keep the two in sync).
  The Ubuntu/Python 3.13 job also measures coverage and fails if it drops below
  `fail_under` in `[tool.coverage.report]`.
- `.github/workflows/test-upcoming.yml` (monthly, manual, and on PRs that change it) runs pytest against
  pre-release dependencies and the next, in-development Python version, as an early warning.
- `.github/workflows/lint.yml` runs `pre-commit run --all-files --hook-stage manual` (ruff check,
  ruff format, the Stata copy check, and pylint, all pinned) on Ubuntu/Python 3.13.
- `.github/dependabot.yml` keeps the GitHub Actions versions up to date.
- `local-notes.md` has a yearly maintenance checklist (new Python versions, lower bounds, lint
  tool pins).

`testing/test_script.py` runs `rcrbounds.py` as a script, the way Stata calls it, for both copies.

### R (`r/rcrbounds/`)

Standard R package conventions (devtools/testthat). Tests are in
`r/rcrbounds/tests/testthat/test-rcr.R`. Requires the Python `rcrbounds` module, which reticulate
provides automatically through `py_require()`; with a self-managed Python, install it with
`reticulate::py_install("rcrbounds")` (`install_rcrpy()` is deprecated). Most examples are guarded
with `@examplesIf reticulate::py_module_available("rcrbounds")`, and tests skip without the module
unless `RCRBOUNDS_REQUIRE_PYTHON=true` (set in CI).

`man/` and `NAMESPACE` are generated by roxygen2 from the comments in `R/rcr.R`: edit the comments
and run `roxygen2::roxygenise()` in `r/rcrbounds`, never edit `man/` by hand. CI
(`.github/workflows/test-r-package.yml`) runs R CMD check --as-cran on Linux/Windows/macOS against
the Python code in the same commit, plus one job against the oldest supported PyPI release
(`rcrpy_version_min` in `R/rcr.R`, mirrored in `SystemRequirements`), and checks that `man/` matches
roxygen2 output. `rcr_fit()` checks the installed Python package's version once per session.
`rcr_fit()` passes `cov_type="robust"` as `"nonrobust"` to Python releases without `COV_TYPES`
(3.0.1 and earlier), and `rcr()` keeps the Python object by default with those releases,
since they cannot draw plots from the stored moment vector; remove both when
`rcrpy_version_min` is raised past 3.0.1.

### Stata (`stata/`)

There is no automated Stata test runner; testing is interactive, from within Stata:

```stata
do test                  // in stata/testing — full package test suite
do rcr_example            // in stata/ — basic smoke test
```

Individual `stata/testing/test_*.do` files reproduce specific bugs/features (see
`stata/testing/README.md` for the current list of known-bug repros, e.g. `test_bug012.do`,
`test_bug013.do`, `test_bug014.do`).

### Fortran (`src/`, deprecated)

Windows: `compile.bat` (Intel Fortran Compiler + MKL). Linux: `compile.linux` (gfortran +
OpenBLAS/Netlib LAPACK). Do not extend this code for new features — it's maintained only for
Stata versions that lack Python support. See `src/README.md` for compiler/library setup details.
