# Workflow notes

These notes are here to remind me how to perform basic maintenance and testing
procedures.  They are specific to my computer and Python/Stata/R/git setup.

Workflow:

- Before posting commits to the devel branch:
  - Run the full set of local tests.
  - Run the full set of local lints.
- Before accepting pull requests from the devel branch
  to the master branch:
  - Run the full set of remote tests.
  - Run the full set of remote lints.
- Before releasing a distribution:
  - Install a test distribution.
  - Run the full set of install tests on the test distribution.
- Immediately after releasing a distribution:
  - Install the released distribution.
  - Run the full set of install tests on the released distribution.

## Keeping up with new Python and package versions

Most of this is automatic:

- On the 1st of each month, GitHub reruns the full test suite on `master`
  against the latest releases of Python's packages
  (`.github/workflows/test-python-package.yml`). It also runs the tests
  against pre-release packages and the next Python version, still in
  development (`.github/workflows/test-upcoming.yml`).
- If a scheduled run fails, it opens a GitHub issue titled
  "Scheduled CI failure: ..." (or comments on the open one). A failure in
  "Test Upcoming Releases" is an early warning: something will break when
  that version is released, so there is usually time to fix it. Until
  numpy, scipy etc. publish wheels for the next Python version (usually
  around its beta releases in May), that job skips its tests with a notice.
- GitHub pauses scheduled workflows in a public repository after 60 days
  with no activity, and sends an email. To restart them, go to the Actions
  tab, select each workflow, and click "Enable workflow".
- Dependabot opens a pull request to `devel` when a GitHub Action used in
  the workflows has a new version (`.github/dependabot.yml`).

Once a year, ideally in the fall after the new Python version comes out in
October:

1. Add the new Python version to the test matrix in
   `test-python-package.yml` (the matrix tests the oldest supported
   version, the newest, and one in between, which also runs the coverage
   check), and move `test-upcoming.yml` on to the next
   development version (the `python-version` in both of its jobs).
2. Drop Python versions that have reached end of life (see
   <https://devguide.python.org/versions/>). Raise `requires-python` in
   `python/pyproject.toml`, and raise the dependency lower bounds there and
   in the "oldest" job of `test-python-package.yml` to match. The scientific
   packages follow <https://scientific-python.org/specs/spec-0000/>, which
   is a good guide to reasonable lower bounds.
3. Update the lint tools: run `pre-commit autoupdate` from the repo root,
   and update the pinned pylint and pre-commit versions in
   `.pre-commit-config.yaml` and `.github/workflows/lint.yml`. Fix any new
   lint findings.
4. Check the Actions tab for warnings (such as deprecated runner images) and
   merge any open Dependabot pull requests.
5. If anything changed in `rcrbounds.py`, release new Python and Stata
   distributions (see below). Users only get a fix through a release: the R
   package installs rcrbounds from PyPI, and the Stata package includes its
   own copy of `rcrbounds.py`.

Don't add upper bounds to the dependency versions (such as `pandas<3`). They
stop rcrbounds from being installed alongside newer packages.

## Python version

### Local testing and linting for Python

"Local" tests are conducted on my computer on the version of `rcrbounds.py` in
this folder (or more generally, on the version in the current working
directory).

#### Test setup for Python

1. Open a command prompt and go to the `Python` folder.
2. Get current installed Python version with:  
   `python --version`
3. Set up a virtual environment with:  
   `python -m venv .venv`
4. Activate the virtual environment with:
   `.venv\Scripts\activate`
5. Install rcrbounds, its dependencies, and the testing tools with:  
   `python -m pip install --editable ".[test]" pylint pre-commit`  
   (from the `python` folder; this installs rcrbounds and its dependencies
   numpy, pandas, scipy, statsmodels and matplotlib, plus pytest, patsy and
   pytest-cov). pylint is only needed to run it by hand, since the pre-commit
   hook installs its own copy.
6. Run `pre-commit install` once from the repo root.

Other virtual environment commands:

- Check which python is active (it should be the one in `.venv`) with  
  `Get-Command python` (PowerShell) or `where python` (command prompt)
- Deactivate the current venv with  
  `deactivate`
- Remove the venv by deleting the `.venv` folder *after* deactivating.

#### Smoke tests for Python

To perform an interactive test of basic functionality:

1. Execute:  
   `python -i rcr_example.py`  
   to run the basic example.
2. Execute:  
   `python -i rcr_example.py all`  
   to run and display some additional examples.

#### Unit tests for Python

Once basic functionality has been established, a full set of unit tests can be
performed by following these steps:

1. Execute:  
   `python -m pytest`  
   to run the full set of unit tests.

#### Linting for Python

To lint locally:

1. Execute (from the repo root):  
   `pre-commit run --all-files --hook-stage manual`  
   to run all the lint checks that CI runs:
   - ruff, a fast linter that replaces flake8 (same rules; settings in
     `ruff.toml`). To lint a particular file, execute `ruff check rcrbounds.py`.
   - `ruff format`, which formats the code (line length 88). The hook fixes
     the files in place, so just stage the changes and commit again. To
     format by hand, execute `ruff format rcrbounds.py`.
   - a check that `stata/rcrbounds.py` is an exact copy of `python/rcrbounds.py`.
   - pylint, a more extensive linter (settings in `python/.pylintrc`). It is
     slow, so it runs only with `--hook-stage manual`, not on each commit. To
     run it alone, execute
     `pre-commit run pylint --all-files --hook-stage manual`.
2. After `pre-commit install`, these checks (except pylint) also run
   automatically on the files changed in each commit, including commits made
   from GitHub Desktop.
   pre-commit installs ruff and pylint (with rcrbounds' dependencies) in its
   own environments, so the first run takes a minute or two.

### Remote testing for Python

Remote tests are automatically run by GitHub on every pull request, on every
push to the `devel` and `master` branches, and on request (the "Run workflow"
button on the Actions tab). The tests are run on virtual machines, and include:

1. Running the unit tests on virtual Windows, MacOS, and Linux machines running
   Python 3.11, 3.13 and 3.15, plus one Linux job on Python 3.11 with the
   oldest dependency versions allowed by `python/pyproject.toml`.
   - The virtual environments start out "clean" and install all required
     dependencies, so they are cleaner tests than the local ones.
2. Running the same pre-commit lint checks (ruff check, ruff format, the
   Stata copy check, and pylint) as are run locally, with pinned versions.
3. Measuring test coverage, and failing if it drops below the level set in
   `python/pyproject.toml`.

### Install testing for Python

"Install" tests are conducted on my computer on an installed distribution of the
RCRBOUNDS package, making sure dependencies are handled correctly.

1. Create a new (empty) folder, copy the `python/testing` folder to
   `[new folder]/testing` and `python/pyproject.toml` to
   `[new folder]/pyproject.toml` (so pytest uses the same settings as in the
   repo, including failing on unexpected rcrbounds warnings), and go to the
   new folder.
2. Create and activate a virtual environment:
   - Create the virtual environment with:  
     `python -m venv .venv`
   - Activate the virtual environment with:
     `.venv\Scripts\activate`
   - Install pytest and patsy (the tests need both) with:
     `python -m pip install pytest patsy`
3. Install the version of RCRBOUNDS you wish to test:
   - To install the public distribution posted at PyPi:  
     `python -m pip install rcrbounds`
   - To install the test distribution posted at PyPi:  
     `python -m pip install -i https://test.pypi.org/simple/ rcrbounds`
   - To install the local version of the test distribution in the dist folder:  
     `python -m pip install --no-index --find-links="C:\Users\brian\Desktop\GitHub repos\rcr\python\dist" rcrbounds`  
   - To install the local rcrbounds.py file (including all dependencies), go to
     its folder location and allow the installation to be editable:  
     `python -m pip install --editable .`  
     Note that "editable" means changes to rcrbounds.py will be immediately
     reflected in the installed version.
4. Execute:  
   `pytest`  
   to run the full set of unit tests.
   - Note that `pytest` uses the version of `rcrbounds.py` that was installed in
     step 3, while `python -m pytest` would use the version in the current
     folder.
5. To uninstall the version of RCRBOUNDS you have installed, execute the shell
   command:  
   `python -m pip uninstall rcrbounds`  
   Note that this will not uninstall the dependencies, so a full install test
   requires creating a new virtual environment

### Creating a Python distribution

To create a distribution for the Python module:

1. Edit the version number (`__version__`) near the top of `rcrbounds.py`.
   `pyproject.toml` reads it from there, and the Stata log file reports it.
2. Update build and twine:  
   `python -m pip install --upgrade build`  
   `python -m pip install --upgrade twine`
3. Delete any old distributions in the dist folder.
4. Build the distribution:  
   `python -m build`  
   This will create a distribution (in both `.whl` and `.tar.gz` formats) in the
   dist folder.
5. Log into testpypi and go to <https://test.pypi.org/manage/account/#api-tokens>
   to get an API token.
6. Upload the packages to testpypi:  
   `python -m twine upload --repository testpypi dist/*`  
   You will be asked for the API token.
7. If necessary, uninstall the current rcrbounds:  
   `pip uninstall rcrbounds`
8. Wait a minute or two and install the test rcrbounds:  
   `pip install -i https://test.pypi.org/simple/ --no-deps rcrbounds`  
   The `--no-deps` prevents pip from installing any dependencies from testpypi
   since they might be nonstandard.
9. Use pytest to "install test" the package as described above.
10. Log into pypi and get an API token.
11. Upload the packages to pypi:  
    `python -m twine upload dist/*`  
    You will be asked for the API token.
12. Uninstall the test rcrbounds, wait a minute or two, and install the
    production rcrbounds:  
    `pip uninstall rcrbounds`  
    `pip install rcrbounds`
13. Use pytest to "install test" the package as described above.

Additional details are at
<https://packaging.python.org/en/latest/tutorials/packaging-projects/>

## Stata version

### Local testing for Stata

"Local" tests are conducted on my computer on the version of `rcrbounds.py` in
this folder (or more generally, on the version in the current working
directory).

#### Testing setup for Stata

Open Explorer and go to the `stata/testing` folder.

- By default, the tests will
  - use the rcr version in the `stata` folder
  - use the Python version of rcr (with the exception of `test_exe.do`, which
    tests the ability to force the Fortran version)
  - issue an error message if the Python version is unavailable.
- To use another rcr version:
  - Install it in Stata
  - Create a new (empty) folder and copy the `stata/testing` folder to
    `[newfolder]/testing`.
  - Add the "installed" option to your test commands.  For example, you would
    open Stata and run:  
    `do test.do installed`
- To allow the tests to use the Fortran version:
  - Add the "fortranok" option. For example, you would open Stata and run:  
    `do test.do fortranok`
  - Note that this does not force Fortran to be used, it only allows it to be
    used.

#### Smoke test for Stata

1. Open and run `test_basic.do` in Stata.

#### Unit tests for Stata

1. Open and run `test.do` in Stata.
   - The files `test_rcrplot.do` and `test_bug014.do` generate plots, and use a
     simple checksum test to compare them to saved postscript files.

### Creating a Stata distribution

To update the Stata program:

1. Update the version number and date in `stata/rcr.pkg`.
2. Push the changes to the master branch.
3. Open Stata.
4. Run the Stata command:  
   `ado uninstall rcr`  
   to clear out any current installation of the package.
5. Run the Stata command:  
   `net describe rcr, from("https://raw.githubusercontent.com/bvkrauth/rcr/master/stata/")`  
   and review the description for accuracy and correct version information.  
6. Run the Stata commands:  
   `net install rcr, from("https://raw.githubusercontent.com/bvkrauth/rcr/master/stata/")`  
   and  
   `net get rcr, from("https://raw.githubusercontent.com/bvkrauth/rcr/master/stata/")`
7. Run the Stata command  
   `ado describe rcr`  
   to check the version number and date.
8. Run the Stata command:  
   `do rcr_example.do`  
   to run a test case.
9. Transfer the full package of Stata files (everything in the `stata` folder
   but not its subfolders) to the SFU web server (folder `pub_html/code`).
10. Repeat steps 3-8 above, replacing the github address with
    `"https://www.sfu.ca/~bkrauth/code"`.

## R version

The R version has been created using the `devtools` package, following the
workflow described in <https://r-pkgs.org/>. A briefer description of this
workflow is available at
<https://docs.posit.co/ide/user/ide/guide/pkg-devel/writing-packages.html>

### Local testing for R

#### Testing setup for R

Most files in the folder have been generated and are not meant to be directly
edited. Before running any tests or making any modifications, follow these setup
steps:

1. Install the required packages:  
   `install.packages(c("devtools", "roxygen2", "testthat", "knitr"))`
2. Remove the rcrbounds package if it is already installed:  
   `remove.packages("rcrbounds")`
3. Create an RStudio project file called `rcrbounds.Rproj` in the `r/rcrbounds`
   folder, if it does not already exist.
4. Open `rcrbounds.Rproj` in RStudio

#### Unit testing for R

To run the current tests:

1. Perform the setup steps listed above.
2. Run the full set of tests, select the `Test` button from the Build tab or
   execute the R command:  
   `devtools::test()`
   - The first time the tests run, you may see a warning message that includes
     the phrase "Adding new file snapshot". This is OK.
3. To run a single test, use the `test_file()` function with the `desc=`
   optional argument.  For example, to run a simple smoke test:  
   `testthat::test_file("tests/testthat/test-rcr.R",desc="rcr works with default options")`

#### Checking for R

Checking (also called `R CMD CHECK`) makes sure that the R package obeys all
CRAN rules and can be installed without problems.

1. To check the package, select the `Check` button from the Build tab or execute
   the R command:  
   `devtools::check()`

### Workflow

The files `R/rcr.R` and `tests/testthat/test-rcr.R` can be modified. Other files
are automatically generated and should be left as they are.

1. After editing `rcr.R` you need to load it into memory by clicking on More >
   Load all in the Build tab or by executing:  
   `devtools::load_all()`.
2. Add tests for any new or modified features.
3. Be sure to run the full set of tests:  
   `devtools::test()`  
   before making a commit.

### Creating an R distribution

To update the R program:

1. If the Python package has changed since the last R release, release the
   Python package to PyPI first (see "Creating a Python distribution").
2. Set `rcrpy_version_min` near the top of `R/rcr.R`, and the matching
   version in `SystemRequirements` in `DESCRIPTION`, to the latest Python
   release. CI tests the R package against both that release (from PyPI) and
   the Python code in the repository.
3. Update the documentation by executing:  
   `devtools::document()`
4. Update the version number in `DESCRIPTION`, removing the `.9000` of
   the development version (for example, 0.99.9000 becomes 1.0.0), and
   change the "(development version)" heading in `NEWS.md` to the release
   number. After the release, add `.9000` to the version and a new
   "(development version)" heading, so the code on `devel` is never
   mistaken for a release.
5. Update the year in `LICENSE` and `LICENSE.md`.
6. Test the package by executing:  
   `devtools::test()`
7. Check the package by executing:  
   `devtools::check()`
