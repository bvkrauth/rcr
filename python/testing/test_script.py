"""
TEST_SCRIPT.PY End-to-end tests of rcrbounds.py run as a script, the way
Stata calls it, for both the Python copy and the copy shipped with Stata.
"""

import os
import subprocess
import sys

import numpy as np
import pytest

FIXTURE_DIR = os.path.dirname(os.path.realpath(__file__))
PYTHON_DIR = os.path.dirname(FIXTURE_DIR)
STATA_COPY = os.path.join(PYTHON_DIR, "..", "stata", "rcrbounds.py")
SCRIPTS = {"python": os.path.join(PYTHON_DIR, "rcrbounds.py"), "stata": STATA_COPY}


def test_script_copies_identical():
    """stata/rcrbounds.py must be an exact copy of python/rcrbounds.py"""
    if not os.path.exists(STATA_COPY):
        pytest.skip("Stata copy not present (not running from the repo)")
    with open(SCRIPTS["python"], "rb") as file:
        python_copy = file.read()
    with open(STATA_COPY, "rb") as file:
        stata_copy = file.read()
    assert python_copy == stata_copy, "Copy python/rcrbounds.py to stata/rcrbounds.py"


@pytest.mark.parametrize("copy", ["python", "stata"])
def test_script_run(tmp_path, true_result, copy):
    """running the script reproduces testout1.txt and a clean log"""
    script = SCRIPTS[copy]
    if not os.path.exists(script):
        pytest.skip(f"{copy} copy not present")
    infile = os.path.join(FIXTURE_DIR, "testin1.txt")
    outfile = os.path.join(tmp_path, "out.txt")
    logfile = os.path.join(tmp_path, "log.txt")
    # Run from tmp_path so the script cannot import anything from the repo
    proc = subprocess.run(
        [sys.executable, script, infile, outfile, logfile],
        cwd=tmp_path,
        capture_output=True,
        text=True,
        timeout=600,
        check=False,
    )
    assert proc.returncode == 0, proc.stderr
    result = np.loadtxt(outfile)
    assert result == pytest.approx(true_result, rel=1e-4, abs=1e-4)
    with open(logfile, encoding="utf-8") as file:
        log = file.read()
    assert "error" not in log.lower()
    assert log.splitlines()[-1] == "RCR successfully concluded."


def test_script_without_optional_packages(tmp_path, true_result):
    """the script runs with only numpy, pandas and scipy, as Stata requires"""
    if not os.path.exists(SCRIPTS["python"]):
        pytest.skip("python copy not present (not running from the repo)")
    infile = os.path.join(FIXTURE_DIR, "testin1.txt")
    outfile = os.path.join(tmp_path, "out.txt")
    logfile = os.path.join(tmp_path, "log.txt")
    # Setting a module to None in sys.modules makes importing it fail
    code = (
        "import runpy, sys\n"
        "for name in ('statsmodels', 'matplotlib', 'patsy'):\n"
        "    sys.modules[name] = None\n"
        f"sys.argv = [{SCRIPTS['python']!r}, {infile!r}, {outfile!r}, {logfile!r}]\n"
        f"runpy.run_path({SCRIPTS['python']!r}, run_name='__main__')\n"
    )
    proc = subprocess.run(
        [sys.executable, "-c", code],
        cwd=tmp_path,
        capture_output=True,
        text=True,
        timeout=600,
        check=False,
    )
    assert proc.returncode == 0, proc.stderr
    assert np.loadtxt(outfile) == pytest.approx(true_result, rel=1e-4, abs=1e-4)
