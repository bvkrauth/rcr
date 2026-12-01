"""
TEST_EMPTY.PY Tests for an empty identified set

With a single control, rc(effect) is bounded (it jumps between finite
values at effect_inf), so a range of rc values above its maximum gives
an empty identified set for the effect.
"""

import os
import warnings

import numpy as np
import pytest

from rcrbounds import RCR, estimate_model, stata_exe

RC_EMPTY = np.array([1000.0, 2000.0])


@pytest.fixture(name="one_control")
def fixture_one_control(dat):
    """model with SAT, Small_Class and the single control White_Asian"""
    endog = dat[["SAT", "Small_Class"]].values
    exog = np.column_stack([np.ones(len(dat)), dat["White_Asian"].values])
    return endog, exog


def test_empty_fit(one_control):
    """bounds are NaN, with a warning; other parameters are unaffected"""
    endog, exog = one_control
    with pytest.warns(UserWarning, match="identified set is empty"):
        res = RCR(endog, exog, rc_range=RC_EMPTY).fit()
    assert np.all(np.isnan(res.params[3:5]))
    assert np.all(np.isfinite(res.params[0:3]))


def test_empty_no_false_warning(one_control):
    """no warning for a nonempty identified set"""
    endog, exog = one_control
    with warnings.catch_warnings(record=True) as warns:
        warnings.simplefilter("always")
        RCR(endog, exog).fit()
    assert not any("empty" in str(w.message) for w in warns)


def test_empty_stata_exe(tmp_path, one_control):
    """Stata gets missing (".") bounds and a WARNING line in the log"""
    endog, exog = one_control
    moment_vector = RCR(endog, exog)._get_mv()  # pylint: disable=protected-access
    infile = os.path.join(tmp_path, "in.txt")
    outfile = os.path.join(tmp_path, "out.txt")
    logfile = os.path.join(tmp_path, "log.txt")
    with open(infile, "w", encoding="utf-8") as file:
        file.write(f"{len(moment_vector)} 1 8.98846567e+306\n")
        file.write(" ".join(repr(float(x)) for x in moment_vector) + "\n")
        file.write("1000 2000\n")
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        stata_exe(["rcrbounds", infile, outfile, logfile])
    with open(outfile, encoding="utf-8") as file:
        rows = [line.split() for line in file.read().splitlines()]
    assert [row[0] for row in rows[3:5]] == [".", "."]
    assert all(row[0] != "." for row in rows[0:3])
    # Gradients are written as numbers, never "."
    assert all(x != "." for row in rows for x in row[1:])
    with open(logfile, encoding="utf-8") as file:
        log = file.read()
    assert "WARNING: The identified set is empty" in log
    assert "error" not in log.lower()


def test_empty_estimate_model(one_control):
    """estimate_model also warns when given moments directly"""
    endog, exog = one_control
    moment_vector = RCR(endog, exog)._get_mv()  # pylint: disable=protected-access
    with pytest.warns(UserWarning, match="identified set is empty"):
        result = estimate_model(moment_vector, RC_EMPTY)[0]
    assert np.all(np.isnan(result[3:5, 0]))
