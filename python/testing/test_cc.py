"""
TEST_CC.PY: Unit tests for collinear_controls(), reduce_moments() and
expand_result()
"""
import numpy as np
import pandas as pd
import pytest

from rcrbounds import (RCR, collinear_controls, reduce_moments,
                       expand_result, estimate_model, moment_matrix)


def raw_moments(*columns):
    """uncentered moment vector for W = [1 columns]"""
    wmat = np.column_stack([np.ones(len(columns[0]))] + list(columns))
    full = wmat.T @ wmat / wmat.shape[0]
    return full[np.triu_indices(wmat.shape[1])][1:]


@pytest.fixture(name="sim")
def fixture_sim():
    """simulated x1, x2, y, z"""
    rng = np.random.default_rng(3)
    nobs = 400
    x1 = rng.normal(size=nobs) + 5.0
    x2 = rng.normal(size=nobs) - 2.0
    zvar = x1 + rng.normal(size=nobs)
    yvar = zvar + x1 + x2 + rng.normal(size=nobs)
    return x1, x2, yvar, zvar


def test_cc_none(sim, moment_vector):
    """no collinear controls"""
    x1, x2, yvar, zvar = sim
    assert not collinear_controls(raw_moments(x1, x2, yvar, zvar))
    assert not collinear_controls(moment_vector)


@pytest.mark.parametrize("make_x3,dropped", [
    (lambda x1, x2: x1 + x2, [3]),
    (lambda x1, x2: 3.0 * x1 - 1.0, [3]),
    (lambda x1, x2: np.full(len(x1), 2.0), [3]),
    (lambda x1, x2: x1 + 1e-3 * np.cos(np.arange(len(x1))), [])])
def test_cc_detect(sim, make_x3, dropped):
    """detect exact (but not near) collinearity"""
    x1, x2, yvar, zvar = sim
    x3 = make_x3(x1, x2)
    assert collinear_controls(raw_moments(x1, x2, x3, yvar, zvar)) == dropped


def test_cc_order(sim):
    """the later of two collinear controls is dropped"""
    x1, x2, yvar, zvar = sim
    assert collinear_controls(raw_moments(x1, x1, x2, yvar, zvar)) == [2]
    assert collinear_controls(raw_moments(x1, x2, 2.0 * x1, x2 - x1,
                                          yvar, zvar)) == [3, 4]


def test_cc_all_dropped():
    """nothing is dropped if every control would be (check_moments
    reports the problem instead)"""
    moment_vector = np.array([0, 0, 0, 0, 0.5, 0.5, 1, 0.5, 1.0])
    assert not collinear_controls(moment_vector)


def test_rm_basic(sim):
    """reduced moments equal the moments without the dropped variables"""
    x1, x2, yvar, zvar = sim
    full_mv = raw_moments(x1, x1 + x2, x2, yvar, zvar)
    reduced_mv, positions = reduce_moments(full_mv, [2])
    # (approx because BLAS can round W'W differently for different W)
    assert reduced_mv == pytest.approx(raw_moments(x1, x2, yvar, zvar),
                                       rel=1e-12)
    assert np.array_equal(full_mv[positions], reduced_mv)
    # Every remaining position refers to the right element of E(WW')
    full = moment_matrix(full_mv)
    reduced = moment_matrix(reduced_mv)
    kept = [0, 1, 3, 4, 5]
    assert np.array_equal(full[np.ix_(kept, kept)], reduced)


def test_er_basic():
    """expanded result has zero gradients for removed moments"""
    reduced = np.array([[1.0, 2.0, 3.0], [np.nan, np.nan, np.nan]])
    result = expand_result(reduced, np.array([0, 2]), 4)
    assert np.array_equal(result[0], [1.0, 2.0, 0.0, 3.0, 0.0])
    assert np.all(np.isnan(result[1]))


def test_cc_estimate_model(sim):
    """estimate_model with uncentered (Stata-style) moments gives the same
    estimates with and without a redundant control, and zero gradients
    for the moments involving it"""
    x1, x2, yvar, zvar = sim
    rc_range = np.array([0.0, 1.0])
    base = estimate_model(raw_moments(x1, x2, yvar, zvar), rc_range)[0]
    full_mv = raw_moments(x1, x2, 2.0 * x2 - x1 + 4.0, yvar, zvar)
    with pytest.warns(UserWarning, match="control variable"):
        result = estimate_model(full_mv, rc_range)[0]
    positions = reduce_moments(full_mv, [3])[1]
    assert result[:, 0] == pytest.approx(base[:, 0], rel=1e-8)
    assert result[:, positions + 1] == pytest.approx(base[:, 1:],
                                                     rel=1e-6, abs=1e-10)
    removed = np.setdiff1d(np.arange(len(full_mv)), positions)
    assert np.all(result[:, removed + 1] == 0.0)


def test_cc_names(sim):
    """the warning names the dropped control"""
    x1, x2, yvar, zvar = sim
    exog = pd.DataFrame({"Intercept": 1.0, "x1": x1, "x2": x2,
                         "x1_copy": x1})
    endog = pd.DataFrame({"y": yvar, "z": zvar})
    with pytest.warns(UserWarning, match="x1_copy because of collinearity"):
        RCR(endog, exog).fit()
