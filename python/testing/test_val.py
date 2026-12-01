"""
TEST_VAL.PY: Tests for validation of RCR inputs and identification
"""
import warnings

import numpy as np
import pandas as pd
import pytest

from rcrbounds import RCR


@pytest.fixture(name="sim")
def fixture_sim():
    """simulated endog, exog, weights and groupvar arrays"""
    rng = np.random.default_rng(0)
    nobs = 500
    xmat = rng.normal(size=(nobs, 2))
    treat = xmat[:, 0] + rng.normal(size=nobs)
    yvar = treat + xmat.sum(axis=1) + rng.normal(size=nobs)
    endog = np.column_stack([yvar, treat])
    exog = np.column_stack([np.ones(nobs), xmat])
    weights = rng.uniform(0.5, 2.0, size=nobs)
    groupvar = rng.integers(0, 40, size=nobs)
    return endog, exog, weights, groupvar


# Missing values
@pytest.mark.parametrize("col", [0, 1])
def test_val_nan_endog(sim, col):
    """NaN in y or z raises an exception"""
    endog, exog = sim[0].copy(), sim[1]
    endog[3, col] = np.nan
    with pytest.raises(ValueError, match="endog contains missing"):
        RCR(endog, exog)


def test_val_nan_exog(sim):
    """NaN in a control raises an exception"""
    endog, exog = sim[0], sim[1].copy()
    exog[3, 2] = np.nan
    with pytest.raises(ValueError, match="exog contains missing"):
        RCR(endog, exog)


def test_val_nan_dataframe(sim):
    """NaN in a pandas DataFrame raises an exception"""
    endog = pd.DataFrame(sim[0], columns=["y", "z"])
    endog.loc[3, "y"] = np.nan
    with pytest.raises(ValueError, match="endog contains missing"):
        RCR(endog, sim[1])


def test_val_nan_groupvar(sim):
    """missing values in groupvar raise an exception"""
    endog, exog, _, groupvar = sim
    groupvar = groupvar.astype(float)
    groupvar[3] = np.nan
    with pytest.raises(ValueError, match="groupvar contains missing"):
        RCR(endog, exog, cov_type="cluster", groupvar=groupvar)


def test_val_nonnumeric(sim):
    """non-numeric data raises an exception"""
    endog = sim[0].astype(str)
    endog[0, 0] = "abc"
    with pytest.raises(TypeError, match="endog must contain only numbers"):
        RCR(endog, sim[1])


# Python lists
def test_val_lists(sim):
    """plain lists give the same results as arrays"""
    endog, exog, weights, groupvar = sim
    from_arrays = RCR(endog, exog, weights=weights,
                      cov_type="cluster", groupvar=groupvar).fit()
    from_lists = RCR(endog.tolist(), exog.tolist(),
                     weights=weights.tolist(),
                     cov_type="cluster", groupvar=groupvar.tolist()).fit()
    assert from_lists.model.nobs == from_arrays.model.nobs
    assert from_lists.model.ngroups == from_arrays.model.ngroups
    assert np.array_equal(from_lists.params, from_arrays.params)
    assert np.array_equal(from_lists.cov_params, from_arrays.cov_params)


def test_val_series_index(sim):
    """weights and groupvar with a non-default pandas index are used in
    row order, like the data"""
    endog, exog, weights, groupvar = sim
    index = np.arange(len(weights))[::-1] + 1000
    from_arrays = RCR(endog, exog, weights=weights,
                      cov_type="cluster", groupvar=groupvar)
    from_series = RCR(endog, exog,
                      weights=pd.Series(weights, index=index),
                      cov_type="cluster",
                      groupvar=pd.Series(groupvar, index=index))
    assert from_series.ngroups == from_arrays.ngroups
    assert np.array_equal(from_series.fit().cov_params,
                          from_arrays.fit().cov_params)


# Weights
def test_val_negative_weights(sim):
    """negative weights raise an exception"""
    endog, exog, weights, _ = sim
    weights = weights.copy()
    weights[0] = -1.0
    with pytest.raises(ValueError, match="weights cannot be negative"):
        RCR(endog, exog, weights=weights)


# Identification
def test_val_perfect_fit(sim):
    """y that is an exact linear function of the controls is not
    identified"""
    endog, exog = sim[0].copy(), sim[1]
    endog[:, 0] = 2.0 * exog[:, 1] + 3.0 * exog[:, 2]
    with pytest.warns(UserWarning, match="y is an exact linear function"):
        result = RCR(endog, exog).fit()
    assert np.all(np.isnan(result.params))


def test_val_constant_y(sim):
    """constant y is not identified"""
    endog, exog = sim[0].copy(), sim[1]
    endog[:, 0] = 0.1
    with pytest.warns(UserWarning, match=r"var\(y\) = 0"):
        result = RCR(endog, exog).fit()
    assert np.all(np.isnan(result.params))


def test_val_near_perfect_fit(sim):
    """y that is nearly (but not exactly) a linear function of the
    controls is still identified"""
    endog, exog = sim[0].copy(), sim[1]
    rng = np.random.default_rng(1)
    endog[:, 0] = (2.0 * exog[:, 1] + 3.0 * exog[:, 2] +
                   1e-3 * rng.normal(size=len(endog)))
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        result = RCR(endog, exog).fit()
    assert not any("not identified" in str(item.message) for item in caught)
    # rcInf, effectInf and rc0 are estimated (here rcInf is in [0, 1], so
    # the bounds on effect are infinite)
    assert np.all(np.isfinite(result.params[0:3]))
