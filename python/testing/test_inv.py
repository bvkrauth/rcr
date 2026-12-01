"""
TEST_INV.PY: Invariance tests for RCR estimates

Each test changes the data in a way that should leave the results
unchanged, or change them in a known way, and checks that they do.
"""
import numpy as np
import pandas as pd
import pytest

from rcrbounds import RCR

CONTROLS = ["White_Asian", "Girl", "Free_Lunch", "White_Teacher",
            "Teacher_Experience", "Masters_Degree"]


def fit(dat, controls=None, **kwargs):
    """fit the example model to dat"""
    if controls is None:
        controls = CONTROLS
    exog = np.column_stack([np.ones(len(dat))] +
                           [dat[var].to_numpy(dtype=float)
                            for var in controls])
    endog = dat[["SAT", "Small_Class"]].to_numpy(dtype=float)
    return RCR(endog, exog, **kwargs).fit()


@pytest.fixture(name="base")
def fixture_base(dat):
    """results for the example data"""
    return fit(dat)


def assert_same(result, base):
    """estimates and covariance matrix are the same"""
    assert result.params == pytest.approx(base.params, rel=1e-8)
    assert result.cov_params == pytest.approx(base.cov_params, rel=1e-6)


def test_inv_control_order(dat, base):
    """reordering the controls changes nothing"""
    assert_same(fit(dat, controls=CONTROLS[::-1]), base)


def test_inv_row_order(dat, base):
    """reordering the observations changes nothing"""
    order = np.random.default_rng(0).permutation(len(dat))
    assert_same(fit(dat.iloc[order]), base)


def test_inv_duplicate_rows(dat, base):
    """duplicating every observation changes the estimates not at all and
    the covariance matrix by the factor (n - 1) / (2n - 1)"""
    nobs = len(dat)
    doubled = fit(dat.iloc[np.repeat(np.arange(nobs), 2)])
    assert doubled.params == pytest.approx(base.params, rel=1e-8)
    factor = (nobs - 1) / (2 * nobs - 1)
    assert doubled.cov_params == pytest.approx(base.cov_params * factor,
                                               rel=1e-6)


def test_inv_constant_weights(dat, base):
    """constant weights are the same as no weights"""
    assert_same(fit(dat, weights=np.full(len(dat), 3.0)), base)


def test_inv_zero_weights(dat):
    """observations with zero weight are the same as dropped
    observations"""
    keep = np.mod(dat["TCHID"].to_numpy(), 2) == 1
    weighted = fit(dat, weights=keep.astype(float))
    dropped = fit(dat[keep])
    assert weighted.model.nobs == dropped.model.nobs
    assert_same(weighted, dropped)


def test_inv_integer_weights(dat):
    """integer weights give the same estimates as repeating
    observations"""
    wts = np.mod(dat["TCHID"].to_numpy(), 3) + 1
    weighted = fit(dat, weights=wts.astype(float))
    repeated = fit(dat.iloc[np.repeat(np.arange(len(dat)), wts)])
    assert weighted.params == pytest.approx(repeated.params, rel=1e-8)


@pytest.mark.parametrize("var", ["SAT", "Small_Class"])
def test_inv_flip_sign(dat, base, var):
    """changing the sign of y or z changes the sign of the effect
    estimates and swaps the bounds; rcInf and rc0 are unchanged"""
    flipped_dat = dat.copy()
    flipped_dat[var] = -flipped_dat[var]
    flipped = fit(flipped_dat)
    # params = [rcInf, effectInf, rc0, effectL, effectH], and after the
    # flip they should equal transform @ base.params
    transform = np.array([[1.0, 0.0, 0.0, 0.0, 0.0],
                          [0.0, -1.0, 0.0, 0.0, 0.0],
                          [0.0, 0.0, 1.0, 0.0, 0.0],
                          [0.0, 0.0, 0.0, 0.0, -1.0],
                          [0.0, 0.0, 0.0, -1.0, 0.0]])
    assert flipped.params == pytest.approx(transform @ base.params,
                                           rel=1e-8)
    assert flipped.cov_params == pytest.approx(transform @
                                               base.cov_params @
                                               transform.T,
                                               rel=1e-6)


@pytest.mark.parametrize("extra", ["sum", "duplicate", "constant", "affine"])
def test_inv_redundant_control(dat, base, extra):
    """adding a control that is an exact linear function of the intercept
    and the other controls changes nothing (it is dropped with a
    warning)"""
    new_dat = dat.copy()
    new_dat["extra"] = {
        "sum": dat["Girl"] + dat["Free_Lunch"],
        "duplicate": dat["Girl"].astype(float),
        "constant": pd.Series(3.0, index=dat.index),
        "affine": 2.0 * dat["Teacher_Experience"] - 7.0}[extra]
    controls = CONTROLS[:3] + ["extra"] + CONTROLS[3:]
    with pytest.warns(UserWarning, match="Dropped control variable"):
        result = fit(new_dat, controls=controls)
    assert_same(result, base)
