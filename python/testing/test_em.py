"""
TEST_EM.PY: Unit tests for estimate_model()
"""
import warnings

import pytest
import numpy as np

from rcrbounds import estimate_model


# Basic functionality
def test_em_realdata(moment_vector, true_result):
    """estimate parameters and gradient with real data"""
    rc_range = np.array([0.0, 1.0])
    true_em = np.array([12.31059909,  8.16970996, 28.93548917,
                        5.13504376,  5.20150257])
    test_result = estimate_model(moment_vector, rc_range)[0]
    # Check parameter estimates
    assert test_result[:, 0] == pytest.approx(true_em)
    # Check parameter estimates and gradient
    assert test_result == pytest.approx(true_result, rel=1e-04, abs=1e-04)


# Special cases for rc_range
def test_em_rcpoint(moment_vector):
    """estimate when rc_range is a single point"""
    lr0 = np.array([0, 0])
    true_em = np.array([12.31059909,  8.16970996, 28.93548917,
                        5.20150257,  5.20150257])
    test_result = estimate_model(moment_vector, lr0)[0]
    assert test_result[:, 0] == pytest.approx(true_em)
    # need to check gradient too


def test_em_norclow(moment_vector):
    """estimate when rc_range has no lower bound"""
    lr0 = np.array([-np.inf, 1])
    true_em = np.array([12.31059909,  8.16970996, 28.93548917,
                        5.13504376,  8.16970996])
    # This used to produce an "Inaccurate SE" warning (issue #10)
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        test_result = estimate_model(moment_vector, lr0)[0]
    assert test_result[:, 0] == pytest.approx(true_em)
    # effect_H is effect_inf, so it has the same gradient
    assert np.array_equal(test_result[4, :], test_result[1, :])


def test_em_norchigh(moment_vector):
    """estimate when rc_range has no upper bound"""
    lr0 = np.array([0, np.inf])
    true_em = np.array([12.31059909,  8.16970996, 28.93548917,
                        -np.inf, np.inf])
    test_result = estimate_model(moment_vector, lr0)[0]
    assert test_result[:, 0] == pytest.approx(true_em)
    assert np.all(test_result[3:4, 1:] == 0.0)
    # need to check gradient too


# Special cases for moments
def test_em_nearrct():
    """estimate for near-perfect RCT: cov(z,x) almost zero"""
    mv1 = np.array([0, 0, 0, 1, 0.5, 0.000001, 1, 0.5, 1.0])
    lr1 = np.array([0.0, 1.0])
    test_result = estimate_model(mv1, lr1)[0]
    assert np.all(test_result[0:3, 0] > 1000)
    assert test_result[3:4, 0] == pytest.approx(0.5, rel=1e-04)


def test_em_rct():
    """estimate for perfect RCT: cov(z,x)=0"""
    mv1 = np.array([0, 0, 0, 1, 0.5, 0.0, 1, 0.5, 1.0])
    lr1 = np.array([0.0, 1.0])
    with pytest.warns(UserWarning, match="var\\(zhat\\) = 0"):
        test_result = estimate_model(mv1, lr1)[0]
    # rc_inf is infinite.  effect_inf and rc(0) go to +inf or -inf
    # depending on the sign of cov(z,x) as it goes to zero (see
    # test_em_nearrct), so they are undefined (NaN) here.
    assert test_result[0, 0] == np.inf
    assert np.all(np.isnan(test_result[1:3, 0]))
    # The identified set is the OLS estimate cov(y,z)/var(z) = 0.5, with
    # its gradient
    assert test_result[3:5, 0] == pytest.approx(0.5)
    true_gradient = np.zeros(len(mv1))
    true_gradient[7] = 1.0
    true_gradient[8] = -0.5
    assert test_result[3, 1:] == pytest.approx(true_gradient, abs=1e-8)
    assert np.array_equal(test_result[3, :], test_result[4, :])


@pytest.mark.parametrize("lr1", [[-np.inf, 0.0], [-np.inf, 1.0],
                                 [0.0, np.inf]])
def test_em_rct_unbounded(lr1):
    """estimate for perfect RCT with unbounded rc_range"""
    mv1 = np.array([0, 0, 0, 1, 0.5, 0.0, 1, 0.5, 1.0])
    with pytest.warns(UserWarning, match="var\\(zhat\\) = 0"):
        test_result = estimate_model(mv1, np.array(lr1))[0]
    assert test_result[3, 0] == -np.inf
    assert test_result[4, 0] == np.inf
    assert np.all(test_result[3:5, 1:] == 0.0)


def test_em_invalid():
    """estimate for invalid moment vector"""
    mv1 = np.array([0, 0, 0, 1, 0.5, 0.5, 1, 0.5, 0])
    lr1 = np.array([0.0, 1.0])
    with pytest.warns(UserWarning, match="Invalid data:"):
        test_result = estimate_model(mv1, lr1)[0]
    assert np.all(np.isnan(test_result))


def test_em_nonid():
    """estimate for unidentifying moment vector"""
    mv1 = np.array([0, 0, 0, 1, 0., 0.5, 1, 0.5, 1.0])
    lr1 = np.array([0.0, 1.0])
    with pytest.warns(UserWarning, match="Model not identified:"):
        test_result = estimate_model(mv1, lr1)[0]
    assert np.all(np.isnan(test_result))
