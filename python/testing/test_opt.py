"""
TEST_OPT.PY: Unit tests for refine_optimum() and find_root()
"""
import numpy as np
import pytest

from rcrbounds import (refine_optimum, find_root, estimate_effect_segments,
                       estimate_effect, simplify_moments, rcfast,
                       scalar_rcfast)


def quadratic(x, xopt):
    """(x - xopt[0])^2 + xopt[1]"""
    return (x - xopt[0]) ** 2 + xopt[1]


def cubic(x, xopt):
    """x^3 - xopt, as a 1-element array like rc_minus_rc"""
    return np.atleast_1d(x ** 3 - xopt)


def test_ro_basic():
    """find a local minimum inside a bracket"""
    xopt = np.array([1.2345, -3.0])
    result = refine_optimum(quadratic, (0.0, 1.0, 5.0), xopt)
    assert result == pytest.approx(1.2345, rel=1e-8)


def test_ro_bad_bracket():
    """warn and return the middle point if the bracket is invalid"""
    xopt = np.array([10.0, 0.0])
    with pytest.warns(UserWarning, match="local optimum"):
        result = refine_optimum(quadratic, (0.0, 1.0, 2.0), xopt)
    assert result == 1.0


def test_fr_basic():
    """find a root to machine precision"""
    result = find_root(cubic, (0.0, 3.0), 2.0, xtol=1e-15)
    assert result == pytest.approx(2.0 ** (1.0 / 3.0), rel=1e-14)


def test_fr_not_bracketed():
    """warn and return NaN if the root is not bracketed"""
    with pytest.warns(UserWarning, match="Could not find root"):
        result = find_root(cubic, (2.0, 3.0), 2.0, xtol=1e-15)
    assert np.isnan(result)


def test_opt_realdata(moment_vector):
    """local optima of rc(effect) and roots of rc(effect) = rc are
    accurate for the real data"""
    simplified_moments = simplify_moments(moment_vector)
    segments = estimate_effect_segments(moment_vector)[0]
    # The local optimum near -14.82 (a maximum): rc is lower on both sides
    local_opt = segments[np.argmin(np.abs(segments + 14.82))]
    step = 1e-4 * abs(local_opt)
    rc_opt = scalar_rcfast(local_opt, simplified_moments)
    assert rc_opt >= scalar_rcfast(local_opt - step, simplified_moments)
    assert rc_opt >= scalar_rcfast(local_opt + step, simplified_moments)
    # The lower bound for rc_range = [0, 1] solves rc(effect) = 1
    effect_l = estimate_effect(moment_vector, np.array([0.0, 1.0]),
                               segments)[0, 0]
    rc_l = rcfast(effect_l, simplified_moments)[0]
    assert rc_l == pytest.approx(1.0, abs=1e-12)
