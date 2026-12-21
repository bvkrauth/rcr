"""
TEST_RCC.PY: Unit tests for rc_curve() and RCR.moment_vector()
"""

import numpy as np
import pytest

from rcrbounds import rc_curve


def test_rcc_matches_rcvals(model):
    """rc_curve() from the moment vector matches RCR.rcvals()"""
    effectvals = np.linspace(-20, 20, 41)
    true_rc, true_effect = model.rcvals(effectvals, add_effectinf=True)
    test_rc, test_effect = rc_curve(
        model.moment_vector(), effectvals, add_effectinf=True
    )
    assert test_effect == pytest.approx(true_effect)
    assert test_rc == pytest.approx(true_rc, nan_ok=True)


def test_rcc_add_effectinf(results):
    """add_effectinf adds effect_inf with rc = nan, in sorted order"""
    moment_vector = results.model.moment_vector()
    effect_inf = results.params[1]
    rcvals, effectvals = rc_curve(moment_vector, [10.0, 0.0], add_effectinf=True)
    assert effectvals == pytest.approx([0.0, effect_inf, 10.0])
    assert np.isnan(rcvals[1])
    assert np.all(np.isfinite(rcvals[[0, 2]]))
    rcvals, effectvals = rc_curve(moment_vector, [10.0, 0.0])
    assert effectvals == pytest.approx([10.0, 0.0])
    assert np.all(np.isfinite(rcvals))


def test_rcc_bounds(results):
    """rc(effect) at effectL and effectH equals the bounds of rc_range"""
    rcvals = rc_curve(results.model.moment_vector(), results.params[3:5])[0]
    assert np.sort(rcvals) == pytest.approx(results.model.rc_range, abs=1e-6)


def test_rcc_moment_vector(model):
    """moment_vector() is the moment vector used in estimation"""
    moment_vector = model.moment_vector()
    k = model.exog.shape[1] + 2
    assert moment_vector.shape == (k * (k + 1) // 2 - 1,)
    assert moment_vector == pytest.approx(model._get_mv())  # pylint: disable=protected-access
