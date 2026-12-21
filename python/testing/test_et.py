"""
TEST_ET.PY: Unit tests for estimate_effect()
"""

import warnings

import pytest
import numpy as np

from rcrbounds import (
    estimate_effect_segments,
    estimate_effect,
    estimate_parameter,
    effectinf,
    effect_scale,
)


# Basic functionality
def test_et_basic():
    """estimate effect from simple data"""
    mv1 = np.array([0, 0, 0, 1, 0.5, 0.5, 1, 0.5, 1.0])
    lr1 = np.array([0.0, 1.0])
    ts1 = estimate_effect_segments(mv1)[0]
    et_true = np.array([-0.33333333, 1.0])
    with pytest.warns(UserWarning, match="Inaccurate SE"):
        test_et = estimate_effect(mv1, lr1, ts1)
    assert test_et[:, 0] == pytest.approx(et_true, rel=1e-04)


def test_et_realdata(moment_vector):
    """estimate effect from real data"""
    rc_range = np.array([0.0, 1.0])
    effect_segments = estimate_effect_segments(moment_vector)[0]
    et_true = np.array(
        [
            [
                5.13504376e00,
                6.15418928e01,
                2.90135406e01,
                -9.12983158e01,
                5.90041894e01,
                -8.93300435e-01,
                -7.88725310e01,
                -1.35242174e00,
                -1.82475877e02,
                1.49588107e00,
                1.00493824e00,
                -3.83778143e00,
                1.15368002e01,
                -4.10554973e-01,
                -1.34697339e01,
                -1.71351694e-01,
                -1.80272712e02,
                1.16780438e-01,
                -1.13509850e00,
                6.09839080e00,
                -2.32062522e-01,
                -6.99568697e00,
                -2.30153513e-02,
                -9.45064400e01,
                2.34747229e00,
                -1.80916161e01,
                6.66094500e-01,
                2.09384580e01,
                1.68651775e-01,
                2.81533013e02,
                -1.51773448e00,
                4.29563522e-01,
                8.83539162e-01,
                -1.39915455e00,
                3.06232087e01,
                -1.44523749e-02,
                -3.88855612e-01,
                5.47869935e-02,
                -6.00042013e00,
                9.62873893e-01,
                1.59223870e00,
                4.87781110e00,
                -6.90173844e-05,
                5.00039063e00,
                -2.56754049e01,
            ],
            [
                5.20150257e00,
                1.40841120e01,
                6.64793094e00,
                -2.09059332e01,
                1.33309588e01,
                -1.97134309e-01,
                -1.78586773e01,
                -1.44338171e00,
                -2.22802321e02,
                3.51963458e-01,
                2.41387296e-01,
                -9.10296914e-01,
                2.60893923e00,
                -9.21291086e-02,
                -3.05196227e00,
                -4.19568148e-02,
                -4.08043112e01,
                3.00528248e-02,
                -2.78581790e-01,
                1.37924709e00,
                -5.21165908e-02,
                -1.58522968e00,
                -6.85820532e-03,
                -2.13933567e01,
                5.63724100e-01,
                -4.09147624e00,
                1.49533901e-01,
                4.74444552e00,
                4.31065081e-02,
                6.37273712e01,
                -3.44858582e-01,
                9.72804394e-02,
                2.03443701e-01,
                -3.16456560e-01,
                6.97515752e00,
                -3.26189067e-03,
                -8.82443477e-02,
                1.23080405e-02,
                -1.36003054e00,
                2.16359819e-01,
                3.60818788e-01,
                1.05554479e00,
                1.10295995e-18,
                4.89021069e00,
                -2.54364435e01,
            ],
        ]
    )
    test_et = estimate_effect(moment_vector, rc_range, effect_segments)
    assert test_et[:, 0] == pytest.approx(et_true[:, 0])
    assert test_et == pytest.approx(et_true, rel=1.0e-4, abs=1e-04)


# Varying rc_range
def test_et_rcpoint(moment_vector):
    """estimate effect when rc_range is a single point"""
    lr0 = np.array([0.0, 0.0])
    effect_segments = estimate_effect_segments(moment_vector)[0]
    et_true = np.array(
        [
            [
                5.20150257e00,
                1.40841120e01,
                6.64793094e00,
                -2.09059332e01,
                1.33309588e01,
                -1.97134309e-01,
                -1.78586773e01,
                -1.44338171e00,
                -2.22802321e02,
                3.51963458e-01,
                2.41387296e-01,
                -9.10296914e-01,
                2.60893923e00,
                -9.21291086e-02,
                -3.05196227e00,
                -4.19568148e-02,
                -4.08043112e01,
                3.00528248e-02,
                -2.78581790e-01,
                1.37924709e00,
                -5.21165908e-02,
                -1.58522968e00,
                -6.85820532e-03,
                -2.13933567e01,
                5.63724100e-01,
                -4.09147624e00,
                1.49533901e-01,
                4.74444552e00,
                4.31065081e-02,
                6.37273712e01,
                -3.44858582e-01,
                9.72804394e-02,
                2.03443701e-01,
                -3.16456560e-01,
                6.97515752e00,
                -3.26189067e-03,
                -8.82443477e-02,
                1.23080405e-02,
                -1.36003054e00,
                2.16359819e-01,
                3.60818788e-01,
                1.05554479e00,
                1.10295995e-18,
                4.89021069e00,
                -2.54364435e01,
            ],
            [
                5.20150257e00,
                1.40841120e01,
                6.64793094e00,
                -2.09059332e01,
                1.33309588e01,
                -1.97134309e-01,
                -1.78586773e01,
                -1.44338171e00,
                -2.22802321e02,
                3.51963458e-01,
                2.41387296e-01,
                -9.10296914e-01,
                2.60893923e00,
                -9.21291086e-02,
                -3.05196227e00,
                -4.19568148e-02,
                -4.08043112e01,
                3.00528248e-02,
                -2.78581790e-01,
                1.37924709e00,
                -5.21165908e-02,
                -1.58522968e00,
                -6.85820532e-03,
                -2.13933567e01,
                5.63724100e-01,
                -4.09147624e00,
                1.49533901e-01,
                4.74444552e00,
                4.31065081e-02,
                6.37273712e01,
                -3.44858582e-01,
                9.72804394e-02,
                2.03443701e-01,
                -3.16456560e-01,
                6.97515752e00,
                -3.26189067e-03,
                -8.82443477e-02,
                1.23080405e-02,
                -1.36003054e00,
                2.16359819e-01,
                3.60818788e-01,
                1.05554479e00,
                1.10295995e-18,
                4.89021069e00,
                -2.54364435e01,
            ],
        ]
    )
    test_et = estimate_effect(moment_vector, lr0, effect_segments)
    assert test_et[:, 0] == pytest.approx(et_true[:, 0])
    assert test_et == pytest.approx(et_true, rel=1.0e-4, abs=1.0e-4)


def test_et_norclow(moment_vector):
    """estimate effect when rc_range has no lower bound"""
    lr0 = np.array([-np.inf, 1])
    effect_segments = estimate_effect_segments(moment_vector)[0]
    et_true = np.array([5.13504376, 8.16970996])
    # This used to produce an "Inaccurate SE" warning (issue #10)
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        test_et = estimate_effect(moment_vector, lr0, effect_segments)
    assert test_et[:, 0] == pytest.approx(et_true)
    # effect_H is effect_inf, so it has the same value and gradient
    assert np.array_equal(
        test_et[1, :],
        estimate_parameter(
            effectinf, moment_vector, fscale=effect_scale(moment_vector)
        ),
    )


def test_et_norchigh(moment_vector):
    """estimate effect when rc_range has no upper bound"""
    lr0 = np.array([0, np.inf])
    effect_segments = estimate_effect_segments(moment_vector)[0]
    test_et = estimate_effect(moment_vector, lr0, effect_segments)
    assert test_et[0, 0] == -np.inf
    assert test_et[1, 0] == np.inf
    assert np.all(test_et[:, 1:] == 0.0)


# Special cases for moments
def test_et_nearrct():
    """estimate effect for near-perfect RCT"""
    mv1 = np.array([0, 0, 0, 1, 0.5, 0.000001, 1, 0.5, 1.0])
    lr1 = np.array([0.0, 1.0])
    ts1 = estimate_effect_segments(mv1)[0]
    et_true = 0.5
    test_et = estimate_effect(mv1, lr1, ts1)
    assert test_et[:, 0] == pytest.approx(et_true, rel=1e-04)


def test_et_rct():
    """estimate effect for perfect RCT"""
    mv1 = np.array([0, 0, 0, 1, 0.5, 0.0, 1, 0.5, 1.0])
    lr1 = np.array([0.0, 1.0])
    et_true = 0.5
    ts1 = estimate_effect_segments(mv1)[0]
    test_et = estimate_effect(mv1, lr1, ts1)
    assert test_et[:, 0] == pytest.approx(et_true, rel=1e-04)
