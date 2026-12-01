"""
TEST_MS.PY: Unit tests for moment_scales() and effect_scale()
"""
import numpy as np
import pytest

from rcrbounds import moment_scales, effect_scale, estimate_parameter, \
    rcinf, effectinf


def make_moments(dat):
    """moment vector (upper triangle of E(WW') without the 1) for W = [1 dat]"""
    wmat = np.column_stack([np.ones(len(dat)), dat])
    k = wmat.shape[1]
    full = wmat.T @ wmat / len(dat)
    return full[np.triu_indices(k)][1:]


@pytest.fixture(name="sim_data")
def fixture_sim_data():
    """simulated data [x1 x2 y z]"""
    rng = np.random.default_rng(87)
    nobs = 1000
    xmat = rng.normal(size=(nobs, 2))
    zvec = 0.5 * xmat[:, 0] + rng.normal(size=nobs)
    yvec = zvec + xmat.sum(axis=1) + rng.normal(size=nobs)
    return np.column_stack([xmat, yvec, zvec])


def test_ms_basic():
    """scales are products of standard deviations"""
    # W = [1 x y z] with means (0, 1, 0) and sds (2, 3, 1)
    means = np.array([1.0, 0.0, 1.0, 0.0])
    sds = np.array([1.0, 2.0, 3.0, 1.0])
    full = np.diag(sds ** 2)
    full = full + np.outer(means, means)
    full[0, 0] = 1.0
    moment_vector = full[np.triu_indices(4)][1:]
    true_scales = np.outer(sds, sds)[np.triu_indices(4)][1:]
    assert moment_scales(moment_vector) == pytest.approx(true_scales)
    assert effect_scale(moment_vector) == pytest.approx(3.0)


def test_ms_zero_variance():
    """a variable with zero variance gets a scale of one"""
    moment_vector = np.array([0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 1.0, 0.5, 1.0])
    scales = moment_scales(moment_vector)
    assert np.all(np.isfinite(scales))
    assert scales[3] == 1.0


def test_ms_realdata(moment_vector):
    """scales are positive and finite with real data"""
    scales = moment_scales(moment_vector)
    assert scales.shape == moment_vector.shape
    assert np.all(np.isfinite(scales)) and np.all(scales > 0)


@pytest.mark.parametrize("col,scale", [(0, 1.0e-6), (0, 1.0e6),
                                       (2, 1.0e-4), (2, 1.0e4),
                                       (3, 1.0e-4), (3, 1.0e4)])
def test_ms_ep_invariant(sim_data, col, scale):
    """estimate_parameter gradients rescale exactly with the data"""
    moment_vector = make_moments(sim_data)
    scaled_data = sim_data.copy()
    scaled_data[:, col] = scaled_data[:, col] * scale
    scaled_mv = make_moments(scaled_data)
    # d(moment)/d(scaled moment) for each element
    factors = np.ones(sim_data.shape[1] + 1)
    factors[col + 1] = scale
    mv_factor = np.outer(factors, factors)[np.triu_indices(5)][1:]
    assert scaled_mv == pytest.approx(moment_vector * mv_factor)
    for func in (rcinf, effectinf):
        base = estimate_parameter(func, moment_vector,
                                  fscale=effect_scale(moment_vector))
        scaled = estimate_parameter(func, scaled_mv,
                                    fscale=effect_scale(scaled_mv))
        # effect_inf is in units of y per unit of z
        f_factor = 1.0
        if func is effectinf:
            f_factor = {2: scale, 3: 1.0 / scale}.get(col, 1.0)
        assert scaled[0] == pytest.approx(base[0] * f_factor, rel=1e-10)
        assert scaled[1:] == pytest.approx(base[1:] * f_factor / mv_factor,
                                           rel=1e-6, abs=1e-12)
