"""
TEST_RCV.PY: Unit tests for robust_cov()
"""

import pytest
import numpy as np

from rcrbounds import RCR, robust_cov


@pytest.fixture(name="rand_data", scope="module")
def fixture_rand_data():
    """random data, weights and groups"""
    rng = np.random.default_rng(114)
    nobs = 60
    dat = rng.normal(size=(nobs, 3))
    weights = rng.uniform(0.2, 3.0, size=nobs)
    groupvar = rng.integers(0, 8, size=nobs)
    return dat, weights, groupvar


def sandwich(dat, weights, groupvar):
    """textbook sandwich covariance matrix of a weighted mean"""
    wts = weights / np.sum(weights)
    scores = (dat - np.average(dat, axis=0, weights=weights)) * wts[:, None]
    totals = np.array([scores[groupvar == g].sum(axis=0) for g in np.unique(groupvar)])
    ngroups = len(totals)
    return totals.T @ totals * ngroups / (ngroups - 1)


def test_rcv_unweighted(rand_data):
    """unweighted, each observation its own cluster"""
    dat, _, _ = rand_data
    nobs = len(dat)
    assert robust_cov(dat) == pytest.approx(np.cov(dat, rowvar=False) / nobs)


def test_rcv_weighted(rand_data):
    """weighted, each observation its own cluster"""
    dat, weights, _ = rand_data
    true_cov = sandwich(dat, weights, np.arange(len(dat)))
    assert robust_cov(dat, weights=weights) == pytest.approx(true_cov)


def test_rcv_cluster(rand_data):
    """unweighted, clustered"""
    dat, _, groupvar = rand_data
    true_cov = sandwich(dat, np.ones(len(dat)), groupvar)
    assert robust_cov(dat, groupvar=groupvar) == pytest.approx(true_cov)


def test_rcv_weighted_cluster(rand_data):
    """weighted and clustered (issue #114)"""
    dat, weights, groupvar = rand_data
    true_cov = sandwich(dat, weights, groupvar)
    test_cov = robust_cov(dat, groupvar=groupvar, weights=weights)
    assert test_cov == pytest.approx(true_cov)


def test_rcv_robust_is_cluster_weighted(endog, exog):
    """weighted, "robust" equals "cluster" with each observation its own
    cluster (issue #114)"""
    rng = np.random.default_rng(0)
    weights = rng.uniform(0.2, 3.0, size=len(endog))
    model = RCR(endog, exog, weights=weights)
    results = model.fit()
    results_cluster = model.fit(cov_type="cluster")
    assert results_cluster.cov_params == pytest.approx(results.cov_params, rel=1e-8)
