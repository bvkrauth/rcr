"""
TEST_RF.RC Unit tests for fit() method of RCR object
"""

import warnings

import pytest
import numpy as np
import patsy

from rcrbounds import RCR, RCRResults


# Basic functionality
def test_rf_basic(model):
    """RCR.fit with default options"""
    results = model.fit()
    assert isinstance(results, RCRResults)
    assert isinstance(results.model, RCR)
    assert results.model == model
    trueparams = np.asarray(
        [12.31059909, 8.16970997, 28.93548917, 5.13504376, 5.20150257]
    )
    truecov = np.asarray(
        [
            [
                4.40273105e00,
                1.68091057e00,
                1.48603397e01,
                2.62163549e-02,
                1.48105699e-02,
            ],
            [
                1.68091057e00,
                9.36816074e02,
                -3.30554494e03,
                -2.08604784e01,
                9.45995702e-02,
            ],
            [
                1.48603397e01,
                -3.30554494e03,
                1.17764763e04,
                7.63213528e01,
                2.09329548e00,
            ],
            [
                2.62163549e-02,
                -2.08604784e01,
                7.63213528e01,
                9.15729396e-01,
                4.38565221e-01,
            ],
            [
                1.48105699e-02,
                9.45995702e-02,
                2.09329548e00,
                4.38565221e-01,
                4.30902711e-01,
            ],
        ]
    )
    assert results.params == pytest.approx(trueparams)
    # We will check values by checking other calculations
    assert results.cov_params.shape == (5, 5)
    assert results.cov_params == pytest.approx(truecov)
    # We will not check values here, though maybe we should
    assert results.details.shape == (2, 30000)
    assert results.param_names == ["rcInf", "effectInf", "rc0", "effectL", "effectH"]


# Set rc_range
def test_rf_lr(model, endog, exog):
    """RCR.fit with finite rc_range set"""
    trueparams = np.asarray(
        [12.31059909, 8.16970997, 28.93548917, 5.20150257, 5.20150257]
    )
    results = model.fit(rc_range=np.asarray([0.0, 0.0]))
    assert results.params == pytest.approx(trueparams)
    model = RCR(endog, exog, rc_range=np.asarray([0.0, 0.0]))
    results = model.fit()
    assert results.params == pytest.approx(trueparams)
    results = model.fit(rc_range=np.asarray([0.0, 0.0]))
    assert results.params == pytest.approx(trueparams)


def test_rf_lrnolb(model):
    """RCR.fit with rc_range with no lower bound"""
    trueparams = np.asarray(
        [12.31059909, 8.16970997, 28.93548917, 5.13504376, 8.16970997]
    )
    # This used to produce an "Inaccurate SE" warning (issue #10)
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        results = model.fit(rc_range=np.asarray([-np.inf, 1]))
    assert results.params == pytest.approx(trueparams)


def test_rf_lrnoub(model):
    """RCR.fit with rc_range with no upper bound"""
    trueparams = np.asarray([12.31059909, 8.16970997, 28.93548917, -np.inf, np.inf])
    # for infinite values covariance should be NaN.  For
    # Stata compatibility it is zurrently zero.
    truecov = np.asarray(
        [
            [4.40273105e00, 1.68091057e00, 1.48603397e01, 0.00000000e00, 0.00000000e00],
            [
                1.68091057e00,
                9.36816074e02,
                -3.30554494e03,
                0.00000000e00,
                0.00000000e00,
            ],
            [
                1.48603397e01,
                -3.30554494e03,
                1.17764763e04,
                0.00000000e00,
                0.00000000e00,
            ],
            [0.00000000e00, 0.00000000e00, 0.00000000e00, 0.00000000e00, 0.00000000e00],
            [0.00000000e00, 0.00000000e00, 0.00000000e00, 0.00000000e00, 0.00000000e00],
        ]
    )
    results = model.fit(rc_range=np.asarray([0, np.inf]))
    assert results.params == pytest.approx(trueparams)
    assert results.cov_params == pytest.approx(truecov)


# Exceptions for rc_range
def test_rf_lr2d(model):
    """raise exception if rc_range is a 2-d array"""
    try:
        model.fit(rc_range=np.zeros((2, 2)))
    except TypeError:
        pass
    else:
        raise AssertionError


# rc_range has wrong number of elements
def test_rf_lr1e(model):
    """raise exception if rc_range has wrong # of elements"""
    try:
        model.fit(rc_range=np.zeros(1))
    except TypeError:
        pass
    else:
        raise AssertionError


def test_rf_lrnan(model):
    """raise exception if rc_range has NaN values"""
    try:
        model.fit(rc_range=np.asarray([0, np.nan]))
    except ValueError:
        pass
    else:
        raise AssertionError


def test_rf_lrnotsorted(model):
    """raise exception if rc_range is out of order"""
    try:
        model.fit(rc_range=np.asarray([1.0, 0.0]))
    except ValueError:
        pass
    else:
        raise AssertionError


# Covariance matrix options
def test_rf_vceadj(model):
    """use vceadj to modify covariance matrix"""
    truecov = np.asarray(
        [
            [
                2.20136553e00,
                8.40455283e-01,
                7.43016985e00,
                1.31081775e-02,
                7.40528497e-03,
            ],
            [
                8.40455283e-01,
                4.68408037e02,
                -1.65277247e03,
                -1.04302392e01,
                4.72997851e-02,
            ],
            [
                7.43016985e00,
                -1.65277247e03,
                5.88823814e03,
                3.81606764e01,
                1.04664774e00,
            ],
            [
                1.31081775e-02,
                -1.04302392e01,
                3.81606764e01,
                4.57864698e-01,
                2.19282610e-01,
            ],
            [
                7.40528497e-03,
                4.72997851e-02,
                1.04664774e00,
                2.19282610e-01,
                2.15451356e-01,
            ],
        ]
    )
    results = model.fit(cov_type="robust", vceadj=0.5)
    assert results.cov_params == pytest.approx(truecov)


def test_rf_ctunsup(model):
    """raise exception if cov_type is unsupported"""
    try:
        model.fit(cov_type="unsupported")
    except ValueError:
        pass
    else:
        raise AssertionError


def test_rf_vcestr(model):
    """raise exception if vceadj is non-numeric"""
    try:
        model.fit(vceadj="a string")
    except TypeError:
        pass
    else:
        raise AssertionError


def test_rf_vcearr(model):
    """raise exception if vceadj is non-scalar"""
    try:
        model.fit(vceadj=np.asarray([1.0, 2.0]))
    except TypeError:
        pass
    else:
        raise AssertionError


def test_rf_vceneg(model):
    """raise exception if vceadj is negative"""
    try:
        model.fit(vceadj=-1.0)
    except ValueError:
        pass
    else:
        raise AssertionError


def test_rf_weighted(endog, exog, weights):
    """estimate with weights"""
    msk = weights > 0.5
    model0 = RCR(endog[msk], exog[msk])
    model1 = RCR(endog, exog, weights=weights)
    model2 = RCR(endog, exog)
    res0 = model0.fit()
    res1 = model1.fit()
    res2 = model2.fit(weights=weights)
    assert res1.params == pytest.approx(res0.params)
    assert res1.cov_params == pytest.approx(res0.cov_params)
    assert res1.model.nobs == res0.model.nobs
    assert res2.params == pytest.approx(res0.params)
    assert res2.cov_params == pytest.approx(res0.cov_params)
    assert res2.model.nobs == res0.model.nobs


def test_rf_cluster(endog, exog, clusters):
    """estimate with cluster-robust standard errors"""
    model = RCR(endog, exog, cov_type="cluster", groupvar=clusters)
    truecov = np.array(
        [
            [
                6.91681472e01,
                1.26630806e02,
                -1.21548954e02,
                -1.94406588e00,
                1.22940162e-01,
            ],
            [
                1.26630806e02,
                1.90495752e03,
                -6.12590889e03,
                -3.75141027e01,
                3.66381486e00,
            ],
            [
                -1.21548954e02,
                -6.12590889e03,
                2.10764578e04,
                1.29096257e02,
                -6.60769826e00,
            ],
            [
                -1.94406588e00,
                -3.75141027e01,
                1.29096257e02,
                1.84604809e00,
                1.00506874e00,
            ],
            [
                1.22940162e-01,
                3.66381486e00,
                -6.60769826e00,
                1.00506874e00,
                1.06212946e00,
            ],
        ]
    )
    result = model.fit()
    assert result.model.ngroups == 323
    assert result.cov_params == pytest.approx(truecov)


def test_rf_nocluster(endog, exog):
    """estimate with cluster-robust standard errors but no groupvar"""
    model = RCR(endog, exog, cov_type="cluster")
    truecov = np.asarray(
        [
            [
                4.40273105e00,
                1.68091057e00,
                1.48603397e01,
                2.62163549e-02,
                1.48105699e-02,
            ],
            [
                1.68091057e00,
                9.36816074e02,
                -3.30554494e03,
                -2.08604784e01,
                9.45995702e-02,
            ],
            [
                1.48603397e01,
                -3.30554494e03,
                1.17764763e04,
                7.63213528e01,
                2.09329548e00,
            ],
            [
                2.62163549e-02,
                -2.08604784e01,
                7.63213528e01,
                9.15729396e-01,
                4.38565221e-01,
            ],
            [
                1.48105699e-02,
                9.45995702e-02,
                2.09329548e00,
                4.38565221e-01,
                4.30902711e-01,
            ],
        ]
    )
    result = model.fit()
    assert result.cov_params == pytest.approx(truecov)


def test_rf_clust_and_wt(endog, exog, clusters, weights):
    """estimate with weights and clusters"""
    model = RCR(endog, exog, cov_type="cluster", groupvar=clusters, weights=weights)
    # Values updated when data centering was added (issue #11); the
    # lambdaInf row moved by up to 5e-6 in absolute terms, toward a
    # high-precision check of var(lambdaInf) = 650.23965.
    # Values updated again when numerical derivatives were made
    # scale-aware: cov(rcInf, effectInf) and cov(rcInf, effectL)
    # moved by about 5e-6 in relative terms, to within 1e-9 of a
    # high-precision check (107.8446392463 and -0.1317523671).
    truecov = np.array(
        [
            [
                6.50239675e02,
                1.07844639e02,
                -9.32223494e02,
                -1.31752367e-01,
                -2.38992019e01,
            ],
            [
                1.07844639e02,
                9.97990718e03,
                -4.14671277e03,
                2.72173699e01,
                -6.49984264e01,
            ],
            [
                -9.32223494e02,
                -4.14671277e03,
                2.95964718e03,
                -1.76052641e01,
                5.18035061e01,
            ],
            [
                -1.31752367e-01,
                2.72173699e01,
                -1.76052641e01,
                2.18090187e00,
                1.96384166e00,
            ],
            [
                -2.38992019e01,
                -6.49984264e01,
                5.18035061e01,
                1.96384166e00,
                3.39851221e00,
            ],
        ]
    )
    result = model.fit()
    assert result.model.nobs == 3325
    assert result.model.ngroups == 184
    assert result.cov_params == pytest.approx(truecov)


@pytest.mark.parametrize("shift", [1.0e4, 1.0e6])
def test_rf_shift_invariant(dat, rcr_formula, shift):
    """estimates and standard errors do not change when constants
    are added to the data (issue #11)"""
    # pylint: disable=no-member
    endog, exog = patsy.dmatrices(rcr_formula, dat)
    base = RCR(endog, exog).fit()
    shifted_dat = dat.copy()
    shifted_dat["SAT"] = shifted_dat["SAT"] + shift
    shifted_dat["Small_Class"] = shifted_dat["Small_Class"] + shift / 100
    shifted_dat["Teacher_Experience"] = shifted_dat["Teacher_Experience"] + shift / 100
    endog, exog = patsy.dmatrices(rcr_formula, shifted_dat)
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        shifted = RCR(endog, exog).fit()
    assert shifted.params == pytest.approx(base.params, rel=1e-8)
    assert shifted.cov_params == pytest.approx(base.cov_params, rel=1e-6)


@pytest.mark.parametrize(
    "var,scale",
    [
        ("SAT", 1.0e-4),
        ("SAT", 1.0e4),
        ("Small_Class", 1.0e-4),
        ("Small_Class", 10.0),
        ("Small_Class", 1.0e4),
        ("Teacher_Experience", 1.0e-6),
        ("Teacher_Experience", 1.0e6),
    ],
)
def test_rf_scale_invariant(dat, rcr_formula, var, scale):
    """estimates and standard errors change in the expected way when a
    variable is rescaled"""
    # pylint: disable=no-member
    endog, exog = patsy.dmatrices(rcr_formula, dat)
    base = RCR(endog, exog).fit()
    scaled_dat = dat.copy()
    scaled_dat[var] = scaled_dat[var] * scale
    endog, exog = patsy.dmatrices(rcr_formula, scaled_dat)
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        scaled = RCR(endog, exog).fit()
    # rcInf and rc0 are unit-free; effectInf, effectL and effectH are
    # in units of the outcome per unit of the treatment
    effect_factor = {"SAT": scale, "Small_Class": 1.0 / scale}.get(var, 1.0)
    factor = np.array([1.0, effect_factor, 1.0, effect_factor, effect_factor])
    assert scaled.params == pytest.approx(base.params * factor, rel=1e-8)
    assert scaled.cov_params == pytest.approx(
        base.cov_params * np.outer(factor, factor), rel=1e-6
    )


def test_rf_rct():
    """estimate when the treatment is exactly uncorrelated with the
    control, as in a balanced randomized experiment"""
    # This used to fail with an UnboundLocalError
    rng = np.random.default_rng(0)
    nobs = 2000
    xvar = np.tile([1.0, -1.0], nobs // 2)
    treat = np.tile([1.0, 1.0, -1.0, -1.0], nobs // 4)
    yvar = rng.normal(size=nobs) + 0.7 * treat + xvar
    exog = np.column_stack([np.ones(nobs), xvar])
    endog = np.column_stack([yvar, treat])
    with pytest.warns(UserWarning, match="var\\(zhat\\) = 0"):
        result = RCR(endog, exog).fit()
    ols = np.cov(yvar, treat)[0, 1] / np.var(treat, ddof=1)
    assert result.params[0] == np.inf
    assert result.params[3:5] == pytest.approx([ols, ols])
    se = result.params_se()
    assert np.isfinite(se[3]) and se[3] > 0
    assert se[4] == se[3]


@pytest.mark.parametrize(
    "rc_range,flip",
    [((-np.inf, 0.0), 1.0), ((-np.inf, 1.0), 1.0), ((-np.inf, 0.0), -1.0)],
)
def test_rf_unbounded_rc(dat, rcr_formula, rc_range, flip):
    """bound next to effect_inf equals effect_inf, with the same standard
    error, when rc_range is unbounded (issue #10)"""
    # pylint: disable=no-member
    endog, exog = patsy.dmatrices(rcr_formula, dat)
    endog = np.asarray(endog) * np.array([1.0, flip])
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        result = RCR(endog, exog, rc_range=np.array(rc_range)).fit()
    se = result.params_se()
    # The upper bound (or lower bound if treatment is flipped) is effect_inf
    j = 4 if flip > 0 else 3
    assert result.params[j] == result.params[1]
    assert se[j] == pytest.approx(se[1])
    assert result.cov_params[j, 1] == pytest.approx(se[1] ** 2)


@pytest.mark.parametrize("rc_low", [-np.inf, -1e6, -1000.0])
@pytest.mark.parametrize("flip", [1.0, -1.0])
def test_rf_one_control(dat, rc_low, flip):
    """with one control, rc(effect) jumps between finite values at
    effect_inf, so the bound is effect_inf whenever rc_low is beyond the
    jump (issue #86)"""
    # pylint: disable=no-member
    endog, exog = patsy.dmatrices("SAT + Small_Class ~ White_Asian", dat)
    endog = np.asarray(endog) * np.array([1.0, flip])
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        result = RCR(endog, exog, rc_range=np.array([rc_low, 0.0])).fit()
    se = result.params_se()
    j = 4 if flip > 0 else 3
    assert result.params[j] == result.params[1]
    assert se[j] == pytest.approx(se[1])


def test_rf_large_rc(model):
    """large but finite rc_range gives an accurate bound and standard
    error, without a spurious warning (issue #86)"""
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        result = model.fit(rc_range=np.array([-1e6, 0.0]))
    # The upper bound is the root of rc(effect) = -1e6, not effect_inf
    assert result.params[4] < result.params[1]
    assert model.rcvals(result.params[4:5])[0][0] == pytest.approx(-1e6)
    # Checked against a direct numerical derivative of the root
    assert result.params_se()[4] == pytest.approx(30.60606, rel=1e-5)


def test_rf_nonrobust_deprecated(model):
    """cov_type="nonrobust" is a deprecated name for "robust" (#104)"""
    results = model.fit()
    with pytest.warns(FutureWarning, match="nonrobust"):
        results_old = model.fit(cov_type="nonrobust")
    assert results_old.model.cov_type == "robust"
    assert results_old.cov_params == pytest.approx(results.cov_params, rel=1e-8)
    with pytest.warns(FutureWarning, match="nonrobust"):
        RCR(model.endog, model.exog, cov_type="nonrobust")


def test_rf_robust_is_cluster_without_groupvar(model):
    """unweighted, "robust" equals "cluster" with each observation its own
    cluster, so the default standard errors are heteroskedasticity-robust"""
    results = model.fit()
    results_cluster = model.fit(cov_type="cluster")
    assert results.model.cov_type == "robust"
    assert results_cluster.cov_params == pytest.approx(results.cov_params, rel=1e-8)


def test_rf_kwargs_keep_weights_and_groups(endog, exog, weights, clusters):
    """fit() with arguments keeps the model's weights and groups, whether
    or not they have names"""
    for wts, grp in [(weights, clusters), (np.asarray(weights), np.asarray(clusters))]:
        model = RCR(endog, exog, weights=wts, groupvar=grp, cov_type="cluster")
        results = model.fit(rc_range=np.array([0.0, 2.0]))
        assert all(results.model.weights == model.weights)
        assert all(results.model.groupvar == model.groupvar)
        assert results.model.weights_name == model.weights_name
        assert results.model.groupvar_name == model.groupvar_name
