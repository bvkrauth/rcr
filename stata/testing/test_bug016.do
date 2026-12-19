run config_test `0'
which rcr
di "Data from file ${fname}" _newline ///
   "Parameter values for tests: os = ${os}, exe = ${exe}, tol = ${tol}"
*****************************************************************************
* Test BUG016
*****************************************************************************
* Description of bug: when the treatment is uncorrelated with the controls
*                     (var(zhat) = 0), lambdaInf is infinite and betaxInf
*                     and lambda0 are undefined. The Python version passed
*                     these as missing, and rcr failed with r(504)
*                     ("estimates post: matrix has missing values"), so no
*                     results were posted.
*
*                     Fix: undefined estimates are posted as omitted
*                     (coefficient and variance of zero), with a note below
*                     the results.
* Treatment x is exactly uncorrelated with control c
clear
set obs 400
generate c = mod(_n, 2)
generate x = mod(floor((_n - 1) / 2), 2)
generate y = x + c + sin(_n)
quietly correlate x c
assert abs(r(rho)) < 1e-12
rcr y x c
* lambdaInf is infinite
assert _b[lambdaInf] > 8.0e306
assert _se[lambdaInf] == 0
* betaxInf and lambda0 are undefined, shown as omitted
assert _b[betaxInf] == 0
assert _se[betaxInf] == 0
assert _b[lambda0] == 0
assert _se[lambda0] == 0
* The bounds on betax are finite and have standard errors
assert abs(_b[betaxL]) < 1e6 & abs(_b[betaxH]) < 1e6
assert _b[betaxL] <= _b[betaxH]
assert _se[betaxL] > 0 & _se[betaxL] < .
assert _se[betaxH] > 0 & _se[betaxH] < .
assert e(betaxCI_L) < e(betaxCI_H)
if "${exe}" == "python" {
    assert strpos(`"`e(warnings)'"', "var(zhat) = 0") > 0
}
* Replay works and shows the same notes
rcr
