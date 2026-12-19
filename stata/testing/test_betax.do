run config_test `0'
which rcr
which test_betax
di "Data from file ${fname}" _newline ///
   "Parameter values for tests: os = ${os}, exe = ${exe}, tol = ${tol}"
*******************************************************************
* Test TEST_BETAX postestimation command
*******************************************************************
rcr SAT Small_Class ${controls}
* Default is to test betax = 0
test_betax
assert reldif( r(p)  , 6.75341735534e - 08 ) <  ${tol}
* Can also use =exp
test_betax =  3.29158
assert reldif( r(p)  , .0500000163998828 ) <  ${tol}
* With one infinite bound, the test is one-sided against the finite bound,
* so testing betax = betaxH gives a p-value of one half
rcr SAT Small_Class ${controls}, lambda(. 0)
if (_b[betaxL] < -8.0e306) & (_b[betaxH] < 8.0e306) {
    test_betax = _b[betaxH]
    assert reldif( r(p) , 0.5 ) < ${tol}
}
* With both bounds infinite, the p-value is 1
rcr SAT Small_Class ${controls}, lambda(0 .)
test_betax
assert r(p) == 1
