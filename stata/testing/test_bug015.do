run config_test `0'
which rcr
di "Data from file ${fname}" _newline ///
   "Parameter values for tests: os = ${os}, exe = ${exe}, tol = ${tol}"
*****************************************************************************
* Test BUG015
*****************************************************************************
* Description of bug: when the identified set for betax is empty, rcr
*                     reported betaxL = betaxH = 0 with standard errors of
*                     0 and no warning.
*
*                     With a single control, lambda(betax) is bounded (it
*                     jumps between finite values at betaxInf, see issue
*                     #86), so a lambda range above its maximum gives an
*                     empty identified set.
*
*                     Fix: the Python version now warns that the identified
*                     set is empty and passes missing bounds to Stata, and
*                     rcr stops with error 498 and an explanation.
*                     The deprecated Fortran version still has this bug.
* A nonempty identified set still works as before
rcr SAT Small_Class White_Asian , lambda(0 1)
assert _b[betaxL] < _b[betaxH]
if "${exe}" == "python" {
    * lambda(betax) is never between 1000 and 2000 with this control
    capture noisily rcr SAT Small_Class White_Asian , lambda(1000 2000)
    assert _rc == 498
    * Same with no upper bound on lambda
    capture noisily rcr SAT Small_Class White_Asian , lambda(1000 .)
    assert _rc == 498
}
