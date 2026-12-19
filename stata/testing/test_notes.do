run config_test `0'
which rcr
di "Data from file ${fname}" _newline ///
   "Parameter values for tests: os = ${os}, exe = ${exe}, tol = ${tol}"
*******************************************************************
* Test notes and warnings shown below the results
*******************************************************************
* e(exe) records the external program
rcr SAT Small_Class ${controls}
assert `"`e(exe)'"' == "${exe}"
* e(warnings) holds warnings issued during estimation (none here)
assert `"`e(warnings)'"' == ""
* Infinite bounds are noted below the results, and are posted with a
* standard error of zero
rcr SAT Small_Class ${controls}, lambda(0 .)
assert _b[betaxL] < -8.0e306
assert _b[betaxH] > 8.0e306
assert _se[betaxL] == 0
assert _se[betaxH] == 0
* Same with rescaled data
rcr SAT Small_Class ${controls}, lambda(0 .) rescale(yes)
assert _b[betaxL] < -8.0e306
assert _b[betaxH] > 8.0e306
* Notes are repeated when results are replayed
rcr
estimates replay
* The Fortran version is noted below the results
if "${os}" == "Windows" {
    rcr SAT Small_Class ${controls}, exe("windows-fortran")
    assert `"`e(exe)'"' == "windows-fortran"
}
else if "${os}" == "Unix" {
    rcr SAT Small_Class ${controls}, exe("unix-fortran")
    assert `"`e(exe)'"' == "unix-fortran"
}
