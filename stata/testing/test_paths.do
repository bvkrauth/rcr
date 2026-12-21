run config_test `0'
which rcr
di "Data from file ${fname}" _newline ///
   "Parameter values for tests: os = ${os}, exe = ${exe}, tol = ${tol}"
*******************************************************************
* Test file paths that contain spaces
*******************************************************************
* rcr used to pass the path of rcrbounds.py (and, with the details
* option, the details file) to the external program without quotes,
* so it failed when the ado folder or Stata's temporary folder had a
* space in its path.
*
* This do-file installs a copy of the package in a folder whose name
* contains a space and checks that rcr still gives the usual results.
* The details file is a Stata tempfile, so that part of the fix can
* only be checked by starting Stata with the STATATMP environment
* variable set to a folder whose path contains a space.
rcr SAT Small_Class ${controls}
savedresults save basic e()
local spdir "`c(tmpdir)'/rcr path test"
capture mkdir "`spdir'"
if "${os}" == "Windows" {
    local fortran_exe "rcr.exe"
}
else if "${os}" == "Unix" {
    local fortran_exe "rcr"
}

foreach f in rcr.ado rcr_config.ado rcrbounds.py rcr_estat.ado ///
    rcr_predict.ado rcrplot.ado `fortran_exe' {
    findfile "`f'"
    local fn = r(fn)
    capture copy "`fn'" "`spdir'/`f'", replace
}
adopath - ../
adopath ++ "`spdir'"
discard
which rcr
findfile rcrbounds.py
assert strpos(r(fn), " ") > 0
* The default executable
rcr SAT Small_Class ${controls}
savedresults compare basic e(), tol(${tol})
* The details option
rcr SAT Small_Class ${controls}, details
assert _N > 0
use "${fname}", clear
* The Fortran executables
if "${os}" == "Windows" {
    rcr SAT Small_Class ${controls}, exe("windows-fortran")
}
else if "${os}" == "Unix" {
    rcr SAT Small_Class ${controls}, exe("unix-fortran")
}
* Restore the usual ado path and remove the copy
adopath - "`spdir'"
adopath ++ ../
discard
foreach f in rcr.ado rcr_config.ado rcrbounds.py rcr_estat.ado ///
    rcr_predict.ado rcrplot.ado `fortran_exe' {
    capture erase "`spdir'/`f'"
}
capture rmdir "`spdir'"
