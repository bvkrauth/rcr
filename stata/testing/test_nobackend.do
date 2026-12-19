run config_test `0'
which rcr
di "Data from file ${fname}" _newline ///
   "Parameter values for tests: os = ${os}, exe = ${exe}, tol = ${tol}"
*******************************************************************
* Test the error when no external program is available
*******************************************************************
* On MacOS without Python, rcr_config reports that no external program
* is available ("none"). Simulate this with a stub rcr_config that
* comes first on the ado path.
local stubdir "`c(tmpdir)'/rcr_stub_config"
capture mkdir "`stubdir'"
tempname fh
file open `fh' using "`stubdir'/rcr_config.ado", write replace
file write `fh' "program define rcr_config, rclass" _n
file write `fh' `"    return local default_version "none""' _n
file write `fh' "end" _n
file close `fh'
adopath ++ "`stubdir'"
discard
rcof "noisily rcr SAT Small_Class ${controls}" == 498
* Restore the usual ado path and remove the stub
adopath - "`stubdir'"
discard
erase "`stubdir'/rcr_config.ado"
capture rmdir "`stubdir'"
* rcr works again
rcr SAT Small_Class ${controls}
