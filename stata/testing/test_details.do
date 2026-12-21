run config_test `0'
which rcr
di "Data from file ${fname}" _newline ///
   "Parameter values for tests: os = ${os}, exe = ${exe}, tol = ${tol}"
*******************************************************************
* Test DETAILS option
*******************************************************************
* Call RCR with DETAILS specified. This also produces a plot
rcr SAT Small_Class ${controls}, details
* With Stata 16 or higher, the DETAILS data are saved in frame rcr_details
* and the data in memory are unchanged
if c(stata_version) >= 16 {
	assert _N == 5839
	assert `"`e(details_frame)'"' == "rcr_details"
	frame change rcr_details
}
* Check to make sure the DETAILS data has not changed
if "${exe}" == "python" {
	assert _N == 32366	
	summarize lambda , detail
	assert reldif(r(p75), 43.73227676728001 ) <  ${tol}
	assert reldif(r(p50), 36.55386215795447 ) <  ${tol}
	assert reldif(r(p25), 32.29666075010086 ) <  ${tol}
	summarize betax , detail
	assert reldif(r(p75), 26.97436410307698 ) <  ${tol}
	assert r(p50) == 0
	assert reldif(r(p25), -26.97436410307697) <  ${tol}
}
else {
	assert _N == 30000
	summarize lambda , detail
	assert reldif(r(p75), 44.78824776422209 ) <  ${tol}
	assert reldif(r(p50), 36.85231368869719 ) <  ${tol}
	assert reldif(r(p25), 33.43887260299969 ) <  ${tol}
	summarize betax , detail
	assert reldif(r(p75), 25.00250025002501 ) <  ${tol}
	assert r(p50) == 0
	assert reldif(r(p25), -25.002500250025  ) <  ${tol}	
}
if c(stata_version) >= 16 {
	* rcr cannot be run from the rcr_details frame with the DETAILS option
	rcof "noisily rcr betax lambda betax lambda, details" == 110
	frame change default
	* rcrplot uses the frame, and still works after the data in memory change
	use "${fname}", clear
	rcrplot
	* If the frame is dropped, rcrplot gives an error message
	frame drop rcr_details
	rcof "noisily rcrplot" == 321
	* Without DETAILS, rcrplot gives an error message
	rcr SAT Small_Class ${controls}
	assert `"`e(details_frame)'"' == ""
	rcof "noisily rcrplot" == 321
}
