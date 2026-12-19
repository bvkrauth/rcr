version 8
capture program drop test_betax

program define test_betax, rclass
    syntax [=/exp]
    tempname cmd
    local `cmd' = e(cmd)
    if ("``cmd''" != "rcr") {
        error 301
    }
    if "`exp'" == "" {
        local exp 0
    }
    tempname tL tH tmax tdelt pvalue big
    * Infinite bounds are stored as +/- (roughly) maxdouble()/10
    scalar `big' = 0.99 * maxdouble() / 10
    local infL = (_b[betaxL] <= -`big')
    local infH = (_b[betaxH] >= `big')
    if (`infL' & `infH') {
        * The identified set is the whole real line: never reject
        scalar `pvalue' = 1
    }
    else if (`infL') {
        * Only the upper bound is finite: one-sided test against it
        scalar `tH' = (`exp' - _b[betaxH]) / _se[betaxH]
        scalar `pvalue' = normal(- `tH')
    }
    else if (`infH') {
        * Only the lower bound is finite: one-sided test against it
        scalar `tL' = (_b[betaxL] - `exp') / _se[betaxL]
        scalar `pvalue' = normal(- `tL')
    }
    else {
        scalar `tL' = (_b[betaxL] - `exp') / _se[betaxL]
        scalar `tH' = (`exp' - _b[betaxH]) / _se[betaxH]
        scalar `tmax' = max(`tL', `tH')
        scalar `tdelt' = (_b[betaxH] - _b[betaxL]) / max(_se[betaxL], _se[betaxH])
        scalar `pvalue' = 1 - normal(`tmax' + `tdelt') + normal(- `tmax')
    }
    di _newline as text " ( 1)     " as result "betax = `exp'"
    di _newline _column(10) as text "P-value = " as result %6.4f `pvalue'
    return scalar p = `pvalue'
end program

* test_betax

