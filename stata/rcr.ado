******************************************************************************
*
* RCR.ADO    Stata ado-file
*
* Description: Performs RCR estimation in Stata
*
* Authors:    Mohsen Javdani, Simon Fraser University
*        Brian Krauth, Simon Fraser University
*
*
*
******************************************************************************

******************************************************************************
* Main RCR program
******************************************************************************
capture program drop rcr
program define rcr , eclass byable(recall)
    * If we are "replaying" (i.e. the user typed RCR with no arguments, or
    * ESTIMATES REPLAY) just display the most recent results
    if (replay() > 0){
        if ("`e(cmd)'" != "rcr") {
            if ("`e(cmd)'" != "") {
                di as error "last estimates are from `e(cmd)', not rcr"
                exit 301
            }
            error 301
        }
        di_rcr `0'
        Footer_rcr `0'
        exit
    }
    * Otherwise, process all of the arguments
    * VARLIST is a list of 3+ variables:
    *     First var = y(outcome)
    *     Second var = x(treatment)
    *     Remaining vars= c(controls)
    * The limit on number of control variables is a function of Stata's limits
    * on MATSIZE
    * IF/IN/WEIGHTS are standard estimation command options
    * CLUSTER and VCE are also standard options
    * SAVE is an undocumented option to save intermediate files
    * RESCALE is an option to standardize the data
    * EXE is an option to force a particular version of the external program
    * DETAILS is an option to save details for graphing
    * CITYPE is a special option for the type of confidence interval to
    * calculate for BetaX
    * LEVEL is a standard option for specifying the confidence level
    * LAMBDA describes the lower and upper bound for the lambda (relative
    * correlation) parameter. A missing value for the upper [lower] bound
    * indicates that there is no upper [lower] bound
    syntax varlist(min = 3 fv ts) ///
            [if] [in] [fw aw pw iw] ///
            [, CLuster(varname) ///
            vce(namelist min = 2 max = 2) ///
            SAVe ///
            REScale(string) ///
            exe(string) ///
            vceadj(real 1.0) ///
            DETails ///
            citype(string) ///
            Level(cilevel) ///
            lambda(numlist max = 2 min = 2 missingokay ) ]
    tempname lamb length moments lambf results V b gradient
    **** (1) Process the command options
    * Process varlist
    * Check to see if factor or time series variables are in use
    local fvops = "`s(fvops)'" == "true" | "`s(tsops)'" == "true" | _caller() >= 11
    * The first variable name in varlist refers to the outcome variable and
    * will be stored in DEPVAR
    gettoken depvar indepvar: varlist
    * The second variable name in varlist refers to the treatment variable and
    * will be stored in TREATVAR
    * The remaining variable name(s) refer to the control variable(s) and will
    * be stored in CTRLVAR
    gettoken treatvar ctrlvar: indepvar
    * The next line processes the IF and IN user options according to Stata's
    * rules.
    marksample touse
    * The weights (fw aw pw iw) and level are automatically processed by Stata
    * Process RESCALE
    * Option is not case sensitive
    local rescale = lower("`rescale'")
    * Valid answers are "yes", "no", and "auto"
    * The default ("auto") is currently "no" in the interest of backwards
    * compatibility. In the next full version this default may change to
    * "yes".
    if !missing("`rescale'") & !inlist("`rescale'" ,"yes", "no", "auto") {
        di as error "rescale option `rescale' not valid, must be yes, no, or auto"
        error 198
    }
    if inlist("`rescale'", "", "auto") {
        local rescale "no"
    }
    if ("`citype'" == "") {
        local citype "Conservative"
    }
    * Valid CI types are conservative, lower, upper, and imbens-manski.
    * Option is not case sensitive.
    if !inlist(lower("`citype'"), "conservative", "lower", "upper", ///
        "imbens-manski") {
        di as error "citype(`citype') not valid; must be conservative, " ///
            "imbens-manski, lower, or upper"
        error 198
    }
    * Process EXE. Valid values are python, windows-fortran, and
    * unix-fortran. If not provided, the default is chosen later.
    if !inlist("`exe'", "", "python", "windows-fortran", "unix-fortran") {
        di as error "exe(`exe') not valid; must be python, " ///
            "windows-fortran, or unix-fortran"
        error 198
    }
    * With Stata 16 or higher, DETAILS saves its data in the frame
    * rcr_details, so that frame cannot be the current frame.
    if ("`details'" == "details") & (c(stata_version) >= 16) {
        if ("`c(frame)'" == "rcr_details") {
            di as error "The details option saves its data in frame " ///
                "rcr_details, so rcr cannot be run from that frame." ///
                _newline "Use {cmd:frame change} to switch to another frame."
            error 110
        }
    }
    if ("`lambda'" == "") {
        * The default interval is [0,1]
        local lambda = "0 1"
    }
    * Move the input lambda into a matrix
    local lambda : list retokenize lambda
    local lambda = subinstr("(`lambda')"," ",",",.)
    matrix `lamb' = `lambda'
    * If vceadj < 0, then issue an error
    if `vceadj' < 0 {
        di as error "Negative values for vceadj not allowed"
        error 198
    }
    * Process vce
    if "`vce'" != "" {
        gettoken vce1 vce2: vce
        if "`vce1'" != "cluster" {
            di as error "vce option `vce1' not allowed"
            error 198
        }
        confirm variable `vce2'
        unab vce2 : `vce2'
        if "`cluster'" == "" {
            local cluster "`vce2'"
        }
        if "`cluster'" != "`vce2'" {
            di as error "options cluster() and vce(cluster) are in conflict"
            error 100
        }
    }
    **** (2) Process factor variables
    * See Stata advice at:
    * https://www.stata.com/support/faqs/programming/factor-variable-support/
    if (`fvops' == 1) {
        * Some commands need to be executed in version 11 or higher
        local v11plus: di "version " string(max(11,_caller())) ", missing: "
        * The dependent and treatment variables cannot be factor variables
        _fv_check_depvar `depvar' `treatvar'
        * INCLUDED is the full set of control variables, expanding out
        *  factors and time series and dropping omitted variables
        quietly fvrevar `ctrlvar' if `touse' == 1
        quietly `v11plus' _rmcoll `r(varlist)' if `touse' == 1, expand
        local included = ustrregexra("`r(varlist)'","o\.[A-Za-z0-9\_]+", "",.)
        quietly fvrevar `depvar' if `touse' == 1
        local inc_depvar = r(varlist)
        quietly fvrevar `treatvar' if `touse' == 1
        local inc_treatvar = r(varlist)
    }
    else {
        local included "`ctrlvar'"
        local inc_depvar "`depvar'"
        local inc_treatvar "`treatvar'"
    }
    * Redefine varlist to use INCLUDED rather than CTRLVAR
    local varlist `inc_depvar' `inc_treatvar' `included'
    **** (3) Set the appropriate matsize
    * The number of explanatory variables is limited by the value of matsize.
    * The algorithm is based on the second moment
    * matrix of the data.  With K variables (1 outcome, 1 explanatory,
    * K-2 control), that matrix is
    * (K+1)*(K+1) because of the intercept.   So there can be no more than:
    *      25 = floor(sqrt(800)-3) control variables for Stata BE/IC
    *      101 = floor(sqrt(11000)-3) control variables for Stata SE/MP
    * NOTE: The second moment matrix is symmetric, so the code could be
    * rewritten to take advantage of that. By my calculation, this would
    * raise the Stata IC limit to 36 control variables, and the Stata SE limit
    * to 146.
    local mat_max = c(max_matsize)
    local mat_min = c(min_matsize)
    local mat_current = c(matsize)
    local numall: word count `varlist'
    local mat_needed = (`numall' + 1) ^ 2
    if (`mat_needed' > `mat_max') {
        di as error "Too many (" (`numall' - 2)    ") explanatory variables. Maximum number for this Stata version is " (floor(sqrt(c(max_matsize))) - 3)
        error 103
    }
    * matsize does not apply for Stata version 16 and up
    if (`mat_needed' > `mat_current') & (c(stata_version) < 16) {
        set matsize `mat_needed'
    }
    **** (4) Check the data
    * Grab the number of included control variables
    local num : word count `included'
    * If no included control variables, issue an error
    if (`num' == 0) {
        di as error "No variation in control variables"
        error 1
    }
    * Grab the number of all the variables specified in the RCR command
    * (should be num + 2)
    local numall: word count `varlist'
    * Check for whether there are enough observations
    quietly count if `touse' == 1
    local nobs = r(N)
    if `nobs' == 0 {
        error 2000
    }
    if `nobs'  < `numall' {
        error 2001
    }
    * Check to make sure the covariance matrix is positive definite
    * Use the same weights as the estimation, so that observations with
    * zero weight cannot hide a constant variable. CORRELATE only allows
    * aweights and fweights, so pweights and iweights are used as aweights.
    local cwgt ""
    if "`weight'" == "fweight" {
        local cwgt "[fw`exp']"
    }
    else if "`weight'" != "" {
        local cwgt "[aw`exp']"
    }
    quietly correlate `varlist' if `touse' == 1 `cwgt', covariance
    tempname covmat
    matrix `covmat' = r(C)
    if (det(`covmat') <= 0) {
        if `covmat'[1,1] <= 0 {
            di as error "Error: Dependent variable is constant."
            error 1
        }
        if `covmat'[2,2] <= 0 {
            di as error "Error: Treatment variable is constant."
            error 1
        }
        matrix `covmat' = `covmat'[3...,3...]
        if (diag0cnt(`covmat') > 0) {
            di as error "Error: At least one control variable is constant."
            error 1
        }
        if (det(`covmat')) <= 0 {
            di as error "Error: Control variables are perfectly collinear."
            error 1
        }
        di as error "Warning: At least one variable is perfectly collinear with other variables."
        di as error "RCR will continue but results should be viewed with caution."
        * Keep a list of warnings, to be stored in e(warnings) and repeated
        * below the results
        local warnlist `"`warnlist' `"At least one variable is perfectly collinear with other variables."'"'
    }
    **** (5) Center the data, and rescale it if RESCALE is set to yes
    * RCR estimates are invariant to adding constants to any variable, but
    * the numerical derivatives used to calculate standard errors are not
    * when variables have large means relative to their standard deviations
    * (see issue #11). So we always center each variable at its (weighted)
    * mean. If RESCALE is yes, we also divide by its standard deviation.
    * The centered/rescaled variables are new temporary variables, so the
    * user's data is never modified.
    tempname m sd betafac bfac
    quietly mean `varlist' if `touse' == 1 [`weight'`exp']
    matrix `m' = e(b)
    if "`rescale'" == "yes" {
        quietly estat sd
        matrix `sd' = r(sd)
        scalar `betafac' = `sd'[1,1] / `sd'[1,2]
        matrix `bfac' = [1, `betafac', 1, `betafac', `betafac']
    }
    local cvarlist ""
    local i = 0
    foreach vname in `varlist' {
        local i = `i' + 1
        tempvar cvar`i'
        if "`rescale'" == "yes" {
            quietly generate double `cvar`i'' = (`vname' - `m'[1,`i']) / `sd'[1,`i'] if `touse' == 1
        }
        else {
            quietly generate double `cvar`i'' = `vname' - `m'[1,`i'] if `touse' == 1
        }
        local cvarlist "`cvarlist' `cvar`i''"
    }
    gettoken inc_depvar included : cvarlist
    gettoken inc_treatvar included : included
    local varlist `inc_depvar' `inc_treatvar' `included'
    **** (6) Calculate the moment vector (moments) and its variance (V)
    * Tokenize divides string into tokens, storing the result in `1', `2', ...
    * (the positional local macros).  Tokens are determined based on the
    * parsing characters pchars, which default to a space if not specified
    tokenize `included'
    * Generate all the temporary variables we will need for the moment vector
    forvalues thisrow = 1 / `numall'{
        forvalues thiscolumn = 1 / `numall' {
            tempvar X`thisrow'X`thiscolumn'
            capture tempvar X`thisrow'Y
            capture tempvar X`thisrow'Z
        }
    }
    tempvar y2 yz z2
    * Now, for each of the variables in the moment vector, we need to do two
    * things:
    *     (1) Generate the variable if it doesn't already exist.
    *     (2) Maintain a running list of the variables we have generated, in
    *         the macro BIGLIST
    * WARNING: Be very careful with BIGLIST.  It can grow very large, and this
    * creates a hidden risk in Stata.  The maximum size of a *macro* in Stata
    * is very large (67,784 in Intercooled) but the maximum size of a
    * *string variable* is very small (244).  What's worse is that if you use
    * a macro in any string expression (roughly, anything that involves an
    * equals sign) it will get quietly truncated to 244 characters.  No error
    * or warning message. This can create very hard-to-find bugs in the
    * program. So the rule of thumb is to never use BIGLIST in any expression
    * involving a "=".
    * First, add the original variables.  They don't need to be generated.
    local biglist "`included' `inc_depvar' `inc_treatvar'"
    * Next, add all of the cross-products between X and (X,y,z)
    forvalues thisrow = 1 / `num'{
            forvalues thiscolumn = 1 / `num' {
                if `thisrow' <= `thiscolumn' {
                    * Assign values to the temp names created before, these
                    * are X products with no repetition
                    *``thisrow'' and ``thiscolumn'' come from elements of
                    * INCLUDED that I tokenized above
                    generate double `X`thisrow'X`thiscolumn'' = ``thisrow'' * ``thiscolumn''
                    * adding X products to the local macro
                    local biglist "`biglist' `X`thisrow'X`thiscolumn''"
                }
            }
            * The following code assigns values to X(thisrow)Y products,
            * thisrow changing from 1 to #ctrl vars
            generate double `X`thisrow'Y' = ``thisrow'' * `inc_depvar'
            local biglist "`biglist' `X`thisrow'Y'"
            * The following code assigns values to X(thisrow)Z products,
            * thisrow changing from 1 to #ctrl vars
            generate double `X`thisrow'Z' = ``thisrow'' * `inc_treatvar'
            local biglist "`biglist' `X`thisrow'Z'"
    }
    * We also want the cross-products of y and z
    quietly generate double `y2' = `inc_depvar' * `inc_depvar'
    quietly generate double `yz' = `inc_depvar' * `inc_treatvar'
    quietly generate double `z2' = `inc_treatvar' * `inc_treatvar'
    * Since we want to replicate the same order of variables we have in
    * R code, we add `y2' `yz' `z2' at the very end
    local biglist "`biglist' `y2' `yz' `z2'"
    * This line is where we actually estimate the moment vector.
    quietly mean `biglist' if `touse' == 1 [`weight'`exp'], cluster(`cluster')
    **** (7) Prepare the results for output to the Fortran program
    * LENGTH will be the first row in the file.  It contains three numbers:
    *    The size of the moment vector (colsof(e(b))
    *    The number of lambda ranges provided (always 1 for this program)
    *    A big floating-point number.  All numbers above this will be treated
    *    as infinite (maxdouble()/10)
    * this is the length of the moment vector and lambda vector
    matrix `length' = (colsof(e(b)), 1, maxdouble() / 10)
    * MOMENTS will be the second row in the file.  It is the vector of moments
    * that we just calculated
    matrix `moments' = e(b)
    * LAMBF will be the third row in the file.  It replaces missing values
    * (which Fortran can't handle) with very large values.
    matrix `lambf' = ( cond(missing(`lamb'[1,1]), - maxdouble(), `lamb'[1,1]), cond(missing(`lamb'[1,2]), maxdouble(), `lamb'[1,2]))
    * The following code will check that the number of integers specified in
    * lambda option is even.  It's currently unnecessary, since we currently
    * allow 2 and only 2.  We'll keep it here in case we change.
    * local ncolslamb=colsof(lamb)
    * tempvar remainder
    * generate double `remainder'=mod(`ncolslamb',2)
    * if (`remainder'~=0) {
    *     di as err "you have to specify an interval for lambda e.g. lambda(3,6)"
    *      exit 198
    *  }
    **** (8) Output the moment vector and other information to a text file
    * The data will be passed in temporary files
    tempfile input_file output_file log_file detail_file
    if ("`save'" == "save") {
        di "Files to be saved"
        local input_file "in.txt"
        local output_file "out.txt"
        local log_file "log.txt"
        local detail_file "details.txt"
    }
    if ("`details'" != "details") {
        local detail_file ""
    }
    * Write the data to the `input_file' file
    * vector of lengths
    quietly mat2txt, matrix(`length') saving("`input_file'") replace
    * Vector of moments
    quietly mat2txt, matrix(`moments') saving("`input_file'") append
    * lambda vector
    quietly mat2txt, matrix(`lambf') saving("`input_file'") append
    **** (9) Call the RCR program
    * See if Python is supported in this environment
    quietly rcr_config
    if "`exe'" == "" {
        local exe = r(default_version)
        * Tell the user if Stata supports Python but RCR could not use it
        if (c(stata_version) >= 16) & inlist("`exe'", "windows-fortran", "unix-fortran") {
            di as text "Note: Python is not available, so RCR is " ///
                "using the deprecated Fortran version." _newline ///
                "      Run {help rcr_config} for details."
        }
    }
    * the "RCR" should be stored in an ADO folder along with RCR program
    * Find the RCR program
    if ("`exe'" == "python"){
        quietly findfile "rcrbounds.py"
        local rcr_py = r(fn)
    }
    else if ("`exe'" == "windows-fortran") {
        quietly findfile "rcr.exe"
        local rcr_exe = r(fn)
    }
    else if ("`exe'" == "unix-fortran") {
        quietly findfile "rcr"
        local rcr_exe = r(fn)
    }
    else {
        * No external program is available (e.g., MacOS without Python)
        di as error "No external program is available to run RCR on " ///
            "this computer." _newline ///
            "Run rcr_config to check your configuration."
        exit 498
    }
    * Input path(s) to libraries required by the Linux RCR executable (this is
    * machine-specific). The user can set the path by hand using the global
    * variable rcr_path, or will be set to some standard Unix library locations
    if "${rcr_path}" == "" {
        local path_to_libs "LD_LIBRARY_PATH=/lib64/:/usr/local/lib64/"
    }
    else {
        local path_to_libs "LD_LIBRARY_PATH=${rcr_path}"
    }
    * Check to see if the output_file already exists
    capture confirm file "`output_file'"
    * Delete it if it does exist
    if (_rc == 0) {
        erase "`output_file'"
    }
    * Check to see if the log_file already exists
    capture confirm file "`log_file'"
    * Delete it if it does exist
    if (_rc == 0) {
        erase "`log_file'"
    }
    * Execute the RCR program.
    if ("`exe'" == "python"){
        * Python's own warning messages are suppressed: warnings are read
        * from the log file below and shown with the results.
        capture quietly python script "`rcr_py'", args("`input_file'" "`output_file'" "`log_file'" "`detail_file'")
        if (_rc != 0) {
            local pyrc = _rc
            di as error "Error in external program RCR (Python)."
            capture confirm file "`log_file'"
            if (_rc == 0) {
                di as error "Complete log file is : " _newline
                type "`log_file'"
            }
            exit `pyrc'
        }
    }
    else if ("`exe'" == "windows-fortran") {
        winexec "`rcr_exe'" "`input_file'" "`output_file'" "`log_file'" "`detail_file'"
    }
    else if ("`exe'" == "unix-fortran") {
        * Quote each path so that paths containing spaces work. The
        * details file is passed only when requested.
        local detail_arg ""
        if "`detail_file'" != "" {
            local detail_arg `""`detail_file'""'
        }
        shell `path_to_libs' "`rcr_exe'" "`input_file'" "`output_file'" "`log_file'" `detail_arg'
    }
    * The following lines of code pauses the Stata program until the RCR
    * program has ended.
    * Check to see if the output_file exists
    capture confirm file "`output_file'"
    * Then repeat the following until it exists
    while _rc != 0 {
        * Wait one second
        sleep 1000
        * Check to see if the file is present
        capture confirm file "`output_file'"
       }
    **** (10) Read the text file output by the RCR program
    * Save the current state of the data, because we will be reading in a new
    * file
    preserve
    * First, we read in the Fortran output file to see if the Fortran program
    * has encountered any error. If Fortran encounters any problem, it will
    * write the word "error" in the output file We will read the output file
    * and if it contains the word "error", the program will stop by displaying
    * an error and printing the log file on the screen for user to detect the
    * error
    tempname outfile
    file open `outfile' using "`log_file'", read
    file read `outfile' line
    while r(eof) == 0 {
        if (strpos(lower("`line'"),"error") > 0) {
            di as error "Error in external program RCR.  Error message is:" _newline
            di as text "`line'" _newline
            di as error "Complete log file is : " _newline _newline
            type "`log_file'"
            error 1
        }
        if (strpos(lower("`line'"),"warning") > 0) {
            * Add the warning (without its prefix) to the list, unless it
            * is already there. Warnings are shown below the results, or
            * before an error message if estimation fails.
            local wmsg = strtrim(ustrregexrf("`line'", "^ *warning *:? *", "", 1))
            local inlist : list posof `"`wmsg'"' in warnlist
            if (`inlist' == 0) {
                local warnlist `"`warnlist' `"`wmsg'"'"'
            }
        }
        file read `outfile' line
    }
    file close `outfile'
    * Read in the data from the file FORTRAN produced
    quietly insheet using "`output_file'", delimiter(" ") double clear
    * Convert it to a matrix which is called "results"
    mkmat _all, matrix(`results')
    * Restore the original data set
    restore
    * A missing estimate means that the model is not identified, or that the
    * identified set for betax is empty. Stata cannot post missing
    * coefficients, so stop with an explanation rather than report zeros.
    if missing(`results'[1,1]) | missing(`results'[4,1]) | missing(`results'[5,1]) {
        foreach w of local warnlist {
            di as error "Warning: `w'"
        }
    }
    if missing(`results'[1,1]) {
        di as error "The RCR model is not identified (see warning above)."
        exit 498
    }
    if missing(`results'[4,1]) | missing(`results'[5,1]) {
        di as error "The identified set for betax is empty: lambda(betax) " ///
            "is never in [" `lamb'[1,1] ", " `lamb'[1,2] "]." _newline ///
            "Try a different lambda() range."
        exit 498
    }
    * When the treatment is uncorrelated with the controls (var(zhat) = 0),
    * lambdaInf is infinite and betaxInf and lambda0 are undefined. Stata
    * cannot post missing coefficients, so these are posted as omitted
    * (coefficient and variance of zero), and a note is displayed below
    * the results.
    * Infinite and undefined estimates have no meaningful standard error,
    * so their gradients are set to zero before applying the delta method.
    forvalues i = 1 / `=rowsof(`results')' {
        if missing(`results'[`i',1]) {
            matrix `results'[`i',1] = 0
            forvalues j = 2 / `=colsof(`results')' {
                matrix `results'[`i',`j'] = 0
            }
        }
        else if (abs(`results'[`i',1]) >= 0.99 * maxdouble() / 10) {
            forvalues j = 2 / `=colsof(`results')' {
                matrix `results'[`i',`j'] = 0
            }
        }
    }
    * Get some data from the earlier estimation
    matrix `V' = e(V)
    * NOBS is the number of observations used for the calculation
    local nobs = e(N)
    * number of clusters
    local Nclust = e(N_clust)
    * this line grabs the number of columns in b matrix which is equivalent to
    *     the number of variables in the moment vector, we need this when we
    * read in the moment vector into FORTRAN
    local ncolsb = colsof(`moments')
    * this line grabs the first column of matrix "results" which are the
    * variables of interest FORTRAN program estimated
    matrix `b' = `results'[1..rowsof(`results'),1]'
    * Adjust estimates for rescaling if appropriate
    if "`rescale'" == "yes" {
        matrix `b' = `b' * diag(`bfac')
        * Infinite estimates stay at the value that stands for infinity
        forvalues i = 1 / 5 {
            if (abs(`results'[`i',1]) >= 0.99 * maxdouble() / 10) {
                matrix `b'[1, `i'] = `results'[`i',1]
            }
        }
    }
    * the rest of the columns of "results" matrix are gradients
    matrix `gradient' = `results'[1..rowsof(`results'), 2..(`ncolsb' + 1)]
    *using delta method to calculate the variance-covariance matrix
    matrix `V' = `vceadj' * `gradient' * `V' * (`gradient'')
    * Adjust covariance matrix for rescaling if appropriate
    if "`rescale'" == "yes" {
        matrix `V' = diag(`bfac') * `V' * diag(`bfac')
    }
    * Put proper row/column names on b and V
    matrix colnames `b' = lambdaInf betaxInf lambda0 betaxL betaxH
    matrix rownames `V' = lambdaInf betaxInf lambda0 betaxL betaxH
    matrix colnames `V' = lambdaInf betaxInf lambda0 betaxL betaxH
    **** (11) Post results to e()
    * Clear out whatever's in there now
    ereturn clear
    * Start by posting the new vector of parameter estimates and its
    * covariance matrix
    ereturn post `b' `V', depname("`depvar'") esample(`touse') obs(`nobs')
    * Retrieve some information to display later
    ereturn local title "RCR model"
    ereturn local estat_cmd "rcr_estat"
    ereturn local predict "rcr_predict"
    ereturn local depvar "`depvar'"
    ereturn local treatvar "`treatvar'"
    ereturn local ctrlvar "`ctrlvar'"
    ereturn scalar lambdaL = `lamb'[1,1]
    ereturn scalar lambdaH = `lamb'[1,2]
    ereturn local citype = proper("`citype'")
    ereturn scalar cilevel = `level'
    ereturn local exe "`exe'"
    ereturn local warnings `"`warnlist'"'
    if (e(citype) == "Conservative") ci_conservative, level(`level')
    else if (e(citype) == "Lower") ci_lower, level(`level')
    else if (e(citype) == "Upper") ci_upper, level(`level')
    else if (e(citype) == "Imbens-Manski") ci_imbensmanski, level(`level')
    else di as error "WARNING: Unsupported citype `citype'"
    ereturn scalar betaxCI_L = r(betaxCI_L)
    ereturn scalar betaxCI_H = r(betaxCI_H)
    if "`weight'" != "" {
        ereturn local wexp "`exp'"
        ereturn local wtype "`weight'"
    }
    * Only if cluster was specified...
    if ("`cluster'" != "") {
        ereturn scalar N_clust = `Nclust'
        ereturn local clustvar "`cluster'"
        ereturn local vcetype "Robust"
    }
    * This should be the very last thing added to e()
    ereturn local cmd "rcr"
    **** (12) Print results
    * refer to the program "di_rcr" below for more information on di_rcr
    di_rcr, level(`level')
    * refer to the program "Footer" below for more information on Footer
    Footer_rcr, level(`level')
    **** (13) Clean up
    * Reset MATSIZE to its original value (not needed for Stata version 16 and up).
    if (c(stata_version) < 16) {
        set matsize `mat_current'
    }
    if "`details'" == "details" {
        * With Stata 16 or higher, the details data are saved in the frame
        * rcr_details and the data in memory are left alone. Older Stata
        * versions do not have frames, so the details data replace the
        * data in memory.
        if (c(stata_version) >= 16) {
            local dframe "rcr_details"
            capture frame drop `dframe'
            frame create `dframe'
            local inframe "frame `dframe':"
        }
        else {
            local inframe ""
        }
        quietly `inframe' insheet using "`detail_file'", clear comma
        `inframe' rename theta betax
        * Adjust beta for rescaling if appropriate
        if "`rescale'" == "yes" {
            quietly `inframe' replace betax = betax * `betafac'
        }
        `inframe' label variable betax "Assumed effect"
        `inframe' label variable lambda "Implied relative correlation, i.e., lambda(betax)"
        `inframe' label data "Detailed data generated by RCR command"
        if (c(stata_version) >= 16) {
            ereturn local details_frame "`dframe'"
            di as text "Details for plotting saved in frame `dframe'; " ///
                "data in memory unchanged."
        }
        else {
            di as text "Note: data in memory replaced by details for " ///
                "plotting (details option)."
        }
        rcrplot
    }
end

**********************************************************************
* Helper functions
***********************************************************************

*----------------------------------------------------------------------
* MAT2TXT
*
* Description:    mat2txt outputs a Stata matrix to a text file for use
*                in other programs such as word processors or spreadsheets.
*
* Source: Michael Blasnik (mblasnik@verizon.net) (M. Blasnik and Associates)
*         Ben Jann (ben.jann@soz.gess.ethz.ch) (ETH Zurich)
*         with modifications.
*-----------------------------------------------------------------------
program define mat2txt
    version 8.2
    syntax , Matrix(name) SAVing(str) [ REPlace APPend Title(str) Format(str) NOTe(str) ]
    local format "%10.0g"
    local format "%16.0g"
    local formatn: word count `format'
    local saving "`saving'"
    tempname myfile
    file open `myfile' using "`saving'", write text `append' `replace'
    local nrows = rowsof(`matrix')
    local ncols = colsof(`matrix')
    forvalues thisrow = 1 / `nrows' {
        local rowname: word `thisrow' of `rownames'
        file write `myfile' /* `"`rowname'"' _tab */
        forvalues thiscolumn = 1 / `ncols' {
            if `thiscolumn' <= `formatn' local fmt: word `thiscolumn' of `format'
            file write `myfile' `fmt' (`matrix'[`thisrow',`thiscolumn']) _tab
        }
        file write `myfile' _n
    }
    file close `myfile'
end

* this program displays the results on the screen
program di_rcr
    syntax [,Level(cilevel)]
    di _n as text `"`e(title)'"' _col(55) `"Number of obs ="' as result %9.0g e(N)
    di as text _col(46) `"Lower bound on lambda  ="'  as result %9.0g e(lambdaL)
    di as text _col(46) `"Upper bound on lambda  ="'  as result %9.0g e(lambdaH)
    di _newline
    ereturn display, plus level(`level')
end

* The following program will calculate the confidence interval for betax and
* displays it at the bottom panel of the estimation table along with the CI
* type
program Footer_rcr
    syntax [, Level(cilevel)]
    if (e(citype) == "Conservative") ci_conservative, level(`level')
    if (e(citype) == "Lower") ci_lower, level(`level')
    if (e(citype) == "Upper") ci_upper, level(`level')
    if (e(citype) == "Imbens-Manski") ci_imbensmanski, level(`level')
    local betaxCI_L = r(betaxCI_L)
    local betaxCI_H = r(betaxCI_H)
    * this creates the line that displays the CI for betax in the footer
    di as text %12s `"betax"' " {c |}" _skip(3) as text _skip "(" e(citype) _skip "confidence interval)" ///
        as result %9.0g _col(58) `betaxCI_L' _col(70) %9.0g `betaxCI_H'
    di as text in smcl "{hline 13}{c BT}{hline 64}"
    * this will display the name of treatment variable
    di as text `"Treatment Variable:"' as result _skip(3) e(treatvar)
    local maxlen 57
    local vlist = e(ctrlvar)
    local vlist = ltrim("`vlist'")
    local header "as text `"Control Variables:"'"
    foreach vname in `vlist' {
        if (length("`current_line' `vname'") > `maxlen') {
            di `header' _col(22) as result "`current_line'"
            local current_line " `vname'"
            local header ""
        }
        else {
            local current_line "`current_line' `vname'"
        }
    }
    di `header' _col(22) as result "`current_line'"
    * Notes on infinite and undefined estimates, and on the Fortran version
    local big = 0.99 * maxdouble() / 10
    if (_b[lambdaInf] >= `big') {
        di as text "Note: The treatment is uncorrelated with the controls, " ///
            "so lambdaInf is infinite" _newline ///
            "      and betaxInf and lambda0 are undefined (shown as omitted)."
    }
    local infnote ""
    local ninf = 0
    foreach p in betaxL betaxH {
        local sign ""
        if (_b[`p'] <= -`big') local sign "-"
        if (_b[`p'] >= `big') local sign "+"
        if ("`sign'" != "") {
            if (`ninf' > 0) local infnote "`infnote' and"
            local infnote "`infnote' `p' = `sign'infinity"
            local ninf = `ninf' + 1
        }
    }
    if (`ninf' == 1) {
        di as text "Note:`infnote'," _newline ///
            "      shown as +/-" %9.1e `big' / 0.99 " with a standard error of zero."
    }
    else if (`ninf' == 2) {
        di as text "Note:`infnote'," _newline ///
            "      shown as +/-" %9.1e `big' / 0.99 " with standard errors of zero."
    }
    if (strpos("`e(exe)'", "fortran") > 0) {
        di as text "Note: Calculated with the deprecated Fortran version of RCR."
    }
    * Warnings issued during estimation
    * (the var(zhat) = 0 warning is skipped, since the note above covers it)
    local warnlist `"`e(warnings)'"'
    foreach w of local warnlist {
        if (strpos(`"`w'"', "var(zhat) = 0") == 0) | (_b[lambdaInf] < `big') {
            di as text "Warning: `w'"
        }
    }
end

program define ci_conservative, rclass
    syntax , Level(cilevel)
    * Lower bound of betax's CI
    if _se[betaxL] > 0 {
        return scalar betaxCI_L = _b[betaxL] - (invnorm(1 - ((100 - `level') / 200.0)) * _se[betaxL])
    }
    else {
        return scalar betaxCI_L = - maxdouble() / 10
    }
    * Upper bound of betax's CI
    if _se[betaxH] > 0 {
        return scalar betaxCI_H = _b[betaxH] + (invnorm(1 - ((100 - `level') / 200.0)) * _se[betaxH])
    }
    else {
        return scalar betaxCI_H = maxdouble() / 10
    }
end

program define ci_imbensmanski, rclass
    syntax , Level(cilevel)
    * The Imbens-Manski critical value lies somewhere between CV_MIN (the
    * critical value for a one-tailed test) and CV_MAX (the critical value
    * for a two-tailed test).  For example, if level=95, then CV_MIN = 1.64,
    * CV_MAX= 1.96
    tempname cv_min cv_max delta cv
    scalar `cv_min' = invnorm(1 - ((100 - `level') / 100.0))
    scalar `cv_max' = invnorm(1 - ((100 - `level') / 200.0))
    * DELTA is the estimated size of the identified set, divided by its
    * standard error
    scalar `delta' = ((_b[betaxH]) - (_b[betaxL])) / max(_se[betaxL], _se[betaxH])
    * If either betax_H or betax_L is infinite, we essentially have a one
    * tailed CI: the critical value will be equal to CV_MIN
    scalar `cv' = `cv_min'
    if ( !missing(`delta')) {
    * Otherwise, we need to calculate the critical value based on
    * Imbens-Manski (2004)
        while ((`cv_max' - `cv_min') > epsfloat()) {
            scalar `cv' = 0.5 * (`cv_min' + `cv_max')
            * The NORM function was renamed in later Stata versions
            version 8: if ((norm (`cv' + `delta' )  - norm( - `cv')) - (`level' / 100) < 0) scalar `cv_min' = `cv'
            else scalar `cv_max' = `cv'
        }
    }
    * Lower bound of betax's CI
    if _se[betaxL] > 0 {
        return scalar betaxCI_L = _b[betaxL] - ((`cv') * _se[betaxL])
    }
    else {
        return scalar betaxCI_L = - maxdouble() / 10
    }
    * Upper bound of betax's CI
    if _se[betaxH] > 0 {
        return scalar betaxCI_H = _b[betaxH] + ((`cv') * _se[betaxH])
    }
    else {
        return scalar betaxCI_H = maxdouble() / 10
    }
end

program define ci_lower, rclass
    syntax , Level(cilevel)
    return scalar betaxCI_L = - maxdouble() / 10
    * Upper bound of betax's CI
    if _se[betaxH] > 0 {
        return scalar betaxCI_H = _b[betaxH] + (invnorm(1 - ((100 - `level') / 100.0)) * _se[betaxH])
    }
    else {
        return scalar betaxCI_H = maxdouble() / 10
    }
end

program define ci_upper, rclass
    syntax , Level(cilevel)
    * Lower bound of betax's CI
    if _se[betaxL] > 0 {
        return scalar betaxCI_L = _b[betaxL] - (invnorm(1 - ((100 - `level') / 100.0)) * _se[betaxL])
    }
    else {
        return scalar betaxCI_L = - maxdouble() / 10
    }
    return scalar betaxCI_H = maxdouble() / 10
end
