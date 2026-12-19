# rcr/stata/testing: Files for testing Stata RCR package

This folder contains files that can be used to test the
Stata RCR package.  

Tests for the Python module are located in 
[../../python/testing](../../python/testing).

## Tests available

### Testing the full Stata package 

`test.do` is a Stata do-file that thoroughly tests
the entire Stata package.  To execute the tests, open
that file in Stata and then execute the Stata command:
```stata
do test
```
The do-file will run through various test cases, and will issue an
error if any of these cases produce an unexpected result.

### Bugs/issues

The following Stata do-files reproduce past bugs/issues and check their fixes:

 - `test_bug012.do`: Standard error results are not invariant to
   adding constants to data. Fixed (issue #11) by always centering the
   data; this do-file now checks the fix.
 - `test_bug013.do`: Standard error results are inaccurate when 
    lambda_L = -infty, or with one control and large finite lambda_L.
    Fixed in the Python version (issues #10 and #86); this
    do-file now checks the fix.
 - `test_bug014.do`: rcrplot doesn't work with xrange outside of 
   (-50,50). Fixed in the Python version (issue #13); this do-file
   now checks the fix, but the bug remains in the deprecated
   Fortran version.
 - `test_bug015.do`: When the identified set for betax is empty, rcr
   reports bounds of zero with no warning. Fixed in the Python version
   (rcr now warns and stops with error 498); this do-file checks the fix,
   but the bug remains in the deprecated Fortran version.
 - `test_bug016.do`: When the treatment is uncorrelated with the
   controls, rcr failed with error 504 and posted no results. Fixed:
   the undefined estimates (betaxInf and lambda0) are now posted as
   omitted, with a note below the results.



