# rcrbounds

The **rcrbounds** R package estimates bounds on a linear causal effect
under a relative correlation restriction (RCR), using the method of
Krauth (2016), "Bounding a linear causal effect using relative correlation
restrictions", *Journal of Econometric Methods* 5(1): 117-141,
[doi:10.1515/jem-2013-0013](https://doi.org/10.1515/jem-2013-0013).

The calculations are done by the rcrbounds Python package, which the R
package calls through [reticulate](https://rstudio.github.io/reticulate/).
The same method is also available for Stata and Python; see the
[rcr repository](https://github.com/bvkrauth/rcr).

## Installation

Install the released version from CRAN:

```r
install.packages("rcrbounds")
```

or the development version from GitHub:

```r
remotes::install_github("bvkrauth/rcr/r/rcrbounds")
```

The package needs Python (3.11 or later). The first time you use it,
reticulate sets up a Python environment with the rcrbounds Python package,
which may take a minute. If you prefer to manage your own Python
environment, install the package into it with
`reticulate::py_install("rcrbounds")`.

## Usage

The model is specified as `outcome ~ treatment | controls`:

```r
library(rcrbounds)
result <- rcr(weight ~ Time | Diet, ChickWeight)
summary(result)
confint(result)
effect_test(result, h0 = 8)
plot(result)
```

By default, the relative correlation parameter lambda is assumed to lie in
`[0, 1]`; use `rc_range` to change this. See `?rcr` for all options.

## Support

Please report bugs or request features as
[GitHub issues](https://github.com/bvkrauth/rcr/issues).
