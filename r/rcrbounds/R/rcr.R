# Reference to the rcrbounds Python module (initialized in .onLoad)
rcrpy <- NULL

# Supported versions of the rcrbounds Python package: at least
# rcrpy_version_min (the oldest release this version of the R package is
# tested against, in CI) and below rcrpy_version_max (the next major
# release, which may change the API). Raise rcrpy_version_min to the
# latest Python release before each R release.
rcrpy_version_min <- "3.0.1"
rcrpy_version_max <- "4.0"

# Whether the installed Python package has been checked (see
# check_rcrpy_version)
rcrpy_state <- new.env(parent = emptyenv())
rcrpy_state$checked <- FALSE

.onLoad <- function(libname, pkgname) {
  # Declare the Python requirement; unless the user has chosen a Python
  # environment, reticulate provides one with rcrbounds installed
  reticulate::py_require(paste0(
    "rcrbounds>=", rcrpy_version_min,
    ",<", rcrpy_version_max
  ))
  # Delay loading so that Python starts only when it is first needed,
  # and the user can still choose a Python environment before that
  rcrpy <<- reticulate::import("rcrbounds", delay_load = TRUE)
}


# py_require() enforces the supported versions only when reticulate sets
# up the Python environment itself. Check the version once per session,
# so that users with their own Python environment get a clear message.
check_rcrpy_version <- function() {
  if (rcrpy_state$checked) {
    return(invisible(TRUE))
  }
  # Older releases of the Python package have no __version__ attribute,
  # so ask the package metadata instead
  version <- reticulate::import("importlib.metadata")$version("rcrbounds")
  version <- package_version(version)
  if (version < rcrpy_version_min || version >= rcrpy_version_max) {
    stop(paste0(
      "rcrbounds needs version >=", rcrpy_version_min, ",<",
      rcrpy_version_max, " of the rcrbounds Python package, but version ",
      version, " is installed in the Python environment in use (",
      reticulate::py_exe(), "). Install a supported version with ",
      "reticulate::py_install(\"rcrbounds>=", rcrpy_version_min, ",<",
      rcrpy_version_max, "\")."
    ))
  }
  rcrpy_state$checked <- TRUE
  invisible(TRUE)
}

# Evaluates expr, which calls Python, and re-issues any warnings that
# Python raises as R warnings. Without this, Python prints its warnings
# to the console itself, so R code (and testthat) cannot see or handle them.
with_py_warnings <- function(expr) {
  py_warnings <- reticulate::import("warnings", convert = FALSE)
  recorder <- py_warnings$catch_warnings(record = TRUE)
  caught <- recorder$`__enter__`()
  # Record every warning, not just the first from each location
  py_warnings$simplefilter("always")
  result <- tryCatch(
    expr,
    finally = recorder$`__exit__`(NULL, NULL, NULL)
  )
  for (w in reticulate::iterate(caught, simplify = FALSE)) {
    warning(
      paste0(
        "Python ",
        reticulate::py_to_r(w$category$`__name__`), ": ",
        reticulate::py_str(w$message)
      ),
      call. = FALSE
    )
  }
  result
}

#' Install rcrbounds Python package (deprecated)
#'
#' `install_rcrpy()` is deprecated and will be removed in a future version.
#' The rcrbounds R package now asks reticulate to provide a Python
#' environment with the rcrbounds Python package (see
#' [reticulate::py_require()]), and reticulate does so automatically the
#' first time it is needed, so most users do not need to install anything.
#'
#' If you manage your own Python environment, for example one selected with
#' the `RETICULATE_PYTHON` environment variable or with
#' [reticulate::use_virtualenv()], install the rcrbounds Python package into
#' it with `reticulate::py_install("rcrbounds")`, which is what
#' `install_rcrpy()` does.
#'
#' @inheritParams reticulate::py_install
#' @param ... Additional arguments to be passed on to
#'            [reticulate::py_install()], such as `envname`.
#' @returns `install_rcrpy()` returns whatever is returned by the
#'           call to [reticulate::py_install()], usually `NULL`.
#' @seealso [reticulate::py_install()], which replaces this function.
#' @keywords internal
#' @export
install_rcrpy <- function(pip = TRUE,
                          ...) {
  .Deprecated(
    msg = paste(
      "install_rcrpy() is deprecated and will be removed in a future version.",
      "rcrbounds now sets up its Python requirements automatically. To install",
      "rcrbounds into a Python environment you manage yourself, use",
      "reticulate::py_install(\"rcrbounds\")."
    ),
    package = "rcrbounds"
  )
  reticulate::py_install("rcrbounds",
    pip = pip,
    ...
  )
}

#' Estimate an RCR model
#'
#' `rcr()` estimates the linear causal effect of a scalar explanatory
#' variable on a scalar outcome, under a relative correlation restriction
#' of the form described in Krauth (2016).
#'
#' Most of the calculations are done by the rcrbounds Python package, which
#' is called by `rcr()`. The first time you use `rcr()`, reticulate may take
#' a moment to set up a Python environment with that package. If you prefer
#' to manage your own Python environment, install the package into it with
#' `reticulate::py_install("rcrbounds")`.
#'
#' The `formula` argument should be in the form
#' `outcome ~ treatment | c1 + c2 + c3`,
#' where `outcome` is the outcome variable, `treatment` is
#' the treatment variable, and `c1`, `c2`, etc. are the control
#' variables.
#'
#' The standard errors are robust to heteroskedasticity: they are calculated by
#' the delta method from the estimated covariance matrix of the sample moments,
#' which makes no homoskedasticity assumption. With `cluster`,
#' they are also robust to correlation within clusters.
#'
#' @param formula An object of class "`formula`" (or one that
#'        can be coerced to that class): a symbolic description
#'        of the model to be fitted. The details of model specification
#'        are given under 'Details'.
#' @param data An optional `data frame`, `list` or environment (or object
#'        coercible by `as.data.frame` to a data frame) containing the
#'        variables in the model. If not found in data, the variables
#'        are taken from `environment(formula)`, typically the environment
#'        from which `rcr` is called.
#' @param rc_range An optional numeric vector of length two indicating
#'        the assumed range for the relative correlation parameter
#'        lambda. `-Inf` is allowed for the lower bound, and `Inf` is
#'        allowed for the upper bound.
#' @param subset An optional vector specifying a subset of observations
#'        to be used in the fitting process.
#' @param weights An optional vector of weights to be used in the fitting
#'        process. Standard errors treat them as sampling weights.
#' @param cluster An optional vector defining groups for cluster-robust
#'        covariance matrix estimation. Like `weights`, it is looked up
#'        first in `data`, and is subject to `subset` and `na.action`.
#'        Without `cluster`, the standard errors are still robust to
#'        heteroskedasticity (see 'Details').
#' @param na.action An optional function which indicates what should happen when
#'        the data contain `NA`s. The default is set by the `na.action` setting
#'        of options, and is `na.fail` if that is unset. The ‘factory-fresh’
#'        default is `na.omit`. Another possible value is `NULL`, no action.
#'        Value `na.exclude` can be useful.
#' @param model An optional logical. If `TRUE` (the default), the model
#'        frame used in the fit is returned as the `model` component.
#' @param pyobj An optional logical. If `TRUE`, the Python results object
#'        (an `RCRResults` object from the rcrbounds Python package) is
#'        returned as the `pyobj` component, for direct access to the Python
#'        package's methods. The default is `FALSE`, since none of the
#'        methods for `rcr` objects need it, and it does not survive
#'        [saveRDS()] and [readRDS()].
#' @param vceadj An optional adjustment factor to perform degrees-of-freedom
#'        adjustments for the estimated covariance matrix.  That is,
#'        the estimated covariance matrix will be multiplied by the value of
#'        `vceadj`.
#' @returns `rcr()` returns an object of class "`rcr`", which is
#' a list containing the following components:
#' \describe{
#'   \item{`coefficients`}{a named vector of coefficients}
#'   \item{`cov.unscaled`}{the estimated covariance matrix for `coefficients`}
#'   \item{`na.action`}{(where relevant) information returned by model.frame on
#'     the special handling of NAs.}
#'   \item{`xlevels`}{(where relevant) a record of the levels of the factors
#'     used in fitting.}
#'   \item{`call`}{the matched call.}
#'   \item{`terms`}{the terms object used.}
#'   \item{`model`}{if requested (the default), the model frame used.}
#'   \item{`weights`}{(where relevant) the specified weights.}
#'   \item{`cluster`}{(where relevant) the specified cluster identifier.}
#'   \item{`nobs`}{the number of observations used (with positive weight,
#'     if there are weights).}
#'   \item{`ngroups`}{(where relevant) the number of clusters.}
#'   \item{`rc_range`}{the assumed range for the relative correlation
#'     parameter.}
#'   \item{`moments`}{the moment vector: the (weighted) averages of the
#'     cross products of the variables, which are all that the estimates
#'     use from the data. [rc_curve()] and [plot.rcr()] use it.}
#'   \item{`pyobj`}{if requested with `pyobj = TRUE`, the Python object
#'          returned by [rcr_fit()].}
#' }
#' @seealso [rcr_fit()] the lower-level model fitting command,
#'          [coefficients()] to retrieve coefficient estimates,
#'          [nobs.rcr()] to retrieve the number of observations,
#'          [vcov.rcr()] to retrieve the covariance matrix,
#'          [summary.rcr()] to produce a table summarizing results,
#'          [confint.rcr()] to produce confidence intervals,
#'          [effect_test()] to test null hypotheses, and
#'          [plot.rcr()] to plot the results.
#' @references Krauth, B. V. (2016). "Bounding a linear causal effect using
#'             relative correlation restrictions"
#'             *Journal of Econometric Methods* 5(1): 117-141.
#'             \doi{10.1515/jem-2013-0013}
#' @examplesIf reticulate::py_module_available("rcrbounds")
#' # A simple example with default options
#' rcr(weight ~ Time | Diet, ChickWeight)
#' # Use rc_range to change the range of values for the
#' # relative correlation (lambda) parameter
#' rcr(weight ~ Time | Diet, ChickWeight, rc_range = c(0, 2))
#' @export
rcr <- function(formula,
                data,
                rc_range = c(0, 1),
                subset,
                weights,
                cluster = NULL,
                na.action,
                model = TRUE,
                pyobj = FALSE,
                vceadj = 1.0) {
  contrasts <- NULL
  cl <- match.call()
  if (missing(data)) {
    data <- environment(formula)
  }
  mf <- match.call(expand.dots = FALSE)
  # offset and contrasts are not arguments to the function but are kept
  # here to keep the code just like the code for lm.
  m <- match(c(
    "formula", "data", "subset", "weights", "na.action",
    "offset", "cluster"
  ), names(mf), 0L)
  mf <- mf[c(1L, m)]
  mf$drop.unused.levels <- TRUE
  formula <- Formula::as.Formula(formula)
  mf$formula <- formula
  mf[[1L]] <- as.name("model.frame")
  mf <- eval(mf, parent.frame())
  y <- stats::model.response(mf, "numeric")
  mt <- stats::terms(formula, data = data)
  mt_x <- stats::terms(stats::update(formula, ~ . - 1), data = data, rhs = 1)
  x <- stats::model.matrix(mt_x, mf, contrasts)
  mt_z <- stats::delete.response(stats::terms(formula, data = data, rhs = 2))
  exog <- stats::model.matrix(mt_z, mf, contrasts)
  endog <- cbind(y, x)
  # NCOL(NULL) is 1, so check for a missing outcome separately
  if (is.null(y) || NCOL(y) != 1) {
    stop("Invalid RCR formula: need exactly one outcome variable")
  }
  if (NCOL(x) != 1){
    stop("Invalid RCR formula: need exactly one treatment variable")
  }
  if (NCOL(exog) < 2){
    stop("Invalid RCR formula: need at least one control variable")
  }
  weights <- stats::model.weights(mf)
  # Take cluster from the model frame, so that it is looked up in data
  # and has the same subset and missing-value handling as the other variables
  cluster <- mf[["(cluster)"]]
  if (is.null(cluster)) {
    cov_type <- "robust"
  } else {
    cov_type <- "cluster"
  }
  pyobj_default <- missing(pyobj)
  result <- list()
  if ((!is.numeric(rc_range)) | (length(rc_range) != 2)) {
    stop("Invalid rc_range")
  }
  python_result <- rcr_fit(endog, exog,
    vceadj = vceadj,
    rc_range = rc_range,
    weights = weights,
    cov_type = cov_type,
    groupvar = cluster
  )
  result$coefficients <- python_result$params
  names(result$coefficients) <- python_result$param_names
  result$cov.unscaled <- python_result$cov_params
  rownames(result$cov.unscaled) <- python_result$param_names
  colnames(result$cov.unscaled) <- python_result$param_names
  result$na.action <- attr(mf, "na.action")
  result$xlevels <- stats::.getXlevels(mt, mf)
  result$call <- cl
  result$terms <- mt
  if (model) {
    result$model <- mf
  }
  # Python releases before rc_curve() have no public moment_vector(), and
  # plot() needs the Python object instead, so keep it unless asked not to
  # (TODO: remove this when rcrpy_version_min is raised past 3.0.1)
  if (reticulate::py_has_attr(rcrpy, "rc_curve")) {
    result$moments <- as.numeric(python_result$model$moment_vector())
  } else if (pyobj_default) {
    pyobj <- TRUE
  }
  if (pyobj) {
    result$pyobj <- python_result
  }
  result$weights <- weights
  result$cluster <- cluster
  # Observations with zero weight do not count, as in the Python package
  used <- if (is.null(weights)) rep(TRUE, NROW(y)) else weights > 0
  result$nobs <- sum(used)
  if (!is.null(cluster)) {
    result$ngroups <- length(unique(cluster[used]))
  }
  result$rc_range <- as.numeric(rc_range)
  class(result) <- c("rcr")
  result
}

#' Fitting function for RCR model
#'
#' `rcr_fit()` is a bare-bones wrapper function to call the Python
#' code to estimate the RCR model. It is not intended for
#' most users; you should use [rcr()] unless you wish to interact
#' more directly with the Python code.
#'
#' The object returned by `rcr_fit()` is a pointer to a Python object of
#' class "`rcrbounds.RCRResults`" and not a normal R object. All attributes
#' *and methods* of the Python object are available within R. See the
#' documentation for the Python `rcrbounds` module for details on these
#' attributes and methods.
#'
#' Warnings raised by the Python code are re-issued as R warnings, so they
#' can be handled with [suppressWarnings()] or [tryCatch()].
#'
#' Note that the Python object ceases to exist when the R session ends,
#' and cannot be saved in `.RData` or any other file. The pointer
#' to the Python object then becomes a null pointer.
#'
#' @inheritParams rcr
#' @param endog A matrix or `data.frame` representing the
#'              endogenous (outcome and treatment) variables
#'              in the model
#' @param exog A matrix or `data.frame` representing
#'              the exogenous (control) variables in the model.
#'              Its first column must be an intercept.
#' @param groupvar An optional cluster ID variable for
#'                 cluster-robust covariance matrix estimates,
#'                 or NULL
#' @param cov_type The type of covariance matrix to
#'                 estimate, either "`robust`" (the default, robust to
#'                 heteroskedasticity) or "`cluster`" (also robust to
#'                 correlation within the groups given by `groupvar`).
#'                 "`nonrobust`" is a deprecated name for "`robust`"
#' @param citype The confidence interval type, either
#'               "`conservative`" (the default), "`upper`",
#'               "`lower`", or "`Imbens-Manski`"
#' @param cilevel The desired confidence level,
#'                on a 0-100 scale.
#' @returns `rcr_fit()` returns a pointer to the Python object of class
#'          "`rcrbounds.RCRResults`" as returned by the Python call.
#' @seealso [rcr()] the high-level version of this function which
#'          should be used by most users.
#' @export
rcr_fit <- function(endog,
                    exog,
                    rc_range = c(0.0, 1.0),
                    weights = NULL,
                    groupvar = NULL,
                    cov_type = "robust",
                    vceadj = 1.0,
                    citype = "conservative",
                    cilevel = 95) {
  check_rcrpy_version()
  # Releases of the Python package before COV_TYPES was added call the
  # same standard errors "nonrobust"
  # TODO: remove when rcrpy_version_min is raised past 3.0.1
  if (identical(cov_type, "robust") &&
    !reticulate::py_has_attr(rcrpy, "COV_TYPES")) {
    cov_type <- "nonrobust"
  }
  if (!is.null(weights)) {
    weights <- reticulate::np_array(weights)
  }
  with_py_warnings(
    rcrpy$RCR(
      endog,
      exog,
      rc_range,
      cov_type,
      vceadj,
      citype,
      cilevel,
      weights,
      groupvar
    )$fit()
  )
}

#' Print method for RCR results
#'
#' `print.rcr()` prints the main results of estimating an RCR model.
#'
#' @param x An object of class "`rcr`", usually the result of a call
#'        to `rcr`
#' @param ... Additional arguments to be passed on to `print()`,
#'            for example `digits=`.
#' @returns `print.rcr()` returns its input object `x` invisibly.
#' @seealso [rcr()] to estimate the model
#' @export
print.rcr <- function(x, ...) {
  cat("\nCall:\n")
  print(x$call)
  cat("\nCoefficients:\n")
  print(
    stats::coefficients(x, ...),
    ...
  )
  cat("\n")
  invisible(x)
}

#' Number of observations in an RCR model
#'
#' `nobs.rcr()` returns the number of observations used to estimate an
#' RCR model. If the model has weights, observations with zero weight are
#' not counted.
#'
#' @param object An object of class "`rcr`", usually the result of a call
#'        to [rcr()].
#' @param ... Additional arguments (not used).
#' @returns `nobs.rcr()` returns the number of observations, an integer.
#' @seealso [rcr()] to estimate the model
#' @examplesIf reticulate::py_module_available("rcrbounds")
#' result <- rcr(weight ~ Time | Diet, ChickWeight)
#' nobs(result)
#' @importFrom stats nobs
#' @export
nobs.rcr <- function(object, ...) {
  object$nobs
}

#' Calculate covariance matrix for RCR coefficients
#'
#' `vcov()` returns the variance-covariance matrix of the main parameters
#'  of an rcr model object.
#'
#' @param object An object of class "`rcr`", usually the result of a call
#'        to [rcr()].
#' @param ... Additional arguments (not used).
#' @returns `vcov()` returns the variance-covariance matrix of the main
#'           point-identified parameters of the rcr model object.
#' @seealso [rcr()] to estimate the model, [coef()] to retrieve coefficient
#'          estimates
#' @examplesIf reticulate::py_module_available("rcrbounds")
#' # Estimate the model
#' result <- rcr(weight ~ Time | Diet, ChickWeight)
#' # Use coef() to recover the coefficients
#' coef(result)
#' # Use vcov() to recover the covariance matrix
#' vcov(result)
#' @export
vcov.rcr <- function(object, ...) {
  object$cov.unscaled
}

#' Confidence intervals for RCR results
#'
#' `confint.rcr()` computes confidence intervals for one or more parameters
#' in an RCR model.
#'
#' @param object An object of class "`rcr`", usually the result of a call
#'        to [rcr()].
#' @param parm An optional specification of which parameters are to be given
#'        confidence intervals, either a vector of numbers or a vector
#'        of names. Available parameters include "`rcInf`", "`effectInf`",
#'        "`rc0`", "`effectL`", "`effectH`", and "`effect`".
#'        If missing, all parameters are considered.
#' @param level The confidence level required, on a scale
#'        of 0 to 1. Default is 0.95.
#' @param citype The confidence interval type: "`conservative`" (the default)
#'        "`upper`", "`lower`" or "`Imbens-Manski`". The "`conservative`"
#'        option produces a two-tailed confidence interval for "`effect`"
#'        that covers the *entire* identified set with the specified
#'        asymptotic probability, while the "`Imbens-Manski`" option produces
#'        a two-tailed confidence interval for "`effect`" that covers
#'        *each value* in the identified set with the specified asymptotic
#'        probability. Both options produce a conventional two-tailed
#'        confidence interval for all other parameters. The "`upper`" and
#'        "`lower`" options produce one-tailed confidence intervals for all
#'        parameters.
#' @param ... Additional arguments (not used).
#' @returns `confint.rcr()` returns a matrix with rows corresponding to
#'          the elements of `parm` and columns giving upper and lower
#'          confidence limits for each parameter
#' @seealso [rcr()] to estimate the model, [effect_test()] to perform
#'          hypothesis tests on the causal effect.
#' @examplesIf reticulate::py_module_available("rcrbounds")
#' # Estimate the model
#' result <- rcr(weight ~ Time | Diet, ChickWeight)
#' # Use confint() to produce the confidence intervals
#' confint(result)
#' @export
confint.rcr <- function(object,
                        parm,
                        level = 0.95,
                        citype = "conservative",
                        ...) {
  check_ci_args(level, citype)
  cf <- object$coefficients
  ses <- sqrt(diag(object$cov.unscaled))
  pnames <- names(ses)
  if (missing(parm)) {
    parm <- c(pnames, "effect")
  }
  a <- NULL
  if (citype == "conservative" || citype == "Imbens-Manski") {
    a <- (1 - level) / 2
    a <- c(a, 1 - a)
  } else {
    if (citype == "lower") {
      a <- c(0, level)
    }
    if (citype == "upper") {
      a <- c(1 - level, 1)
    }
  }
  if (is.null(a)) {
    msg <- paste("invalid citype", citype)
    stop(msg)
  }
  fac <- stats::qnorm(a)
  pct <- paste(format(100 * a, trim = TRUE, scientific = FALSE, digits = 3), "%")
  ci <- array(NA_real_,
    dim = c(length(parm), 2L),
    dimnames = list(parm, pct)
  )
  ci[] <- cbind(cf[parm], cf[parm]) + ses[parm] %o% fac
  effects <- (parm == "effect")
  if (any(effects)) {
    ci[effects, ] <- matrix(effect_ci(object,
      level = level,
      citype = citype
    ),
    nrow = sum(effects),
    ncol = 2,
    byrow = TRUE
    )
  }
  ci
}

#' Summary method for RCR results
#'
#' `summary.rcr()` produces a tabular summary of rcr model
#' results estimated by the [rcr()] function.
#'
#' @inheritParams confint.rcr
#' @param x An object of class "`summary.rcr`", usually the result
#'        of a call to `summary.rcr`.
#' @param ... Additional arguments (e.g., `digits`) to be
#'        passed to `print()`
#' @returns `summary.rcr()` returns an object of class "`summary.rcr`", which
#' is a list containing the following components:
#' \describe{
#'   \item{`call`}{the matched call.}
#'   \item{`terms`}{the terms object used.}
#'   \item{`coefficients`}{a matrix of coefficient estimates, standard errors,
#'         z-statistics and p-values}
#'   \item{`cov.unscaled`}{the estimated covariance matrix for `coefficients`}
#'   \item{`effect_ci`}{the confidence interval for the causal effect}
#'   \item{`citype`}{the confidence interval type used for `effect_ci`}
#'   \item{`level`}{the confidence level used for `effect_ci`}
#'   \item{`nobs`}{the number of observations used}
#'   \item{`ngroups`}{(where relevant) the number of clusters}
#'   \item{`rc_range`}{the assumed range for the relative correlation
#'     parameter}
#'   \item{`weighted`}{`TRUE` if the model was estimated with weights}
#' }
#' `print.summary.rcr()` returns its own `x` argument invisibly.
#' @seealso [rcr()] to estimate the model,
#'          [confint.rcr()] to construct confidence intervals for other
#'          parameters,
#'          [effect_test()] to test null hypotheses on the causal effect
#' @examplesIf reticulate::py_module_available("rcrbounds")
#' # Estimate the model
#' result <- rcr(weight ~ Time | Diet, ChickWeight)
#' # Use summary() to produce the summary
#' summary(result)
#' @export
summary.rcr <- function(object,
                        level = 0.95,
                        citype = "conservative",
                        ...) {
  cf <- stats::coef(object)
  ses <- sqrt(diag(stats::vcov(object)))
  tvalue <- cf / ses
  pvalue <- 2 * stats::pnorm(-abs(tvalue))
  result <- list()
  result$call <- object$call
  result$terms <- object$terms
  result$coefficients <- cbind(cf, ses, tvalue, pvalue)
  colnames(result$coefficients) <- c(
    "Estimate",
    "Std. Error",
    "z value",
    "Pr(>|z|)"
  )
  result$cov.unscaled <- object$cov.unscaled
  result$effect_ci <- confint.rcr(object,
    "effect",
    citype = citype,
    level = level
  )
  result$citype <- citype
  result$level <- level
  result$nobs <- object$nobs
  result$ngroups <- object$ngroups
  result$rc_range <- object$rc_range
  result$weighted <- !is.null(object$weights)
  class(result) <- "summary.rcr"
  result
}

#' @rdname summary.rcr
#' @export
print.summary.rcr <- function(x, ...) {
  cat("\nCall:\n")
  print(x$call)
  cat("\nCoefficients:\n")
  print(stats::coefficients(x), ...)
  cat("---\n")
  cat(
    x$citype,
    "confidence interval:\n"
  )
  print(x$effect_ci, ...)
  # Results saved by earlier versions of the package lack these components
  if (!is.null(x$nobs)) {
    cat("\nNumber of observations:", x$nobs)
    if (isTRUE(x$weighted)) {
      cat(" (weighted)")
    }
    cat("\n")
  }
  if (!is.null(x$rc_range)) {
    cat(
      "Assumed range of rc (lambda): [",
      format(x$rc_range[1]), ", ", format(x$rc_range[2]), "]\n",
      sep = ""
    )
  }
  if (!is.null(x$ngroups)) {
    cat("Cluster-robust standard errors,", x$ngroups, "clusters\n")
  }
  invisible(x)
}

check_ci_args <- function(level, citype) {
  if (!is.numeric(level) || length(level) != 1 || !is.finite(level) ||
    level <= 0 || level >= 1) {
    stop("level must be a single number between 0 and 1, e.g. 0.95")
  }
  citypes <- c("conservative", "upper", "lower", "Imbens-Manski")
  if (!is.character(citype) || length(citype) != 1 ||
    !(citype %in% citypes)) {
    stop(paste(
      "invalid citype", citype[1], "- must be one of",
      paste0("\"", citypes, "\"", collapse = ", ")
    ))
  }
  invisible(NULL)
}

# Python results object (RCRResults) for the estimates in an rcr object.
# The confidence intervals and tests need only the coefficients and their
# covariance matrix, so this works whether or not the rcr object has a
# usable Python object (for example, after saveRDS() and readRDS()), and
# keeps a single implementation of the calculations, in Python (#111).
py_results <- function(object) {
  check_rcrpy_version()
  rcrpy$RCRResults(
    model = NULL,
    params = reticulate::np_array(unname(as.numeric(object$coefficients))),
    cov_params = reticulate::np_array(unname(as.matrix(object$cov.unscaled))),
    details = NULL
  )
}

effect_ci <- function(object,
                      citype = "conservative",
                      level = 0.95) {
  check_ci_args(level, citype)
  ci <- with_py_warnings(
    py_results(object)$effect_ci(cilevel = 100 * level, citype = citype)
  )
  as.numeric(ci)
}

#' Hypothesis testing for RCR causal effect
#'
#' `effect_test()` allows a user to test a point null hypothesis on the
#' (interval identified) causal effect parameter in the RCR model.
#'
#' The test is based on inverting the Imbens-Manski confidence
#' interval rather than on a specific test statistic or set of critical
#' values.  For example, we reject the null hypothesis at 5% significance
#' if the value under the null is outside of the 95% Imbens-Manski
#' confidence interval.  As a result, this function reports a p-value but
#' there is no test statistic.
#'
#' @param object An object of class "`rcr`", usually the result of a call
#'        to [rcr()].
#' @param h0 The value of the parameter under the null hypothesis.  Default
#'           is zero.
#' @returns `effect_test()` returns the p-value associated with the
#'          specified null hypothesis.
#' @seealso [rcr()] to estimate the model, [confint.rcr()] to construct
#'          confidence intervals.
#' @examplesIf reticulate::py_module_available("rcrbounds")
#' # Estimate the model
#' result <- rcr(weight ~ Time | Diet, ChickWeight)
#' # Use effect_test() with no options to test the null of zero effect
#' effect_test(result)
#' # This tests the null that the effect is equal to 8.0
#' effect_test(result, 8.0)
#' @export
effect_test <- function(object, h0 = 0.0) {
  if (!is.numeric(h0) || length(h0) != 1 || is.na(h0)) {
    stop("h0 must be a single number")
  }
  with_py_warnings(py_results(object)$test_effect(h0_value = as.numeric(h0)))
}


#' Values of the relative correlation function
#'
#' `rc_curve()` calculates `lambda(beta_x)`, the relative correlation
#' (`rc`) implied by each value of the causal effect `beta_x`, for an
#' estimated RCR model. This is the curve drawn by [plot.rcr()], and the
#' counterpart of the `details` option in Stata's `rcr` command. Use it to
#' draw the curve with other graphics packages, such as ggplot2.
#'
#' The function has a pole at `effectInf`, so if `effectInf` is within the
#' range of `effect`, a row with `effect` equal to `effectInf` and `rc`
#' equal to `NA` is added. This breaks the curve at the pole when it is
#' drawn as a line.
#'
#' `rc_curve()` calculates the function from the moment vector stored in
#' the `rcr` object, so it works on objects saved with [saveRDS()] and
#' loaded again. Objects from earlier versions of the package, or
#' estimated with version 3.0.1 or earlier of the Python package, have no
#' moment vector, and need the Python object saved in the `rcr` object
#' instead, which is available only in the R session in which the model
#' was estimated.
#'
#' @param object An object of class "`rcr`", usually the result of a call
#'        to [rcr()].
#' @param effect A numeric vector of values of `beta_x`.
#' @returns A data frame with columns `effect` (the values of `beta_x`,
#'   sorted) and `rc` (the corresponding values of `lambda(beta_x)`).
#' @seealso [plot.rcr()] to plot the curve
#' @examplesIf reticulate::py_module_available("rcrbounds")
#' result <- rcr(weight ~ Time | Diet, ChickWeight)
#' curve <- rc_curve(result, effect = seq(0, 20, length.out = 200))
#' head(curve)
#' @export
rc_curve <- function(object,
                     effect = seq(-50, 50, length.out = 100)) {
  if (!is.numeric(effect) || length(effect) < 1 || anyNA(effect)) {
    stop("effect must be a numeric vector with no missing values")
  }
  effect <- reticulate::np_array(as.numeric(effect))
  if (!is.null(object$moments) && reticulate::py_has_attr(rcrpy, "rc_curve")) {
    vals <- with_py_warnings(rcrpy$rc_curve(
      reticulate::np_array(object$moments), effect, TRUE
    ))
  } else {
    check_pyobj(object)
    vals <- with_py_warnings(object$pyobj$model$rcvals(effect, TRUE))
  }
  data.frame(
    effect = as.numeric(vals[[2]]),
    rc = as.numeric(vals[[1]])
  )
}

# Stops if an rcr object has no usable Python object
check_pyobj <- function(object) {
  if (is.null(object$pyobj) || reticulate::py_is_null_xptr(object$pyobj)) {
    stop(
      "RCR object has neither a moment vector nor a saved python object, ",
      "re-run rcr"
    )
  }
}

#' Plot method for RCR results
#'
#' `plot.rcr()` plots the main results of estimating an RCR model: the
#' `lambda(beta_x)` function, the value of `effectInf`, and the value of
#' `rcInf`. Optionally, it also shades the assumed range of `rc` and the
#' identified set for the effect, and adds a legend.
#'
#' It is recommended that you create an initial plot with the default
#' values of `xlim` and `ylim`, and then adjust these values as needed
#' to zero in on the portion of the graph that is of interest to you.
#'
#' `plot.rcr()` uses the moment vector stored in the `rcr` object, so it
#' works on objects saved with [saveRDS()] and loaded again (see
#' [rc_curve()] for the exceptions).
#'
#' To draw the plot with other graphics packages, get the values of the
#' `lambda(beta_x)` function from [rc_curve()].
#'
#' @param x An object of class "`rcr`", usually the result of a call
#'        to `rcr`
#' @param xlab,ylab Axis labels for x-axis and y-axis, respectively
#' @param xlim,ylim Range of values for x-axis and y-axis, respectively.
#' @param col A vector of colors to be used for the model elements.  `col[1]`
#'            will be the color of the `lambda(beta_x)` function, `col[2]` will
#'            be the color of the vertical line depicting `effectInf`, and
#'            `col[3]` will be the color of the horizontal line depicting
#'            `rcInf`. If fewer than 3 colors are provided, `plot.rcr` will
#'            cycle through the provided colors. Colors can be provided as
#'            simple names, or in any other form described in the "Color
#'            Specification" section of the documentation for [par()].
#' @param lty A vector of line types to be used for the model elements. `lty[1]`
#'            will be the type of the `lambda(beta_x)` function, `lty[2]` will
#'            be the type of the vertical line depicting `effectInf`, and
#'            `lty[3]` will be the type of the horizontal line depicting `rcInf`.
#'            If fewer than 3 line types are provided, `plot.rcr` will cycle
#'            through the provided line types. Line types can be provided as
#'            simple names, or in any other form described in the "Line Type
#'            Specification" section of the documentation for [par()].
#' @param effect_inf_line,rc_inf_line Logical. Should the lines depicting
#'        `effectInf` and `rcInf` be drawn?
#' @param idset Logical. Should the plot shade the assumed range of `rc`
#'        (a horizontal band) and the identified set for the effect
#'        (a vertical band)?
#' @param idcol A vector of two colors for the shaded areas: `idcol[1]`
#'        for the range of `rc` and `idcol[2]` for the identified set.
#'        Use semi-transparent colors so the curve and the other band
#'        remain visible.
#' @param legend Either `FALSE` (no legend), `TRUE` (a legend in the top
#'        right corner) or a position keyword for [legend()], such as
#'        `"bottomleft"`.
#' @param legend_args An optional list of further arguments for [legend()],
#'        which override the defaults, such as `list(cex = 0.6)` for
#'        smaller text or `list(bg = NA)` for a transparent background.
#' @param ... Additional graphical parameters to be passed on to
#'            [plot.default()], such as `main` for a title.
#' @returns `plot.rcr()` returns its input object `x` invisibly.
#' @seealso [rcr()] to estimate the model, [rc_curve()] for the values
#'   of the `lambda(beta_x)` function
#' @examplesIf reticulate::py_module_available("rcrbounds")
#' result <- rcr(weight ~ Time | Diet, ChickWeight)
#' plot(result, xlim = c(0, 20), idset = TRUE, legend = TRUE)
#' @export
plot.rcr <- function(x,
                     xlab = expression(beta[x]),
                     ylab = expression(lambda),
                     xlim = c(-50, 50),
                     ylim = NULL,
                     col = "black",
                     lty = c("solid", "dotted", "dashed"),
                     effect_inf_line = TRUE,
                     rc_inf_line = TRUE,
                     idset = FALSE,
                     idcol = c("#4682B440", "#4682B480"),
                     legend = FALSE,
                     legend_args = list(),
                     ...) {
  for (arg in c("effect_inf_line", "rc_inf_line", "idset")) {
    val <- get(arg)
    if (!is.logical(val) || length(val) != 1 || is.na(val)) {
      stop(arg, " must be TRUE or FALSE")
    }
  }
  if (isTRUE(legend)) {
    legend <- "topright"
  } else if (isFALSE(legend)) {
    legend <- NULL
  } else if (!is.character(legend) || length(legend) != 1) {
    stop("legend must be TRUE, FALSE, or a position keyword such as \"topright\"")
  }
  if (!is.list(legend_args) ||
    (length(legend_args) > 0 &&
      (is.null(names(legend_args)) || any(names(legend_args) == "")))) {
    stop("legend_args must be a named list")
  }
  # Extend colors and line types
  colors <- rep_len(col, 3)
  ltypes <- rep_len(lty, 3)
  idcol <- rep_len(idcol, 2)
  # Get function values
  curve <- rc_curve(x, seq(xlim[1], xlim[2], length.out = 100))
  # Plot function values
  plot(curve$effect, curve$rc,
    type = "l",
    xlab = xlab,
    ylab = ylab,
    col = colors[1],
    lty = ltypes[1],
    ylim = ylim,
    ...
  )
  plotrange <- graphics::par("usr")
  # Legend entries for the elements that are drawn
  leg <- list(
    text = list(expression(lambda(beta[x]))),
    col = colors[1], lty = ltypes[1], fill = NA, border = NA
  )
  add_leg <- function(text, col, lty, fill) {
    leg$text <<- c(leg$text, list(text))
    leg$col <<- c(leg$col, col)
    leg$lty <<- c(leg$lty, lty)
    leg$fill <<- c(leg$fill, fill)
    leg$border <<- c(leg$border, if (is.na(fill)) NA else "black")
  }
  # Shade the range of rc and the identified set, clipped to the plot
  if (idset) {
    clip <- function(v, lo, hi) pmin(pmax(v, lo), hi)
    rc_range <- x$rc_range
    if (is.null(rc_range)) {
      # rcr objects from earlier versions of the package
      check_pyobj(x)
      rc_range <- as.numeric(reticulate::py_to_r(x$pyobj$model$rc_range))
    }
    graphics::rect(plotrange[1], clip(rc_range[1], plotrange[3], plotrange[4]),
      plotrange[2], clip(rc_range[2], plotrange[3], plotrange[4]),
      col = idcol[1], border = NA
    )
    graphics::rect(clip(x$coefficients[4], plotrange[1], plotrange[2]),
      plotrange[3],
      clip(x$coefficients[5], plotrange[1], plotrange[2]),
      plotrange[4],
      col = idcol[2], border = NA
    )
    # Redraw the curve on top of the shading
    graphics::lines(curve$effect, curve$rc, col = colors[1], lty = ltypes[1])
    add_leg(expression(paste(lambda, " range")), NA, NA, idcol[1])
    add_leg("Identified set", NA, NA, idcol[2])
  }
  # Add vertical line at effectInf
  effect_inf <- x$coefficients[2]
  if (effect_inf_line && effect_inf >= min(xlim) && effect_inf <= max(xlim)) {
    graphics::abline(
      v = effect_inf,
      lty = ltypes[2],
      col = colors[2]
    )
    graphics::mtext(expression(beta[x]^infinity),
      side = 3,
      at = effect_inf,
      col = colors[2]
    )
    add_leg(expression(beta[x]^infinity), colors[2], ltypes[2], NA)
  }
  # Add horizontal line at rcInf
  rc_inf <- x$coefficients[1]
  if (rc_inf_line && rc_inf >= plotrange[3] && rc_inf <= plotrange[4]) {
    graphics::abline(
      h = rc_inf,
      lty = ltypes[3],
      col = colors[3]
    )
    graphics::mtext(expression(lambda^infinity),
      side = 4,
      at = rc_inf,
      col = colors[3]
    )
    add_leg(expression(lambda^infinity), colors[3], ltypes[3], NA)
  }
  if (!is.null(legend)) {
    args <- list(legend,
      legend = do.call(c, leg$text),
      col = leg$col,
      lty = leg$lty,
      fill = leg$fill,
      border = leg$border,
      bg = "white",
      cex = 0.8,
      y.intersp = 0.9,
      seg.len = 1.5,
      inset = 0.01
    )
    args[names(legend_args)] <- legend_args
    do.call(graphics::legend, args)
  }
  # Return original object invisibly
  invisible(x)
}
