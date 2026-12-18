# Most tests need the rcrbounds Python module, and are skipped if it
# cannot be loaded (as on CRAN). Set RCRBOUNDS_REQUIRE_PYTHON=true (as CI
# does) to make them fail instead, so that a broken Python setup cannot
# pass unnoticed.
skip_if_no_rcrpy <- function() {
  have_rcrpy <- reticulate::py_module_available("rcrbounds")
  if (!have_rcrpy) {
    if (isTRUE(as.logical(Sys.getenv("RCRBOUNDS_REQUIRE_PYTHON")))) {
      stop("rcrbounds Python module not available for testing")
    }
    testthat::skip("rcrbounds Python module not available for testing")
  }
}
# The PNG snapshots depend on the platform's fonts and graphics device,
# so they are compared only on the developer's machine. On CI the plots
# are still drawn, which checks that plot() runs without error.
# Python releases after 3.0.1 can calculate the rc(effect) function
# from the moment vector stored in the rcr object
has_rc_curve <- function() {
  reticulate::py_has_attr(reticulate::import("rcrbounds"), "rc_curve")
}

expect_plot_snapshot <- function(path, name) {
  if (isTRUE(as.logical(Sys.getenv("CI")))) {
    expect_true(file.exists(path))
  } else {
    expect_snapshot_file(path, name = name)
  }
}
save_png <- function(code, width = 400, height = 400) {
  path <- tempfile(fileext = ".png")
  png(path, width = width, height = height)
  on.exit(dev.off())
  code
  path
}

test_that("install_rcrpy is deprecated and calls py_install", {
  args <- NULL
  local_mocked_bindings(
    py_install = function(...) {
      args <<- list(...)
      invisible(NULL)
    },
    .package = "reticulate"
  )
  expect_warning(
    install_rcrpy(envname = "myenv"),
    regexp = "deprecated"
  )
  expect_equal(args, list("rcrbounds", pip = TRUE, envname = "myenv"))
})

test_that("check_rcrpy_version accepts supported versions only", {
  local_mocked_bindings(
    import = function(module, ...) {
      list(version = function(name) mock_version)
    },
    .package = "reticulate"
  )
  local_mocked_bindings(py_exe = function() "python", .package = "reticulate")
  old_checked <- rcrbounds:::rcrpy_state$checked
  for (mock_version in c(rcrbounds:::rcrpy_version_min, "3.99.0")) {
    assign("checked", FALSE, envir = rcrbounds:::rcrpy_state)
    expect_true(rcrbounds:::check_rcrpy_version())
  }
  for (mock_version in c("2.0.0", "3.0.0", rcrbounds:::rcrpy_version_max)) {
    assign("checked", FALSE, envir = rcrbounds:::rcrpy_state)
    expect_error(rcrbounds:::check_rcrpy_version(),
                 regexp = "rcrbounds Python package")
  }
  assign("checked", old_checked, envir = rcrbounds:::rcrpy_state)
})

test_that("Python warnings are re-issued as R warnings", {
  skip_if_no_rcrpy()
  py_warnings <- reticulate::import("warnings")
  expect_warning(
    expect_warning(
      result <- rcrbounds:::with_py_warnings({
        py_warnings$warn("first message")
        py_warnings$warn("second message")
        42
      }),
      regexp = "Python UserWarning: first message"
    ),
    regexp = "second message"
  )
  expect_equal(result, 42)
  # Errors still propagate, and warnings are not left recorded afterwards
  expect_error(rcrbounds:::with_py_warnings(stop("an error")), "an error")
  expect_no_warning(rcrbounds:::with_py_warnings(1))
})

test_that("rcr works with default options", {
  skip_if_no_rcrpy()
  testdata <- readRDS(test_path("testdata.rds"))
  f1 <- SAT ~ Small_Class | White_Asian + Girl +
    Free_Lunch + White_Teacher +
    Teacher_Experience + Masters_Degree
  true_coef <- c(
    12.310599093,
    8.169709965,
    28.935489170,
    5.135043765,
    5.201502574
  )
  true_coef_names <- c(
    "rcInf",
    "effectInf",
    "rc0",
    "effectL",
    "effectH"
  )
  true_cov <- c(
    4.40273105084336, 1.6809105662234, 14.8603396952841,
    0.0262163549131941, 0.0148105699433406, 1.68091056622339,
    936.816073751491, -3305.54493690222, -20.8604783714285,
    0.0945995702080957, 14.8603396952841, -3305.54493690222,
    11776.4762834738, 76.3213527521248, 2.09329547536395,
    0.0262163549131933, -20.8604783714285, 76.3213527521247,
    0.915729395515209, 0.438565220757964, 0.0148105699433403,
    0.094599570208096, 2.09329547536393, 0.438565220757964,
    0.430902711418667
  )
  true_model_dim <- c(5839, 8)
  result <- rcr(f1,
    data = testdata,
    pyobj = TRUE
  )
  # class
  expect_s3_class(result,
    "rcr",
    exact = TRUE
  )
  # result$coefficients
  expect_equal(
    as.vector(result$coefficients),
    true_coef
  )
  expect_equal(
    as.vector(result$coefficients),
    as.vector(result$pyobj$params)
  )
  expect_equal(
    names(result$coefficients),
    true_coef_names
  )
  # result$cov.unscaled
  expect_equal(
    colnames(result$cov.unscaled),
    true_coef_names
  )
  expect_equal(
    rownames(result$cov.unscaled),
    true_coef_names
  )
  expect_equal(
    as.vector(result$cov.unscaled),
    true_cov
  )
  expect_equal(
    as.vector(result$cov.unscaled),
    as.vector(result$pyobj$cov_params)
  )
  # result$xlevels
  # result$call
  expect_type(
    result$call,
    "language"
  )
  # result$terms
  expect_s3_class(
    result$terms,
    "terms"
  )
  expect_equal(
    dim(result$model),
    true_model_dim
  )
  expect_true(is.null(result$weights))
  expect_true(is.null(result$cluster))
})

test_that("rcr allows functions in formulas", {
  skip_if_no_rcrpy()
  testdata <- readRDS(test_path("testdata.rds"))
  f1 <- abs(SAT) ~ abs(Small_Class) | White_Asian * Girl +
    Free_Lunch + White_Teacher +
    Teacher_Experience + Masters_Degree
  true_coef <- c(
    13.8370293027089,
    8.16829969322228,
    38.8414928511089,
    5.49447815019125,
    5.54093792567284
  )
  result <- rcr(f1,
    data = testdata
  )
  # result$coefficients
  expect_equal(
    as.vector(result$coefficients),
    true_coef
  )
})


test_that("rcr handles incorrect formulas", {
  skip_if_no_rcrpy()
  testdata <- readRDS(test_path("testdata.rds"))
  f1 <-  ~ Small_Class | White_Asian
  f2 <- SAT ~ Small_Class  
  f3 <- SAT ~ Small_Class + White_Asian | Free_Lunch
  expect_error(
    rcr(~ Small_Class | White_Asian,
        data = testdata
    ),
    regexp="need exactly one outcome variable"
  )
  expect_error(
    rcr(SAT + Free_Lunch ~ Small_Class | White_Asian,
        data = testdata
    ),
    regexp="need exactly one outcome variable"
  )
  # This one produces a warning
  expect_error(
    suppressWarnings(
      rcr(SAT ~ Small_Class,
          data = testdata
          )
      ),
    regexp="need at least one control variable"
  )
  expect_error(
    rcr(SAT ~ Small_Class + White_Asian | Free_Lunch,
        data = testdata
        ),
    regexp="need exactly one treatment variable"
  )
})


test_that("rcr does not require data argument", {
  skip_if_no_rcrpy()
  testdata <- readRDS(test_path("testdata.rds"))
  f1 <- SAT ~ Small_Class | White_Asian + Girl +
    Free_Lunch + White_Teacher +
    Teacher_Experience + Masters_Degree
  true_coef <- coef(rcr(f1,
    data = testdata
  ))
  result <- rcr(testdata$SAT ~ testdata$Small_Class | testdata$White_Asian +
    testdata$Girl + testdata$Free_Lunch +
    testdata$White_Teacher + testdata$Teacher_Experience +
    testdata$Masters_Degree)
  # result$coefficients
  expect_equal(
    as.vector(result$coefficients),
    as.vector(true_coef)
  )
})


test_that("rcr works with subset option", {
  skip_if_no_rcrpy()
  testdata <- readRDS(test_path("testdata.rds"))
  f1 <- SAT ~ Small_Class | White_Asian + Girl +
    Free_Lunch + White_Teacher +
    Teacher_Experience + Masters_Degree
  true_result <- rcr(f1, testdata[1:1000, ])
  result <- rcr(f1, testdata, subset = 1:1000)
  expect_equal(
    coef(result),
    coef(true_result)
  )
  expect_equal(
    nrow(result$model),
    1000
  )
})

test_that("rcr works with model and pyobj options", {
  skip_if_no_rcrpy()
  testdata <- readRDS(test_path("testdata.rds"))
  f1 <- SAT ~ Small_Class | White_Asian + Girl +
    Free_Lunch + White_Teacher +
    Teacher_Experience + Masters_Degree
  result <- rcr(f1, testdata, model = FALSE, pyobj = FALSE)
  expect_true(is.null(result$model))
  expect_true(is.null(result$pyobj))
})


test_that("rcr works with weights option", {
  skip_if_no_rcrpy()
  testdata <- readRDS(test_path("testdata.rds"))
  f1 <- SAT ~ Small_Class | White_Asian + Girl +
    Free_Lunch + White_Teacher +
    Teacher_Experience + Masters_Degree
  wt <- testdata$TCHID %% 2
  true_result <- rcr(f1, testdata[wt > 0.5, ])
  result <- rcr(f1, testdata, weights = wt)
  expect_equal(
    coef(result),
    coef(true_result)
  )
  expect_equal(
    result$weights,
    wt
  )
  expect_equal(
    result$model$`(weights)`,
    wt
  )
})

test_that("weighted standard errors use the sandwich estimator", {
  skip_if_no_rcrpy()
  # Python rcrbounds 3.0.1 and earlier used a different formula (#114)
  skip_if_not(
    reticulate::py_has_attr(reticulate::import("rcrbounds"), "COV_TYPES"),
    "Python rcrbounds predates the sandwich estimator for weights"
  )
  testdata <- readRDS(test_path("testdata.rds"))
  f1 <- SAT ~ Small_Class | White_Asian + Girl +
    Free_Lunch + White_Teacher +
    Teacher_Experience + Masters_Degree
  wt <- 1 + (testdata$TCHID %% 3)
  result <- rcr(f1, testdata, weights = wt)
  result_cluster <- rcr(f1, testdata,
    weights = wt,
    cluster = seq_len(nrow(testdata))
  )
  expect_equal(vcov(result), vcov(result_cluster), tolerance = 1e-8)
})

test_that("rcr works with na.action option", {
  skip_if_no_rcrpy()
  testdata <- readRDS(test_path("testdata.rds"))
  altdata <- testdata
  f1 <- SAT ~ Small_Class | White_Asian + Girl +
    Free_Lunch + White_Teacher +
    Teacher_Experience + Masters_Degree
  obs <- (testdata$TCHID %% 2) > 0.5
  true_result <- rcr(
    f1,
    testdata[obs, ]
  )
  altdata$SAT[!obs] <- NA
  result <- rcr(f1,
    altdata,
    na.action = na.omit
  )
  expect_equal(
    coef(result),
    coef(true_result)
  )
  expect_error(
    rcr(f1,
      altdata,
      na.action = na.fail
    ),
    "missing values in object"
  )
})

test_that("rcr works with cluster option", {
  skip_if_no_rcrpy()
  testdata <- readRDS(test_path("testdata.rds"))
  f1 <- SAT ~ Small_Class | White_Asian + Girl +
    Free_Lunch + White_Teacher +
    Teacher_Experience + Masters_Degree
  true_cov <- c(
    69.168147160016, 126.630806365959, -121.5489537968,
    -1.94406588069719, 0.122940162326544, 126.630806365959,
    1904.95751929006, -6125.90888676137, -37.5141026937444,
    3.6638148573893, -121.548953796798, -6125.90888676138,
    21076.4577513673, 129.096256503117, -6.60769825544483,
    -1.94406588069717, -37.5141026937447, 129.096256503117,
    1.84604808673233, 1.00506873788518, 0.122940162326546,
    3.66381485738799, -6.60769825544113, 1.00506873788517,
    1.0621294617475
  )
  base_result <- rcr(f1, testdata)
  result <- rcr(f1, testdata,
    cluster = testdata$TCHID
  )
  expect_equal(
    coef(result),
    coef(base_result)
  )
  expect_equal(
    as.vector(vcov(result)),
    true_cov, 
    tolerance = 1e-4
  )
  expect_equal(
    result$cluster,
    testdata$TCHID
  )
  expect_equal(
    result$model$`(cluster)`,
    testdata$TCHID
  )
})

test_that("default standard errors are heteroskedasticity-robust", {
  skip_if_no_rcrpy()
  testdata <- readRDS(test_path("testdata.rds"))
  f1 <- SAT ~ Small_Class | White_Asian + Girl +
    Free_Lunch + White_Teacher +
    Teacher_Experience + Masters_Degree
  result <- rcr(f1, testdata)
  # Unweighted, they equal cluster-robust standard errors with each
  # observation as its own cluster
  result_cluster <- rcr(f1, testdata, cluster = seq_len(nrow(testdata)))
  expect_equal(vcov(result), vcov(result_cluster), tolerance = 1e-8)
  # rcr_fit() works with cov_type "robust" (the default), whichever
  # version of the Python package is installed
  endog <- as.matrix(testdata[, c("SAT", "Small_Class")])
  exog <- cbind(1, as.matrix(testdata[, c(
    "White_Asian", "Girl", "Free_Lunch", "White_Teacher",
    "Teacher_Experience", "Masters_Degree"
  )]))
  fit <- rcr_fit(endog, exog, cov_type = "robust")
  expect_equal(fit$cov_params, unname(vcov(result)), tolerance = 1e-8)
})

test_that("rcr finds cluster variable in data", {
  skip_if_no_rcrpy()
  testdata <- readRDS(test_path("testdata.rds"))
  f1 <- SAT ~ Small_Class | White_Asian + Girl +
    Free_Lunch + White_Teacher +
    Teacher_Experience + Masters_Degree
  result1 <- rcr(f1, testdata, cluster = testdata$TCHID)
  result2 <- rcr(f1, testdata, cluster = TCHID)
  expect_equal(coef(result2), coef(result1))
  expect_equal(vcov(result2), vcov(result1))
})

test_that("rcr subsets cluster variable with the data", {
  skip_if_no_rcrpy()
  testdata <- readRDS(test_path("testdata.rds"))
  f1 <- SAT ~ Small_Class | White_Asian + Girl +
    Free_Lunch + White_Teacher +
    Teacher_Experience + Masters_Degree
  keep <- testdata$Free_Lunch > 0
  result1 <- rcr(f1, testdata[keep, ], cluster = TCHID)
  result2 <- rcr(f1, testdata, cluster = TCHID, subset = Free_Lunch > 0)
  expect_equal(coef(result2), coef(result1))
  expect_equal(vcov(result2), vcov(result1))
  expect_equal(result2$cluster, testdata$TCHID[keep])
  testdata$SAT[1:3] <- NA
  result3 <- rcr(f1, testdata[-(1:3), ], cluster = TCHID)
  result4 <- rcr(f1, testdata, cluster = TCHID, na.action = na.omit)
  expect_equal(coef(result4), coef(result3))
  expect_equal(vcov(result4), vcov(result3))
})

test_that("rcr stores nobs, ngroups and rc_range", {
  skip_if_no_rcrpy()
  testdata <- readRDS(test_path("testdata.rds"))
  f1 <- SAT ~ Small_Class | White_Asian + Girl +
    Free_Lunch + White_Teacher +
    Teacher_Experience + Masters_Degree
  result1 <- rcr(f1, testdata)
  expect_equal(nobs(result1), nrow(testdata))
  expect_null(result1$ngroups)
  expect_equal(result1$rc_range, c(0, 1))
  # subset and missing values reduce nobs; zero weights do not count
  testdata$SAT[1:3] <- NA
  wt <- rep(1, nrow(testdata))
  wt[4:10] <- 0
  result2 <- rcr(f1, testdata,
    weights = wt, cluster = TCHID,
    subset = Free_Lunch > 0, rc_range = c(-Inf, 2), na.action = na.omit
  )
  used <- !is.na(testdata$SAT) & testdata$Free_Lunch > 0 & wt > 0
  expect_equal(nobs(result2), sum(used))
  expect_equal(result2$ngroups, length(unique(testdata$TCHID[used])))
  expect_equal(result2$rc_range, c(-Inf, 2))
})

test_that("rcr works with rc_range option", {
  skip_if_no_rcrpy()
  testdata <- readRDS(test_path("testdata.rds"))
  f1 <- SAT ~ Small_Class | White_Asian + Girl +
    Free_Lunch + White_Teacher +
    Teacher_Experience + Masters_Degree
  true_coef <- c(
    12.310599093,
    8.169709965,
    28.935489170,
    5.135043765,
    5.201502574
  )
  result <- rcr(f1,
    data = testdata,
    rc_range = c(0, 0)
  )
  expect_equal(
    as.vector(result$coefficients[4:5]),
    rep(true_coef[5], 2)
  )
  result <- rcr(f1,
    data = testdata,
    rc_range = c(0, 15)
  )
  expect_equal(
    as.vector(result$coefficients[4:5]),
    c(-Inf, Inf)
  )
  expect_error(
    rcr(f1,
        data = testdata,
        rc_range = NULL
    ),
    regexp="Invalid rc_range"
  )
  expect_error(
    rcr(f1,
        data = testdata,
        rc_range = c(1,2,3)
    ),
    regexp="Invalid rc_range"
  )
  expect_error(
    rcr(f1,
        data = testdata,
        rc_range = c("Apple","Banana")
    ),
    regexp="Invalid rc_range"
  )
})

test_that("rcr works with vceadj option", {
  skip_if_no_rcrpy()
  testdata <- readRDS(test_path("testdata.rds"))
  f1 <- SAT ~ Small_Class | White_Asian + Girl +
    Free_Lunch + White_Teacher +
    Teacher_Experience + Masters_Degree
  true_cov <- c(
    4.40273105084336, 1.6809105662234, 14.8603396952841,
    0.0262163549131941, 0.0148105699433406, 1.68091056622339,
    936.816073751491, -3305.54493690222, -20.8604783714285,
    0.0945995702080957, 14.8603396952841, -3305.54493690222,
    11776.4762834738, 76.3213527521248, 2.09329547536395,
    0.0262163549131933, -20.8604783714285, 76.3213527521247,
    0.915729395515209, 0.438565220757964, 0.0148105699433403,
    0.094599570208096, 2.09329547536393, 0.438565220757964,
    0.430902711418667
  )
  result <- rcr(f1,
    data = testdata,
    vceadj = 0.85
  )
  expect_equal(
    as.vector(vcov(result)),
    0.85 * as.vector(true_cov)
  )
})

test_that("print.rcr works with default options", {
  skip_if_no_rcrpy()
  testdata <- readRDS(test_path("testdata.rds"))
  f1 <- SAT ~ Small_Class | White_Asian + Girl +
    Free_Lunch + White_Teacher +
    Teacher_Experience + Masters_Degree
  rcr1 <- rcr(f1,
    data = testdata
  )
  true_output <- c(
    "",
    "Call:",
    "rcr(formula = f1, data = testdata)",
    "",
    "Coefficients:",
    "    rcInf effectInf       rc0   effectL   effectH ",
    "    12.31      8.17     28.94      5.14      5.20 ",
    ""
  )
  result <- capture.output(print(rcr1, digits = 3))
  expect_equal(
    result,
    true_output
  )
})


test_that("vcov method works with default options", {
  skip_if_no_rcrpy()
  testdata <- readRDS(test_path("testdata.rds"))
  f1 <- SAT ~ Small_Class | White_Asian + Girl +
    Free_Lunch + White_Teacher +
    Teacher_Experience + Masters_Degree
  rcr1 <- rcr(f1,
    data = testdata
  )
  true_cov <- rcr1$cov.unscaled
  result <- vcov(rcr1)
  expect_equal(
    result,
    true_cov
  )
})

test_that("confint method works with default options", {
  skip_if_no_rcrpy()
  testdata <- readRDS(test_path("testdata.rds"))
  f1 <- SAT ~ Small_Class | White_Asian + Girl +
    Free_Lunch + White_Teacher +
    Teacher_Experience + Masters_Degree
  rcr1 <- rcr(f1,
    data = testdata,
    pyobj = TRUE
  )
  true_ci <- t(cbind(
    rcr1$pyobj$params_ci(),
    rcr1$pyobj$effect_ci()
  ))
  result <- confint(rcr1)
  expect_equal(
    rownames(result),
    c(names(rcr1$coefficients), "effect")
  )
  expect_equal(
    colnames(result),
    c("2.5 %", "97.5 %")
  )
  expect_equal(
    as.vector(result),
    as.vector(true_ci)
  )
})


test_that("confint method works with parm option", {
  skip_if_no_rcrpy()
  testdata <- readRDS(test_path("testdata.rds"))
  f1 <- SAT ~ Small_Class | White_Asian + Girl +
    Free_Lunch + White_Teacher +
    Teacher_Experience + Masters_Degree
  rcr1 <- rcr(f1,
    data = testdata,
    pyobj = TRUE
  )
  true_rc0 <- rcr1$pyobj$params_ci()[, 3]
  true_effect <- rcr1$pyobj$effect_ci()
  parm <- c("effect", "rc0", "junk", "effect")
  result <- confint(rcr1,
    parm = parm
  )
  expect_equal(
    rownames(result),
    parm
  )
  expect_equal(
    colnames(result),
    c("2.5 %", "97.5 %")
  )
  expect_equal(
    as.vector(result[1, ]),
    as.vector(true_effect)
  )
  expect_equal(
    as.vector(result[2, ]),
    as.vector(true_rc0)
  )
  expect_true(all(is.na(result[3, ])))
  expect_equal(
    as.vector(result[4, ]),
    as.vector(true_effect)
  )
})

test_that("confint method works with level option", {
  skip_if_no_rcrpy()
  testdata <- readRDS(test_path("testdata.rds"))
  f1 <- SAT ~ Small_Class | White_Asian + Girl +
    Free_Lunch + White_Teacher +
    Teacher_Experience + Masters_Degree
  rcr1 <- rcr(f1,
    data = testdata,
    pyobj = TRUE
  )
  true_ci <- t(cbind(
    rcr1$pyobj$params_ci(cilevel = 90),
    rcr1$pyobj$effect_ci(cilevel = 90)
  ))
  result <- confint(rcr1, level = 0.9)
  expect_equal(
    rownames(result),
    c(names(rcr1$coefficients), "effect")
  )
  expect_equal(
    colnames(result),
    c("5 %", "95 %")
  )
  expect_equal(
    as.vector(result),
    as.vector(true_ci)
  )
})


test_that("confint method works with citype lower", {
  skip_if_no_rcrpy()
  testdata <- readRDS(test_path("testdata.rds"))
  f1 <- SAT ~ Small_Class | White_Asian + Girl +
    Free_Lunch + White_Teacher +
    Teacher_Experience + Masters_Degree
  rcr1 <- rcr(f1,
    data = testdata,
    pyobj = TRUE
  )
  true_effect_ci <- rcr1$pyobj$effect_ci_lower()
  true_ci <- c(
    -Inf, -Inf, -Inf, -Inf, -Inf, -Inf,
    15.76194378392, 58.5144872118226, 207.434139924289,
    6.7090658968995, 6.28123680488214, 6.28123680488214
  )
  result <- confint(rcr1,
    citype = "lower"
  )
  expect_equal(
    as.vector(result),
    as.vector(true_ci)
  )
  expect_equal(
    as.vector(result[6, ]),
    as.vector(true_effect_ci)
  )
})

test_that("confint method works with citype upper", {
  skip_if_no_rcrpy()
  testdata <- readRDS(test_path("testdata.rds"))
  f1 <- SAT ~ Small_Class | White_Asian + Girl +
    Free_Lunch + White_Teacher +
    Teacher_Experience + Masters_Degree
  rcr1 <- rcr(f1,
    data = testdata,
    pyobj = TRUE
  )
  true_effect_ci <- rcr1$pyobj$effect_ci_upper()
  true_ci <- c(
    8.85925440230886, -42.1750672817734, -149.563161584069,
    3.56102163306907, 4.12176834229165, 3.56102163306907,
    Inf, Inf, Inf, Inf, Inf, Inf
  )
  result <- confint(rcr1,
    citype = "upper"
  )
  expect_equal(
    as.vector(result),
    as.vector(true_ci)
  )
  expect_equal(
    as.vector(result[6, ]),
    as.vector(true_effect_ci)
  )
})

test_that("confint method works with citype Imbens-Manski", {
  skip_if_no_rcrpy()
  testdata <- readRDS(test_path("testdata.rds"))
  f1 <- SAT ~ Small_Class | White_Asian + Girl +
    Free_Lunch + White_Teacher +
    Teacher_Experience + Masters_Degree
  rcr1 <- rcr(f1,
    data = testdata,
    pyobj = TRUE
  )
  true_effect_ci <- rcr1$pyobj$effect_ci_imbensmanski()
  true_ci <- c(
    8.19806823846957, -51.8197921989432, -183.758771908664,
    3.25948071251956, 3.91491988225289, 3.29158005546998,
    16.4231299477593, 68.1592121289925, 241.629750248883,
    7.01060681744901, 6.4880852649209, 6.46606603235554
  )
  result <- confint(rcr1,
    citype = "Imbens-Manski"
  )
  expect_equal(
    as.vector(result),
    as.vector(true_ci)
  )
  expect_equal(
    as.vector(result[6, ]),
    as.vector(true_effect_ci)
  )
  # any other value should return error
  expect_error(
    confint(rcr1,
      citype = "nonexistent"
    ),
    "invalid citype nonexistent"
  )
})

test_that("effect_ci function works", {
  skip_if_no_rcrpy()
  testdata <- readRDS(test_path("testdata.rds"))
  f1 <- SAT ~ Small_Class | White_Asian + Girl +
    Free_Lunch + White_Teacher +
    Teacher_Experience + Masters_Degree
  rcr1 <- rcr(f1,
              data = testdata
  )
  expect_error(
    effect_ci(rcr1,
              citype="NONE"
              ),
    regexp=NULL # "need exactly one outcome variable"
  )
})




test_that("confint and summary reject invalid level", {
  skip_if_no_rcrpy()
  testdata <- readRDS(test_path("testdata.rds"))
  f1 <- SAT ~ Small_Class | White_Asian + Girl +
    Free_Lunch + White_Teacher +
    Teacher_Experience + Masters_Degree
  rcr1 <- rcr(f1, data = testdata)
  for (bad in list(95, 0, 1, -0.1, NA_real_, c(0.9, 0.95), "0.95")) {
    expect_error(confint(rcr1, level = bad), regexp = "level must be")
    expect_error(summary(rcr1, level = bad), regexp = "level must be")
  }
  expect_error(summary(rcr1, citype = "nonexistent"),
               regexp = "invalid citype nonexistent")
})

test_that("summary reports nobs, rc_range, weights and clusters", {
  skip_if_no_rcrpy()
  testdata <- readRDS(test_path("testdata.rds"))
  f1 <- SAT ~ Small_Class | White_Asian + Girl +
    Free_Lunch + White_Teacher +
    Teacher_Experience + Masters_Degree
  rcr1 <- rcr(f1, testdata,
    weights = rep(1, nrow(testdata)), cluster = TCHID,
    rc_range = c(-Inf, 2)
  )
  result <- summary(rcr1)
  expect_equal(result$nobs, nrow(testdata))
  expect_equal(result$ngroups, length(unique(testdata$TCHID)))
  expect_equal(result$rc_range, c(-Inf, 2))
  expect_true(result$weighted)
  output <- capture.output(print(result))
  expect_true(paste("Number of observations:", nrow(testdata), "(weighted)")
              %in% output)
  expect_true("Assumed range of rc (lambda): [-Inf, 2]" %in% output)
  expect_true(paste("Cluster-robust standard errors,",
                    length(unique(testdata$TCHID)), "clusters") %in% output)
  # Results saved by earlier versions lack these components
  rcr1$nobs <- rcr1$ngroups <- rcr1$rc_range <- NULL
  output <- capture.output(print(summary(rcr1)))
  expect_false(any(grepl("Number of observations", output)))
})

test_that("effect_test method works", {
  skip_if_no_rcrpy()
  testdata <- readRDS(test_path("testdata.rds"))
  f1 <- SAT ~ Small_Class | White_Asian + Girl +
    Free_Lunch + White_Teacher +
    Teacher_Experience + Masters_Degree
  rcr1 <- rcr(f1,
    data = testdata,
    pyobj = TRUE
  )
  true_p <- rcr1$pyobj$test_effect()
  result <- effect_test(rcr1)
  expect_equal(result,
    true_p,
    tolerance = 0.001
  )
  true_p <- rcr1$pyobj$test_effect(3.29158)
  result <- effect_test(rcr1, h0 = 3.29158)
  expect_equal(result,
    true_p,
    tolerance = 0.001
  )
  true_p <- rcr1$pyobj$test_effect(5.15)
  result <- effect_test(rcr1, h0 = 5.15)
  expect_equal(result,
    true_p,
    tolerance = 0.001
  )
})


test_that("summary method works with default options", {
  skip_if_no_rcrpy()
  testdata <- readRDS(test_path("testdata.rds"))
  f1 <- SAT ~ Small_Class | White_Asian + Girl +
    Free_Lunch + White_Teacher +
    Teacher_Experience + Masters_Degree
  rcr1 <- rcr(f1,
    data = testdata,
    pyobj = TRUE
  )
  true_ci <- rcr1$pyobj$effect_ci()
  true_coef <- coef(rcr1)
  true_ses <- sqrt(diag(vcov(rcr1)))
  true_tstat <- true_coef / true_ses
  true_pvalue <- 2 * pnorm(-abs(true_tstat))
  result <- summary(rcr1)
  expect_equal(
    result$call,
    rcr1$call
  )
  expect_equal(
    result$terms,
    rcr1$terms
  )
  # coefficients
  expect_equal(
    rownames(result$coefficients),
    names(coefficients(rcr1))
  )
  expect_equal(
    colnames(result$coefficients),
    c(
      "Estimate", "Std. Error",
      "z value", "Pr(>|z|)"
    )
  )
  expect_equal(
    as.vector(result$coefficients[, 1]),
    as.vector(true_coef)
  )
  expect_equal(
    as.vector(result$coefficients[, 2]),
    as.vector(true_ses)
  )
  expect_equal(
    as.vector(result$coefficients[, 3]),
    as.vector(true_tstat)
  )
  expect_equal(
    as.vector(result$coefficients[, 4]),
    as.vector(true_pvalue)
  )
  # cov.unscaled
  expect_equal(
    result$cov.unscaled,
    rcr1$cov.unscaled
  )
  # effect_ci
  expect_equal(
    rownames(result$effect_ci),
    "effect"
  )
  expect_equal(
    colnames(result$effect_ci),
    c("2.5 %", "97.5 %")
  )
  expect_equal(
    as.vector(result$effect_ci),
    as.vector(true_ci)
  )
  # citype
  expect_equal(result$citype, "conservative")
  # level
  expect_equal(result$level, 0.95)
})


test_that("summary method works with level and citype", {
  skip_if_no_rcrpy()
  testdata <- readRDS(test_path("testdata.rds"))
  f1 <- SAT ~ Small_Class | White_Asian + Girl +
    Free_Lunch + White_Teacher +
    Teacher_Experience + Masters_Degree
  rcr1 <- rcr(f1,
              data = testdata
  )
  true_level <- 0.9
  true_citype <- "Imbens-Manski"
  true_ci <- confint(rcr1,
                     parm="effect",
                     level=true_level,
                     citype=true_citype)
  result <- summary(rcr1,
                    level=true_level,
                    citype=true_citype)
  expect_equal(
    result$effect_ci,
    true_ci
  )
  expect_equal(
    rownames(result$effect_ci),
    rownames(true_ci)
  )
  expect_equal(
    colnames(result$effect_ci),
    colnames(true_ci)
  )
  expect_equal(
    result$level,
    true_level
  )
  expect_equal(
    result$citype,
    true_citype
  )
})


test_that("print.summary.rcr works with default options", {
  skip_if_no_rcrpy()
  testdata <- readRDS(test_path("testdata.rds"))
  f1 <- SAT ~ Small_Class | White_Asian + Girl +
    Free_Lunch + White_Teacher +
    Teacher_Experience + Masters_Degree
  rcr1 <- summary(
    rcr(f1,
        data = testdata
    )
  )
  true_output <- c(
    "",                                              
    "Call:",                                         
    "rcr(formula = f1, data = testdata)",            
    "",           
    "Coefficients:",
    "          Estimate Std. Error z value Pr(>|z|)",
    "rcInf        12.31      2.098   5.867 4.44e-09",
    "effectInf     8.17     30.607   0.267 7.90e-01",
    "rc0          28.94    108.519   0.267 7.90e-01",
    "effectL       5.14      0.957   5.366 8.04e-08",
    "effectH       5.20      0.656   7.924 2.30e-15",
    "---",
    "conservative confidence interval:",
    "       2.5 % 97.5 %",
    "effect  3.26   6.49",
    "",
    "Number of observations: 5839",
    "Assumed range of rc (lambda): [0, 1]"
    )
  result <- capture.output(print(rcr1, digits = 3))
  expect_equal(
    result,
    true_output
  )
})


test_that("plot method works with default options", {
  skip_if_no_rcrpy()
  testdata <- readRDS(test_path("testdata.rds"))
  f1 <- SAT ~ Small_Class | White_Asian + Girl +
    Free_Lunch + White_Teacher +
    Teacher_Experience + Masters_Degree
  rcr1 <- rcr(f1,
    data = testdata
  )
  announce_snapshot_file(name = "plt.png")
  path <- save_png(plot(rcr1))
  expect_plot_snapshot(path, name = "plt.png")
})


test_that("plot method works with xlim and ylim options", {
  skip_if_no_rcrpy()
  testdata <- readRDS(test_path("testdata.rds"))
  f1 <- SAT ~ Small_Class | White_Asian + Girl +
    Free_Lunch + White_Teacher +
    Teacher_Experience + Masters_Degree
  rcr1 <- rcr(f1,
    data = testdata
  )
  # Test 1: narrow xlim; rcInf and effectInf disappear
  announce_snapshot_file(name = "plt-xlim1.png")
  path <- save_png(plot(rcr1, xlim = c(5, 6)))
  expect_plot_snapshot(path, name = "plt-xlim1.png")
  # Test 2: slightly narrower ylim
  announce_snapshot_file(name = "plt-ylim1.png")
  path <- save_png(plot(rcr1, ylim = c(-40, 100)))
  expect_plot_snapshot(path, name = "plt-ylim1.png")
})

test_that("plot method works with col and lty options", {
  skip_if_no_rcrpy()
  testdata <- readRDS(test_path("testdata.rds"))
  f1 <- SAT ~ Small_Class | White_Asian + Girl +
    Free_Lunch + White_Teacher +
    Teacher_Experience + Masters_Degree
  rcr1 <- rcr(f1,
    data = testdata
  )
  # Test 1: colors
  announce_snapshot_file(name = "plt-col1.png")
  path <- save_png(plot(rcr1, col = c("blue", "green", "red")))
  expect_plot_snapshot(path, name = "plt-col1.png")
  # Test 2: line types
  announce_snapshot_file(name = "plt-lty1.png")
  path <- save_png(plot(rcr1, lty = c("dashed", "dotted", "solid")))
  expect_plot_snapshot(path, name = "plt-lty1.png")
})


test_that("plot method works with label options", {
  skip_if_no_rcrpy()
  testdata <- readRDS(test_path("testdata.rds"))
  f1 <- SAT ~ Small_Class | White_Asian + Girl +
    Free_Lunch + White_Teacher +
    Teacher_Experience + Masters_Degree
  rcr1 <- rcr(f1,
    data = testdata
  )
  # Test 1: labels
  announce_snapshot_file(name = "plt-lab1.png")
  path <- save_png(plot(rcr1,
    xlab = "Effect",
    ylab = "RC",
    main = "Main title",
    sub = "subtitle"
  ))
  expect_plot_snapshot(path, name = "plt-lab1.png")
})


test_that("plot method works with missing python object", {
  skip_if_no_rcrpy()
  testdata <- readRDS(test_path("testdata.rds"))
  f1 <- SAT ~ Small_Class | White_Asian + Girl +
    Free_Lunch + White_Teacher +
    Teacher_Experience + Masters_Degree
  rcr1 <- rcr(f1,
              data = testdata,
              pyobj = TRUE
  )
  rcr2 <- rcr(f1,
              data = testdata,
              pyobj=FALSE
  )
  path <- tempfile(fileext = ".rds")
  saveRDS(rcr1,path)
  rcr3 <- readRDS(path)
  expect_true(is.null(rcr2$pyobj))
  expect_true(reticulate::py_is_null_xptr(rcr3$pyobj))
  if (has_rc_curve()) {
    # The plot uses the stored moment vector instead
    expect_no_error(save_png(plot(rcr2)))
    expect_no_error(save_png(plot(rcr3, idset = TRUE)))
    expect_equal(rc_curve(rcr3), rc_curve(rcr1))
    # Objects with neither a moment vector nor a Python object
    rcr3$moments <- NULL
    expect_error(plot(rcr3), "neither a moment vector nor a saved python")
  } else {
    expect_error(plot(rcr2), "saved python object")
    expect_error(plot(rcr3), "saved python object")
  }
})




test_that("plot method works with idset, line and legend options", {
  skip_if_no_rcrpy()
  testdata <- readRDS(test_path("testdata.rds"))
  f1 <- SAT ~ Small_Class | White_Asian + Girl +
    Free_Lunch + White_Teacher +
    Teacher_Experience + Masters_Degree
  rcr1 <- rcr(f1, data = testdata)
  # Test 1: identified set and legend
  announce_snapshot_file(name = "plt-idset1.png")
  path <- save_png(plot(rcr1, xlim = c(4, 6), idset = TRUE, legend = TRUE))
  expect_plot_snapshot(path, name = "plt-idset1.png")
  # Test 2: no effectInf or rcInf lines, legend elsewhere
  announce_snapshot_file(name = "plt-nolines1.png")
  path <- save_png(plot(rcr1,
    effect_inf_line = FALSE, rc_inf_line = FALSE,
    legend = "bottomleft"
  ))
  expect_plot_snapshot(path, name = "plt-nolines1.png")
  # Test 3: unbounded rc_range is clipped to the plot
  rcr2 <- rcr(f1, data = testdata, rc_range = c(-Inf, 1))
  expect_no_error(save_png(plot(rcr2, idset = TRUE)))
  # Invalid options
  expect_error(plot(rcr1, idset = NA), "idset must be TRUE or FALSE")
  expect_error(plot(rcr1, rc_inf_line = "yes"), "rc_inf_line must be")
  expect_error(plot(rcr1, legend = 1), "legend must be")
  expect_error(plot(rcr1, legend = TRUE, legend_args = 1), "legend_args must be")
  expect_no_error(save_png(plot(rcr1,
    legend = TRUE,
    legend_args = list(cex = 0.6, bg = NA)
  )))
})


test_that("rc_curve returns the lambda(beta_x) function", {
  skip_if_no_rcrpy()
  testdata <- readRDS(test_path("testdata.rds"))
  f1 <- SAT ~ Small_Class | White_Asian + Girl +
    Free_Lunch + White_Teacher +
    Teacher_Experience + Masters_Degree
  rcr1 <- rcr(f1, data = testdata)
  effect_inf <- unname(rcr1$coefficients["effectInf"])
  # effectInf (about 8.2) is in range: a row with rc = NA is added
  curve <- rc_curve(rcr1, effect = c(10, 0, 20))
  expect_s3_class(curve, "data.frame")
  expect_named(curve, c("effect", "rc"))
  expect_equal(curve$effect, c(0, effect_inf, 10, 20))
  expect_equal(sum(is.na(curve$rc)), 1)
  expect_true(is.na(curve$rc[2]))
  # The bounds of the identified set are where lambda(effect) equals
  # one of the bounds of rc_range
  curve2 <- rc_curve(rcr1, effect = rcr1$coefficients[c("effectL", "effectH")])
  expect_equal(sort(curve2$rc), rcr1$rc_range, tolerance = 1e-6)
  # effectInf out of range: no extra row
  curve3 <- rc_curve(rcr1, effect = c(-5, -1))
  expect_equal(nrow(curve3), 2)
  expect_false(anyNA(curve3$rc))
  # default grid
  expect_equal(nrow(rc_curve(rcr1)), 101)
  # errors
  expect_error(rc_curve(rcr1, effect = "a"), "effect must be")
  expect_error(rc_curve(rcr1, effect = c(1, NA)), "effect must be")
  rcr2 <- rcr(f1, data = testdata, pyobj = FALSE)
  if (has_rc_curve()) {
    expect_equal(rc_curve(rcr2), rc_curve(rcr1))
    # 9 variables (with the intercept): 9 * 10 / 2 - 1 cross products
    expect_length(rcr1$moments, 44)
  } else {
    expect_null(rcr2$moments)
    expect_error(rc_curve(rcr2), "saved python object")
  }
})


test_that("rcr does not keep the Python object by default", {
  skip_if_no_rcrpy()
  skip_if_not(has_rc_curve(), "Python rcrbounds 3.0.1 keeps the Python object")
  testdata <- readRDS(test_path("testdata.rds"))
  f1 <- SAT ~ Small_Class | White_Asian + Girl +
    Free_Lunch + White_Teacher +
    Teacher_Experience + Masters_Degree
  result <- rcr(f1, data = testdata)
  expect_null(result$pyobj)
  expect_false(is.null(result$moments))
  result <- rcr(f1, data = testdata, pyobj = TRUE)
  expect_false(reticulate::py_is_null_xptr(result$pyobj))
})


test_that("confint, summary and effect_test work without the Python object", {
  skip_if_no_rcrpy()
  testdata <- readRDS(test_path("testdata.rds"))
  f1 <- SAT ~ Small_Class | White_Asian + Girl +
    Free_Lunch + White_Teacher +
    Teacher_Experience + Masters_Degree
  rcr1 <- rcr(f1, data = testdata, pyobj = TRUE)
  # saved and reloaded, so the Python object is gone
  path <- tempfile(fileext = ".rds")
  saveRDS(rcr1, path)
  rcr2 <- readRDS(path)
  expect_true(reticulate::py_is_null_xptr(rcr2$pyobj))
  # estimated without the Python object
  rcr3 <- rcr(f1, data = testdata, pyobj = FALSE)
  for (citype in c("conservative", "upper", "lower", "Imbens-Manski")) {
    expected <- confint(rcr1, citype = citype, level = 0.9)
    expect_equal(confint(rcr2, citype = citype, level = 0.9), expected)
    expect_equal(confint(rcr3, citype = citype, level = 0.9), expected)
  }
  expect_equal(summary(rcr2)$coefficients, summary(rcr1)$coefficients)
  expect_equal(summary(rcr2)$effect_ci, summary(rcr1)$effect_ci)
  expect_equal(effect_test(rcr2, h0 = 4), effect_test(rcr1, h0 = 4))
  expect_equal(effect_test(rcr3, h0 = 4), effect_test(rcr1, h0 = 4))
})


test_that("effect CIs and tests match the Python results", {
  skip_if_no_rcrpy()
  testdata <- readRDS(test_path("testdata.rds"))
  f1 <- SAT ~ Small_Class | White_Asian + Girl +
    Free_Lunch + White_Teacher +
    Teacher_Experience + Masters_Degree
  rcr1 <- rcr(f1, data = testdata, vceadj = 0.85, pyobj = TRUE)
  for (citype in c("conservative", "upper", "lower", "Imbens-Manski")) {
    expect_equal(
      as.vector(confint(rcr1, "effect", citype = citype, level = 0.9)),
      as.vector(rcr1$pyobj$effect_ci(cilevel = 90, citype = citype))
    )
  }
  for (h0 in c(0, 4, 5.2, 10)) {
    expect_equal(effect_test(rcr1, h0), rcr1$pyobj$test_effect(h0))
  }
  expect_error(effect_test(rcr1, h0 = "a"), "h0 must be a single number")
  expect_error(effect_test(rcr1, h0 = c(1, 2)), "h0 must be a single number")
})
