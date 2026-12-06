skip_if_not_test_profile("unit")

# ============================================================================ #
# TEST FILE: JAGS Formula - design matrices of a fitted formula
# ============================================================================ #
#
# PURPOSE:
#   JAGS_formula_design_matrix() returns the design that prediction multiplies
#   by the coefficients: the fitted model matrix for the fitted rows, the fitted
#   coding of factors for new data, both scales of standardized predictors, and
#   the errors of prediction.
# ============================================================================ #

design_matrix_data <- function(){
  data.frame(
    x = c(1.5, 4, 2.5, 7, 3, 5.5, 6, 2, 8, 4.5, 3.5, 6.5),
    f = factor(rep(c("a", "b", "c"), 4)),
    h = factor(rep(c("u", "v"), each = 6)),
    g = factor(rep(c("g1", "g2", "g3"), each = 4)),
    s = factor(rep(c("s1", "s2"), 6))
  )
}

# '(1 + x | g)' and '(1 + h || g)' are the blocks 'g' and 'g_1' of one
# grouping factor; 'site' is named by hand.
design_matrix_formula <- ~ 1 + x * f + h + (1 + x | g) + (1 + h || g) +
  random(1 | s, name = "site", covariance = "diag")

design_matrix_compile <- function(){
  JAGS_formula(
    formula    = design_matrix_formula,
    parameter  = "mu",
    data       = design_matrix_data(),
    prior_list = list(
      intercept = prior("normal", list(0, 5)),
      x         = prior("normal", list(0, 1)),
      f         = prior_factor("mnormal", list(0, 1), contrast = "meandif"),
      h         = prior_factor("normal", list(0, 1), contrast = "treatment"),
      "x:f"     = prior_factor("mnormal", list(0, 1), contrast = "meandif")
    ),
    prior_random  = prior_random(sd = prior("normal", list(0, 1), list(0, Inf))),
    formula_scale = list(x = TRUE)
  )
}

# a fit object carrying the formula design and scale (no draws are needed for
# the design)
design_matrix_fit <- function(formula_result, posterior = NULL){
  if(is.null(posterior)){
    posterior <- matrix(0, nrow = 1, ncol = 1, dimnames = list(NULL, "mu_intercept"))
  }
  fit <- coda::mcmc(posterior)
  attr(fit, "formula_design") <- list(mu = formula_result$formula_design)
  attr(fit, "formula_scale")  <- list(mu = formula_result$formula_scale)
  fit
}

design_matrix_error <- function(expr){
  tryCatch({
    expr
    NA_character_
  }, error = function(e) conditionMessage(e))
}

test_that("the fitted-scale design of the fitted rows is the fitted model matrix", {

  formula_result <- design_matrix_compile()
  design <- formula_result$formula_design
  fit <- design_matrix_fit(formula_result)

  fixed <- JAGS_formula_design_matrix(fit, "mu")
  expect_identical(class(fixed), c("matrix", "array"))
  expect_identical(typeof(fixed), "double")
  expect_identical(as.vector(fixed), as.vector(unclass(design$model_matrix)))
  expect_identical(rownames(fixed), rownames(design$model_matrix))
  # R's names, in the order of the coefficients
  expect_identical(colnames(fixed), design$raw_column_names)
  expect_identical(
    colnames(fixed),
    c("(Intercept)", "x", "f1", "f2", "hv", "x:f1", "x:f2")
  )
  expect_identical(gsub(":", "__xXx__", colnames(fixed), fixed = TRUE),
                   colnames(design$model_matrix))
  expect_identical(
    JAGS_formula_design_matrix(fit, "mu", data = design_matrix_data()),
    fixed
  )

  # several blocks on one grouping factor and a block named by hand
  block_names <- vapply(design$random_effects, `[[`, character(1), "block_name")
  expect_identical(block_names, c("g", "g_1", "site"))
  for(random_term in design$random_effects){
    block <- JAGS_formula_design_matrix(fit, "mu", block = random_term$block_name)
    expect_identical(as.vector(block), as.vector(unclass(random_term$model_matrix)),
                     info = random_term$block_name)
    expect_identical(colnames(block), random_term$raw_column_names,
                     info = random_term$block_name)
    expect_identical(gsub(":", "__xXx__", colnames(block), fixed = TRUE),
                     random_term$column_names, info = random_term$block_name)
  }
  expect_identical(
    colnames(JAGS_formula_design_matrix(fit, "mu", block = "g_1")),
    c("(Intercept)", "hv")
  )
})

test_that("the design codes new data with the fitted levels, contrasts, and scale", {

  formula_result <- design_matrix_compile()
  fit <- design_matrix_fit(formula_result)
  data <- design_matrix_data()
  fixed <- JAGS_formula_design_matrix(fit, "mu")

  # a factor with only some of the fitted levels, as characters; the grouping
  # factors are not needed
  rows <- c(3, 9, 6)
  new_data <- data.frame(
    x = data$x[rows],
    f = as.character(data$f[rows]),
    h = as.character(data$h[rows])
  )
  new_fixed <- JAGS_formula_design_matrix(fit, "mu", data = new_data)
  expect_identical(unname(new_fixed), unname(fixed[rows, , drop = FALSE]))
  expect_identical(colnames(new_fixed), colnames(fixed))
  expect_identical(
    unname(JAGS_formula_design_matrix(fit, "mu", data = new_data, block = "g")),
    unname(JAGS_formula_design_matrix(fit, "mu", block = "g")[rows, , drop = FALSE])
  )
  expect_identical(
    unname(JAGS_formula_design_matrix(fit, "mu", data = new_data, block = "g_1")),
    unname(JAGS_formula_design_matrix(fit, "mu", block = "g_1")[rows, , drop = FALSE])
  )

  # the meandif contrasts come from the fit
  contrast <- formula_result$formula_design$contrast_matrices$f
  expect_equal(unname(new_fixed[, c("f1", "f2")]),
               unname(contrast[match(new_data$f, formula_result$formula_design$xlevels$f), , drop = FALSE]))
})

test_that("the design of standardized predictors has both scales", {

  formula_result <- design_matrix_compile()
  fit <- design_matrix_fit(formula_result)
  data <- design_matrix_data()
  scale_x <- formula_result$formula_scale$mu_x
  expect_equal(scale_x$mean, mean(data$x))
  expect_equal(scale_x$sd, sd(data$x))
  x_fitted <- (data$x - scale_x$mean) / scale_x$sd
  contrast <- formula_result$formula_design$contrast_matrices$f[as.integer(data$f), ]

  fitted <- JAGS_formula_design_matrix(fit, "mu", scale = "fitted")
  original <- JAGS_formula_design_matrix(fit, "mu", scale = "original")
  expect_identical(colnames(original), colnames(fitted))
  expect_equal(unname(fitted[, "x"]), x_fitted)
  expect_equal(unname(original[, "x"]), data$x)
  expect_equal(unname(original[, c("x:f1", "x:f2")]), unname(data$x * contrast))
  expect_equal(unname(fitted[, c("x:f1", "x:f2")]), unname(x_fitted * contrast))
  expect_identical(original[, c("(Intercept)", "f1", "f2", "hv")],
                   fitted[, c("(Intercept)", "f1", "f2", "hv")])

  # the original-scale coefficients are b_o = A b_s with X_s = X_o A
  transform <- BayesTools:::.bt_formula_unscale_design_transform(
    attr(formula_result$formula_scale, "unscale_design"),
    formula_result$formula_scale,
    "mu"
  )$matrix
  expect_lt(max(abs(original %*% transform - fitted)), 1e-12)

  block_fitted <- JAGS_formula_design_matrix(fit, "mu", block = "g")
  block_original <- JAGS_formula_design_matrix(fit, "mu", block = "g", scale = "original")
  expect_identical(colnames(block_original), c("(Intercept)", "x"))
  expect_equal(unname(block_fitted[, "x"]), x_fitted)
  expect_equal(unname(block_original[, "x"]), data$x)
  # a block without a standardized predictor has one design
  expect_identical(
    JAGS_formula_design_matrix(fit, "mu", block = "g_1", scale = "original"),
    JAGS_formula_design_matrix(fit, "mu", block = "g_1")
  )
})

test_that("the fixed design times the coefficients is the fixed prediction", {

  formula_result <- design_matrix_compile()
  coefficients <- c("mu_intercept", "mu_x", "mu_f[1]", "mu_f[2]", "mu_h",
                    "mu_x__xXx__f[1]", "mu_x__xXx__f[2]")
  posterior <- matrix(
    c(1.0,  0.5, -0.3, 0.2, 0.7,  0.1, -0.4,
      -2.0, 1.5,  0.6, -0.1, -0.2, 0.3, 0.25),
    nrow = 2, byrow = TRUE, dimnames = list(NULL, coefficients)
  )
  fit <- design_matrix_fit(formula_result, posterior)
  new_data <- data.frame(x = c(0.5, 3, 9), f = c("c", "a", "b"), h = c("u", "v", "v"))

  design <- JAGS_formula_design_matrix(fit, "mu", data = new_data)
  prediction <- JAGS_evaluate_formula(
    fit, parameter = "mu", data = new_data,
    prior_list = formula_result$prior_list, formula_target = "fixed"
  )
  expect_equal(unname(design %*% t(posterior)), unname(prediction), tolerance = 1e-12)
})

test_that("the design refuses data as prediction does", {

  formula_result <- design_matrix_compile()
  fit <- design_matrix_fit(formula_result)
  evaluate_error <- function(data){
    design_matrix_error(JAGS_evaluate_formula(
      fit, parameter = "mu", data = data,
      prior_list = formula_result$prior_list, formula_target = "fixed"
    ))
  }
  valid <- data.frame(x = c(1, 2), f = c("a", "b"), h = c("u", "v"))

  # a level the fit did not have
  unseen <- transform(valid, f = c("a", "z"))
  expect_identical(
    design_matrix_error(JAGS_formula_design_matrix(fit, "mu", data = unseen)),
    "Levels specified in the 'f' factor variable do not match the levels used for model specification."
  )
  expect_identical(
    design_matrix_error(JAGS_formula_design_matrix(fit, "mu", data = unseen)),
    evaluate_error(unseen)
  )
  # missing values of a factor and of a continuous predictor
  for(missing in list(transform(valid, f = c("a", NA)), transform(valid, x = c(1, NA)))){
    expect_identical(
      design_matrix_error(JAGS_formula_design_matrix(fit, "mu", data = missing)),
      "Formula predictors contain missing values."
    )
    expect_identical(
      design_matrix_error(JAGS_formula_design_matrix(fit, "mu", data = missing)),
      evaluate_error(missing)
    )
  }
  # a missing predictor
  expect_identical(
    design_matrix_error(JAGS_formula_design_matrix(fit, "mu", data = valid[, c("x", "f")])),
    "The 'h' predictor variable is missing in the data."
  )
  expect_identical(
    design_matrix_error(JAGS_formula_design_matrix(fit, "mu", data = valid[, c("x", "f")])),
    evaluate_error(valid[, c("x", "f")])
  )

  # the block design refuses with the errors of random-effect prediction
  expect_identical(
    design_matrix_error(JAGS_formula_design_matrix(fit, "mu", data = valid[, c("f", "h")], block = "g")),
    "The 'x' predictor needed for random-effect prediction is missing in the data."
  )
  expect_identical(
    design_matrix_error(JAGS_formula_design_matrix(fit, "mu", data = transform(valid, h = c("u", "z")), block = "g_1")),
    "Levels specified in the 'h' factor variable do not match the levels used for model specification."
  )
  expect_identical(
    design_matrix_error(JAGS_formula_design_matrix(fit, "mu", block = "s")),
    "The formula of parameter 'mu' has no random-effect block 's'; its blocks are 'g', 'g_1', 'site'."
  )

  # arguments
  expect_error(JAGS_formula_design_matrix(fit, "mu", scale = "standardized"), "'arg' should be one of")
  expect_error(JAGS_formula_design_matrix(fit, "mu", data = as.list(valid)), "'data' must be a data.frame", fixed = TRUE)
  expect_error(JAGS_formula_design_matrix(fit, "sigma"), "sigma", fixed = TRUE)
  expect_error(JAGS_formula_design_matrix(fit, c("mu", "mu")), "parameter", fixed = TRUE)
})

test_that("a block design needs only the predictors of its own terms", {

  # x[i] of this class selects rows, as data.table does
  registerS3method("[", "bt_test_row_first", function(x, i, j, ..., drop = FALSE){
    plain <- structure(x, class = "data.frame")
    out <- if(nargs() == 2L) plain[i, , drop = FALSE] else plain[i, j, drop = drop]
    if(is.data.frame(out)) class(out) <- class(x)
    out
  })

  formula_result <- design_matrix_compile()
  fit <- design_matrix_fit(formula_result)
  data <- design_matrix_data()

  # 'site' uses no predictor and 'g_1' only h: the standardized x and the
  # factor f of the formula may be absent or of another type
  for(scale in c("fitted", "original")){
    for(block in c("site", "g_1")){
      reference <- JAGS_formula_design_matrix(fit, "mu", data = data, block = block, scale = scale)
      absent <- data[, "h", drop = FALSE]
      wrong_type <- transform(absent, x = "custom annotation", f = 1)
      expect_identical(
        JAGS_formula_design_matrix(fit, "mu", data = absent, block = block, scale = scale),
        reference, info = paste(block, scale)
      )
      expect_identical(
        JAGS_formula_design_matrix(fit, "mu", data = wrong_type, block = block, scale = scale),
        reference, info = paste(block, scale)
      )
    }
    # a data frame whose one-argument subset selects rows (as a data.table's)
    # keeps its rows for a block without predictors
    row_first <- structure(data, class = c("bt_test_row_first", "data.frame"))
    for(block in c("site", "g_1")){
      expect_identical(
        JAGS_formula_design_matrix(fit, "mu", data = row_first, block = block, scale = scale),
        JAGS_formula_design_matrix(fit, "mu", data = data, block = block, scale = scale),
        info = paste(block, scale)
      )
    }
    # a predictor the block uses is still required, with prediction's errors
    expect_identical(
      design_matrix_error(JAGS_formula_design_matrix(fit, "mu", data = data[, c("f", "h")], block = "g", scale = scale)),
      "The 'x' predictor needed for random-effect prediction is missing in the data."
    )
    expect_identical(
      design_matrix_error(JAGS_formula_design_matrix(fit, "mu", data = transform(data, x = "custom annotation"),
                                                     block = "g", scale = scale)),
      "The predictor 'x' was standardized in the fitted model and must be numeric in 'data'."
    )
  }
  expect_identical(
    design_matrix_error(JAGS_predict_formula(fit, "mu", data = transform(data, x = "custom annotation"),
                                             prior_list = formula_result$prior_list,
                                             formula_target = "conditional", blocks = "g")),
    "The predictor 'x' was standardized in the fitted model and must be numeric in 'data'."
  )
})

test_that("prediction reports invalid data before an invalid prior", {

  formula_result <- design_matrix_compile()
  fit <- design_matrix_fit(formula_result)
  prior_list <- formula_result$prior_list
  valid <- data.frame(x = c(1, 2), f = c("a", "b"), h = c("u", "v"))
  evaluate_error <- function(data, prior_list){
    design_matrix_error(JAGS_evaluate_formula(
      fit, parameter = "mu", data = data, prior_list = prior_list, formula_target = "fixed"
    ))
  }

  # a missing predictor before a missing prior
  without_x_prior <- prior_list[names(prior_list) != "mu_x"]
  expect_identical(
    evaluate_error(valid[, c("f", "h")], without_x_prior),
    "The 'x' predictor variable is missing in the data."
  )
  expect_identical(
    evaluate_error(valid, without_x_prior),
    "The prior distribution for the 'x' term is missing in the prior_list."
  )

  # a level the fit did not have before an unsupported prior of a continuous
  # predictor
  discrete_x <- prior_list
  discrete_x$mu_x <- prior("bernoulli", list(0.35))
  attr(discrete_x$mu_x, "parameter") <- "mu"
  expect_identical(
    evaluate_error(transform(valid, f = c("a", "z")), discrete_x),
    "Levels specified in the 'f' factor variable do not match the levels used for model specification."
  )
  expect_identical(
    evaluate_error(valid, discrete_x),
    "Unsupported prior distribution defined for 'x' continuous variable. See '?prior' for details."
  )
})
