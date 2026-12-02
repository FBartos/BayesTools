skip_if_not_test_profile("unit")

test_that("scaled predictors retain original values inside formula expressions", {

  df <- data.frame(x = c(10, 20, 30))
  result <- JAGS_formula(
    ~ 1 + x + expression(x[i]), "mu", df,
    prior_list = list(intercept = prior("normal", list(0, 1)),
                      x = prior("normal", list(0, 1))),
    formula_scale = TRUE
  )
  fit <- coda::mcmc(matrix(c(5, 2), nrow = 1L,
                          dimnames = list(NULL, c("mu_intercept", "mu_x"))))
  attr(fit, "formula_design") <- list(mu = result$formula_design)

  expect_equal(result$data$x, df$x)
  expect_equal(unname(result$data$mu_data_x), as.numeric(scale(df$x)))
  expect_match(result$formula_syntax, "mu_x * mu_data_x[i] + x[i]", fixed = TRUE)
  expected <- unname(5 + 2 * result$data$mu_data_x + result$data$x)
  expect_equal(unname(drop(JAGS_evaluate_formula(fit, parameter = "mu"))), expected)
  expect_equal(unname(drop(JAGS_evaluate_formula(fit, parameter = "mu", data = df))), expected)

  new_data <- data.frame(x = c(15, 35))
  expect_equal(
    unname(drop(JAGS_evaluate_formula(fit, parameter = "mu", data = new_data))),
    5 + 2 * (new_data$x - 20) / 10 + new_data$x
  )
})

test_that("explicit prediction subsets can suppress a fitted intercept", {

  df <- data.frame(x = c(10, 20, 30))
  result <- JAGS_formula(
    ~ 1 + x, "mu", df,
    prior_list = list(intercept = prior("normal", list(0, 1)),
                      x = prior("normal", list(0, 1)))
  )
  fit <- coda::mcmc(matrix(c(5, 2), nrow = 1L,
                          dimnames = list(NULL, c("mu_intercept", "mu_x"))))
  attr(fit, "formula_design") <- list(mu = result$formula_design)
  for(formula in list(~ 0 + x, ~ x - 1)){
    expect_equal(
      unname(drop(JAGS_evaluate_formula(fit, formula = formula, parameter = "mu"))),
      2 * df$x
    )
  }
  expect_equal(
    unname(drop(JAGS_evaluate_formula(fit, formula = ~ 0, parameter = "mu"))),
    rep(0, nrow(df))
  )
  # the log(intercept) flag is the one of the fitted design: an explicit
  # attribute that disagrees with it is refused
  log_formula <- ~ 0 + x
  attr(log_formula, "log(intercept)") <- TRUE
  expect_error(
    JAGS_evaluate_formula(fit, formula = log_formula, parameter = "mu"),
    "does not match the fitted formula for parameter 'mu' (FALSE)",
    fixed = TRUE, class = "BayesTools_formula_transform_unavailable"
  )
  expect_identical(attr(fit, "formula_design")$mu$prior_list, result$prior_list)

  df <- data.frame(group = factor(c("a", "b", "c")))
  result <- JAGS_formula(
    ~ 1 + group, "mu", df,
    prior_list = list(intercept = prior("normal", list(0, 1)),
                      group = prior_factor("normal", list(0, 1), contrast = "treatment"))
  )
  fit <- coda::mcmc(matrix(c(5, 2, -3), nrow = 1L,
                          dimnames = list(NULL, c("mu_intercept", "mu_group[1]", "mu_group[2]"))))
  attr(fit, "formula_design") <- list(mu = result$formula_design)
  expect_equal(
    unname(drop(JAGS_evaluate_formula(fit, formula = ~ 0 + group, parameter = "mu"))),
    c(0, 2, -3)
  )
})

.formula_prediction_data <- function(){
  data.frame(
    x = c(-1, 0, 1, 2),
    id = factor(c("a", "a", "b", "b"), levels = c("a", "b"))
  )
}

.formula_prediction_sd_prior <- function(){
  prior(
    "normal",
    list(mean = 0, sd = 1),
    truncation = list(lower = 0, upper = Inf)
  )
}

.formula_prediction_result <- function(random_effects_compile = NULL,
                                       new_levels = NULL){
  JAGS_formula(
    formula = ~ 1 + x + diag(1 + x | id),
    parameter = "mu",
    data = .formula_prediction_data(),
    prior_list = list(
      intercept = prior("normal", list(0, 1)),
      x = prior("normal", list(0, 1))
    ),
    prior_random = prior_random(
      id = random_block(
        sd = .formula_prediction_sd_prior(),
        monitor = random_monitor(
          latent = FALSE,
          coefficients = TRUE,
          correlation = FALSE
        ),
        new_levels = new_levels
      )
    ),
    random_effects_compile = random_effects_compile
  )
}

.formula_prediction_fit <- function(result){
  posterior <- matrix(
    c(
      10, 1, 2, 3,  0.5, 0.1, -0.5, -0.2,
      20, 2, 2, 3,  0.6, 0.2, -0.6, -0.3
    ),
    nrow = 2,
    byrow = TRUE,
    dimnames = list(NULL, c(
      "mu_intercept",
      "mu_x",
      "mu__xREx__id_intercept",
      "mu__xREx__id_x",
      "mu__xREx__id_xRE_COEFx[1,1]",
      "mu__xREx__id_xRE_COEFx[1,2]",
      "mu__xREx__id_xRE_COEFx[2,1]",
      "mu__xREx__id_xRE_COEFx[2,2]"
    ))
  )
  fit <- coda::mcmc(posterior)
  attr(fit, "formula_design") <- list(mu = result$formula_design)
  fit
}

test_that("conditional target equals fixed target for fixed-only formulas", {

  df <- .formula_prediction_data()
  result <- JAGS_formula(
    formula = ~ 1 + x,
    parameter = "mu",
    data = df,
    prior_list = list(
      intercept = prior("normal", list(0, 1)),
      x = prior("normal", list(0, 1))
    )
  )
  posterior <- matrix(
    c(10, 1, 20, 2),
    nrow = 2,
    byrow = TRUE,
    dimnames = list(NULL, c("mu_intercept", "mu_x"))
  )
  fit <- coda::mcmc(posterior)
  attr(fit, "formula_design") <- list(mu = result$formula_design)

  fixed <- JAGS_evaluate_formula(
    fit = fit,
    parameter = "mu",
    formula_target = "fixed"
  )
  conditional <- JAGS_evaluate_formula(
    fit = fit,
    parameter = "mu",
    formula_target = "conditional"
  )

  expect_equal(conditional, fixed)
})

test_that("conditional random components do not subtract unequal fixed means", {

  df <- .formula_prediction_data()
  df$offset <- c(.2, .3, .4, .5)
  for(mode in c("noncentered", "mean_centered")){
    result <- JAGS_formula(
      ~ 1 + x + expression(offset[i]) + diag(1 | id), "mu", df,
      prior_list = list(intercept = prior("normal", list(0, 1)),
                        x = prior("normal", list(0, 1))),
      prior_random = prior_random(id = random_block(
        sd = .formula_prediction_sd_prior(), parameterization = mode,
        monitor = random_monitor(latent = TRUE, coefficients = FALSE)
      ))
    )
    term <- result$formula_design$random_effects[[1L]]
    latent_names <- as.vector(.bt_random_effect_latent_names(
      term, term$n_groups, term$n_columns
    ))
    posterior <- cbind(c(1, 2), c(1, .7), c(.5, .5), c(.2, .3), c(-.4, -.6))
    colnames(posterior) <- c("mu_intercept", "mu_x", term$sd_parameter_names,
                            latent_names)
    fit <- coda::mcmc(posterior)
    attr(fit, "formula_design") <- list(mu = result$formula_design)

    base <- cbind(1 + df$x, 2 + .7 * df$x)
    random <- cbind(.5 * c(.2, .2, -.4, -.4), .5 * c(.3, .3, -.6, -.6))
    offset <- matrix(df$offset, nrow = nrow(df), ncol = nrow(posterior))
    prediction <- JAGS_predict_formula(fit, "mu", components = TRUE)
    expect_identical(unname(prediction$random), random)
    expect_identical(prediction$random[1L, ], prediction$random[2L, ])
    expect_identical(unname(prediction$mean), base + offset)
    # Preserve the historical evaluator's fixed, then random, then expression
    # addition order, even when fixed + random cannot reconstruct components.
    expect_identical(unname(prediction$value), (base + random) + offset)
    expect_identical(prediction$value,
      JAGS_evaluate_formula(fit, parameter = "mu", formula_target = "conditional"))
    expect_identical(prediction$components,
      list(fixed = prediction$mean, random = prediction$random))
    expect_false(identical(prediction$value - prediction$mean, prediction$random))

    rows <- c(4L, 2L, 2L)
    mapped <- JAGS_predict_formula(fit, "mu", data = df[rows, ], fitted_rows = rows)
    expect_identical(unname(mapped$random), random[rows, , drop = FALSE])
    expect_identical(unname(mapped$value), ((base + random) + offset)[rows, , drop = FALSE])
  }
})

test_that("log(intercept) is preserved when random effects are stripped for prediction", {

  df <- .formula_prediction_data()
  formula <- ~ 1 + x + diag(1 | id)
  attr(formula, "log(intercept)") <- TRUE
  result <- JAGS_formula(
    formula = formula,
    parameter = "mu",
    data = df,
    prior_list = list(
      intercept = prior("gamma", list(2, 1)),
      x = prior("normal", list(0, 1))
    ),
    prior_random = prior_random(
      id = random_block(
        sd = .formula_prediction_sd_prior(),
        monitor = random_monitor(
          latent = FALSE,
          coefficients = TRUE,
          correlation = FALSE
        )
      )
    )
  )
  expect_true(isTRUE(result$formula_design$log_intercept))
  stripped <- .bt_fixed_formula(formula)
  expect_true(isTRUE(attr(stripped, "log(intercept)")))
  expect_false(.has_random_effects(stripped))
  expect_null(attr(stripped, "random_terms", exact = TRUE))

  term <- result$formula_design$random_effects[[1L]]
  coefficient_names <- as.vector(.bt_random_effect_coefficient_names(
    term,
    term$n_groups,
    term$n_columns
  ))
  posterior <- cbind(
    c(2, 4),
    c(0.5, 1),
    c(1, 1),
    c(0.1, 0.3),
    c(-0.2, -0.4)
  )
  colnames(posterior) <- c(
    "mu_intercept",
    "mu_x",
    term$sd_parameter_names,
    coefficient_names
  )
  fit <- coda::mcmc(posterior)
  attr(fit, "formula_design") <- list(mu = result$formula_design)

  expected_fixed <- cbind(log(2) + 0.5 * df$x, log(4) + 1 * df$x)
  expected_random <- cbind(
    c(0.1, 0.1, -0.2, -0.2),
    c(0.3, 0.3, -0.4, -0.4)
  )

  # formula_target = "fixed" always strips bars; nobars() must not drop log().
  fixed <- JAGS_evaluate_formula(fit, parameter = "mu", formula_target = "fixed")
  expect_equal(unname(fixed), expected_fixed, tolerance = 1e-12)

  conditional <- JAGS_evaluate_formula(
    fit,
    parameter = "mu",
    formula_target = "conditional"
  )
  expect_equal(unname(conditional), expected_fixed + expected_random, tolerance = 1e-12)

  predicted <- JAGS_predict_formula(fit, "mu", components = TRUE)
  expect_equal(unname(predicted$mean), expected_fixed, tolerance = 1e-12)
  expect_equal(unname(predicted$random), expected_random, tolerance = 1e-12)
  expect_equal(unname(predicted$value), expected_fixed + expected_random, tolerance = 1e-12)
})

test_that("formula prediction validates parameter names and seeds", {
  result <- .formula_prediction_result()
  fit <- .formula_prediction_fit(result)

  expect_error(
    JAGS_evaluate_formula(fit, parameter = NA_character_),
    "'parameter' argument cannot contain NA/NaN values",
    fixed = TRUE
  )
  expect_error(
    JAGS_predict_formula(fit, parameter = "mu", seed = .Machine$integer.max + 1),
    "'seed' must be equal or lower than",
    fixed = TRUE
  )
})

test_that("formula replay rejects unversioned source-data metadata", {
  result <- .formula_prediction_result()
  fit <- .formula_prediction_fit(result)
  expect_identical(result$formula_design$schema_version, 7L)
  expect_identical(
    result$formula_design$stored_data_scale,
    c(
      source_data = "original",
      expression_data = "original",
      model_frame = "model",
      model_matrix = "model"
    )
  )
  legacy_design <- result$formula_design
  legacy_design$schema_version <- NULL
  legacy_design$stored_data_scale <- NULL
  legacy_design$source_data <- NULL
  attr(fit, "formula_design") <- list(mu = legacy_design)

  expect_false(is.null(legacy_design$model_frame))
  expect_error(
    JAGS_evaluate_formula(
      fit,
      parameter = "mu",
      formula_target = "fixed"
    ),
    paste0(
      "JAGS_evaluate_formula() cannot replay this fitted formula because its ",
      "versioned original-scale source data metadata are missing or unsupported. ",
      "Refit the model with this version of BayesTools."
    ),
    fixed = TRUE,
    class = "BayesTools_refit_required"
  )
  expect_error(
    BayesTools:::.bt_JAGS_bridge_formula_context(
      fit = fit,
      formula_list = NULL,
      formula_data_list = NULL,
      formula_prior_list = NULL,
      formula_scale_list = NULL,
      formula_random_prior_list = NULL
    ),
    paste0(
      "JAGS_bridgesampling() cannot replay this fitted formula because its ",
      "versioned original-scale source data metadata are missing or unsupported. ",
      "Refit the model with this version of BayesTools."
    ),
    fixed = TRUE,
    class = "BayesTools_refit_required"
  )
})

test_that("formula prediction rejects ambiguous posterior column names", {
  result <- .formula_prediction_result()
  fit <- .formula_prediction_fit(result)
  posterior <- as.matrix(fit)
  coefficient_name <- "mu__xREx__id_xRE_COEFx[1,1]"
  duplicate <- posterior[, coefficient_name, drop = FALSE] + 100
  colnames(duplicate) <- coefficient_name
  duplicate_fit <- coda::mcmc(cbind(duplicate, posterior))
  attr(duplicate_fit, "formula_design") <- list(mu = result$formula_design)

  expect_error(
    JAGS_evaluate_formula(
      fit = duplicate_fit,
      parameter = "mu",
      formula_target = "conditional"
    ),
    paste0(
      "Posterior samples used by JAGS_evaluate_formula() must have unique ",
      "column names. Duplicated column(s): '", coefficient_name, "'."
    ),
    fixed = TRUE
  )

  incomplete_fit <- fit
  colnames(incomplete_fit)[1L] <- ""
  expect_error(
    JAGS_evaluate_formula(
      fit = incomplete_fit,
      parameter = "mu",
      formula_target = "conditional"
    ),
    "Posterior samples used by JAGS_evaluate_formula() must have non-empty column names.",
    fixed = TRUE
  )
})

test_that("formula design metadata preserves scaling during prediction", {

  df <- data.frame(
    x = c(10, 20, 30),
    id = factor(c("a", "b", "a"), levels = c("a", "b"))
  )
  fixed_result <- JAGS_formula(
    formula = ~ 1 + x,
    parameter = "mu",
    data = df,
    prior_list = list(
      intercept = prior("normal", list(0, 1)),
      x = prior("normal", list(0, 1))
    ),
    formula_scale = list(x = TRUE)
  )
  fixed_posterior <- matrix(
    c(1, 2),
    nrow = 1,
    dimnames = list(NULL, c("mu_intercept", "mu_x"))
  )
  fixed_fit <- coda::mcmc(fixed_posterior)
  attr(fixed_fit, "formula_design") <- list(mu = fixed_result$formula_design)

  scaled_x <- as.numeric(scale(df$x))
  fixed_prediction <- JAGS_evaluate_formula(
    fit = fixed_fit,
    parameter = "mu",
    formula_target = "fixed"
  )
  expect_equal(unname(drop(fixed_prediction)), 1 + 2 * scaled_x)

  random_result <- JAGS_formula(
    formula = ~ 1 + x + diag(0 + x | id),
    parameter = "mu",
    data = df,
    prior_list = list(
      intercept = prior("normal", list(0, 1)),
      x = prior("normal", list(0, 1))
    ),
    formula_scale = list(x = TRUE),
    prior_random = prior_random(
      id = random_block(
        sd = .formula_prediction_sd_prior(),
        monitor = random_monitor(
          latent = FALSE,
          coefficients = TRUE,
          correlation = FALSE
        )
      )
    )
  )
  random_term <- random_result$formula_design$random_effects[[1L]]
  coefficient_names <- as.vector(BayesTools:::.bt_random_effect_coefficient_names(
    random_term,
    n_groups = random_term$n_groups,
    n_columns = random_term$n_columns
  ))
  random_posterior <- matrix(
    c(1, 2, 0.5, -0.25),
    nrow = 1,
    dimnames = list(
      NULL,
      c("mu_intercept", "mu_x", coefficient_names)
    )
  )
  random_fit <- coda::mcmc(random_posterior)
  attr(random_fit, "formula_design") <- list(mu = random_result$formula_design)

  conditional_prediction <- JAGS_evaluate_formula(
    fit = random_fit,
    parameter = "mu",
    formula_target = "conditional"
  )
  expect_equal(
    unname(drop(conditional_prediction)),
    1 + 2 * scaled_x + c(0.5, -0.25, 0.5) * scaled_x
  )
})

test_that("a NULL formula_target stops on every fit with random effects", {

  result <- .formula_prediction_result()
  fit <- .formula_prediction_fit(result)
  df <- .formula_prediction_data()
  random_message <- paste0(
    "The fitted formula for parameter 'mu' includes random effects, so ",
    "JAGS_evaluate_formula() needs an explicit 'formula_target': 'fixed' ",
    "(fixed effects only) or 'conditional' (fixed effects plus random-effect ",
    "contributions). Use JAGS_predict_formula() for formula_target = 'marginal'."
  )

  # the replayed fitted formula, a fixed-only formula, and a formula listing
  # the random-effect terms all need the target
  expect_error(
    JAGS_evaluate_formula(fit = fit, parameter = "mu"),
    random_message,
    fixed = TRUE
  )
  for(formula in list(~ 1 + x, ~ 1 + x + diag(1 + x | id))){
    expect_error(
      JAGS_evaluate_formula(
        fit        = fit,
        formula    = formula,
        parameter  = "mu",
        data       = df,
        prior_list = result$prior_list
      ),
      random_message,
      fixed = TRUE
    )
  }
  expect_equal(
    JAGS_evaluate_formula(
      fit            = fit,
      formula        = ~ 1 + x + diag(1 + x | id),
      parameter      = "mu",
      data           = df,
      prior_list     = result$prior_list,
      formula_target = "conditional"
    ),
    JAGS_evaluate_formula(fit = fit, parameter = "mu", formula_target = "conditional")
  )

  # blocks compiled as marginalized are random effects too
  marginal_result <- .formula_prediction_result(
    random_effects_compile = random_effects_compile(marginalized = "id")
  )
  marginal_fit <- coda::mcmc(matrix(
    c(10, 1, 2, 3), nrow = 1,
    dimnames = list(NULL, c("mu_intercept", "mu_x", "mu__xREx__id_intercept", "mu__xREx__id_x"))
  ))
  attr(marginal_fit, "formula_design") <- list(mu = marginal_result$formula_design)
  expect_error(
    JAGS_evaluate_formula(fit = marginal_fit, parameter = "mu"),
    random_message,
    fixed = TRUE
  )

  # fits without random effects evaluate the fixed formula
  fixed_result <- JAGS_formula(
    ~ 1 + x, "mu", df,
    prior_list = list(intercept = prior("normal", list(0, 1)),
                      x = prior("normal", list(0, 1)))
  )
  fixed_fit <- coda::mcmc(matrix(
    c(10, 1, 20, 2), nrow = 2, byrow = TRUE,
    dimnames = list(NULL, c("mu_intercept", "mu_x"))
  ))
  attr(fixed_fit, "formula_design") <- list(mu = fixed_result$formula_design)
  expect_equal(
    JAGS_evaluate_formula(fit = fixed_fit, parameter = "mu"),
    JAGS_evaluate_formula(fit = fixed_fit, parameter = "mu", formula_target = "fixed")
  )
})

test_that("formula_target fixed and conditional preserve explicit semantics", {

  result <- .formula_prediction_result()
  fit <- .formula_prediction_fit(result)
  df <- .formula_prediction_data()

  expect_error(
    JAGS_evaluate_formula(
      fit = fit,
      formula = ~ 1 + x,
      parameter = "mu",
      data = df,
      prior_list = result$prior_list
    ),
    "needs an explicit 'formula_target'",
    fixed = TRUE
  )

  fixed <- JAGS_evaluate_formula(
    fit = fit,
    parameter = "mu",
    formula_target = "fixed"
  )
  expect_equal(
    unname(fixed),
    cbind(10 + df$x, 20 + 2 * df$x)
  )

  conditional <- JAGS_evaluate_formula(
    fit = fit,
    parameter = "mu",
    formula_target = "conditional"
  )
  expect_equal(
    unname(conditional),
    cbind(
      c(9.4, 10.5, 10.3, 11.1),
      c(18.4, 20.6, 21.1, 22.8)
    )
  )

  default_prediction <- JAGS_predict_formula(
    fit = fit,
    parameter = "mu"
  )
  expect_equal(default_prediction$value, conditional)
  expect_equal(default_prediction$mean, fixed)
  expect_equal(default_prediction$random, conditional - fixed)

  expect_error(
    JAGS_evaluate_formula(
      fit = fit,
      parameter = "mu",
      formula_target = "fixed",
      new_levels = "zero"
    ),
    "'new_levels' can be used only",
    fixed = TRUE
  )
})

test_that("random-effect prediction reads the block's predictors only from the data", {

  # The fitted design keeps no environment of the code that built it: a
  # predictor missing from the prediction data is reported instead of being
  # taken from where the formula was written (this test's local 'x').
  result <- JAGS_formula(
    formula = ~ 1 + diag(1 + x | id),
    parameter = "mu",
    data = .formula_prediction_data(),
    prior_list = list(intercept = prior("normal", list(0, 1))),
    prior_random = prior_random(
      id = random_block(
        sd = .formula_prediction_sd_prior(),
        monitor = random_monitor(latent = FALSE, coefficients = TRUE, correlation = FALSE)
      )
    )
  )
  posterior <- matrix(
    c(10, 1, 2, 0.5, 0.1, -0.5, -0.2),
    nrow = 1,
    dimnames = list(NULL, c(
      "mu_intercept",
      "mu__xREx__id_intercept",
      "mu__xREx__id_x",
      "mu__xREx__id_xRE_COEFx[1,1]",
      "mu__xREx__id_xRE_COEFx[1,2]",
      "mu__xREx__id_xRE_COEFx[2,1]",
      "mu__xREx__id_xRE_COEFx[2,2]"
    ))
  )
  fit <- coda::mcmc(posterior)
  attr(fit, "formula_design") <- list(mu = result$formula_design)
  x <- c(100, 200)
  new_data <- data.frame(id = factor(c("a", "b"), levels = c("a", "b")))

  expect_error(
    JAGS_evaluate_formula(
      fit = fit,
      parameter = "mu",
      data = new_data,
      formula_target = "conditional"
    ),
    "The 'x' predictor needed for random-effect prediction is missing in the data.",
    fixed = TRUE
  )
  new_data$x <- c(1, 2)
  expect_equal(
    unname(JAGS_evaluate_formula(
      fit = fit,
      parameter = "mu",
      data = new_data,
      formula_target = "conditional"
    )),
    matrix(c(10 + 0.5 + 0.1 * 1, 10 - 0.5 - 0.2 * 2), ncol = 1)
  )
})

test_that("conditional target handles new levels by explicit policy", {

  result <- .formula_prediction_result()
  fit <- .formula_prediction_fit(result)
  new_data <- data.frame(
    x = c(0, 1, 2),
    id = factor(c("a", "c", "c"), levels = c("a", "b", "c"))
  )

  expect_error(
    JAGS_evaluate_formula(
      fit = fit,
      parameter = "mu",
      data = new_data,
      formula_target = "conditional"
    ),
    "New random-effect level",
    fixed = TRUE
  )

  zero <- JAGS_evaluate_formula(
    fit = fit,
    parameter = "mu",
    data = new_data,
    formula_target = "conditional",
    new_levels = "zero"
  )
  expect_equal(
    unname(zero),
    cbind(c(10.5, 11, 12), c(20.6, 22, 24))
  )

  repeated_new <- data.frame(
    x = c(0, 1, 2),
    id = factor(c("c", "c", "c"), levels = c("a", "b", "c"))
  )
  fixed <- JAGS_evaluate_formula(
    fit = fit,
    parameter = "mu",
    data = repeated_new,
    formula_target = "fixed"
  )
  set.seed(123)
  sampled <- JAGS_evaluate_formula(
    fit = fit,
    parameter = "mu",
    data = repeated_new,
    formula_target = "conditional",
    new_levels = "sample"
  )
  sampled_rng <- .Random.seed
  set.seed(123)
  prediction <- JAGS_predict_formula(
    fit = fit,
    parameter = "mu",
    data = repeated_new,
    formula_target = "conditional",
    new_levels = "sample"
  )
  expect_identical(prediction$value, sampled)
  expect_identical(.Random.seed, sampled_rng)
  random <- sampled - fixed
  expect_equal(
    unname(random[3, ] - random[2, ]),
    unname(random[2, ] - random[1, ]),
    tolerance = 1e-12
  )
})

test_that("new-level sampling rejects invalid ordinary SD draws", {

  result <- .formula_prediction_result()
  random_term <- result$formula_design$random_effects[[1L]]
  posterior <- as.matrix(.formula_prediction_fit(result))
  sample_contribution <- function(posterior){
    BayesTools:::.bt_random_effect_group_contribution_sample(
      random_term = random_term,
      model_matrix = random_term$model_matrix,
      group_map = random_term$group_map,
      posterior = posterior,
      prior_list = result$prior_list,
      source_data = .formula_prediction_data()
    )
  }

  for(invalid_value in c(-1, NA_real_, Inf)){
    invalid_posterior <- posterior
    invalid_posterior[1L, random_term$sd_parameter_names[1L]] <- invalid_value
    expect_error(
      sample_contribution(invalid_posterior),
      paste0(
        "Random-effect prediction SD draws for block '",
        random_term$block_name,
        "' must be finite and non-negative."
      ),
      fixed = TRUE
    )
  }
})

test_that("one-column unstructured blocks sample without correlation state", {

  df <- .formula_prediction_data()
  result <- JAGS_formula(
    formula = ~ 1 + (1 | id),
    parameter = "mu",
    data = df,
    prior_list = list(
      intercept = prior("normal", list(0, 1))
    ),
    prior_random = prior_random(
      id = random_block(sd = .formula_prediction_sd_prior())
    )
  )
  random_term <- result$formula_design$random_effects[[1L]]
  posterior <- matrix(
    c(0.5, 0.7),
    ncol = 1L,
    dimnames = list(NULL, random_term$sd_parameter_names[[1L]])
  )
  sample_contribution <- function(){
    .bt_random_effect_group_contribution_sample(
      random_term = random_term,
      model_matrix = random_term$model_matrix,
      group_map = random_term$group_map,
      posterior = posterior,
      prior_list = result$prior_list,
      source_data = df
    )
  }
  independent_contribution <- function(){
    .bt_random_effect_group_contribution_sample_independent(
      model_matrix = random_term$model_matrix,
      group_map = random_term$group_map,
      rows = seq_len(nrow(df)),
      posterior = posterior,
      column_scale_draws = posterior
    )
  }

  set.seed(42)
  actual <- sample_contribution()
  set.seed(42)
  expected <- independent_contribution()

  expect_identical(actual, expected)
})

test_that("one-column row-indexed blocks sample without correlation state", {

  df <- .formula_prediction_data()
  result <- JAGS_formula(
    formula = ~ 1 + (1 | id),
    parameter = "mu",
    data = df,
    prior_list = list(
      intercept = prior("normal", list(0, 1))
    ),
    prior_random = prior_random(
      id = random_block(
        sd_source = random_sd_source("tau", shape = "row")
      )
    )
  )
  random_term <- result$formula_design$random_effects[[1L]]
  posterior <- matrix(
    0,
    nrow = 2L,
    ncol = 1L,
    dimnames = list(NULL, "mu_intercept")
  )
  source_draws <- matrix(
    seq_len(nrow(posterior) * nrow(df)) / 10,
    nrow = nrow(posterior),
    ncol = nrow(df)
  )
  allocation <- c(0.5, 0.75)
  testthat::local_mocked_bindings(
    .bt_random_effect_row_indexed_source_draws = function(...){
      source_draws
    },
    .bt_random_effect_row_indexed_allocation_draws = function(...){
      allocation
    },
    .bt_random_effect_row_indexed_column_allocation_draws = function(...){
      NULL
    },
    .package = "BayesTools"
  )
  sample_contribution <- function(){
    .bt_random_effect_group_contribution_sample(
      random_term = random_term,
      model_matrix = random_term$model_matrix,
      group_map = random_term$group_map,
      posterior = posterior,
      prior_list = result$prior_list,
      source_data = df
    )
  }
  independent_contribution <- function(){
    .bt_random_effect_group_contribution_sample_independent(
      model_matrix = random_term$model_matrix,
      group_map = random_term$group_map,
      rows = seq_len(nrow(df)),
      posterior = posterior,
      row_scale_draws = source_draws,
      draw_scale = allocation
    )
  }

  set.seed(42)
  actual <- sample_contribution()
  set.seed(42)
  expected <- independent_contribution()

  expect_identical(actual, expected)
})

test_that("row-indexed new-level sampling rejects invalid scale draws", {

  df <- .formula_prediction_data()
  fixed_priors <- list(intercept = prior("normal", list(0, 1)))
  row_result <- JAGS_formula(
    formula = ~ 1 + random(1 | id, name = "id", covariance = "diag"),
    parameter = "mu",
    data = df,
    prior_list = fixed_priors,
    prior_random = prior_random(
      id = random_block(
        sd_source = random_sd_source("tau", shape = "row")
      )
    )
  )
  column_result <- JAGS_formula(
    formula = ~ 1 + random(1 + x | id, name = "id", covariance = "diag"),
    parameter = "mu",
    data = df,
    prior_list = fixed_priors,
    prior_random = prior_random(
      allocation = random_variance_allocation(name = "allocation",
        terms = "id",
        target = "sd_component",
        sd_source = random_sd_source("tau", shape = "row"),
        weights = prior("dirichlet", list(alpha = c(1, 1)))
      )
    )
  )
  posterior <- matrix(
    0,
    nrow = 2L,
    ncol = 1L,
    dimnames = list(NULL, "mu_intercept")
  )
  mock_draws <- new.env(parent = emptyenv())
  mock_draws$source <- matrix(1, nrow = nrow(posterior), ncol = nrow(df))
  mock_draws$allocation <- rep(1, nrow(posterior))
  mock_draws$column_allocation <- NULL
  testthat::local_mocked_bindings(
    .bt_random_effect_row_indexed_source_draws = function(...){
      mock_draws$source
    },
    .bt_random_effect_row_indexed_allocation_draws = function(...){
      mock_draws$allocation
    },
    .bt_random_effect_row_indexed_column_allocation_draws = function(...){
      mock_draws$column_allocation
    },
    .package = "BayesTools"
  )
  sample_contribution <- function(result){
    random_term <- result$formula_design$random_effects[[1L]]
    BayesTools:::.bt_random_effect_group_contribution_sample(
      random_term = random_term,
      model_matrix = random_term$model_matrix,
      group_map = random_term$group_map,
      posterior = posterior,
      prior_list = result$prior_list,
      source_data = df
    )
  }
  expected_error <- function(label, random_term){
    paste0(
      "Random-effect prediction ",
      label,
      " draws for block '",
      random_term$block_name,
      "' must be finite and non-negative."
    )
  }
  invalid_values <- c(-1, NA_real_, Inf)
  row_term <- row_result$formula_design$random_effects[[1L]]

  for(invalid_value in invalid_values){
    mock_draws$source[,] <- 1
    mock_draws$source[1L, 1L] <- invalid_value
    expect_error(
      sample_contribution(row_result),
      expected_error("row-indexed SD source", row_term),
      fixed = TRUE
    )
  }

  mock_draws$source[,] <- 1
  for(invalid_value in invalid_values){
    mock_draws$allocation[] <- 1
    mock_draws$allocation[1L] <- invalid_value
    expect_error(
      sample_contribution(row_result),
      expected_error("row-indexed SD allocation", row_term),
      fixed = TRUE
    )
  }

  mock_draws$allocation[] <- 1
  mock_draws$column_allocation <- matrix(
    1,
    nrow = nrow(posterior),
    ncol = ncol(column_result$formula_design$random_effects[[1L]]$model_matrix)
  )
  column_term <- column_result$formula_design$random_effects[[1L]]
  for(invalid_value in invalid_values){
    mock_draws$column_allocation[,] <- 1
    mock_draws$column_allocation[1L, 1L] <- invalid_value
    expect_error(
      sample_contribution(column_result),
      expected_error("row-indexed column SD allocation", column_term),
      fixed = TRUE
    )
  }
})

test_that("posterior-indexed row sources require explicit fitted-row identity", {

  df <- .formula_prediction_data()
  result <- JAGS_formula(
    formula = ~ 1 + random(1 | id, name = "id", covariance = "diag"),
    parameter = "mu",
    data = df,
    prior_list = list(intercept = prior("normal", list(0, 1))),
    prior_random = prior_random(
      id = random_block(
        sd_source = random_sd_source("tau", shape = "row")
      )
    )
  )
  random_term <- result$formula_design$random_effects[[1L]]
  latent_names <- as.vector(BayesTools:::.bt_random_effect_latent_names(
    random_term = random_term,
    n_groups = random_term$n_groups,
    n_columns = random_term$n_columns
  ))
  posterior <- matrix(
    c(0, 2, 4, 6, 8, 1, 3),
    nrow = 1L,
    dimnames = list(NULL, c(
      "mu_intercept",
      paste0("tau[", seq_len(nrow(df)), "]"),
      latent_names
    ))
  )
  fit <- coda::mcmc(posterior)
  attr(fit, "formula_design") <- list(mu = result$formula_design)
  reordered_data <- df[c(4, 2, 2), , drop = FALSE]

  expect_error(
    JAGS_evaluate_formula(
      fit = fit,
      parameter = "mu",
      data = reordered_data,
      prior_list = result$prior_list,
      formula_target = "conditional"
    ),
    "requires an explicit 'fitted_rows' mapping",
    fixed = TRUE
  )
  prediction <- JAGS_evaluate_formula(
    fit = fit,
    parameter = "mu",
    data = reordered_data,
    prior_list = result$prior_list,
    formula_target = "conditional",
    fitted_rows = c(4, 2, 2)
  )
  expect_equal(unname(drop(prediction)), c(24, 4, 4), tolerance = 1e-12)
  structured_prediction <- JAGS_predict_formula(
    fit = fit,
    parameter = "mu",
    data = reordered_data,
    prior_list = result$prior_list,
    formula_target = "conditional",
    fitted_rows = c(4, 2, 2)
  )
  expect_equal(
    unname(drop(structured_prediction$value)),
    unname(drop(prediction)),
    tolerance = 1e-12
  )
  marginal_prediction <- JAGS_predict_formula(
    fit = fit,
    parameter = "mu",
    data = reordered_data,
    prior_list = result$prior_list,
    formula_target = "marginal",
    marginal_method = "covariance",
    fitted_rows = c(4, 2, 2)
  )
  expect_equal(
    unname(marginal_prediction$vcov$samples[1L, , ]),
    matrix(c(
      64, 0, 0,
      0, 16, 16,
      0, 16, 16
    ), nrow = 3L, byrow = TRUE)
  )

  expect_error(
    JAGS_evaluate_formula(
      fit = fit,
      parameter = "mu",
      data = reordered_data[1, , drop = FALSE],
      prior_list = result$prior_list,
      formula_target = "conditional",
      fitted_rows = 5L
    ),
    "equal or lower than 4",
    fixed = TRUE
  )
  expect_error(
    JAGS_evaluate_formula(
      fit = fit,
      parameter = "mu",
      data = reordered_data,
      prior_list = result$prior_list,
      formula_target = "conditional",
      fitted_rows = c(4L, 2L)
    ),
    "must have length '3'",
    fixed = TRUE
  )
  expect_error(
    JAGS_evaluate_formula(
      fit = fit,
      parameter = "mu",
      data = reordered_data,
      prior_list = result$prior_list,
      formula_target = "conditional",
      fitted_rows = c(4, 2, 1.5)
    ),
    "must be an integer vector",
    fixed = TRUE
  )
  expect_error(
    JAGS_evaluate_formula(
      fit = fit,
      parameter = "mu",
      formula_target = "conditional",
      fitted_rows = seq_len(nrow(df))
    ),
    "'fitted_rows' can be supplied only with 'data'",
    fixed = TRUE
  )
  new_data <- data.frame(
    id = factor("new", levels = c("a", "b", "new"))
  )
  # a new level that is sampled needs the SD of its row, which a posterior-indexed
  # source does not have; a new level set to zero does not use the source
  expect_error(
    JAGS_evaluate_formula(
      fit = fit,
      parameter = "mu",
      data = new_data,
      prior_list = result$prior_list,
      formula_target = "conditional",
      new_levels = "sample",
      fitted_rows = 1L
    ),
    "cannot evaluate new observation rows",
    fixed = TRUE
  )
  expect_equal(
    unname(drop(JAGS_evaluate_formula(
      fit = fit,
      parameter = "mu",
      data = new_data,
      prior_list = result$prior_list,
      formula_target = "conditional",
      new_levels = "zero",
      fitted_rows = 1L
    ))),
    0
  )
})

test_that("structured new-level sampling uses only requested column subsets", {

  factor_levels <- sprintf("level_%03d", seq_len(113L))
  group_levels  <- sprintf("group_%02d", seq_len(17L))
  df <- data.frame(
    f = factor(factor_levels, levels = factor_levels),
    id = factor(rep(group_levels, length.out = length(factor_levels)),
                levels = group_levels)
  )
  sd_prior <- prior(
    "normal",
    list(mean = 0, sd = 1),
    truncation = list(lower = 0, upper = Inf)
  )
  result <- JAGS_formula(
    formula = ~ 1 + cs(f | id),
    parameter = "mu",
    data = df,
    prior_list = list(intercept = prior("normal", list(0, 1))),
    prior_random = prior_random(
      id = random_block(
        sd = sd_prior,
        cor = prior("normal", list(0, 0.5))
      )
    )
  )
  random_term <- result$formula_design$random_effects[[1L]]
  sd_name     <- unique(random_term$sd_parameter_names)
  rho_name    <- random_term$correlation$rho_name
  posterior <- cbind(
    mu_intercept = c(10, 20),
    sd = c(2, 3),
    rho = c(-0.005, 0.4)
  )
  colnames(posterior)[2:3] <- c(sd_name, rho_name)
  fit <- coda::mcmc(posterior)
  attr(fit, "formula_design") <- list(mu = result$formula_design)

  new_data <- data.frame(
    f = factor(
      factor_levels[c(2L, 113L, 2L, 50L, 113L)],
      levels = factor_levels
    ),
    id = factor(
      c("new_1", "new_1", "new_1", "new_2", "new_2"),
      levels = c(group_levels, "new_1", "new_2")
    )
  )

  subset_cholesky <- BayesTools:::.bt_random_effect_structured_subset_cholesky
  prediction_subset_transform <-
    BayesTools:::.bt_random_effect_prediction_structured_subset_transform
  requested_columns <- list()
  testthat::local_mocked_bindings(
    .bt_random_effect_marginal_covariance_correlation_draws = function(...){
      stop("global correlation materialized", call. = FALSE)
    },
    .bt_random_effect_prediction_structured_subset_transform = function(
        structure, columns, latent, rho, coordinates, context = NULL){

      requested_columns[[length(requested_columns) + 1L]] <<- columns
      prediction_subset_transform(
        structure = structure,
        columns = columns,
        latent = latent,
        rho = rho,
        coordinates = coordinates,
        context = context
      )
    },
    .package = "BayesTools"
  )

  set.seed(812)
  prediction <- JAGS_evaluate_formula(
    fit = fit,
    parameter = "mu",
    data = new_data,
    prior_list = result$prior_list,
    formula_target = "conditional",
    new_levels = "sample"
  )

  set.seed(812)
  expected_random <- matrix(0, nrow = nrow(new_data), ncol = nrow(posterior))
  for(draw in seq_len(nrow(posterior))){
    L_1 <- subset_cholesky(
      structure = "cs",
      columns = c(2L, 113L),
      rho = posterior[draw, rho_name],
      global_n_columns = length(factor_levels),
      column_coordinates = seq_along(factor_levels)
    )
    effect_1 <- drop(L_1 %*% stats::rnorm(2L)) * posterior[draw, sd_name]
    expected_random[1:3, draw] <- effect_1[c(1L, 2L, 1L)]

    L_2 <- subset_cholesky(
      structure = "cs",
      columns = c(50L, 113L),
      rho = posterior[draw, rho_name],
      global_n_columns = length(factor_levels),
      column_coordinates = seq_along(factor_levels)
    )
    effect_2 <- drop(L_2 %*% stats::rnorm(2L)) * posterior[draw, sd_name]
    expected_random[4:5, draw] <- effect_2
  }
  expected <- expected_random + matrix(
    posterior[, "mu_intercept"],
    nrow = nrow(new_data),
    ncol = nrow(posterior),
    byrow = TRUE
  )

  expect_equal(unname(prediction), unname(expected), tolerance = 1e-12)
  expect_equal(
    requested_columns,
    rep(list(c(2L, 113L), c(50L, 113L)), nrow(posterior))
  )
  expect_lt(max(lengths(requested_columns)), length(factor_levels))
})

test_that("structured new-level subset sampling covers HCS, AR1, HAR, and CAR", {

  factor_levels <- letters[1:5]
  time_values   <- c(0, 0.5, 2, 5, 9)
  factor_data <- data.frame(
    f = factor(rep(factor_levels, 2L), levels = factor_levels),
    id = factor(rep(c("old_1", "old_2"), each = length(factor_levels)))
  )
  car_data <- data.frame(
    time = rep(time_values, 2L),
    id = factor(rep(c("old_1", "old_2"), each = length(time_values)))
  )
  specifications <- list(
    hcs = list(formula = ~ 1 + hcs(f | id), data = factor_data),
    ar1 = list(formula = ~ 1 + ar1(f | id), data = factor_data),
    har = list(formula = ~ 1 + har(f | id), data = factor_data),
    car = list(formula = ~ 1 + car(time | id), data = car_data)
  )
  sd_prior <- prior(
    "normal",
    list(mean = 0, sd = 1),
    truncation = list(lower = 0, upper = Inf)
  )
  subset_calls <- character()
  subset_cholesky <- BayesTools:::.bt_random_effect_structured_subset_cholesky
  prediction_subset_transform <-
    BayesTools:::.bt_random_effect_prediction_structured_subset_transform
  testthat::local_mocked_bindings(
    .bt_random_effect_marginal_covariance_correlation_draws = function(...){
      stop("global correlation materialized", call. = FALSE)
    },
    .bt_random_effect_prediction_structured_subset_transform = function(
        structure, columns, latent, rho, coordinates, context = NULL){

      subset_calls <<- c(subset_calls, structure)
      prediction_subset_transform(
        structure = structure,
        columns = columns,
        latent = latent,
        rho = rho,
        coordinates = coordinates,
        context = context
      )
    },
    .package = "BayesTools"
  )

  for(structure in names(specifications)){
    specification <- specifications[[structure]]
    result <- JAGS_formula(
      formula = specification$formula,
      parameter = "mu",
      data = specification$data,
      prior_list = list(intercept = prior("normal", list(0, 1))),
      prior_random = prior_random(
        id = random_block(
          sd = sd_prior,
          cor = prior("normal", list(0, 0.5))
        )
      )
    )
    random_term <- result$formula_design$random_effects[[1L]]
    sd_names    <- unique(random_term$sd_parameter_names)
    rho_name    <- random_term$correlation$rho_name
    posterior_values <- c(
      mu_intercept = 0,
      stats::setNames(seq_along(sd_names) + 1, sd_names),
      stats::setNames(0.35, rho_name)
    )
    posterior <- matrix(
      posterior_values,
      nrow = 1L,
      dimnames = list(NULL, names(posterior_values))
    )
    fit <- coda::mcmc(posterior)
    attr(fit, "formula_design") <- list(mu = result$formula_design)
    new_data <- if(identical(structure, "car")){
      data.frame(
        time = time_values[c(1L, 3L, 5L)],
        id = factor(rep("new", 3L), levels = c("old_1", "old_2", "new"))
      )
    }else{
      data.frame(
        f = factor(factor_levels[c(1L, 3L, 5L)], levels = factor_levels),
        id = factor(rep("new", 3L), levels = c("old_1", "old_2", "new"))
      )
    }

    set.seed(914)
    prediction <- JAGS_evaluate_formula(
      fit = fit,
      parameter = "mu",
      data = new_data,
      prior_list = result$prior_list,
      formula_target = "conditional",
      new_levels = "sample"
    )

    columns <- c(1L, 3L, 5L)
    coordinates <- if(identical(structure, "car")){
      time_values
    }else{
      seq_along(factor_levels)
    }
    sd_draws <- BayesTools:::.bt_random_effect_sd_draws(
      random_term = random_term,
      n_columns = length(factor_levels),
      posterior = posterior,
      prior_list = result$prior_list,
      effective = TRUE
    )
    L <- subset_cholesky(
      structure = structure,
      columns = columns,
      rho = posterior[1L, rho_name],
      global_n_columns = length(factor_levels),
      column_coordinates = coordinates
    )
    set.seed(914)
    expected <- drop(L %*% stats::rnorm(length(columns))) *
      sd_draws[1L, columns]

    expect_equal(
      unname(drop(prediction)),
      unname(expected),
      tolerance = 1e-12,
      info = structure
    )
  }

  expect_equal(subset_calls, names(specifications))
})

test_that("stored new-level policies are used when no override is supplied", {

  result <- .formula_prediction_result(
    new_levels = random_new_levels(method = "zero")
  )
  fit <- .formula_prediction_fit(result)
  new_data <- data.frame(
    x = c(0, 1, 2),
    id = factor(c("a", "c", "c"), levels = c("a", "b", "c"))
  )

  implicit_zero <- JAGS_evaluate_formula(
    fit = fit,
    parameter = "mu",
    data = new_data,
    formula_target = "conditional"
  )
  explicit_zero <- JAGS_evaluate_formula(
    fit = fit,
    parameter = "mu",
    data = new_data,
    formula_target = "conditional",
    new_levels = "zero"
  )
  expect_equal(implicit_zero, explicit_zero)

  marginal_zero <- JAGS_predict_formula(
    fit = fit,
    parameter = "mu",
    data = new_data,
    formula_target = "marginal",
    marginal_method = "covariance"
  )
  expect_true(all(marginal_zero$vcov$samples[, 2:3, ] == 0))
  expect_true(all(marginal_zero$vcov$samples[, , 2:3] == 0))
})

test_that("declared but unobserved grouping levels are predicted as new levels", {

  # g declares level "c", but no fitting row belongs to it: "c" stays a fitted
  # group (its coefficient column exists) while prediction routes it through
  # the new-level policy.
  fit_data <- data.frame(
    g = factor(c("a", "b"), levels = c("a", "b", "c"))
  )
  result <- JAGS_formula(
    formula = ~ 1 + diag(1 | g),
    parameter = "mu",
    data = fit_data,
    prior_list = list(intercept = prior("normal", list(0, 1))),
    prior_random = prior_random(
      g = random_block(
        sd = .formula_prediction_sd_prior(),
        monitor = random_monitor(
          latent = FALSE,
          coefficients = TRUE,
          correlation = FALSE
        )
      )
    )
  )
  random_term <- result$formula_design$random_effects[[1L]]
  expect_equal(random_term$group_levels, c("a", "b", "c"))
  expect_equal(random_term$group_observed_levels, c("a", "b"))
  expect_equal(random_term$n_groups, 3L)
  coefficient_names <- BayesTools:::.bt_random_effect_coefficient_names(
    random_term = random_term,
    n_groups = 3L,
    n_columns = 1L
  )

  # SD draws spread over a wide range so that a draw-independent scale would
  # not reproduce standard-normal ratios; the fitted "c" coefficient is a
  # sentinel that must never enter a prediction.
  n_draws <- 4000L
  sd_draws <- seq(0.25, 4, length.out = n_draws)
  posterior <- cbind(
    rep(1, n_draws),
    sd_draws,
    rep(10, n_draws),
    rep(20, n_draws),
    rep(1e6, n_draws)
  )
  colnames(posterior) <- c(
    "mu_intercept",
    random_term$sd_parameter_names,
    as.vector(coefficient_names)
  )
  fit <- coda::mcmc(posterior)
  attr(fit, "formula_design") <- list(mu = result$formula_design)
  new_data <- data.frame(
    g = factor(c("c", "a", "c", "b"), levels = c("a", "b", "c"))
  )
  evaluate <- function(new_levels, formula_target = "conditional"){
    JAGS_evaluate_formula(
      fit = fit,
      parameter = "mu",
      data = new_data,
      formula_target = formula_target,
      new_levels = new_levels
    )
  }

  unobserved_message <- paste0(
    "New random-effect level(s) for block 'g' are not supported by ",
    "JAGS_evaluate_formula(): c. Declared grouping level(s) c have no rows ",
    "in the fitting data and are predicted as new levels. Use ",
    "'new_levels = \"zero\"' or 'new_levels = \"sample\"' to predict them."
  )
  expect_error(evaluate("error"), unobserved_message, fixed = TRUE)
  expect_error(evaluate(NULL), unobserved_message, fixed = TRUE)

  zero <- evaluate("zero")
  expect_equal(unname(zero[1L, ]), rep(1, n_draws))
  expect_equal(unname(zero[3L, ]), rep(1, n_draws))
  expect_equal(unname(zero[2L, ]), rep(11, n_draws))
  expect_equal(unname(zero[4L, ]), rep(21, n_draws))

  set.seed(20260923)
  sampled <- evaluate("sample")
  # Observed levels keep their fitted coefficients under every policy.
  expect_equal(unname(sampled[2L, ]), rep(11, n_draws))
  expect_equal(unname(sampled[4L, ]), rep(21, n_draws))
  # Rows of the same new level share one sampled group effect per draw.
  expect_equal(unname(sampled[1L, ]), unname(sampled[3L, ]))
  # Given the SD draw, the new-level effect is N(0, sd^2): the standardized
  # effects are i.i.d. N(0, 1). Tolerances are 4 Monte Carlo SEs (mean:
  # 1/sqrt(n); variance: sqrt(2/n)); the KS test guards the shape.
  z <- unname((sampled[1L, ] - 1) / sd_draws)
  expect_lt(abs(mean(z)), 4 / sqrt(n_draws))
  expect_lt(abs(stats::var(z) - 1), 4 * sqrt(2 / n_draws))
  expect_gt(suppressWarnings(stats::ks.test(z, "pnorm")$p.value), 1e-3)
  expect_true(all(abs(sampled[1L, ] - 1) < 1e3))

  # Marginal prediction applies the same new-level policy to "c".
  expect_error(
    JAGS_predict_formula(
      fit = fit,
      parameter = "mu",
      data = new_data,
      formula_target = "marginal"
    ),
    "require an explicit new-level policy: c.",
    fixed = TRUE
  )
  marginal_zero <- JAGS_predict_formula(
    fit = fit,
    parameter = "mu",
    data = new_data,
    formula_target = "marginal",
    marginal_method = "covariance",
    new_levels = "zero"
  )
  expect_equal(marginal_zero$vcov$metadata$blocks$g$new_group_levels, "c")
  expect_true(all(marginal_zero$vcov$samples[, c(1L, 3L), ] == 0))
  expect_true(all(marginal_zero$vcov$samples[, , c(1L, 3L)] == 0))
  expect_equal(
    marginal_zero$vcov$samples[, 2L, 2L],
    sd_draws^2,
    ignore_attr = TRUE
  )
  marginal_sample <- JAGS_predict_formula(
    fit = fit,
    parameter = "mu",
    data = new_data,
    formula_target = "marginal",
    marginal_method = "covariance",
    new_levels = "sample"
  )
  expect_equal(marginal_sample$vcov$metadata$blocks$g$new_group_levels, "c")
  expect_equal(
    marginal_sample$vcov$samples[, 1L, 3L],
    sd_draws^2,
    ignore_attr = TRUE
  )
  expect_true(all(marginal_sample$vcov$samples[, 1L, c(2L, 4L)] == 0))
})

test_that("known group covariance keeps declared unobserved levels as fitted groups", {

  fit_data <- data.frame(
    g = factor(c("a", "b"), levels = c("a", "b", "c"))
  )
  K <- matrix(
    c(
      1, 0.5, 0.25,
      0.5, 1, 0.5,
      0.25, 0.5, 1
    ),
    nrow = 3L,
    dimnames = list(c("a", "b", "c"), c("a", "b", "c"))
  )
  result <- JAGS_formula(
    formula = random_effects_formula(
      ~ 1 | g,
      group_covariance = random_group_covariance(K, scale = "none")
    ),
    parameter = "mu",
    data = fit_data,
    prior_list = list(intercept = prior("normal", list(0, 1))),
    prior_random = prior_random(
      g = random_block(
        sd = .formula_prediction_sd_prior(),
        monitor = random_monitor(
          latent = FALSE,
          coefficients = TRUE,
          correlation = FALSE
        )
      )
    )
  )
  random_term <- result$formula_design$random_effects[[1L]]
  expect_equal(random_term$group_levels, c("a", "b", "c"))
  expect_equal(random_term$group_observed_levels, c("a", "b"))
  coefficient_names <- BayesTools:::.bt_random_effect_coefficient_names(
    random_term = random_term,
    n_groups = 3L,
    n_columns = 1L
  )
  posterior <- matrix(
    c(1, 0.5, 10, 20, 30),
    nrow = 1L,
    dimnames = list(NULL, c(
      "mu_intercept",
      random_term$sd_parameter_names,
      as.vector(coefficient_names)
    ))
  )
  fit <- coda::mcmc(posterior)
  attr(fit, "formula_design") <- list(mu = result$formula_design)

  # The kernel links "c" to the observed levels, so its fitted coefficient is
  # the conditional prediction under the default (error) policy.
  prediction <- JAGS_evaluate_formula(
    fit = fit,
    parameter = "mu",
    data = data.frame(g = factor(c("c", "a"), levels = c("a", "b", "c"))),
    formula_target = "conditional"
  )
  expect_equal(unname(drop(prediction)), c(31, 11))
})

test_that("multi-variable groupings record only observed tuples", {

  fit_data <- data.frame(
    a = factor(c("x", "x", "y"), levels = c("x", "y", "z")),
    b = factor(c("p", "q", "p"), levels = c("p", "q"))
  )
  result <- JAGS_formula(
    formula = ~ 1 + diag(1 | a:b),
    parameter = "mu",
    data = fit_data,
    prior_list = list(intercept = prior("normal", list(0, 1))),
    prior_random = prior_random(sd = .formula_prediction_sd_prior())
  )
  random_term <- result$formula_design$random_effects[[1L]]
  expect_equal(random_term$group_levels, c("x:p", "x:q", "y:p"))
  expect_equal(random_term$group_observed_levels, random_term$group_levels)
})

test_that("JAGS_predict_formula composes fixed means with marginal covariance", {

  result <- .formula_prediction_result()
  fit <- .formula_prediction_fit(result)
  new_data <- data.frame(
    x = c(0, 1, 2),
    id = factor(c("a", "c", "c"), levels = c("a", "b", "c"))
  )

  expect_error(
    JAGS_predict_formula(
      fit = fit,
      parameter = "mu",
      formula_target = "fixed",
      blocks = "id"
    ),
    "'blocks' can be used only",
    fixed = TRUE
  )

  expect_error(
    JAGS_predict_formula(
      fit = fit,
      parameter = "mu",
      formula_target = "fixed",
      new_levels = "zero"
    ),
    "'new_levels' can be used only",
    fixed = TRUE
  )

  expect_error(
    JAGS_predict_formula(
      fit = fit,
      parameter = "mu",
      formula_target = "conditional",
      marginal_method = "sample"
    ),
    "'marginal_method' can be used only",
    fixed = TRUE
  )

  expect_error(
    JAGS_predict_formula(
      fit = fit,
      parameter = "mu",
      data = new_data,
      formula_target = "marginal"
    ),
    "explicit new-level policy",
    fixed = TRUE
  )

  prediction <- JAGS_predict_formula(
    fit = fit,
    parameter = "mu",
    data = new_data,
    formula_target = "marginal",
    marginal_method = "covariance",
    new_levels = "sample"
  )
  direct_vcov <- random_effects_marginal_vcov(
    fit = fit,
    parameter = "mu",
    data = new_data,
    posterior_samples = as.matrix(fit),
    prior_list = result$prior_list,
    new_levels = "sample"
  )

  expect_s3_class(prediction, "BayesTools_formula_prediction")
  expect_equal(
    unname(prediction$value),
    unname(JAGS_evaluate_formula(
      fit = fit,
      parameter = "mu",
      data = new_data,
      formula_target = "fixed"
    ))
  )
  expect_equal(prediction$vcov$samples, direct_vcov$samples)
})

test_that("marginal target includes marginalized random-effect blocks", {

  result <- .formula_prediction_result(
    random_effects_compile = random_effects_compile(marginalized = "id")
  )
  random_term <- result$formula_design$random_effects[[1]]
  posterior <- matrix(
    c(10, 1, 2, 3),
    nrow = 1,
    dimnames = list(NULL, c(
      "mu_intercept",
      "mu_x",
      random_term$sd_parameter_names
    ))
  )
  fit <- coda::mcmc(posterior)
  attr(fit, "formula_design") <- list(mu = result$formula_design)

  expect_error(
    JAGS_evaluate_formula(
      fit = fit,
      parameter = "mu",
      formula_target = "conditional"
    ),
    "compiled as marginalized",
    fixed = TRUE,
    class = "BayesTools_refit_monitoring"
  )

  prediction <- JAGS_predict_formula(
    fit = fit,
    parameter = "mu",
    formula_target = "marginal",
    marginal_method = "covariance"
  )
  expect_equal(prediction$vcov$metadata$included_blocks, "id")
  expect_equal(prediction$vcov$metadata$blocks$id$compile_mode, "marginalized")
})

test_that("marginal target honours and validates random terms in the formula", {

  data <- data.frame(
    x = c(-1, 0, 1, 2),
    g = factor(c("a", "a", "b", "b")),
    h = factor(c("u", "v", "u", "v"))
  )
  result <- JAGS_formula(
    formula = ~ 1 + x + (1 | g) + (1 | h),
    parameter = "mu",
    data = data,
    prior_list = list(
      intercept = prior("normal", list(0, 1)),
      x = prior("normal", list(0, 1))
    ),
    prior_random = prior_random(
      sd = .formula_prediction_sd_prior(),
      monitor = random_monitor(latent = FALSE, coefficients = TRUE)
    )
  )
  sd_names <- vapply(
    result$formula_design$random_effects,
    `[[`,
    character(1),
    "sd_parameter_names"
  )
  posterior <- matrix(
    c(10, 1, 1, 100, 1, 2, 300, 400),
    nrow = 1,
    dimnames = list(NULL, c(
      "mu_intercept", "mu_x", sd_names,
      "mu__xREx__g_xRE_COEFx[1,1]", "mu__xREx__g_xRE_COEFx[2,1]",
      "mu__xREx__h_xRE_COEFx[1,1]", "mu__xREx__h_xRE_COEFx[2,1]"
    ))
  )
  fit <- coda::mcmc(posterior)
  attr(fit, "formula_design") <- list(mu = result$formula_design)
  g_formula <- ~ 1 + x + (1 | g)

  # Covariance: only the g block (sd 1) enters; h (sd 100) is not requested.
  covariance <- JAGS_predict_formula(
    fit, "mu", formula = g_formula, formula_target = "marginal"
  )
  expect_identical(covariance$vcov$metadata$included_blocks, "g")
  expect_identical(covariance$metadata$blocks, "g")
  expect_equal(
    covariance$vcov$samples[1L, , ],
    outer(data$g, data$g, "==") * 1,
    ignore_attr = TRUE
  )
  expect_equal(unname(drop(covariance$value)), 10 + data$x)
  expect_identical(
    JAGS_predict_formula(
      fit, "mu", formula = ~ 1 + x, formula_target = "marginal"
    )$vcov$metadata$included_blocks,
    c("g", "h")
  )
  expect_identical(
    JAGS_predict_formula(
      fit, "mu", formula = g_formula, formula_target = "marginal",
      blocks = "g"
    )$vcov$metadata$included_blocks,
    "g"
  )

  # Sampling: identical to an explicit g-only block selection.
  sampled <- JAGS_predict_formula(
    fit, "mu", formula = g_formula, formula_target = "marginal",
    marginal_method = "sample", seed = 1
  )
  explicit <- JAGS_predict_formula(
    fit, "mu", formula = ~ 1 + x, formula_target = "marginal",
    marginal_method = "sample", blocks = "g", seed = 1
  )
  expect_equal(sampled$random, explicit$random)
  expect_equal(sampled$random[1L, 1L], sampled$random[2L, 1L])
  expect_equal(sampled$random[3L, 1L], sampled$random[4L, 1L])

  # Callers such as RoBMA pass the fitted formula (every random term) and
  # select one block at a time: 'blocks' selects among the formula's terms.
  full_formula <- ~ 1 + x + (1 | g) + (1 | h)
  expect_identical(
    JAGS_predict_formula(
      fit, "mu", formula = full_formula, formula_target = "marginal"
    )$vcov$metadata$included_blocks,
    c("g", "h")
  )
  subset_covariance <- JAGS_predict_formula(
    fit, "mu", formula = full_formula, formula_target = "marginal",
    blocks = "g"
  )
  expect_identical(subset_covariance$vcov$metadata$included_blocks, "g")
  expect_identical(subset_covariance$metadata$blocks, "g")
  expect_equal(subset_covariance$vcov$samples, covariance$vcov$samples)
  expect_equal(
    JAGS_predict_formula(
      fit, "mu", formula = full_formula, formula_target = "marginal",
      marginal_method = "sample", blocks = "g", seed = 1
    )$random,
    explicit$random
  )

  expect_error(
    JAGS_predict_formula(
      fit, "mu", formula = ~ 1 + x + (1 | zz), formula_target = "marginal"
    ),
    "block(s) were not found in the fitted formula: zz",
    fixed = TRUE
  )
  expect_error(
    JAGS_predict_formula(
      fit, "mu", formula = g_formula, formula_target = "marginal",
      blocks = "h"
    ),
    "do not match the random-effect terms in 'formula'",
    fixed = TRUE
  )
  expect_error(
    JAGS_predict_formula(
      fit, "mu", formula = g_formula, formula_target = "marginal",
      marginal_method = "sample", blocks = c("g", "h")
    ),
    "do not match the random-effect terms in 'formula'",
    fixed = TRUE
  )

  # The conditional target holds 'blocks' to the formula's terms as well; it
  # no longer replaces the formula's random terms silently.
  for(call in list(
    function() JAGS_predict_formula(
      fit, "mu", formula = g_formula, formula_target = "conditional", blocks = "h"),
    function() JAGS_evaluate_formula(
      fit, "mu", formula = g_formula, formula_target = "conditional", blocks = "h")
  )){
    expect_error(
      call(),
      "'blocks' (h) do not match the random-effect terms in 'formula' (g).",
      fixed = TRUE
    )
  }
  expect_no_error(JAGS_evaluate_formula(
    fit, "mu", formula = full_formula, formula_target = "conditional", blocks = "g"
  ))
})

test_that("marginal sampling draws fitted levels jointly under known covariance", {

  df <- data.frame(
    id = factor(c("b", "a", "c", "b"), levels = c("b", "a", "c"))
  )
  K <- matrix(
    c(
      4, 1, 0.5,
      1, 9, 2,
      0.5, 2, 16
    ),
    nrow = 3L,
    byrow = TRUE,
    dimnames = list(c("a", "b", "c"), c("a", "b", "c"))
  )
  formula <- random_effects_formula(
    ~ 1 | id,
    group_covariance = random_group_covariance(K, scale = "none")
  )
  result <- JAGS_formula(
    formula = formula,
    parameter = "mu",
    data = df,
    prior_list = list(intercept = prior("normal", list(0, 1))),
    prior_random = prior_random(
      id = random_block(sd = .formula_prediction_sd_prior())
    ),
    random_effects_compile = random_effects_compile(marginalized = "id")
  )
  random_term <- result$formula_design$random_effects[[1L]]
  posterior <- matrix(
    c(
      10, 0.5,
      20, 2
    ),
    nrow = 2L,
    byrow = TRUE,
    dimnames = list(NULL, c(
      "mu_intercept",
      random_term$sd_parameter_names
    ))
  )
  fit <- coda::mcmc(posterior)
  attr(fit, "formula_design") <- list(mu = result$formula_design)
  new_data <- df[c(3, 1, 4), , drop = FALSE]
  group_map <- match(as.character(new_data$id), random_term$group_levels)
  groups <- sort(unique(group_map))

  set.seed(904)
  kernel <- random_term$group_covariance$kernel[groups, groups, drop = FALSE]
  group_effects <- BayesTools:::.bt_random_effect_mvn_group_draws_from_factor(
    factor = t(chol(kernel)),
    n_groups = nrow(posterior)
  )
  group_effects <- group_effects * posterior[, random_term$sd_parameter_names]
  expected_random <- t(group_effects[, match(group_map, groups), drop = FALSE])
  prediction <- JAGS_predict_formula(
    fit = fit,
    parameter = "mu",
    data = new_data,
    prior_list = result$prior_list,
    formula_target = "marginal",
    marginal_method = "sample",
    seed = 904
  )

  expect_equal(
    unname(prediction$mean),
    cbind(rep(10, nrow(new_data)), rep(20, nrow(new_data)))
  )
  expect_equal(
    unname(drop(prediction$random)),
    expected_random,
    tolerance = 1e-12
  )
  expect_equal(prediction$random[2L, ], prediction$random[3L, ])

  new_level_data <- data.frame(
    id = factor("d", levels = c("a", "b", "c", "d"))
  )
  expect_error(
    JAGS_predict_formula(
      fit = fit,
      parameter = "mu",
      data = new_level_data,
      prior_list = result$prior_list,
      formula_target = "marginal",
      marginal_method = "sample",
      new_levels = "sample"
    ),
    "known group covariance",
    fixed = TRUE
  )
})

.known_covariance_sample_fixture <- function(structure, n_draws = 3L,
                                             zero_slope = FALSE){
  data <- data.frame(g = factor(c("a", "b", "a")), x = c(-1, 1, 2))
  K <- matrix(c(1, .4, .4, 2), 2L, dimnames = list(c("a", "b"), c("a", "b")))
  formula <- stats::as.formula(paste0("~ ", structure, "(1 + x | g)"))
  block <- random_block(sd = prior("gamma", list(2, 2)),
    terms = if(zero_slope) list(x = prior("point", list(0))) else NULL)
  result <- JAGS_formula(random_effects_formula(formula,
    group_covariance = random_group_covariance(K, scale = "none")), "mu", data,
    list(intercept = prior("point", list(0))), prior_random = prior_random(g = block),
    random_effects_compile = random_effects_compile(marginalized = "g"))
  term <- result$formula_design$random_effects[[1L]]
  primitive <- if(structure == "us") .bt_random_effect_lkj_primitive_names(term, 2L) else character()
  sd_names <- unique(term$sd_parameter_names)
  posterior <- matrix(0, n_draws, 1L + length(sd_names) + length(primitive),
    dimnames = list(NULL, c("mu_intercept", sd_names, primitive)))
  sd <- if(structure == "id"){
    cbind(rep(c(1.2, 0, 2), length.out = n_draws), rep(c(1.2, 0, 2), length.out = n_draws))
  }else{
    cbind(rep(c(1.2, 0, 2), length.out = n_draws), rep(c(.6, .9, 1), length.out = n_draws))
  }
  if(zero_slope) sd[, 2L] <- 0
  posterior[, sd_names] <- sd[, seq_along(sd_names), drop = FALSE]
  u <- rep(c(.7, .4, .8), length.out = n_draws)
  if(length(primitive)) posterior[, primitive] <- u
  fit <- coda::mcmc(posterior)
  attr(fit, "formula_design") <- list(mu = result$formula_design)
  attr(fit, "prior_list") <- result$prior_list
  list(fit = fit, result = result, term = term, data = data, K = K,
       sd = sd, rho = if(structure == "us") 2 * u - 1 else rep(0, n_draws), primitive = primitive)
}

test_that("multi-column known-K sampling follows the matrix identity and posterior row order", {
  for(structure in c("id", "diag", "us")){
    fixture <- .known_covariance_sample_fixture(structure)
    for(rows in list(c(3L, 1L, 3L, 2L), c(3L, 1L, 3L))){
      data <- fixture$data[rows, , drop = FALSE]
      group_map <- match(as.character(data$g), fixture$term$group_levels)
      groups <- sort(unique(group_map))
      group_index <- match(group_map, groups)
      X <- cbind(1, data$x)
      L_K <- t(chol(fixture$K[groups, groups, drop = FALSE]))
      set.seed(1942)
      expected <- matrix(0, nrow(data), 3L)
      for(draw in seq_len(3L)){
        rho <- fixture$rho[draw]
        L_R <- matrix(c(1, rho, 0, sqrt(1 - rho^2)), 2L)
        F <- diag(fixture$sd[draw, ], 2L) %*% L_R
        Z <- matrix(stats::rnorm(length(groups) * 2L), length(groups), 2L)
        B <- L_K %*% Z %*% t(F)
        expected[, draw] <- rowSums(X * B[group_index, , drop = FALSE])
      }
      prediction <- JAGS_predict_formula(fixture$fit, "mu", data = data,
        formula_target = "marginal", marginal_method = "sample", seed = 1942)
      expect_equal(unname(prediction$random), expected, tolerance = 1e-12)
      expect_equal(prediction$random[1L, ], prediction$random[3L, ], tolerance = 0)
      covariance <- JAGS_predict_formula(fixture$fit, "mu", data = data,
        formula_target = "marginal", marginal_method = "covariance")$vcov
      oracle <- array(0, c(3L, nrow(data), nrow(data)))
      for(draw in seq_len(3L)){
        R <- matrix(c(1, fixture$rho[draw], fixture$rho[draw], 1), 2L)
        Sigma <- diag(fixture$sd[draw, ], 2L) %*% R %*% diag(fixture$sd[draw, ], 2L)
        oracle[draw, , ] <- fixture$K[group_map, group_map, drop = FALSE] * (X %*% Sigma %*% t(X))
      }
      expect_equal(unname(covariance$samples), oracle, tolerance = 1e-12)
    }
  }
})

test_that("constant-row known-K Gaussian samples agree with covariance sampling error", {
  fixture <- .known_covariance_sample_fixture("us", n_draws = 12000L)
  posterior <- as.matrix(fixture$fit)
  posterior[,] <- matrix(posterior[1L, ], nrow(posterior), ncol(posterior), byrow = TRUE)
  fit <- coda::mcmc(posterior)
  attr(fit, "formula_design") <- attr(fixture$fit, "formula_design")
  attr(fit, "prior_list") <- fixture$result$prior_list
  samples <- JAGS_predict_formula(fit, "mu", formula_target = "marginal",
    marginal_method = "sample", seed = 774)$random
  X <- cbind(1, fixture$data$x)
  sd <- fixture$sd[1L, ]
  rho <- fixture$rho[1L]
  Sigma <- diag(sd, 2L) %*% matrix(c(1, rho, rho, 1), 2L) %*% diag(sd, 2L)
  map <- fixture$term$group_map
  C <- fixture$K[map, map] * (X %*% Sigma %*% t(X))
  observed <- stats::cov(t(samples))
  se <- sqrt((outer(diag(C), diag(C)) + C^2) / (ncol(samples) - 1L))
  expect_true(all(abs(observed - C) <= 6 * se))
})

test_that("known-K sampling retains point-zero coordinates and strict correlation refusals", {
  fixture <- .known_covariance_sample_fixture("us", zero_slope = TRUE)
  prediction <- JAGS_predict_formula(fixture$fit, "mu", formula_target = "marginal",
    marginal_method = "sample", seed = 554)
  expect_identical(unname(prediction$random[, 2L]), rep(0, 3L))
  # The declared zero slope makes repeated-group rows equal despite different x.
  expect_equal(prediction$random[1L, ], prediction$random[3L, ], tolerance = 0)
  missing <- coda::mcmc(as.matrix(fixture$fit)[, setdiff(colnames(fixture$fit), fixture$primitive), drop = FALSE])
  attr(missing, "formula_design") <- attr(fixture$fit, "formula_design")
  expect_error(JAGS_predict_formula(missing, "mu", prior_list = fixture$result$prior_list,
    formula_target = "marginal", marginal_method = "sample"), "cannot resolve correlation draws", fixed = TRUE)
  cleared <- as.matrix(fixture$fit)
  cleared[, fixture$primitive] <- NA_real_
  cleared <- coda::mcmc(cleared)
  attr(cleared, "formula_design") <- attr(fixture$fit, "formula_design")
  expect_error(JAGS_predict_formula(cleared, "mu", prior_list = fixture$result$prior_list,
    formula_target = "marginal", marginal_method = "sample"), "must be finite", fixed = TRUE)
  expect_error(JAGS_predict_formula(fixture$fit, "mu", data = data.frame(g = "new", x = 1),
    formula_target = "marginal", marginal_method = "sample", new_levels = "sample"),
    "known group covariance", fixed = TRUE)
})

test_that("new-row source capability is typed across public prediction targets", {

  df <- data.frame(id = factor(c("a", "a", "b", "b"), levels = c("a", "b")))
  make_result <- function(source){
    JAGS_formula(~ 1 + random(1 | id, name = "id", covariance = "diag"),
      parameter = "mu", data = df,
      prior_list = list(intercept = prior("normal", list(0, 1))),
      prior_random = prior_random(id = random_block(sd_source =
        if(is.character(source)) random_sd_source(source, shape = "row") else
          random_sd_source(source))))
  }
  result <- make_result("tau")
  term <- result$formula_design$random_effects[[1L]]
  latent_names <- as.vector(BayesTools:::.bt_random_effect_latent_names(
    term, term$n_groups, term$n_columns))
  # a nonzero fixed part: new rows set to zero keep it, only their random effect is zero
  intercept <- 10
  posterior <- matrix(c(intercept, 2, 4, 6, 8, 1, 3), nrow = 1L,
    dimnames = list(NULL, c("mu_intercept", paste0("tau[", 1:4, "]"), latent_names)))
  make_fit <- function(p = posterior, design = result$formula_design){
    fit <- coda::mcmc(p)
    attr(fit, "formula_design") <- list(mu = design)
    fit
  }
  new_data <- data.frame(id = factor(c("a", "new", "new"),
    levels = c("a", "b", "new")))
  contexts <- c(conditional = "JAGS_evaluate_formula()",
    covariance = "Random-effect marginal covariance",
    sample = "Marginal random-effect prediction")
  # the new rows need the source of their row only under "sample"
  call_prediction <- function(mode, fit = make_fit(), data = new_data,
                              fitted_rows = c(1L, 2L, 3L),
                              priors = result$prior_list, new_levels = "sample"){
    arguments <- list(fit = fit, parameter = "mu", data = data,
      prior_list = priors, fitted_rows = fitted_rows, new_levels = new_levels,
      formula_target = if(mode == "conditional") "conditional" else "marginal")
    if(mode != "conditional") arguments$marginal_method <- mode
    if(identical(mode, "sample")) arguments$seed <- 11L
    do.call(JAGS_predict_formula, arguments)
  }
  for(mode in names(contexts)){
    condition <- tryCatch(call_prediction(mode), error = identity)
    expect_s3_class(condition, "BayesTools_prediction_new_rows_unavailable")
    expect_s3_class(condition, "BayesTools_prediction_unavailable")
    expect_identical(condition$reason, "posterior_indexed_row_source")
    expect_identical(condition$block, "id")
    expect_identical(condition$source, "tau[row]")
    expect_identical(condition$rows, c(2L, 3L))
    expect_identical(condition$context, unname(contexts[[mode]]))
    expect_null(conditionCall(condition))
    expect_identical(conditionMessage(condition), paste0(contexts[[mode]],
      " with posterior-indexed row source 'tau[row]' for block 'id' cannot evaluate ",
      "new observation rows. Supply a parameter_source(..., values = ..., inputs = ...) ",
      "callback to compute the source for arbitrary prediction rows."))

    # Mapping and source-data errors keep their previous precedence and class.
    for(mapping in list(NULL, c(1L, 2L), c(1L, 2L, 5L), c(1, 2, 1.5))){
      condition <- tryCatch(call_prediction(mode, fitted_rows = mapping), error = identity)
      expect_s3_class(condition, "error")
      expect_false(inherits(condition, "BayesTools_prediction_unavailable"))
      expect_match(conditionMessage(condition), "fitted_rows", fixed = TRUE)
    }
    fitted_data <- df[c(4L, 2L, 2L), , drop = FALSE]
    expect_no_error(call_prediction(mode, data = fitted_data,
      fitted_rows = c(4L, 2L, 2L)))
    for(value in c(-1, NA_real_)){
      bad <- posterior
      bad[, "tau[4]"] <- value
      condition <- tryCatch(call_prediction(mode, fit = make_fit(bad),
        data = fitted_data, fitted_rows = c(4L, 2L, 2L)), error = identity)
      expect_s3_class(condition, "error")
      expect_false(inherits(condition, "BayesTools_prediction_unavailable"))
    }
    missing <- posterior[, colnames(posterior) != "tau[4]", drop = FALSE]
    condition <- tryCatch(call_prediction(mode, fit = make_fit(missing),
      data = fitted_data, fitted_rows = c(4L, 2L, 2L)), error = identity)
    expect_s3_class(condition, "simpleError")
    expect_false(inherits(condition, "BayesTools_prediction_unavailable"))
  }

  # new_levels = "zero": the random effect of the new rows is 0 (their fixed part stays) and
  # uses no source, so no row source is needed for them; their entries of fitted_rows are
  # ignored (but still validated) and the existing row keeps the value it has without them
  for(mode in names(contexts)){
    existing_only <- call_prediction(mode, data = new_data[1L, , drop = FALSE],
      fitted_rows = 1L, new_levels = "zero")
    for(mapping in list(c(1L, 2L, 3L), c(1L, 4L, 4L))){
      zeroed <- call_prediction(mode, fitted_rows = mapping, new_levels = "zero")
      expect_s3_class(zeroed, "BayesTools_formula_prediction")
      expect_identical(dim(zeroed$value), c(3L, 1L))
      expect_equal(zeroed$value[1L, ], existing_only$value[1L, ], tolerance = 1e-12)
      expect_identical(unname(zeroed$value[2:3, ]), c(intercept, intercept))
      if(identical(mode, "covariance")){
        expect_equal(zeroed$vcov$samples[1L, 1L, 1L], existing_only$vcov$samples[1L, 1L, 1L],
          tolerance = 1e-12)
        expect_identical(sum(abs(zeroed$vcov$samples[, -1L, ])) +
          sum(abs(zeroed$vcov$samples[, 1L, -1L])), 0)
      }
    }
    # the mapping of the new rows is still validated
    for(mapping in list(NULL, c(1L, 2L), c(1L, 5L, 5L), c(1, 2, 1.5))){
      condition <- tryCatch(call_prediction(mode, fitted_rows = mapping, new_levels = "zero"),
        error = identity)
      expect_s3_class(condition, "error")
      expect_false(inherits(condition, "BayesTools_prediction_unavailable"))
      expect_match(conditionMessage(condition), "fitted_rows", fixed = TRUE)
    }
    # without a policy, new rows give the policy message, not the row-source refusal
    condition <- tryCatch(call_prediction(mode, new_levels = "error"), error = identity)
    expect_s3_class(condition, "error")
    expect_false(inherits(condition, "BayesTools_prediction_unavailable"))
    expect_match(conditionMessage(condition), "New random-effect level(s) for block 'id'", fixed = TRUE)
  }

  # the source is read only for the rows that contribute: a missing or an invalid source
  # value at the placeholder row of the new rows (fitted row 4) is never touched under
  # "zero", while "sample" needs it and keeps the typed refusal
  negative <- posterior
  negative[, "tau[4]"] <- -1
  infinite <- posterior
  infinite[, "tau[4]"] <- Inf
  unreadable <- list(
    absent   = posterior[, colnames(posterior) != "tau[4]", drop = FALSE],
    negative = negative,
    infinite = infinite)
  for(mode in names(contexts)){
    existing_only <- call_prediction(mode, data = new_data[1L, , drop = FALSE],
      fitted_rows = 1L, new_levels = "zero")
    for(bad in names(unreadable)){
      zeroed <- call_prediction(mode, fit = make_fit(unreadable[[bad]]),
        fitted_rows = c(1L, 4L, 4L), new_levels = "zero")
      expect_s3_class(zeroed, "BayesTools_formula_prediction")
      expect_equal(zeroed$value[1L, ], existing_only$value[1L, ], tolerance = 1e-12)
      expect_identical(unname(zeroed$value[2:3, ]), c(intercept, intercept))
      if(identical(mode, "covariance")){
        expect_equal(zeroed$vcov$samples[1L, 1L, 1L], existing_only$vcov$samples[1L, 1L, 1L],
          tolerance = 1e-12)
        expect_identical(sum(abs(zeroed$vcov$samples[, -1L, ])) +
          sum(abs(zeroed$vcov$samples[, 1L, -1L])), 0)
      }
      condition <- tryCatch(call_prediction(mode, fit = make_fit(unreadable[[bad]]),
        fitted_rows = c(1L, 4L, 4L), new_levels = "sample"), error = identity)
      expect_s3_class(condition, "BayesTools_prediction_new_rows_unavailable")
    }
  }

  # a policy declared on the term acts as the override does, and the rows of new levels
  # may stand anywhere among the existing rows: the existing rows keep their values,
  # which are those of the existing-only call, and the new rows keep the fixed part
  term_zero <- JAGS_formula(~ 1 + random(1 | id, name = "id", covariance = "diag"),
    parameter = "mu", data = df,
    prior_list = list(intercept = prior("normal", list(0, 1))),
    prior_random = prior_random(id = random_block(
      sd_source = random_sd_source("tau", shape = "row"),
      new_levels = random_new_levels("zero"))))
  mixed <- data.frame(id = factor(c("new", "a", "new", "b"), levels = c("a", "b", "new")))
  mixed_rows <- c(4L, 1L, 4L, 3L)
  for(mode in names(contexts)){
    existing_only <- call_prediction(mode, data = mixed[c(2L, 4L), , drop = FALSE],
      fitted_rows = mixed_rows[c(2L, 4L)], new_levels = "zero")
    for(policy in c("override", "term")){
      mixed_zero <- if(identical(policy, "override")){
        call_prediction(mode, data = mixed, fitted_rows = mixed_rows, new_levels = "zero")
      }else{
        call_prediction(mode, fit = make_fit(posterior, term_zero$formula_design),
          data = mixed, fitted_rows = mixed_rows, priors = term_zero$prior_list,
          new_levels = NULL)
      }
      expect_identical(dim(mixed_zero$value), c(4L, 1L))
      expect_equal(as.vector(mixed_zero$value[c(2L, 4L), , drop = FALSE]),
        as.vector(existing_only$value), tolerance = 1e-12)
      expect_identical(as.vector(mixed_zero$value[c(1L, 3L), , drop = FALSE]),
        c(intercept, intercept))
      if(identical(mode, "conditional")){
        expect_equal(as.vector(mixed_zero$value), intercept + c(0, 1 * 2, 0, 3 * 6),
          tolerance = 1e-12)
      }
      if(identical(mode, "covariance")){
        expect_equal(unname(mixed_zero$vcov$samples[1L, , ]), diag(c(0, 2^2, 0, 6^2)),
          tolerance = 1e-12)
      }
    }
  }
  # without a declared policy and without an override, the new rows are refused by the policy
  condition <- tryCatch(call_prediction("covariance", data = mixed, fitted_rows = mixed_rows,
    new_levels = NULL), error = identity)
  expect_match(conditionMessage(condition), "New random-effect level(s) for block 'id'", fixed = TRUE)

  missing_latent <- posterior[, !colnames(posterior) %in% latent_names, drop = FALSE]
  condition <- tryCatch(call_prediction("conditional", fit = make_fit(missing_latent),
    data = df[c(4L, 2L, 2L), , drop = FALSE], fitted_rows = c(4L, 2L, 2L)),
    error = identity)
  expect_s3_class(condition, "BayesTools_refit_monitoring")
  expect_false(inherits(condition, "BayesTools_prediction_unavailable"))

  source <- parameter_source("tau", shape = "row",
    values = function(parameters, data, n_rows){
      parameters$tau_total * data$tau_scale[seq_len(n_rows)]
    }, inputs = "tau_total")
  evaluable <- make_result(source)
  p <- matrix(c(0, 2, 1, 3), nrow = 1L,
    dimnames = list(NULL, c("mu_intercept", "tau_total", latent_names)))
  new_data$tau_scale <- c(5, 7, 9)
  for(mode in names(contexts)){
    expect_no_error(call_prediction(mode, fit = make_fit(p, evaluable$formula_design),
      data = new_data, fitted_rows = NULL, priors = evaluable$prior_list,
      new_levels = "zero"))
  }
})
