skip_if_not_test_profile("fixture")

# ============================================================================ #
# TEST FILE: JAGS Formula Standardization
# ============================================================================ #
#
# PURPOSE:
#   Tests for automatic standardization of continuous predictors in JAGS_formula
#
# DEPENDENCIES:
#   - common-functions.R: Test helpers
#
# SKIP CONDITIONS:
#   - None (pure R tests, no JAGS fitting required)
#
# TAGS: @formula, @standardization, @fast
# ============================================================================ #

# Load common test helpers
source(testthat::test_path("common-functions.R"))

test_that("JAGS_formula accepts and validates formula_scale parameter", {

  # Setup test data
  set.seed(1)
  df <- data.frame(
    y      = rnorm(60),
    x_cont = rnorm(60, mean = 3, sd = 5),
    x_fac  = factor(rep(c("A", "B", "C"), 20), levels = c("A", "B", "C"))
  )

  # Test 1: formula_scale = NULL (no standardization)
  prior_list <- list(
    "intercept" = prior("normal", list(0, 1)),
    "x_cont"    = prior("normal", list(0, 1)),
    "x_fac"     = prior_factor("normal", list(0, 1), contrast = "treatment")
  )

  result <- JAGS_formula(
    formula       = ~ x_cont + x_fac,
    parameter     = "mu",
    data          = df,
    prior_list    = prior_list,
    formula_scale = NULL
  )

  expect_true("formula_scale" %in% names(result))
  expect_length(result$formula_scale, 0L)
  expect_identical(attr(result$formula_scale, "unscale_design")$owner_scope, "compiler")
  expect_equal(unname(result$data$mu_data_x_cont), as.numeric(df$x_cont))

  # Test 2: formula_scale with standardization
  result_scaled <- JAGS_formula(
    formula       = ~ x_cont + x_fac,
    parameter     = "mu",
    data          = df,
    prior_list    = prior_list,
    formula_scale = list(x_cont = TRUE)
  )

  expect_true("formula_scale" %in% names(result_scaled))
  expect_true("mu_x_cont" %in% names(result_scaled$formula_scale))
  expect_equal(names(result_scaled$formula_scale$mu_x_cont), c("mean", "sd"))
  expect_equal(unname(result_scaled$data$mu_data_x_cont), as.numeric(scale(df$x_cont)))

  # Test 3: Check that scale info is correct
  original_mean <- mean(df$x_cont)
  original_sd   <- sd(df$x_cont)

  expect_equal(result_scaled$formula_scale$mu_x_cont$mean, original_mean)
  expect_equal(result_scaled$formula_scale$mu_x_cont$sd, original_sd)

  # Test 4: formula_scale with FALSE should not standardize
  result_not_scaled <- JAGS_formula(
    formula       = ~ x_cont + x_fac,
    parameter     = "mu",
    data          = df,
    prior_list    = prior_list,
    formula_scale = list(x_cont = FALSE)
  )

  expect_true("formula_scale" %in% names(result_not_scaled))
  expect_length(result_not_scaled$formula_scale, 0L)
  expect_equal(unname(result_not_scaled$data$mu_data_x_cont), as.numeric(df$x_cont))

})

test_that("JAGS_formula standardization preserves data correctly", {

  set.seed(2)
  df <- data.frame(
    x1 = rnorm(50, mean = 10, sd = 3),
    x2 = rnorm(50, mean = -5, sd = 2)
  )

  prior_list <- list(
    "intercept" = prior("normal", list(0, 1)),
    "x1"        = prior("normal", list(0, 1)),
    "x2"        = prior("normal", list(0, 1))
  )

  ### Standardize both predictors
  result <- JAGS_formula(
    formula       = ~ x1 + x2,
    parameter     = "beta",
    data          = df,
    prior_list    = prior_list,
    formula_scale = list(x1 = TRUE, x2 = TRUE)
  )

  # Check that both predictors are standardized
  expect_length(result$formula_scale, 2)
  expect_true("beta_x1" %in% names(result$formula_scale))
  expect_true("beta_x2" %in% names(result$formula_scale))

  # Verify scale parameters
  expect_equal(result$formula_scale$beta_x1$mean, mean(df$x1), tolerance = 1e-12)
  expect_equal(result$formula_scale$beta_x1$sd, stats::sd(df$x1), tolerance = 1e-12)
  expect_equal(result$formula_scale$beta_x2$mean, mean(df$x2), tolerance = 1e-12)
  expect_equal(result$formula_scale$beta_x2$sd, stats::sd(df$x2), tolerance = 1e-12)

  ### Standardize both predictors (lazily)
  result <- JAGS_formula(
    formula       = ~ x1 + x2,
    parameter     = "beta",
    data          = df,
    prior_list    = prior_list,
    formula_scale = TRUE
  )

  # Check that both predictors are standardized
  expect_length(result$formula_scale, 2)
  expect_true("beta_x1" %in% names(result$formula_scale))
  expect_true("beta_x2" %in% names(result$formula_scale))

  # Verify scale parameters
  expect_equal(result$formula_scale$beta_x1$mean, mean(df$x1), tolerance = 1e-12)
  expect_equal(result$formula_scale$beta_x1$sd, stats::sd(df$x1), tolerance = 1e-12)
  expect_equal(result$formula_scale$beta_x2$mean, mean(df$x2), tolerance = 1e-12)
  expect_equal(result$formula_scale$beta_x2$sd, stats::sd(df$x2), tolerance = 1e-12)

  ### Standardize one predictors
  result <- JAGS_formula(
    formula       = ~ x1 + x2,
    parameter     = "beta",
    data          = df,
    prior_list    = prior_list,
    formula_scale = list(x1 = FALSE, x2 = TRUE)
  )

  # Check that both predictors are standardized
  expect_length(result$formula_scale, 1)
  expect_true(!"beta_x1" %in% names(result$formula_scale))
  expect_true("beta_x2" %in% names(result$formula_scale))

  # Verify scale parameters
  expect_equal(result$formula_scale$beta_x2$mean, mean(df$x2), tolerance = 1e-12)
  expect_equal(result$formula_scale$beta_x2$sd, stats::sd(df$x2), tolerance = 1e-12)
  expect_equal(unname(result$data$beta_data_x1), as.numeric(df$x1))
  expect_equal(unname(result$data$beta_data_x2), as.numeric(scale(df$x2)))
})

test_that("JAGS_formula standardizes tibble predictors exactly as data frame predictors", {

  skip_if_not_installed("tibble")

  set.seed(194)
  df <- data.frame(
    x  = rnorm(12, mean = 3, sd = 2),
    z  = rnorm(12),
    id = factor(rep(c("a", "b", "c"), 4))
  )
  tbl <- tibble::as_tibble(df)
  priors <- list(
    intercept = prior("normal", list(0, 1)),
    x         = prior("normal", list(0, 1)),
    z         = prior("normal", list(0, 1))
  )

  # fixed-effect scaling
  compile_fixed <- function(data){
    JAGS_formula(~ x + z, "mu", data, priors, formula_scale = list(x = TRUE))
  }
  fixed_df  <- compile_fixed(df)
  fixed_tbl <- compile_fixed(tbl)
  expect_equal(fixed_tbl$formula_scale$mu_x$mean, mean(df$x))
  expect_equal(fixed_tbl$formula_scale$mu_x$sd, stats::sd(df$x))
  expect_equal(fixed_tbl$formula_scale, fixed_df$formula_scale)
  expect_equal(fixed_tbl$data, fixed_df$data)
  expect_identical(fixed_tbl$formula_syntax, fixed_df$formula_syntax)

  # a predictor that only a random-effect term uses is standardized as well
  compile_random <- function(data){
    JAGS_formula(
      ~ 1 + us(1 + x | id), "mu", data,
      prior_list = list(intercept = prior("normal", list(0, 1))),
      formula_scale = list(x = TRUE),
      prior_random = prior_random(id = random_block(
        sd = prior("gamma", list(2, 2)), cor = prior_lkj(eta = 1)
      ))
    )
  }
  random_df  <- compile_random(df)
  random_tbl <- compile_random(tbl)
  expect_equal(random_tbl$formula_scale, random_df$formula_scale)
  expect_equal(random_tbl$data, random_df$data)
  expect_equal(random_tbl$formula_scale$mu_x$mean, mean(df$x))

  # replaying scaled data supplied as a tibble
  draws <- cbind(mu_intercept = 1, mu_x = 2, mu_z = 0.5)
  carrier <- JAGS_formula_draws(draws, ~ x + z, "mu", tbl, priors, formula_scale = list(x = TRUE))
  rows <- c(3L, 1L, 7L)
  expected <- 1 + 2 * (df$x[rows] - mean(df$x)) / stats::sd(df$x) + 0.5 * df$z[rows]
  expect_equal(unname(drop(JAGS_evaluate_formula(carrier, parameter = "mu", data = tbl[rows, ]))), expected)
  expect_equal(unname(drop(JAGS_evaluate_formula(carrier, parameter = "mu", data = df[rows, ]))), expected)
})

test_that("JAGS_formula rejects standardizing constant predictors", {

  df <- data.frame(x_const = rep(3, 20))
  prior_list <- list(
    "intercept" = prior("normal", list(0, 1)),
    "x_const"   = prior("normal", list(0, 1))
  )

  expect_error(
    JAGS_formula(
      formula       = ~ x_const,
      parameter     = "mu",
      data          = df,
      prior_list    = prior_list,
      formula_scale = list(x_const = TRUE)
    ),
    "standard deviation must be positive and finite"
  )
})

test_that("transform_scale_samples transforms coefficients correctly", {

  # Create mock posterior samples
  set.seed(3)
  n_samples <- 100

  # Simulated standardized coefficients
  posterior <- matrix(
    c(
      rnorm(n_samples, mean = 0.5, sd = 0.1),  # mu_intercept
      rnorm(n_samples, mean = 0.3, sd = 0.05), # mu_x_cont (standardized)
      rnorm(n_samples, mean = 0.2, sd = 0.05)  # mu_x_fac (not standardized)
    ),
    nrow = n_samples,
    ncol = 3
  )
  colnames(posterior) <- c("mu_intercept", "mu_x_cont", "mu_x_fac")

  # Scale information (x_cont was standardized with mean=5, sd=2), with the
  # fitted design of ~ x_cont + x_fac
  formula_scale <- list(
    mu = formula_scale_for_test(~ x_cont + x_fac, list(x_cont = list(mean = 5, sd = 2)))
  )

  # Transform back to original scale
  posterior_original <- BayesTools:::.bt_transform_scale_posterior(posterior, formula_scale)

  # Check that x_cont coefficient is rescaled (divided by sd)
  expect_equal(posterior_original[, "mu_x_cont"], posterior[, "mu_x_cont"] / 2)

  # Check that x_fac is unchanged (not in formula_scale)
  expect_equal(posterior_original[, "mu_x_fac"], posterior[, "mu_x_fac"])

  # Check that intercept is adjusted
  # intercept_original = intercept_std - beta_original * mean
  # where beta_original = beta_std / sd (already done above)
  expected_intercept <- posterior[, "mu_intercept"] - (posterior[, "mu_x_cont"] / 2 * 5)
  expect_equal(posterior_original[, "mu_intercept"], expected_intercept)
})

test_that("transform_scale_samples handles interaction terms correctly", {

  # Create mock posterior samples with interaction
  set.seed(4)
  n_samples <- 100

  # Simulated standardized coefficients
  posterior <- matrix(
    c(
      rnorm(n_samples, mean = 1.0, sd = 0.1),   # mu_intercept
      rnorm(n_samples, mean = 0.3, sd = 0.05),  # mu_x1 (standardized)
      rnorm(n_samples, mean = 0.2, sd = 0.05),  # mu_x2 (standardized)
      rnorm(n_samples, mean = 0.1, sd = 0.02)   # mu_x1__xXx__x2 (interaction)
    ),
    nrow = n_samples,
    ncol = 4
  )
  colnames(posterior) <- c("mu_intercept", "mu_x1", "mu_x2", "mu_x1__xXx__x2")

  # Scale information with the fitted design of ~ x1 * x2
  formula_scale <- list(
    mu = formula_scale_for_test(~ x1 * x2, list(
      x1 = list(mean = 5, sd = 2),
      x2 = list(mean = 10, sd = 4)
    ))
  )

  # Transform back to original scale
  posterior_original <- BayesTools:::.bt_transform_scale_posterior(posterior, formula_scale)

  # The interaction coefficient should be divided by (sd_x1 * sd_x2) = 2 * 4 = 8
  expect_equal(
    posterior_original[, "mu_x1__xXx__x2"],
    posterior[, "mu_x1__xXx__x2"] / (2 * 4),
    tolerance = 1e-10
  )

  # The main effect x1 should be: beta_x1_orig = beta_x1_z/sd_x1 - beta_int_orig * mean_x2
  beta_int_orig <- posterior[, "mu_x1__xXx__x2"] / 8
  beta_x1_z_div_sd <- posterior[, "mu_x1"] / 2
  expected_beta_x1 <- beta_x1_z_div_sd - beta_int_orig * 10
  expect_equal(posterior_original[, "mu_x1"], expected_beta_x1, tolerance = 1e-10)

  # The main effect x2 should be: beta_x2_orig = beta_x2_z/sd_x2 - beta_int_orig * mean_x1
  beta_x2_z_div_sd <- posterior[, "mu_x2"] / 4
  expected_beta_x2 <- beta_x2_z_div_sd - beta_int_orig * 5
  expect_equal(posterior_original[, "mu_x2"], expected_beta_x2, tolerance = 1e-10)

  # The intercept should be:
  # alpha_orig = alpha_z - (beta_x1_z/sd_x1)*mean_x1 - (beta_x2_z/sd_x2)*mean_x2 + beta_int_orig*mean_x1*mean_x2
  # Note: uses beta_z/sd (intermediate values), not beta_orig (interaction-adjusted values)
  expected_intercept <- posterior[, "mu_intercept"] -
    beta_x1_z_div_sd * 5 - beta_x2_z_div_sd * 10 + beta_int_orig * 5 * 10
  expect_equal(posterior_original[, "mu_intercept"], expected_intercept, tolerance = 1e-10)
})

test_that("transform_scale_samples rejects incomplete centered interactions", {

  posterior <- matrix(
    c(1, 3),
    nrow = 1,
    dimnames = list(NULL, c("mu_intercept", "mu_x__xXx__z"))
  )
  # ~ x:z without its main effects: centering x and z induces x and z terms
  formula_scale <- list(mu = formula_scale_for_test(~ x:z, list(
    x = list(mean = 10, sd = 2),
    z = list(mean = 20, sd = 5)
  )))

  error <- tryCatch(
    BayesTools:::.bt_transform_scale_posterior(posterior, formula_scale),
    error = identity
  )
  expect_s3_class(error, "BayesTools_formula_transform_unavailable")
  expect_identical(error$reason, "original_scale_not_representable")

  zero_centered_scale <- formula_scale
  zero_centered_scale$mu$mu_x$mean <- 0
  zero_centered_scale$mu$mu_z$mean <- 0
  expect_equal(
    BayesTools:::.bt_transform_scale_posterior(posterior, zero_centered_scale),
    cbind(mu_intercept = 1, mu_x__xXx__z = 0.3)
  )

  # the interaction coefficient alone is no coefficient vector of a
  # representable original-scale model either
  interaction_only <- posterior[, "mu_x__xXx__z", drop = FALSE]
  expect_error(
    BayesTools:::.bt_transform_scale_posterior(interaction_only, formula_scale),
    class = "BayesTools_formula_transform_unavailable"
  )
})

test_that("transform_scale_samples handles indexed factor interactions", {

  posterior <- matrix(
    c(
      0.5, 1.0,
      1.0, 2.0,
      -1.0, -2.0,
      0.3, 0.6,
      0.2, 0.4,
      -0.1, -0.2
    ),
    nrow = 2,
    byrow = FALSE
  )
  colnames(posterior) <- c(
    "mu_intercept",
    "mu_alloc[1]",
    "mu_alloc[2]",
    "mu_year",
    "mu_alloc__xXx__year[1]",
    "mu_alloc__xXx__year[2]"
  )

  # the fitted design of ~ alloc * year with a treatment-coded three-level alloc
  formula_scale <- list(mu = formula_scale_for_test(
    ~ alloc * year,
    list(year = list(mean = 10, sd = 2)),
    data = data.frame(
      alloc = factor(rep(c("a", "b", "c"), 4)),
      year  = sin(seq_len(12))
    )
  ))

  posterior_original <- BayesTools:::.bt_transform_scale_posterior(posterior, formula_scale)

  expect_equal(posterior_original[, "mu_year"], posterior[, "mu_year"] / 2, tolerance = 1e-10)
  expect_equal(
    posterior_original[, "mu_alloc__xXx__year[1]"],
    posterior[, "mu_alloc__xXx__year[1]"] / 2,
    tolerance = 1e-10
  )
  expect_equal(
    posterior_original[, "mu_alloc__xXx__year[2]"],
    posterior[, "mu_alloc__xXx__year[2]"] / 2,
    tolerance = 1e-10
  )

  expect_equal(
    posterior_original[, "mu_alloc[1]"],
    posterior[, "mu_alloc[1]"] - posterior_original[, "mu_alloc__xXx__year[1]"] * 10,
    tolerance = 1e-10
  )
  expect_equal(
    posterior_original[, "mu_alloc[2]"],
    posterior[, "mu_alloc[2]"] - posterior_original[, "mu_alloc__xXx__year[2]"] * 10,
    tolerance = 1e-10
  )
  expect_equal(
    posterior_original[, "mu_intercept"],
    posterior[, "mu_intercept"] - posterior_original[, "mu_year"] * 10,
    tolerance = 1e-10
  )
})

test_that("transform_scale_samples handles higher-order indexed factor interactions", {

  posterior <- matrix(1:12, nrow = 1)
  colnames(posterior) <- c(
    "mu_intercept",
    "mu_group[1]",
    "mu_group[2]",
    "mu_x1",
    "mu_x2",
    "mu_group__xXx__x1[1]",
    "mu_group__xXx__x1[2]",
    "mu_group__xXx__x2[1]",
    "mu_group__xXx__x2[2]",
    "mu_x1__xXx__x2",
    "mu_group__xXx__x1__xXx__x2[1]",
    "mu_group__xXx__x1__xXx__x2[2]"
  )

  # the fitted design of ~ group * x1 * x2 with a treatment-coded
  # three-level group
  formula_scale <- list(mu = formula_scale_for_test(
    ~ group * x1 * x2,
    list(x1 = list(mean = 10, sd = 2), x2 = list(mean = 100, sd = 5)),
    data = data.frame(
      group = factor(rep(c("a", "b", "c"), 8)),
      x1    = sin(seq_len(24)),
      x2    = cos(seq_len(24))
    )
  ))

  posterior_original <- BayesTools:::.bt_transform_scale_posterior(posterior, formula_scale)

  expected <- cbind(
    mu_intercept = 881,
    `mu_group[1]` = 912,
    `mu_group[2]` = 988,
    mu_x1 = -98,
    mu_x2 = -9,
    `mu_group__xXx__x1[1]` = -107,
    `mu_group__xXx__x1[2]` = -116.5,
    `mu_group__xXx__x2[1]` = -9.4,
    `mu_group__xXx__x2[2]` = -10.2,
    mu_x1__xXx__x2 = 1,
    `mu_group__xXx__x1__xXx__x2[1]` = 1.1,
    `mu_group__xXx__x1__xXx__x2[2]` = 1.2
  )

  expect_equal(posterior_original, expected, tolerance = 1e-10)
})

test_that("transform_scale_samples handles multi-factor indexed interactions", {

  # the fitted design of ~ x1 * a * b (treatment-coded a with two and b with
  # three levels): the interaction a:b and x1:a:b have two coordinates each
  formula_scale <- list(mu = formula_scale_for_test(
    ~ x1 * a * b,
    list(x1 = list(mean = 10, sd = 2)),
    data = data.frame(
      x1 = sin(seq_len(24)),
      a  = factor(rep(c("a1", "a2"), 12)),
      b  = factor(rep(c("b1", "b2", "b3"), each = 8))
    )
  ))
  columns <- BayesTools:::.bt_formula_unscale_coefficient_names(
    attr(formula_scale$mu, "unscale_design"), "mu"
  )
  expect_identical(columns, c(
    "mu_intercept", "mu_x1", "mu_a", "mu_b[1]", "mu_b[2]",
    "mu_x1__xXx__a", "mu_x1__xXx__b[1]", "mu_x1__xXx__b[2]",
    "mu_a__xXx__b[1]", "mu_a__xXx__b[2]",
    "mu_x1__xXx__a__xXx__b[1]", "mu_x1__xXx__a__xXx__b[2]"
  ))
  posterior <- matrix(
    c(1.0, 0.4, 0.3, 0.2, -0.1, 0.5, 0.6, -0.2, 2.0, 4.0, 0.8, 1.2,
      1.5, 0.6, 0.1, 0.3, -0.2, 0.4, 0.7, -0.3, 3.0, 5.0, 1.0, 1.4),
    nrow = 2,
    byrow = TRUE,
    dimnames = list(NULL, columns)
  )

  posterior_original <- BayesTools:::.bt_transform_scale_posterior(posterior, formula_scale)

  expect_equal(posterior_original[, "mu_x1"], posterior[, "mu_x1"] / 2, tolerance = 1e-10)
  for(k in 1:2){
    three_way <- paste0("mu_x1__xXx__a__xXx__b[", k, "]")
    two_way <- paste0("mu_a__xXx__b[", k, "]")
    expect_equal(posterior_original[, three_way], posterior[, three_way] / 2, tolerance = 1e-10)
    expect_equal(
      posterior_original[, two_way],
      posterior[, two_way] - posterior_original[, three_way] * 10,
      tolerance = 1e-10
    )
  }
  expect_equal(
    posterior_original[, "mu_intercept"],
    posterior[, "mu_intercept"] - posterior_original[, "mu_x1"] * 10,
    tolerance = 1e-10
  )

  # the same columns as mixed posterior elements that identify their fitted
  # coordinates
  element <- function(names){
    x <- posterior[, names, drop = length(names) == 1L]
    x <- BayesTools:::.bt_meta_set(x, "formula_parameter", "mu")
    if(length(names) == 1L){
      return(x)
    }
    # each column is its fitted coordinate of formula parameter 'mu'
    quantities <- BayesTools:::.bt_verbatim_quantities(names, coordinates = names)
    quantities$label_parts <- I(BayesTools:::.bt_label_parts_update(
      quantities$label_parts, formula_parameter = "mu"
    ))
    BayesTools:::.bt_meta_set(x, "quantities", quantities)
  }
  samples_list <- list(
    mu_intercept = element("mu_intercept"),
    mu_x1 = element("mu_x1"),
    mu_a__xXx__b = element(c("mu_a__xXx__b[1]", "mu_a__xXx__b[2]")),
    mu_x1__xXx__a__xXx__b = element(c("mu_x1__xXx__a__xXx__b[1]", "mu_x1__xXx__a__xXx__b[2]")),
    mu_x1__xXx__a = element("mu_x1__xXx__a"),
    mu_a = element("mu_a"),
    mu_b = element(c("mu_b[1]", "mu_b[2]")),
    mu_x1__xXx__b = element(c("mu_x1__xXx__b[1]", "mu_x1__xXx__b[2]"))
  )
  samples_list_original <- BayesTools:::.transform_scale_samples_list(samples_list, formula_scale)

  expect_equal(as.numeric(samples_list_original$mu_intercept), posterior_original[, "mu_intercept"], tolerance = 1e-10)
  expect_equal(as.numeric(samples_list_original$mu_x1), posterior_original[, "mu_x1"], tolerance = 1e-10)
  expect_equal(
    matrix(as.numeric(samples_list_original$mu_a__xXx__b), nrow = nrow(posterior)),
    unname(posterior_original[, c("mu_a__xXx__b[1]", "mu_a__xXx__b[2]")]),
    tolerance = 1e-10
  )
  expect_equal(
    matrix(as.numeric(samples_list_original$mu_x1__xXx__a__xXx__b), nrow = nrow(posterior)),
    unname(posterior_original[, c("mu_x1__xXx__a__xXx__b[1]", "mu_x1__xXx__a__xXx__b[2]")]),
    tolerance = 1e-10
  )
})

test_that("transform_scale_samples transforms two-level factor-by-continuous terms", {

  posterior <- matrix(
    c(
      1.0, 1.2,
      0.4, 0.5,
      2.0, 2.2,
      0.8, 1.0
    ),
    nrow = 2,
    byrow = FALSE
  )
  colnames(posterior) <- c("mu_intercept", "mu_x", "mu_a", "mu_x__xXx__a")

  # the fitted design of ~ x * a with a treatment-coded two-level a
  formula_scale <- list(mu = formula_scale_for_test(
    ~ x * a,
    list(x = list(mean = 10, sd = 2)),
    data = data.frame(x = sin(seq_len(12)), a = factor(rep(c("A", "B"), 6)))
  ))
  posterior_original <- BayesTools:::.bt_transform_scale_posterior(posterior, formula_scale)

  expect_equal(
    posterior_original[, "mu_x__xXx__a"],
    posterior[, "mu_x__xXx__a"] / 2,
    tolerance = 1e-10
  )
  expect_equal(
    posterior_original[, "mu_a"],
    posterior[, "mu_a"] - posterior_original[, "mu_x__xXx__a"] * 10,
    tolerance = 1e-10
  )
})

test_that("transform_scale_samples validates malformed formula_scale metadata", {

  posterior <- cbind(
    mu_intercept = c(1, 2),
    mu_x1 = c(0.5, 0.75)
  )

  expect_error(
    BayesTools:::.bt_transform_scale_posterior(posterior, list(mu = list(mu_x1 = list(mean = 0)))),
    "sd"
  )
  expect_error(
    BayesTools:::.bt_transform_scale_posterior(posterior, list(mu = list(mu_x1 = list(mean = 0, sd = 0)))),
    "higher than 0"
  )
  expect_error(
    BayesTools:::.bt_transform_scale_posterior(posterior, list(mu = list(mu_x1 = list(mean = NA_real_, sd = 1)))),
    "NA/NaN"
  )
  expect_error(
    BayesTools:::.bt_transform_scale_posterior(posterior, list(mu = list(mu_x1 = list(mean = Inf, sd = 1)))),
    "mean.*finite"
  )
  expect_error(
    BayesTools:::.bt_transform_scale_posterior(posterior, list(mu = list(mu_x1 = list(mean = -Inf, sd = 1)))),
    "mean.*finite"
  )
  expect_error(
    BayesTools:::.bt_transform_scale_posterior(posterior, list(mu = list(mu_x1 = list(mean = 0, sd = Inf)))),
    "sd.*finite"
  )
  expect_error(
    BayesTools:::.bt_transform_scale_posterior(
      posterior,
      list(
        mu = list(mu_x1 = list(mean = 0, sd = 1)),
        mu = list(mu_x1 = list(mean = 0, sd = 1))
      )
    ),
    "duplicate parameter names"
  )
  expect_error(
    BayesTools:::.bt_transform_scale_posterior(
      posterior,
      list(mu = list(
        mu_x1 = list(mean = 0, sd = 1),
        mu_x1 = list(mean = 1, sd = 2)
      ))
    ),
    "duplicate term names"
  )
})

test_that("transform_scale_samples treats parameter prefixes literally", {

  posterior <- matrix(
    c(10, 2, 100, 20),
    nrow = 1,
    dimnames = list(
      NULL,
      c("mu.x_intercept", "mu.x_x", "muAx_intercept", "muAx_x")
    )
  )
  formula_scale <- list(
    "mu.x" = formula_scale_for_test(~ x, list(x = list(mean = 5, sd = 2)),
                                    parameter = "mu.x")
  )

  expect_equal(
    BayesTools:::.bt_transform_scale_posterior(posterior, formula_scale),
    matrix(
      c(5, 1, 100, 20),
      nrow = 1,
      dimnames = dimnames(posterior)
    )
  )
})

test_that("transform_scale_samples warns when formula_scale prefix is unused", {

  posterior <- cbind(
    mu_intercept = c(1, 2),
    mu_x1 = c(0.5, 0.75)
  )
  formula_scale <- list(
    beta = formula_scale_for_test(~ x1, list(x1 = list(mean = 5, sd = 2)),
                                  parameter = "beta")
  )

  expect_warning(
    posterior_same <- BayesTools:::.bt_transform_scale_posterior(posterior, formula_scale),
    "none of its parameter prefixes match the posterior columns"
  )
  expect_equal(posterior_same, posterior)
})

test_that("transform_scale_samples warns on unused terms but still applies matched terms", {

  posterior <- cbind(
    mu_intercept = c(1, 2),
    mu_x1 = c(0.5, 0.75)
  )
  # the fitted design of ~ x1, with standardization information of a term
  # the formula does not contain
  formula_scale <- list(
    mu = formula_scale_for_test(~ x1, list(x1 = list(mean = 5, sd = 2)))
  )
  formula_scale$mu$mu_x2 <- list(mean = 10, sd = 4)

  expect_warning(
    posterior_transformed <- BayesTools:::.bt_transform_scale_posterior(posterior, formula_scale),
    "Ignoring unused formula_scale"
  )

  expect_equal(posterior_transformed[, "mu_x1"], posterior[, "mu_x1"] / 2)
  expect_equal(
    posterior_transformed[, "mu_intercept"],
    posterior[, "mu_intercept"] - posterior[, "mu_x1"] / 2 * 5,
    tolerance = 1e-10
  )
})

test_that("transform_prior_samples respects seed and validates formula_scale", {

  set.seed(11)
  posterior_samples <- cbind(
    mu_intercept = rnorm(32),
    mu_x1 = rnorm(32)
  )

  fit <- test_fit_from_chains(coda::mcmc(posterior_samples))
  attr(fit, "prior_list") <- list(
    mu_intercept = prior("normal", list(0, 1)),
    mu_x1 = prior("normal", list(0.25, 0.5))
  )
  attr(fit, "formula_scale") <- list(
    mu = formula_scale_for_test(~ x1, list(x1 = list(mean = 5, sd = 2)))
  )
  fit <- attach_test_parameter_map(fit)

  samples_a <- transform_prior_samples(fit, n_samples = 256, seed = 101)
  samples_b <- transform_prior_samples(fit, n_samples = 256, seed = 101)
  samples_c <- transform_prior_samples(fit, n_samples = 256, seed = 202)

  expect_equal(samples_a, samples_b)
  expect_false(isTRUE(all.equal(samples_a, samples_c)))

  bad_fit <- fit
  bad_scale <- attr(fit, "formula_scale")
  bad_scale$mu$mu_x1$sd <- 0
  attr(bad_fit, "formula_scale") <- bad_scale

  expect_error(
    transform_prior_samples(bad_fit, n_samples = 32, seed = 1),
    "higher than 0"
  )

  unsupported_prior <- list(distribution = "unsupported")
  class(unsupported_prior) <- c("prior", "prior.unsupported")
  expect_error(
    BayesTools:::.generate_prior_sample_matrix(
      list(theta = unsupported_prior),
      n_samples = 4
    ),
    "Could not generate samples for prior 'theta'",
    fixed = TRUE
  )
})

test_that("transform_prior_samples handles scaled multi-factor interactions", {

  df <- expand.grid(
    a = factor(c("a1", "a2"), levels = c("a1", "a2")),
    b = factor(c("b1", "b2", "b3"), levels = c("b1", "b2", "b3")),
    x = seq_len(4)
  )
  formula_result <- JAGS_formula(
    formula = ~ x * a * b,
    parameter = "mu",
    data = df,
    formula_scale = list(x = TRUE),
    prior_list = list(
      intercept = prior("normal", list(0, 1)),
      x = prior("normal", list(0, 1)),
      a = prior_factor("mnormal", list(0, 1), contrast = "orthonormal"),
      b = prior_factor("mnormal", list(0, 1), contrast = "meandif"),
      "x:a" = prior_factor("mnormal", list(0, 1), contrast = "orthonormal"),
      "x:b" = prior_factor("mnormal", list(0, 1), contrast = "meandif"),
      "a:b" = prior_factor("mnormal", list(0, 1), contrast = "orthonormal"),
      "x:a:b" = prior_factor("mnormal", list(0, 1), contrast = "orthonormal")
    )
  )
  prior_list <- formula_result$prior_list
  posterior_columns <- unlist(lapply(names(prior_list), function(parameter) {
    if(is.prior.factor(prior_list[[parameter]])){
      BayesTools:::.JAGS_prior_factor_names(parameter, prior_list[[parameter]])
    }else{
      parameter
    }
  }), use.names = FALSE)

  fit <- test_fit_from_chains(coda::mcmc(matrix(0, nrow = 4, ncol = length(posterior_columns), dimnames = list(NULL, posterior_columns))))
  attr(fit, "prior_list") <- prior_list
  attr(fit, "formula_design") <- list(mu = formula_result$formula_design)
  attr(fit, "formula_scale") <- list(mu = formula_result$formula_scale)
  fit <- attach_test_parameter_map(fit)

  prior_samples <- transform_prior_samples(fit, n_samples = 64, seed = 401)

  interaction_columns <- paste0("mu_a__xXx__b[", 1:2, "]")
  scaled_interaction_columns <- paste0("mu_x__xXx__a__xXx__b[", 1:2, "]")
  expect_true(all(interaction_columns %in% colnames(prior_samples)))
  expect_true(all(scaled_interaction_columns %in% colnames(prior_samples)))
  expect_equal(nrow(prior_samples), 64L)
  expect_equal(ncol(prior_samples[, interaction_columns, drop = FALSE]), 2L)
  expect_equal(ncol(prior_samples[, scaled_interaction_columns, drop = FALSE]), 2L)
})

test_that("design-derived unscaling equals the name-paired map on scaled fixtures", {

  skip_if_no_fits()

  for(model_name in c("fit_formula_auto_scaled", "fit_dual_param_regression")){
    fit <- readRDS(file.path(temp_fits_dir, paste0(model_name, ".RDS")))
    formula_scale <- attr(fit, "formula_scale")
    expect_false(is.null(formula_scale))

    for(parameter in names(formula_scale)){
      spec <- BayesTools:::.bt_formula_unscale_design_spec(
        JAGS_formula_design(fit, parameter)
      )
      data <- BayesTools:::.bt_formula_unscale_design_data(
        spec, formula_scale[[parameter]], parameter
      )
      X_s <- BayesTools:::.bt_formula_unscale_model_matrix(
        spec, data$standardized, parameter
      )
      X_o <- BayesTools:::.bt_formula_unscale_model_matrix(
        spec, data$original, parameter
      )
      coefficient_names <- BayesTools:::.bt_formula_unscale_coefficient_names(
        spec, parameter
      )
      name_paired <- BayesTools:::.build_unscale_matrix_by_names(
        coefficient_names, formula_scale[[parameter]], parameter
      )
      least_squares <- qr.solve(X_o, X_s)
      expect_equal(unname(least_squares), unname(name_paired), tolerance = 1e-10,
                   info = paste(model_name, parameter))

      transform <- BayesTools:::.bt_formula_unscale_design_transform(
        spec, formula_scale[[parameter]], parameter
      )
      expect_identical(transform$method, "name_paired")
    }

    posterior <- as.matrix(BayesTools:::.fit_to_posterior(fit))
    expect_identical(
      transform_scale_samples(fit),
      BayesTools:::.bt_transform_scale_posterior(posterior, formula_scale)
    )
  }
})

test_that("Manual and automatic scaling produce equivalent results", {

  skip_if_no_fits()

  # Load pre-fitted models
  fit_manual <- readRDS(file.path(temp_fits_dir, "fit_formula_manual_scaled.RDS"))
  fit_auto   <- readRDS(file.path(temp_fits_dir, "fit_formula_auto_scaled.RDS"))

  # For these fixed data, integrating out the four normal coefficients gives
  # y | sigma ~ N(0, sigma^2 I + X diag(25, 1, 1, 1) X'). Quadrature over
  # log(sigma) with its N(0,1) prior gives E[sigma | y] = 698029.2 and
  # SD[sigma | y] = 46697.7. Matching manual and automatic fits could both be
  # stuck in the same transient. Require the mean within five MCSEs and an
  # MCSE below 5% of the posterior SD (about 400 effective draws).
  for(fit in list(fit_manual, fit_auto)){
    sigma <- coda::as.mcmc.list(fit)[, "sigma", drop = FALSE]
    mcse <- summary(sigma)$statistics[["Time-series SE"]]
    expect_lt(abs(mean(as.matrix(sigma)) - 698029.2), 5 * mcse)
    expect_lt(mcse, 0.05 * 46697.7)
  }

  # Check that automatic scaling has formula_scale attribute with nested structure
  expect_true(!is.null(attr(fit_auto, "formula_scale")))
  expect_true("mu" %in% names(attr(fit_auto, "formula_scale")))
  expect_true("mu_x_cont1" %in% names(attr(fit_auto, "formula_scale")$mu))
  expect_true("mu_x_cont2" %in% names(attr(fit_auto, "formula_scale")$mu))

  # Check that manual scaling has the scale info stored
  expect_true(!is.null(attr(fit_manual, "manual_scale")))

  # Compare scaling parameters
  # The automatic and manual scaling should have stored the same mean/sd
  manual_scale <- attr(fit_manual, "manual_scale")
  auto_scale   <- attr(fit_auto, "formula_scale")$mu

  expect_equal(manual_scale$mu_x_cont1$mean, auto_scale$mu_x_cont1$mean, tolerance = 1e-10)
  expect_equal(manual_scale$mu_x_cont1$sd,   auto_scale$mu_x_cont1$sd, tolerance = 1e-10)
  expect_equal(manual_scale$mu_x_cont2$mean, auto_scale$mu_x_cont2$mean, tolerance = 1e-10)
  expect_equal(manual_scale$mu_x_cont2$sd,   auto_scale$mu_x_cont2$sd, tolerance = 1e-10)

  # Extract posterior samples
  posterior_manual <- as.matrix(coda::as.mcmc.list(fit_manual)[[1]])
  posterior_auto   <- as.matrix(coda::as.mcmc.list(fit_auto)[[1]])

  # The raw posterior samples should be very similar (both are on scaled space)
  # since both models were fit with the same seed and same scaled data

  # Compare means of main effects
  mean_manual_x1 <- mean(posterior_manual[, "mu_x_cont1"])
  mean_auto_x1   <- mean(posterior_auto[, "mu_x_cont1"])

  mean_manual_x2 <- mean(posterior_manual[, "mu_x_cont2"])
  mean_auto_x2   <- mean(posterior_auto[, "mu_x_cont2"])

  mean_manual_interaction <- mean(posterior_manual[, "mu_x_cont1__xXx__x_cont2"])
  mean_auto_interaction   <- mean(posterior_auto[, "mu_x_cont1__xXx__x_cont2"])

  # These should be very close since both use scaled data
  expect_equal(mean_manual_x1, mean_auto_x1)
  expect_equal(mean_manual_x2, mean_auto_x2)
  expect_equal(mean_manual_interaction, mean_auto_interaction)

  # Compare standard deviations
  sd_manual_x1 <- sd(posterior_manual[, "mu_x_cont1"])
  sd_auto_x1   <- sd(posterior_auto[, "mu_x_cont1"])

  sd_manual_x2 <- sd(posterior_manual[, "mu_x_cont2"])
  sd_auto_x2   <- sd(posterior_auto[, "mu_x_cont2"])

  sd_manual_interaction <- sd(posterior_manual[, "mu_x_cont1__xXx__x_cont2"])
  sd_auto_interaction   <- sd(posterior_auto[, "mu_x_cont1__xXx__x_cont2"])

  expect_equal(sd_manual_x1, sd_auto_x1)
  expect_equal(sd_manual_x2, sd_auto_x2)
  expect_equal(sd_manual_interaction, sd_auto_interaction)

  # Compare intercepts (these should also be similar)
  mean_manual_int <- mean(posterior_manual[, "mu_intercept"])
  mean_auto_int   <- mean(posterior_auto[, "mu_intercept"])

  expect_equal(mean_manual_int, mean_auto_int, tolerance = 0.05)
})

test_that("Downstream functions work with scaled models", {

  skip_if_no_fits()

  # Load pre-fitted models
  fit_manual <- readRDS(file.path(temp_fits_dir, "fit_formula_manual_scaled.RDS"))
  fit_auto   <- readRDS(file.path(temp_fits_dir, "fit_formula_auto_scaled.RDS"))

  expect_equal(JAGS_estimates_table(fit_manual), JAGS_estimates_table(fit_auto))
})

test_that("fits without scaled predictors keep their coefficients and simple priors", {

  skip_if_no_fits()

  # Every formula parameter records its unscale design, but without a scaled
  # predictor the original-scale transformation is the identity.
  fit_manual <- readRDS(file.path(temp_fits_dir, "fit_formula_manual_scaled.RDS"))
  fit_auto   <- readRDS(file.path(temp_fits_dir, "fit_formula_auto_scaled.RDS"))
  expect_false(.bt_formula_scale_has_scaled(attr(fit_manual, "formula_scale")))
  expect_true(.bt_formula_scale_has_scaled(attr(fit_auto, "formula_scale")))

  transformed <- as_mixed_posteriors(fit_manual, parameters = "mu_x_cont1", transform_scaled = TRUE)
  plain       <- as_mixed_posteriors(fit_manual, parameters = "mu_x_cont1")
  expect_null(.bt_meta_get(transformed, "prior_densities"))
  expect_false(isTRUE(.bt_meta_get(transformed, "transform_scaled")))
  expect_equal(as.numeric(transformed$mu_x_cont1), as.numeric(plain$mu_x_cont1))
})

test_that("Marginal likelihoods match for manual and automatic scaling", {

  marglik_files <- file.path(
    temp_marglik_dir,
    c("fit_formula_manual_scaled.RDS", "fit_formula_auto_scaled.RDS")
  )

  if (any(file.exists(marglik_files))) {
    marglik_files_present <- file.exists(marglik_files)
    expect_true(
      all(marglik_files_present),
      info = paste("Missing cached marginal likelihood file(s):", paste(basename(marglik_files[!marglik_files_present]), collapse = ", "))
    )
    if (!all(marglik_files_present)) {
      return(invisible())
    }

    # Load pre-fitted marginal likelihoods when the optional cache is present.
    marglik_manual <- readRDS(marglik_files[[1]])
    marglik_auto   <- readRDS(marglik_files[[2]])

    expect_false(inherits(marglik_manual, "error"))
    expect_false(inherits(marglik_auto, "error"))
    expect_true(is.numeric(marglik_manual$logml))
    expect_true(is.numeric(marglik_auto$logml))

    # The log marginal likelihoods should be very similar (both models use the
    # same scaled data internally); an absolute bound, since expect_equal()
    # compares relative to the magnitude of the log marginal likelihood
    expect_lt(abs(marglik_manual$logml - marglik_auto$logml), 0.1)
    return(invisible())
  }

  set.seed(10)
  data_unscaled <- data.frame(
    x_cont1 = rnorm(20, mean = 1000, sd = 1000),
    x_cont2 = rnorm(20, mean = 0.5,  sd = 0.01)
  )

  data_manual_scaled <- data_unscaled
  data_manual_scaled$x_cont1 <- as.numeric(scale(data_unscaled$x_cont1))
  data_manual_scaled$x_cont2 <- as.numeric(scale(data_unscaled$x_cont2))

  formula_prior_list <- list(
    "intercept"       = prior("normal", list(0, 5)),
    "x_cont1"         = prior("normal", list(0, 1)),
    "x_cont2"         = prior("normal", list(0, 1)),
    "x_cont1:x_cont2" = prior("normal", list(0, 1))
  )

  formula_manual <- JAGS_formula(
    formula       = ~ x_cont1 * x_cont2,
    parameter     = "mu",
    data          = data_manual_scaled,
    prior_list    = formula_prior_list,
    formula_scale = NULL
  )

  formula_auto <- JAGS_formula(
    formula       = ~ x_cont1 * x_cont2,
    parameter     = "mu",
    data          = data_unscaled,
    prior_list    = formula_prior_list,
    formula_scale = list(x_cont1 = TRUE, x_cont2 = TRUE)
  )

  expect_equal(formula_manual$formula_syntax, formula_auto$formula_syntax)
  expect_equal(names(formula_manual$prior_list), names(formula_auto$prior_list))
  expect_equal(formula_manual$data, formula_auto$data, tolerance = 1e-12)

  expect_equal(
    formula_auto$formula_scale$mu_x_cont1,
    list(mean = mean(data_unscaled$x_cont1), sd = sd(data_unscaled$x_cont1)),
    tolerance = 1e-12
  )
  expect_equal(
    formula_auto$formula_scale$mu_x_cont2,
    list(mean = mean(data_unscaled$x_cont2), sd = sd(data_unscaled$x_cont2)),
    tolerance = 1e-12
  )

  samples <- c(
    mu_intercept = 0.25,
    mu_x_cont1 = -0.5,
    mu_x_cont2 = 0.75,
    mu_x_cont1__xXx__x_cont2 = 0.2
  )

  parameters_manual <- JAGS_marglik_parameters_formula(
    samples,
    formula_list = list(mu = formula_manual$formula),
    formula_data_list = list(mu = formula_manual$data),
    formula_prior_list = list(mu = formula_manual$prior_list),
    prior_list_parameters = list(),
    formula_design_list = list(mu = formula_manual$formula_design)
  )
  parameters_auto <- JAGS_marglik_parameters_formula(
    samples,
    formula_list = list(mu = formula_auto$formula),
    formula_data_list = list(mu = formula_auto$data),
    formula_prior_list = list(mu = formula_auto$prior_list),
    prior_list_parameters = list(),
    formula_design_list = list(mu = formula_auto$formula_design)
  )

  expect_equal(parameters_manual, parameters_auto, tolerance = 1e-12)
  expect_equal(
    JAGS_marglik_priors_formula(samples, list(mu = formula_manual$prior_list)),
    JAGS_marglik_priors_formula(samples, list(mu = formula_auto$prior_list)),
    tolerance = 1e-12
  )
})

test_that("JAGS_evaluate_formula applies scaling correctly", {

  skip_if_no_fits()

  # Load pre-fitted models with scaling
  fit_manual <- readRDS(file.path(temp_fits_dir, "fit_formula_manual_scaled.RDS"))
  fit_auto   <- readRDS(file.path(temp_fits_dir, "fit_formula_auto_scaled.RDS"))

  # Create new data with same scale as original (unscaled)
  set.seed(3)
  new_data <- data.frame(
    x_cont1 = rnorm(10, mean = 1000, sd = 1000),
    x_cont2 = rnorm(10, mean = 0.5,  sd = 0.1)
  )

  # Get prior lists from fit attributes
  prior_list_auto   <- attr(fit_auto, "prior_list")
  prior_list_manual <- attr(fit_manual, "prior_list")

  # For manual scaling, we need to manually scale the new data
  manual_scale <- attr(fit_manual, "manual_scale")
  new_data_manual         <- new_data
  new_data_manual$x_cont1 <- (new_data$x_cont1 - manual_scale$mu_x_cont1$mean) / manual_scale$mu_x_cont1$sd
  new_data_manual$x_cont2 <- (new_data$x_cont2 - manual_scale$mu_x_cont2$mean) / manual_scale$mu_x_cont2$sd

  # For automatic scaling, JAGS_evaluate_formula should apply scaling automatically
  # (using the formula_scale attribute from fit_auto)

  # Evaluate formula on new data
  pred_manual <- JAGS_evaluate_formula(
    fit = fit_manual,
    formula = ~ x_cont1 * x_cont2,
    parameter = "mu",
    data = new_data_manual,
    prior_list = prior_list_manual
  )

  pred_auto <- JAGS_evaluate_formula(
    fit = fit_auto,
    formula = ~ x_cont1 * x_cont2,
    parameter = "mu",
    data = new_data,  # Note: passing unscaled data
    prior_list = prior_list_auto
  )

  # The predictions should be very similar
  # (both models use same scaled data internally, and seed)
  expect_equal(pred_manual, pred_auto)

  # Also check that without scaling, predictions would be different
  # (this verifies that scaling is actually being applied)
  pred_auto_no_scale <- JAGS_evaluate_formula(
    fit = fit_manual,  # Use manual fit which doesn't have formula_scale attribute
    formula = ~ x_cont1 * x_cont2,
    parameter = "mu",
    data = new_data,  # Unscaled data
    prior_list = prior_list_manual
  )

  # These should be very different from the correctly scaled predictions
  expect_true(any(rowMeans(pred_manual) - rowMeans(pred_auto_no_scale) > 1))
})

test_that("runjags_estimates_table with transform_scaled unscales coefficients", {
  skip_if_no_fits()

  # Load pre-fitted model with automatic scaling
  fit_auto <- readRDS(file.path(temp_fits_dir, "fit_formula_auto_scaled.RDS"))

  # Get formula_scale attribute
  formula_scale <- attr(fit_auto, "formula_scale")
  expect_true(!is.null(formula_scale))

  # Get estimates without unscaling
  estimates_scaled <- JAGS_estimates_table(fit_auto, transform_scaled = FALSE)

  # Get estimates with unscaling
  estimates_unscaled <- JAGS_estimates_table(fit_auto, transform_scaled = TRUE)

  parameters <- c("mu_intercept", "mu_x_cont1", "mu_x_cont2", "mu_x_cont1__xXx__x_cont2")
  posterior_scaled <- as.matrix(suppressWarnings(coda::as.mcmc(fit_auto)))
  posterior_expected <- BayesTools:::.bt_transform_scale_posterior(posterior_scaled[, parameters, drop = FALSE], formula_scale)
  expected_means <- colMeans(posterior_expected)
  names(expected_means) <- c(
    "(mu) intercept",
    "(mu) x_cont1",
    "(mu) x_cont2",
    "(mu) x_cont1:x_cont2"
  )
  expect_equal(
    unname(estimates_unscaled[names(expected_means), "Mean"]),
    unname(expected_means),
    tolerance = 1e-10
  )

  # The scaled coefficient for x_cont1 should be divided by sd
  # to get the unscaled coefficient (nested structure: formula_scale$mu$...)
  sd_x_cont1   <- formula_scale$mu$mu_x_cont1$sd
  sd_x_cont2   <- formula_scale$mu$mu_x_cont2$sd
  mean_x_cont1 <- formula_scale$mu$mu_x_cont1$mean
  mean_x_cont2 <- formula_scale$mu$mu_x_cont2$mean

  # Check that the interaction term is correctly unscaled (divided by product of SDs)
  scaled_coef_int   <- estimates_scaled["(mu) x_cont1:x_cont2", "Mean"]
  unscaled_coef_int <- estimates_unscaled["(mu) x_cont1:x_cont2", "Mean"]
  expect_equal(unscaled_coef_int, scaled_coef_int / (sd_x_cont1 * sd_x_cont2), tolerance = 1e-10)

  # The main effects are adjusted for interaction contributions
  # beta_x1_orig = beta_x1_z/sd_x1 - beta_int_orig * mean_x2
  scaled_coef_x1 <- estimates_scaled["(mu) x_cont1", "Mean"]
  expected_x1    <- scaled_coef_x1 / sd_x_cont1 - unscaled_coef_int * mean_x_cont2
  expect_equal(estimates_unscaled["(mu) x_cont1", "Mean"], expected_x1, tolerance = 1e-10)

  # beta_x2_orig = beta_x2_z/sd_x2 - beta_int_orig * mean_x1
  scaled_coef_x2 <- estimates_scaled["(mu) x_cont2", "Mean"]
  expected_x2    <- scaled_coef_x2 / sd_x_cont2 - unscaled_coef_int * mean_x_cont1
  expect_equal(estimates_unscaled["(mu) x_cont2", "Mean"], expected_x2, tolerance = 1e-10)

  # The intercept should be adjusted
  # alpha_orig = alpha_z - beta_x1_orig*mean_x1 - beta_x2_orig*mean_x2 - beta_int_orig*mean_x1*mean_x2
  scaled_intercept   <- estimates_scaled["(mu) intercept", "Mean"]
  expected_intercept <- scaled_intercept - expected_x1 * mean_x_cont1 - expected_x2 * mean_x_cont2 -
    unscaled_coef_int * mean_x_cont1 * mean_x_cont2
  expect_equal(estimates_unscaled["(mu) intercept", "Mean"], expected_intercept, tolerance = 1e-10)
})

test_that("runjags_estimates_table transform_scaled with return_samples works", {

  skip_if_no_fits()

  fit_auto <- readRDS(file.path(temp_fits_dir, "fit_formula_auto_scaled.RDS"))
  formula_scale <- attr(fit_auto, "formula_scale")

  # Get samples without unscaling
  samples_scaled <- JAGS_estimates_table(fit_auto, transform_scaled = FALSE, return_samples = TRUE)

  # Get samples with unscaling
  samples_unscaled <- JAGS_estimates_table(fit_auto, transform_scaled = TRUE, return_samples = TRUE)

  # For models with interactions, the transformation is more complex (nested structure)
  sd_x_cont1   <- formula_scale$mu$mu_x_cont1$sd
  sd_x_cont2   <- formula_scale$mu$mu_x_cont2$sd
  mean_x_cont1 <- formula_scale$mu$mu_x_cont1$mean
  mean_x_cont2 <- formula_scale$mu$mu_x_cont2$mean

  # First, compute the unscaled interaction coefficient
  unscaled_int <- samples_scaled[, "(mu) x_cont1:x_cont2"] / (sd_x_cont1 * sd_x_cont2)

  # Check that x_cont1 samples are correctly unscaled (with interaction adjustment)
  # beta_x1_orig = beta_x1_z/sd_x1 - beta_int_orig * mean_x2
  expected_x1 <- samples_scaled[, "(mu) x_cont1"] / sd_x_cont1 - unscaled_int * mean_x_cont2
  expect_equal(
    as.numeric(samples_unscaled[, "(mu) x_cont1"]),
    as.numeric(expected_x1),
    tolerance = 1e-10
  )
})

test_that("ensemble_estimates_table with transform_scaled unscales coefficients", {

  skip_if_no_fits()
  skip_if_not_installed("bridgesampling")

  # Load pre-fitted models
  fit_auto     <- readRDS(file.path(temp_fits_dir, "fit_formula_auto_scaled.RDS"))
  marglik_auto <- bridgesampling_object(-20)

  formula_scale <- attr(fit_auto, "formula_scale")

  # Create a simple model list for mix_posteriors
  model_list <- list(
    list(
      fit           = fit_auto,
      marglik       = marglik_auto,
      prior_weights = 1
    )
  )

  # Get mixed posteriors - include interaction term for proper unscaling
  mixed_posteriors <- mix_posteriors(
    model_list   = model_list,
    parameters   = c("mu_intercept", "mu_x_cont1", "mu_x_cont2", "mu_x_cont1__xXx__x_cont2"),
    is_null_list = list(
      mu_intercept               = 1,
      mu_x_cont1                 = 1,
      mu_x_cont2                 = 1,
      "mu_x_cont1__xXx__x_cont2" = 1
    ),
    seed = 1
  )

  # Get estimates without unscaling
  estimates_scaled <- ensemble_estimates_table(
    samples          = mixed_posteriors,
    parameters       = c("mu_intercept", "mu_x_cont1", "mu_x_cont2", "mu_x_cont1__xXx__x_cont2"),
    transform_scaled = FALSE
  )

  # Get estimates with unscaling
  estimates_unscaled <- ensemble_estimates_table(
    samples          = mixed_posteriors,
    parameters       = c("mu_intercept", "mu_x_cont1", "mu_x_cont2", "mu_x_cont1__xXx__x_cont2"),
    transform_scaled = TRUE,
    formula_scale    = formula_scale
  )

  # For models with interactions, the transformation is more complex (nested structure)
  sd_x_cont1   <- formula_scale$mu$mu_x_cont1$sd
  sd_x_cont2   <- formula_scale$mu$mu_x_cont2$sd
  mean_x_cont1 <- formula_scale$mu$mu_x_cont1$mean
  mean_x_cont2 <- formula_scale$mu$mu_x_cont2$mean

  # Check that the interaction term is correctly unscaled (divided by product of SDs)
  scaled_coef_int   <- estimates_scaled["(mu) x_cont1:x_cont2", "Mean"]
  unscaled_coef_int <- estimates_unscaled["(mu) x_cont1:x_cont2", "Mean"]
  expect_equal(unscaled_coef_int, scaled_coef_int / (sd_x_cont1 * sd_x_cont2), tolerance = 1e-10)

  # The main effects are adjusted for interaction contributions
  # beta_x1_orig = beta_x1_z/sd_x1 - beta_int_orig * mean_x2
  scaled_coef_x1 <- estimates_scaled["mu_x_cont1", "Mean"]
  expected_x1    <- scaled_coef_x1 / sd_x_cont1 - unscaled_coef_int * mean_x_cont2
  expect_equal(estimates_unscaled["mu_x_cont1", "Mean"], expected_x1, tolerance = 1e-10)

  # beta_x2_orig = beta_x2_z/sd_x2 - beta_int_orig * mean_x1
  scaled_coef_x2 <- estimates_scaled["mu_x_cont2", "Mean"]
  expected_x2    <- scaled_coef_x2 / sd_x_cont2 - unscaled_coef_int * mean_x_cont1
  expect_equal(estimates_unscaled["mu_x_cont2", "Mean"], expected_x2, tolerance = 1e-10)
})

test_that("as_mixed_posteriors transform_scaled matches direct posterior and prior transformations", {

  skip_if_no_fits()

  fit_auto <- readRDS(file.path(temp_fits_dir, "fit_formula_auto_scaled.RDS"))
  formula_scale <- attr(fit_auto, "formula_scale")
  parameters <- c("mu_intercept", "mu_x_cont1", "mu_x_cont2", "mu_x_cont1__xXx__x_cont2")

  posterior_scaled <- as.matrix(suppressWarnings(coda::as.mcmc(fit_auto)))
  posterior_expected <- BayesTools:::.bt_transform_scale_posterior(posterior_scaled[, parameters, drop = FALSE], formula_scale)

  set.seed(123)
  samples_scaled <- as_mixed_posteriors(
    fit_auto,
    parameters = parameters,
    transform_scaled = TRUE,
    n_prior_samples = 512
  )
  expect_true(isTRUE(.bt_meta_get(samples_scaled, "transform_scaled")))
  expect_s3_class(samples_scaled$mu_intercept, "mixed_posteriors.formula")
  expect_equal(as.numeric(samples_scaled$mu_intercept), as.numeric(posterior_expected[, "mu_intercept"]), tolerance = 1e-10)
  expect_equal(as.numeric(samples_scaled$mu_x_cont1), as.numeric(posterior_expected[, "mu_x_cont1"]), tolerance = 1e-10)
  expect_equal(as.numeric(samples_scaled$mu_x_cont2), as.numeric(posterior_expected[, "mu_x_cont2"]), tolerance = 1e-10)
  expect_equal(
    as.numeric(samples_scaled$mu_x_cont1__xXx__x_cont2),
    as.numeric(posterior_expected[, "mu_x_cont1__xXx__x_cont2"]),
    tolerance = 1e-10
  )
  prior_densities <- .bt_meta_get(samples_scaled, "prior_densities")
  expect_s3_class(prior_densities, "prior_density_list")
  expect_true(all(parameters %in% names(prior_densities)))
  expect_null(attr(samples_scaled, "prior_samples"))

  for(parameter in parameters){
    expect_s3_class(prior_densities[[parameter]], "prior_linear_density")
    expect_equal(
      prior_densities[[parameter]]$density$mass +
        if(!is.null(prior_densities[[parameter]]$points)) sum(prior_densities[[parameter]]$points$p) else 0,
      1,
      tolerance = 1e-8
    )
  }
})

test_that("ensemble_estimates_table transform_scaled works on mixed posterior samples", {

  posterior_scaled <- cbind(
    mu_intercept = c(1.0, 1.2, 1.4, 1.6),
    mu_x_cont1 = c(0.5, 0.4, 0.3, 0.2),
    mu_x_cont2 = c(0.8, 0.7, 0.6, 0.5),
    mu_x_cont1__xXx__x_cont2 = c(0.12, 0.10, 0.08, 0.06)
  )
  formula_scale <- list(
    mu = formula_scale_for_test(~ x_cont1 * x_cont2, list(
      x_cont1 = list(mean = 5, sd = 2),
      x_cont2 = list(mean = 10, sd = 4)
    ))
  )

  make_formula_samples <- function(values, parameter_name) {
    .bt_meta_update(
      structure(
        unname(values),
        class = c("mixed_posteriors.formula", "mixed_posteriors.simple", "mixed_posteriors"),
        parameter = parameter_name,
        prior_list = prior("normal", list(0, 1)),
        interaction = grepl("__xXx__", parameter_name),
        interaction_terms = if(grepl("__xXx__", parameter_name)) c("x_cont1", "x_cont2") else NULL
      ),
      formula_parameter = "mu",
      draw_index = seq_along(values),
      component = rep(1L, length(values)),
      model_probabilities = list(prior = .model_probability_pair(1, 0, "prior", "raw"),
        posterior = .model_probability_pair(1, 0, "posterior", "raw")),
      component_source = "model"
    )
  }

  mixed_posteriors <- lapply(colnames(posterior_scaled), function(parameter_name) {
    make_formula_samples(posterior_scaled[, parameter_name], parameter_name)
  })
  names(mixed_posteriors) <- colnames(posterior_scaled)
  class(mixed_posteriors) <- c("mixed_posteriors")

  posterior_expected <- BayesTools:::.bt_transform_scale_posterior(posterior_scaled, formula_scale)
  estimates_unscaled <- ensemble_estimates_table(
    samples = mixed_posteriors,
    parameters = colnames(posterior_scaled),
    transform_scaled = TRUE,
    formula_scale = formula_scale
  )

  expect_equal(estimates_unscaled["(mu) intercept", "Mean"], mean(posterior_expected[, "mu_intercept"]), tolerance = 1e-10)
  expect_equal(estimates_unscaled["(mu) x_cont1", "Mean"], mean(posterior_expected[, "mu_x_cont1"]), tolerance = 1e-10)
  expect_equal(estimates_unscaled["(mu) x_cont2", "Mean"], mean(posterior_expected[, "mu_x_cont2"]), tolerance = 1e-10)
  expect_equal(
    estimates_unscaled["(mu) x_cont1:x_cont2", "Mean"],
    mean(posterior_expected[, "mu_x_cont1__xXx__x_cont2"]),
    tolerance = 1e-10
  )
})

test_that("transform_scaled = FALSE is the default behavior", {

  skip_if_no_fits()

  fit_auto <- readRDS(file.path(temp_fits_dir, "fit_formula_auto_scaled.RDS"))

  # Default behavior should be no unscaling
  estimates_default <- JAGS_estimates_table(fit_auto)
  estimates_false   <- JAGS_estimates_table(fit_auto, transform_scaled = FALSE)

  expect_equal(estimates_default, estimates_false)
})

test_that("transform_scaled has no effect when formula_scale is NULL", {

  skip_if_no_fits()

  # Load model without automatic scaling (manual scaling doesn't have formula_scale attr)
  fit_manual <- readRDS(file.path(temp_fits_dir, "fit_formula_manual_scaled.RDS"))

  # transform_scaled = TRUE should have no effect when formula_scale is NULL
  estimates_false <- JAGS_estimates_table(fit_manual, transform_scaled = FALSE)
  estimates_true  <- JAGS_estimates_table(fit_manual, transform_scaled = TRUE)

  expect_equal(estimates_false, estimates_true)
})


# ============================================================================ #
# DUAL PARAMETER REGRESSION WITH LOG(INTERCEPT) TESTS
# ============================================================================ #

test_that("Dual parameter model with log(intercept) has correct formula_scale structure", {

  skip_if_no_fits()

  # Load pre-fitted dual parameter regression model
  fit_dual <- readRDS(file.path(temp_fits_dir, "fit_dual_param_regression.RDS"))

  # Check that formula_scale attribute exists
  formula_scale <- attr(fit_dual, "formula_scale")
  expect_true(!is.null(formula_scale))


  # Check that both parameters have scaling info
  expect_true("mu" %in% names(formula_scale))
  expect_true("log_sigma" %in% names(formula_scale))

  # Check nested structure
  expect_true("mu_x_mu" %in% names(formula_scale$mu))
  expect_true("log_sigma_x_sigma" %in% names(formula_scale$log_sigma))

  # Verify scale info structure for mu parameter
  expect_equal(names(formula_scale$mu$mu_x_mu), c("mean", "sd"))
  expect_true(is.numeric(formula_scale$mu$mu_x_mu$mean))
  expect_true(is.numeric(formula_scale$mu$mu_x_mu$sd))

  # Verify scale info structure for log_sigma parameter
  expect_equal(names(formula_scale$log_sigma$log_sigma_x_sigma), c("mean", "sd"))
  expect_true(is.numeric(formula_scale$log_sigma$log_sigma_x_sigma$mean))
  expect_true(is.numeric(formula_scale$log_sigma$log_sigma_x_sigma$sd))

  # Verify log_intercept attribute is stored correctly
  # mu should NOT have log_intercept (or be FALSE)
  expect_false(isTRUE(attr(formula_scale$mu, "log_intercept")))
  # log_sigma SHOULD have log_intercept = TRUE
  expect_true(isTRUE(attr(formula_scale$log_sigma, "log_intercept")))

  # Verify the model has expected parameters
  param_names <- colnames(coda::as.mcmc.list(fit_dual)[[1]])
  expect_true("mu_intercept" %in% param_names)
  expect_true("mu_x_mu" %in% param_names)
  expect_true("log_sigma_intercept" %in% param_names)
  expect_true("log_sigma_x_sigma" %in% param_names)
})

test_that("transform_scale_samples works with dual parameter model", {

  skip_if_no_fits()

  # Load pre-fitted dual parameter regression model
  fit_dual <- readRDS(file.path(temp_fits_dir, "fit_dual_param_regression.RDS"))
  formula_scale <- attr(fit_dual, "formula_scale")

  # Extract posterior samples
  posterior <- as.matrix(coda::as.mcmc.list(fit_dual)[[1]])

  # Transform to original scale
  posterior_transformed <- BayesTools:::.bt_transform_scale_posterior(posterior, formula_scale)

  # Get scale parameters (nested structure)
  mu_scale        <- formula_scale$mu$mu_x_mu
  log_sigma_scale <- formula_scale$log_sigma$log_sigma_x_sigma

  # Check mu_x_mu coefficient is correctly unscaled (divided by sd)
  expected_mu_x_mu <- posterior[, "mu_x_mu"] / mu_scale$sd
  expect_equal(posterior_transformed[, "mu_x_mu"], expected_mu_x_mu, tolerance = 1e-10)

  # Check log_sigma_x_sigma coefficient is correctly unscaled (divided by sd)
  expected_log_sigma_x_sigma <- posterior[, "log_sigma_x_sigma"] / log_sigma_scale$sd
  expect_equal(posterior_transformed[, "log_sigma_x_sigma"], expected_log_sigma_x_sigma, tolerance = 1e-10)

  # Check mu intercept is adjusted: intercept_orig = intercept_z - beta_orig * mean
  expected_mu_intercept <- posterior[, "mu_intercept"] - expected_mu_x_mu * mu_scale$mean
  expect_equal(posterior_transformed[, "mu_intercept"], expected_mu_intercept, tolerance = 1e-10)

  # Check log_sigma intercept is adjusted with multiplicative transformation (due to log(intercept)):
  # intercept_orig = intercept_z * exp(-beta_orig * mean)
  expected_log_sigma_intercept <- posterior[, "log_sigma_intercept"] * exp(-expected_log_sigma_x_sigma * log_sigma_scale$mean)
  expect_equal(posterior_transformed[, "log_sigma_intercept"], expected_log_sigma_intercept, tolerance = 1e-10)
})

test_that("as_mixed_posteriors transform_scaled works for dual parameter models", {

  skip_if_no_fits()

  fit_dual <- readRDS(file.path(temp_fits_dir, "fit_dual_param_regression.RDS"))
  formula_scale <- attr(fit_dual, "formula_scale")
  parameters <- c("log_sigma_intercept", "log_sigma_x_sigma")

  posterior_scaled <- as.matrix(suppressWarnings(coda::as.mcmc(fit_dual)))
  posterior_expected <- BayesTools:::.bt_transform_scale_posterior(posterior_scaled[, parameters, drop = FALSE], formula_scale)

  samples_scaled <- as_mixed_posteriors(
    fit_dual,
    parameters = parameters,
    transform_scaled = TRUE,
    n_prior_samples = 256
  )

  expect_true(isTRUE(.bt_meta_get(samples_scaled, "transform_scaled")))
  expect_equal(
    as.numeric(samples_scaled$log_sigma_intercept),
    as.numeric(posterior_expected[, "log_sigma_intercept"]),
    tolerance = 1e-10
  )
  expect_equal(
    as.numeric(samples_scaled$log_sigma_x_sigma),
    as.numeric(posterior_expected[, "log_sigma_x_sigma"]),
    tolerance = 1e-10
  )
})

test_that("JAGS_estimates_table with transform_scaled works for dual parameter model", {

  skip_if_no_fits()

  # Load pre-fitted dual parameter regression model
  fit_dual <- readRDS(file.path(temp_fits_dir, "fit_dual_param_regression.RDS"))
  formula_scale <- attr(fit_dual, "formula_scale")

  # Get estimates without unscaling
  estimates_scaled <- JAGS_estimates_table(fit_dual, transform_scaled = FALSE)

  # Get estimates with unscaling
  estimates_unscaled <- JAGS_estimates_table(fit_dual, transform_scaled = TRUE)

  # Get scale parameters (nested structure)
  mu_sd             <- formula_scale$mu$mu_x_mu$sd
  mu_mean           <- formula_scale$mu$mu_x_mu$mean
  log_sigma_sd      <- formula_scale$log_sigma$log_sigma_x_sigma$sd
  log_sigma_mean    <- formula_scale$log_sigma$log_sigma_x_sigma$mean

  # Check mu_x_mu coefficient is correctly unscaled
  scaled_mu_coef   <- estimates_scaled["(mu) x_mu", "Mean"]
  unscaled_mu_coef <- estimates_unscaled["(mu) x_mu", "Mean"]
  expect_equal(unscaled_mu_coef, scaled_mu_coef / mu_sd, tolerance = 1e-10)

  # Check log_sigma_x_sigma coefficient is correctly unscaled
  scaled_log_sigma_coef   <- estimates_scaled["(log_sigma) x_sigma", "Mean"]
  unscaled_log_sigma_coef <- estimates_unscaled["(log_sigma) x_sigma", "Mean"]
  expect_equal(unscaled_log_sigma_coef, scaled_log_sigma_coef / log_sigma_sd, tolerance = 1e-10)

  # Check mu intercept is correctly adjusted
  scaled_mu_int   <- estimates_scaled["(mu) intercept", "Mean"]
  expected_mu_int <- scaled_mu_int - unscaled_mu_coef * mu_mean
  expect_equal(estimates_unscaled["(mu) intercept", "Mean"], expected_mu_int, tolerance = 1e-10)

  # Check log_sigma intercept is correctly adjusted with multiplicative transformation
  # Due to log(intercept): intercept_orig = intercept_z * exp(-beta_orig * mean)
  # For means, we can't use the simple relationship because E[X * exp(Y)] != E[X] * exp(E[Y])
  # Instead, verify that the unscaled intercept is close to the true value (0.5)
  # and that it differs from the scaled intercept (which would be biased)
  # Note: with transform_scaled=TRUE, the intercept is renamed to exp(intercept)
  unscaled_log_sigma_int <- estimates_unscaled["(log_sigma) exp(intercept)", "Mean"]

  # The unscaled intercept should be reasonably close to the true value of 0.5
  expect_true(abs(unscaled_log_sigma_int - 0.5) < 0.15)

  # The scaled intercept should NOT be close to 0.5 (it's on the wrong scale)
  scaled_log_sigma_int <- estimates_scaled["(log_sigma) intercept", "Mean"]
  expect_true(abs(scaled_log_sigma_int - 0.5) > abs(unscaled_log_sigma_int - 0.5))
})

test_that("JAGS_evaluate_formula applies scaling correctly for dual parameter model", {

  skip_if_no_fits()

  # Load pre-fitted dual parameter regression model
  fit_dual <- readRDS(file.path(temp_fits_dir, "fit_dual_param_regression.RDS"))
  formula_scale <- attr(fit_dual, "formula_scale")
  prior_list <- attr(fit_dual, "prior_list")

  # Create new data (on original unscaled scale)
  set.seed(123)
  new_data_mu <- data.frame(x_mu = rnorm(5, mean = 5, sd = 2))
  new_data_sigma <- data.frame(x_sigma = rnorm(5, mean = 3, sd = 1.5))

  # Evaluate mu formula (standard intercept)
  pred_mu <- JAGS_evaluate_formula(
    fit       = fit_dual,
    formula   = ~ x_mu,
    parameter = "mu",
    data      = new_data_mu,
    prior_list = prior_list
  )

  # Evaluate log_sigma formula (log intercept)
  formula_log_sigma <- ~ x_sigma
  attr(formula_log_sigma, "log(intercept)") <- TRUE

  pred_log_sigma <- JAGS_evaluate_formula(
    fit       = fit_dual,
    formula   = formula_log_sigma,
    parameter = "log_sigma",
    data      = new_data_sigma,
    prior_list = prior_list
  )

  # Basic sanity checks
  expect_equal(nrow(pred_mu), 5)
  expect_equal(nrow(pred_log_sigma), 5)

  # The predictions should be matrices with n_samples columns
  expect_true(ncol(pred_mu) > 1)
  expect_true(ncol(pred_log_sigma) > 1)

  # Verify manually: predictions should match manual calculation
  posterior <- as.matrix(coda::as.mcmc.list(fit_dual))
  mu_scale <- formula_scale$mu$mu_x_mu
  log_sigma_scale <- formula_scale$log_sigma$log_sigma_x_sigma

  # Scale the new data as the function should do internally
  x_mu_scaled <- (new_data_mu$x_mu - mu_scale$mean) / mu_scale$sd
  x_sigma_scaled <- (new_data_sigma$x_sigma - log_sigma_scale$mean) / log_sigma_scale$sd

  # For first observation in new_data_mu
  # mu[i] = intercept + x_mu * x_mu_scaled[i]
  expected_mu_1 <- posterior[, "mu_intercept"] + posterior[, "mu_x_mu"] * x_mu_scaled[1]
  expect_equal(pred_mu[1, ], expected_mu_1, tolerance = 1e-10)

  # For first observation in new_data_sigma (with log intercept)
  # log_sigma[i] = log(intercept) + x_sigma * x_sigma_scaled[i]
  expected_log_sigma_1 <- log(posterior[, "log_sigma_intercept"]) + posterior[, "log_sigma_x_sigma"] * x_sigma_scaled[1]
  expect_equal(pred_log_sigma[1, ], expected_log_sigma_1, tolerance = 1e-10)
})


# ============================================================================ #
# LM-BASED VALIDATION TESTS
# ============================================================================ #
#
# These tests validate the unscaling transformation by comparing against lm():
# 1. Fit lm() with scaled predictors -> extract coefficients
# 2. Transform coefficients using transform_scale_samples()
# 3. Compare against lm() with unscaled predictors
#
# This approach validates both the implementation AND the derivation.
# ============================================================================ #

# Helper: formula_scale of the fitted design of 'formula' (as JAGS_fit()
# stores it), standardizing 'var_names' by their sample mean and SD:
# list(mu = list(mu_x1 = list(mean, sd), ...)) with the fitted design attached
.make_formula_scale <- function(df, var_names, formula, prefix = "mu") {
  result <- list()
  result[[prefix]] <- formula_scale_for_test(
    formula,
    stats::setNames(lapply(var_names, function(var) {
      list(mean = mean(df[[var]]), sd = sd(df[[var]]))
    }), var_names),
    data = df[all.vars(formula)],
    parameter = prefix
  )
  result
}

# Helper: Convert lm coefficients to posterior matrix format (repeated rows),
# named by the fitted coefficient coordinates of the design in
# 'formula_scale': the lm coefficients (without the scale() wrappers) are the
# design's model-matrix columns, in the same order
.lm_coefs_to_posterior <- function(coefs, formula_scale, prefix = "mu", n_rep = 10) {
  spec <- attr(formula_scale[[prefix]], "unscale_design")
  lm_names <- gsub("scale\\(([^)]+)\\)", "\\1", names(coefs))
  stopifnot(identical(lm_names, spec$raw_column_names))

  posterior <- matrix(rep(coefs, each = n_rep), nrow = n_rep, ncol = length(coefs))
  colnames(posterior) <- BayesTools:::.bt_formula_unscale_coefficient_names(spec, prefix)
  posterior
}

# Helper to order lm coefficients as the posterior columns: both follow the
# model-matrix columns of the formula
.reorder_lm_coefs <- function(coef_unscaled, posterior_transformed) {
  stopifnot(length(coef_unscaled) == ncol(posterior_transformed))
  coef_unscaled
}


test_that("lm validation: simple standardization (one predictor)", {

  set.seed(42)
  df <- data.frame(
    x1 = rnorm(500, mean = 10, sd = 3),
    y  = rnorm(500)
  )
  df$y <- 5 + 2 * scale(df$x1) + rnorm(500, 0, 0.5)

  # Fit with scaled predictor
  fit_scaled <- lm(y ~ scale(x1), data = df)
  coef_scaled <- coef(fit_scaled)

  # Fit with unscaled predictor (ground truth)
  fit_unscaled <- lm(y ~ x1, data = df)
  coef_unscaled <- coef(fit_unscaled)

  # Transform scaled coefficients
  formula_scale <- .make_formula_scale(df, "x1", ~ x1)
  posterior_scaled <- .lm_coefs_to_posterior(coef_scaled, formula_scale)
  posterior_transformed <- BayesTools:::.bt_transform_scale_posterior(posterior_scaled, formula_scale)

  # Compare
  expect_equal(
    unname(posterior_transformed[1, ]),
    unname(.reorder_lm_coefs(coef_unscaled, posterior_transformed)),
    tolerance = 1e-10
  )
})


test_that("lm validation: multiple predictors (no interaction)", {

  set.seed(43)
  df <- data.frame(
    x1 = rnorm(500, mean = 3, sd = 5),
    x2 = rnorm(500, mean = -10, sd = 2)
  )
  df$y <- 2 - 0.5 * scale(df$x1) + 1.5 * scale(df$x2) + rnorm(500, 0, 0.3)

  # Fit with scaled predictors
  fit_scaled <- lm(y ~ scale(x1) + scale(x2), data = df)
  coef_scaled <- coef(fit_scaled)

  # Fit with unscaled predictors (ground truth)
  fit_unscaled <- lm(y ~ x1 + x2, data = df)
  coef_unscaled <- coef(fit_unscaled)

  # Transform
  formula_scale <- .make_formula_scale(df, c("x1", "x2"), ~ x1 + x2)
  posterior_scaled <- .lm_coefs_to_posterior(coef_scaled, formula_scale)
  posterior_transformed <- BayesTools:::.bt_transform_scale_posterior(posterior_scaled, formula_scale)

  # Compare
  expect_equal(
    unname(posterior_transformed[1, ]),
    unname(.reorder_lm_coefs(coef_unscaled, posterior_transformed)),
    tolerance = 1e-10
  )
})


test_that("lm validation: two-way interaction (both scaled)", {

  set.seed(44)
  df <- data.frame(
    x1 = rnorm(500, mean = 5, sd = 2),
    x2 = rnorm(500, mean = -3, sd = 4)
  )
  df$y <- 3 + 0.8 * scale(df$x1) - 0.5 * scale(df$x2) +
          0.3 * scale(df$x1) * scale(df$x2) + rnorm(500, 0, 0.5)

  # Fit with scaled predictors
  fit_scaled <- lm(y ~ scale(x1) * scale(x2), data = df)
  coef_scaled <- coef(fit_scaled)

  # Fit with unscaled predictors (ground truth)
  fit_unscaled <- lm(y ~ x1 * x2, data = df)
  coef_unscaled <- coef(fit_unscaled)

  # Transform
  formula_scale <- .make_formula_scale(df, c("x1", "x2"), ~ x1 * x2)
  posterior_scaled <- .lm_coefs_to_posterior(coef_scaled, formula_scale)
  posterior_transformed <- BayesTools:::.bt_transform_scale_posterior(posterior_scaled, formula_scale)

  # Compare all coefficients
  expect_equal(
    unname(posterior_transformed[1, ]),
    unname(.reorder_lm_coefs(coef_unscaled, posterior_transformed)),
    tolerance = 1e-10
  )
})


test_that("lm validation: two-way interaction (partial scaling)", {

  set.seed(45)
  df <- data.frame(
    x1 = rnorm(500, mean = 8, sd = 3),
    x2 = rnorm(500, mean = -2, sd = 5)
  )
  # Only x1 is scaled
  df$y <- 1 + 0.6 * scale(df$x1) - 0.4 * df$x2 +
          0.25 * scale(df$x1) * df$x2 + rnorm(500, 0, 0.4)

  # Fit with partial scaling (only x1 scaled)
  fit_scaled <- lm(y ~ scale(x1) * x2, data = df)
  coef_scaled <- coef(fit_scaled)

  # Fit with unscaled predictors (ground truth)
  fit_unscaled <- lm(y ~ x1 * x2, data = df)
  coef_unscaled <- coef(fit_unscaled)

  # Transform - only x1 is in formula_scale
  formula_scale <- .make_formula_scale(df, "x1", ~ x1 * x2)  # Only x1 scaled
  posterior_scaled <- .lm_coefs_to_posterior(coef_scaled, formula_scale)
  posterior_transformed <- BayesTools:::.bt_transform_scale_posterior(posterior_scaled, formula_scale)

  # Compare
  expect_equal(
    unname(posterior_transformed[1, ]),
    unname(.reorder_lm_coefs(coef_unscaled, posterior_transformed)),
    tolerance = 1e-10
  )
})


test_that("lm validation: three-way interaction (all scaled)", {

  set.seed(46)
  df <- data.frame(
    x1 = rnorm(500, mean = 3, sd = 2),
    x2 = rnorm(500, mean = -5, sd = 3),
    x3 = rnorm(500, mean = 10, sd = 4)
  )
  df$y <- 2 +
          0.5 * scale(df$x1) - 0.3 * scale(df$x2) + 0.4 * scale(df$x3) +
          0.2 * scale(df$x1) * scale(df$x2) +
          0.15 * scale(df$x1) * scale(df$x3) +
          0.1 * scale(df$x2) * scale(df$x3) +
          0.08 * scale(df$x1) * scale(df$x2) * scale(df$x3) +
          rnorm(500, 0, 0.3)

  # Fit with scaled predictors
  fit_scaled <- lm(y ~ scale(x1) * scale(x2) * scale(x3), data = df)
  coef_scaled <- coef(fit_scaled)

  # Fit with unscaled predictors (ground truth)
  fit_unscaled <- lm(y ~ x1 * x2 * x3, data = df)
  coef_unscaled <- coef(fit_unscaled)

  # Transform
  formula_scale <- .make_formula_scale(df, c("x1", "x2", "x3"), ~ x1 * x2 * x3)
  posterior_scaled <- .lm_coefs_to_posterior(coef_scaled, formula_scale)
  posterior_transformed <- BayesTools:::.bt_transform_scale_posterior(posterior_scaled, formula_scale)

  # Compare all coefficients
  expect_equal(
    unname(posterior_transformed[1, ]),
    unname(.reorder_lm_coefs(coef_unscaled, posterior_transformed)),
    tolerance = 1e-10
  )
})


test_that("lm validation: three-way interaction (partial scaling)", {

  set.seed(47)
  df <- data.frame(
    x1 = rnorm(500, mean = 4, sd = 2),
    x2 = rnorm(500, mean = -3, sd = 3),
    x3 = rnorm(500, mean = 7, sd = 1)  # This one not scaled
  )
  # x1 and x2 scaled, x3 not scaled
  df$y <- 1 +
          0.4 * scale(df$x1) - 0.2 * scale(df$x2) + 0.3 * df$x3 +
          0.15 * scale(df$x1) * scale(df$x2) +
          0.12 * scale(df$x1) * df$x3 +
          0.08 * scale(df$x2) * df$x3 +
          0.05 * scale(df$x1) * scale(df$x2) * df$x3 +
          rnorm(500, 0, 0.2)

  # Fit with partial scaling
  fit_scaled <- lm(y ~ scale(x1) * scale(x2) * x3, data = df)
  coef_scaled <- coef(fit_scaled)

  # Fit with unscaled predictors (ground truth)
  fit_unscaled <- lm(y ~ x1 * x2 * x3, data = df)
  coef_unscaled <- coef(fit_unscaled)

  # Transform - only x1 and x2 are scaled
  formula_scale <- .make_formula_scale(df, c("x1", "x2"), ~ x1 * x2 * x3)
  posterior_scaled <- .lm_coefs_to_posterior(coef_scaled, formula_scale)
  posterior_transformed <- BayesTools:::.bt_transform_scale_posterior(posterior_scaled, formula_scale)

  # Compare all coefficients
  expect_equal(
    unname(posterior_transformed[1, ]),
    unname(.reorder_lm_coefs(coef_unscaled, posterior_transformed)),
    tolerance = 1e-10
  )
})


test_that("lm validation: four-way interaction", {

  set.seed(48)
  df <- data.frame(
    x1 = rnorm(1000, mean = 2, sd = 1),
    x2 = rnorm(1000, mean = -4, sd = 2),
    x3 = rnorm(1000, mean = 6, sd = 3),
    x4 = rnorm(1000, mean = -1, sd = 0.5)
  )
  # Complex model with 4-way interaction
  df$y <- 3 +
          0.3 * scale(df$x1) - 0.2 * scale(df$x2) +
          0.4 * scale(df$x3) - 0.1 * scale(df$x4) +
          0.05 * scale(df$x1) * scale(df$x2) * scale(df$x3) * scale(df$x4) +
          rnorm(1000, 0, 0.5)

  # Fit with scaled predictors
  fit_scaled <- lm(y ~ scale(x1) * scale(x2) * scale(x3) * scale(x4), data = df)
  coef_scaled <- coef(fit_scaled)

  # Fit with unscaled predictors (ground truth)
  fit_unscaled <- lm(y ~ x1 * x2 * x3 * x4, data = df)
  coef_unscaled <- coef(fit_unscaled)

  # Transform
  formula_scale <- .make_formula_scale(df, c("x1", "x2", "x3", "x4"), ~ x1 * x2 * x3 * x4)
  posterior_scaled <- .lm_coefs_to_posterior(coef_scaled, formula_scale)
  posterior_transformed <- BayesTools:::.bt_transform_scale_posterior(posterior_scaled, formula_scale)

  # Compare all coefficients
  expect_equal(
    unname(posterior_transformed[1, ]),
    unname(.reorder_lm_coefs(coef_unscaled, posterior_transformed)),
    tolerance = 1e-10
  )
})


test_that("lm validation: five-way interaction", {

  set.seed(49)
  df <- data.frame(
    x1 = rnorm(2000, mean = 1, sd = 0.5),
    x2 = rnorm(2000, mean = -2, sd = 1),
    x3 = rnorm(2000, mean = 3, sd = 1.5),
    x4 = rnorm(2000, mean = -1, sd = 0.3),
    x5 = rnorm(2000, mean = 4, sd = 2)
  )
  df$y <- 2 +
          0.2 * scale(df$x1) - 0.1 * scale(df$x2) +
          0.3 * scale(df$x3) - 0.15 * scale(df$x4) + 0.1 * scale(df$x5) +
          0.02 * scale(df$x1) * scale(df$x2) * scale(df$x3) * scale(df$x4) * scale(df$x5) +
          rnorm(2000, 0, 0.5)

  # Fit with scaled predictors
  fit_scaled <- lm(y ~ scale(x1) * scale(x2) * scale(x3) * scale(x4) * scale(x5), data = df)
  coef_scaled <- coef(fit_scaled)

  # Fit with unscaled predictors (ground truth)
  fit_unscaled <- lm(y ~ x1 * x2 * x3 * x4 * x5, data = df)
  coef_unscaled <- coef(fit_unscaled)

  # Transform - the name-paired map has no order-dependent cost: no warning
  formula_scale <- .make_formula_scale(df, c("x1", "x2", "x3", "x4", "x5"), ~ x1 * x2 * x3 * x4 * x5)
  posterior_scaled <- .lm_coefs_to_posterior(coef_scaled, formula_scale)

  expect_no_warning(
    posterior_transformed <- BayesTools:::.bt_transform_scale_posterior(posterior_scaled, formula_scale)
  )

  # The transformation reproduces the ground-truth coefficients
  expect_equal(
    unname(posterior_transformed[1, ]),
    unname(.reorder_lm_coefs(coef_unscaled, posterior_transformed)),
    tolerance = 1e-10
  )
})


test_that("lm validation: complex model from user example", {

  # This is the exact example pattern from the user's request
  set.seed(1)
  df_orig <- data.frame(
    x1 = rnorm(1000, mean =   3, sd = 5),
    x2 = rnorm(1000, mean = -10, sd = 80),
    x3 = rnorm(1000, mean = -20, sd = 0.07),
    x4 = rnorm(1000, mean =  50, sd = 30),
    x5 = rnorm(1000, mean =  20, sd = 0.2)
  )

  # DGP with specific structure
  df_orig$y <- with(
    df_orig,
    5 - 0.1 * scale(x1) + 0.2 * scale(x2) + 0.3 * scale(x1) * scale(x2) -
    0.25 * scale(x3) * scale(x4) * scale(x5) + 0.40 * scale(x3) * scale(x4) +
    rnorm(1000, 0, 1)
  )

  # Fit the model with scaled predictors (matching DGP)
  fit_scaled <- lm(y ~ scale(x1) * scale(x2) + scale(x3) * scale(x4) * scale(x5), data = df_orig)
  coef_scaled <- coef(fit_scaled)

  # Fit with unscaled predictors (ground truth)
  fit_unscaled <- lm(y ~ x1 * x2 + x3 * x4 * x5, data = df_orig)
  coef_unscaled <- coef(fit_unscaled)

  # Transform
  formula_scale <- .make_formula_scale(df_orig, c("x1", "x2", "x3", "x4", "x5"), ~ x1 * x2 + x3 * x4 * x5)
  posterior_scaled <- .lm_coefs_to_posterior(coef_scaled, formula_scale)
  posterior_transformed <- BayesTools:::.bt_transform_scale_posterior(posterior_scaled, formula_scale)

  # Compare all coefficients
  expect_equal(
    unname(posterior_transformed[1, ]),
    unname(.reorder_lm_coefs(coef_unscaled, posterior_transformed)),
    tolerance = 1e-10
  )
})


test_that("lm validation: factor + scaled continuous interaction", {

  set.seed(50)
  df <- data.frame(
    x1 = rnorm(500, mean = 5, sd = 3),
    f1 = factor(sample(letters[1:2], 500, TRUE))
  )
  df$y <- 2 + 0.5 * scale(df$x1) +
          ifelse(df$f1 == "b", 0.3, 0) +
          ifelse(df$f1 == "b", 0.2, 0) * scale(df$x1) +
          rnorm(500, 0, 0.4)

  # Fit with scaled predictor
  fit_scaled <- lm(y ~ scale(x1) * f1, data = df)
  coef_scaled <- coef(fit_scaled)

  # Fit with unscaled predictor (ground truth)
  fit_unscaled <- lm(y ~ x1 * f1, data = df)
  coef_unscaled <- coef(fit_unscaled)

  # Transform - only x1 is scaled (f1 is factor, not scaled)
  formula_scale <- .make_formula_scale(df, "x1", ~ x1 * f1)
  posterior_scaled <- .lm_coefs_to_posterior(coef_scaled, formula_scale)
  posterior_transformed <- BayesTools:::.bt_transform_scale_posterior(posterior_scaled, formula_scale)

  # Compare
  expect_equal(
    unname(posterior_transformed[1, ]),
    unname(.reorder_lm_coefs(coef_unscaled, posterior_transformed)),
    tolerance = 1e-10
  )
})


test_that("lm validation: factor + unscaled continuous interaction", {

  set.seed(51)
  df <- data.frame(
    x1 = rnorm(500, mean = 8, sd = 2),  # Will NOT be scaled
    x2 = rnorm(500, mean = -3, sd = 4), # Will be scaled
    f1 = factor(sample(letters[1:2], 500, TRUE))
  )
  df$y <- 1 + 0.3 * df$x1 + 0.4 * scale(df$x2) +
          ifelse(df$f1 == "b", 0.5, 0) +
          ifelse(df$f1 == "b", 0.1, 0) * df$x1 +
          ifelse(df$f1 == "b", 0.15, 0) * scale(df$x2) +
          rnorm(500, 0, 0.3)

  # Fit with partial scaling (only x2 scaled)
  fit_scaled <- lm(y ~ x1 * f1 + scale(x2) * f1, data = df)
  coef_scaled <- coef(fit_scaled)

  # Fit with unscaled predictors (ground truth)
  fit_unscaled <- lm(y ~ x1 * f1 + x2 * f1, data = df)
  coef_unscaled <- coef(fit_unscaled)

  # Transform - only x2 is scaled
  formula_scale <- .make_formula_scale(df, "x2", ~ x1 * f1 + x2 * f1)
  posterior_scaled <- .lm_coefs_to_posterior(coef_scaled, formula_scale)
  posterior_transformed <- BayesTools:::.bt_transform_scale_posterior(posterior_scaled, formula_scale)

  # Compare
  expect_equal(
    unname(posterior_transformed[1, ]),
    unname(.reorder_lm_coefs(coef_unscaled, posterior_transformed)),
    tolerance = 1e-10
  )
})


test_that("lm validation: multi-level factor with scaled continuous", {

  set.seed(52)
  df <- data.frame(
    x1 = rnorm(600, mean = 3, sd = 5),
    f1 = factor(sample(letters[1:3], 600, TRUE))
  )
  df$y <- 2 + 0.6 * scale(df$x1) +
          ifelse(df$f1 == "b", 0.4, ifelse(df$f1 == "c", -0.3, 0)) +
          ifelse(df$f1 == "b", 0.2, ifelse(df$f1 == "c", 0.1, 0)) * scale(df$x1) +
          rnorm(600, 0, 0.5)

  # Fit with scaled predictor
  fit_scaled <- lm(y ~ scale(x1) * f1, data = df)
  coef_scaled <- coef(fit_scaled)

  # Fit with unscaled predictor (ground truth)
  fit_unscaled <- lm(y ~ x1 * f1, data = df)
  coef_unscaled <- coef(fit_unscaled)

  # Transform
  formula_scale <- .make_formula_scale(df, "x1", ~ x1 * f1)
  posterior_scaled <- .lm_coefs_to_posterior(coef_scaled, formula_scale)
  posterior_transformed <- BayesTools:::.bt_transform_scale_posterior(posterior_scaled, formula_scale)

  # Compare
  expect_equal(
    unname(posterior_transformed[1, ]),
    unname(.reorder_lm_coefs(coef_unscaled, posterior_transformed)),
    tolerance = 1e-10
  )
})


test_that("lm validation: two factors with scaled continuous interaction", {

  set.seed(53)
  df <- data.frame(
    x1 = rnorm(800, mean = 10, sd = 4),
    f1 = factor(sample(letters[1:2], 800, TRUE)),
    f2 = factor(sample(letters[1:3], 800, TRUE))
  )
  # Complex model with factor-factor and factor-continuous interactions
  df$y <- 3 + 0.5 * scale(df$x1) + rnorm(800, 0, 0.6)

  # Fit with scaled predictor - full three-way interaction
  fit_scaled <- lm(y ~ scale(x1) * f1 * f2, data = df)
  coef_scaled <- coef(fit_scaled)

  # Fit with unscaled predictor (ground truth)
  fit_unscaled <- lm(y ~ x1 * f1 * f2, data = df)
  coef_unscaled <- coef(fit_unscaled)

  # Transform
  formula_scale <- .make_formula_scale(df, "x1", ~ x1 * f1 * f2)
  posterior_scaled <- .lm_coefs_to_posterior(coef_scaled, formula_scale)
  posterior_transformed <- BayesTools:::.bt_transform_scale_posterior(posterior_scaled, formula_scale)

  # Compare
  expect_equal(
    unname(posterior_transformed[1, ]),
    unname(.reorder_lm_coefs(coef_unscaled, posterior_transformed)),
    tolerance = 1e-10
  )
})


test_that("lm validation: complex model with factors and mixed scaling", {

  # Comprehensive test with the user's data structure
  set.seed(1)
  df <- data.frame(
    x1 = rnorm(1000, mean =   3, sd = 5),
    x2 = rnorm(1000, mean = -10, sd = 80),
    x3 = rnorm(1000, mean = -20, sd = 0.07),
    x4 = rnorm(1000, mean =  50, sd = 30),
    x5 = rnorm(1000, mean =  20, sd = 0.2),
    f1 = factor(sample(letters[1:2], 1000, TRUE)),
    f2 = factor(sample(letters[1:3], 1000, TRUE))
  )

  # Model with scaled continuous, unscaled continuous, and factors
  # x1, x2, x3 are scaled; x4, x5 are NOT scaled
  df$y <- 5 +
          0.3 * scale(df$x1) - 0.2 * scale(df$x2) + 0.1 * scale(df$x3) +
          0.15 * df$x4 - 0.1 * df$x5 +
          ifelse(df$f1 == "b", 0.4, 0) +
          0.2 * scale(df$x1) * ifelse(df$f1 == "b", 1, 0) +
          0.1 * df$x4 * ifelse(df$f1 == "b", 1, 0) +
          rnorm(1000, 0, 1)

  # Fit with partial scaling
  fit_scaled <- lm(y ~ scale(x1) * f1 + scale(x2) + scale(x3) + x4 * f1 + x5, data = df)
  coef_scaled <- coef(fit_scaled)

  # Fit with unscaled predictors (ground truth)
  fit_unscaled <- lm(y ~ x1 * f1 + x2 + x3 + x4 * f1 + x5, data = df)
  coef_unscaled <- coef(fit_unscaled)

  # Transform - only x1, x2, x3 are scaled
  formula_scale <- .make_formula_scale(df, c("x1", "x2", "x3"), ~ x1 * f1 + x2 + x3 + x4 * f1 + x5)
  posterior_scaled <- .lm_coefs_to_posterior(coef_scaled, formula_scale)
  posterior_transformed <- BayesTools:::.bt_transform_scale_posterior(posterior_scaled, formula_scale)

  # Compare
  expect_equal(
    unname(posterior_transformed[1, ]),
    unname(.reorder_lm_coefs(coef_unscaled, posterior_transformed)),
    tolerance = 1e-10
  )
})


test_that("lm validation: factor interactions with multiple scaled continuous", {

  set.seed(54)
  df <- data.frame(
    x1 = rnorm(800, mean = 5, sd = 3),
    x2 = rnorm(800, mean = -2, sd = 6),
    f1 = factor(sample(letters[1:2], 800, TRUE))
  )
  # Continuous-continuous and continuous-factor interactions
  df$y <- 2 +
          0.4 * scale(df$x1) - 0.3 * scale(df$x2) +
          0.25 * scale(df$x1) * scale(df$x2) +
          ifelse(df$f1 == "b", 0.5, 0) +
          0.15 * scale(df$x1) * ifelse(df$f1 == "b", 1, 0) +
          0.1 * scale(df$x2) * ifelse(df$f1 == "b", 1, 0) +
          rnorm(800, 0, 0.5)

  # Fit with scaled predictors - three-way interaction x1 * x2 * f1
  fit_scaled <- lm(y ~ scale(x1) * scale(x2) * f1, data = df)
  coef_scaled <- coef(fit_scaled)

  # Fit with unscaled predictors (ground truth)
  fit_unscaled <- lm(y ~ x1 * x2 * f1, data = df)
  coef_unscaled <- coef(fit_unscaled)

  # Transform
  formula_scale <- .make_formula_scale(df, c("x1", "x2"), ~ x1 * x2 * f1)
  posterior_scaled <- .lm_coefs_to_posterior(coef_scaled, formula_scale)
  posterior_transformed <- BayesTools:::.bt_transform_scale_posterior(posterior_scaled, formula_scale)

  # Compare
  expect_equal(
    unname(posterior_transformed[1, ]),
    unname(.reorder_lm_coefs(coef_unscaled, posterior_transformed)),
    tolerance = 1e-10
  )
})


# A fit that stores only the fitted design (no automatic scaling), as JAGS_fit()
# stores a formula that was standardized by hand.
.manual_scale_carrier_fit <- function(carrier){

  fit <- test_fit_from_chains(coda::mcmc.list(coda::mcmc(as.matrix(carrier))))
  for(name in c("prior_list", "formula_design", "formula_scale")){
    attr(fit, name) <- attr(carrier, name)
  }
  fit <- .bt_attach_parameter_map(fit)
  fit <- .bt_attach_draw_geometry(fit)
  .bt_attach_fit_contract(fit)
}

test_that("a hand-built formula_scale is completed with the fitted log-intercept structure", {

  set.seed(3)
  df <- data.frame(x = rnorm(48, mean = 10, sd = 3))
  m <- mean(df$x)
  s <- stats::sd(df$x)
  manual_scale <- list(mu = list(mu_x = list(mean = m, sd = s)))
  formula <- ~ x
  attr(formula, "log(intercept)") <- TRUE
  priors <- list(
    intercept = prior("normal", list(1, 0.5), list(0, Inf)),
    x         = prior("normal", list(0, 1))
  )
  draws <- cbind(mu_intercept = c(1.2, 0.8, 1.0), mu_x = c(0.1, -0.2, 0.05))

  manual_fit <- .manual_scale_carrier_fit(JAGS_formula_draws(
    draws, formula, "mu", data.frame(x = (df$x - m) / s), priors))
  auto_fit <- .manual_scale_carrier_fit(JAGS_formula_draws(
    draws, formula, "mu", df, priors, formula_scale = list(x = TRUE)))
  expect_identical(names(attributes(attr(manual_fit, "formula_scale")$mu)), "unscale_design")

  # the log intercept is unscaled as exp(log(a) - b m / s), not linearly
  transformed <- transform_scale_samples(manual_fit, formula_scale = manual_scale)
  expect_equal(unname(transformed[, "mu_intercept"]),
    exp(log(draws[, "mu_intercept"]) - draws[, "mu_x"] * m / s), tolerance = 1e-12)
  expect_equal(unname(transformed[, "mu_x"]), draws[, "mu_x"] / s, tolerance = 1e-12)
  expect_equal(transformed, transform_scale_samples(auto_fit), tolerance = 1e-12)

  prior_samples <- transform_prior_samples(manual_fit, n_samples = 500, seed = 1,
    formula_scale = manual_scale)
  expect_true(all(prior_samples[, "mu_intercept"] > 0))
  expect_equal(prior_samples, transform_prior_samples(auto_fit, n_samples = 500, seed = 1),
    tolerance = 1e-12)
})

test_that("a formula_scale override must name every standardized predictor of the fit", {

  df <- data.frame(
    x1 = c(1, 3, 7, 2, 6, 11, 4, 5, 9, 8),
    x2 = c(10, 12, 9, 20, 15, 11, 30, 8, 25, 13)
  )
  priors <- list(
    intercept = prior("normal", list(0, 1)), x1 = prior("normal", list(0, 1)),
    x2 = prior("normal", list(0, 1)), "x1:x2" = prior("normal", list(0, 1))
  )
  scaled <- JAGS_formula(~ x1 * x2, "mu", df, priors, formula_scale = list(x1 = TRUE, x2 = TRUE))
  draws <- cbind(mu_intercept = 1, mu_x1 = 0.5, mu_x2 = -0.3, mu_x1__xXx__x2 = 0.2)
  fit <- .manual_scale_carrier_fit(JAGS_formula_draws(
    draws, ~ x1 * x2, "mu", df, priors, formula_scale = list(x1 = TRUE, x2 = TRUE)))

  full <- list(mu = scaled$formula_scale)
  expect_identical(transform_scale_samples(fit, formula_scale = full), transform_scale_samples(fit))

  partial <- scaled$formula_scale
  partial$mu_x2 <- NULL
  message <- paste0(
    "The 'formula_scale' entry for parameter 'mu' omits the standardized predictor 'mu_x2' of the fitted model. ",
    "Supply the mean and SD of every standardized predictor, ",
    "or leave 'formula_scale' unspecified to use the fitted values."
  )
  expect_error(transform_scale_samples(fit, formula_scale = list(mu = partial)), message, fixed = TRUE)
  # F318 (2): a classed refusal naming the parameter and the omitted predictors
  condition <- tryCatch(transform_scale_samples(fit, formula_scale = list(mu = partial)), error = identity)
  expect_s3_class(condition, "BayesTools_formula_transform_unavailable")
  expect_identical(condition$reason, "incomplete_formula_scale")
  expect_identical(condition$parameter, "mu")
  expect_identical(condition$predictors, "mu_x2")
  expect_error(transform_prior_samples(fit, n_samples = 10, seed = 1, formula_scale = list(mu = partial)),
    message, fixed = TRUE)
  none <- list()
  expect_error(transform_scale_samples(fit, formula_scale = list(mu = none)), "'mu_x1', 'mu_x2'", fixed = TRUE)
})
