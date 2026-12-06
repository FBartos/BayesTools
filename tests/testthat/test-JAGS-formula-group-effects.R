skip_if_not_test_profile("unit")

# ============================================================================ #
# TEST FILE: JAGS Formula - group-level effects of a random-effect block
# ============================================================================ #
#
# PURPOSE:
#   JAGS_formula_group_effects() returns the coefficients prediction multiplies
#   by a block's design: latent effects times SDs or monitored coefficients,
#   for the fitted groups, on the fitted and the original predictor scale, and
#   refuses blocks without one coefficient vector per group.
# ============================================================================ #

group_effects_data <- function(){
  data.frame(
    x = c(1.5, 4, 2.5, 7, 3, 5.5, 6, 2, 8, 4.5, 3.5, 6.5),
    h = factor(rep(c("u", "v"), each = 6)),
    # 'g4' is declared without fitting rows
    g = factor(rep(c("g1", "g2", "g3"), each = 4), levels = c("g1", "g2", "g3", "g4"))
  )
}

group_effects_sd_prior <- function(){
  prior("normal", list(0, 1), list(0, Inf))
}

# Two blocks on one grouping factor: 'g' with latent effects and 'gh' with
# monitored coefficients; x is standardized.
group_effects_compile <- function(formula = ~ 1 + x + h + (1 + x || g) +
                                    random(1 + h | g, name = "gh", covariance = "diag"),
                                  random_prior = prior_random(
                                    sd = group_effects_sd_prior(),
                                    gh = random_block(
                                      sd = group_effects_sd_prior(),
                                      monitor = random_monitor(latent = FALSE, coefficients = TRUE,
                                                               correlation = FALSE)
                                    )
                                  )){
  JAGS_formula(
    formula    = formula,
    parameter  = "mu",
    data       = group_effects_data(),
    prior_list = list(
      intercept = prior("normal", list(0, 5)),
      x         = prior("normal", list(0, 1)),
      h         = prior_factor("normal", list(0, 1), contrast = "treatment")
    ),
    prior_random  = random_prior,
    formula_scale = list(x = TRUE)
  )
}

group_effects_fit <- function(formula_result, posterior){
  fit <- coda::mcmc(posterior)
  attr(fit, "formula_design") <- list(mu = formula_result$formula_design)
  attr(fit, "formula_scale")  <- list(mu = formula_result$formula_scale)
  attr(fit, "prior_list")     <- formula_result$prior_list
  fit
}

group_effects_block <- function(formula_result, block){
  random_terms <- formula_result$formula_design$random_effects
  random_terms[[match(block, vapply(random_terms, `[[`, character(1), "block_name"))]]
}

# three draws: the fixed coefficients, the SDs and latent effects of 'g'
# (groups x columns), and the coefficients of 'gh'
group_effects_draws <- function(formula_result){
  g <- group_effects_block(formula_result, "g")
  gh <- group_effects_block(formula_result, "gh")
  n_draws <- 3L
  z_names <- BayesTools:::.bt_random_effect_latent_names(g, n_groups = 4L, n_columns = 2L)
  coefficient_names <- BayesTools:::.bt_random_effect_coefficient_names(gh, n_groups = 4L, n_columns = 2L)
  values <- list(
    mu_intercept = c(1, 2, 3),
    mu_x         = c(.5, -.5, .25),
    mu_h         = c(.2, .1, -.3)
  )
  values[g$sd_parameter_names] <- list(c(.5, 1, 2), c(.3, .2, .1))
  values[as.vector(z_names)] <- lapply(seq_along(z_names), function(i) c(-1, .5, 2) * i / 8 - .3)
  values[as.vector(coefficient_names)] <- lapply(seq_along(coefficient_names), function(i) c(1, -2, .5) * i / 10)
  posterior <- do.call(cbind, values)
  stopifnot(nrow(posterior) == n_draws)
  list(posterior = posterior, z_names = z_names, coefficient_names = coefficient_names,
       sd_names = g$sd_parameter_names)
}

# effects x the block design of each row, as prediction adds them
group_effects_contribution <- function(effects, design, groups){
  rows <- match(as.character(groups), dimnames(effects)[[1L]])
  out <- matrix(0, nrow = nrow(design), ncol = dim(effects)[3L])
  for(column in seq_len(ncol(design))){
    out <- out + design[, column] * effects[rows, column, ]
  }
  out
}

test_that("group effects are the latent effects times SDs, or the monitored coefficients", {

  formula_result <- group_effects_compile()
  draws <- group_effects_draws(formula_result)
  fit <- group_effects_fit(formula_result, draws$posterior)
  posterior <- draws$posterior

  effects <- JAGS_formula_group_effects(fit, "mu", block = "g", scale = "fitted")
  # the declared level without fitting rows is a new level for prediction
  expect_identical(dim(effects), c(3L, 2L, 3L))
  expect_identical(dimnames(effects), list(c("g1", "g2", "g3"), c("(Intercept)", "x"), NULL))
  for(group in 1:3){
    for(column in 1:2){
      expect_identical(
        effects[group, column, ],
        unname(posterior[, draws$z_names[group, column]] * posterior[, draws$sd_names[column]])
      )
    }
  }

  monitored <- JAGS_formula_group_effects(fit, "mu", block = "gh", scale = "fitted")
  expect_identical(dimnames(monitored), list(c("g1", "g2", "g3"), c("(Intercept)", "hv"), NULL))
  for(group in 1:3){
    expect_identical(unname(monitored[group, , ]),
                     t(unname(posterior[, draws$coefficient_names[group, ]])))
  }
  # a block without a standardized predictor has one scale
  expect_identical(JAGS_formula_group_effects(fit, "mu", block = "gh"), monitored)
})

test_that("original-scale group effects are the deviations at zero of the original predictors", {

  formula_result <- group_effects_compile()
  draws <- group_effects_draws(formula_result)
  fit <- group_effects_fit(formula_result, draws$posterior)
  scale_x <- formula_result$formula_scale$mu_x

  fitted <- JAGS_formula_group_effects(fit, "mu", block = "g", scale = "fitted")
  original <- JAGS_formula_group_effects(fit, "mu", block = "g")
  expect_identical(dimnames(original), dimnames(fitted))
  # u0 + u1 (x - m) / s = (u0 - u1 m / s) + (u1 / s) x
  expect_equal(original[, "(Intercept)", ],
               fitted[, "(Intercept)", ] - fitted[, "x", ] * scale_x$mean / scale_x$sd,
               tolerance = 1e-12)
  expect_equal(original[, "x", ], fitted[, "x", ] / scale_x$sd, tolerance = 1e-12)
})

test_that("group effects times the block design are the block contributions of prediction", {

  formula_result <- group_effects_compile()
  draws <- group_effects_draws(formula_result)
  fit <- group_effects_fit(formula_result, draws$posterior)
  data <- group_effects_data()
  new_data <- data.frame(
    x = c(0, 10, 3.3, 5),
    h = c("v", "u", "v", "u"),
    g = factor(c("g3", "g1", "g2", "g3"), levels = c("g1", "g2", "g3", "g4"))
  )

  for(block in c("g", "gh")){
    for(rows in list(data, new_data)){
      contribution <- JAGS_predict_formula(
        fit, "mu", data = rows, prior_list = formula_result$prior_list,
        formula_target = "conditional", blocks = block, components = TRUE
      )$random
      for(scale in c("fitted", "original")){
        effects <- JAGS_formula_group_effects(fit, "mu", block = block, scale = scale)
        design <- JAGS_formula_design_matrix(fit, "mu", data = rows, block = block, scale = scale)
        expect_lt(
          max(abs(group_effects_contribution(effects, design, rows$g) - contribution)),
          1e-12
        )
      }
    }
  }
})

test_that("group effects refuse blocks without one coefficient vector per group", {

  formula_result <- group_effects_compile()
  draws <- group_effects_draws(formula_result)

  # draws without the latent effects or coefficients of the block
  unmonitored <- group_effects_fit(
    formula_result,
    draws$posterior[, setdiff(colnames(draws$posterior), as.vector(draws$z_names)), drop = FALSE]
  )
  expect_error(JAGS_formula_group_effects(unmonitored, "mu", block = "g"),
               class = "BayesTools_refit_monitoring")
  expect_identical(dim(JAGS_formula_group_effects(unmonitored, "mu", block = "gh")), c(3L, 2L, 3L))

  # a structured covariance (decision D5)
  structured_result <- group_effects_compile(~ 1 + x + h + cs(h | g),
                                             prior_random(sd = group_effects_sd_prior()))
  structured <- group_effects_fit(structured_result, draws$posterior[, 1:3])
  condition <- tryCatch(
    JAGS_formula_group_effects(structured, "mu", block = "g"),
    error = function(e) e
  )
  expect_s3_class(condition, c("BayesTools_group_effects_unavailable", "BayesTools_prediction_unavailable"))
  expect_identical(condition$reason, "structured_block")
  expect_identical(condition$block, "g")
  expect_identical(condition$structure, "cs")
  expect_identical(
    conditionMessage(condition),
    paste0("Group-level effects of random-effect block 'g' are unavailable: blocks with ",
           "a structured covariance ('cs') are not supported. Use JAGS_predict_formula() ",
           "with 'blocks = \"g\"' and 'components = TRUE' for the contributions of the block.")
  )

  # a scaled slope without an intercept has no original-scale effects in its
  # own columns
  slope_result <- group_effects_compile(~ 1 + x + h + (0 + x | g),
                                         prior_random(sd = group_effects_sd_prior()))
  slope_block <- group_effects_block(slope_result, "g")
  slope_z <- as.vector(BayesTools:::.bt_random_effect_latent_names(slope_block, n_groups = 4L, n_columns = 1L))
  slope_posterior <- cbind(draws$posterior[, 1:3],
                           matrix(.5, nrow = 3, ncol = 1, dimnames = list(NULL, slope_block$sd_parameter_names)),
                           matrix(seq(-1, 1, length.out = 12), nrow = 3, dimnames = list(NULL, slope_z)))
  slope_fit <- group_effects_fit(slope_result, slope_posterior)
  expect_identical(dim(JAGS_formula_group_effects(slope_fit, "mu", block = "g", scale = "fitted")), c(3L, 1L, 3L))
  condition <- tryCatch(JAGS_formula_group_effects(slope_fit, "mu", block = "g"), error = function(e) e)
  expect_s3_class(condition, "BayesTools_formula_transform_unavailable")
  expect_identical(condition$reason, "original_scale_not_representable")
  expect_identical(
    conditionMessage(condition),
    paste0("Group-level effects of random-effect block 'g' of formula parameter 'mu' are ",
           "unavailable on the original predictor scale: its columns cannot represent the ",
           "original-scale effects. Use 'scale = \"fitted\"'.")
  )

  # arguments
  fit <- group_effects_fit(formula_result, draws$posterior)
  expect_error(JAGS_formula_group_effects(fit, "mu", block = "s"),
               "The formula of parameter 'mu' has no random-effect block 's'; its blocks are 'g', 'gh'.",
               fixed = TRUE)
  expect_error(JAGS_formula_group_effects(fit, "mu"), "block", fixed = TRUE)
  expect_error(JAGS_formula_group_effects(fit, "mu", block = "g", scale = "standardized"),
               "'arg' should be one of")
})
