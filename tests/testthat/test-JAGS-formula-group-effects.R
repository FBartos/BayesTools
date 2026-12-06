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

# a block (1 + x || g) with monitored coefficients 'values' (draws x 4: the
# intercepts of groups a and b, then their slopes) and the standardized x of
# 'x_values'
group_effects_monitored_draws <- function(x_values, values){
  data <- data.frame(x = rep(x_values, 2), g = factor(rep(c("a", "b"), each = length(x_values))))
  posterior <- cbind(
    mu_intercept = 0, mu_x = 0,
    "mu__xREx__g_xRE_COEFx[1,1]" = values[, 1], "mu__xREx__g_xRE_COEFx[2,1]" = values[, 2],
    "mu__xREx__g_xRE_COEFx[1,2]" = values[, 3], "mu__xREx__g_xRE_COEFx[2,2]" = values[, 4]
  )
  JAGS_formula_draws(
    posterior, ~ x + (1 + x || g), "mu", data,
    list(intercept = prior("normal", list(0, 1)), x = prior("normal", list(0, 1))),
    formula_scale = list(x = TRUE),
    prior_random = prior_random(sd = group_effects_sd_prior())
  )
}

test_that("original-scale group effects outside double precision are refused", {

  message <- paste0(
    "Group-level effects of random-effect block 'g' of formula parameter 'mu' are ",
    "unavailable on the original predictor scale: the map to the original scale ",
    "takes an effect outside the range of double precision. Use 'scale = \"fitted\"'."
  )
  # x has SD 0.0179 and the slopes 1e307 overflow when divided by it; x has SD
  # 8.9e99 and the slopes 1e-245 underflow to zero when divided by it
  cases <- list(
    overflow  = list(x = c(-0.02, 0, 0.02), slope = 1e307),
    underflow = list(x = c(-1e100, 0, 1e100), slope = 1e-245)
  )
  for(case in names(cases)){
    slope <- cases[[case]]$slope
    draws <- group_effects_monitored_draws(cases[[case]]$x, cbind(0, 0, c(slope, slope), c(-slope, -slope)))
    fitted <- JAGS_formula_group_effects(draws, "mu", block = "g", scale = "fitted")
    expect_identical(fitted[, "x", 1], c(a = slope, b = -slope), info = case)
    # prediction on the fitted scale stays finite and nonzero
    contribution <- JAGS_predict_formula(draws, "mu", formula_target = "conditional", blocks = "g",
                                         components = TRUE)$random
    expect_true(all(is.finite(contribution)), info = case)
    expect_true(any(contribution != 0), info = case)
    condition <- tryCatch(JAGS_formula_group_effects(draws, "mu", block = "g"), error = function(e) e)
    expect_s3_class(condition, "BayesTools_formula_transform_unavailable")
    expect_identical(condition$reason, "nonfinite_transform", info = case)
    expect_identical(conditionMessage(condition), message, info = case)
  }

  # finite products whose sum overflows: the intercept 1e308 minus the slope
  # -5e307 times mean / SD of x (2 / 0.894)
  draws <- group_effects_monitored_draws(c(1, 2, 3), cbind(1e308, 1e308, -5e307, -5e307))
  expect_true(all(is.finite(JAGS_predict_formula(draws, "mu", formula_target = "conditional",
                                                 blocks = "g", components = TRUE)$random)))
  condition <- tryCatch(JAGS_formula_group_effects(draws, "mu", block = "g"), error = function(e) e)
  expect_s3_class(condition, "BayesTools_formula_transform_unavailable")
  expect_identical(condition$reason, "nonfinite_transform")
  expect_identical(conditionMessage(condition), message)

  # exact zero coefficients (a closed gate) stay exact zeros at the same
  # scale, while the open draw is representable
  draws <- group_effects_monitored_draws(c(-1e100, 0, 1e100), cbind(0, 0, c(0, 1), c(0, -1)))
  original <- JAGS_formula_group_effects(draws, "mu", block = "g")
  expect_identical(original[, , 1], matrix(0, 2, 2, dimnames = dimnames(original)[1:2]))
  expect_identical(unname(original[, "x", 2] != 0), c(TRUE, TRUE))
  expect_true(all(is.finite(original)))
})

test_that("exact zero group effects of a closed gate stay exact zeros on both scales", {

  formula_result <- group_effects_compile()
  draws <- group_effects_draws(formula_result)
  posterior <- draws$posterior
  # the SDs of 'g' are 0 in the second draw
  posterior[2L, draws$sd_names] <- 0
  fit <- group_effects_fit(formula_result, posterior)
  for(scale in c("fitted", "original")){
    effects <- JAGS_formula_group_effects(fit, "mu", block = "g", scale = scale)
    expect_identical(c(effects[, , 2L]), numeric(6L), info = scale)
    expect_true(all(effects[, , c(1L, 3L)] != 0), info = scale)
  }
})

test_that("group effects that are undefined in some draws are refused", {

  data <- data.frame(g = factor(rep(c("a", "b"), 3)))
  for(source in c("COEF", "Z")){
    # the first draw lacks the coefficient (or the latent effect, with an SD
    # of zero) of group a
    nodes <- sprintf("mu__xREx__g_xRE_%sx[%d,1]", source, 1:2)
    posterior <- cbind(
      mu_intercept = c(1, 2), "mu__xREx__g_intercept" = c(0, 1),
      matrix(c(NA, 1, 2, 3), nrow = 2, dimnames = list(NULL, nodes))
    )
    draws <- JAGS_formula_draws(posterior, ~ 1 + (1 || g), "mu", data,
                                list(intercept = prior("normal", list(0, 1))),
                                prior_random = prior_random(sd = group_effects_sd_prior()))
    condition <- tryCatch(JAGS_formula_group_effects(draws, "mu", block = "g", scale = "fitted"),
                          error = function(e) e)
    expect_s3_class(condition, c("BayesTools_group_effects_unavailable", "BayesTools_prediction_unavailable"))
    expect_identical(condition$reason, "undefined_draws", info = source)
    expect_identical(condition$block, "g", info = source)
    expect_identical(
      conditionMessage(condition),
      paste0("Group-level effects of random-effect block 'g' are unavailable: they are ",
             "undefined (NA) in 1 of 2 posterior draws, whose values of the block's ",
             "coefficients, latent effects or SDs are missing."),
      info = source
    )
  }
})
