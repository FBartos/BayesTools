skip_if_not_test_profile("unit")

# The 'multiply_by' attribute of a fixed-term prior: a number or a node
# reference is written to the model as before, an expression of model
# parameters in parentheses, so that it multiplies the whole term. The R
# functions that would have to evaluate the expression refuse it with a
# condition naming the formula, the term, and the expression; those that do
# not use the multiplier are unchanged. The fitted model's evaluation of the
# expression is certified in test-certification-fit-assertions.R.

.mx_data <- function(){
  data.frame(x = c(-1, 0.5, 2, 1, -0.3), f = factor(c("a", "b", "c", "a", "b")))
}

.mx_priors <- function(multiplier){
  slope <- prior("normal", list(0, 1))
  attr(slope, "multiply_by") <- multiplier
  levels <- prior_factor("mnormal", list(0, 1), contrast = "orthonormal")
  attr(levels, "multiply_by") <- multiplier
  list(intercept = prior("normal", list(0, 1)), x = slope, f = levels)
}

.mx_fit <- function(multiplier, scaled){
  compiled <- JAGS_formula(~ 1 + x + f, "mu", .mx_data(), .mx_priors(multiplier),
    formula_scale = if(scaled) list(x = TRUE))
  priors <- c(compiled$prior_list, list(sigma = prior("normal", list(0, 1), truncation = list(0, Inf))))
  set.seed(1)
  n <- 20L
  draws <- cbind(mu_intercept = stats::rnorm(n), mu_x = stats::rnorm(n), `mu_f[1]` = stats::rnorm(n),
    `mu_f[2]` = stats::rnorm(n), sigma = stats::rgamma(n, 2))
  .parameter_catalog_test_fit(coda::mcmc.list(coda::mcmc(draws)), priors, list(mu = compiled$formula_design),
    if(scaled) list(mu = compiled$formula_scale))
}

.mx_expect_refusal <- function(expr, info){
  condition <- expect_error(expr, class = "BayesTools_formula_multiplier_expression", info = info)
  expect_s3_class(condition, "BayesTools_formula_multiplier")
  expect_identical(condition$parameter, "mu", info = info)
  expect_true(condition$term %in% c("x", "f"), info = info)
  expect_identical(condition$expression, "sigma + 1", info = info)
  expect_match(conditionMessage(condition), "'multiply_by' multiplier 'sigma + 1' is an expression", fixed = TRUE,
    info = info)
  expect_match(conditionMessage(condition), "of formula 'mu'", fixed = TRUE, info = info)
  invisible(condition)
}

test_that("numeric and node multipliers of fixed terms keep their model text", {

  # the text of BayesTools 0.5.0.9035 (48862e58)
  # (the large number is the double that the text "1e+300" denotes: the R
  # literal 1e300 is another double, a few units in the last place away, where
  # R has no extended precision (macOS arm64), and its text has 17 digits)
  expected <- list(
    list(2, "2"), list(-1.5, "-1.5"), list(0.1, "0.1"), list(.JAGS_read_number("1e+300"), "1e+300"),
    list(1 / 3, "0.3333333333333333"), list("sigma", "sigma"), list("tau[2]", "tau[2]"),
    list("Omega[1,2]", "Omega[1,2]")
  )
  for(case in expected){
    compiled <- JAGS_formula(~ 1 + x + f, "mu", .mx_data(), .mx_priors(case[[1L]]))
    expect_identical(compiled$formula_syntax, paste0(
      "for(i in 1:N_mu){\n  mu[i] = mu_intercept + ", case[[2L]], " * mu_x * mu_data_x[i] + ",
      case[[2L]], " * inprod(mu_f, mu_data_f[i,])\n}\n"), info = deparse(case[[1L]]))
  }
  # the text of one finite number is that number: the model text of the
  # number, and the compiled priors hold the number
  # (any whitespace of the number pattern, at either end)
  for(case in list(list("2", 2), list(" 0.1 ", 0.1), list("-1.5e0", -1.5), list("+3", 3), list(".5", 0.5),
                   list("0", 0), list("\v2", 2), list("2\v", 2), list("\f2", 2), list("2\f", 2),
                   list("\t2\r\n", 2), list("\f\v 2 \v\f", 2))){
    compiled <- JAGS_formula(~ 1 + x + f, "mu", .mx_data(), .mx_priors(case[[1L]]))
    expect_identical(compiled$formula_syntax,
                     JAGS_formula(~ 1 + x + f, "mu", .mx_data(), .mx_priors(case[[2L]]))$formula_syntax, info = case[[1L]])
    expect_identical(attr(compiled$prior_list$mu_x, "multiply_by"), case[[2L]], info = case[[1L]])
    expect_identical(attr(compiled$prior_list$mu_f, "multiply_by"), case[[2L]], info = case[[1L]])
  }
})

test_that("an expression multiplier multiplies the whole fixed term", {

  for(multiplier in c("sigma + 1", "exp(log_s)", "2 * tau[1]", "w[i]")){
    compiled <- JAGS_formula(~ 1 + x + f, "mu", .mx_data(), .mx_priors(multiplier))
    expect_identical(compiled$formula_syntax, paste0(
      "for(i in 1:N_mu){\n  mu[i] = mu_intercept + (", multiplier, ") * mu_x * mu_data_x[i] + (",
      multiplier, ") * inprod(mu_f, mu_data_f[i,])\n}\n"), info = multiplier)
  }
  # the expression's nodes are dependencies of the formula
  fit <- .mx_fit("sigma + 1", scaled = FALSE)
  dependencies <- JAGS_formula_coordinate_dependencies(fit, "sigma")
  expect_identical(dependencies$coordinate_name, "sigma")
  expect_identical(dependencies$formula_parameter, "mu")
  expect_identical(dependencies$dependency_type, "multiplier")
})

test_that("multipliers that are neither a number, a node, nor an expression are refused", {

  for(multiplier in list(NA_real_, NA_character_, c(1, 2), Inf, -Inf, NaN, TRUE, "", "  ",
                         "sigma) * (2", list(1), matrix(2), c("sigma", "tau"))){
    info <- deparse(multiplier)
    condition <- expect_error(JAGS_formula(~ 1 + x + f, "mu", .mx_data(), .mx_priors(multiplier)),
      class = "BayesTools_formula_multiplier_invalid", info = info)
    expect_s3_class(condition, "BayesTools_formula_multiplier")
    expect_identical(condition$term, "x", info = info)
    expect_match(conditionMessage(condition), "prior of the formula term 'x' must be one finite number", fixed = TRUE,
      info = info)
  }
  # an expression whose numbers JAGS does not read as finite numbers (an R
  # integer suffix, an overflow, a hexadecimal number, a string or a logical
  # value)
  for(multiplier in c("2L", "1e400", "sigma * 1e400", "0x10", "sigma + 'a'", "TRUE * sigma")){
    condition <- expect_error(JAGS_formula(~ 1 + x + f, "mu", .mx_data(), .mx_priors(multiplier)),
      class = "BayesTools_formula_multiplier_invalid", info = multiplier)
    expect_identical(condition$term, "x", info = multiplier)
    expect_identical(condition$expression, multiplier, info = multiplier)
    expect_identical(conditionMessage(condition), paste0(
      "The 'multiply_by' attribute of the prior of the formula term 'x' must be one finite number, the name of a ",
      "model parameter, or one expression of model parameters, model data and finite numbers."), info = multiplier)
  }
  # (the field the formula help documents; a refused number or node has none)
  condition <- expect_error(JAGS_formula(~ 1 + x + f, "mu", .mx_data(), .mx_priors("sigma) * (2")),
                            class = "BayesTools_formula_multiplier_invalid")
  expect_identical(condition$expression, "sigma) * (2")
  condition <- expect_error(JAGS_formula(~ 1 + x + f, "mu", .mx_data(), .mx_priors(Inf)),
                            class = "BayesTools_formula_multiplier_invalid")
  expect_null(condition$expression)
})

test_that("an expression of numbers or model data multiplies the term as written outside a diluted budget", {

  # (as in development 14e9cbfb; be444773 refused them as expressions without a
  # model parameter)
  for(multiplier in c("1 + 1", "1 - 1", "(2)", "exp(0)", "exp(k)", "k + 1")){
    compiled <- JAGS_formula(~ 1 + x + f, "mu", .mx_data(), .mx_priors(multiplier))
    expect_identical(compiled$formula_syntax, paste0(
      "for(i in 1:N_mu){\n  mu[i] = mu_intercept + (", multiplier, ") * mu_x * mu_data_x[i] + (",
      multiplier, ") * inprod(mu_f, mu_data_f[i,])\n}\n"), info = multiplier)
  }
})

test_that("functions that would evaluate an expression multiplier refuse it", {

  data <- .mx_data()[1:2, ]
  common <- list(
    evaluate         = function(fit) JAGS_evaluate_formula(fit, parameter = "mu", data = data),
    predict          = function(fit) JAGS_predict_formula(fit, "mu", data = data, formula_target = "fixed"),
    predictor_basis  = function(fit) JAGS_formula_predictor_basis(fit, directions = c(mu_x = 1)),
    mixed_original   = function(fit) as_mixed_posteriors(fit, "mu_x", transform_scaled = TRUE, apply_modifiers = FALSE),
    mixed_fitted     = function(fit) as_mixed_posteriors(fit, "mu_x", transform_scaled = FALSE, apply_modifiers = FALSE),
    mixed_factor     = function(fit) as_mixed_posteriors(fit, "mu_f", transform_scaled = TRUE, apply_modifiers = FALSE),
    hypothesis       = function(fit) hypothesis_BF(fit, hypothesis = "mu_x > 0", apply_modifiers = FALSE),
    hypothesis_point = function(fit) hypothesis_BF(fit, hypothesis = "mu_x = 0", apply_modifiers = FALSE),
    hypothesis_model = function(fit) hypothesis_BF_model(fit, hypothesis = "mu_x > 0", apply_modifiers = FALSE),
    marginal         = function(fit) marginal_posterior(as_mixed_posteriors(fit, c("mu_intercept", "mu_x", "mu_f"),
      transform_scaled = FALSE, apply_modifiers = FALSE), parameter = "mu", formula = ~ 1 + x + f, at = list(x = 1, f = "a")),
    bridge           = function(fit) JAGS_bridgesampling(fit, log_posterior = function(parameters, data) 0,
      data = list(), prior_list = list(sigma = prior("normal", list(0, 1), truncation = list(0, Inf))),
      formula_list = list(mu = ~ 1 + x + f), formula_data_list = list(mu = .mx_data()),
      formula_prior_list = list(mu = .mx_priors("sigma + 1")))
  )
  # with scaled predictors, the original-scale results need the multiplier
  scaled <- list(
    coefficient_transform = function(fit) JAGS_formula_coefficient_transform(fit, "mu"),
    coefficient_route     = function(fit) JAGS_formula_coefficient_route(fit, "mu", "mu_x"),
    prior_density         = function(fit) JAGS_formula_prior_density(fit, "mu", target = "mu_x"),
    original_samples      = function(fit) transform_scale_samples(fit),
    original_table        = function(fit) JAGS_estimates_table(fit, transform_scaled = TRUE, apply_modifiers = FALSE)
  )
  for(is_scaled in c(FALSE, TRUE)){
    fit <- .mx_fit("sigma + 1", scaled = is_scaled)
    consumers <- if(is_scaled) c(common, scaled) else common
    for(consumer in names(consumers)){
      .mx_expect_refusal(consumers[[consumer]](fit), paste(consumer, if(is_scaled) "scaled"))
    }
  }
  # the bridge refuses before it samples, and so does a direct call of the
  # model-averaging helpers on two fits
  fits <- lapply(c(1, 2), function(seed) .mx_fit("sigma + 1", scaled = FALSE))
  .mx_expect_refusal(mix_posteriors(lapply(fits, function(fit){
    list(fit = fit, marglik = bridgesampling_object(0), prior_weights = 1)
  }), "mu_x", list(mu_x = c(FALSE, FALSE)), seed = 1, n_samples = 20), "mix_posteriors")

  # draws that carry the design (JAGS_formula_draws()), and their rebuild of
  # the carried design, are evaluated as a fit is
  draws <- cbind(mu_intercept = c(0.1, 0.2), mu_x = c(0.3, -0.1), `mu_f[1]` = c(0, 0.1), `mu_f[2]` = c(0.2, 0),
                 sigma = c(1, 2))
  attached <- JAGS_formula_draws(draws, ~ 1 + x + f, "mu", .mx_data(), .mx_priors("sigma + 1"))
  .mx_expect_refusal(JAGS_evaluate_formula(attached, parameter = "mu"), "formula draws")
  rebuilt <- JAGS_formula_draws(attached, ~ 1 + x + f, "mu", .mx_data(), .mx_priors("sigma + 1"))
  .mx_expect_refusal(JAGS_evaluate_formula(rebuilt, parameter = "mu"), "rebuilt formula draws")
  control <- JAGS_formula_draws(draws, ~ 1 + x + f, "mu", .mx_data(), .mx_priors("sigma"))
  expect_true(all(is.finite(JAGS_evaluate_formula(control, parameter = "mu"))))

  # results that do not use the multiplier are unchanged
  fit <- .mx_fit("sigma + 1", scaled = FALSE)
  control <- .mx_fit("sigma", scaled = FALSE)
  expect_identical(JAGS_estimates_table(fit, apply_modifiers = FALSE), JAGS_estimates_table(control, apply_modifiers = FALSE))
  expect_identical(transform_scale_samples(fit), transform_scale_samples(control))
  selection <- parameter_catalog_resolve(parameter_catalog(fit, apply_modifiers = FALSE), alias = "mu_x")
  expect_identical(parameter_draws(fit, selection), parameter_draws(control, selection))
  # (the record of the multiplier declarations differs by the name only)
  # (exactly: the density does not read the multiplier)
  without_record <- function(density){
    attr(density, "formula_coefficient_transform") <- NULL
    density
  }
  expect_identical(without_record(JAGS_formula_prior_density(fit, "mu", target = "mu_x")),
                   without_record(JAGS_formula_prior_density(control, "mu", target = "mu_x")))
  # and the controls give the refused results
  for(consumer in c("evaluate", "hypothesis", "mixed_original")){
    expect_no_error(common[[consumer]](control))
  }
  scaled_control <- .mx_fit("sigma", scaled = TRUE)
  for(consumer in names(scaled)){
    expect_no_error(scaled[[consumer]](scaled_control))
  }
})

test_that("the readers of a multiplier refuse an expression whatever holds its text as a name", {

  expression_prior <- prior("normal", list(0, 1))
  attr(expression_prior, "multiply_by") <- "sigma + 1"
  priors <- list(mu_x = expression_prior, sigma = prior("point", list(2)))
  # a prior, and a column of the draws, named like the expression
  alias <- c(priors, list(`sigma + 1` = prior("point", list(5))))
  samples <- cbind(mu_x = c(2, 4), sigma = c(2, 2), `sigma + 1` = c(12, 12))
  weights <- c(mu_x = 1)
  expect_refusal <- function(expr, info){
    condition <- expect_error(expr, class = "BayesTools_formula_multiplier_expression", info = info)
    expect_identical(condition$expression, "sigma + 1", info = info)
  }
  contribution_context <- function(prior_list){
    list(linear_weight_space = "formula_contribution", prior_list = prior_list, column_names = "mu_x")
  }
  for(prior_list in list(priors, alias)){
    info <- if(length(prior_list) == 3L) "with an alias" else "without an alias"
    expect_refusal(BayesTools:::.prior_linear_split_multiply_groups(prior_list, weights), paste("split", info))
    expect_refusal(BayesTools:::.bt_formula_require_multiplier_laws(list(prior_list = prior_list), weights, "mu"),
                   paste("context", info))
    expect_refusal(BayesTools:::.bt_formula_sample_contributions(contribution_context(prior_list), samples),
                   paste("samples", info))
    # the collectors of the sources of a combination do not read it as a name
    expect_identical(BayesTools:::.prior_linear_expression_sources(prior_list, weights), character())
  }

  # the Beta share of an ordered level is an internal scale, read through the
  # marker of its prior; the same name without the marker is an expression
  share <- BayesTools:::.prior_ordered_share_terms(prior("gamma", list(2, 2)),
    list(type = "beta", alpha = c(2, 3), scale = 1), ".ordered_total", ".ordered_share")
  groups <- BayesTools:::.prior_linear_split_multiply_groups(share$prior_list, c(.ordered_total = 1))
  expect_identical(names(groups$product_groups), ".ordered_share")
  expect_identical(names(groups$product_groups$.ordered_share$prior_list), ".ordered_total")
  unmarked <- share$prior_list
  attr(unmarked$.ordered_share, "ordered_allocation") <- NULL
  condition <- expect_error(BayesTools:::.prior_linear_split_multiply_groups(unmarked, c(.ordered_total = 1)),
                            class = "BayesTools_formula_multiplier_expression")
  expect_identical(condition$expression, ".ordered_share")

  # a multiplier written as the text of a number is that number in each reader
  number <- prior("normal", list(0, 1))
  attr(number, "multiply_by") <- "2"
  split <- BayesTools:::.prior_linear_split_multiply_groups(list(mu_x = number), weights)
  expect_identical(split$additive_weights, c(mu_x = 2))
  expect_identical(split$product_groups, list())
  expect_identical(BayesTools:::.bt_formula_sample_contributions(contribution_context(list(mu_x = number)),
                                                                 samples)[, "mu_x"], c(4, 8))
  expect_invisible(BayesTools:::.bt_formula_require_multiplier_laws(list(prior_list = list(mu_x = number)), weights))
})

# A fit saved before fixed-term multipliers were normalized stores the text
# "2" (the compiled priors, the design, and the multiplier declarations of the
# unscale specification as the "state" "2"); every reader takes it as the
# number 2.
.mx_stored_text <- function(compiled){
  text <- function(prior_list){
    for(owner in c("mu_x", "mu_f")) attr(prior_list[[owner]], "multiply_by") <- "2"
    prior_list
  }
  state <- function(formula_scale){
    spec <- attr(formula_scale, "unscale_design", exact = TRUE)
    if(is.list(spec)){
      for(column in names(spec$multipliers)){
        if(identical(spec$multipliers[[column]], list(type = "constant", value = 2))){
          spec$multipliers[[column]] <- list(type = "state", name = "2")
        }
      }
      attr(formula_scale, "unscale_design") <- spec
    }
    formula_scale
  }
  compiled$prior_list <- text(compiled$prior_list)
  compiled$formula_design$prior_list <- text(compiled$formula_design$prior_list)
  compiled$formula_scale <- state(compiled$formula_scale)
  compiled$formula_design$formula_scale <- state(compiled$formula_design$formula_scale)
  compiled
}

test_that("the factor reader takes a multiplier stored as a number text as the number", {

  # the marginal-posterior factor reader: the number, never a column of the
  # draws named like it
  priors <- list(mu_x = prior("normal", list(0, 1)))
  attr(priors$mu_x, "multiply_by") <- "2"
  posterior <- cbind(mu_x = c(1, 2, 3), `2` = c(19, 19, 19))
  for(draws in list(posterior, posterior[, "mu_x", drop = FALSE])){
    expect_identical(BayesTools:::.get_parameter_scaling_factor_matrix("mu_x", priors, draws, nrow = 2L, ncol = 3L),
                     matrix(2, 2L, 3L), info = paste(colnames(draws), collapse = ","))
  }
  numeric_priors <- priors
  attr(numeric_priors$mu_x, "multiply_by") <- 2
  expect_identical(BayesTools:::.get_parameter_scaling_factor_matrix("mu_x", numeric_priors, posterior, 2L, 3L),
                   matrix(2, 2L, 3L))

})

test_that("the density route applies a multiplier stored as a number text once", {

  # the law of 2 X + S
  # (X standard normal, S a Gamma-scaled point) has the additive SD 2
  route <- function(multiplier){
    x <- prior("normal", list(0, 1))
    attr(x, "multiply_by") <- multiplier
    a <- prior("point", list(1))
    attr(a, "multiply_by") <- "s"
    BayesTools:::.prior_density_route_linear(list(x = x, a = a, s = prior("gamma", list(2, 2))), c(x = 1, a = 1),
                                             source_transforms = NULL, n_grid = 256L)
  }
  expect_identical(route("2")$type, "conditional_normal")
  expect_identical(route("2")$spec$additive_sd, 2)
  expect_identical(route("2"), route(2))

})

test_that("a fit that stores a number text as its multiplier gives the results of the number", {

  # the results of a whole fit that stores the text agree with those of the
  # number
  fit_of <- function(compiled){
    stored_priors <- c(compiled$prior_list, list(sigma = prior("normal", list(0, 1), truncation = list(0, Inf))))
    set.seed(1)
    n <- 20L
    draws <- cbind(mu_intercept = stats::rnorm(n), mu_x = stats::rnorm(n), `mu_f[1]` = stats::rnorm(n),
                   `mu_f[2]` = stats::rnorm(n), sigma = stats::rgamma(n, 2), `2` = rep(19, n))
    .parameter_catalog_test_fit(coda::mcmc.list(coda::mcmc(draws)), stored_priors, list(mu = compiled$formula_design),
                                list(mu = compiled$formula_scale))
  }
  compiled <- JAGS_formula(~ 1 + x + f, "mu", .mx_data(), .mx_priors(2), formula_scale = list(x = TRUE))
  number <- fit_of(compiled)
  stored <- fit_of(.mx_stored_text(compiled))
  expect_identical(attr(attr(stored, "prior_list")$mu_x, "multiply_by"), "2")
  expect_identical(JAGS_formula_coefficient_transform(stored, "mu"), JAGS_formula_coefficient_transform(number, "mu"))
  expect_identical(transform_scale_samples(stored), transform_scale_samples(number))
  expect_identical(JAGS_estimates_table(stored, transform_scaled = TRUE), JAGS_estimates_table(number, transform_scaled = TRUE))
  stored_density <- JAGS_formula_prior_density(stored, "mu", target = "mu_x")
  number_density <- JAGS_formula_prior_density(number, "mu", target = "mu_x")
  expect_identical(stored_density$x, number_density$x)
  expect_identical(stored_density$y, number_density$y)
  expect_identical(JAGS_evaluate_formula(stored, parameter = "mu", data = .mx_data()[1:2, ]),
                   JAGS_evaluate_formula(number, parameter = "mu", data = .mx_data()[1:2, ]))
  # (the stored unscale declarations of the multiplier)
  expect_identical(BayesTools:::.bt_formula_multiplier_declaration(list(type = "state", name = "2")),
                   list(type = "constant", value = 2))
  expect_identical(BayesTools:::.bt_formula_multiplier_declaration(list(type = "state", name = "sigma")),
                   list(type = "state", name = "sigma"))
})
