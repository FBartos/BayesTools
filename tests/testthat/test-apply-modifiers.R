skip_if_not_test_profile("unit")

# apply_modifiers: the catalog and parameter_draws() of quantities with the
# 'multiply_by' of their priors applied (m * beta, |m| * sd, m^2 * var), the
# laws, tables, equivalent hypotheses and carriers (catalog and selection
# 'modifiers', draw metadata 'apply_modifiers'), and the cache keys. The
# identities are checked per draw against independent arithmetic on the
# declared draws, the design, and JAGS_evaluate_formula().

skip_if_not_installed("rjags")

test_that("applied gated factors retain exactly the conditioned draws", {

  set.seed(9)
  data <- data.frame(g = factor(rep(c("a", "b"), each = 15)), x = stats::rnorm(30))
  data$y <- 0.5 * (data$g == "b") + stats::rnorm(30)
  budget <- prior_R2(terms = c("x", "g"), total = prior("beta", list(1, 2)),
    model = R2_model(contrast = "orthonormal"), inclusion = prior("point", list(0.5)))
  fit <- JAGS_fit(
    "model{ for(i in 1:N){ y[i] ~ dnorm(mu[i], 1 / pow(sigma, 2)) } }",
    data = list(y = data$y, N = nrow(data)), prior_list = list(sigma = prior("invgamma", list(1, 1))),
    formula_list = list(mu = ~ x + g), formula_data_list = list(mu = data),
    formula_prior_list = list(mu = list(intercept = prior("normal", list(0, 5)), R2 = budget)),
    chains = 1, adapt = 100, burnin = 100, sample = 300, seed = 9)
  post <- as.matrix(.fit_to_posterior(fit))
  included <- post[, "mu_R2_open[2]"] == 1
  expect_true(any(included) && any(!included))
  draws <- as_mixed_posteriors(fit, "mu_g", conditional = "mu_g", apply_modifiers = TRUE)$mu_g
  expect_equal(as.numeric(draws), unname(post[included, "sigma"] * post[included, "mu_g"]))
})

test_that("an applied gated slope keeps zero support exactly when its gate can close", {

  set.seed(11)
  data <- data.frame(x = 3 + 2 * stats::rnorm(40), z = -1 + stats::rnorm(40))
  data$y <- 0.2 * data$x + stats::rnorm(40)
  budget <- prior_R2(inclusion = list(x = prior("point", list(0.5)), z = prior("point", list(0.5))))
  fit <- JAGS_fit(
    "model{ for(i in 1:N){ y[i] ~ dnorm(mu[i], 1 / pow(sigma, 2)) } }",
    data = list(y = data$y, N = nrow(data)), prior_list = list(sigma = prior("invgamma", list(1, 1))),
    formula_list = list(mu = ~ x + z), formula_data_list = list(mu = data),
    formula_scale_list = list(mu = list(x = TRUE, z = TRUE)),
    formula_prior_list = list(mu = list(intercept = prior("point", list(0)), R2 = budget)),
    chains = 1, adapt = 100, burnin = 100, sample = 300, seed = 9)
  post <- as.matrix(.fit_to_posterior(fit))
  selection <- parameter_catalog_resolve(parameter_catalog(fit, apply_modifiers = TRUE), "mu_x")
  expect_identical(selection$quantities$support[[1L]]$points, 0)
  for(conditional in c(FALSE, TRUE)){
    mixed <- as_mixed_posteriors(fit, "mu_x", conditional = if(conditional) "mu_x",
      transform_scaled = TRUE, apply_modifiers = TRUE)$mu_x
    scalar <- parameter_mixed_posterior(fit, selection, conditional = conditional, apply_modifiers = TRUE)
    keep <- !conditional | post[, "mu_R2_open[1]"] == 1
    target <- post[keep, "sigma"] * post[keep, "mu_x"] / stats::sd(data$x)
    for(draws in list(mixed, scalar)){
      expect_equal(as.numeric(draws), unname(target))
      expect_identical(posterior_metadata(draws, "support")$points, if(conditional) numeric() else 0)
      if(!conditional) expect_equal(.posterior_atoms_get(draws)$mass, mean(post[, "mu_R2_open[1]"] == 0))
    }
  }
})

test_that("a nested multiplier preserves the applied draws and diagnoses the dependent prior", {

  set.seed(14)
  data <- data.frame(x = stats::rnorm(40), z = stats::rnorm(40))
  data$y <- 0.3 * (data$x - data$z) + stats::rnorm(40)
  z <- prior("point", list(-1))
  attr(z, "multiply_by") <- "mu_x"
  fit <- JAGS_fit(
    "model{ for(i in 1:N){ y[i] ~ dnorm(mu[i], 1) } }",
    data = list(y = data$y, N = nrow(data)),
    formula_list = list(mu = ~ x + z), formula_data_list = list(mu = data),
    formula_prior_list = list(mu = list(intercept = prior("point", list(0)), z = z,
      R2 = prior_R2(terms = "x", model = R2_model(sigma = 1)))),
    chains = 1, adapt = 100, burnin = 100, sample = 300, seed = 14)
  selection <- parameter_catalog_resolve(parameter_catalog(fit, apply_modifiers = TRUE), "mu_z")
  expect_error(parameter_prior_density(fit, selection), "Nested", class = "BayesTools_formula_measure_unavailable")
  samples <- as_mixed_posteriors(fit, c("mu_intercept", "mu_x", "mu_z"), apply_modifiers = TRUE)
  expect_equal(as.numeric(samples$mu_z), -as.numeric(samples$mu_x))
  expect_true("prior_density" %in% posterior_metadata(samples$mu_z, "measure_unavailable")$measure)
  row <- marginal_posterior(samples, "mu_intercept", formula = ~ 1 + x + z, at = list(x = 1, z = 1),
    prior_samples = TRUE)$intercept
  expect_true(all(row == 0))
  expect_true("atoms" %in% posterior_metadata(row, "measure_unavailable")$measure)
})

am_data <- local({
  set.seed(11)
  n <- 60L
  data <- data.frame(
    x = stats::rnorm(n, 10, 2),
    z = stats::rnorm(n),
    w = stats::rnorm(n),
    f = factor(rep(c("a", "b", "c"), length.out = n)),
    g = factor(rep(paste0("g", 1:6), each = n / 6L))
  )
  group <- stats::rnorm(6L, 0, 1)
  slope <- stats::rnorm(6L, 0, 0.2)
  y <- 1 + 0.3 * data$x + 0.5 * data$z + group[as.integer(data$g)] +
    slope[as.integer(data$g)] * data$x + c(0, 0.4, -0.4)[as.integer(data$f)] + stats::rnorm(n)
  list(data = data, y = y, y2 = 2 - 0.2 * data$x + stats::rnorm(n), n = n)
})

am_scaled <- function(prior, multiplier){
  attr(prior, "multiply_by") <- multiplier
  prior
}

am_sd_prior <- function() prior("normal", list(0, 1), list(0, Inf))

am_fit <- function(formula, priors, random = NULL, prior_list = NULL, seed = 1L, add_parameters = NULL, data = NULL,
                   chains = 1L, formula_data = am_data$data){

  if(is.null(prior_list)) prior_list <- list(sigma = prior("normal", list(0, 2), list(0, Inf)))
  suppressWarnings(suppressMessages(JAGS_fit(
    model_syntax = "model{\nfor(i in 1:N){\n  y[i] ~ dnorm(mu[i], 1/pow(sigma, 2))\n}\n}",
    data = c(list(y = am_data$y, N = am_data$n), data), prior_list = prior_list,
    formula_list = list(mu = formula), formula_data_list = list(mu = formula_data),
    formula_prior_list = list(mu = priors), formula_scale_list = list(mu = list(x = TRUE)),
    formula_random_prior_list = if(!is.null(random)) list(mu = random),
    add_parameters = add_parameters,
    chains = chains, adapt = 100, burnin = 150, sample = 200, seed = seed
  )))
}

# the fits of the file, made once
am_fits <- local({
  fits <- NULL
  function(){
    if(!is.null(fits)) return(fits)
    fits <<- list(
      # no modifier
      plain = am_fit(~ x + z + (1 + x | g), list(
        intercept = prior("normal", list(0, 5)), x = prior("normal", list(0, 1)),
        z = prior("normal", list(0, 1))), prior_random(sd = am_sd_prior())),
      # a parameter multiplier on a scaled coefficient, a factor and a
      # spike-and-slab, a number, and the SDs of a correlated block in units
      # of sigma (one multiplier per block)
      applied = am_fit(~ x + z + f + w + (1 + x | g), list(
        intercept = prior("normal", list(0, 5)),
        x = am_scaled(prior("normal", list(0, 1)), "sigma"),
        z = am_scaled(prior("normal", list(0, 1)), 2),
        f = am_scaled(prior_factor("mnormal", list(0, 1), contrast = "meandif"), "sigma"),
        w = am_scaled(prior_spike_and_slab(prior("normal", list(0, 1)),
                                           prior_inclusion = prior("beta", list(1, 1))), "sigma")),
        prior_random(sd = am_scaled(am_sd_prior(), "sigma"))),
      # an expression multiplier, a mixture, and a block with two multipliers
      mixed = am_fit(~ x + z + (1 + x | g), list(
        intercept = prior("normal", list(0, 5)),
        x = am_scaled(prior("normal", list(0, 1)), "sigma + 1"),
        z = am_scaled(prior_mixture(list(prior("normal", list(0, 1)), prior("normal", list(0, 0.5)))), "sigma")),
        prior_random(g = random_block(sd = am_sd_prior(), terms = list(
          intercept = am_scaled(am_sd_prior(), "sigma"), x = am_scaled(am_sd_prior(), 2)))))
    )
    fits
  }
})

am_resolve <- function(fit, name, transform_scaled = TRUE, apply_modifiers = FALSE){
  parameter_catalog_resolve(
    parameter_catalog(fit, transform_scaled = transform_scaled, apply_modifiers = apply_modifiers), name)
}

am_draws <- function(fit, name, transform_scaled = TRUE, apply_modifiers = FALSE){
  as.numeric(as.matrix(parameter_draws(fit, am_resolve(fit, name, transform_scaled, apply_modifiers))))
}

am_posterior <- function(fit) as.matrix(.fit_to_posterior(fit))

am_expect_applied_without_law <- function(fit, selection, scale){
  draws <- as.numeric(as.matrix(parameter_draws(fit, selection)))
  mixed <- parameter_mixed_posterior(fit, selection, transform_scaled = scale, apply_modifiers = FALSE)
  expect_equal(as.numeric(mixed), draws[!is.na(draws)], tolerance = 1e-12)
  expect_true(posterior_metadata(mixed, "apply_modifiers"))
  expect_null(posterior_metadata(mixed, "prior_density"))
  expect_error(parameter_prior_density(fit, selection), class = "BayesTools_formula_measure_unavailable")
}

am_expect_close <- function(object, expected, tolerance = 1e-12){
  expect_identical(length(object), length(expected))
  expect_true(all(is.finite(object)))
  expect_lt(max(abs(object - expected) / pmax(1, abs(expected))), tolerance)
}

am_catalog_name <- function(catalog, evaluator){
  rows <- vapply(catalog$quantities$extraction_key, function(key) identical(key$evaluator, evaluator), logical(1))
  catalog$quantities$canonical_name[rows]
}

# ---------------------------------------------------------------------------- #
# Identities
# ---------------------------------------------------------------------------- #

test_that("applied fixed coefficients and factor cells are m * beta, and reproduce the linear predictor", {

  fits <- am_fits()
  fit <- fits$applied
  sigma <- am_posterior(fit)[, "sigma"]
  scale_x <- attr(fit, "formula_scale")$mu$mu_x
  for(scale in c(TRUE, FALSE)){
    for(name in c("mu_f[a]", "mu_f[b]", "mu_f[c]", "mu_w")){
      am_expect_close(am_draws(fit, name, scale, TRUE), sigma * am_draws(fit, name, scale, FALSE))
    }
    am_expect_close(am_draws(fit, "mu_z", scale, TRUE), 2 * am_draws(fit, "mu_z", scale, FALSE))
    slope <- sigma * am_draws(fit, "mu_x", FALSE)
    am_expect_close(am_draws(fit, "mu_x", scale, TRUE), if(scale) slope / scale_x$sd else slope)
    intercept <- am_draws(fit, "mu_intercept", FALSE)
    am_expect_close(am_draws(fit, "mu_intercept", scale, TRUE),
                    if(scale) intercept - slope * scale_x$mean / scale_x$sd else intercept)
    expect_identical(am_draws(fit, "sigma", scale, TRUE), am_draws(fit, "sigma", scale, FALSE))
  }
  # the excluded draws of the spike-and-slab stay at zero
  declared_w <- am_draws(fit, "mu_w")
  expect_true(any(declared_w == 0))
  expect_true(all(am_draws(fit, "mu_w", apply_modifiers = TRUE)[declared_w == 0] == 0))

  # Applied coefficients on the original predictor scale times the
  # unstandardized predictors reproduce the fixed linear predictor.
  applied <- function(name) am_draws(fit, name, apply_modifiers = TRUE)
  cells <- cbind(a = applied("mu_f[a]"), b = applied("mu_f[b]"), c = applied("mu_f[c]"))
  data <- am_data$data
  predictor <- outer(applied("mu_intercept"), rep(1, nrow(data))) +
    outer(applied("mu_x"), data$x) +
    outer(applied("mu_z"), data$z) + outer(applied("mu_w"), data$w) + cells[, as.character(data$f)]
  evaluated <- t(JAGS_evaluate_formula(fit, parameter = "mu", formula_target = "fixed"))
  expect_lt(max(abs(predictor - unname(evaluated))), 1e-10)
  catalog <- parameter_catalog(fit, apply_modifiers = TRUE)
  display <- stats::setNames(catalog$quantities$display_scale, catalog$quantities$canonical_name)
  expect_identical(display[["mu_x"]], "original * sigma")
  expect_identical(display[["mu_f[b]"]], "fitted_original * sigma")
  # a stochastic multiplier has no one-coordinate transform
  expect_error(parameter_transform(fit, am_resolve(fit, "mu_x", apply_modifiers = TRUE)),
               class = "BayesTools_apply_modifiers_unsupported")
})

test_that("the total of an ordered prior and the slab value of a spike-and-slab are multiplied", {

  fit <- am_fit(~ x + f, list(intercept = prior("normal", list(0, 5)), x = prior("normal", list(0, 1)),
    f = am_scaled(prior_ordered(prior("normal", list(0, 1)), allocation = prior("dirichlet", list(alpha = c(1, 2)))), "sigma")))
  sigma <- am_posterior(fit)[, "sigma"]
  total <- am_draws(fit, "mu_f_ordered_total", apply_modifiers = TRUE)
  am_expect_close(total, sigma * am_draws(fit, "mu_f_ordered_total"))
  # the total is the effect from the first to the last level
  am_expect_close(total, am_draws(fit, "mu_f[c]", apply_modifiers = TRUE) - am_draws(fit, "mu_f[a]", apply_modifiers = TRUE))
  # the allocation shares stay declared
  catalog <- parameter_catalog(fit, apply_modifiers = TRUE)
  shares <- grep("^mu_f_ordered_allocation\\[", catalog$quantities$canonical_name, value = TRUE)
  expect_gt(length(shares), 0L)
  for(name in shares){
    expect_identical(am_draws(fit, name, apply_modifiers = TRUE), am_draws(fit, name))
  }

  slab <- function() prior_spike_and_slab(prior("normal", list(0, 1)), prior_inclusion = prior("beta", list(1, 1)))
  # the indexed totals of an interaction, one per slice, and their slab
  # values (a spike-and-slab total): an applied total is its indicator times
  # its applied slab value
  fit <- am_fit(~ x + g * f, list(intercept = prior("normal", list(0, 5)), x = prior("normal", list(0, 1)),
    g = prior_factor("normal", list(0, 1), contrast = "treatment"), f = prior_ordered(prior("normal", list(0, 1))),
    "g:f" = am_scaled(prior_ordered(slab()), -2)))
  indicator <- am_posterior(fit)[, "mu_g__xXx__f_ordered_total_indicator"]
  expect_true(any(indicator == 0) && any(indicator == 1))
  totals <- grep("^mu_g__xXx__f_ordered_total\\[", parameter_catalog(fit)$quantities$canonical_name, value = TRUE)
  expect_gt(length(totals), 1L)
  for(name in totals){
    slab_name <- sub("_ordered_total[", "_ordered_total_variable[", name, fixed = TRUE)
    applied_slab <- am_draws(fit, slab_name, apply_modifiers = TRUE)
    am_expect_close(applied_slab, -2 * am_draws(fit, slab_name))
    am_expect_close(am_draws(fit, name, apply_modifiers = TRUE), -2 * am_draws(fit, name))
    am_expect_close(am_draws(fit, name, apply_modifiers = TRUE), indicator * applied_slab)
  }

  # a spike-and-slab total, and the monitored components of a mixture: the
  # applied coefficient is the applied value of its active component
  fit <- am_fit(~ x + f + z, list(intercept = prior("normal", list(0, 5)), x = prior("normal", list(0, 1)),
    f = am_scaled(prior_ordered(slab()), "sigma"),
    z = am_scaled(prior_mixture(list(prior("normal", list(0, 1)), prior("normal", list(0.5, 0.8)))), 2)),
    add_parameters = c("mu_z_component_1", "mu_z_component_2"))
  posterior <- am_posterior(fit)
  sigma <- posterior[, "sigma"]
  applied_slab <- am_draws(fit, "mu_f_ordered_total_variable", apply_modifiers = TRUE)
  am_expect_close(applied_slab, sigma * am_draws(fit, "mu_f_ordered_total_variable"))
  am_expect_close(am_draws(fit, "mu_f_ordered_total", apply_modifiers = TRUE),
                  posterior[, "mu_f_ordered_total_indicator"] * applied_slab)
  components <- cbind(am_draws(fit, "mu_z_component_1", apply_modifiers = TRUE),
                      am_draws(fit, "mu_z_component_2", apply_modifiers = TRUE))
  am_expect_close(components, 2 * cbind(posterior[, "mu_z_component_1"], posterior[, "mu_z_component_2"]))
  active <- posterior[, "mu_z_indicator"]
  expect_true(all(active %in% 1:2) && length(unique(active)) == 2L)
  am_expect_close(am_draws(fit, "mu_z", apply_modifiers = TRUE), components[cbind(seq_along(active), active)])
  for(name in c("mu_f_ordered_total_indicator", "mu_z_indicator")){
    expect_identical(am_draws(fit, name, apply_modifiers = TRUE), am_draws(fit, name))
  }

  # the monitored components of an ordered total with a general mixture: the
  # applied total is the applied value of its selected component
  fit <- am_fit(~ x + f, list(intercept = prior("normal", list(0, 5)), x = prior("normal", list(0, 1)),
    f = am_scaled(prior_ordered(prior_mixture(list(prior("normal", list(0, 1)), prior("normal", list(1, 0.7))))), -2)),
    add_parameters = c("mu_f_ordered_total_component_1", "mu_f_ordered_total_component_2"))
  posterior <- am_posterior(fit)
  names <- paste0("mu_f_ordered_total_component_", 1:2)
  components <- sapply(names, function(name) am_draws(fit, name, apply_modifiers = TRUE))
  am_expect_close(components, -2 * posterior[, names])
  active <- posterior[, "mu_f_ordered_total_indicator"]
  expect_true(all(active %in% 1:2) && length(unique(active)) == 2L)
  am_expect_close(am_draws(fit, "mu_f_ordered_total", apply_modifiers = TRUE), components[cbind(seq_along(active), active)])

  fit <- am_fits()$applied
  sigma <- am_posterior(fit)[, "sigma"]
  am_expect_close(am_draws(fit, "mu_w_variable", apply_modifiers = TRUE), sigma * am_draws(fit, "mu_w_variable"))
  for(name in c("mu_w_indicator", "mu_w_inclusion")){
    expect_identical(am_draws(fit, name, apply_modifiers = TRUE), am_draws(fit, name))
  }
})

test_that("an expression multiplier is evaluated per draw, also on a mixture", {

  fit <- am_fits()$mixed
  sigma <- am_posterior(fit)[, "sigma"]
  for(scale in c(TRUE, FALSE)){
    divisor <- if(scale) attr(fit, "formula_scale")$mu$mu_x$sd else 1
    am_expect_close(am_draws(fit, "mu_x", scale, TRUE), (sigma + 1) * am_draws(fit, "mu_x", scale) / divisor)
    am_expect_close(am_draws(fit, "mu_z", scale, TRUE), sigma * am_draws(fit, "mu_z", scale))
  }

  # JAGS_evaluate_formula() does not evaluate expression multipliers: the
  # linear predictor that the JAGS model computed (monitored 'mu') is the
  # reference
  fit <- am_fit(~ x + z, list(
    intercept = prior("normal", list(0, 5)),
    x = am_scaled(prior("normal", list(0, 1)), "sigma + 1"),
    z = am_scaled(prior_mixture(list(prior("normal", list(0, 1)), prior("normal", list(0, 0.5)))), 2)),
    add_parameters = "mu")
  scale_x <- attr(fit, "formula_scale")$mu$mu_x
  applied <- function(name) am_draws(fit, name, apply_modifiers = TRUE)
  data <- am_data$data
  predictor <- outer(applied("mu_intercept"), rep(1, nrow(data))) +
    outer(applied("mu_x"), data$x) + outer(applied("mu_z"), data$z)
  monitored <- am_posterior(fit)[, paste0("mu[", seq_len(nrow(data)), "]")]
  expect_lt(max(abs(predictor - unname(monitored))), 1e-10)
  # The centering shift is evaluable although the prior law of the
  # expression multiplier is unavailable.
  selection <- am_resolve(fit, "mu_intercept", TRUE, TRUE)
  expect_null(parameter_gate_states(fit, selection))
  mixed <- as_mixed_posteriors(fit, "mu_intercept", transform_scaled = TRUE, apply_modifiers = TRUE,
                                 n_prior_samples = 128)
  for(x in list(mixed$mu_intercept, parameter_mixed_posterior(fit, selection))){
    am_expect_close(as.numeric(x), am_draws(fit, "mu_intercept", TRUE, TRUE))
    expect_null(posterior_metadata(x, "prior_density"))
  }
  # With a gate, its atom status needs the unavailable expression law.
  unit <- prior("normal", list(0, 1))
  gated <- am_fit(~ x, list(intercept = prior_spike_and_slab(unit), x = am_scaled(unit, "sigma + 1")))
  selection <- am_resolve(gated, "mu_intercept", TRUE, TRUE)
  x <- parameter_mixed_posterior(gated, selection)
  am_expect_close(as.numeric(x), am_draws(gated, "mu_intercept", TRUE, TRUE))
  expect_null(posterior_metadata(x, "atoms"))
})

test_that("a multiplier reads the data constants of the fit on both predictor scales", {

  # 'k' names a fixed multiplier, 'j' an SD multiplier, and 'h' is read only
  # by an expression (no formula scale retains it)
  fit <- am_fit(~ x + z + (1 + x | g), list(intercept = prior("normal", list(0, 5)),
    x = am_scaled(prior("normal", list(0, 1)), "k"), z = am_scaled(prior("normal", list(0, 1)), "sigma / h")),
    random = prior_random(sd = am_scaled(am_sd_prior(), "j")), data = list(k = 2.5, j = 1.5, h = 4))
  sigma <- am_posterior(fit)[, "sigma"]
  for(scale in c(TRUE, FALSE)){
    divisor <- if(scale) attr(fit, "formula_scale")$mu$mu_x$sd else 1
    am_expect_close(am_draws(fit, "mu_x", scale, TRUE), 2.5 * am_draws(fit, "mu_x", scale) / divisor)
    am_expect_close(am_draws(fit, "mu_z", scale, TRUE), sigma / 4 * am_draws(fit, "mu_z", scale))
    for(term in c("intercept", "x")){
      sd_name <- paste0("(mu) sd(", term, ")")
      am_expect_close(am_draws(fit, sd_name, scale, TRUE), 1.5 * am_draws(fit, sd_name, scale))
    }
  }

  # a draw view reads the data of its original fit
  view <- JAGS_with_draws(fit, coda::as.mcmc.list(fit))
  for(scale in c(TRUE, FALSE)){
    am_expect_close(am_draws(view, "mu_z", scale, TRUE), sigma / 4 * am_draws(fit, "mu_z", scale))
  }

  # an expression that the supplied draws cannot evaluate is unavailable
  samples <- am_posterior(fit)
  samples <- samples[, colnames(samples) != "sigma", drop = FALSE]
  for(scale in c(TRUE, FALSE)){
    expect_error(parameter_draws(fit, am_resolve(fit, "mu_z", scale, TRUE), model_samples = samples),
                 class = "BayesTools_apply_modifiers_unavailable")
  }

  # an original-scale correlation of a block whose intercept SD is in units of
  # the data 'j' and whose slope SD is doubled: the effective covariance (SDs
  # 1.5 * s0 and 2 * s1) mapped to e0 - c * e1 and e1 / sd(x)
  fit <- am_fit(~ x + (1 + x | g), list(intercept = prior("normal", list(0, 5)), x = prior("normal", list(0, 1))),
    prior_random(g = random_block(sd = am_sd_prior(), terms = list(
      intercept = am_scaled(am_sd_prior(), "j"), x = am_scaled(am_sd_prior(), 2)))), data = list(j = 1.5))
  scale_x <- attr(fit, "formula_scale")$mu$mu_x
  c_x <- scale_x$mean / scale_x$sd
  e0 <- 1.5 * am_draws(fit, "(mu) sd(intercept)", FALSE)
  e1 <- 2 * am_draws(fit, "(mu) sd(x)", FALSE)
  rho <- am_draws(fit, "(mu) cor(intercept,x)", FALSE)
  var_intercept <- e0^2 + c_x^2 * e1^2 - 2 * c_x * e0 * e1 * rho
  covariance <- (e0 * e1 * rho - c_x * e1^2) / scale_x$sd
  am_expect_close(am_draws(fit, "(mu) cor(intercept,x)", TRUE, TRUE),
                  covariance / (sqrt(var_intercept) * e1 / scale_x$sd), 1e-10)
  am_expect_close(am_draws(fit, "(mu) sd(intercept)", TRUE, TRUE), sqrt(var_intercept), 1e-10)
  # The applied posterior is available even when its prior law needs
  # the joint covariance and the multiplier read from the data.
  selection <- am_resolve(fit, "(mu) cor(intercept,x)", TRUE, TRUE)
  am_expect_applied_without_law(fit, selection, TRUE)
  expect_error(parameter_transform(fit, selection), class = "BayesTools_apply_modifiers_unsupported")
})

test_that("two formulas apply their own multipliers", {

  data <- am_data$data
  fit <- suppressWarnings(suppressMessages(JAGS_fit(
    model_syntax = paste0("model{\nfor(i in 1:N){\n  y1[i] ~ dnorm(mu1[i], 1/pow(sigma, 2))\n",
                          "  y2[i] ~ dnorm(mu2[i], 1/pow(sigma, 2))\n}\n}"),
    data = list(y1 = am_data$y, y2 = am_data$y2, N = am_data$n),
    prior_list = list(sigma = prior("normal", list(0, 2), list(0, Inf))),
    formula_list = list(mu1 = ~ x, mu2 = ~ x),
    formula_data_list = list(mu1 = data, mu2 = data),
    formula_prior_list = list(
      mu1 = list(intercept = prior("normal", list(0, 5)), x = am_scaled(prior("normal", list(0, 1)), "sigma")),
      mu2 = list(intercept = prior("normal", list(0, 5)), x = am_scaled(prior("normal", list(0, 1)), 3))),
    chains = 1, adapt = 100, burnin = 150, sample = 200, seed = 2
  )))
  sigma <- am_posterior(fit)[, "sigma"]
  am_expect_close(am_draws(fit, "mu1_x", apply_modifiers = TRUE), sigma * am_draws(fit, "mu1_x"))
  am_expect_close(am_draws(fit, "mu2_x", apply_modifiers = TRUE), 3 * am_draws(fit, "mu2_x"))
  catalog <- parameter_catalog(fit, apply_modifiers = TRUE)
  display <- stats::setNames(catalog$quantities$display_scale, catalog$quantities$canonical_name)
  expect_match(display[["mu1_x"]], "* sigma", fixed = TRUE)
  expect_match(display[["mu2_x"]], "* 3", fixed = TRUE)
  for(parameter in c("mu1", "mu2")){
    applied <- function(name) am_draws(fit, paste0(parameter, "_", name), apply_modifiers = TRUE)
    predictor <- outer(applied("intercept"), rep(1, nrow(data))) + outer(applied("x"), data$x)
    evaluated <- t(JAGS_evaluate_formula(fit, parameter = parameter, formula_target = "fixed"))
    expect_lt(max(abs(predictor - unname(evaluated))), 1e-10)
  }
})

test_that("the SDs of a block with one multiplier are |m| * sd on both predictor scales", {

  fit <- am_fits()$applied
  sigma <- am_posterior(fit)[, "sigma"]
  for(scale in c(TRUE, FALSE)){
    for(term in c("intercept", "x")){
      sd_name <- paste0("(mu) sd(", term, ")")
      var_name <- paste0("(mu) var(", term, ")")
      am_expect_close(am_draws(fit, sd_name, scale, TRUE), sigma * am_draws(fit, sd_name, scale, FALSE))
      am_expect_close(am_draws(fit, var_name, scale, TRUE), sigma^2 * am_draws(fit, var_name, scale, FALSE))
    }
    # the correlations are those of the declared covariance (the common
    # multiplier cancels)
    for(name in am_catalog_name(parameter_catalog(fit, transform_scaled = scale), "correlation")){
      am_expect_close(am_draws(fit, name, scale, TRUE), am_draws(fit, name, scale, FALSE))
    }
  }
})

test_that("the original-scale SDs of a block with two multipliers are those of the effective covariance", {

  fit <- am_fits()$mixed
  sigma <- am_posterior(fit)[, "sigma"]
  scale_x <- attr(fit, "formula_scale")$mu$mu_x
  # the declared fitted-scale SDs and correlation
  s0 <- am_draws(fit, "(mu) sd(intercept)", FALSE)
  s1 <- am_draws(fit, "(mu) sd(x)", FALSE)
  correlation_name <- am_catalog_name(parameter_catalog(fit, transform_scaled = FALSE), "correlation")
  expect_length(correlation_name, 1L)
  rho <- am_draws(fit, correlation_name, FALSE)
  # the effective covariance of the latent effects (SDs sigma * s0 and 2 * s1)
  # mapped to the original predictor: e0 - c * e1 and e1 / sd(x)
  m0 <- sigma
  m1 <- 2
  c_x <- scale_x$mean / scale_x$sd
  var_intercept <- (m0 * s0)^2 + c_x^2 * (m1 * s1)^2 - 2 * c_x * m0 * m1 * s0 * s1 * rho
  sd_slope <- m1 * s1 / scale_x$sd
  covariance <- (m0 * m1 * s0 * s1 * rho - c_x * (m1 * s1)^2) / scale_x$sd

  am_expect_close(am_draws(fit, "(mu) sd(intercept)", TRUE, TRUE), sqrt(var_intercept), 1e-10)
  am_expect_close(am_draws(fit, "(mu) var(intercept)", TRUE, TRUE), var_intercept, 1e-10)
  am_expect_close(am_draws(fit, "(mu) sd(x)", TRUE, TRUE), sd_slope, 1e-10)
  am_expect_close(am_draws(fit, "(mu) var(x)", TRUE, TRUE), sd_slope^2, 1e-10)
  # the original-scale correlation of the declared catalog is already that of
  # the effective covariance, and the applied one is the same (read from the
  # effective covariance of its rows, to rounding)
  original_correlation <- am_catalog_name(parameter_catalog(fit), "correlation")
  am_expect_close(am_draws(fit, original_correlation, TRUE, TRUE), covariance / (sqrt(var_intercept) * sd_slope), 1e-10)
  am_expect_close(am_draws(fit, original_correlation, TRUE, TRUE), am_draws(fit, original_correlation, TRUE, FALSE))

  # an SD reads the multipliers of the columns its row combines: without the
  # draws of sigma, the slope SD (a row of one column) is still 2 * s1 / sd(x),
  # and the intercept SD (both columns) is refused naming sigma
  samples <- am_posterior(fit)
  samples <- samples[, colnames(samples) != "sigma", drop = FALSE]
  supplied <- function(name) parameter_draws(fit, am_resolve(fit, name, TRUE, TRUE), model_samples = samples)
  am_expect_close(as.numeric(as.matrix(supplied("(mu) sd(x)"))), sd_slope, 1e-10)
  expect_error(supplied("(mu) sd(intercept)"), "'sigma'", class = "BayesTools_apply_modifiers_missing")
  # the correlation (no modifier: its rows combine the intercept column) too
  expect_error(supplied(original_correlation), "'sigma'", class = "BayesTools_apply_modifiers_missing")

  # the fitted-scale SDs: each its own multiplier
  am_expect_close(am_draws(fit, "(mu) sd(intercept)", FALSE, TRUE), sigma * s0)
  am_expect_close(am_draws(fit, "(mu) sd(x)", FALSE, TRUE), 2 * s1)
  # the declared original-scale intercept SD has no value on the declared
  # scale of its prior, as before
  expect_error(am_draws(fit, "(mu) sd(intercept)", TRUE, FALSE),
               class = "BayesTools_formula_transform_unavailable")
})

test_that("the original-scale SDs of a diagonal block with two multipliers are those of the effective covariance", {

  fit <- am_fit(~ x + diag(1 + x | g), list(intercept = prior("normal", list(0, 5)), x = prior("normal", list(0, 1))),
    prior_random(g = random_block(sd = am_sd_prior(), terms = list(
      intercept = am_scaled(am_sd_prior(), "sigma"), x = am_scaled(am_sd_prior(), 2)))))
  sigma <- am_posterior(fit)[, "sigma"]
  scale_x <- attr(fit, "formula_scale")$mu$mu_x
  c_x <- scale_x$mean / scale_x$sd
  s0 <- am_draws(fit, "(mu) sd(intercept)", FALSE)
  s1 <- am_draws(fit, "(mu) sd(x)", FALSE)
  # uncorrelated columns with the SDs sigma * s0 and 2 * s1, mapped to
  # e0 - c * e1 and e1 / sd(x)
  var_intercept <- (sigma * s0)^2 + c_x^2 * (2 * s1)^2
  am_expect_close(am_draws(fit, "(mu) var(intercept)", TRUE, TRUE), var_intercept, 1e-10)
  am_expect_close(am_draws(fit, "(mu) sd(intercept)", TRUE, TRUE), sqrt(var_intercept), 1e-10)
  am_expect_close(am_draws(fit, "(mu) sd(x)", TRUE, TRUE), 2 * s1 / scale_x$sd, 1e-10)
})

test_that("an original-scale SD reads only the multipliers of the columns its row combines", {

  # only x is standardized: the original intercept row combines the intercept
  # and x columns (SDs s0 and 2 * s1), and the multiplier 's' of z is unrelated
  random <- prior_random(g = random_block(sd = am_sd_prior(), terms = list(
    x = am_scaled(am_sd_prior(), 2), z = am_scaled(am_sd_prior(), "s"))))
  priors <- list(intercept = prior("normal", list(0, 5)), x = prior("normal", list(0, 1)), z = prior("normal", list(0, 1)))
  prior_list <- list(sigma = prior("normal", list(0, 2), list(0, Inf)), s = prior("gamma", list(2, 2)))
  formulas <- list(us = ~ x + z + (1 + x + z | g), diag = ~ x + z + diag(1 + x + z | g))
  for(covariance in names(formulas)){
    fit <- am_fit(formulas[[covariance]], priors, random, prior_list = prior_list)
    scale_x <- attr(fit, "formula_scale")$mu$mu_x
    c_x <- scale_x$mean / scale_x$sd
    s0 <- am_draws(fit, "(mu) sd(intercept)", FALSE)
    s1 <- am_draws(fit, "(mu) sd(x)", FALSE)
    correlated <- "(mu) cor(intercept,x)" %in% parameter_catalog(fit, transform_scaled = FALSE)$quantities$canonical_name
    expect_identical(correlated, covariance == "us")
    rho <- if(correlated) am_draws(fit, "(mu) cor(intercept,x)", FALSE) else 0
    var_intercept <- s0^2 + c_x^2 * (2 * s1)^2 - 2 * c_x * s0 * 2 * s1 * rho
    am_expect_close(am_draws(fit, "(mu) var(intercept)", TRUE, TRUE), var_intercept, 1e-10)
    am_expect_close(am_draws(fit, "(mu) sd(intercept)", TRUE, TRUE), sqrt(var_intercept), 1e-10)

    # from a complete supplied matrix and from one without 's'; the SD of z
    # needs 's', and its refusal names it
    samples <- am_posterior(fit)
    without_s <- samples[, colnames(samples) != "s", drop = FALSE]
    supplied <- function(name, samples){
      as.numeric(as.matrix(parameter_draws(fit, am_resolve(fit, name, TRUE, TRUE), model_samples = samples)))
    }
    am_expect_close(supplied("(mu) sd(intercept)", samples), sqrt(var_intercept), 1e-10)
    am_expect_close(supplied("(mu) var(intercept)", without_s), var_intercept, 1e-10)
    expect_error(supplied("(mu) sd(z)", without_s), "'s'", class = "BayesTools_apply_modifiers_missing")
  }
})

test_that("an original-scale correlation reads only the multipliers of its two rows", {

  # a gated multiplier 't' on the intercept SD, -1 on that of the
  # standardized x and a positive 's' on that of z: the original rows of x and
  # z combine only their own columns, so cor(x,z) is the declared one times -1
  # on both scales
  fit <- am_fit(~ x + z + (1 + x + z | g),
    list(intercept = prior("normal", list(0, 5)), x = prior("normal", list(0, 1)), z = prior("normal", list(0, 1))),
    prior_random(g = random_block(sd = am_sd_prior(), parameterization = "noncentered", terms = list(
      intercept = am_scaled(am_sd_prior(), "t"), x = am_scaled(am_sd_prior(), "d"), z = am_scaled(am_sd_prior(), "s")))),
    prior_list = list(sigma = prior("normal", list(0, 2), list(0, Inf)), d = prior("point", list(-1)),
      s = prior("gamma", list(2, 2)),
      t = prior_spike_and_slab(prior("normal", list(1, 0.1)), prior_inclusion = prior("beta", list(1, 1)))))
  declared <- am_draws(fit, "(mu) cor(x,z)", FALSE)
  for(scale in c(TRUE, FALSE)){
    am_expect_close(am_draws(fit, "(mu) cor(x,z)", scale, TRUE), -declared, 1e-10)
    expect_error(am_draws(fit, "(mu) cor(intercept,x)", scale, TRUE), class = "BayesTools_apply_modifiers_gated")
  }
  # supplied draws without the gated multiplier serve it; without 's', which
  # it needs, it is refused by name
  samples <- am_posterior(fit)
  supplied <- function(samples){
    parameter_draws(fit, am_resolve(fit, "(mu) cor(x,z)", TRUE, TRUE), model_samples = samples)
  }
  without_t <- samples[, !grepl("^t($|_)", colnames(samples)), drop = FALSE]
  am_expect_close(as.numeric(as.matrix(supplied(without_t))), -declared, 1e-10)
  expect_error(supplied(samples[, colnames(samples) != "s", drop = FALSE]), "'s'", class = "BayesTools_apply_modifiers_missing")
})

test_that("a correlation without a modifier reads only the multipliers of its two rows", {

  # positive multipliers 'sigma' and 2 on the intercept and the standardized
  # x, the data 'j' and a sampled 's' on the unrelated z and w: cor(intercept,x)
  # keeps its declared law (the declared route reads every multiplier of the
  # block and refuses 'j') and is read from the effective covariance of its
  # rows, e0 - c * e1 and e1 / sd(x) with e0 = sigma * s0 and e1 = 2 * s1
  sd_prior <- am_sd_prior()
  fit <- am_fit(~ x + z + w + (1 + x + z + w | g),
    list(intercept = prior("normal", list(0, 5)), x = prior("normal", list(0, 1)),
         z = prior("normal", list(0, 1)), w = prior("normal", list(0, 1))),
    prior_random(g = random_block(sd = sd_prior, parameterization = "noncentered", terms = list(
      intercept = am_scaled(sd_prior, "sigma"), x = am_scaled(sd_prior, 2), z = am_scaled(sd_prior, "j"),
      w = am_scaled(sd_prior, "s")))),
    prior_list = list(sigma = prior("normal", list(0, 2), list(0, Inf)), s = prior("gamma", list(2, 2))),
    data = list(j = 1.5))
  scale_x <- attr(fit, "formula_scale")$mu$mu_x
  c_x <- scale_x$mean / scale_x$sd
  e0 <- am_posterior(fit)[, "sigma"] * am_draws(fit, "(mu) sd(intercept)", FALSE)
  e1 <- 2 * am_draws(fit, "(mu) sd(x)", FALSE)
  rho <- am_draws(fit, "(mu) cor(intercept,x)", FALSE)
  expected <- (e0 * rho - c_x * e1) / sqrt(e0^2 - 2 * c_x * e0 * e1 * rho + c_x^2 * e1^2)
  name <- "(mu) cor(intercept,x)"
  am_expect_close(am_draws(fit, name, TRUE, TRUE), expected, 1e-10)
  samples <- am_posterior(fit)
  am_expect_close(as.numeric(as.matrix(parameter_draws(fit, am_resolve(fit, name, TRUE, TRUE),
                                                       model_samples = samples[, colnames(samples) != "s"]))),
                  expected, 1e-10)
  # its display is the declared one
  catalogs <- lapply(c(declared = FALSE, applied = TRUE), function(applied) parameter_catalog(fit, apply_modifiers = applied))
  displays <- lapply(catalogs, function(catalog) catalog$quantities$display_scale[catalog$quantities$canonical_name == name])
  expect_identical(displays$applied, displays$declared)
  # without the draws of 'sigma', which its rows combine, it is refused by
  # name (the declared quantity reads it too)
  expect_error(parameter_draws(fit, am_resolve(fit, name, TRUE, TRUE),
                               model_samples = samples[, colnames(samples) != "sigma"]),
               "'sigma'", class = "BayesTools_apply_modifiers_missing")
})

test_that("a multiplier of every column the two rows of a correlation combine cancels", {

  # sigma multiplies both SDs of the block: the original-scale cor(intercept,x)
  # keeps its declared law, reads no multiplier (route "common") and is the
  # declared one, from the fit, from draws without sigma and from a view of
  # them; the rows are e0 - c * e1 and e1 / sd(x)
  name <- "(mu) cor(intercept,x)"
  expected_correlation <- function(fit){
    scale_x <- attr(fit, "formula_scale")$mu$mu_x
    c_x <- scale_x$mean / scale_x$sd
    s0 <- am_draws(fit, "(mu) sd(intercept)", FALSE)
    s1 <- am_draws(fit, "(mu) sd(x)", FALSE)
    rho <- am_draws(fit, name, FALSE)
    (s0 * rho - c_x * s1) / sqrt(s0^2 - 2 * c_x * s0 * s1 * rho + c_x^2 * s1^2)
  }
  fit <- am_fits()$applied
  selection <- am_resolve(fit, name, TRUE, TRUE)
  expect_identical(selection$quantities$extraction_key[[1L]]$modifier[c("route", "declared_law", "nodes")],
                   list(route = "common", declared_law = TRUE, nodes = character()))
  expected <- expected_correlation(fit)
  samples <- am_posterior(fit)
  without_sigma <- samples[, colnames(samples) != "sigma", drop = FALSE]
  for(draws in list(parameter_draws(fit, selection),
                    parameter_draws(fit, selection, model_samples = without_sigma),
                    parameter_draws(JAGS_with_draws(fit, coda::mcmc(without_sigma)), selection))){
    am_expect_close(as.numeric(as.matrix(draws)), expected, 1e-10)
  }
  am_expect_close(am_draws(fit, name, TRUE, FALSE), expected, 1e-10)

  # a third column with its own multiplier 'q': the rows of cor(intercept,x)
  # combine only columns of the signed 's', and the correlation reads neither
  # 's' nor 'q', from a matrix and from a view without either or both
  sd_prior <- am_sd_prior()
  fit <- am_fit(~ x + z + (1 + x + z | g),
    list(intercept = prior("normal", list(0, 5)), x = prior("normal", list(0, 1)), z = prior("normal", list(0, 1))),
    prior_random(g = random_block(sd = sd_prior, parameterization = "noncentered", terms = list(
      intercept = am_scaled(sd_prior, "s"), x = am_scaled(sd_prior, "s"), z = am_scaled(sd_prior, "q")))),
    prior_list = list(sigma = prior("normal", list(0, 2), list(0, Inf)), s = prior("normal", list(0, 1)),
                      q = prior("gamma", list(2, 2))))
  selection <- am_resolve(fit, name, TRUE, TRUE)
  expect_identical(selection$quantities$extraction_key[[1L]]$modifier[c("route", "declared_law", "nodes")],
                   list(route = "common", declared_law = TRUE, nodes = character()))
  full <- as.numeric(as.matrix(parameter_draws(fit, selection)))
  am_expect_close(full, expected_correlation(fit), 1e-10)
  samples <- am_posterior(fit)
  for(omit in list("s", "q", c("s", "q"))){
    reduced <- samples[, !colnames(samples) %in% omit, drop = FALSE]
    am_expect_close(as.numeric(as.matrix(parameter_draws(fit, selection, model_samples = reduced))), full)
    am_expect_close(as.numeric(as.matrix(parameter_draws(JAGS_with_draws(fit, coda::mcmc(reduced)), selection))), full)
  }

  # an SD of the block that is also a multiplier of the block stays one of
  # its coordinates: the SD of the intercept as the common multiplier or as
  # that of the unrelated z, and the SD of x as that of z; the correlation
  # and the original-scale SD of the intercept, |m| * sqrt(s0^2 - 2 c s0 s1
  # rho + c^2 s1^2), are served from the fit, a complete matrix and a view
  sd_names <- c("mu__xREx__g_intercept", "mu__xREx__g_x")
  for(multipliers in list(c(sd_names[[1L]], sd_names[[1L]], "s"), c("s", "s", sd_names[[1L]]),
                          c("sigma", "sigma", sd_names[[2L]]))){
    fit <- am_fit(~ x + z + (1 + x + z | g),
      list(intercept = prior("normal", list(0, 5)), x = prior("normal", list(0, 1)), z = prior("normal", list(0, 1))),
      prior_random(g = random_block(sd = sd_prior, parameterization = "noncentered", terms = list(
        intercept = am_scaled(sd_prior, multipliers[[1L]]), x = am_scaled(sd_prior, multipliers[[2L]]),
        z = am_scaled(sd_prior, multipliers[[3L]])))),
      prior_list = list(sigma = prior("normal", list(0, 2), list(0, Inf)), s = prior("normal", list(0, 1))))
    samples <- am_posterior(fit)
    expect_true(all(sd_names %in% colnames(samples)))
    expect_identical(am_resolve(fit, name, TRUE, TRUE)$quantities$extraction_key[[1L]]$modifier$route, "common")
    scale_x <- attr(fit, "formula_scale")$mu$mu_x
    c_x <- scale_x$mean / scale_x$sd
    s0 <- am_draws(fit, "(mu) sd(intercept)", FALSE)
    s1 <- am_draws(fit, "(mu) sd(x)", FALSE)
    rho <- am_draws(fit, name, FALSE)
    expected <- list(expected_correlation(fit),
                     unname(abs(samples[, multipliers[[1L]]])) * sqrt(s0^2 - 2 * c_x * s0 * s1 * rho + c_x^2 * s1^2))
    names(expected) <- c(name, "(mu) sd(intercept)")
    for(quantity in names(expected)){
      selection <- am_resolve(fit, quantity, TRUE, TRUE)
      for(draws in list(parameter_draws(fit, selection),
                        parameter_draws(fit, selection, model_samples = samples),
                        parameter_draws(JAGS_with_draws(fit, coda::mcmc(samples)), selection))){
        am_expect_close(as.numeric(as.matrix(draws)), expected[[quantity]], 1e-10)
      }
    }
  }

  # an SD of the block fixed by a point prior is read from its prior: the SD
  # of x as the multiplier of z (route "common" on the original scale) or of
  # the intercept (the effective covariance); the correlations, and the SD
  # and variance of the intercept, from a matrix without its column are those
  # of the complete draws on both scales
  for(multipliers in list(c("sigma", "sigma", sd_names[[2L]]), c(sd_names[[2L]], "sigma", "s"))){
    fit <- am_fit(~ x + z + (1 + x + z | g),
      list(intercept = prior("normal", list(0, 5)), x = prior("normal", list(0, 1)), z = prior("normal", list(0, 1))),
      prior_random(g = random_block(sd = sd_prior, parameterization = "noncentered", terms = list(
        intercept = am_scaled(sd_prior, multipliers[[1L]]), x = am_scaled(prior("point", list(0.7)), multipliers[[2L]]),
        z = am_scaled(sd_prior, multipliers[[3L]])))),
      prior_list = list(sigma = prior("normal", list(0, 2), list(0, Inf)), s = prior("normal", list(0, 1))))
    expect_identical(am_resolve(fit, name, TRUE, TRUE)$quantities$extraction_key[[1L]]$modifier$route,
                     if(multipliers[[1L]] == "sigma") "common" else "effective")
    reduced <- am_posterior(fit)
    expect_true(all(reduced[, sd_names[[2L]]] == 0.7))
    reduced <- reduced[, colnames(reduced) != sd_names[[2L]], drop = FALSE]
    for(scale in c(FALSE, TRUE)){
      for(quantity in c(name, "(mu) cor(intercept,z)", "(mu) cor(x,z)", "(mu) sd(intercept)", "(mu) var(intercept)")){
        selection <- am_resolve(fit, quantity, scale, TRUE)
        am_expect_close(as.numeric(as.matrix(parameter_draws(fit, selection, model_samples = reduced))),
                        as.numeric(as.matrix(parameter_draws(fit, selection))))
      }
    }
  }
})

test_that("a multiplier of a pair that is not certified nonzero leaves its correlation undefined where it is zero", {

  # the monitored node 'm <- step(delta)', without a declared law, multiplies
  # both SDs: the applied correlation is read with it on both scales, the
  # declared one where m is 1 and undefined where it is 0, and is not served
  # as declared
  sd_prior <- prior("normal", list(0, 0.1), list(0, Inf))
  fit <- suppressWarnings(suppressMessages(JAGS_fit(
    "model{ m <- step(delta); for(i in 1:N){ y[i] ~ dnorm(mu[i], 1/pow(sigma, 2)) }}",
    data = list(y = 0.3 * am_data$data$x + sin(seq_len(am_data$n)), N = am_data$n),
    prior_list = list(sigma = prior("normal", list(0, 2), list(0, Inf)), delta = prior("normal", list(0, 1))),
    formula_list = list(mu = ~ x + (1 + x | g)), formula_data_list = list(mu = am_data$data),
    formula_prior_list = list(mu = list(intercept = prior("normal", list(0, 1)), x = prior("normal", list(0, 1)))),
    formula_scale_list = list(mu = list(x = TRUE)),
    formula_random_prior_list = list(mu = prior_random(g = random_block(sd = sd_prior, parameterization = "noncentered",
      terms = list(intercept = am_scaled(sd_prior, "m"), x = am_scaled(sd_prior, "m"))))),
    add_parameters = "m", chains = 1, adapt = 100, burnin = 150, sample = 200, seed = 1)))
  samples <- am_posterior(fit)
  zero <- samples[, "m"] == 0
  expect_true(any(zero) && any(!zero))
  name <- "(mu) cor(intercept,x)"
  for(scale in c(FALSE, TRUE)){
    applied <- am_draws(fit, name, scale, TRUE)
    expect_identical(is.na(applied), unname(zero))
    am_expect_close(applied[!zero], am_draws(fit, name, scale)[!zero])
    selection <- am_resolve(fit, name, scale, TRUE)
    am_expect_applied_without_law(fit, selection, scale)
    expect_error(parameter_draws(fit, selection, model_samples = samples[, colnames(samples) != "m", drop = FALSE]),
                 "'m'", class = "BayesTools_apply_modifiers_missing")
    partial <- samples
    partial[1L, "m"] <- NA_real_
    expect_error(parameter_draws(fit, selection, model_samples = partial),
                 class = "BayesTools_formula_transform_unavailable")
  }
})

# a fit of 'random' whose multiplier is the monitored node 'm <- step(delta)'
am_fit_step <- function(formula, random, formula_data = am_data$data){
  suppressWarnings(suppressMessages(JAGS_fit(
    "model{ m <- step(delta); for(i in 1:N){ y[i] ~ dnorm(mu[i], 1/pow(sigma, 2)) }}",
    data = list(y = 0.3 * am_data$data$x + sin(seq_len(am_data$n)), N = am_data$n),
    prior_list = list(sigma = prior("normal", list(0, 2), list(0, Inf)), delta = prior("normal", list(0, 1))),
    formula_list = list(mu = formula), formula_data_list = list(mu = formula_data),
    formula_prior_list = list(mu = list(intercept = prior("normal", list(0, 1)), x = prior("normal", list(0, 1)))),
    formula_scale_list = list(mu = list(x = TRUE)), formula_random_prior_list = list(mu = random),
    add_parameters = "m", chains = 1, adapt = 100, burnin = 150, sample = 200, seed = 1)))
}

test_that("a multiplier of one side of a pair that is not certified nonzero leaves its correlation undefined where it is zero", {

  # 'm <- step(delta)' multiplies only the SD of the standardized x: the
  # fitted-scale correlation (the declared one times the sign of m) and the
  # original-scale one (from the effective covariance of its rows) are the
  # declared ones where m is 1 and undefined where it is 0, and are not
  # served as declared
  sd_prior <- prior("normal", list(0, 0.1), list(0, Inf))
  fit <- am_fit_step(~ x + (1 + x | g), prior_random(g = random_block(sd = sd_prior, parameterization = "noncentered",
    terms = list(intercept = sd_prior, x = am_scaled(sd_prior, "m")))))
  zero <- am_posterior(fit)[, "m"] == 0
  expect_true(any(zero) && any(!zero))
  name <- "(mu) cor(intercept,x)"
  for(scale in c(FALSE, TRUE)){
    applied <- am_draws(fit, name, scale, TRUE)
    expect_identical(is.na(applied), unname(zero))
    am_expect_close(applied[!zero], am_draws(fit, name, scale)[!zero], 1e-10)
    am_expect_applied_without_law(fit, am_resolve(fit, name, scale, TRUE), scale)
  }
})

test_that("a multiple correlation is undefined when either applied SD is zero", {

  sd_prior <- prior("normal", list(0, 0.1), list(0, Inf))
  scaled <- am_scaled(sd_prior, "m")
  for(side in c("intercept", "f", "both")){
    block <- random_block(
      sd = if(side == "both") scaled else sd_prior,
      terms = if(side != "both") stats::setNames(list(scaled), side),
      contrasts = c(f = "meandif"), parameterization = "noncentered")
    fit <- am_fit_step(~ x + (1 + f | g), prior_random(g = block))
    zero <- am_posterior(fit)[, "m"] == 0
    expect_true(any(zero) && any(!zero))
    name <- "(mu) cor_total(intercept,f)"
    for(scale in c(FALSE, TRUE)){
      applied <- am_draws(fit, name, scale, TRUE)
      expect_identical(is.na(applied), unname(zero))
      am_expect_close(applied[!zero], am_draws(fit, name, scale)[!zero])
      am_expect_applied_without_law(fit, am_resolve(fit, name, scale, TRUE), scale)
    }
  }
})

test_that("a multiplier of a structured block that is not certified nonzero leaves its rho undefined where it is zero", {

  # 'm <- step(delta)' multiplies the SDs of a cs() and of an hcs() block:
  # their rho and its pairwise aliases are read with it on both scales, the
  # declared rho where m is 1 and undefined where it is 0, declared possibly
  # undefined (a summary uses the defined draws), and are not served as
  # declared
  sd_prior <- prior("normal", list(0, 0.1), list(0, Inf))
  for(formula in list(~ x + cs(f | g), ~ x + hcs(f | g))){
    fit <- am_fit_step(formula, prior_random(sd = am_scaled(sd_prior, "m")))
    samples <- am_posterior(fit)
    zero <- samples[, "m"] == 0
    expect_true(any(zero) && any(!zero))
    for(scale in c(FALSE, TRUE)){
      declared <- am_draws(fit, "(mu) cor", scale)
      for(name in c("(mu) cor", "(mu) cor(f[a],f[b])")){
        applied <- am_draws(fit, name, scale, TRUE)
        expect_identical(is.na(applied), unname(zero))
        am_expect_close(applied[!zero], declared[!zero])
        expect_identical(vapply(c(FALSE, TRUE), function(apply_modifiers){
          am_resolve(fit, name, scale, apply_modifiers)$quantities$definedness
        }, character(1)), c("always", "correlation"))
        # (the alias names the rho row, whose canonical name keys the metadata)
        draws <- parameter_draws(fit, am_resolve(fit, name, scale, TRUE))
        expect_identical(posterior_metadata(draws, "undefined_draws"), c("(mu) cor" = "correlation"))
        values <- as.numeric(as.matrix(draws))
        posterior_metadata(values, "undefined_draws") <- posterior_metadata(draws, "undefined_draws")
        summary <- ensemble_estimates_table(list("(mu) cor" = values), "(mu) cor")
        expect_equal(summary[1L, "Mean"], mean(applied[!zero]))
      }
      selection <- am_resolve(fit, "(mu) cor", scale, TRUE)
      am_expect_applied_without_law(fit, selection, scale)
      expect_error(parameter_draws(fit, selection, model_samples = samples[, colnames(samples) != "m", drop = FALSE]),
                   "'m'", class = "BayesTools_apply_modifiers_missing")
      # a missing draw of the multiplier is refused, not left unmasked
      partial <- samples
      partial[which(zero)[[1L]], "m"] <- NA_real_
      refusal <- tryCatch(parameter_draws(fit, selection, model_samples = partial), error = identity)
      expect_s3_class(refusal, "BayesTools_formula_transform_unavailable")
      expect_identical(refusal$reason, "nonfinite_transform")
    }
  }

  # the rho of an ar1(), of a har() and of a car() block likewise: the
  # effective covariance of the block is zero where m is, and a summary uses
  # the defined draws
  data <- am_data$data
  data$time <- as.numeric(data$f)
  for(formula in list(~ x + ar1(f | g), ~ x + har(f | g), ~ x + car(time | g))){
    fit <- am_fit_step(formula, prior_random(sd = am_scaled(sd_prior, "m")), formula_data = data)
    zero <- am_posterior(fit)[, "m"] == 0
    expect_true(any(zero) && any(!zero))
    for(scale in c(FALSE, TRUE)){
      applied <- am_draws(fit, "(mu) cor", scale, TRUE)
      expect_identical(is.na(applied), unname(zero))
      am_expect_close(applied[!zero], am_draws(fit, "(mu) cor", scale)[!zero])
      selection <- am_resolve(fit, "(mu) cor", scale, TRUE)
      expect_identical(selection$quantities$definedness, "correlation")
      draws <- parameter_draws(fit, selection)
      values <- as.numeric(as.matrix(draws))
      posterior_metadata(values, "undefined_draws") <- posterior_metadata(draws, "undefined_draws")
      expect_equal(ensemble_estimates_table(list("(mu) cor" = values), "(mu) cor")[1L, "Mean"], mean(applied[!zero]))
    }
  }
})

test_that("indexed and point-prior multipliers are read by their coordinates", {

  # 'v[1]' on the intercept and 'v[2]' on z, a point prior 'h' on the
  # standardized x: an omitted multiplier that the rows do not combine is not
  # read, a point prior is its value, and a needed one is refused by name
  sd_prior <- am_sd_prior()
  fit <- am_fit(~ x + z + (1 + x + z | g),
    list(intercept = prior("normal", list(0, 5)), x = prior("normal", list(0, 1)), z = prior("normal", list(0, 1))),
    prior_random(g = random_block(sd = sd_prior, parameterization = "noncentered", terms = list(
      intercept = am_scaled(sd_prior, "v[1]"), x = am_scaled(sd_prior, "h"), z = am_scaled(sd_prior, "v[2]")))),
    prior_list = list(sigma = prior("normal", list(0, 2), list(0, Inf)),
                      v = prior("mnormal", list(mean = 0, sd = 1, K = 2)), h = prior("point", list(1.75))))
  samples <- am_posterior(fit)
  supplied <- function(name, omit){
    as.numeric(as.matrix(parameter_draws(fit, am_resolve(fit, name, TRUE, TRUE),
                                         model_samples = samples[, colnames(samples) != omit, drop = FALSE])))
  }
  served <- list("(mu) cor(intercept,x)" = c("v[2]", "h"), "(mu) cor(x,z)" = c("v[1]", "h"),
                 "(mu) sd(x)" = c("v[1]", "v[2]", "h"))
  for(name in names(served)){
    for(omit in served[[name]]){
      am_expect_close(supplied(name, omit), am_draws(fit, name, TRUE, TRUE))
    }
  }
  expect_error(supplied("(mu) cor(intercept,x)", "v[1]"), "'v[1]'", fixed = TRUE, class = "BayesTools_apply_modifiers_missing")
  expect_error(supplied("(mu) cor(x,z)", "v[2]"), "'v[2]'", fixed = TRUE, class = "BayesTools_apply_modifiers_missing")
})

test_that("a block without an original-scale map stops only its applied quantities", {

  # `x:f:f2` without its margins makes the block design linearly dependent:
  # the applied original-scale catalog builds for a fit without modifiers and
  # for one with a modifier only on a fixed slope; a block with a modifier
  # refuses its quantities that need the map
  data <- am_data$data
  data$f2 <- factor(rep(c("u", "v"), each = 30L))
  formula <- ~ 1 + x + diag(1 + x + f + x:f:f2 | g)
  attr(formula, "coding") <- "R"
  plain <- prior("normal", list(0, 1))
  for(multiplier in list(NULL, 2)){
    fit <- am_fit(formula, list(intercept = plain, x = if(is.null(multiplier)) plain else am_scaled(plain, multiplier)),
                  prior_random(sd = am_sd_prior()), formula_data = data)
    catalog <- parameter_catalog(fit, apply_modifiers = TRUE)
    expect_identical(nrow(catalog$quantities), nrow(parameter_catalog(fit)$quantities))
    expect_identical(nrow(catalog$quantities), 23L)
    am_expect_close(am_draws(fit, "mu_x", TRUE, TRUE), if(is.null(multiplier)) am_draws(fit, "mu_x") else
      2 * am_draws(fit, "mu_x") / attr(fit, "formula_scale")$mu$mu_x$sd)
  }
  fit <- am_fit(formula, list(intercept = plain, x = plain),
    prior_random(g = random_block(sd = am_sd_prior(), terms = list(intercept = am_scaled(am_sd_prior(), 2)))),
    formula_data = data)
  catalog <- parameter_catalog(fit, apply_modifiers = TRUE)
  expect_identical(nrow(catalog$quantities), 23L)
  expect_error(am_draws(fit, "(mu) sd(intercept)", TRUE, TRUE), class = "BayesTools_formula_transform_unavailable")
})

test_that("allocated SDs and variances are |m| * sd and m^2 * var, and the shares are unchanged", {

  fit <- am_fit(~ x + random(1 | g, name = "g", covariance = "diag") + random(1 | f, name = "f", covariance = "diag"),
    list(intercept = prior("normal", list(0, 5)), x = prior("normal", list(0, 1))),
    prior_random(random_variance_allocation(name = "tot", terms = c(g = "g", f = "f"), scale = "total_variance",
      weights = prior("dirichlet", list(alpha = c(1.5, 2.5))), sd = am_scaled(prior("gamma", list(2, 2)), "sigma"))),
    add_parameters = "mu__xREx__g_xRE_STDx")
  posterior <- am_posterior(fit)
  sigma <- posterior[, "sigma"]
  for(scale in c(TRUE, FALSE)){
    for(name in c("(mu) g: sd(intercept)", "(mu) f: sd(intercept)", "(mu) tot: sd_total")){
      am_expect_close(am_draws(fit, name, scale, TRUE), sigma * am_draws(fit, name, scale))
    }
    for(name in c("(mu) g: var(intercept)", "(mu) f: var(intercept)", "(mu) tot: var_total")){
      am_expect_close(am_draws(fit, name, scale, TRUE), sigma^2 * am_draws(fit, name, scale))
    }
    for(name in c("(mu) tot: var_prop(g)", "(mu) tot: var_prop(f)")){
      expect_identical(am_draws(fit, name, scale, TRUE), am_draws(fit, name, scale))
    }
  }
  # the applied SD is that of the latent effects in the model
  am_expect_close(am_draws(fit, "(mu) g: sd(intercept)", TRUE, TRUE),
                  unname(posterior[, grep("^mu__xREx__g_xRE_STDx", colnames(posterior))[1L]]))
})

test_that("a diagonal block with point SDs in different units keeps its applied values", {

  fit <- am_fit(~ x + diag(1 + x | g),
    list(intercept = prior("normal", list(0, 5)), x = prior("normal", list(0, 1))),
    prior_random(g = random_block(sd = am_sd_prior(), parameterization = "noncentered",
      terms = list(intercept = am_scaled(prior("point", list(0.5)), 2),
                   x = am_scaled(prior("point", list(0.3)), 3)))))
  scale <- attr(fit, "formula_scale")$mu$mu_x
  variance <- (2 * 0.5)^2 + (3 * 0.3 * scale$mean / scale$sd)^2
  name <- "(mu) sd(intercept)"
  refusal <- tryCatch(am_draws(fit, name), error = identity)
  expect_s3_class(refusal, "BayesTools_formula_transform_unavailable")
  expect_identical(refusal$reason, "random_sd_multiplier")
  expect_true(all(am_draws(fit, name, FALSE) == 0.5))
  expect_true(all(am_draws(fit, name, FALSE, TRUE) == 1))
  am_expect_close(am_draws(fit, name, TRUE, TRUE), rep(sqrt(variance), 200))
  am_expect_close(am_draws(fit, "(mu) var(intercept)", TRUE, TRUE), rep(variance, 200))
})

test_that("supplied draws of a parent allocation need no single random-effect block", {

  data <- transform(am_data$data, h = factor(rep(1:5, length.out = am_data$n)))
  weights <- prior("dirichlet", list(alpha = c(1, 1)))
  for(modified in c(FALSE, TRUE)){
    total <- prior("gamma", list(2, 2))
    if(modified) total <- am_scaled(total, "sigma")
    fit <- am_fit(~ x + random(1 | g, name = "g", covariance = "diag") +
                    random(1 | h, name = "h", covariance = "diag") +
                    random(1 | f, name = "f", covariance = "diag"),
      list(intercept = prior("normal", list(0, 5)), x = prior("normal", list(0, 1))),
      prior_random(
        random_variance_allocation("top", c(a = "a", b = "b"), scale = "total_variance",
                                   weights = weights, sd = total),
        random_variance_allocation("a", c(g = "g", h = "h"), scale = "total_variance",
                                   parent = allocation_ref("top", "a"), weights = weights),
        random_variance_allocation("b", c(f = "f"), scale = "total_variance",
                                   parent = allocation_ref("top", "b"), inclusion = list(f = prior("beta", list(1, 1))))),
      formula_data = data)
    samples <- am_posterior(fit)[10:1, , drop = FALSE]
    multiplier <- if(modified) samples[, "sigma"] else 1
    for(name in c("sd_total", "var_total", "var_prop(a)", "var_prop(b)")){
      quantity <- paste0("(mu) top: ", name)
      selected <- am_resolve(fit, quantity, FALSE, TRUE)
      values <- parameter_draws(fit, selected, model_samples = samples)
      power <- switch(name, sd_total = 1, var_total = 2, 0)
      am_expect_close(as.numeric(as.matrix(values)), am_draws(fit, quantity, FALSE)[10:1] * multiplier^power)
    }
  }
})

test_that("an R-squared budget applies its multiplier to its coefficients and SDs", {

  fit <- am_fit(~ x + z + (1 | g), list(intercept = prior("normal", list(0, 5)), R2 = prior_R2(random = R2_random())),
    prior_random(), add_parameters = c("mu", "mu__xREx__g_xRE_STDx"))
  posterior <- am_posterior(fit)
  sigma <- posterior[, "sigma"]
  for(scale in c(TRUE, FALSE)){
    divisor <- if(scale) attr(fit, "formula_scale")$mu$mu_x$sd else 1
    am_expect_close(am_draws(fit, "mu_x", scale, TRUE), sigma * am_draws(fit, "mu_x", scale) / divisor)
    for(name in c("mu_z", "(mu) sd(intercept)")){
      am_expect_close(am_draws(fit, name, scale, TRUE), sigma * am_draws(fit, name, scale))
    }
    expect_identical(am_draws(fit, "mu_R2", scale, TRUE), am_draws(fit, "mu_R2", scale))
  }
  am_expect_close(am_draws(fit, "(mu) sd(intercept)", FALSE, TRUE),
                  unname(posterior[, grep("^mu__xREx__g_xRE_STDx", colnames(posterior))[1L]]))
  # the applied coefficients reproduce the fixed part of the linear predictor
  design <- attr(fit, "formula_scale")$mu$mu_x
  data <- am_data$data
  applied <- function(name) am_draws(fit, name, FALSE, TRUE)
  fixed <- outer(applied("mu_intercept"), rep(1, nrow(data))) +
    outer(applied("mu_x"), (data$x - design$mean) / design$sd) + outer(applied("mu_z"), data$z)
  evaluated <- t(JAGS_evaluate_formula(fit, parameter = "mu", formula_target = "fixed"))
  expect_lt(max(abs(fixed - unname(evaluated))), 1e-10)
})

test_that("a negative number flips the support of a truncated coefficient", {

  fit <- am_fit(~ x + w, list(intercept = prior("normal", list(0, 5)), x = prior("normal", list(0, 1)),
    w = am_scaled(prior("normal", list(0, 1), list(-Inf, 0)), -2)))
  support <- function(apply_modifiers){
    catalog <- parameter_catalog(fit, apply_modifiers = apply_modifiers)
    catalog$quantities$support[[match("mu_w", catalog$quantities$canonical_name)]]$bounds
  }
  expect_identical(support(FALSE), c(-Inf, 0))
  expect_identical(support(TRUE), c(0, Inf))
  draws <- parameter_draws(fit, am_resolve(fit, "mu_w", TRUE, TRUE))
  expect_identical(posterior_metadata(draws, "support")$mu_w$bounds, c(0, Inf))
  expect_true(all(as.numeric(as.matrix(draws)) >= 0))
  am_expect_close(as.numeric(as.matrix(draws)), -2 * am_draws(fit, "mu_w"))
})

test_that("applied correlations are those of the signed effective covariance", {

  signed_fit <- function(intercept, x, prior_list){
    am_fit(~ x + (1 + x | g), list(intercept = prior("normal", list(0, 5)), x = prior("normal", list(0, 1))),
      prior_random(g = random_block(sd = am_sd_prior(), parameterization = "noncentered",
                                    terms = list(intercept = intercept, x = x))),
      prior_list = c(list(sigma = prior("normal", list(0, 2), list(0, Inf))), prior_list))
  }
  correlation <- function(fit, scale) am_catalog_name(parameter_catalog(fit, transform_scaled = scale), "correlation")
  unsupported <- "BayesTools_apply_modifiers_unsupported"

  # SD multipliers fixed at -1 and 2
  fit <- signed_fit(am_scaled(am_sd_prior(), "direction"), am_scaled(am_sd_prior(), "amplitude"),
                    list(direction = prior("point", list(-1)), amplitude = prior("point", list(2))))
  s0 <- am_draws(fit, "(mu) sd(intercept)", FALSE)
  s1 <- am_draws(fit, "(mu) sd(x)", FALSE)
  rho <- am_draws(fit, correlation(fit, FALSE), FALSE)
  am_expect_close(am_draws(fit, correlation(fit, FALSE), FALSE, TRUE), -rho)
  am_expect_close(am_draws(fit, "(mu) sd(intercept)", FALSE, TRUE), s0)
  # the original scale: the effective covariance (SDs -s0 and 2 * s1) mapped
  # to e0 - c * e1 and e1 / sd(x)
  scale_x <- attr(fit, "formula_scale")$mu$mu_x
  c_x <- scale_x$mean / scale_x$sd
  var_intercept <- s0^2 + c_x^2 * (2 * s1)^2 + 4 * c_x * s0 * s1 * rho
  covariance <- (-2 * s0 * s1 * rho - c_x * (2 * s1)^2) / scale_x$sd
  am_expect_close(am_draws(fit, correlation(fit, TRUE), TRUE, TRUE),
                  covariance / (sqrt(var_intercept) * 2 * s1 / scale_x$sd), 1e-10)
  for(scale in c(TRUE, FALSE)){
    selection <- am_resolve(fit, correlation(fit, scale), scale, TRUE)
    am_expect_applied_without_law(fit, selection, scale)
    expect_error(parameter_transform(fit, selection), class = unsupported)
  }

  # a multiplier whose prior has both signs: the declared correlation times
  # its sign per draw (the supplied draws of 's' alternate in sign)
  fit <- signed_fit(am_scaled(am_sd_prior(), "s"), am_sd_prior(), list(s = prior("normal", list(-1, 0.4))))
  samples <- am_posterior(fit)
  samples[, "s"] <- abs(samples[, "s"]) * rep(c(-1, 1), length.out = nrow(samples))
  expect_true(any(samples[, "s"] < 0) && any(samples[, "s"] > 0))
  applied <- parameter_draws(fit, am_resolve(fit, correlation(fit, FALSE), FALSE, TRUE), model_samples = samples)
  am_expect_close(as.numeric(as.matrix(applied)), sign(samples[, "s"]) * am_draws(fit, correlation(fit, FALSE), FALSE))
  catalog <- parameter_catalog(fit, transform_scaled = FALSE, apply_modifiers = TRUE)
  expect_match(catalog$quantities$display_scale[catalog$quantities$canonical_name == correlation(fit, FALSE)],
               "* sign(s)", fixed = TRUE)

  # a multiplier with an atom at zero: refused as its SD is, saying why
  fit <- signed_fit(am_scaled(am_sd_prior(), "s"), am_sd_prior(), list(
    s = prior_spike_and_slab(prior("normal", list(1, 0.1)), prior_inclusion = prior("beta", list(1, 1)))))
  for(scale in c(TRUE, FALSE)){
    expect_error(am_draws(fit, correlation(fit, scale), scale, TRUE), "'s'.*undefined where an SD of its pair is zero",
                 class = "BayesTools_apply_modifiers_gated")
  }

  # a multiple correlation sqrt(r' R_ff^-1 r) does not change sign: the
  # intercept SD times -1 in `(1 + f | g)` (three levels), against the
  # fitted correlation matrix; the correlations with a level do change sign
  fit <- am_fit(~ x + f + (1 + f | g), list(intercept = prior("normal", list(0, 5)), x = prior("normal", list(0, 1)),
    f = prior_factor("mnormal", list(0, 1), contrast = "meandif")),
    prior_random(g = random_block(sd = am_sd_prior(), parameterization = "noncentered",
                                  terms = list(intercept = am_scaled(am_sd_prior(), "direction")))),
    prior_list = list(sigma = prior("normal", list(0, 2), list(0, Inf)), direction = prior("point", list(-1))))
  posterior <- am_posterior(fit)
  R_names <- paste0("mu__xREx__g_xRE_CORx_R[", rep(1:3, 3), ",", rep(1:3, each = 3), "]")
  direct <- apply(posterior[, R_names], 1, function(values){
    R <- matrix(values, 3L)
    sqrt(drop(crossprod(R[2:3, 1], solve(R[2:3, 2:3], R[2:3, 1]))))
  })
  for(scale in c(TRUE, FALSE)){
    am_expect_close(am_draws(fit, "(mu) cor_total(intercept,f)", scale, TRUE), direct, 1e-10)
    am_expect_close(am_draws(fit, "(mu) cor(intercept,f[b])", scale, TRUE), -am_draws(fit, "(mu) cor(intercept,f[b])", scale))
  }

  # multipliers certified positive (sigma and 2): the declared correlation,
  # also for the functions without applied laws (on the original scale, it is
  # read from the effective covariance of its rows)
  fit <- am_fits()$mixed
  for(scale in c(TRUE, FALSE)){
    selection <- am_resolve(fit, correlation(fit, scale), scale, TRUE)
    declared <- am_resolve(fit, correlation(fit, scale), scale)
    # The values and their law agree. Keep the requested view so a table
    # of applied quantities does not attempt another conversion.
    reported <- parameter_mixed_posterior(fit, selection, transform_scaled = scale, apply_modifiers = FALSE)
    original <- parameter_mixed_posterior(fit, declared, transform_scaled = scale, apply_modifiers = FALSE)
    expect_true(posterior_metadata(reported, "apply_modifiers"))
    expect_false(posterior_metadata(original, "apply_modifiers"))
    posterior_metadata(original, "apply_modifiers") <- TRUE
    expect_identical(reported, original)
    expect_identical(parameter_transform(fit, selection), parameter_transform(fit, declared))
  }
})

# ---------------------------------------------------------------------------- #
# The catalog and its carriers
# ---------------------------------------------------------------------------- #

test_that("the applied catalog has the identifiers of the declared one and names its multipliers", {

  fit <- am_fits()$applied
  for(scale in c(TRUE, FALSE)){
    declared <- parameter_catalog(fit, transform_scaled = scale, apply_modifiers = FALSE)
    applied <- parameter_catalog(fit, transform_scaled = scale, apply_modifiers = TRUE)
    expect_identical(declared$modifiers, "declared")
    expect_identical(applied$modifiers, "applied")
    expect_identical(applied$predictor_scale, declared$predictor_scale)
    expect_identical(applied$quantities$quantity_id, declared$quantities$quantity_id)
    expect_identical(applied$quantities$canonical_name, declared$quantities$canonical_name)
    expect_identical(applied$aliases, declared$aliases)
    expect_identical(applied$relationships, declared$relationships)
    display <- stats::setNames(applied$quantities$display_scale, applied$quantities$canonical_name)
    declared_display <- stats::setNames(declared$quantities$display_scale, declared$quantities$canonical_name)
    expect_identical(display[["mu_x"]], paste0(if(scale) "original" else declared_display[["mu_x"]], " * sigma"))
    expect_identical(display[["mu_z"]], paste0(declared_display[["mu_z"]], " * 2"))
    expect_identical(display[["(mu) sd(intercept)"]], paste0(declared_display[["(mu) sd(intercept)"]], " * |sigma|"))
    expect_identical(display[["(mu) var(intercept)"]], paste0(declared_display[["(mu) var(intercept)"]], " * sigma^2"))
    expect_identical(display[["mu_intercept"]], if(scale) "original * effective(1, sigma)" else declared_display[["mu_intercept"]])

    selection <- parameter_catalog_resolve(applied, "mu_x")
    expect_identical(selection$modifiers, "applied")
    expect_identical(selection$schema_version, 3L)
    expect_identical(parameter_catalog_resolve(declared, "mu_x")$modifiers, "declared")
    draws <- parameter_draws(fit, selection)
    expect_true(posterior_metadata(draws, "apply_modifiers"))
    expect_false(posterior_metadata(parameter_draws(fit, parameter_catalog_resolve(declared, "mu_x")), "apply_modifiers"))
    expect_null(parameter_declared_prior(fit, selection))
    # The applied SD and variance depend on sigma as well as the fitted SD.
    # Their declared source still carries the original multiplier.
    for(name in c("(mu) sd(x)", "(mu) var(x)")){
      selected <- parameter_catalog_resolve(applied, name)
      expect_identical(selected$quantities$source_type, "composite")
      source <- scale || name == "(mu) var(x)"
      original <- parameter_declared_prior(fit, parameter_catalog_resolve(declared, name), source = source)
      expect_identical(attr(original, "multiply_by"), "sigma")
      expect_identical(parameter_declared_prior(fit, selected, source = source), original)
    }
  }
  # a number rescales the support, a parameter leaves it underived
  applied <- parameter_catalog(fit, apply_modifiers = TRUE)
  support <- stats::setNames(applied$quantities$support, applied$quantities$canonical_name)
  expect_null(support[["mu_x"]])
  expect_identical(parameter_catalog_schema()$modifiers, c("declared", "applied"))
})

test_that("applied variances refuse overflow and underflow of a nonzero multiplier", {

  fit <- am_fits()$applied
  selection <- am_resolve(fit, "(mu) var(x)", FALSE, TRUE)
  samples <- am_posterior(fit)[1:2, , drop = FALSE]
  partial <- samples
  partial[1L, "sigma"] <- Inf
  expect_error(parameter_draws(fit, am_resolve(fit, "(mu) sd(intercept)", TRUE, TRUE), model_samples = partial),
               class = "BayesTools_formula_transform_unavailable")
  for(value in c(1e160, 1e-170)){
    samples[1L, "sigma"] <- value
    expect_error(parameter_draws(fit, selection, model_samples = samples),
                 "numeric range", class = "BayesTools_formula_transform_unavailable")
  }
})

test_that("applied draws are marked on every chain and refused as supplied draws", {

  fit <- am_fit(~ x + z, list(intercept = prior("normal", list(0, 5)), x = prior("normal", list(0, 1)),
                              z = am_scaled(prior("normal", list(0, 1)), 2)), chains = 2L)
  applied <- am_resolve(fit, "mu_z", FALSE, TRUE)
  declared <- am_resolve(fit, "mu_z", FALSE)
  draws <- parameter_draws(fit, applied)
  expect_length(draws, 2L)
  for(chain in draws){
    expect_true(posterior_metadata(chain, "apply_modifiers"))
  }
  marked <- am_posterior(fit)
  posterior_metadata(marked, "apply_modifiers") <- TRUE
  for(selection in list(applied, declared)){
    for(supplied in list(draws, draws[[2L]], draws[2L], marked)){
      expect_error(parameter_draws(fit, selection, model_samples = supplied),
                   class = "BayesTools_apply_modifiers_supplied")
    }
  }
  # the fitted draws are the source of the applied quantities
  am_expect_close(as.numeric(as.matrix(parameter_draws(fit, applied, model_samples = am_posterior(fit)))),
                  2 * am_posterior(fit)[, "mu_z"])
  # the formula carrier reads draws of the fitted coordinates
  formula_draws <- function(draws){
    JAGS_formula_draws(draws, ~ x + z, "mu", am_data$data, list(intercept = prior("normal", list(0, 5)),
      x = prior("normal", list(0, 1)), z = am_scaled(prior("normal", list(0, 1)), 2)), formula_scale = list(x = TRUE))
  }
  for(supplied in list(draws, draws[[2L]], marked)){
    expect_error(formula_draws(supplied), class = "BayesTools_apply_modifiers_supplied")
  }
  expect_no_error(formula_draws(am_posterior(fit)))

  # the declared draws record the switch on the list only: a declared chain,
  # also with edited values, is supplied draws as before
  declared_draws <- parameter_draws(fit, declared)
  expect_false(posterior_metadata(declared_draws, "apply_modifiers"))
  expect_null(posterior_metadata(declared_draws[[2L]], "apply_modifiers"))
  chain <- declared_draws[[2L]]
  chain[1L, 1L] <- chain[1L, 1L] + 1
  expect_identical(as.numeric(as.matrix(parameter_draws(fit, declared, model_samples = chain))),
                   as.numeric(chain[, 1L]))

  # the draws of a fit without a modifier are its fitted coordinates under
  # either switch: they mark nothing and are supplied draws again
  plain <- am_fits()$plain
  applied_plain <- parameter_draws(plain, am_resolve(plain, "mu_z", FALSE, TRUE))
  expect_identical(applied_plain, parameter_draws(plain, am_resolve(plain, "mu_z", FALSE)))
  expect_identical(as.numeric(as.matrix(parameter_draws(plain, am_resolve(plain, "mu_z", FALSE),
                                                        model_samples = applied_plain[[1L]]))),
                   as.numeric(applied_plain[[1L]]))
})

test_that("applied draws are refused wherever supplied draws of the fit enter", {

  fit <- am_fits()$applied
  draws <- parameter_draws(fit, am_resolve(fit, "mu_z", FALSE, TRUE))
  supplied <- "BayesTools_apply_modifiers_supplied"
  for(chains in list(draws, draws[[1L]])){
    expect_error(JAGS_with_draws(fit, chains), class = supplied)
    expect_error(JAGS_evaluate_deterministic(fit, chains), class = supplied)
    expect_error(parameter_gate_states(fit, am_resolve(fit, "mu_w"), draws = chains), class = supplied)
    expect_error(marginal_estimates_table(list(mu_z = chains), list(mu_z = list()), "mu_z"), class = supplied)
  }
  expect_error(JAGS_deterministic_evaluator(fit)(draws), class = supplied)
  # one evaluator: fitted draws, then marked draws of the same columns
  evaluator <- JAGS_deterministic_evaluator(fit, nodes = "mu_w")
  posterior <- am_posterior(fit)
  expect_no_error(evaluator(posterior))
  marked <- posterior
  marked[, "mu_w_variable"] <- am_draws(fit, "mu_w_variable", apply_modifiers = TRUE)
  posterior_metadata(marked, "apply_modifiers") <- TRUE
  expect_error(evaluator(marked), class = supplied)
  # the allocation draws (simplex weights of a split variance allocation)
  allocation_data <- data.frame(x = 1:4, id = factor(c("a", "b", "a", "b")))
  compiled <- JAGS_formula(~ 1 + x + diag(1 + x | id), "mu", allocation_data,
    list(intercept = prior("normal", list(0, 1)), x = prior("normal", list(0, 1))), formula_scale = TRUE,
    prior_random = prior_random(allocation = random_variance_allocation("split", "id", target = "sd_component",
      scale = "mean_variance", sd = prior("point", list(2)))))
  allocation <- compiled$formula_design$random_effects[[1L]]$sd_binding$allocations[[1L]]
  weights <- matrix(c(0.4, 0.6, 0.7, 0.3), 2L, byrow = TRUE,
                    dimnames = list(NULL, paste0(allocation$weight_name, "[", 1:2, "]")))
  marked_weights <- weights
  posterior_metadata(marked_weights, "apply_modifiers") <- TRUE
  for(allocation_draws in list(random_allocation_weights, random_allocation_variance_shares)){
    expect_no_error(allocation_draws(allocation, weights, compiled$prior_list))
    expect_error(allocation_draws(allocation, marked_weights, compiled$prior_list), class = supplied)
  }
  # a marked chain inside a plain or named list, at any depth
  for(chains in list(list(draws[[1L]]), list(first = draws[[1L]]))){
    expect_error(JAGS_with_draws(fit, chains), class = supplied)
  }
  for(levels in list(list(intercept = draws[[1L]]), list(first = draws[[1L]], second = draws[[1L]]))){
    expect_error(marginal_estimates_table(list(mu_z = levels), list(mu_z = lapply(levels, function(level) 1)), "mu_z"),
                 class = supplied)
  }
  declared <- parameter_draws(fit, am_resolve(fit, "mu_z", FALSE))
  # a marker only in a later child, also one level deeper
  for(chains in list(list(first = declared[[1L]], second = draws[[1L]]),
                     list(first = declared[[1L]], nested = list(first = declared[[1L]], second = draws[[1L]])))){
    expect_error(JAGS_with_draws(fit, chains), class = supplied)
    expect_error(marginal_estimates_table(list(mu_z = chains), list(mu_z = lapply(chains, function(level) 1)), "mu_z"),
                 class = supplied)
  }
  # bridge sampling reads its draws as fitted coordinates
  priors <- list(mu_z = prior("normal", list(0, 1)))
  expect_error(JAGS_bridgesampling(draws, log_posterior = function(parameters, data) 0, data = list(),
                                   prior_list = priors, cores = 1), class = supplied)
  expect_error(JAGS_bridgesampling_posterior(draws[[1L]], priors), class = supplied)
  expect_error(JAGS_marglik_priors_rows(draws[[1L]], priors), class = supplied)
  expect_identical(as.numeric(JAGS_bridgesampling_posterior(declared[[1L]], priors)[, "mu_z"]),
                   as.numeric(declared[[1L]][, "mu_z"]))
  am_expect_close(JAGS_marglik_priors_rows(declared[[1L]], priors), stats::dnorm(as.numeric(declared[[1L]]), log = TRUE))
  expect_s3_class(JAGS_with_draws(fit, list(first = declared[[1L]])), "BayesTools_draws_view")
  expect_s3_class(marginal_estimates_table(list(mu_z = list(intercept = declared[[1L]])),
                                           list(mu_z = list(intercept = 1)), "mu_z"), "BayesTools_table")
  # the marker is read without the values its metadata describe: an edited
  # fitted chain with other metadata is served, an edited marked chain refused
  chain <- coda::as.mcmc.list(fit)[[1L]]
  posterior_metadata(chain, "support") <- list(sigma = posterior_support_attribute(c(0, Inf)))
  chain[1L, "sigma"] <- chain[1L, "sigma"] + 0.25
  expect_identical(as.numeric(JAGS_with_draws(fit, chain)$mcmc[[1L]][, "sigma"]), as.numeric(chain[, "sigma"]))
  edited <- draws[[1L]]
  edited[1L, 1L] <- edited[1L, 1L] + 0.1
  expect_error(JAGS_with_draws(fit, edited), class = supplied)
  # a list of samples marked as applied, before it is subset to a parameter
  samples <- list(mu_z = as.numeric(as.matrix(draws)))
  posterior_metadata(samples, "apply_modifiers") <- TRUE
  expect_error(ensemble_estimates_table(samples, "mu_z", apply_modifiers = FALSE), class = supplied)
  # the declared draws of the fit are served
  expect_s3_class(JAGS_with_draws(fit, coda::as.mcmc.list(fit)), "BayesTools_draws_view")

  # the samples of a fit with modifiers declare them also for a parameter
  # without one, which the subset to that parameter no longer carries
  samples <- as_mixed_posteriors(fit, parameters = c("sigma", "mu_z"), apply_modifiers = FALSE)
  expect_error(ensemble_estimates_table(samples, "sigma", apply_modifiers = TRUE),
               class = "BayesTools_apply_modifiers_unsupported")
  expect_s3_class(ensemble_estimates_table(samples, "sigma", apply_modifiers = FALSE), "BayesTools_table")
})

test_that("the draws of every quantity of a fit with a modifier are marked under TRUE", {

  # sigma has no modifier, but its draws under TRUE are applied draws of a
  # fit with a fixed multiplier of the number 1, a random-effect multiplier
  # of 1, or a modifier on another term
  normal <- prior("normal", list(0, 1))
  intercept <- prior("normal", list(0, 5))
  fits <- list(
    fixed_one = am_fit(~ x + z, list(intercept = intercept, x = am_scaled(normal, 1), z = normal), chains = 2L),
    random_one = am_fit(~ x + (1 | g), list(intercept = intercept, x = normal),
                        prior_random(sd = am_scaled(am_sd_prior(), 1)), chains = 2L),
    unselected = am_fit(~ x + z, list(intercept = intercept, x = normal, z = am_scaled(normal, 2)), chains = 2L)
  )
  for(fit in fits){
    draws <- parameter_draws(fit, am_resolve(fit, "sigma", FALSE, TRUE))
    expect_true(posterior_metadata(draws, "apply_modifiers"))
    expect_length(draws, 2L)
    for(chain in draws){
      expect_true(posterior_metadata(chain, "apply_modifiers"))
    }
    expect_identical(as.numeric(as.matrix(draws)), am_posterior(fit)[, "sigma"])
  }
})

test_that("the shared readers of fitted coordinates refuse applied draws and read the declared ones", {

  supplied <- "BayesTools_apply_modifiers_supplied"
  # the fitted chains with the applied draws of 'name' in its column, marked
  # on the list and on every chain
  applied_chains <- function(fit, name){
    applied <- parameter_draws(fit, am_resolve(fit, name, FALSE, TRUE))
    chains <- coda::as.mcmc.list(fit)
    out <- coda::mcmc.list(lapply(seq_along(chains), function(i){
      chain <- chains[[i]]
      chain[, name] <- as.numeric(applied[[i]][, 1L])
      posterior_metadata(chain, "apply_modifiers") <- TRUE
      chain
    }))
    posterior_metadata(out, "apply_modifiers") <- TRUE
    out
  }
  marked_matrix <- function(chains){
    out <- as.matrix(chains)
    posterior_metadata(out, "apply_modifiers") <- TRUE
    out
  }
  normal <- prior("normal", list(0, 1))

  # formula replay and prediction from chains in place of the fit
  fit <- am_fit(~ x + z, list(intercept = prior("normal", list(0, 5)), x = normal, z = am_scaled(normal, 2)),
                chains = 2L)
  with_design <- function(chains){
    for(field in c("formula_design", "formula_scale", "prior_list")){
      attr(chains, field) <- attr(fit, field, exact = TRUE)
    }
    chains
  }
  marked <- applied_chains(fit, "mu_z")
  declared <- coda::as.mcmc.list(fit)
  data <- am_data$data[1:4, , drop = FALSE]
  replay <- list(
    evaluate = function(source) JAGS_evaluate_formula(source, parameter = "mu", data = data),
    predict = function(source) JAGS_predict_formula(source, "mu", data = data, formula_target = "fixed")$value
  )
  for(reader in replay){
    am_expect_close(reader(with_design(declared)), reader(fit))
    for(source in list(marked, marked[[1L]])){
      expect_error(reader(with_design(source)), class = supplied)
    }
  }
  # a fit whose chains were replaced by applied draws, and by declared ones
  # Inject the malformed chains at the sampler boundary. There is no
  # continuation state for these synthetic projections.
  with_chains <- function(fit, chains){
    mock <- .bt_open_execution(fit)
    mock$mcmc <- chains
    .bt_seal_source(test_projection_record(mock))
  }
  replaced <- with_chains(fit, marked)
  selection <- am_resolve(fit, "mu_z", FALSE)
  expect_error(parameter_draws(replaced, selection), class = supplied)
  expect_error(parameter_draws(replaced, am_resolve(fit, "mu_z", FALSE, TRUE)), class = supplied)
  expect_error(JAGS_materialize_draws(replaced), class = supplied)
  expect_error(coda::as.mcmc.list(replaced), class = supplied)
  expect_error(runjags_estimates_table(replaced), class = supplied)
  expect_error(replay$evaluate(replaced), class = supplied)
  expect_error(JAGS_bridgesampling(replaced, function(parameters, data) 0, data = list(), cores = 1), class = supplied)
  expect_error(JAGS_extend(replaced), class = supplied)
  replaced <- with_chains(fit, declared)
  expect_identical(parameter_draws(replaced, selection), parameter_draws(fit, selection))
  # a fit marked on itself only, not on its chains
  marked_fit <- fit
  posterior_metadata(marked_fit, "apply_modifiers") <- TRUE
  expect_error(coda::as.mcmc.list(marked_fit), class = supplied)
  expect_error(JAGS_extend(marked_fit), class = supplied)
  applied_fit <- am_fits()$applied
  replaced <- with_chains(applied_fit, applied_chains(applied_fit, "mu_w_variable"))
  expect_error(JAGS_evaluate_deterministic(replaced, nodes = "mu_w"), class = supplied)

  # the predictor basis, the marginal covariance and the factor states: mu_z
  # is the multiplier of x and of the random-intercept SD, and is itself
  # reported times 2
  fit <- am_fit(~ x + z + (1 | g), list(intercept = normal, x = am_scaled(normal, "mu_z"),
                                        z = am_scaled(prior("gamma", list(3, 3)), 2)),
                prior_random(sd = am_scaled(prior("point", list(1)), "mu_z")))
  marked <- applied_chains(fit, "mu_z")
  row_blocks <- unname(split(seq_len(am_data$n), am_data$data$g))
  readers <- list(
    basis = function(samples) JAGS_formula_predictor_basis(fit, c(mu_x = 1), posterior_samples = samples)$basis,
    vcov = function(samples) random_effects_marginal_vcov(fit, "mu", posterior_samples = samples, diagonal_only = TRUE)$samples,
    states = function(samples) random_effects_marginal_factor_diagonal(
      random_effects_marginal_factor_states(fit, "mu", posterior_samples = samples, row_blocks = row_blocks))
  )
  for(reader in readers){
    am_expect_close(reader(coda::as.mcmc.list(fit)), reader(NULL))
    for(samples in list(marked, marked[[1L]], marked_matrix(marked))){
      expect_error(reader(samples), class = supplied)
    }
  }

  # the update grid and the correlation draws of an AR(1) block whose SD
  # source mu_z is reported times 2
  fit <- am_fit(~ x + z + ar1(f | g), list(intercept = normal, x = normal, z = am_scaled(prior("gamma", list(3, 3)), 2)),
                prior_random(g = random_block(covariance = random_covariance(cor = prior("normal", list(0, 0.3))),
                                              sd_source = random_sd_source("mu_z", positive = TRUE))))
  marked <- applied_chains(fit, "mu_z")
  catalog <- parameter_catalog(fit, transform_scaled = FALSE)
  correlation <- catalog$quantities$canonical_name[catalog$quantities$role == "random_correlation"][[1L]]
  plan <- random_effects_marginal_update_plan(fit, parameter_catalog_resolve(catalog, correlation))
  term <- JAGS_formula_design(fit, "mu")$random_effects[[1L]]
  grid <- function(samples) random_effects_marginal_update_grid(fit, plan, values = 0.1, posterior_samples = samples)
  expect_identical(grid(coda::as.mcmc.list(fit)), grid(NULL))
  expect_identical(random_effects_correlation_draws(term, coda::as.mcmc.list(fit)),
                   random_effects_correlation_draws(term, am_posterior(fit)))
  for(samples in list(marked, marked[[1L]], marked_matrix(marked))){
    expect_error(grid(samples), class = supplied)
    expect_error(random_effects_correlation_draws(term, samples), class = supplied)
  }
})

test_that("bridge sampling reads the chains of a fit, not its other fields", {

  # a regression on an applied chain as observed data, and the same fit with
  # an applied chain saved in another field
  source <- am_fits()$applied
  predictor <- parameter_draws(source, am_resolve(source, "mu_z", FALSE, TRUE))[[1L]]
  data <- list(X = predictor, N = nrow(predictor), y = rep(c(0, 1), length.out = nrow(predictor)))
  fit <- suppressWarnings(suppressMessages(JAGS_fit(
    "model{for(i in 1:N){ y[i] ~ dnorm(beta * X[i,1], 1) }}", data = data,
    prior_list = list(beta = prior("normal", list(0, 1))), chains = 1, adapt = 100, burnin = 150, sample = 600, seed = 5)))
  log_posterior <- function(parameters, data){
    sum(stats::dnorm(data$y, mean = parameters$beta * as.numeric(data$X), sd = 1, log = TRUE))
  }
  bridge <- function(fit) JAGS_bridgesampling(fit, log_posterior = log_posterior, data = data, seed = 95, cores = 1)$logml
  # the conjugate marginal likelihood of y ~ N(beta * x, 1), beta ~ N(0, 1)
  x <- as.numeric(predictor)
  expected <- sum(stats::dnorm(data$y, log = TRUE)) - log1p(sum(x^2)) / 2 + sum(x * data$y)^2 / (2 * (1 + sum(x^2)))
  logml <- bridge(fit)
  expect_lt(abs(logml - expected), 0.01)
  saved <- fit
  saved$saved_summary <- list(effective_coefficient = parameter_draws(source, am_resolve(source, "mu_z", FALSE, TRUE)))
  expect_identical(bridge(saved), logml)
  # a fit of the runjags package (its layout: the chains in 'mcmc') with the
  # applied chain in another field has the value of the same fit without it
  runjags_bridge <- function(fit) JAGS_bridgesampling(fit, log_posterior = log_posterior, data = data,
    prior_list = list(beta = prior("normal", list(0, 1))), seed = 95, cores = 1)$logml
  runjags_fit <- structure(list(mcmc = coda::as.mcmc.list(fit), burnin = 150, sample = 600), class = "runjags")
  plain <- runjags_bridge(runjags_fit)
  expect_lt(abs(plain - expected), 0.01)
  runjags_fit$saved_summary <- saved$saved_summary
  expect_identical(runjags_bridge(runjags_fit), plain)
})

test_that("the samples of a fit with modifiers record them and are refused by the tables under TRUE", {

  fit <- am_fits()$applied
  for(name in c("mu_z", "(mu) sd(x)")){
    samples <- parameter_plot_samples(fit, am_resolve(fit, name, FALSE), transform_scaled = FALSE, apply_modifiers = FALSE)
    expect_true(posterior_metadata(samples[[name]], "declared_modifiers"))
    expect_error(ensemble_estimates_table(samples, name, apply_modifiers = TRUE),
                 class = "BayesTools_apply_modifiers_unsupported")
    expect_s3_class(ensemble_estimates_table(samples, name, apply_modifiers = FALSE), "BayesTools_table")
  }
  expect_true(posterior_metadata(parameter_mixed_posterior(fit, am_resolve(fit, "mu_z")), "declared_modifiers"))
  plain <- am_fits()$plain
  expect_null(posterior_metadata(parameter_mixed_posterior(plain, am_resolve(plain, "mu_x")), "declared_modifiers"))
})

test_that("selections without the modifiers are refused, and those of version 2 are declared", {

  fit <- am_fits()$applied
  selection <- am_resolve(fit, "mu_x")
  without <- selection
  without$modifiers <- NULL
  expect_error(parameter_draws(fit, without))
  # a selection of the previous version (stored before the field existed)
  legacy <- without
  legacy$schema_version <- 2L
  expect_identical(.bt_parameter_selection_modifiers(legacy), "declared")
  expect_identical(parameter_draws(fit, legacy), parameter_draws(fit, selection))
  # a declared selection is not one of the applied catalog
  mismatched <- selection
  mismatched$modifiers <- "applied"
  expect_error(parameter_draws(fit, mismatched))
})

test_that("draws with applied modifiers carry no coefficient linear weights", {

  expect_error(.bt_meta_modifiers_weight_space_check(TRUE, "coefficient"), class = "BayesTools_refit_required")
  expect_true(.bt_meta_modifiers_weight_space_check(FALSE, "coefficient"))
  expect_true(.bt_meta_modifiers_weight_space_check(TRUE, "formula_contribution"))
  expect_error(.bt_meta_set(c(1, 2, 3), "apply_modifiers", NA))
})

# ---------------------------------------------------------------------------- #
# Refusals
# ---------------------------------------------------------------------------- #

test_that("a multiplier that is zero with positive prior probability is refused from its declaration", {

  priors <- function(multiplier) list(intercept = prior("normal", list(0, 5)),
                                      x = am_scaled(prior("normal", list(0, 1)), multiplier),
                                      z = prior("normal", list(0, 1)))
  gated <- am_fit(~ x + z, priors("delta"), prior_list = list(
    sigma = prior("normal", list(0, 2), list(0, Inf)),
    delta = prior_spike_and_slab(prior("normal", list(1, 0.1)), prior_inclusion = prior("beta", list(1, 1)))))
  zero <- am_fit(~ x + z, priors(0))
  for(fit in list(gated, zero)){
    applied <- parameter_catalog(fit, apply_modifiers = TRUE)
    key <- applied$quantities$extraction_key[[match("mu_x", applied$quantities$canonical_name)]]
    expect_true(key$modifier$gated)
    expect_error(parameter_draws(fit, parameter_catalog_resolve(applied, "mu_x")),
                 class = "BayesTools_apply_modifiers_gated")
    declared <- as_mixed_posteriors(fit, "mu_x", n_prior_samples = 128, apply_modifiers = FALSE)
    expect_error(ensemble_estimates_table(declared, "mu_x", apply_modifiers = TRUE),
                 class = "BayesTools_apply_modifiers_gated")
    # the quantities without the multiplier stay available
    expect_identical(am_draws(fit, "mu_z", apply_modifiers = TRUE), am_draws(fit, "mu_z"))
  }
  # (certified from the declaration: the law of the spike, not the draws)
  expect_identical(key$modifier$declarations[[1L]]$type, "constant")
  expect_identical(parameter_catalog(gated, apply_modifiers = TRUE)$quantities$extraction_key[[
    match("mu_x", parameter_catalog(gated)$quantities$canonical_name)]]$modifier$laws$delta$law, "owner")
  # the gate states of an applied quantity whose multiplier can be zero
  expect_error(parameter_gate_states(gated, am_resolve(gated, "mu_x", apply_modifiers = TRUE)),
               class = "BayesTools_apply_modifiers_unsupported")
  unit <- prior("normal", list(0, 1))
  shifted <- am_fit(~ x * z, list(intercept = unit, x = unit, z = unit, "x:z" = am_scaled(unit, "delta")),
                    prior_list = list(sigma = am_sd_prior(), delta = prior_spike_and_slab(unit)))
  declared <- function(original) as_mixed_posteriors(shifted, "mu_z", transform_scaled = original, n_prior_samples = 128, apply_modifiers = FALSE)
  expect_error(ensemble_estimates_table(declared(TRUE), "mu_z", apply_modifiers = TRUE),
               class = "BayesTools_apply_modifiers_gated")
  expect_equal(ensemble_estimates_table(declared(FALSE), "mu_z", apply_modifiers = TRUE)$Mean,
               mean(am_posterior(shifted)[, "mu_z"]))
})

test_that("a saved design that does not record a declared SD multiplier is refused under TRUE", {

  fit <- am_fits()$applied
  design <- attr(fit, "formula_design")
  for(i in seq_along(design$mu$random_effects)){
    design$mu$random_effects[[i]]$sd_multiply_by <- NULL
  }
  attr(fit, "formula_design") <- design
  expect_error(parameter_catalog(fit, apply_modifiers = TRUE), class = "BayesTools_apply_modifiers_refit")
  expect_error(JAGS_estimates_table(fit, apply_modifiers = TRUE), class = "BayesTools_apply_modifiers_refit")
  expect_s3_class(parameter_catalog(fit, apply_modifiers = FALSE), "BayesTools_parameter_catalog")
})

test_that("applied tables, mixed posteriors and plotting samples agree with the catalog", {

  fit <- am_fits()$applied
  owners <- c("mu_intercept", "mu_x", "mu_z", "mu_w", "mu_f")
  for(scale in c(FALSE, TRUE)){
    samples <- as_mixed_posteriors(fit, owners, transform_scaled = scale, apply_modifiers = TRUE, n_prior_samples = 128)
    tab <- JAGS_estimates_table(fit, transform_scaled = scale, apply_modifiers = TRUE, return_samples = TRUE)
    expect_true(posterior_metadata(tab, "apply_modifiers"))
    expect_match(attr(tab, "footnotes"), "sigma")
    for(name in setdiff(owners, "mu_f")){
      reference <- am_draws(fit, name, scale, TRUE)
      am_expect_close(tab[, sub("mu_", "(mu) ", name, fixed = TRUE)], reference)
      am_expect_close(as.numeric(samples[[name]]), reference)
      expect_true(posterior_metadata(samples[[name]], "apply_modifiers"))
    }
    for(name in c("(mu) sd(intercept)", "(mu) sd(x)", "(mu) cor(intercept,x)")){
      am_expect_close(tab[, name], am_draws(fit, name, scale, TRUE))
    }
    ensemble <- ensemble_estimates_table(samples, owners, apply_modifiers = TRUE)
    expect_equal(ensemble["(mu) x", "Mean"], mean(tab[, "(mu) x"]))
    expect_error(ensemble_estimates_table(samples, owners, apply_modifiers = FALSE), class = "BayesTools_apply_modifiers_supplied")
    selection <- am_resolve(fit, "mu_x", scale)
    plotted <- parameter_plot_samples(fit, selection, transform_scaled = scale, apply_modifiers = TRUE)
    am_expect_close(as.numeric(plotted$mu_x), as.numeric(samples$mu_x))
    expect_true(posterior_metadata(plotted$mu_x, "apply_modifiers"))
    expect_s3_class(plot_posterior(plotted, "mu_x", prior = TRUE, plot_type = "ggplot"), "ggplot")
  }
  declared <- as_mixed_posteriors(fit, c("mu_x", "mu_z"), n_prior_samples = 128, apply_modifiers = FALSE)
  converted <- ensemble_estimates_table(declared, c("mu_x", "mu_z"), apply_modifiers = TRUE)
  expect_equal(converted["(mu) x", "Mean"], mean(am_draws(fit, "mu_x", FALSE, TRUE)))
  expect_s3_class(runjags_estimates_table(fit, apply_modifiers = TRUE), "BayesTools_table")
  expect_s3_class(summary(fit, apply_modifiers = TRUE), "BayesTools_table")
  expect_error(JAGS_estimates_table(fit, apply_modifiers = NA))
})

test_that("model plots use declared factor units for each model and its mixture", {
  p <- am_scaled(prior_factor("mnormal", list(0, 1), contrast = "meandif"), 2)
  fit <- am_fit(~ x + f, list(intercept = prior("normal", list(0, 5)), x = prior("normal", list(0, 1)), f = p))
  reference <- JAGS_estimates_table(fit, transform_factors = TRUE, apply_modifiers = FALSE, remove_diagnostics = TRUE)
  for(transformed in c(FALSE, TRUE)){
    tab <- JAGS_estimates_table(fit, transform_factors = transformed, apply_modifiers = TRUE, remove_diagnostics = TRUE)
    entry <- list(fit = fit, fit_summary = tab, marglik = bridgesampling_object(0), prior_weights = 1)
    models <- models_inference(list(entry, entry))
    mixed <- mix_posteriors(models, "mu_f", list(c(FALSE, FALSE)), n_samples = 200, seed = 41)
    inference <- ensemble_inference(models, "mu_f", list(c(FALSE, FALSE)))
    plots <- plot_ensemble_models(models, mixed, inference, "mu_f", plot_type = "ggplot")
    draws <- transform_factor_samples(mixed)$mu_f
    expected <- reference$Mean[match(colnames(draws), attr(reference, "parameters"))]
    expect_length(plots, 3L)
    for(i in seq_along(plots)){
      expect_equal(ggplot2::layer_data(plots[[i]], 2)$x, rep(expected[[i]], 2))
      expect_equal(ggplot2::layer_data(plots[[i]], 3)$x[2], mean(draws[, i]))
    }
  }
})

test_that("applied laws give the product density and the original-scale Jacobian", {

  fit <- am_fits()$applied
  # A standard normal times a half-normal of scale 2 has the density of
  # the product of two independent centered normals, one with SD 2.
  for(scale in c(FALSE, TRUE)){
    selection <- am_resolve(fit, "mu_x", scale, TRUE)
    law <- parameter_prior_density(fit, selection, n_grid = 256)
    divisor <- if(scale) attr(fit, "formula_scale")$mu$mu_x$sd else 1
    expected <- divisor * besselK(0.2 * divisor / 2, 0) / (2 * pi)
    expect_equal(exp(prior_density_ordinate(law, 0.2)$log_density), expected, tolerance = 1e-6)
    expect_error(parameter_transform(fit, selection), class = "BayesTools_apply_modifiers_unsupported")
    sd_law <- parameter_prior_density(fit, am_resolve(fit, "(mu) sd(x)", scale, TRUE), n_grid = 256)
    expect_equal(exp(prior_density_ordinate(sd_law, 0.2)$log_density), 2 * expected, tolerance = 1e-6)
    var_law <- parameter_prior_density(fit, am_resolve(fit, "(mu) var(x)", scale, TRUE), n_grid = 256)
    expect_equal(exp(prior_density_ordinate(var_law, 0.2^2)$log_density), expected / 0.2, tolerance = 1e-6)
  }
  transform <- parameter_transform(fit, am_resolve(fit, "mu_z", TRUE, TRUE))
  expect_equal(parameter_transform_forward(3, transform), 6)
  # the gate states of a spike-and-slab coefficient times a positive multiplier
  # are those of the declared coefficient
  expect_identical(parameter_gate_states(fit, am_resolve(fit, "mu_w", apply_modifiers = TRUE)),
                   parameter_gate_states(fit, am_resolve(fit, "mu_w")))
})

test_that("applied hypotheses use invariant statements and rescale numeric thresholds", {

  fit <- am_fits()$applied
  bf <- function(h, applied = TRUE, densities = FALSE){
    hypothesis_BF(fit, h, apply_modifiers = applied, seed = 12, include_densities = densities)
  }
  for(h in c("x = 0", "x > 0", "f[b] = f[c]", "f[b] > f[c]", "x < 0 vs x = 0 vs x > 0")){
    expect_identical(attr(bf(h), "raw_BF"), attr(bf(h, FALSE), "raw_BF"))
  }
  for(h in c("x = 0", "f[b] = f[c]", "x < 0 vs x = 0 vs x > 0")){
    expect_error(bf(h, densities = TRUE), "declared ordinates", class = "BayesTools_apply_modifiers_unsupported")
  }
  expect_true(any(hypothesis_quantities(fit, apply_modifiers = TRUE)$direction_test))
  old <- bf("z = 0.3", FALSE, densities = TRUE)
  new <- bf("z = 0.6", densities = TRUE)
  expect_identical(attr(old, "raw_BF"), attr(new, "raw_BF"))
  expect_equal(new$prior_density, old$prior_density / 2)
  expect_equal(new$posterior_density, old$posterior_density / 2)
  expect_identical(attr(bf("z > 0.2 & z < 2"), "raw_BF"), attr(bf("z > 0.1 & z < 1", FALSE), "raw_BF"))
})

test_that("a stochastic multiplier requires explicit KDE only for applied points", {

  fit <- am_fits()$applied
  for(fun in list(hypothesis_BF, hypothesis_BF_model)){
    expect_error(fun(fit, "x = 0.2", apply_modifiers = TRUE), class = "BayesTools_hypothesis_explicit_KDE")
    expect_error(fun(fit, "x = 0.2", density_method = NULL, apply_modifiers = TRUE),
                 class = "BayesTools_hypothesis_explicit_KDE")
    expect_error(fun(fit, "x = 0.2", density_method = "normal", apply_modifiers = TRUE),
                 class = "BayesTools_hypothesis_explicit_KDE")
    point <- fun(fit, "x = 0.2", density_method = "KDE", apply_modifiers = TRUE,
                 include_densities = TRUE, include_method = TRUE)
    expect_match(point$method, "KDE")
    expect_equal(point$prior_density, besselK(0.1, 0) / (2 * pi), tolerance = 1e-6)
    # Neither a previous explicit request nor a mixed call opts in.
    expect_error(fun(fit, c("x = 0", "x = 0.2"), apply_modifiers = TRUE),
                 class = "BayesTools_hypothesis_explicit_KDE")
    expect_error(fun(fit, "x < 0.2 vs x = 0.2 vs x > 0.2", apply_modifiers = TRUE),
                 class = "BayesTools_hypothesis_explicit_KDE")
  }
  backend <- hypothesis_density_backend(name = "modifierOrdinate", type = "ordinate",
    attach = function(posterior, request, control, cache) stop("unexpected ordinate call"))
  .local_hypothesis_backend(backend)
  expect_error(hypothesis_BF(fit, "x = 0.2", density_method = backend$name, apply_modifiers = TRUE),
               class = "BayesTools_hypothesis_explicit_KDE")
  region <- function(h) hypothesis_BF(fit, h, apply_modifiers = TRUE, include_probabilities = TRUE)
  threshold <- region("x > 0.1")
  upper <- stats::integrate(function(s) 2 * stats::dnorm(s, sd = 2) * stats::pnorm(-0.1 / s),
                            0, Inf, rel.tol = 1e-9)$value
  expect_equal(threshold$prior_prob_alt, upper, tolerance = 1e-6)
  expect_equal(threshold$posterior_prob_alt, mean(am_draws(fit, "mu_x", FALSE, TRUE) > 0.1))
  # In the transitive comparison the point part is the declared nested
  # test and only the interval part uses the applied distribution.
  point <- attr(hypothesis_BF(fit, "x = 0 vs unconstrained", apply_modifiers = FALSE), "raw_BF")
  region_bf <- threshold$posterior_prob_alt / threshold$prior_prob_alt
  expect_equal(attr(region("x = 0 vs x > 0.1"), "raw_BF"), point / region_bf)
  expect_equal(attr(region("x > 0.1 vs x = 0"), "raw_BF"), region_bf / point)
  contrast <- region("f[b] > f[c] + 0.5")
  difference <- am_draws(fit, "mu_f[b]", FALSE, TRUE) - am_draws(fit, "mu_f[c]", FALSE, TRUE)
  expect_equal(contrast$posterior_prob_alt, mean(difference > 0.5))
  point <- attr(hypothesis_BF(fit, "f[b] = f[c] vs unconstrained", apply_modifiers = FALSE), "raw_BF")
  region_bf <- contrast$posterior_prob_alt / contrast$prior_prob_alt
  for(h in c("f[b] = f[c] vs f[b] - f[c] > 0.5", "f[b] - f[c] > 0.5 vs f[b] = f[c]")){
    result <- region(h)
    if(startsWith(h, "f[b] =")){
      expect_equal(attr(result, "raw_BF"), point / region_bf)
      expect_equal(result$prior_prob_null, contrast$prior_prob_alt)
    }else{
      expect_equal(attr(result, "raw_BF"), region_bf / point)
      expect_equal(result$posterior_prob_alt, contrast$posterior_prob_alt)
    }
  }
  expect_error(region("abs(x) > 0.1"), class = "BayesTools_formula_measure_unavailable")
})

test_that("a positive applied variance point uses the paired applied SD and its Jacobian", {

  fit <- am_fits()$applied
  for(original in c(FALSE, TRUE)){
    test <- function(h) hypothesis_BF(fit, h, transform_scaled = original, apply_modifiers = TRUE,
      density_method = "KDE", include_densities = TRUE, include_probabilities = TRUE)
    variance <- test("(mu) var(x) = 0.04")
    sd <- test("(mu) sd(x) = 0.2")
    extracted <- parameter_mixed_posterior(fit, am_resolve(fit, "(mu) var(x)", original, TRUE),
                                           transform_scaled = original)
    expect_error(hypothesis_BF(extracted, hypothesis = "theta = 0.04", density_method = "KDE"),
                 "paired standard deviation", class = "BayesTools_applied_point_requires_fit")
    expect_equal(attr(variance, "raw_BF"), attr(sd, "raw_BF"))
    expect_equal(variance$prior_density, sd$prior_density / 0.4)
    expect_equal(variance$posterior_density, sd$posterior_density / 0.4)
    mixed <- test("(mu) var(x) = 0.04 vs (mu) var(x) > 0.04")
    reference <- test("(mu) sd(x) = 0.2 vs (mu) sd(x) > 0.2")
    expect_equal(attr(mixed, "raw_BF"), attr(reference, "raw_BF"), tolerance = 1e-6)
    expect_equal(mixed$prior_prob_null, reference$prior_prob_null, tolerance = 1e-6)
    expect_equal(mixed$posterior_prob_null, reference$posterior_prob_null)
  }
})

test_that("extracted factor levels retain the common applied law and nested point", {

  fit <- am_fits()$applied
  samples <- as_mixed_posteriors(fit, "mu_f", apply_modifiers = TRUE, n_prior_samples = 128)
  levels <- marginal_posterior(samples, "mu_f", use_formula = FALSE, prior_samples = TRUE, n_samples = 128)
  expect_true(posterior_metadata(levels$b, "apply_modifiers"))
  expect_identical(attr(posterior_metadata(levels$b, "prior_context")$prior_list$mu_f, "multiply_by"), "sigma")
  expect_error(hypothesis_BF(levels, hypothesis = "mu_f[b] = 0.2"), class = "BayesTools_hypothesis_explicit_KDE")
  for(h in c("mu_f[b] = 0", "mu_f[b] = mu_f[c]")){
    expect_error(hypothesis_BF(levels, hypothesis = h, density_method = "KDE"),
                 class = "BayesTools_applied_point_requires_fit")
  }
  at <- function(x, h) hypothesis_BF(x, hypothesis = h, density_method = "KDE", include_densities = TRUE)
  point <- at(levels, "mu_f[b] = 0.2")
  expected <- hypothesis_BF(fit, "f[b] = 0.2", apply_modifiers = TRUE, density_method = "KDE",
                            include_densities = TRUE)
  expect_equal(point$prior_density, expected$prior_density)
  expect_equal(attr(point, "raw_BF"), attr(expected, "raw_BF"))
  contrast <- hypothesis_BF(levels, hypothesis = "mu_f[b] > mu_f[c] + 0.5")
  expect_equal(attr(contrast, "raw_BF"),
               attr(hypothesis_BF(fit, "f[b] > f[c] + 0.5", apply_modifiers = TRUE), "raw_BF"))
  shifted <- posterior_transform(levels, "lin", list(a = 1, b = 2))
  expect_error(at(shifted, "mu_f[b] = 1"), class = "BayesTools_applied_point_requires_fit")
  expect_error(at(shifted, "mu_f[b] = mu_f[c]"), class = "BayesTools_applied_point_requires_fit")
  expect_equal(attr(at(shifted, "mu_f[b] = 1.4"), "raw_BF"), attr(point, "raw_BF"))
})

test_that("a budget projection mixes its declared law over the residual scale and keeps gate masses", {

  # With a single predictor, total Beta(1/2, 3/2), the declared slope
  # has the law of t(3) / sqrt(3), divided by the design population SD.
  for(gated in c(FALSE, TRUE)){
    budget <- prior_R2(total = prior("beta", list(0.5, 1.5)),
                       inclusion = if(gated) prior("spike", list(0.5)))
    fit <- am_fit(~ x, list(intercept = prior("normal", list(0, 1)), R2 = budget),
                  prior_list = list(sigma = prior("uniform", list(0.5, 2))))
    for(original in c(FALSE, TRUE)){
      divisor <- sqrt(59 / 60) * if(original) stats::sd(am_data$data$x) else 1
      scale <- sqrt(3) * divisor
      at <- function(x) stats::integrate(function(s) stats::dt(x * scale / s, df = 3) * scale / s,
                                         0.5, 2)$value / 1.5
      above <- stats::integrate(function(s) stats::pt(-0.1 * scale / s, df = 3), 0.5, 2)$value / 1.5
      selection <- am_resolve(fit, "mu_x", original, TRUE)
      law <- parameter_prior_density(fit, selection, n_grid = 128)
      open <- if(gated) 0.5 else 1
      expect_equal(sum(law$points$p), 1 - open)
      for(x in c(0, 0.2)){
        ordinate <- prior_density_ordinate(law, x)
        expect_true(ordinate$exact)
        expect_equal(exp(ordinate$log_density), open * at(x), tolerance = 1e-7)
      }
      result <- function(h, conditional = TRUE, densities = FALSE){
        hypothesis_BF(fit, h, apply_modifiers = TRUE, transform_scaled = original, conditional = conditional,
                      density_method = "KDE", include_densities = densities, include_probabilities = TRUE)
      }
      expect_equal(result("x > 0.1")$prior_prob_alt, above, tolerance = 1e-7)
      expect_equal(result("x > 0.1", FALSE)$prior_prob_alt, open * above, tolerance = 1e-7)
      expect_equal(result("x = 0.2", densities = TRUE)$prior_density, at(0.2), tolerance = 1e-7)
      expect_identical(attr(result("x = 0"), "raw_BF"),
                       attr(hypothesis_BF(fit, "x = 0", transform_scaled = original, apply_modifiers = FALSE), "raw_BF"))
      region <- result("x > 0.1")
      transitive <- result("x = 0 vs x > 0.1")
      expect_equal(attr(transitive, "raw_BF"), region$prior_prob_alt /
                   (region$posterior_prob_alt * attr(result("x = 0"), "raw_BF")))
      mixed <- as_mixed_posteriors(fit, "mu_x", conditional = if(gated) "mu_x", transform_scaled = original,
                                    apply_modifiers = TRUE, n_prior_samples = 128)
      expected <- am_draws(fit, "mu_x", original, TRUE)
      if(gated) expected <- expected[parameter_gate_states(fit, selection)$event]
      am_expect_close(as.numeric(mixed$mu_x), expected)
      conditioned <- posterior_metadata(mixed$mu_x, "prior_density")
      expect_equal(exp(prior_density_ordinate(conditioned, 0.2)$log_density), at(0.2), tolerance = 1e-7)
      # Extracting a marginal does not turn the product density at zero
      # into the declared nested-model ordinate, or implicitly select KDE.
      posterior <- parameter_mixed_posterior(fit, selection, conditional = gated, transform_scaled = original)
      expect_error(hypothesis_BF(posterior, hypothesis = "mu_x = 0", density_method = "KDE"),
                   class = "BayesTools_applied_point_requires_fit")
      expect_error(hypothesis_BF(posterior, hypothesis = "mu_x = 0.2"),
                   class = "BayesTools_hypothesis_explicit_KDE")
      point <- hypothesis_BF(posterior, hypothesis = "mu_x = 0.2", density_method = "KDE")
      expect_equal(attr(point, "raw_BF"), attr(result("x = 0.2"), "raw_BF"))
      if(!original && !gated){
        for(shift in c(0, 1)){
          transformed <- posterior_transform(posterior, "lin", list(a = shift, b = 2))
          expect_error(hypothesis_BF(transformed, hypothesis = paste("mu_x =", shift), density_method = "KDE"),
                       class = "BayesTools_applied_point_requires_fit")
          h <- paste("mu_x =", shift + 0.4)
          expect_error(hypothesis_BF(transformed, hypothesis = h), class = "BayesTools_hypothesis_explicit_KDE")
          expect_equal(attr(hypothesis_BF(transformed, hypothesis = h, density_method = "KDE"), "raw_BF"),
                       attr(point, "raw_BF"))
        }
      }
      expect_equal(attr(hypothesis_BF(posterior, hypothesis = "mu_x > 0.1"), "raw_BF"),
                   attr(result("x > 0.1"), "raw_BF"))
    }
  }
})

test_that("a diffuse inverse-gamma multiplier has a finite plot range and an applied law", {

  sigma <- prior("invgamma", list(0.01, 0.01))
  attr(sigma, "init_range") <- c(0.9, 1.1)
  fit <- am_fit(~ x, list(intercept = prior("normal", list(0, 1)), R2 = prior_R2()),
                prior_list = list(sigma = sigma))
  values <- parameter_plot_samples(fit, am_resolve(fit, "mu_x", FALSE, TRUE), transform_scaled = FALSE)
  law <- posterior_metadata(values$mu_x, "prior_density")
  # Direct integration over log sigma for a uniform budget total.
  x <- 0.2
  divisor <- sqrt(59 / 60)
  height <- stats::integrate(function(t){
    z <- x * divisor * exp(-t)
    z / (1 + z^2)^2 * divisor * exp(-t) * stats::dgamma(0.01 * exp(-t), shape = 0.01) * 0.01 * exp(-t)
  }, -30, 60, rel.tol = 1e-9)$value
  expect_equal(exp(prior_density_ordinate(law, x)$log_density), height, tolerance = 1e-7)
  expect_s3_class(plot_posterior(values, "mu_x", prior = TRUE, plot_type = "ggplot", n_points = 64), "ggplot")
})

test_that("a shifted applied coefficient uses the joint gates of its fitted contributions", {

  unit <- prior("normal", list(0, 1))
  slab <- prior_spike_and_slab(unit)
  fit <- am_fit(~ x * z, list(intercept = unit, x = unit,
    z = am_scaled(slab, "sigma"), "x:z" = slab))
  raw <- am_posterior(fit)
  closed <- raw[, "mu_z_indicator"] == 0 & raw[, "mu_x__xXx__z_indicator"] == 0
  expect_true(any(closed) && any(!closed))
  selection <- am_resolve(fit, "mu_z", TRUE, TRUE)
  states <- parameter_gate_states(fit, selection)
  expect_true(states$known)
  expect_identical(states$continuous, !closed)
  expect_equal(states$prior_atoms, data.frame(x = 0, mass = 0.25))
  expect_identical(states$event, raw[, "mu_z_indicator"] == 1)
  samples <- as_mixed_posteriors(fit, "mu_z", transform_scaled = TRUE, apply_modifiers = TRUE,
                                  n_prior_samples = 128)
  for(x in list(samples$mu_z, parameter_mixed_posterior(fit, selection))){
    atoms <- .posterior_atoms_get(x)
    expect_equal(as.numeric(atoms$locations), 0)
    expect_equal(atoms$mass, mean(closed))
    expect_identical(atoms$continuous_rows, !closed)
  }
  included <- parameter_mixed_posterior(fit, selection, conditional = TRUE)
  expect_length(.posterior_atoms_get(included)$mass, 0)

  # In contrast, a continuous interaction makes the original main effect
  # continuous even on draws where the factor gate is closed.
  factor <- prior_factor("normal", list(0, 1), contrast = "treatment")
  fit <- am_fit(~ x * f, list(intercept = unit, x = unit,
    f = am_scaled(prior_spike_and_slab(factor), "sigma"), "x:f" = factor))
  expect_true(any(am_posterior(fit)[, "mu_f_indicator"] == 0))
  samples <- as_mixed_posteriors(fit, "mu_f", transform_scaled = TRUE, apply_modifiers = TRUE,
                                  n_prior_samples = 128)
  atoms <- .posterior_atoms_get(samples$mu_f)
  expect_true(atoms$joint_declared)
  expect_length(atoms$mass, 0)
  expect_identical(colnames(atoms$locations), c("mu_f[b]", "mu_f[c]"))
  for(name in colnames(samples$mu_f)){
    expect_length(atoms$marginals[[name]]$mass, 0)
    expect_true(all(parameter_gate_states(fit, am_resolve(fit, name, TRUE, TRUE))$continuous))
  }
})

test_that("a named data multiplier rescales nonzero atoms", {

  unit <- prior("normal", list(0, 1))
  mixture <- prior_mixture(list(prior("point", list(0.1)), unit))
  fit <- am_fit(~ x + z, list(intercept = unit, x = unit, z = am_scaled(mixture, "k")), data = list(k = 2))
  selection <- am_resolve(fit, "mu_z", TRUE, TRUE)
  states <- parameter_gate_states(fit, selection)
  expect_equal(states$prior_atoms, data.frame(x = 0.2, mass = 0.5))
  expect_true(any(!states$continuous))
  expect_true(all(states$atom[!states$continuous] == 0.2))
  samples <- as_mixed_posteriors(fit, "mu_z", transform_scaled = TRUE, apply_modifiers = TRUE,
                                  n_prior_samples = 128)
  for(x in list(samples$mu_z, parameter_mixed_posterior(fit, selection))){
    atoms <- .posterior_atoms_get(x)
    expect_equal(as.numeric(atoms$locations), 0.2)
    expect_equal(atoms$mass, mean(!states$continuous))
  }
})

test_that("applied original coefficients include shifts from terms with other multipliers", {

  unit <- prior("normal", list(0, 1))
  fit <- am_fit(~ x * z, list(intercept = unit, x = am_scaled(unit, "sigma"),
    z = am_scaled(unit, 2), "x:z" = am_scaled(unit, "sigma")))
  raw <- am_posterior(fit)
  scale <- attr(fit, "formula_scale")$mu$mu_x
  beta <- function(name) am_draws(fit, name, TRUE, TRUE)
  expected <- 2 * raw[, "mu_z"] - raw[, "sigma"] * raw[, "mu_x__xXx__z"] * scale$mean / scale$sd
  am_expect_close(beta("mu_z"), expected)
  for(h in c("z = 0.2", "intercept = 0.2")){
    expect_error(hypothesis_BF(fit, h, transform_scaled = TRUE, apply_modifiers = TRUE),
                 class = "BayesTools_hypothesis_explicit_KDE")
  }
  expect_s3_class(hypothesis_BF(fit, "z = 0.2", apply_modifiers = TRUE), "BayesTools_hypothesis_BF")
  shifted <- hypothesis_BF(fit, "z = 0.2", transform_scaled = TRUE, apply_modifiers = TRUE,
                           density_method = "KDE", include_densities = TRUE)
  expect_equal(shifted$posterior_density, mean(stats::dnorm(0.2, expected, stats::bw.nrd0(expected))))
  x <- am_data$data$x
  z <- am_data$data$z
  predictor <- outer(beta("mu_intercept"), rep(1, length(x))) + outer(beta("mu_x"), x) +
    outer(beta("mu_z"), z) + outer(beta("mu_x__xXx__z"), x * z)
  expect_equal(predictor, unname(t(JAGS_evaluate_formula(fit, parameter = "mu"))), tolerance = 1e-12)
  mixed <- as_mixed_posteriors(fit, "mu_z", transform_scaled = TRUE, apply_modifiers = TRUE, n_prior_samples = 128)
  am_expect_close(as.numeric(mixed$mu_z), expected)
  expect_identical(posterior_metadata(mixed$mu_z, "linear_weight_space"), "formula_contribution")
  expect_error(parameter_draws(fit, am_resolve(fit, "mu_z", TRUE, TRUE),
                               model_samples = raw[, "mu_z", drop = FALSE]),
               class = "BayesTools_apply_modifiers_missing")
})

test_that("raw random coordinates keep their fitted values alongside applied fixed effects", {

  fit <- am_fits()$applied
  raw <- am_posterior(fit)
  tab <- JAGS_estimates_table(fit, random_effects_summary = "raw", apply_modifiers = TRUE,
                              transform_scaled = TRUE, return_samples = TRUE)
  am_expect_close(tab[, "(mu) x"], am_draws(fit, "mu_x", TRUE, TRUE))
  am_expect_close(tab[, "(mu) g: sd(x)"], raw[, "mu__xREx__g_x"])
  am_expect_close(tab[, "(mu) g: sd(intercept)"], raw[, "mu__xREx__g_intercept"])
  expect_true(any(grepl("Raw random-effect coordinates retain their fitted units", attr(tab, "footnotes"))))
})

test_that("ordered totals and level contrasts use the same multiplier, shares retain their units", {

  unit <- prior("normal", list(0, 1))
  unchanged <- am_fit(~ x + f, list(intercept = unit, x = am_scaled(unit, "sigma"), f = prior_ordered(unit)))
  raw_table <- function(applied){
    samples <- as_mixed_posteriors(unchanged, "mu_f", transform_scaled = TRUE,
                                    apply_modifiers = applied, n_prior_samples = 128)
    ensemble_estimates_table(samples, "mu_f", apply_modifiers = applied)
  }
  expect_equal(raw_table(TRUE)$Mean, raw_table(FALSE)$Mean)
  expect_true("(mu) f{total}" %in% rownames(raw_table(TRUE)))
  unchanged <- am_fit(~ x * f, list(intercept = unit, x = am_scaled(unit, "sigma"),
                                     f = prior_ordered(unit), "x:f" = prior_ordered(unit)))
  expect_equal(raw_table(TRUE)$Mean, raw_table(FALSE)$Mean)
  expect_true("(mu) f{total}" %in% rownames(raw_table(TRUE)))
  fit <- am_fit(~ x + f, list(intercept = unit, x = unit, f = am_scaled(prior_ordered(unit), "sigma")))
  total <- am_draws(fit, "mu_f_ordered_total", FALSE, TRUE)
  for(scale in c(FALSE, TRUE)){
    levels <- JAGS_estimates_table(fit, transform_scaled = scale, transform_factors = TRUE,
                                   apply_modifiers = TRUE, return_samples = TRUE)
    am_expect_close(levels[, "(mu) f[b]"], am_draws(fit, "mu_f[b]", scale, TRUE))
    tab <- JAGS_estimates_table(fit, transform_scaled = scale, apply_modifiers = TRUE, return_samples = TRUE)
    am_expect_close(tab[, "(mu) f{total}"], total)
    mixed <- as_mixed_posteriors(fit, "mu_f", transform_scaled = scale,
                                  apply_modifiers = TRUE, n_prior_samples = 128)
    ensemble <- ensemble_estimates_table(mixed, "mu_f", apply_modifiers = TRUE)
    expect_equal(ensemble["(mu) f{total}", "Mean"], mean(total))
    expect_equal(ensemble["(mu) f[share: b]", "Mean"], mean(tab[, "(mu) f[share: b]"]))
  }
})

test_that("negative multipliers reverse directions and sampled multipliers spread nonzero atoms", {

  unit <- prior("normal", list(0, 1))
  fit <- am_fit(~ x + z, list(intercept = unit, x = unit, z = am_scaled(unit, -2)))
  negative <- hypothesis_BF(fit, "z > 0.1", seed = 12, apply_modifiers = TRUE)
  declared <- hypothesis_BF(fit, "z < -0.05", seed = 12, apply_modifiers = FALSE)
  expect_equal(attr(negative, "raw_BF"), attr(declared, "raw_BF"), tolerance = 1e-12)
  fit <- am_fit(~ x + z, list(intercept = unit, x = unit,
    z = am_scaled(prior_mixture(list(prior("point", list(1)), unit)), "sigma")))
  x <- parameter_mixed_posterior(fit, am_resolve(fit, "mu_z", TRUE, TRUE))
  expect_length(.posterior_atoms_get(x)$mass, 0)
  expect_true(all(is.na(parameter_gate_states(fit, am_resolve(fit, "mu_z", TRUE, TRUE))$atom)))
})

test_that("an improper positive scale leaves sign and nested point hypotheses unchanged", {

  unit <- prior("normal", list(0, 1))
  scale <- prior_jeffreys("scale")
  attr(scale, "init_range") <- c(0.8, 1.2)
  fit <- am_fit(~ x + z, list(intercept = unit, x = am_scaled(unit, "sigma"), z = unit),
                prior_list = list(sigma = scale))
  for(h in c("x = 0", "x > 0")){
    expect_identical(attr(hypothesis_BF(fit, h, seed = 12, apply_modifiers = TRUE), "raw_BF"),
                     attr(hypothesis_BF(fit, h, seed = 12, apply_modifiers = FALSE), "raw_BF"))
  }
  expect_error(hypothesis_BF(fit, "x > 0.1", apply_modifiers = TRUE), class = "BayesTools_hypothesis_improper_prior")
  expect_error(hypothesis_BF(fit, "x = 0.1", density_method = "KDE", apply_modifiers = TRUE),
               class = "BayesTools_hypothesis_improper_prior")
  mixed <- as_mixed_posteriors(fit, "mu_x", apply_modifiers = TRUE, n_prior_samples = 128)
  expect_null(posterior_metadata(mixed$mu_x, "prior_density"))
  expect_warning(plot_posterior(mixed, "mu_x", prior = TRUE, plot_type = "ggplot"), "improper")
})

test_that("a hypothesis provider without the capability is refused under TRUE", {

  fit <- am_fits()$plain
  provider <- hypothesis_provider(fit)
  expect_true(provider$apply_modifiers_capable)
  expect_true(provider$apply_modifiers_default)
  expect_false(.hypothesis_model_apply_modifiers(provider, TRUE)$apply_modifiers)
  provider$apply_modifiers_capable <- NULL
  expect_error(.hypothesis_model_apply_modifiers(provider, TRUE), class = "BayesTools_apply_modifiers_provider")
  expect_false(.hypothesis_model_apply_modifiers(provider, FALSE)$apply_modifiers)
  provider$apply_modifiers_capable <- "yes"
  expect_error(.hypothesis_model_validate_provider(provider), "apply_modifiers_capable")
})

# ---------------------------------------------------------------------------- #
# A fit without modifiers
# ---------------------------------------------------------------------------- #

test_that("a fit without modifiers gives the declared results under TRUE", {

  fit <- am_fits()$plain
  strip <- function(x){
    x$modifiers <- NULL
    x
  }
  for(scale in c(TRUE, FALSE)){
    declared <- parameter_catalog(fit, transform_scaled = scale, apply_modifiers = FALSE)
    applied <- parameter_catalog(fit, transform_scaled = scale, apply_modifiers = TRUE)
    expect_identical(strip(applied), strip(declared))
    for(name in c("mu_x", "(mu) sd(intercept)", "(mu) var(x)")){
      expect_identical(am_draws(fit, name, scale, TRUE), am_draws(fit, name, scale, FALSE))
    }
    expect_identical(JAGS_estimates_table(fit, transform_scaled = scale, apply_modifiers = TRUE),
                     JAGS_estimates_table(fit, transform_scaled = scale, apply_modifiers = FALSE))
    selection <- parameter_catalog_resolve(declared, "(mu) sd(x)")
    expect_identical(parameter_mixed_posterior(fit, selection, transform_scaled = scale, apply_modifiers = TRUE),
                     parameter_mixed_posterior(fit, selection, transform_scaled = scale, apply_modifiers = FALSE))
    expect_identical(parameter_plot_samples(fit, selection, transform_scaled = scale, apply_modifiers = TRUE),
                     parameter_plot_samples(fit, selection, transform_scaled = scale, apply_modifiers = FALSE))
  }
  samples <- as_mixed_posteriors(fit, parameters = c("mu_x", "mu_z"), apply_modifiers = TRUE)
  expect_identical(samples, as_mixed_posteriors(fit, parameters = c("mu_x", "mu_z"), apply_modifiers = FALSE))
  for(name in names(samples)){
    expect_false(posterior_metadata(samples[[name]], "apply_modifiers"))
  }
  expect_identical(ensemble_estimates_table(samples, parameters = c("mu_x", "mu_z"), apply_modifiers = TRUE),
                   ensemble_estimates_table(samples, parameters = c("mu_x", "mu_z"), apply_modifiers = FALSE))
  expect_identical(hypothesis_BF(fit, "(mu) x > 0", apply_modifiers = TRUE, seed = 1),
                   hypothesis_BF(fit, "(mu) x > 0", seed = 1, apply_modifiers = FALSE))
  expect_identical(hypothesis_quantities(fit, apply_modifiers = TRUE), hypothesis_quantities(fit, apply_modifiers = FALSE))
})

# ---------------------------------------------------------------------------- #
# Cache keys
# ---------------------------------------------------------------------------- #

test_that("the prior-density memo is keyed by the switch and computes only declared densities", {

  fit <- am_fits()$plain
  expect_error(.generate_transformed_prior_densities(
    attr(fit, "prior_list"), "mu_x", attr(fit, "formula_scale"), apply_modifiers = TRUE), "Internal error")
  expect_error(.generate_transformed_prior_densities(
    attr(fit, "prior_list"), "mu_x", attr(fit, "formula_scale")), "apply_modifiers")
  # a declared call keeps its entry under a key that holds the switch
  memo <- new.env(parent = emptyenv())
  memo$entries <- list()
  densities <- .generate_transformed_prior_densities(
    attr(fit, "prior_list"), "mu_x", attr(fit, "formula_scale"), memo = memo, apply_modifiers = FALSE)
  expect_true("mu_x" %in% names(densities))
  expect_length(memo$entries, 1L)
  key <- memo$entries[[1L]]$key
  expect_identical(key[[length(key)]], FALSE)
})

test_that("the plan cache keys the switch identically in two processes", {

  fit <- am_fits()$plain
  plan_keys <- function(provider){
    keys <- character()
    for(apply_modifiers in c(FALSE, TRUE)){
      provider$apply_modifiers <- apply_modifiers
      cache <- new.env(parent = emptyenv())
      .hypothesis_model_plans(provider, "(mu) x > 0", cache = cache)
      keys <- c(keys, gsub("\r", "|", grep("^plan\r", ls(cache, all.names = TRUE), value = TRUE), fixed = TRUE))
    }
    keys
  }
  parent_keys <- plan_keys(hypothesis_provider(fit))
  expect_length(parent_keys, 2L)
  expect_false(identical(parent_keys[[1L]], parent_keys[[2L]]))

  host_path <- normalizePath(getNamespaceInfo(asNamespace("BayesTools"), "path"), winslash = "/", mustWork = TRUE)
  if(file.exists(file.path(host_path, "Meta", "package.rds"))){
    load_line <- paste0("suppressMessages(library(BayesTools, lib.loc = ", deparse(dirname(host_path)), "))")
  }else{
    skip_if_not_installed("pkgload")
    load_line <- paste0("suppressMessages(pkgload::load_all(", deparse(host_path), ", quiet = TRUE))")
  }
  fit_file <- tempfile(fileext = ".rds")
  script_file <- tempfile(fileext = ".R")
  on.exit(unlink(c(fit_file, script_file)), add = TRUE)
  saveRDS(fit, fit_file)
  writeLines(c(
    paste0(".libPaths(", paste(deparse(.libPaths()), collapse = ""), ")"),
    load_line,
    paste0("fit <- readRDS(", deparse(normalizePath(fit_file, winslash = "/")), ")"),
    "provider <- hypothesis_provider(fit)",
    "for(apply_modifiers in c(FALSE, TRUE)){",
    "  provider$apply_modifiers <- apply_modifiers",
    "  cache <- new.env(parent = emptyenv())",
    "  BayesTools:::.hypothesis_model_plans(provider, '(mu) x > 0', cache = cache)",
    "  writeLines(paste0('KEY:', gsub('\\r', '|', grep('^plan\\r', ls(cache, all.names = TRUE), value = TRUE), fixed = TRUE)))",
    "}"
  ), script_file)
  rscript <- file.path(R.home("bin"), if(.Platform$OS.type == "windows") "Rscript.exe" else "Rscript")
  output <- suppressWarnings(system2(rscript, c("--vanilla", shQuote(script_file)), stdout = TRUE, stderr = TRUE))
  expect_null(attr(output, "status"), info = paste(utils::tail(output, 5L), collapse = " "))
  child_keys <- sub("^KEY:", "", grep("^KEY:", output, value = TRUE))
  expect_identical(child_keys, parent_keys)
})

test_that("apply_modifiers follows the arguments of the 0.5.0 release", {

  # The new argument follows the positional arguments of BayesTools 0.5.0.
  released <- list(
    parameter_mixed_posterior = c("fit", "selection", "conditional", "transform_scaled"),
    parameter_plot_samples = c("fit", "selection", "conditional", "transform_scaled"),
    runjags_estimates_table = c(
      "fit", "transformations", "title", "footnotes", "warnings", "conditional",
      "probs", "remove_spike_0", "transform_factors", "formula_prefix",
      "remove_inclusion", "remove_parameters", "remove_formulas",
      "keep_parameters", "keep_formulas", "return_samples", "transform_scaled",
      "remove_diagnostics", "diagnostic_columns", "random_effects_summary",
      "simplify_names", "random_effects_metadata", "remove_random_effects",
      "keep_random_effects", "remove_random_structures", "keep_random_structures"
    ),
    as_mixed_posteriors = c(
      "model", "parameters", "conditional", "conditional_rule", "force_plots",
      "transform_scaled", "n_prior_samples"
    ),
    ensemble_estimates_table = c(
      "samples", "parameters", "probs", "title", "footnotes", "warnings",
      "transform_factors", "formula_prefix", "transform_scaled", "formula_scale"
    ),
    hypothesis_BF.BayesTools_fit = c(
      "posterior", "hypothesis", "namespace", "component", "transform_scaled",
      "conditional", "logBF", "BF01", "seed", "density_method", "density_control",
      "n_samples", "include_densities", "include_probabilities", "include_method"
    ),
    hypothesis_BF_model = c(
      "object", "hypothesis", "namespace", "component", "transform_scaled",
      "conditional", "logBF", "BF01", "seed", "density_method", "density_control",
      "n_samples", "include_densities", "include_probabilities", "include_method",
      "parameter", "conditional_omitted"
    ),
    parameter_catalog.BayesTools_fit = c("object", "transform_scaled"),
    hypothesis_quantities.default = c("object", "transform_scaled")
  )
  released$JAGS_estimates_table <- released$runjags_estimates_table

  for(name in names(released)){
    formal_names <- names(formals(get(name, envir = asNamespace("BayesTools"))))
    expect_identical(formal_names[seq_along(released[[name]])], released[[name]], info = name)
    expect_identical(formal_names[length(released[[name]]) + 1L], "apply_modifiers", info = name)
    default <- formals(get(name, envir = asNamespace("BayesTools")))$apply_modifiers
    expect_identical(default, if(name != "hypothesis_quantities.default") TRUE, info = name)
  }
})

test_that("the state-dependent original-coefficient refusal stays under FALSE", {

  # z times sigma and x:z times 2 with x scaled: the declared original z
  # coefficient beta_z - 2 * beta_xz * mean_x / (sd_x * sigma) has a
  # state-dependent map, so its prior law is refused (as at the start commit);
  # the random-SD multiplier refusal is checked with the effective covariance
  fit <- am_fit(~ x * z, list(
    intercept = prior("normal", list(0, 5)), x = prior("normal", list(0, 1)),
    z = am_scaled(prior("normal", list(0, 1)), "sigma"),
    "x:z" = am_scaled(prior("normal", list(0, 1)), 2)))
  default <- tryCatch(hypothesis_BF_model(fit, "(mu) z = 0", transform_scaled = TRUE, seed = 1),
                      error = identity)
  declared <- tryCatch(hypothesis_BF_model(fit, "(mu) z = 0", transform_scaled = TRUE, seed = 1,
                                           apply_modifiers = FALSE), error = identity)
  expect_s3_class(declared, "BayesTools_formula_measure_unavailable")
  expect_match(conditionMessage(declared), "state_dependent_map", fixed = TRUE)
  expect_s3_class(default, "BayesTools_hypothesis_explicit_KDE")
  # The applied target is sigma * beta_z - c * beta_xz. No common
  # multiplier cancels, even at zero. Its conditional variance given
  # sigma is sigma^2 + c^2.
  expect_error(hypothesis_BF_model(fit, "(mu) z = 0", transform_scaled = TRUE, seed = 1, apply_modifiers = TRUE),
               class = "BayesTools_hypothesis_explicit_KDE")
  result <- hypothesis_BF_model(fit, "(mu) z = 0", transform_scaled = TRUE, seed = 1, apply_modifiers = TRUE,
                                density_method = "KDE", include_densities = TRUE)
  offset <- 2 * mean(am_data$data$x) / stats::sd(am_data$data$x)
  height <- stats::integrate(function(s) 2 * stats::dnorm(s, sd = 2) *
    stats::dnorm(0, sd = sqrt(s^2 + offset^2)), 0, Inf, rel.tol = 1e-9)$value
  expect_equal(result$prior_density, height, tolerance = 1e-6)
  # the fitted-scale hypothesis is unaffected
  expect_s3_class(hypothesis_BF_model(fit, "(mu) z = 0", seed = 1), "BayesTools_hypothesis_BF")
})
