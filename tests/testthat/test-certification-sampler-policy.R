skip_if_not_test_profile("certification")

# The sampler policy of JAGS_fit() in seeded live fits. The references are the
# fits without a policy: a policy that chooses nothing must leave the draws,
# final states and samplers of a fit exactly as they are, "jags" must give
# the fit without sampler declarations, and the mean-centering rule (through
# a mocked rule set of "default") the fit of an explicit top-level
# prior_random(parameterization = "mean_centered"). The record must survive
# saving, JAGS_extend() and the bridge-sampling rebuild under a rule set that
# has changed since the fit.

.policy_prior    <- prior("normal", list(0, 1))
.policy_sd_prior <- prior("normal", list(0, 1), list(0, Inf))
.policy_settings <- list(chains = 2, adapt = 100, burnin = 200, sample = 300, seed = 1, silent = TRUE)

.policy_data <- local({
  set.seed(11)
  data <- expand.grid(g = factor(1:6), h = factor(1:4))
  data$x <- stats::rnorm(nrow(data))
  data$y <- 0.3 + 0.5 * data$x + stats::rnorm(6L, 0, 0.5)[as.integer(data$g)] +
    stats::rnorm(4L, 0, 0.4)[as.integer(data$h)] + stats::rnorm(nrow(data), 0, 0.5)
  data
})
.policy_jags_data <- list(y = .policy_data$y, N = nrow(.policy_data))
.policy_likelihood <- "model{\n  for(i in 1:N){\n    y[i] ~ dnorm(mu[i], pow(sigma, -2))\n  }\n}\n"
.policy_formula_inputs <- function(formula, random){
  list(
    formula_list = list(mu = formula), formula_data_list = list(mu = .policy_data),
    formula_prior_list = list(mu = list(intercept = .policy_prior, x = .policy_prior)),
    formula_random_prior_list = list(mu = random)
  )
}
.policy_random_fit <- function(formula, random, ...){
  do.call(JAGS_fit, c(
    list(model_syntax = .policy_likelihood, data = .policy_jags_data,
         prior_list = list(sigma = prior("lognormal", list(0, 1)))),
    .policy_formula_inputs(formula, random), .policy_settings, list(...)
  ))
}

.policy_bias_model <- list(
  model_syntax = "model{\n  for(i in 1:N){\n    y[i] ~ dnorm(mu + PET * se[i], pow(sigma, -2))\n  }\n}\n",
  data = local({
    set.seed(3)
    list(y = stats::rnorm(15, 0.2, 1), se = stats::runif(15, 0.1, 0.5), N = 15)
  }),
  prior_list = list(
    mu    = .policy_prior,
    sigma = prior("lognormal", list(0, 1)),
    bias  = prior_mixture(list(prior_none(), prior_PET("normal", list(0, 1), list(0, Inf))),
                          is_null = c(TRUE, FALSE))
  )
)
.policy_bias_fit <- function(...){
  arguments <- c(.policy_bias_model, .policy_settings)
  supplied <- list(...)
  arguments[names(supplied)] <- supplied
  do.call(JAGS_fit, arguments)
}

# A fit without its policy record and without the session identifier of its
# parameter map (process ID and time), the only stamp of a fit.
.policy_comparable <- function(fit){
  attr(fit, "sampler_policy") <- NULL
  map <- attr(fit, "parameter_map", exact = TRUE)
  attr(map, "runtime_cache_id") <- NULL
  attr(fit, "parameter_map") <- map
  fit
}

.policy_mock_rules <- function(rules, env = parent.frame()){
  testthat::local_mocked_bindings(
    .bt_sampler_policy_rules = function(policy) if(identical(policy, "default")) rules else character(),
    .package = "BayesTools", .env = env
  )
}

test_that("'default' with the shipped rule set leaves seeded fits as they are without a policy", {

  skip_if_not_installed("rjags")
  fits <- list(
    plain   = function(...) .policy_bias_fit(
      model_syntax = "model{\n  for(i in 1:N){\n    y[i] ~ dnorm(mu, pow(sigma, -2))\n  }\n}\n",
      data = .policy_bias_model$data[c("y", "N")],
      prior_list = .policy_bias_model$prior_list[c("mu", "sigma")], ...),
    gates   = function(...) .policy_bias_fit(sampler_gates = TRUE, ...),
    blocks  = function(...) .policy_bias_fit(sampler_blocks = list(c("mu", "sigma")), ...),
    random  = function(...) .policy_random_fit(~ x + (1 | g) + (1 | h), prior_random(sd = .policy_sd_prior), ...)
  )
  for(name in names(fits)){
    none    <- fits[[name]]()
    default <- fits[[name]](sampler_policy = "default")
    expect_false(inherits(none, "error"))
    expect_null(attr(none, "sampler_policy", exact = TRUE))
    expect_identical(.policy_comparable(default), .policy_comparable(none))
    expect_identical(attr(default, "sampler_policy", exact = TRUE), list(
      name = "default", rules = character(), choices = BayesTools:::.bt_sampler_policy_choices_table(),
      ignored = character()
    ))
  }
})

test_that("'jags' gives the fit without sampler declarations and stock samplers", {

  skip_if_not_installed("rjags")
  declared <- list(
    sampler_gates = TRUE, sampler_blocks = list(c("mu", "sigma")),
    sampler_joint = function(prior_list, formula_design, data) stop("the joint callback was called"),
    sampler_probabilities = "bias_indicator", sampler_nested_weights = TRUE
  )
  stock <- .policy_bias_fit()
  jags  <- do.call(.policy_bias_fit, c(declared, list(sampler_policy = "jags")))
  expect_identical(.policy_comparable(jags), .policy_comparable(stock))
  expect_false(any(startsWith(jags$samplers$Sampler, "BayesTools::")))
  expect_null(jags$sampler_probabilities)
  expect_null(attr(jags, "sampler_declarations", exact = TRUE))
  expect_identical(attr(jags, "sampler_policy", exact = TRUE)$ignored, names(declared))
  # the same declarations without the policy do claim nodes with the module's samplers
  declared_fit <- do.call(.policy_bias_fit, declared[c("sampler_gates", "sampler_blocks")])
  expect_true(all(c("BayesTools::GatedSlice", "BayesTools::FactorSlice") %in% declared_fit$samplers$Sampler))

  # block markers written into the model syntax: the module's block sampler
  # without a policy, refused under "jags"
  plain <- list(
    model_syntax = paste0("model{\n  for(i in 1:N){\n    y[i] ~ dnorm(mu, pow(sigma, -2))\n  }\n",
                          "  manual_mu ~ dbt_block(mu, 1)\n  manual_sigma ~ dbt_block(sigma, 1)\n}\n"),
    data = c(.policy_bias_model$data[c("y", "N")], list(manual_mu = 0, manual_sigma = 0)),
    prior_list = .policy_bias_model$prior_list[c("mu", "sigma")],
    jags_modules = "BayesTools"
  )
  manual <- do.call(.policy_bias_fit, plain)
  expect_true("BayesTools::FactorSlice" %in% manual$samplers$Sampler)
  expect_error(do.call(.policy_bias_fit, c(plain, list(sampler_policy = "jags"))), "'dbt_block'",
               class = "BayesTools_sampler_policy_error")
  # a scientific distribution of the module fits with the stock samplers
  scientific <- do.call(.policy_bias_fit, list(
    model_syntax = "model{\n  for(i in 1:N){\n    y[i] ~ dnorm(mu, pow(sigma, -2))\n  }\n}\n",
    data = .policy_bias_model$data[c("y", "N")],
    prior_list = list(mu = .policy_prior, sigma = prior("invgamma", list(3, 2))),
    sampler_policy = "jags"
  ))
  expect_false(inherits(scientific, "error"))
  expect_match(scientific$model, "dbt_invgamma", fixed = TRUE)
  expect_false(any(startsWith(scientific$samplers$Sampler, "BayesTools::")))
})

test_that("the mean-centering rule fits as an explicit top-level request and its record survives rebuilds", {

  skip_if_not_installed("rjags")
  formula <- ~ x + (1 | g) + (1 | h)
  .policy_mock_rules("mean_centered")
  policy    <- .policy_random_fit(formula, prior_random(sd = .policy_sd_prior), sampler_policy = "default")
  reference <- .policy_random_fit(formula, prior_random(sd = .policy_sd_prior, parameterization = "mean_centered"))
  expect_identical(.policy_comparable(policy), .policy_comparable(reference))
  record <- attr(policy, "sampler_policy", exact = TRUE)
  expect_identical(record$rules, "mean_centered")
  expect_identical(record$choices$target, c("g", "h"))
  expect_identical(record$choices$value, c("mean_centered", "noncentered"))

  # the rule set has changed since the fit: the record decides
  .policy_mock_rules(character())
  file <- tempfile(fileext = ".rds")
  on.exit(unlink(file), add = TRUE)
  saveRDS(policy, file)
  restored <- readRDS(file)
  expect_identical(attr(restored, "sampler_policy", exact = TRUE), record)

  extended <- JAGS_extend(restored, autofit_control = list(
    max_Rhat = NULL, min_ESS = NULL, max_error = NULL, max_SD_error = NULL,
    max_time = list(time = 60, unit = "secs"), sample_extend = 100, restarts = 1, max_extend = 1
  ), silent = TRUE)
  expect_gt(JAGS_draw_geometry(extended)$total_draws, JAGS_draw_geometry(restored)$total_draws)
  expect_identical(attr(extended, "sampler_policy", exact = TRUE), record)
  expect_identical(extended$model, restored$model)
  expect_identical(JAGS_formula_design(extended), JAGS_formula_design(restored))

  # the bridge rebuilds the formula from inputs that declare no
  # parameterization, as the fit compiled them (with the recorded rule)
  log_posterior <- function(parameters, data){
    sum(stats::dnorm(data$y, parameters$mu, parameters$sigma, log = TRUE))
  }
  bridge <- function(fit, random){
    do.call(JAGS_bridgesampling, c(
      list(fit = fit, log_posterior = log_posterior, data = .policy_jags_data,
           prior_list = list(sigma = prior("lognormal", list(0, 1))), seed = 1),
      .policy_formula_inputs(formula, random)
    ))
  }
  rebuilt   <- bridge(restored, prior_random(sd = .policy_sd_prior))
  reference_bridge <- bridge(reference, prior_random(sd = .policy_sd_prior, parameterization = "mean_centered"))
  expect_true(is.finite(rebuilt$logml))
  expect_identical(rebuilt$logml, reference_bridge$logml)
  # without the record the same inputs mean "noncentered" and do not match the fit
  unrecorded <- restored
  attr(unrecorded, "sampler_policy") <- NULL
  expect_error(bridge(unrecorded, prior_random(sd = .policy_sd_prior)), "do not fully match", fixed = TRUE)
})
