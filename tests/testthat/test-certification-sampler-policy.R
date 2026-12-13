skip_if_not_test_profile("certification")

# The sampler policy of JAGS_fit() in seeded live fits. The references are the
# fits without a policy: a policy that chooses nothing must leave the draws,
# final states and samplers of a fit exactly as they are, "jags" must give
# the fit without sampler declarations, and the mean-centering rule (through
# a mocked rule set of "default") the fit of an explicit top-level
# prior_random(parameterization = "mean_centered"). The record must survive
# saving, JAGS_extend(), parallel and automatic fitting, and the rebuilds of
# JAGS_bridgesampling() and JAGS_formula_draws() must reproduce the fitted
# design from the design alone, under a rule set that has changed since the
# fit.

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
  # Independent fits have distinct owners even when their executions match.
  list(source = bt_source_id(fit), execution = .bt_open_execution(fit))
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
  expect_null(bt_execution(jags)$sampler_probabilities)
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
  expect_match(bt_execution(scientific)$model, "dbt_invgamma", fixed = TRUE)
  expect_false(any(startsWith(scientific$samplers$Sampler, "BayesTools::")))
})

# The rebuilds of a fit: JAGS_bridgesampling() with formula inputs and
# JAGS_formula_draws() on the fit's draws carrying its design, both with the
# random-effect prior 'random'; and the parameterization records of the
# blocks of a fitted or rebuilt design.
.policy_log_posterior <- function(parameters, data){
  sum(stats::dnorm(data$y, parameters$mu, parameters$sigma, log = TRUE))
}
.policy_bridge <- function(fit, formula, random){
  do.call(JAGS_bridgesampling, c(
    list(fit = fit, log_posterior = .policy_log_posterior, data = .policy_jags_data,
         prior_list = list(sigma = prior("lognormal", list(0, 1))), seed = 1),
    .policy_formula_inputs(formula, random)
  ))$logml
}
.policy_draws <- function(fit, formula, random){
  draws <- as.matrix(coda::as.mcmc.list(fit))
  attr(draws, "formula_design") <- attr(fit, "formula_design", exact = TRUE)
  JAGS_formula_draws(draws, formula, "mu", .policy_data, list(intercept = .policy_prior, x = .policy_prior),
                     prior_random = random)
}
.policy_blocks <- function(object){
  lapply(attr(object, "formula_design", exact = TRUE)$mu$random_effects, `[`, c(
    "block_name", "parameterization_requested", "parameterization_resolved",
    "parameterization_origin", "parameterization_reason"))
}

# The rows of the record of a fit under the mean-centering rule: one per
# sampled block of the formulas 'parameters' (whose prior_random() declared no
# parameterization), with its fitted resolution and reason.
.policy_rule_rows <- function(fit, parameters){
  rows <- lapply(parameters, function(parameter){
    blocks <- attr(fit, "formula_design", exact = TRUE)[[parameter]]$random_effects
    field <- function(name) vapply(blocks, `[[`, character(1), name)
    data.frame(rule = "mean_centered", parameter = parameter, target = field("block_name"),
               value = field("parameterization_resolved"), replaced = "noncentered",
               reason = field("parameterization_reason"), stringsAsFactors = FALSE)
  })
  as.list(do.call(rbind, rows))
}

# Two formulas, 'mu' and 'eta', with their own random-effect priors.
.policy_two_formula_fit <- function(random_mu, random_eta, ...){
  inputs <- .policy_formula_inputs(~ x + (1 | g) + (1 | h), random_mu)
  inputs$formula_list$eta <- ~ x + (1 | g)
  inputs$formula_data_list$eta <- .policy_data
  inputs$formula_prior_list$eta <- inputs$formula_prior_list$mu
  inputs$formula_random_prior_list$eta <- random_eta
  do.call(JAGS_fit, c(
    list(model_syntax = "model{\n  for(i in 1:N){\n    y[i] ~ dnorm(mu[i] + eta[i] * z[i], pow(sigma, -2))\n  }\n}\n",
         data = c(.policy_jags_data, list(z = rep_len(c(-0.5, 0.5), nrow(.policy_data)))),
         prior_list = list(sigma = prior("lognormal", list(0, 1)))),
    inputs, .policy_settings, list(...)
  ))
}

test_that("the mean-centering rule fits as an explicit top-level request, also with slopes and two formulas", {

  skip_if_not_installed("rjags")
  .policy_mock_rules("mean_centered")
  undeclared  <- prior_random(sd = .policy_sd_prior)
  explicit    <- prior_random(sd = .policy_sd_prior, parameterization = "mean_centered")
  noncentered <- prior_random(sd = .policy_sd_prior, parameterization = "noncentered")
  for(formula in list(~ x + (1 | g) + (1 | h), ~ x + (1 + x || g) + (0 + x | h))){
    policy    <- .policy_random_fit(formula, undeclared, sampler_policy = "default")
    reference <- .policy_random_fit(formula, explicit)
    expect_identical(.policy_comparable(policy), .policy_comparable(reference))
    expect_identical(as.list(attr(policy, "sampler_policy")$choices), .policy_rule_rows(policy, "mu"))
  }
  # the crossed model: g takes the intercept, h has nothing left to absorb
  expect_identical(attr(.policy_random_fit(~ x + (1 | g) + (1 | h), undeclared, sampler_policy = "default"),
                        "sampler_policy")$choices$value, c("mean_centered", "noncentered"))

  # one formula's prior_random() declares no parameterization, the other's does
  policy    <- .policy_two_formula_fit(undeclared, noncentered, sampler_policy = "default")
  reference <- .policy_two_formula_fit(explicit, noncentered)
  expect_identical(.policy_comparable(policy), .policy_comparable(reference))
  expect_identical(as.list(attr(policy, "sampler_policy")$choices), .policy_rule_rows(policy, "mu"))
  policy    <- .policy_two_formula_fit(noncentered, undeclared, sampler_policy = "default")
  reference <- .policy_two_formula_fit(noncentered, explicit)
  expect_identical(.policy_comparable(policy), .policy_comparable(reference))
  expect_identical(as.list(attr(policy, "sampler_policy")$choices), .policy_rule_rows(policy, "eta"))
})

test_that("rebuilds read the fitted design, not the rules, and the record survives saving and extension", {

  skip_if_not_installed("rjags")
  formula    <- ~ x + (1 | g) + (1 | h)
  undeclared <- prior_random(sd = .policy_sd_prior)
  explicit   <- prior_random(sd = .policy_sd_prior, parameterization = "mean_centered")
  .policy_mock_rules("mean_centered")
  policy    <- .policy_random_fit(formula, undeclared, sampler_policy = "default")
  reference <- .policy_random_fit(formula, explicit)
  record <- attr(policy, "sampler_policy", exact = TRUE)
  expect_identical(record$choices$target, c("g", "h"))
  expect_identical(record$choices$value, c("mean_centered", "noncentered"))

  file <- tempfile(fileext = ".rds")
  on.exit(unlink(file), add = TRUE)
  saveRDS(policy, file)
  restored <- readRDS(file)
  expect_identical(attr(restored, "sampler_policy", exact = TRUE), record)
  extend_control <- list(
    max_Rhat = NULL, min_ESS = NULL, max_error = NULL, max_SD_error = NULL,
    max_time = list(time = 60, unit = "secs"), sample_extend = 100, restarts = 1, max_extend = 1
  )
  extended <- JAGS_extend(restored, autofit_control = extend_control, silent = TRUE)
  expect_gt(JAGS_draw_geometry(extended)$total_draws, JAGS_draw_geometry(restored)$total_draws)
  expect_identical(attr(extended, "sampler_policy", exact = TRUE), record)
  expect_identical(bt_execution(extended)$model, bt_execution(restored)$model)
  expect_identical(JAGS_formula_design(extended), JAGS_formula_design(restored))

  # the bridge and the draws rebuild an undeclared prior as the fit compiled
  # it (g mean-centered, h noncentered), also after the rule set has changed
  # since the fit: its rule now returns "noncentered", the rule set is empty,
  # or the rule is gone
  logml  <- .policy_bridge(reference, formula, explicit)
  blocks <- .policy_blocks(restored)
  expect_identical(vapply(blocks, `[[`, character(1), "parameterization_resolved"), c("mean_centered", "noncentered"))
  expect_identical(.policy_draws(restored, formula, undeclared), .policy_draws(restored, formula, explicit))
  rebuild <- function(){
    list(logml = .policy_bridge(restored, formula, undeclared),
         blocks = .policy_blocks(.policy_draws(restored, formula, undeclared)))
  }
  changed <- list(
    testthat::with_mocked_bindings(rebuild(), .package = "BayesTools",
      .bt_sampler_policy_rule_mean_centered = function() list(parameterization = "noncentered")),
    testthat::with_mocked_bindings(rebuild(), .package = "BayesTools",
      .bt_sampler_policy_rules = function(policy) character()),
    testthat::with_mocked_bindings(rebuild(), .package = "BayesTools",
      .bt_sampler_policy_rule = function(rule) stop("this version does not know the rule '", rule, "'"))
  )
  for(rebuilt in changed){
    expect_true(is.finite(rebuilt$logml))
    expect_identical(rebuilt$logml, logml)
    expect_identical(rebuilt$blocks, blocks)
  }
  # the design carries the choices: a fit without its record, and the fit of
  # the explicit request, rebuild from undeclared inputs as from explicit ones
  unrecorded <- restored
  attr(unrecorded, "sampler_policy") <- NULL
  expect_identical(.policy_bridge(unrecorded, formula, undeclared), logml)
  expect_identical(.policy_bridge(reference, formula, undeclared), logml)

  # corrupted records ask for a refit
  corrupt <- function(change){
    fit <- restored
    attr(fit, "sampler_policy") <- change(record)
    fit
  }
  corrupted <- list(
    unknown_rule = corrupt(function(record){ record$choices$rule <- c("future_rule", "future_rule"); record }),
    wrong_value  = corrupt(function(record){ record$choices$value <- c("centered", "centered"); record }),
    list_reason  = corrupt(function(record){ record$choices$reason <- list(7, 42); record }),
    atomic       = corrupt(function(record) "malformed")
  )
  for(fit in corrupted){
    expect_error(.policy_bridge(fit, formula, undeclared), class = "BayesTools_refit_required")
    expect_error(JAGS_extend(fit, autofit_control = extend_control, silent = TRUE), class = "BayesTools_refit_required")
  }
})

test_that("saved inputs rebuild across the undeclared default of prior_random()", {

  skip_if_not_installed("rjags")
  # a fit made with the undeclared prior rebuilt with an explicit top-level
  # "noncentered", and a fit made with the explicit value rebuilt with the
  # undeclared prior
  formula     <- ~ x + (1 | g) + (1 | h)
  undeclared  <- prior_random(sd = .policy_sd_prior)
  noncentered <- prior_random(sd = .policy_sd_prior, parameterization = "noncentered")
  fit_undeclared  <- .policy_random_fit(formula, undeclared)
  fit_noncentered <- .policy_random_fit(formula, noncentered)
  expect_identical(.policy_comparable(fit_undeclared), .policy_comparable(fit_noncentered))
  logml <- .policy_bridge(fit_undeclared, formula, undeclared)
  expect_true(is.finite(logml))
  expect_identical(.policy_bridge(fit_undeclared, formula, noncentered), logml)
  expect_identical(.policy_bridge(fit_noncentered, formula, undeclared), logml)
  draws <- .policy_draws(fit_undeclared, formula, undeclared)
  expect_identical(.policy_draws(fit_undeclared, formula, noncentered), draws)
  expect_identical(.policy_draws(fit_noncentered, formula, undeclared), draws)
})

test_that("the record is kept through a parallel fit and an automatic extension", {

  skip_if_not_installed("rjags")
  formula    <- ~ x + (1 | g) + (1 | h)
  undeclared <- prior_random(sd = .policy_sd_prior)
  explicit   <- prior_random(sd = .policy_sd_prior, parameterization = "mean_centered")

  # The parallel workers compare the code of the namespace with this
  # process's, which a mocked binding changes: the mocked rule set puts the
  # shipped one back when it is read (once, before the workers start).
  shipped  <- BayesTools:::.bt_sampler_policy_rules
  readings <- 0L
  testthat::local_mocked_bindings(
    .bt_sampler_policy_rules = function(policy){
      readings <<- readings + 1L
      utils::assignInNamespace(".bt_sampler_policy_rules", shipped, "BayesTools")
      if(identical(policy, "default")) "mean_centered" else character()
    },
    .package = "BayesTools"
  )
  # the processes that ran chains report their role
  role <- function(context) context$role
  environment(role) <- baseenv()
  parallel <- .policy_random_fit(formula, undeclared, sampler_policy = "default", parallel = TRUE, cores = 2,
                                 runtime_report = role)
  expect_identical(readings, 1L)
  expect_false(inherits(parallel, "error"))
  expect_identical(attr(parallel, "runtime_report_values", exact = TRUE), list(list("worker", "worker")))
  .policy_mock_rules("mean_centered")
  serial <- .policy_random_fit(formula, undeclared, sampler_policy = "default")
  expect_identical(attr(parallel, "sampler_policy", exact = TRUE), attr(serial, "sampler_policy", exact = TRUE))
  expect_identical(JAGS_formula_design(parallel), JAGS_formula_design(serial))

  # automatic fitting extends the fit once (an unreachable ESS target); the
  # rule set changes after its first reading
  readings <- 0L
  testthat::local_mocked_bindings(
    .bt_sampler_policy_rules = function(policy){
      readings <<- readings + 1L
      if(readings == 1L) "mean_centered" else character()
    },
    .package = "BayesTools"
  )
  autofit_control <- list(min_ESS = 1e6, max_Rhat = NULL, max_error = NULL, max_SD_error = NULL,
                          max_time = list(time = 60, unit = "secs"), restarts = 1, max_extend = 1,
                          sample_extend = 40, burnin_max_Rhat = NULL)
  automatic <- .policy_random_fit(formula, undeclared, sampler_policy = "default",
                                  autofit = TRUE, autofit_control = autofit_control)
  reference <- .policy_random_fit(formula, explicit, autofit = TRUE, autofit_control = autofit_control)
  expect_identical(readings, 1L)
  expect_gt(JAGS_draw_geometry(automatic)$total_draws, 2 * .policy_settings$sample)
  expect_identical(.policy_comparable(automatic), .policy_comparable(reference))
  expect_identical(attr(automatic, "sampler_policy", exact = TRUE), attr(serial, "sampler_policy", exact = TRUE))
})
