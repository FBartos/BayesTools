skip_if_not_test_profile("unit")

# The sampler policy of JAGS_fit() ('sampler_policy'): its values, what each
# hands the backend, the policy record, and the whole-model mean-centering
# rule through a mocked rule set. No model is compiled here: the backend call
# is captured and answered with an error, so that JAGS_fit() returns the
# error fit with its metadata. Live fits are the certification case
# 'sampler-policy'.

.policy_unit_prior    <- prior("normal", list(0, 1))
.policy_unit_sd_prior <- prior("normal", list(0, 1), list(0, Inf))

.policy_re_data <- local({
  set.seed(11)
  data <- expand.grid(g = factor(1:6), h = factor(1:4))
  data$x <- stats::rnorm(nrow(data))
  data$y <- 0.3 + 0.5 * data$x + stats::rnorm(6L, 0, 0.5)[as.integer(data$g)] +
    stats::rnorm(4L, 0, 0.4)[as.integer(data$h)] + stats::rnorm(nrow(data), 0, 0.5)
  data
})

# Runs JAGS_fit(...) with the backend replaced: every attempt's call is
# recorded and answered with an error. Returns the calls and the error fit.
.policy_capture <- function(...){

  calls <- list()
  testthat::local_mocked_bindings(
    .JAGS_run_backend = function(fun, model_call){
      calls[[length(calls) + 1L]] <<- model_call
      structure(class = c("simpleError", "error", "condition"),
                list(message = "captured backend call", call = NULL))
    },
    .JAGS_load_modules = function(jags_modules, ...) invisible(TRUE),
    .package = "BayesTools"
  )
  fit <- JAGS_fit(..., chains = 2, adapt = 50, burnin = 50, sample = 100, seed = 1,
                  autofit_control = list(restarts = 2))
  list(calls = calls, fit = fit)
}

# The parts of a backend call that define the model and its chains.
.policy_call <- function(capture){
  lapply(capture$calls, function(call) call[c("model", "data", "inits", "monitor")])
}

.policy_random_fit <- function(formula, random, ...){
  .policy_capture(
    model_syntax = "model{\n  for(i in 1:N){\n    y[i] ~ dnorm(mu[i], pow(sigma, -2))\n  }\n}\n",
    data = list(y = .policy_re_data$y, N = nrow(.policy_re_data)),
    prior_list = list(sigma = prior("lognormal", list(0, 1))),
    formula_list = list(mu = formula), formula_data_list = list(mu = .policy_re_data),
    formula_prior_list = list(mu = list(intercept = .policy_unit_prior, x = .policy_unit_prior)),
    formula_random_prior_list = list(mu = random), ...
  )
}

.policy_gate_model <- list(
  model_syntax = "model{\n  for(i in 1:N){\n    y[i] ~ dnorm(mu + PET * se[i], pow(sigma, -2))\n  }\n}\n",
  data = list(y = c(0.1, 0.4, -0.2, 0.8, 0.3), se = c(0.2, 0.3, 0.1, 0.4, 0.2), N = 5),
  prior_list = list(
    mu    = .policy_unit_prior,
    sigma = prior("lognormal", list(0, 1)),
    bias  = prior_mixture(list(prior_none(), prior_PET("normal", list(0, 1), list(0, Inf))),
                          is_null = c(TRUE, FALSE))
  )
)

# A mocked rule set of "default" with the whole-model mean-centering rule.
.policy_mock_rule_1 <- function(env = parent.frame()){
  testthat::local_mocked_bindings(
    .bt_sampler_policy_rules = function(policy) if(identical(policy, "default")) "mean_centered" else character(),
    .package = "BayesTools", .env = env
  )
}

# A fit without its policy record and without the session identifier of its
# parameter map (process ID and time), the only stamp of a fit.
.policy_without_record <- function(fit){
  attr(fit, "sampler_policy") <- NULL
  map <- attr(fit, "parameter_map", exact = TRUE)
  if(!is.null(map)){
    attr(map, "runtime_cache_id") <- NULL
    attr(fit, "parameter_map") <- map
  }
  fit
}

test_that("sampler_policy is NULL, 'default' or 'jags', and anything else is an input error", {

  # the checked value is a plain character scalar, whatever names it had
  expect_null(BayesTools:::.bt_check_sampler_policy(NULL))
  for(value in c("default", "jags")){
    expect_identical(BayesTools:::.bt_check_sampler_policy(value), value)
    expect_identical(BayesTools:::.bt_check_sampler_policy(c(fallback = value)), value)
  }
  for(value in list("auto", "Default", c("default", "jags"), NA_character_, character(), 1, TRUE, list("jags"))){
    expect_error(BayesTools:::.bt_check_sampler_policy(value),
                 "The 'sampler_policy' argument must be NULL, \"default\", or \"jags\".", fixed = TRUE,
                 class = "BayesTools_sampler_policy_error")
  }
  expect_error(
    JAGS_fit("model{\n  y ~ dnorm(mu, 1)\n}", list(y = 0), list(mu = .policy_unit_prior), sampler_policy = "stock"),
    class = "BayesTools_sampler_declaration_error"
  )
  expect_null(formals(JAGS_fit)$sampler_policy)
})

test_that("sampler_policy is the last named argument, after the arguments of BayesTools 0.5.0", {

  released <- c(
    "model_syntax", "data", "prior_list", "formula_list", "formula_data_list", "formula_prior_list",
    "formula_scale_list", "chains", "adapt", "burnin", "sample", "thin", "autofit", "autofit_control",
    "parallel", "cores", "silent", "seed", "add_parameters", "required_packages",
    "formula_random_prior_list", "formula_random_effects_compile_list", "jags_modules", "runtime_setup",
    "runtime_cache", "worker_output", "sampler_gates", "sampler_blocks", "runtime_report",
    "sampler_joint", "sampler_probabilities", "sampler_nested_weights"
  )
  expect_identical(names(formals(JAGS_fit)), c(released, "sampler_policy", "..."))

  # a call that passes 'runtime_report' by position reaches 'runtime_report'
  # (the error fit of a captured backend call keeps it)
  testthat::local_mocked_bindings(
    .JAGS_run_backend = function(fun, model_call){
      structure(class = c("simpleError", "error", "condition"),
                list(message = "captured backend call", call = NULL))
    },
    .JAGS_load_modules = function(jags_modules, ...) invisible(TRUE),
    .package = "BayesTools"
  )
  report <- function(context) 42L
  # the released arguments up to 'runtime_report', in order
  positional <- list(
    "model{\n  y ~ dnorm(mu, 1)\n}", list(y = 0), list(mu = .policy_unit_prior), NULL, NULL, NULL, NULL,
    1, 100, 100, 100, 1, FALSE, list(restarts = 1), FALSE, 1, TRUE, 1, NULL, NULL,
    NULL, NULL, NULL, NULL, NULL, NULL, FALSE, NULL, report
  )
  expect_length(positional, match("runtime_report", released))
  fit <- do.call(JAGS_fit, positional)
  expect_true(inherits(fit, "error"))
  expect_identical(attr(fit, "runtime_report", exact = TRUE), report)
  expect_null(attr(fit, "sampler_policy", exact = TRUE))
})

test_that("an undeclared top-level parameterization compiles as 'noncentered' without a policy", {

  expect_null(prior_random()$parameterization)
  expect_identical(names(prior_random()), names(prior_random(parameterization = "noncentered")))
  # one formula environment for both compilations
  formula <- ~ x + (1 | g) + (1 | h)
  compile <- function(random){
    JAGS_formula(formula, parameter = "mu", data = .policy_re_data,
                 prior_list = list(intercept = .policy_unit_prior, x = .policy_unit_prior), prior_random = random)
  }
  expect_identical(compile(prior_random(sd = .policy_unit_sd_prior)),
                   compile(prior_random(sd = .policy_unit_sd_prior, parameterization = "noncentered")))
  expect_identical(
    capture.output(print(prior_random(sd = .policy_unit_sd_prior))),
    capture.output(print(prior_random(sd = .policy_unit_sd_prior, parameterization = "noncentered")))
  )
  # a block's own "noncentered" is a declaration, printed unless the top level
  # declares the same
  expect_identical(capture.output(print(prior_random(study = random_block(parameterization = "noncentered")))),
                   c("block: study", "  parameterization: noncentered"))
  expect_identical(capture.output(print(prior_random(study = random_block(parameterization = "noncentered"),
                                                     parameterization = "noncentered"))),
                   "block: study")

  undeclared <- .policy_random_fit(~ x + (1 | g) + (1 | h), prior_random(sd = .policy_unit_sd_prior))
  explicit   <- .policy_random_fit(~ x + (1 | g) + (1 | h),
                                   prior_random(sd = .policy_unit_sd_prior, parameterization = "noncentered"))
  expect_identical(.policy_call(undeclared), .policy_call(explicit))
  expect_identical(.policy_without_record(undeclared$fit), .policy_without_record(explicit$fit))
  expect_null(attr(undeclared$fit, "sampler_policy", exact = TRUE))
})

test_that("'default' with the shipped rule set hands the backend what no policy does for a model without an R-squared core", {

  # the shipped rule ("r2_orbit") declares only budget cores (test-JAGS-R2-orbit.R)
  expect_identical(BayesTools:::.bt_sampler_policy_rules("default"), "r2_orbit")
  models <- list(
    plain  = c(.policy_gate_model[c("model_syntax", "data")], list(prior_list = .policy_gate_model$prior_list[c("mu", "sigma")])),
    gates  = c(.policy_gate_model, list(sampler_gates = TRUE)),
    blocks = c(.policy_gate_model, list(sampler_blocks = list(c("mu", "sigma"))))
  )
  for(model in models){
    none     <- do.call(.policy_capture, model)
    policy   <- do.call(.policy_capture, c(model, list(sampler_policy = "default")))
    expect_length(none$calls, 2L)
    expect_identical(.policy_call(policy), .policy_call(none))
    expect_identical(.policy_without_record(policy$fit), .policy_without_record(none$fit))
    expect_identical(attr(policy$fit, "sampler_policy", exact = TRUE), list(
      name = "default", rules = character(), choices = BayesTools:::.bt_sampler_policy_choices_table(),
      ignored = character()
    ))
  }
  random_none   <- .policy_random_fit(~ x + (1 | g/h), prior_random(sd = .policy_unit_sd_prior))
  random_policy <- .policy_random_fit(~ x + (1 | g/h), prior_random(sd = .policy_unit_sd_prior),
                                      sampler_policy = "default")
  expect_identical(.policy_call(random_policy), .policy_call(random_none))
  expect_identical(.policy_without_record(random_policy$fit), .policy_without_record(random_none$fit))
  expect_identical(nrow(attr(random_policy$fit, "sampler_policy")$choices), 0L)
})

test_that("'jags' sets aside every sampler argument and names them in the record", {

  # every sampler argument set (a joint callback that would stop if called)
  declared <- c(.policy_gate_model, list(
    sampler_gates = TRUE, sampler_blocks = list(c("mu", "sigma")),
    sampler_joint = function(prior_list, formula_design, data) stop("the joint callback was called"),
    sampler_probabilities = "bias_indicator", sampler_nested_weights = TRUE
  ))
  stock <- do.call(.policy_capture, .policy_gate_model)
  jags  <- do.call(.policy_capture, c(declared, list(sampler_policy = "jags")))
  expect_identical(.policy_call(jags), .policy_call(stock))
  expect_false(any(grepl("BayesTools_(gate|block)_", jags$calls[[1L]]$model)))
  expect_null(jags$calls[[1L]]$probability_plan)
  expect_identical(.policy_without_record(jags$fit), .policy_without_record(stock$fit))
  expect_identical(attr(jags$fit, "sampler_policy", exact = TRUE), list(
    name = "jags", rules = character(), choices = BayesTools:::.bt_sampler_policy_choices_table(),
    ignored = c("sampler_gates", "sampler_blocks", "sampler_joint", "sampler_probabilities", "sampler_nested_weights")
  ))
  # only the arguments set to another value than their default are named
  partial <- do.call(.policy_capture, c(.policy_gate_model, list(sampler_gates = FALSE, sampler_blocks = list(c("mu", "sigma")),
                                                                 sampler_policy = "jags")))
  expect_identical(attr(partial$fit, "sampler_policy")$ignored, "sampler_blocks")
  # invalid sampler arguments are still refused
  expect_error(do.call(JAGS_fit, c(.policy_gate_model, list(sampler_blocks = list(1), sampler_policy = "jags"))),
               class = "BayesTools_sampler_declaration_error")
  # but only for type and syntax: the arguments are not used, so a block that
  # names a node the model lacks and a callback that would stop do not stop
  # the fit
  unused <- list(sampler_blocks = list(c("missing", "sigma")),
                 sampler_joint = function(prior_list, formula_design, data) stop("the joint callback was called"))
  expect_error(do.call(.policy_capture, c(.policy_gate_model, unused["sampler_blocks"])),
               "missing", class = "BayesTools_sampler_declaration_error")
  expect_error(do.call(.policy_capture, c(.policy_gate_model, unused["sampler_joint"])),
               "the joint callback was called")
  unused_jags <- do.call(.policy_capture, c(.policy_gate_model, unused, list(sampler_policy = "jags")))
  expect_identical(.policy_call(unused_jags), .policy_call(stock))
  expect_identical(attr(unused_jags$fit, "sampler_policy")$ignored, c("sampler_blocks", "sampler_joint"))

  # an explicit parameterization is a model declaration and stays, also with
  # the mean-centering rule in the rule set
  .policy_mock_rule_1()
  explicit <- prior_random(sd = .policy_unit_sd_prior, parameterization = "mean_centered")
  expect_identical(
    .policy_call(.policy_random_fit(~ x + (1 | g) + (1 | h), explicit, sampler_policy = "jags")),
    .policy_call(.policy_random_fit(~ x + (1 | g) + (1 | h), explicit))
  )
  undeclared <- .policy_random_fit(~ x + (1 | g) + (1 | h), prior_random(sd = .policy_unit_sd_prior),
                                   sampler_policy = "jags")
  expect_identical(.policy_call(undeclared),
                   .policy_call(.policy_random_fit(~ x + (1 | g) + (1 | h), prior_random(sd = .policy_unit_sd_prior))))
  expect_identical(attr(undeclared$fit, "sampler_policy")$rules, character())
})

test_that("'jags' refuses sampler markers in the model syntax and keeps the module's distributions", {

  # two observed dbt_block() markers written by the caller
  manual <- list(
    model_syntax = paste0("model{\n  for(i in 1:N){\n    y[i] ~ dnorm(mu, pow(sigma, -2))\n  }\n",
                          "  manual_mu ~ dbt_block(mu, 1)\n  manual_sigma ~ dbt_block(sigma, 1)\n}\n"),
    data = list(y = c(0.1, 0.4, -0.2), N = 3, manual_mu = 0, manual_sigma = 0),
    prior_list = list(mu = .policy_unit_prior, sigma = prior("lognormal", list(0, 1))),
    jags_modules = "BayesTools"
  )
  none    <- do.call(.policy_capture, manual)
  default <- do.call(.policy_capture, c(manual, list(sampler_policy = "default")))
  expect_match(none$calls[[1L]]$model, "manual_sigma ~ dbt_block(sigma, 1)", fixed = TRUE)
  expect_identical(.policy_call(default), .policy_call(none))
  # refused before any backend work (modules are loaded first of it)
  local({
    testthat::local_mocked_bindings(
      .JAGS_load_modules = function(jags_modules, ...) stop("the modules were loaded"),
      .package = "BayesTools"
    )
    expect_error(do.call(JAGS_fit, c(manual, list(sample = 100, burnin = 100, adapt = 100, sampler_policy = "jags"))),
                 "uses the BayesTools sampler marker distribution 'dbt_block'", fixed = TRUE,
                 class = "BayesTools_sampler_policy_error")
  })
  gate <- manual
  gate$model_syntax <- sub("dbt_block(sigma, 1)", "dbt_gate(sigma, 1)", gate$model_syntax, fixed = TRUE)
  gate$model_syntax <- sub("manual_mu ~ dbt_block(mu, 1)", "", gate$model_syntax, fixed = TRUE)
  expect_error(do.call(.policy_capture, c(gate, list(sampler_policy = "jags"))), "'dbt_gate'",
               class = "BayesTools_sampler_policy_error")
  # a tag function of the module's finite sampler is refused as a marker is
  for(tag in c("bt_finite_tag", "bt_finite_witness_tag")){
    tagged <- manual
    tagged$model_syntax <- paste0("model{\n  for(i in 1:N){\n    y[i] ~ dnorm(mu, pow(sigma, -2))\n  }\n",
                                  "  manual_tag <- ", tag, "(mu)\n}\n")
    tagged$data <- tagged$data[c("y", "N")]
    expect_error(do.call(.policy_capture, c(tagged, list(sampler_policy = "jags"))),
                 paste0("tag function '", tag, "'"), fixed = TRUE, class = "BayesTools_sampler_policy_error")
  }
  # a marker in a comment is no marker
  commented <- manual
  commented$model_syntax <- gsub("manual_(mu|sigma) ~", "# manual_\\1 ~", commented$model_syntax)
  commented$data <- commented$data[c("y", "N")]
  commented_jags <- do.call(.policy_capture, c(commented, list(sampler_policy = "jags")))
  expect_length(commented_jags$calls, 2L)

  # a scientific distribution of the module is no marker
  scientific <- c(.policy_gate_model[c("model_syntax", "data")],
                  list(prior_list = list(mu = .policy_unit_prior, sigma = prior("invgamma", list(3, 2)))))
  scientific$model_syntax <- sub(" + PET * se[i]", "", scientific$model_syntax, fixed = TRUE)
  stock <- do.call(.policy_capture, scientific)
  jags  <- do.call(.policy_capture, c(scientific, list(sampler_policy = "jags")))
  expect_match(jags$calls[[1L]]$model, "dbt_invgamma", fixed = TRUE)
  expect_identical(.policy_call(jags), .policy_call(stock))
})

test_that("a named policy value fits as the plain value", {

  declared <- c(.policy_gate_model, list(sampler_gates = TRUE, sampler_blocks = list(c("mu", "sigma"))))
  plain <- do.call(.policy_capture, c(declared, list(sampler_policy = "jags")))
  named <- do.call(.policy_capture, c(declared, list(sampler_policy = c(fallback = "jags"))))
  expect_identical(.policy_call(named), .policy_call(plain))
  expect_identical(.policy_without_record(named$fit), .policy_without_record(plain$fit))
  expect_identical(attr(named$fit, "sampler_policy", exact = TRUE), attr(plain$fit, "sampler_policy", exact = TRUE))
  expect_identical(attr(named$fit, "sampler_policy")$ignored, c("sampler_gates", "sampler_blocks"))

  .policy_mock_rule_1()
  random <- prior_random(sd = .policy_unit_sd_prior)
  plain <- .policy_random_fit(~ x + (1 | g) + (1 | h), random, sampler_policy = "default")
  named <- .policy_random_fit(~ x + (1 | g) + (1 | h), random, sampler_policy = c(fallback = "default"))
  expect_identical(.policy_call(named), .policy_call(plain))
  expect_identical(.policy_without_record(named$fit), .policy_without_record(plain$fit))
  expect_identical(attr(named$fit, "sampler_policy", exact = TRUE), attr(plain$fit, "sampler_policy", exact = TRUE))
  expect_identical(attr(named$fit, "sampler_policy")$name, "default")
  expect_identical(nrow(attr(named$fit, "sampler_policy")$choices), 2L)
})

test_that("the mean-centering rule compiles undeclared formulas as prior_random(parameterization = 'mean_centered')", {

  .policy_mock_rule_1()
  sd_prior <- .policy_unit_sd_prior
  mean_centered_reason <- BayesTools:::.bt_random_effect_mean_default_reason
  cases <- list(
    # crossed: g takes the intercept, h has nothing left to absorb
    crossed = list(formula = ~ x + (1 | g) + (1 | h),
                   undeclared = prior_random(sd = sd_prior),
                   reference  = prior_random(sd = sd_prior, parameterization = "mean_centered"),
                   blocks = c("g", "h"), values = c("mean_centered", "noncentered")),
    # nested: both blocks are mean-centered
    nested  = list(formula = ~ x + (1 | g/h),
                   undeclared = prior_random(sd = sd_prior),
                   reference  = prior_random(sd = sd_prior, parameterization = "mean_centered"),
                   blocks = c("g", "h_g"), values = c("mean_centered", "mean_centered")),
    # an explicit block parameterization is kept, the other block follows the rule
    centered_block = list(formula = ~ x + (1 | g) + (1 | h),
                   undeclared = prior_random(sd = sd_prior, h = random_block(parameterization = "centered")),
                   reference  = prior_random(sd = sd_prior, h = random_block(parameterization = "centered"),
                                             parameterization = "mean_centered"),
                   blocks = "g", values = "mean_centered")
  )
  for(case in cases){
    policy    <- .policy_random_fit(case$formula, case$undeclared, sampler_policy = "default")
    reference <- .policy_random_fit(case$formula, case$reference)
    expect_identical(.policy_call(policy), .policy_call(reference))
    expect_identical(attr(policy$fit, "formula_design"), attr(reference$fit, "formula_design"))
    record <- attr(policy$fit, "sampler_policy", exact = TRUE)
    expect_identical(record$name, "default")
    expect_identical(record$rules, "mean_centered")
    expect_identical(record$ignored, character())
    # one row per block that took the rule's parameterization, in the order
    # of the formula design
    blocks <- attr(policy$fit, "formula_design")$mu$random_effects
    names(blocks) <- vapply(blocks, `[[`, character(1), "block_name")
    chosen <- intersect(names(blocks), case$blocks)
    expect_setequal(chosen, case$blocks)
    expect_identical(record$choices, data.frame(
      rule = "mean_centered", parameter = "mu", target = chosen, value = case$values[match(chosen, case$blocks)],
      replaced = "noncentered",
      reason = unname(vapply(blocks[chosen], `[[`, character(1), "parameterization_reason")),
      stringsAsFactors = FALSE
    ))
  }
  # the recorded reasons: the default's own, and the fallback of a crossed block
  crossed <- attr(.policy_random_fit(~ x + (1 | g) + (1 | h), prior_random(sd = sd_prior),
                                     sampler_policy = "default")$fit, "sampler_policy")$choices
  expect_identical(crossed$reason[[1L]], mean_centered_reason)
  expect_match(crossed$reason[[2L]], "absorb", fixed = TRUE)

  # an explicit top-level "noncentered" is not overridden
  explicit <- prior_random(sd = sd_prior, parameterization = "noncentered")
  policy <- .policy_random_fit(~ x + (1 | g) + (1 | h), explicit, sampler_policy = "default")
  expect_identical(.policy_call(policy), .policy_call(.policy_random_fit(~ x + (1 | g) + (1 | h), explicit)))
  expect_identical(attr(policy$fit, "sampler_policy")$rules, "mean_centered")
  expect_identical(nrow(attr(policy$fit, "sampler_policy")$choices), 0L)
})

test_that("restarts reuse the choices made once, before compilation", {

  # the rule set changes after its first reading; every attempt (the initial
  # one and its restart) compiles the choices of that reading
  readings <- 0L
  testthat::local_mocked_bindings(
    .bt_sampler_policy_rules = function(policy){
      readings <<- readings + 1L
      if(readings == 1L) "mean_centered" else character()
    },
    .package = "BayesTools"
  )
  policy <- .policy_random_fit(~ x + (1 | g) + (1 | h), prior_random(sd = .policy_unit_sd_prior),
                               sampler_policy = "default")
  expect_identical(readings, 1L)
  expect_length(policy$calls, 2L)
  expect_identical(policy$calls[[1L]]$model, policy$calls[[2L]]$model)
  expect_identical(policy$calls[[1L]]$data, policy$calls[[2L]]$data)
  testthat::local_mocked_bindings(.bt_sampler_policy_rules = function(policy) character(), .package = "BayesTools")
  reference <- .policy_random_fit(~ x + (1 | g) + (1 | h),
                                  prior_random(sd = .policy_unit_sd_prior, parameterization = "mean_centered"))
  expect_identical(.policy_call(policy), .policy_call(reference))
  expect_identical(attr(policy$fit, "sampler_policy")$rules, "mean_centered")
})

test_that("rebuilds read the fitted design, and a record is checked, never executed", {

  undeclared <- BayesTools:::.bt_formula_design_undeclared_parameterization
  check <- BayesTools:::.bt_sampler_policy_fit_record
  formula <- ~ x + (1 | g) + (1 | h)
  .policy_mock_rule_1()
  fit <- .policy_random_fit(formula, prior_random(sd = .policy_unit_sd_prior), sampler_policy = "default")$fit
  designs <- attr(fit, "formula_design", exact = TRUE)
  record <- attr(fit, "sampler_policy", exact = TRUE)
  explicit <- .policy_random_fit(formula, prior_random(sd = .policy_unit_sd_prior,
                                                       h = random_block(parameterization = "noncentered")),
                                 sampler_policy = "default")$fit

  # an undeclared prior_random() of a rebuild takes "mean_centered" when a
  # sampled block of the fitted design took the top-level default
  expect_identical(undeclared(designs$mu), "mean_centered")
  expect_identical(undeclared(attr(.policy_random_fit(formula, prior_random(
    sd = .policy_unit_sd_prior, parameterization = "mean_centered"))$fit, "formula_design")$mu), "mean_centered")
  for(random in list(prior_random(sd = .policy_unit_sd_prior),
                     prior_random(sd = .policy_unit_sd_prior, parameterization = "noncentered"),
                     prior_random(sd = .policy_unit_sd_prior, parameterization = "mean_centered",
                                  g = random_block(parameterization = "noncentered"),
                                  h = random_block(parameterization = "noncentered")))){
    expect_identical(undeclared(attr(.policy_random_fit(formula, random)$fit, "formula_design")$mu), "noncentered")
  }
  expect_identical(undeclared(NULL), "noncentered")
  # a marginalized block records the top-level request too: a formula whose
  # only block is marginalized rebuilds with the fitted request
  marginalized <- function(random, undeclared_parameterization = "noncentered"){
    BayesTools:::.bt_JAGS_formula_compile(
      ~ x + (1 | g), "mu", .policy_re_data, list(intercept = .policy_unit_prior, x = .policy_unit_prior),
      prior_random = random, random_effects_compile = random_effects_compile("g"),
      undeclared_parameterization = undeclared_parameterization
    )$formula_design
  }
  point_sd <- prior("point", list(0.4))
  fitted_marginalized <- marginalized(prior_random(sd = point_sd, parameterization = "mean_centered"))
  requested <- c("parameterization_requested", "parameterization_origin")
  expect_identical(fitted_marginalized$random_effects[[1L]]$parameterization_origin, "default")
  expect_identical(undeclared(fitted_marginalized), "mean_centered")
  expect_identical(
    marginalized(prior_random(sd = point_sd), undeclared(fitted_marginalized))$random_effects[[1L]][requested],
    fitted_marginalized$random_effects[[1L]][requested]
  )
  expect_identical(undeclared(marginalized(prior_random(sd = point_sd))), "noncentered")

  # the record is checked against the fitted designs; a rule this version does
  # not know (removed, or renamed) is no reason to refuse
  expect_identical(check(fit, designs), record)
  testthat::local_mocked_bindings(
    .bt_sampler_policy_rules = function(policy) character(),
    .bt_sampler_policy_rule = function(rule) stop("a rule was executed"),
    .package = "BayesTools"
  )
  expect_identical(check(fit, designs), record)
  renamed <- record
  renamed$rules <- "future_rule"
  renamed$choices$rule <- c("future_rule", "future_rule")
  expect_identical(check(structure(list(), sampler_policy = renamed), designs), renamed)
  expect_null(check(structure(list(), sampler_policy = NULL), designs))

  corrupted <- list(
    shape            = record[c("name", "rules", "choices")],
    name             = replace(record, "name", list("stock")),
    rules            = replace(record, "rules", list(NA_character_)),
    columns          = replace(record, "choices", list(data.frame(rule = character()))),
    unknown_rule     = within(record, choices$rule <- c("future_rule", "future_rule")),
    missing_target   = within(record, choices$target[2L] <- NA_character_),
    missing_formula  = within(record, choices$parameter[2L] <- NA_character_),
    list_reason      = within(record, choices$reason <- list(7, 42)),
    factor_value     = within(record, choices$value <- factor(choices$value)),
    matrix_value     = within(record, choices$value <- cbind(choices$value, c("centered", "centered"))),
    ignored          = replace(record, "ignored", list("not_a_sampler_argument")),
    atomic           = "malformed",
    closure          = function() NULL
  )
  for(value in corrupted){
    expect_error(check(structure(list(), sampler_policy = value)), "malformed",
                 class = "BayesTools_refit_required")
  }
  # choices that the fitted design does not carry out
  wrong_value  <- within(record, choices$value <- c("centered", "centered"))
  wrong_block  <- within(record, choices$target[2L] <- "k")
  wrong_formula <- within(record, choices$parameter[2L] <- "eta")
  for(value in list(wrong_value, wrong_block, wrong_formula)){
    expect_identical(check(structure(list(), sampler_policy = value)), value)
    expect_error(check(structure(list(), sampler_policy = value), designs), "fitted formula designs",
                 class = "BayesTools_refit_required")
  }
  # a block whose parameterization did not come from the top-level default
  expect_identical(attr(explicit, "sampler_policy")$choices$target, "g")
  expect_error(check(structure(list(), sampler_policy = record), attr(explicit, "formula_design")),
               class = "BayesTools_refit_required")
})
