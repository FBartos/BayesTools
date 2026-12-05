skip_if_not_test_profile("unit")

# R-squared budgets whose total is an SD parameter of the model,
# total = parameter_source("tau") (R/priors-R2-source.R): the declaration and
# its refusals, the compiled model, the per-draw identity B = tau^2 of the
# fixed parts and random children, the catalog, prior laws and draws, and
# bridge sampling.

# An unbalanced design: groups of unequal sizes, a three-level factor with
# unequal cells, a continuous predictor, and a second grouping.
.R2_source_data <- function(){

  set.seed(23)
  sizes <- c(3, 5, 6, 8, 9, 11)
  data <- data.frame(g = factor(rep(seq_along(sizes), sizes)))
  n <- nrow(data)
  data$f <- factor(c("a", "b", "c")[c(rep(1, 9), rep(2, 13), rep(3, n - 22))][sample.int(n)])
  data$x <- stats::rnorm(n)
  data$k <- factor(rep(1:3, length.out = n))
  data$y <- 0.4 * data$x + stats::rnorm(6, 0, 0.6)[data$g] + stats::rnorm(nrow(data))
  data
}

.R2_source_budget <- function(...){
  prior_R2(total = parameter_source("tau"), ...)
}

.R2_source_priors <- function(budget = .R2_source_budget(random = R2_random())){
  list(intercept = prior("normal", list(0, 5)), R2 = budget)
}

.R2_source_tau <- prior("normal", list(0, 1), list(0, Inf))

.R2_source_fit <- function(formula, budget = .R2_source_budget(random = R2_random()), data = .R2_source_data(),
                           prior_list = list(tau = .R2_source_tau), random = prior_random(),
                           model_syntax = "model{ for(i in 1:N){ y[i] ~ dnorm(mu[i], 1) } }",
                           model_data = list(y = data$y, N = nrow(data)), sample = 200, chains = 1,
                           formula_scale = list(x = TRUE), ...){

  JAGS_fit(
    model_syntax = model_syntax,
    data = model_data, prior_list = prior_list,
    formula_list = list(mu = formula), formula_data_list = list(mu = data),
    formula_prior_list = list(mu = .R2_source_priors(budget)),
    formula_random_prior_list = if(!is.null(random)) list(mu = random),
    formula_scale_list = if(!is.null(formula_scale)) list(mu = formula_scale),
    chains = chains, adapt = 100, burnin = 100, sample = sample, seed = 3, silent = TRUE, ...)
}

# The log density of y ~ N(mean, covariance), for the integrated likelihoods
# of the bridge-sampling references.
.R2_source_log_normal <- function(y, mean, covariance){

  factor <- chol(covariance)
  residual <- backsolve(factor, y - mean, transpose = TRUE)
  -0.5 * (length(y) * log(2 * pi) + sum(residual^2)) - sum(log(diag(factor)))
}

# The conditional and marginal (random effects of 'block' integrated out)
# bridge-sampling estimates of a fit of y[i] ~ N(mu[i], v[i]).
.R2_source_bridge_pair <- function(fit, data, block, seed = 1){

  conditional <- function(parameters, data){
    sum(stats::dnorm(data$y, parameters[["mu"]], sqrt(data$v), log = TRUE))
  }
  marginal <- function(parameters, data, bridge_context){
    .R2_source_log_normal(data$y, parameters[["mu"]], diag(data$v) + bridge_context$marginalized_random$mu$covariance)
  }
  c(
    conditional = JAGS_bridgesampling(fit, log_posterior = conditional, data = list(y = data$y, v = data$v),
                                      seed = seed)$logml,
    marginal    = JAGS_bridgesampling(fit, log_posterior = marginal, data = list(y = data$y, v = data$v), seed = seed,
                                      bridge_context = "marginal",
                                      formula_random_effects_marginalize_list = list(mu = block))$logml
  )
}

# A fit of y[i] ~ N(mu[i], v[i]) with known variances v, an intercept with a
# N(0, 1.3^2) prior, and the budget 'budget' on 'formula'.
.R2_source_known_variance_fit <- function(formula, data, budget, prior_list, chains = 2, sample = 2000, seed = 1){

  JAGS_fit(
    model_syntax = "model{ for(i in 1:N){ y[i] ~ dnorm(mu[i], 1 / v[i]) } }",
    data = list(y = data$y, v = data$v, N = nrow(data)), prior_list = prior_list,
    formula_list = list(mu = formula), formula_data_list = list(mu = data),
    formula_prior_list = list(mu = list(intercept = prior("normal", list(0, 1.3)), R2 = budget)),
    formula_random_prior_list = list(mu = prior_random()),
    chains = chains, adapt = 500, burnin = 500, sample = sample, seed = seed, silent = TRUE)
}

test_that("an external total is a scalar parameter source with the default residual scale", {

  budget <- .R2_source_budget()
  expect_s3_class(budget, "BayesTools_R2_budget")
  expect_identical(budget$source$name, "tau")
  expect_true(is.na(budget$a) && is.na(budget$b))
  expect_output(print(budget), "total:      the square of the model parameter 'tau'", fixed = TRUE)
  expect_output(print(budget), "scale:      coefficients in units of 'tau'", fixed = TRUE)
  expect_output(print(.R2_source_budget(random = R2_random())), "coefficients and random-effect SDs in units of 'tau'",
                fixed = TRUE)
  # a budget with a Beta total is the same object as before
  expect_false("source" %in% names(prior_R2()))

  expect_error(prior_R2(total = parameter_source("tau", shape = "row")), "row-shaped",
               class = "BayesTools_R2_source_invalid")
  expect_error(prior_R2(total = parameter_source("tau"), model = R2_model(sigma = 2)), "is unused",
               class = "BayesTools_R2_source_invalid")
  expect_error(prior_R2(total = parameter_source("tau"), model = R2_model(sigma = "s")), "is unused",
               class = "BayesTools_R2_source_invalid")
  # declarations on the source that the budget would drop
  source <- parameter_source("tau")
  attr(source, "init_range") <- c(0.1, 0.5)
  condition <- tryCatch(prior_R2(total = source), error = identity)
  expect_s3_class(condition, "BayesTools_init_range_invalid")
  expect_identical(condition$reason, "scope")
  source <- parameter_source("tau")
  attr(source, "multiply_by") <- 2
  expect_error(prior_R2(total = source), "would drop", class = "BayesTools_R2_source_invalid")

  # not yet available with an external total, with and without a split
  refused <- list(
    list(inclusion = prior("spike", list(0.5))),
    list(inclusion = prior("beta", list(1, 1))),
    list(dilution = 1),
    list(model = R2_model(law = "normal")),
    list(model = R2_model(law = "laplace")),
    list(model = R2_model(convention = "linked")),
    list(model = R2_model(convention = "conditioning"))
  )
  for(arguments in refused){
    for(random in list(NULL, R2_random())){
      expect_error(do.call(prior_R2, c(list(total = parameter_source("tau"), random = random), arguments)),
                   class = "BayesTools_R2_source_unavailable")
    }
  }
  # rescaled concentrations need no shapes of a total; a split keeps its refusal
  expect_s3_class(prior_R2(total = parameter_source("tau"), model = R2_model(concentration = "fixed_total")),
                  "BayesTools_R2_budget")
  expect_error(prior_R2(total = parameter_source("tau"), model = R2_model(concentration = "fixed_total"),
                        random = R2_random()), class = "BayesTools_R2_random_unavailable")
})

test_that("the budget allocates the square of the source without a total or a residual scale", {

  data <- .R2_source_data()
  result <- JAGS_formula(~ x + f + (1 + x | g) + (1 | k), "mu", data, .R2_source_priors(), prior_random = prior_random(),
                         formula_scale = list(x = TRUE))
  priors <- result$prior_list
  syntax <- result$formula_syntax
  model <- JAGS_add_priors("model{}", priors)
  # no total and no residual scale
  expect_null(priors$mu_R2)
  expect_null(attr(priors$mu_x, "multiply_by"))
  expect_null(attr(priors$mu_f, "multiply_by"))
  expect_false(grepl("sigma", paste(syntax, model)))
  expect_match(model, "mu_x <- sqrt(pow(tau, 2) * mu_R2_allocation[1] * mu_R2_fixed_share_x) * ", fixed = TRUE)
  expect_match(model, "mu_f[1] <- sqrt(pow(tau, 2) * mu_R2_allocation[2]) * ", fixed = TRUE)
  expect_match(syntax, "mu__xREx__g_x <- sqrt(pow(tau, 2) * mu_R2_allocation[1] * (1 - mu_R2_fixed_share_x) / ", fixed = TRUE)
  expect_match(syntax, "mu__xREx__k_intercept <- sqrt(pow(tau, 2) * mu_R2_allocation[3] * mu_R2_children_random_intercept[2] / 1)",
               fixed = TRUE)
  expect_match(syntax, "mu__xREx__g_xRE_STDx[2] = mu__xREx__g_x", fixed = TRUE)
  expect_match(syntax, "mu[i] = mu_intercept + mu_x * mu_data_x[i] + inprod(mu_f, mu_data_f[i,])", fixed = TRUE)
  # the budget record is carried by the allocation, which records the source
  # and the key of the budget, its formula and name (no total node)
  budget <- attr(priors$mu_R2_allocation, "R2_budget")
  expect_true(budget$anchor)
  expect_identical(budget$total_name, "mu/R2")
  expect_identical(budget$parameter, "mu")
  expect_identical(budget$source, list(kind = "parameter", name = "tau"))
  expect_identical(budget$units, c("x", "f", "random_intercept"))
  expect_identical(priors$mu_x$total_name, "mu/R2")
  expect_identical(attr(priors$mu_R2_children_random_intercept, "R2_budget")$total_name, "mu/R2")
  record <- BayesTools:::.bt_R2_budget_records(priors)[["mu/R2"]]
  expect_true(BayesTools:::.bt_R2_record_external(record))
  expect_identical(names(record$random_units), "random_intercept")
  owned <- Filter(function(term) identical(term$block_name, "g"), result$formula_design$random_effects)[[1L]]
  expect_identical(unlist(owned$sd_multiply_by), NULL)

  # a single unit with a fixed share carries the record on the fixed share
  result <- JAGS_formula(~ x + (0 + x | g), "mu", data, .R2_source_priors(), prior_random = prior_random(),
                         formula_scale = list(x = TRUE))
  expect_true(attr(result$prior_list$mu_R2_fixed_share_x, "R2_budget")$anchor)
  expect_null(result$prior_list$mu_R2_allocation)
  # a random intercept alone: the SD is the source itself, and the budget has
  # no entry of its own
  result <- JAGS_formula(~ 1 + (1 | g), "mu", data, .R2_source_priors(), prior_random = prior_random())
  expect_match(result$formula_syntax, "mu__xREx__g_intercept <- sqrt(pow(tau, 2) / 1)", fixed = TRUE)
  expect_identical(names(result$prior_list), "mu_intercept")

  # without random effects: the fixed terms only, also without a split
  result <- JAGS_formula(~ x + f, "mu", data, .R2_source_priors(.R2_source_budget()), formula_scale = list(x = TRUE))
  model <- JAGS_add_priors("model{}", result$prior_list)
  expect_match(model, "mu_x <- sqrt(pow(tau, 2) * mu_R2_allocation[1]) * ", fixed = TRUE)
  expect_identical(result$prior_list$mu_x$variance_source, list(kind = "parameter", name = "tau"))
  expect_true(attr(result$prior_list$mu_R2_allocation, "R2_budget")$anchor)
  result <- JAGS_formula(~ x, "mu", data, .R2_source_priors(.R2_source_budget()))
  expect_match(JAGS_add_priors("model{}", result$prior_list), "mu_x <- sqrt(pow(tau, 2)) * ", fixed = TRUE)
  # a formula with random effects keeps the refusal of a budget without a split
  expect_error(JAGS_formula(~ x + (1 | g), "mu", data, .R2_source_priors(.R2_source_budget()),
                            prior_random = prior_random()), "has no 'random'", class = "BayesTools_R2_unavailable")
})

test_that("the source cannot be a term or node of the formula of its budget", {

  data <- .R2_source_data()
  for(name in c("mu", "mu_x", "mu_intercept", "prior_par_z_mu_x", "mu_R2_allocation", "prior_par_eta_mu_R2_allocation",
                "mu_R2_fixed_share_x", "mu_data_x")){
    budget <- prior_R2(total = parameter_source(name), random = R2_random())
    expect_error(JAGS_formula(~ x + f + (1 + x | g), "mu", data, .R2_source_priors(budget), prior_random = prior_random(),
                              formula_scale = list(x = TRUE)),
                 "is a term or node of the formula 'mu'", class = "BayesTools_R2_source_invalid", info = name)
  }
})

test_that("the source must be a nonnegative scalar parameter with a prior in the model's prior list", {

  skip_if_not_installed("rjags")
  normal <- prior("normal", list(0, 1))
  refuse <- function(class, pattern, ...){
    expect_error(.R2_source_fit(~ x + (1 | g), ...), pattern, class = class)
  }
  refuse("BayesTools_R2_source_invalid", "has no prior in the model's 'prior_list'", prior_list = list())
  refuse("BayesTools_R2_source_invalid", "is a deterministic node of the model syntax",
         prior_list = list(log_tau = normal),
         model_syntax = "model{ tau <- exp(log_tau)\n for(i in 1:N){ y[i] ~ dnorm(mu[i], 1) } }")
  refuse("BayesTools_R2_source_invalid", "admits negative values", prior_list = list(tau = normal))
  refuse("BayesTools_R2_source_invalid", "admits negative values", prior_list = list(tau = prior("spike", list(-1))))
  refuse("BayesTools_R2_source_invalid", "not a scalar prior", prior_list = list(tau = prior("mnormal", list(mean = 0, sd = 1, K = 2))))
  # a point mass, read from the support of the prior and its components
  refuse("BayesTools_R2_source_unavailable", "has a point mass \\(at 0\\)", prior_list = list(
    tau = prior_spike_and_slab(.R2_source_tau, prior_inclusion = prior("spike", list(0.5)))))
  refuse("BayesTools_R2_source_unavailable", "has a point mass \\(at 0\\)", prior_list = list(
    tau = prior_mixture(list(prior("spike", list(0)), .R2_source_tau), is_null = c(TRUE, FALSE))))
  refuse("BayesTools_R2_source_unavailable", "has a point mass \\(at 0, 1\\)", prior_list = list(
    tau = prior("bernoulli", list(0.5))))
  refuse("BayesTools_R2_source_unavailable", "has a point mass \\(at 0, 1\\)", prior_list = list(
    tau = prior_mixture(list(prior("bernoulli", list(0.5)), .R2_source_tau))))
  data <- .R2_source_data()
  expect_error(JAGS_fit(model_syntax = "model{ for(i in 1:N){ y[i] ~ dnorm(mu[i], 1) } }",
    data = list(y = data$y, N = nrow(data), tau = 1), prior_list = list(),
    formula_list = list(mu = ~ x + (1 | g)), formula_data_list = list(mu = data),
    formula_prior_list = list(mu = .R2_source_priors()), formula_random_prior_list = list(mu = prior_random()),
    chains = 1, adapt = 100, burnin = 100, sample = 100, silent = TRUE), "is data of the model",
    class = "BayesTools_R2_source_invalid")
  # the output of another formula
  data$z <- stats::rnorm(nrow(data))
  expect_error(JAGS_fit(model_syntax = "model{ for(i in 1:N){ y[i] ~ dnorm(mu[i], 1) } }",
    data = list(y = data$y, N = nrow(data)), prior_list = list(),
    formula_list = list(mu = ~ x + (1 | g), tau = ~ z), formula_data_list = list(mu = data, tau = data),
    formula_prior_list = list(mu = .R2_source_priors(), tau = list(intercept = normal, z = normal)),
    formula_random_prior_list = list(mu = prior_random()),
    chains = 1, adapt = 100, burnin = 100, sample = 100, silent = TRUE), "the output of the formula 'tau'",
    class = "BayesTools_R2_source_invalid")
})

test_that("a source with a prior in the prior list is refused when data or the model syntax also define it", {

  skip_if_not_installed("rjags")
  data <- .R2_source_data()
  refuse <- function(pattern, ...){
    expect_error(.R2_source_fit(~ x + (1 | g), prior_list = list(tau = .R2_source_tau, s = .R2_source_tau), ...),
                 pattern, class = "BayesTools_R2_source_invalid")
  }
  refuse("is data of the model", model_data = list(y = data$y, N = nrow(data), tau = 0.4))
  refuse("is data of the model", model_data = list(y = data$y, N = nrow(data), tau = c(0.4, 0.8)))
  refuse("is a deterministic node of the model syntax",
         model_syntax = "model{ tau <- 1 + s\n for(i in 1:N){ y[i] ~ dnorm(mu[i], 1) } }")
  refuse("is a stochastic node of the model syntax",
         model_syntax = "model{ tau ~ dgamma(1, 1)\n for(i in 1:N){ y[i] ~ dnorm(mu[i], 1) } }")
  refuse("is data of the model",
         model_syntax = "data{ tau <- 0.5 }\nmodel{ for(i in 1:N){ y[i] ~ dnorm(mu[i], 1) } }")
})

test_that("a point source is a constant, and a point at zero is refused for a mean-centered block", {

  skip_if_not_installed("rjags")
  mean_centered <- prior_random(g = random_block(parameterization = "mean_centered"))
  condition <- tryCatch(.R2_source_fit(~ x + (1 | g), prior_list = list(tau = prior("spike", list(0))),
                                       random = mean_centered), error = identity)
  expect_s3_class(condition, "BayesTools_R2_random_unavailable")
  expect_match(conditionMessage(condition), "block 'g'.*parameter 'tau', whose prior is a point at zero")
  # the top-level mean-centering default compiles the block noncentered: the
  # formula compiler sees the prior of 'tau' in the model's prior list
  default <- .R2_source_fit(~ x + (1 | g), prior_list = list(tau = prior("spike", list(0))),
                            random = prior_random(parameterization = "mean_centered"))
  block <- attr(default, "formula_design")$mu$random_effects[[1L]]
  expect_identical(c(block$parameterization_requested, block$parameterization_resolved),
                   c("mean_centered", "noncentered"))
  expect_identical(block$parameterization_reason, paste0(
    "mean centering unavailable: the total of the R-squared budget 'R2' that owns its SDs is the parameter ",
    "'tau', whose prior is a point at zero, so the SDs of the block are exactly zero"))
  noncentered <- .R2_source_fit(~ x + (1 | g), prior_list = list(tau = prior("spike", list(0))))
  expect_identical(attr(default, "model_syntax"), attr(noncentered, "model_syntax"))
  expect_identical(as.matrix(BayesTools:::.fit_to_posterior(default)),
                   as.matrix(BayesTools:::.fit_to_posterior(noncentered)))
  # a positive point with a mean-centered block, and a point at zero with a
  # noncentered block (SDs of zero)
  fit <- .R2_source_fit(~ x + (1 | g), prior_list = list(tau = prior("spike", list(0.7))), random = mean_centered)
  posterior <- as.matrix(BayesTools:::.fit_to_posterior(fit))
  eta <- posterior[, paste0("prior_par_eta_mu_R2_allocation[", 1:2, "]")]
  expect_equal(unname(posterior[, "mu__xREx__g_intercept"]), unname(0.7 * sqrt(eta[, 2] / rowSums(eta))), tolerance = 1e-12)
  fit <- .R2_source_fit(~ x + (1 | g), prior_list = list(tau = prior("spike", list(0))))
  posterior <- as.matrix(BayesTools:::.fit_to_posterior(fit))
  expect_identical(unname(posterior[, c("mu__xREx__g_intercept", "mu_x")]), matrix(0, nrow(posterior), 2))
})

test_that("a spike-and-slab source whose Bernoulli inclusion allows only the slab is a positive source", {

  skip_if_not_installed("rjags")
  slab_only <- prior_spike_and_slab(.R2_source_tau, prior_inclusion = prior("bernoulli", list(1)))
  fit <- .R2_source_fit(~ x + (1 | g), prior_list = list(tau = slab_only))
  expect_s3_class(fit, "BayesTools_fit")
  posterior <- as.matrix(BayesTools:::.fit_to_posterior(fit))
  expect_true(all(posterior[, "tau"] > 0))
  expect_true(all(posterior[, "tau_indicator"] == 1))
  # a Bernoulli inclusion that allows the spike keeps its atom at zero
  for(probability in c(0, 0.5)){
    expect_error(.R2_source_fit(~ x + (1 | g), prior_list = list(
      tau = prior_spike_and_slab(.R2_source_tau, prior_inclusion = prior("bernoulli", list(probability))))),
      "has a point mass \\(at 0\\)", class = "BayesTools_R2_source_unavailable")
  }
})

test_that("an init_range on the prior of the source sets the initial value of the source", {

  skip_if_not_installed("rjags")
  tau <- prior("normal", list(0, 1), list(0.15, 0.95))
  attr(tau, "init_range") <- c(0.452, 0.452)
  # the initial values that reach JAGS
  original <- BayesTools:::.bt_rjags_group
  started <- list()
  testthat::local_mocked_bindings(
    .bt_rjags_group = function(inits, ...){
      started[[length(started) + 1L]] <<- vapply(inits, `[[`, numeric(1), "tau")
      original(inits, ...)
    },
    .package = "BayesTools"
  )
  # a budget with a split, and a fixed-only budget
  for(case in list(list(formula = ~ x + (1 | g), budget = .R2_source_budget(random = R2_random()), random = prior_random()),
                   list(formula = ~ x, budget = .R2_source_budget(), random = NULL))){
    started <- list()
    fit <- .R2_source_fit(case$formula, budget = case$budget, random = case$random, prior_list = list(tau = tau),
                          chains = 2)
    expect_identical(started, list(c(0.452, 0.452)), info = deparse(case$formula))
    priors <- attr(fit, "prior_list")
    # the attribute stays on the prior of the model, not in the budget records
    expect_identical(attr(priors$tau, "init_range"), c(0.452, 0.452))
    expect_null(attr(priors$mu_x$variance_source$prior, "init_range"))
    posterior <- as.matrix(BayesTools:::.fit_to_posterior(fit))
    expect_true(all(posterior[, "tau"] >= 0.15 & posterior[, "tau"] <= 0.95))
  }
})

test_that("budgets of two formulas whose names concatenate alike keep their own records and sources", {

  skip_if_not_installed("rjags")
  # 'mu' with the budget 'a_B' and 'mu_a' with the budget 'B': both would be
  # 'mu_a_B'
  data <- .R2_source_data()
  data$z <- stats::rnorm(nrow(data))
  fit <- JAGS_fit(
    model_syntax = "model{ for(i in 1:N){ y[i] ~ dnorm(mu[i] + mu_a[i], 1) } }",
    data = list(y = data$y, N = nrow(data)),
    prior_list = list(tau = .R2_source_tau, eta = prior("gamma", list(2, 4))),
    formula_list = list(mu = ~ x, mu_a = ~ z), formula_data_list = list(mu = data, mu_a = data),
    formula_prior_list = list(
      mu   = list(intercept = prior("normal", list(0, 5)), a_B = prior_R2(total = parameter_source("tau"))),
      mu_a = list(intercept = prior("normal", list(0, 5)), B = prior_R2(total = parameter_source("eta")))),
    chains = 1, adapt = 100, burnin = 100, sample = 200, seed = 3, silent = TRUE)
  priors <- attr(fit, "prior_list")
  records <- BayesTools:::.bt_R2_budget_records(priors)
  expect_identical(names(records), c("mu/a_B", "mu_a/B"))
  expect_identical(lapply(records, function(record) c(record$parameter, record$name, record$source$name, names(record$terms))),
                   list(`mu/a_B` = c("mu", "a_B", "tau", "mu_x"), `mu_a/B` = c("mu_a", "B", "eta", "mu_a_z")))
  m_x <- mean((data$x - mean(data$x))^2)
  m_z <- mean((data$z - mean(data$z))^2)
  posterior <- as.matrix(BayesTools:::.fit_to_posterior(fit))
  expect_equal(unname(posterior[, "mu_x"]^2 * m_x), unname(posterior[, "tau"]^2), tolerance = 1e-12)
  expect_equal(unname(posterior[, "mu_a_z"]^2 * m_z), unname(posterior[, "eta"]^2), tolerance = 1e-12)
  # joint prior draws keep each budget's source
  draws <- BayesTools:::.generate_prior_sample_matrix(priors, 50L, seed = 4)
  expect_equal(unname(draws[, "mu_x"]^2 * m_x), unname(draws[, "tau"]^2), tolerance = 1e-12)
  expect_equal(unname(draws[, "mu_a_z"]^2 * m_z), unname(draws[, "eta"]^2), tolerance = 1e-12)
  expect_true(all(c("(mu) x", "(mu_a) z", "tau", "eta") %in% parameter_catalog(fit)$quantities$display_label))
})

test_that("each fixed part and random child carries its share of tau^2 on every draw", {

  skip_if_not_installed("rjags")
  data <- .R2_source_data()
  formula <- ~ x + f + diag(1 + x + f | g) + (1 | k)
  budget <- .R2_source_budget(random = R2_random(fixed_share = prior("beta", list(2, 2))))
  fit <- .R2_source_fit(formula, budget = budget)
  posterior <- as.matrix(BayesTools:::.fit_to_posterior(fit))
  compiled <- JAGS_formula(formula, "mu", data, .R2_source_priors(budget), prior_random = prior_random(),
                           formula_scale = list(x = TRUE))
  B <- posterior[, "tau"]^2
  weight <- function(node, index){
    eta <- posterior[, grep(paste0("^prior_par_eta_", node, "\\["), colnames(posterior)), drop = FALSE]
    eta[, index] / rowSums(eta)
  }
  units <- attr(compiled$prior_list$mu_R2_allocation, "R2_budget")$units
  expect_identical(units, c("x", "f", "random_intercept"))
  lambda <- posterior[, c("mu_R2_fixed_share_x", "mu_R2_fixed_share_f")]
  problems <- expectation_problems({
    for(block in c("g", "k")){
      random_term <- Filter(function(term) identical(term$block_name, block), compiled$formula_design$random_effects)[[1L]]
      Z <- compiled$data[[paste0("mu__xREx__", block, "_xRE_DATAx")]]
      # the monitored effective SD of each column: its SD node, without a
      # multiplier
      tau <- posterior[, random_term$sd_parameter_names, drop = FALSE]
      terms <- random_term$sd_leaves$leaf_terms_by_column
      children <- split(seq_along(terms), ifelse(terms == "intercept", "intercept", sub("[[{].*$", "", terms)))
      for(child in names(children)){
        columns <- children[[child]]
        variance <- as.numeric(tau[, columns, drop = FALSE]^2 %*% colMeans(Z[, columns, drop = FALSE]^2))
        unit <- if(child == "intercept") "random_intercept" else child
        expected <- B * weight("mu_R2_allocation", match(unit, units))
        if(unit %in% c("x", "f")) expected <- expected * (1 - lambda[, paste0("mu_R2_fixed_share_", unit)])
        if(unit == "random_intercept") expected <- expected * weight("mu_R2_children_random_intercept", match(block, c("g", "k")))
        expect_equal(variance, unname(expected), tolerance = 1e-12, info = paste(block, child))
      }
    }
    # the fixed parts: the signal variance of the monitored coefficients
    for(term in c("x", "f")){
      X <- as.matrix(compiled$data[[paste0("mu_data_", term)]])
      X <- sweep(X, 2, colMeans(X))
      beta <- posterior[, BayesTools:::.bt_R2_coefficient_names(compiled$prior_list[[paste0("mu_", term)]], paste0("mu_", term)),
                        drop = FALSE]
      signal <- rowSums((beta %*% crossprod(X) / nrow(X)) * beta)
      expect_equal(signal, unname(B * weight("mu_R2_allocation", match(term, units)) * lambda[, paste0("mu_R2_fixed_share_", term)]),
                   tolerance = 1e-12, info = term)
    }
  })
  expect_identical(problems, character())
})

test_that("fitted budgets with an external total report their shares and the source as a model parameter", {

  skip_if_not_installed("rjags")
  fit <- .R2_source_fit(~ x + (1 + x | g) + (1 | k))
  catalog <- parameter_catalog(fit)
  quantities <- catalog$quantities
  owned <- quantities[quantities$owner_type == "r2_budget", , drop = FALSE]
  expect_setequal(owned$display_label[owned$quantity %in% c("share", "fixed_share", "weight", "marginal", "total")], c(
    "(mu) R2[share: x]", "(mu) R2[share: random_intercept]", "(mu) R2[fixed share: x]",
    "(mu) R2[weight: random_intercept, g]", "(mu) R2[weight: random_intercept, k]"))
  expect_false(any(c("(mu) R2{total}", "(mu) R2{marginal}") %in% quantities$display_label))
  expect_identical(unique(owned$parent_quantity_id), "")
  tau <- quantities[quantities$canonical_name == "tau", , drop = FALSE]
  expect_identical(nrow(tau), 1L)
  expect_identical(tau$owner_type, "")
  expect_identical(tau$display_label, "tau")
  # the laws of the shares, fixed shares and weights; not those of the
  # coefficients and SDs
  for(alias in c("(mu) R2[share: x]", "(mu) R2[fixed share: x]", "(mu) R2[weight: random_intercept, k]")){
    density <- parameter_prior_density(fit, parameter_catalog_resolve(catalog, alias = alias))
    expect_false(is.null(density), info = alias)
  }
  for(alias in c("(mu) x", "(mu) g: sd(x)")){
    expect_error(parameter_prior_density(fit, parameter_catalog_resolve(catalog, alias = alias)),
                 class = "BayesTools_R2_density_unavailable", info = alias)
  }
  posterior <- as.matrix(BayesTools:::.fit_to_posterior(fit))
  draws_of <- function(alias) as.numeric(as.matrix(parameter_draws(fit, parameter_catalog_resolve(catalog, alias = alias))))
  eta <- posterior[, paste0("prior_par_eta_mu_R2_allocation[", 1:2, "]")]
  expect_equal(draws_of("(mu) R2[share: x]"), unname(eta[, 1] / rowSums(eta)), tolerance = 1e-12)
  # the owned SDs on the original scale of the standardized slope
  data <- .R2_source_data()
  expect_equal(draws_of("(mu) g: sd(x)"), unname(posterior[, "mu__xREx__g_x"]) / stats::sd(data$x), tolerance = 1e-12)
  table <- runjags_estimates_table(fit)
  expect_true(all(c("(mu) R2[share: x]", "(mu) R2[share: random_intercept]", "(mu) R2[fixed share: x]",
                    "(mu) R2[weight: random_intercept, g]", "(mu) R2[weight: random_intercept, k]",
                    "tau", "(mu) g: sd(x)", "(mu) k: sd(intercept)") %in% rownames(table)))
  expect_false(any(grepl("R2\\{|allocation|children", rownames(table))))
  # the coefficient laws are unavailable; prior draws use the prior of the
  # source that the fit recorded
  priors <- attr(fit, "prior_list")
  expect_identical(priors$mu_x$variance_source$prior, .R2_source_tau)
  expect_error(mpdf(priors$mu_x, 0.1), class = "BayesTools_R2_density_unavailable")
  expect_error(mean(priors$mu_x), class = "BayesTools_R2_density_unavailable")
  expect_length(rng(priors$mu_x, 10), 10)
  # before a fit records the prior of the source, prior draws are unavailable
  compiled <- JAGS_formula(~ x, "mu", data, .R2_source_priors(.R2_source_budget()))
  expect_error(rng(compiled$prior_list$mu_x, 10), class = "BayesTools_R2_source_unavailable")
  relationships <- parameter_relationships(fit)
  totals <- relationships[relationships$relation == "budget_total", , drop = FALSE]
  expect_identical(nrow(totals), 1L)
  expect_identical(totals$source_id, tau$quantity_id)
  expect_false("residual_sd" %in% relationships$relation[relationships$allocation == "R2"])
})

test_that("joint prior draws share the draws of the source", {

  data <- .R2_source_data()
  compiled <- JAGS_formula(~ x + (1 | g), "mu", data, .R2_source_priors(), prior_random = prior_random(),
                           formula_scale = list(x = TRUE))
  priors <- c(compiled$prior_list, list(tau = .R2_source_tau))
  draws <- BayesTools:::.generate_prior_sample_matrix(priors, 50L, seed = 4)
  eta <- draws[, paste0("prior_par_eta_mu_R2_allocation[", 1:2, "]")]
  z <- draws[, "prior_par_z_mu_x"]
  map <- compiled$prior_list$mu_x$map[1, 1]
  expect_equal(unname(draws[, "mu_x"]), unname(draws[, "tau"] * sqrt(eta[, 1] / rowSums(eta)) * map * sign(z)),
               tolerance = 1e-12)
  expect_true(all(draws[, "tau"] >= 0))
})

# The bridge-sampling estimates are compared with the log marginal likelihood
# integrated independently: the intercept (N(0, 1.3^2)) and the random effects
# analytically (a Gaussian), the two directions of the coefficient with
# probability 1/2 each, and the share and tau by quadrature. Over 12 seeds of
# fits of 2 chains of 2000 draws, the estimates erred by SDs of 0.021
# (conditional) and 0.017 (marginal) with a continuous source and at most
# 0.007 with a point source; the tolerances are about five of these SDs, and
# far below the errors of a wrong prior normalization or variance (log 2 =
# 0.69 for the half-normal prior of tau, for example).
test_that("bridge sampling of a budget with an external total agrees with the integrated likelihood", {

  skip_if_not_installed("rjags")
  skip_if_not_installed("bridgesampling")
  # a meta-analysis: eight studies with known sampling variances, a moderator,
  # and a random intercept per study; the budget divides tau^2 between them
  data <- data.frame(x = c(-1.6, -0.9, -0.35, -0.15, 0.2, 0.5, 0.9, 1.4),
                     y = c(-0.8, 0.2, -0.34, 0.57, -0.18, 0.83, 0.67, 1.22),
                     v = c(0.11, 0.26, 0.14, 0.3, 0.18, 0.22, 0.09, 0.27), study = factor(1:8))
  data$x <- as.numeric(scale(data$x))
  likelihood <- function(tau, phi){
    covariance <- diag(data$v + tau^2 * (1 - phi)) + 1.3^2
    mean <- tau * sqrt(phi / mean(data$x^2)) * data$x
    (exp(.R2_source_log_normal(data$y, mean, covariance)) + exp(.R2_source_log_normal(data$y, -mean, covariance))) / 2
  }
  quadrature <- function(f, lower, upper){
    stats::integrate(Vectorize(f), lower, upper, subdivisions = 200L, rel.tol = 1e-9, abs.tol = 1e-12)$value
  }
  # tau ~ half-normal(0.7) (truncated at 12 SDs), the share phi of x ~ U(0, 1)
  reference <- log(quadrature(function(tau){
    2 * stats::dnorm(tau, 0, 0.7) * quadrature(function(phi) likelihood(tau, phi), 0, 1)
  }, 0, 8.4))
  fit <- .R2_source_known_variance_fit(~ x + (1 | study), data, .R2_source_budget(random = R2_random()),
                                       list(tau = prior("normal", list(0, 0.7), list(0, Inf))))
  estimates <- .R2_source_bridge_pair(fit, data, "study")
  expect_lt(max(abs(estimates - reference)), 0.1)
})

test_that("a point source is a constant of the model and of bridge sampling", {

  skip_if_not_installed("rjags")
  skip_if_not_installed("bridgesampling")
  # a fixed and random slope with a fixed share of 0.37 and tau = 0.65
  data <- data.frame(x = as.numeric(scale(c(-1, 0.2, -0.4, 0.8, -0.2, 1, 0.5))),
                     y = c(-0.14, -0.25, -0.2, 1.2, -0.12, 0.57, 0.33), v = rep(1.4^2, 7),
                     g = factor(c(1, 1, 2, 2, 2, 3, 3)))
  m <- mean(data$x^2)
  fit <- .R2_source_known_variance_fit(~ x + (0 + x | g), data,
    .R2_source_budget(random = R2_random(fixed_share = prior("spike", list(0.37)))), list(tau = prior("spike", list(0.65))))
  posterior <- as.matrix(BayesTools:::.fit_to_posterior(fit))
  expect_equal(unname(abs(posterior[, "mu_x"])), rep(0.65 * sqrt(0.37 / m), nrow(posterior)), tolerance = 1e-12)
  expect_equal(unname(posterior[, "mu__xREx__g_x"]), rep(0.65 * sqrt(0.63 / m), nrow(posterior)), tolerance = 1e-12)
  # the integrated likelihood: the intercept and the random slopes
  # analytically, the two directions of the coefficient
  covariance <- diag(data$v) + 1.3^2 + 0.65^2 * 0.63 * outer(data$x, data$x) * outer(data$g, data$g, "==") / m
  mean <- 0.65 * sqrt(0.37 / m) * data$x
  reference <- log((exp(.R2_source_log_normal(data$y, mean, covariance)) +
                    exp(.R2_source_log_normal(data$y, -mean, covariance))) / 2)
  estimates <- .R2_source_bridge_pair(fit, data, "g")
  expect_lt(max(abs(estimates - reference)), 0.05)
})

test_that("sources with positive-support priors and continuous mixtures are accepted", {

  skip_if_not_installed("rjags")
  sources <- list(
    gamma     = prior("gamma", list(2, 4)),
    invgamma  = prior("invgamma", list(2, 1)),
    lognormal = prior("lognormal", list(-1, 0.5)),
    mixture   = prior_mixture(list(.R2_source_tau, prior("gamma", list(2, 4))))
  )
  for(name in names(sources)){
    fit <- .R2_source_fit(~ x + (1 | g), prior_list = list(tau = sources[[name]]), sample = 100)
    posterior <- as.matrix(BayesTools:::.fit_to_posterior(fit))
    eta <- posterior[, paste0("prior_par_eta_mu_R2_allocation[", 1:2, "]")]
    expect_equal(unname(posterior[, "mu__xREx__g_intercept"]), unname(posterior[, "tau"] * sqrt(eta[, 2] / rowSums(eta))),
                 tolerance = 1e-12, info = name)
  }
  # a continuous mixture source: rng() of a coefficient draws the source from
  # its mixture; joint prior draws and bridge sampling remain unavailable
  priors <- attr(fit, "prior_list")
  set.seed(5)
  draws <- rng(priors$mu_x, 2000)
  expect_true(all(is.finite(draws)))
  set.seed(5)
  tau <- rng(sources$mixture, 2000)
  # with one unit, |mu_x| = tau times the map of x
  fit_x <- .R2_source_fit(~ x, budget = .R2_source_budget(), random = NULL, prior_list = list(tau = sources$mixture),
                          sample = 100)
  set.seed(5)
  expect_equal(abs(as.numeric(rng(attr(fit_x, "prior_list")$mu_x, 2000))),
               as.numeric(tau) * abs(attr(fit_x, "prior_list")$mu_x$map[1, 1]), tolerance = 1e-12)
  expect_error(BayesTools:::.generate_prior_sample_matrix(priors, 10L, seed = 1), "with a mixture prior are unavailable",
               class = "BayesTools_R2_source_unavailable")
  data <- .R2_source_data()
  expect_error(JAGS_bridgesampling(fit, log_posterior = function(parameters, data){
    sum(stats::dnorm(data$y, parameters[["mu"]], 1, log = TRUE))
  }, data = list(y = data$y), seed = 1), "mixture priors is not implemented")
})

test_that("the source of a budget without prior-list entries is its budget_total relationship", {

  skip_if_not_installed("rjags")
  # one random-intercept unit with one child: the SD is tau
  fit <- .R2_source_fit(~ 1 + (1 | g), sample = 100, formula_scale = NULL)
  posterior <- as.matrix(BayesTools:::.fit_to_posterior(fit))
  expect_identical(unname(posterior[, "mu__xREx__g_intercept"]), unname(posterior[, "tau"]))
  quantities <- parameter_catalog(fit)$quantities
  relationships <- parameter_relationships(fit)
  totals <- relationships[relationships$relation == "budget_total", , drop = FALSE]
  expect_identical(nrow(totals), 1L)
  expect_identical(totals$source_id, quantities$quantity_id[quantities$canonical_name == "tau"])
  expect_identical(c(totals$consumer_type, totals$formula_parameter, totals$allocation), c("allocation", "mu", "R2"))
})
