skip_if_not_test_profile("unit")

# R-squared budgets that own the random effects of their formula
# (R/priors-R2-random.R): the split interface and its refusals, the second
# moments of the random children, the per-draw variance identity, the declared
# total for orthogonal designs, the catalog quantities, and the SD evaluators.

# An unbalanced design: six groups of unequal sizes, a three-level factor
# with unequal cell counts, a continuous predictor, and a second grouping.
.R2_random_data <- function(){

  set.seed(17)
  sizes <- c(3, 5, 6, 8, 9, 11)
  data <- data.frame(g = factor(rep(seq_along(sizes), sizes)))
  n <- nrow(data)
  data$f <- factor(c("a", "b", "c")[c(rep(1, 9), rep(2, 13), rep(3, n - 22))][sample.int(n)])
  data$x <- stats::rnorm(n)
  data$z <- stats::rnorm(n, 1)
  data$k <- factor(rep(1:3, length.out = n))
  data
}

.R2_random_compile <- function(formula, budget = prior_R2(random = R2_random()), data = .R2_random_data(),
                               random = prior_random(), ...){

  JAGS_formula(formula, "mu", data, list(intercept = prior("normal", list(0, 1)), R2 = budget),
               prior_random = random, ...)
}

# The block of a compiled formula and its exported design columns.
.R2_random_block <- function(result, block){

  random_term <- Filter(function(term) identical(term$block_name, block), result$formula_design$random_effects)[[1L]]
  list(term = random_term, data = result$data[[paste0("mu__xREx__", block, "_xRE_DATAx")]])
}

# Prior draws of the budget coordinates with a residual SD, and the SD
# parameters of the owned blocks evaluated from them by their nodes.
.R2_random_prior_draws <- function(result, n = 200L, seed = 5){

  draws <- .generate_prior_sample_matrix(result$prior_list, n, seed = seed)
  draws <- cbind(draws, sigma = stats::runif(n, 0.5, 2))
  nodes <- Filter(function(node) identical(node$family, "R2_random_sd"),
                  .bt_deterministic_nodes(result$prior_list, result$formula_design))
  lookup <- .bt_deterministic_lookup(draws, result$prior_list)
  values <- do.call(cbind, lapply(nodes, .bt_deterministic_node_evaluate, lookup = lookup))
  cbind(draws, values)
}

# The normalized weight 'index' of the gamma coordinates of 'node' in 'draws'.
.R2_random_weight <- function(draws, node, index){

  eta <- draws[, grep(paste0("^prior_par_eta_", node, "\\["), colnames(draws)), drop = FALSE]
  eta[, index] / rowSums(eta)
}

test_that("R2_random() validates the fixed shares and weights", {

  split <- R2_random()
  expect_s3_class(split, "R2_random")
  expect_identical(split$fixed_share$common$distribution, "beta")
  expect_output(print(split), "fixed share: Beta(1, 1) for every term with random slopes", fixed = TRUE)
  split <- R2_random(fixed_share = list(x = prior("spike", list(1)), f = prior("beta", list(2, 3))), weights = c(g = 2, k = 1))
  expect_identical(names(split$fixed_share$terms), c("x", "f"))
  expect_identical(split$weights, c(g = 2, k = 1))
  expect_error(R2_random(fixed_share = prior("normal", list(0, 1))), class = "BayesTools_R2_invalid")
  expect_error(R2_random(fixed_share = prior("spike", list(1.5))), "a point in [0, 1]", fixed = TRUE,
               class = "BayesTools_R2_invalid")
  expect_error(R2_random(fixed_share = prior("beta", list(1, 1), list(0, 0.5))), class = "BayesTools_R2_invalid")
  expect_error(R2_random(fixed_share = list(random_intercept = prior("beta", list(1, 1)))),
               "no fixed part", class = "BayesTools_R2_invalid")
  expect_error(R2_random(weights = c(1, 2)), class = "BayesTools_R2_invalid")
  expect_error(R2_random(weights = c(g = 0)), class = "BayesTools_R2_invalid")
  expect_error(R2_random(weights = c(g = 1, g = 2)), class = "BayesTools_R2_invalid")

  budget <- prior_R2(random = R2_random())
  expect_s3_class(budget$random, "R2_random")
  expect_output(print(budget), "coefficients and random-effect SDs in units of 'sigma'", fixed = TRUE)
  # a budget without a split is the same object as before
  expect_false("random" %in% names(prior_R2()))
  expect_error(prior_R2(random = list()), class = "BayesTools_R2_invalid")
})

test_that("a fixed share cannot declare a range of initial values", {

  # the fixed share is bound into the budget, like its total; an 'init_range'
  # attribute would otherwise be dropped without notice
  share <- prior("beta", list(1, 1))
  attr(share, "init_range") <- c(0.4, 0.6)
  for(fixed_share in list(share, list(x = share), list(x = prior("beta", list(2, 2)), z = share))){
    condition <- tryCatch(R2_random(fixed_share = fixed_share), error = identity)
    expect_s3_class(condition, "BayesTools_init_range_invalid")
    expect_identical(condition$reason, "scope")
    expect_identical(condition$init_range, c(0.4, 0.6))
  }
  expect_s3_class(R2_random(fixed_share = list(x = prior("beta", list(2, 2)))), "R2_random")
})

test_that("a split refuses gates, dilution, kernels and other conventions", {

  refused <- list(
    list(inclusion = prior("spike", list(0.5))),
    list(dilution = 1),
    list(total = prior_spike_and_slab(prior("beta", list(1, 1)), prior_inclusion = prior("spike", list(0.5)))),
    list(model = R2_model(law = "normal")),
    list(model = R2_model(law = "laplace")),
    list(model = R2_model(convention = "linked")),
    list(model = R2_model(convention = "conditioning")),
    list(model = R2_model(concentration = "fixed_total"))
  )
  for(arguments in refused){
    expect_error(do.call(prior_R2, c(arguments, list(random = R2_random()))),
                 class = "BayesTools_R2_random_unavailable")
  }
})

test_that("formulas with random effects refuse unsupported owners and blocks", {

  sd_prior <- prior("normal", list(0, 1), list(0, Inf))
  # a budget without a split keeps the refusal of budgets with random effects
  expect_error(.R2_random_compile(~ x + (1 | g), budget = prior_R2()), "has no 'random'",
               class = "BayesTools_R2_unavailable")
  expect_error(JAGS_formula(~ x + z + (1 | g), "mu", .R2_random_data(), list(intercept = prior("normal", list(0, 1)),
    a = prior_R2(terms = "x", random = R2_random()), b = prior_R2(terms = "z", random = R2_random())),
    prior_random = prior_random()), "Only one R-squared budget", class = "BayesTools_R2_random_unavailable")
  refusals <- list(
    list(~ x + cs(f | g)),
    list(~ x + ar1(f | g)),
    list(~ x + id(1 + x | g)),
    list(~ x + diag(1 + x | g, hom = TRUE)),
    list(~ x + (1 | g), prior_random(sd = sd_prior)),
    list(~ x + (1 | g), prior_random(g = random_block(sd = sd_prior))),
    list(~ x + (1 | g), prior_random(g = random_block(covariance = random_covariance(sd = sd_prior)))),
    list(~ x + (1 + x | g), prior_random(g = random_block(terms = list(x = sd_prior), sd = sd_prior))),
    list(~ x + (1 | g), prior_random(g = random_block(sd = structure(sd_prior, multiply_by = "sigma")))),
    list(~ x + (1 | g), prior_random(parameterization = "centered")),
    list(~ x + (1 | g), prior_random(g = random_block(parameterization = "centered"))),
    list(~ x + (1 | g) + (1 | k), prior_random(random_variance_allocation(name = "total",
      terms = c(g = "g", k = "k"), sd = sd_prior)))
  )
  for(case in refusals){
    expect_error(.R2_random_compile(case[[1L]], random = if(length(case) > 1L) case[[2L]] else prior_random()),
                 class = "BayesTools_R2_random_unavailable")
  }
  # a known between-group covariance
  data <- .R2_random_data()
  K <- diag(nlevels(data$g)) + 0.2
  dimnames(K) <- list(levels(data$g), levels(data$g))
  formula <- random_effects_formula(~ (1 | g), group_covariance = random_group_covariance(K, scale = "none"))
  expect_error(.R2_random_compile(formula, data = data), "known between-group covariance",
               class = "BayesTools_R2_random_unavailable")
  # a random slope of a term outside the budget
  expect_error(JAGS_formula(~ x + z + (1 + z | g), "mu", data, list(intercept = prior("normal", list(0, 1)),
    z = prior("normal", list(0, 1)), R2 = prior_R2(random = R2_random())), prior_random = prior_random()),
    "not a term of the R-squared budget", class = "BayesTools_R2_random_unavailable")
  # a random slope whose columns have no second moment
  data$w <- 0
  expect_error(.R2_random_compile(~ x + (1 + w | g), data = data), "second moment is zero",
               class = "BayesTools_R2_invalid")
  # a mean-centered block whose SD can be exactly zero
  expect_error(.R2_random_compile(~ x + (1 + x | g), budget = prior_R2(random = R2_random(
    fixed_share = prior("spike", list(1)))), random = prior_random(g = random_block(parameterization = "mean_centered"))),
    "fixed at one", class = "BayesTools_R2_random_unavailable")
  # names of the split that do not match the formula
  expect_error(.R2_random_compile(~ x + (1 | g), budget = prior_R2(random = R2_random(weights = c(h = 1)))),
               "must name every random-effect block", class = "BayesTools_R2_invalid")
  expect_error(.R2_random_compile(~ x + (1 + x | g), budget = prior_R2(random = R2_random(
    fixed_share = list(q = prior("beta", list(1, 1)))))), "not terms of the budget", class = "BayesTools_R2_invalid")
  expect_error(.R2_random_compile(~ x + (1 | g), budget = prior_R2(allocation = R2_dirichlet(c(x = 1)), random = R2_random())),
               "must be named by the units", class = "BayesTools_R2_invalid")
})

test_that("terms cannot take the labels that a split reserves or the names of its nodes", {

  data <- .R2_random_data()
  data$random_intercept <- data$x
  data$intercept <- data$z
  data$R2_marginal <- data$z
  # a slope named like the random-intercept unit, in the block of an
  # intercept, in another block, and without any random intercept; a slope
  # named like the random intercept of its block
  formulas <- list(~ x + (1 + random_intercept | g), ~ x + (1 | g) + (0 + random_intercept | k),
                   ~ x + (0 + random_intercept | g), ~ x + (1 + intercept | g), ~ x + (1 | g) + (0 + intercept | k),
                   # the marginal R-squared of the budget, as a random slope
                   ~ x + (1 + R2_marginal | g), ~ x + (1 | g) + (0 + R2_marginal | k))
  for(formula in formulas){
    expect_error(.R2_random_compile(formula, data = data), "reserves for its random-effect split",
                 class = "BayesTools_R2_invalid")
  }
  # the same labels as fixed-effect terms, in every role, before the formula's
  # generic check of labels that contain 'intercept'
  for(formula in list(~ x + R2_marginal + (1 | g), ~ x + random_intercept + (0 + x | g))){
    expect_error(.R2_random_compile(formula, data = data), "reserves for its random-effect split",
                 class = "BayesTools_R2_invalid")
  }
  expect_error(.R2_random_compile(~ x + R2_marginal + (1 | g), data = data,
    budget = prior_R2(terms = "x", random = R2_random())), "reserves for its random-effect split",
    class = "BayesTools_R2_invalid")
  # fixed-effect terms named like the nodes that the split generates: the
  # children weights of two random intercepts and the fixed share of 'x'
  data$R2_children_random_intercept <- data$z
  data$R2_fixed_share_x <- data$z
  for(formula in list(~ x + R2_children_random_intercept + (1 | g) + (1 | k),
                      ~ x + R2_fixed_share_x + (1 + x | g))){
    expect_error(.R2_random_compile(formula, data = data), "is named like a node",
                 class = "BayesTools_R2_invalid")
  }
  # without the node (one random intercept) the formula's generic check of
  # 'intercept' labels remains
  condition <- tryCatch(.R2_random_compile(~ x + R2_children_random_intercept + (1 | g), data = data),
                        error = identity)
  expect_identical(class(condition), c("simpleError", "error", "condition"))
  # the random-intercept unit has an internal key, and its public label
  result <- .R2_random_compile(~ x + (1 + x | g) + (1 | k))
  split <- attr(result$prior_list$mu_R2, "R2_budget")$random
  expect_identical(names(split$records), c("(random intercept)", "x"))
  expect_identical(split$records[["(random intercept)"]]$label, "random_intercept")
  expect_identical(split$units, c("x", "random_intercept"))
})

test_that("named concentrations of a split must name its units in every formula", {

  data <- .R2_random_data()
  bogus <- prior_R2(allocation = R2_dirichlet(c(x = 2, bogus = 3)), random = R2_random())
  # no random units: the slope of x is a child of x
  expect_error(.R2_random_compile(~ x + (0 + x | g), budget = bogus), "must be named by the units",
               class = "BayesTools_R2_invalid")
  # a formula without random effects
  expect_error(JAGS_formula(~ x, "mu", data, list(intercept = prior("normal", list(0, 1)), R2 = bogus)),
               "must be named by the units", class = "BayesTools_R2_invalid")
  # a formula without random effects whose every term is excluded
  expect_error(JAGS_formula(~ x, "mu", data, list(intercept = prior("normal", list(0, 1)), R2 = bogus,
                                                  x = prior("spike", list(0)))),
               "must be named by the units", class = "BayesTools_R2_invalid")
  expect_error(JAGS_formula(~ x, "mu", data, list(intercept = prior("normal", list(0, 1)), x = prior("spike", list(0)),
    R2 = prior_R2(terms = c("x", "z"), allocation = R2_dirichlet(c(x = 2, z = 1, bogus = 3)), random = R2_random()))),
    "must be named by the units", class = "BayesTools_R2_invalid")
  # declared terms that the formula lacks or excludes are valid names whose
  # concentrations are unused, with or without random effects (under
  # gate_action = "redistribute"; "remove" refuses absent terms of a split)
  declared <- prior_R2(terms = c("x", "z"), allocation = R2_dirichlet(c(z = 3, random_intercept = 4, x = 2)),
                       gate_action = "redistribute", random = R2_random())
  result <- .R2_random_compile(~ x + (1 | g), budget = declared)
  expect_identical(attr(result$prior_list$mu_R2_allocation, "R2_budget")$units, c("x", "random_intercept"))
  expect_identical(result$prior_list$mu_R2_allocation$parameters$alpha, c(2, 4))
  result <- JAGS_formula(~ x + z + (1 | g), "mu", data, list(intercept = prior("normal", list(0, 1)),
    z = prior("spike", list(0)), R2 = prior_R2(allocation = R2_dirichlet(c(x = 2, z = 3, random_intercept = 4)),
                                                gate_action = "redistribute", random = R2_random())), prior_random = prior_random())
  expect_identical(result$prior_list$mu_R2_allocation$parameters$alpha, c(2, 4))
  result <- JAGS_formula(~ x, "mu", data, list(intercept = prior("normal", list(0, 1)), R2 = prior_R2(
    terms = c("x", "z"), allocation = R2_dirichlet(c(z = 3, x = 2)), gate_action = "redistribute", random = R2_random())))
  expect_null(result$prior_list$mu_R2_allocation)
  # names that match the units are matched by name
  result <- .R2_random_compile(~ x + z + (0 + x | g), budget = prior_R2(allocation = R2_dirichlet(c(z = 1, x = 2)),
                                                                        random = R2_random()))
  expect_identical(result$prior_list$mu_R2_allocation$parameters$alpha, c(2, 1))
  result <- JAGS_formula(~ x + z, "mu", data, list(intercept = prior("normal", list(0, 1)),
    R2 = prior_R2(allocation = R2_dirichlet(c(z = 1, x = 2)), random = R2_random())))
  expect_identical(result$prior_list$mu_R2_allocation$parameters$alpha, c(2, 1))
})

test_that("the names that a split adds to a model cannot clash with its other names", {

  skip_if_not_installed("rjags")
  data <- .R2_random_data()
  data$y <- stats::rnorm(nrow(data))
  data$y_R2_marginal <- data$z
  fit <- function(prior_list = list(), formula_list = list(mu = ~ x + (1 + x | g) + (1 + x | k)),
                  formula_prior_list = list(mu = list(intercept = prior("normal", list(0, 1)),
                                                      R2 = prior_R2(random = R2_random()))),
                  add_parameters = NULL, random = prior_random()){
    JAGS_fit(model_syntax = "model{ for(i in 1:N){ y[i] ~ dnorm(mu[i], 1) } }",
      data = list(y = data$y, N = nrow(data)), prior_list = prior_list,
      formula_list = formula_list, formula_data_list = lapply(formula_list, function(formula) data),
      formula_prior_list = formula_prior_list,
      formula_random_prior_list = lapply(formula_list, function(formula) random),
      add_parameters = add_parameters, chains = 1, adapt = 50, burnin = 50, sample = 100, silent = TRUE)
  }
  normal <- prior("normal", list(0, 1))
  # model priors named like the marginal R-squared, a fixed share, a
  # children weight, its Gamma coordinates (also as the root of an indexed
  # entry), and an owned SD
  clashes <- c("mu_R2_marginal", "mu_R2_fixed_share_x", "mu_R2_children_x", "prior_par_eta_mu_R2_children_x",
               "prior_par_eta_mu_R2_children_x[2]", "mu__xREx__g_x", "mu__xREx__k_intercept")
  for(name in clashes){
    expect_error(fit(stats::setNames(list(normal), name)), "use the same name", class = "BayesTools_R2_invalid",
                 info = name)
  }
  # the marginal R-squared monitored as another parameter of the model
  expect_error(fit(add_parameters = "mu_R2_marginal"), "'add_parameters' use the same name 'mu_R2_marginal'",
               class = "BayesTools_R2_invalid")
  # a name of the user also carries the class of the generated-node check
  for(case in list(list(prior_list = list(mu_R2_fixed_share_x = normal), name = "mu_R2_fixed_share_x",
                        source = "prior_list"),
                   list(prior_list = list(`prior_par_eta_mu_R2_children_x[2]` = normal),
                        name = "prior_par_eta_mu_R2_children_x[2]", source = "prior_list"),
                   list(add_parameters = "mu_R2_marginal", name = "mu_R2_marginal", source = "add_parameters"))){
    condition <- tryCatch(fit(prior_list = if(is.null(case$prior_list)) list() else case$prior_list,
                              add_parameters = case$add_parameters), error = identity)
    expect_s3_class(condition, "BayesTools_R2_invalid")
    expect_s3_class(condition, "BayesTools_generated_node_name")
    expect_identical(condition$name, case$name)
    expect_identical(condition$source, case$source)
    expect_match(condition$owner, "the R-squared budget 'R2' of formula parameter 'mu'", fixed = TRUE)
  }
  # a coefficient of another formula named like the marginal R-squared
  expect_error(fit(formula_list = list(mu_y = ~ 1 + (1 | g), mu = ~ y_R2_marginal),
    formula_prior_list = list(mu_y = list(intercept = normal, R2 = prior_R2(random = R2_random())),
                              mu = list(intercept = normal, y_R2_marginal = normal))),
    "use the same name 'mu_y_R2_marginal'", class = "BayesTools_R2_invalid")
  # the SD names of a block without a budget keep the generic node check
  condition <- tryCatch(fit(list(mu__xREx__g_x = normal), formula_prior_list = list(mu = list(
    intercept = normal, x = normal)), random = prior_random(sd = prior("normal", list(0, 1), list(0, Inf)))),
    error = identity)
  expect_match(conditionMessage(condition), "define the same JAGS node 'mu__xREx__g_x'", fixed = TRUE)
  expect_false(inherits(condition, "BayesTools_R2_condition"))
})

test_that("the marginal R-squared of a split is no JAGS node, so the model may use its name", {

  captured <- NULL
  testthat::local_mocked_bindings(
    .bt_rjags_fit = function(...){
      captured <<- list(...)
      stop("mocked backend", call. = FALSE)
    },
    .package = "BayesTools"
  )
  testthat::local_mocked_bindings(
    .JAGS_require_packages = function(...) invisible(NULL),
    .JAGS_load_modules = function(...) invisible(NULL),
    .package = "BayesTools"
  )
  data <- .R2_random_data()
  y <- stats::rnorm(nrow(data))
  normal <- prior("normal", list(0, 1))
  fit <- function(model_syntax, model_data = list()){
    captured <<- NULL
    JAGS_fit(model_syntax, data = c(list(y = y, N = nrow(data)), model_data),
      formula_list = list(mu = ~ x + (1 + x | g)), formula_data_list = list(mu = data),
      formula_prior_list = list(mu = list(intercept = normal, R2 = prior_R2(random = R2_random()))),
      formula_random_prior_list = list(mu = prior_random()),
      chains = 1, adapt = 50, burnin = 50, sample = 100, seed = 1, silent = TRUE)
  }
  # 'mu_R2_marginal' as model data and as a deterministic node of the syntax
  # (the mocked backend fails, and JAGS_fit() returns)
  fit("model{ for(i in 1:N){ y[i] ~ dnorm(mu[i], mu_R2_marginal) } }", list(mu_R2_marginal = 2))
  expect_identical(captured$data$mu_R2_marginal, 2)
  fit("model{ mu_R2_marginal = 2\n for(i in 1:N){ y[i] ~ dnorm(mu[i], mu_R2_marginal) } }")
  expect_false(is.null(captured))
  # the internal nodes of the split are still reserved names; its shares are
  # entries of the formula's prior list, whose definitions JAGS decides
  expect_error(fit("model{ for(i in 1:N){ y[i] ~ dnorm(mu[i], 1) } }", list(mu__xREx__g_x = matrix(0.5, 4L, 1L))),
               class = "BayesTools_generated_node_name")
  fit("model{ for(i in 1:N){ y[i] ~ dnorm(mu[i], 1) } }", list(mu_R2_fixed_share_x = 0.5))
  expect_identical(captured$data$mu_R2_fixed_share_x, 0.5)
})

test_that("a constant predictor of an owned block that cannot be standardized carries the budget's condition", {

  data <- .R2_random_data()
  data$w <- 0
  expect_error(.R2_random_compile(~ x + (0 + w | g), data = data, formula_scale = list(w = TRUE)),
               "Cannot standardize predictor 'w'", class = "BayesTools_R2_invalid")
  # without a budget the standardization error is unchanged
  condition <- tryCatch(JAGS_formula(~ x + (0 + w | g), "mu", data,
    list(intercept = prior("normal", list(0, 1)), x = prior("normal", list(0, 1))),
    prior_random = prior_random(sd = prior("normal", list(0, 1), list(0, Inf))), formula_scale = list(w = TRUE)),
    error = identity)
  expect_identical(class(condition), c("simpleError", "error", "condition"))
  expect_match(conditionMessage(condition), "Cannot standardize predictor 'w'", fixed = TRUE)
})

test_that("the budget allocates over its terms, the random intercept and slopes without a fixed part", {

  result <- .R2_random_compile(~ x + f + (1 + x | g) + (1 + z | k), formula_scale = list(x = TRUE),
    budget = prior_R2(allocation = R2_dirichlet(c(x = 1, f = 2, random_intercept = 0.5, z = 3)),
                      random = R2_random(fixed_share = prior("beta", list(2, 3)), weights = c(g = 4, k = 1))))
  priors <- result$prior_list
  expect_identical(attr(priors$mu_R2_allocation, "R2_budget")$units, c("x", "f", "random_intercept", "z"))
  expect_identical(priors$mu_R2_allocation$parameters$alpha, c(1, 2, 0.5, 3))
  # a fixed share for the term with random children, Dirichlet weights for
  # the units with several children
  expect_identical(priors$mu_R2_fixed_share_x$parameters, list(alpha = 2, beta = 3))
  expect_identical(priors$mu_R2_children_random_intercept$parameters$alpha, c(4, 1))
  expect_null(priors$mu_R2_fixed_share_f)
  expect_null(priors$mu_R2_children_x)
  expect_identical(priors$mu_x$fixed_share_name, "mu_R2_fixed_share_x")
  expect_null(priors$mu_f$fixed_share_name)
  # every owned SD is a deterministic node in residual-SD units
  syntax <- result$formula_syntax
  expect_match(syntax, "mu__xREx__g_x <- sqrt(mu_R2 / (1 - mu_R2) * mu_R2_allocation[1] * (1 - mu_R2_fixed_share_x) / ", fixed = TRUE)
  expect_match(syntax, "mu__xREx__k_z <- sqrt(mu_R2 / (1 - mu_R2) * mu_R2_allocation[4] / ", fixed = TRUE)
  expect_match(syntax, "mu__xREx__k_intercept <- sqrt(mu_R2 / (1 - mu_R2) * mu_R2_allocation[3] * mu_R2_children_random_intercept[2] / 1)", fixed = TRUE)
  expect_match(syntax, "mu__xREx__g_xRE_STDx[2] = sigma * mu__xREx__g_x", fixed = TRUE)
  expect_match(JAGS_add_priors("model{}", priors), "mu_x <- sqrt(mu_R2 / (1 - mu_R2) * mu_R2_allocation[1] * mu_R2_fixed_share_x)", fixed = TRUE)
  expect_true(all(c("mu__xREx__g_intercept", "mu__xREx__g_x", "mu__xREx__k_z") %in% result$add_parameters))

  # a formula whose fixed part has no budget term: the random units alone
  result <- .R2_random_compile(~ 1 + (1 | g))
  expect_match(result$formula_syntax, "mu__xREx__g_intercept <- sqrt(mu_R2 / (1 - mu_R2) / 1)", fixed = TRUE)
  # a budget term excluded by a point at zero keeps its slope as a unit without a fixed part
  data <- .R2_random_data()
  result <- JAGS_formula(~ x + z + (1 + z | g), "mu", data, list(intercept = prior("normal", list(0, 1)),
    z = prior("spike", list(0)), R2 = prior_R2(random = R2_random())), prior_random = prior_random())
  expect_identical(attr(result$prior_list$mu_R2_allocation, "R2_budget")$units, c("x", "random_intercept", "z"))
  expect_null(result$prior_list$mu_R2_fixed_share_z)
  # binomial models: a numeric latent residual SD
  result <- .R2_random_compile(~ x + (1 | g), budget = prior_R2(random = R2_random(), model = R2_model(sigma = pi / sqrt(3))))
  expect_match(result$formula_syntax, paste0("mu__xREx__g_xRE_STDx[1] = ", .JAGS_prior_number(pi / sqrt(3)),
    " * mu__xREx__g_intercept"), fixed = TRUE)
  # "auto" is noncentered for an owned block
  result <- .R2_random_compile(~ x + (1 | g), random = prior_random(parameterization = "auto"))
  expect_identical(result$formula_design$random_effects[[1L]]$parameterization_resolved, "noncentered")
})

test_that("the second moments have their analytic values for any design", {

  data <- .R2_random_data()
  n <- nrow(data)
  moments <- function(formula, contrast, ...){
    result <- .R2_random_compile(formula, budget = prior_R2(random = R2_random(), model = R2_model(contrast = contrast)),
                                 data = data, ...)
    result$formula_design$random_effects[[1L]]$sd_binding$R2$second_moments
  }
  # an orthonormal factor: (K - 1) / K; a mean-difference factor: 1; the
  # random intercept: 1; a standardized slope: (n - 1) / n
  m <- moments(~ x + f + (1 + x + f | g), "orthonormal", formula_scale = list(x = TRUE))
  expect_equal(unname(m[c("intercept", "x", "f")]), c(1, (n - 1) / n, 2 / 3), tolerance = 1e-14)
  m <- moments(~ x + f + (1 + x + f | g), "meandif", formula_scale = list(x = TRUE))
  expect_equal(unname(m[["f"]]), 1, tolerance = 1e-14)
  # treatment contrasts: one SD for the dummies, the proportion of rows away
  # from the reference level
  m <- moments(~ f + diag(1 + f | g), "treatment")
  expect_equal(unname(m[["f"]]), mean(data$f != "a"), tolerance = 1e-14)
  # an unstandardized slope keeps its squared mean
  m <- moments(~ z + (1 + z | g), "orthonormal")
  expect_equal(unname(m[["z"]]), mean(data$z^2), tolerance = 1e-14)
})

test_that("each child carries its share of the budget on every draw", {

  balanced <- expand.grid(f = factor(c("a", "b", "c")), rep = 1:2, g = factor(1:6))
  balanced$x <- stats::rnorm(nrow(balanced))
  balanced$k <- factor(rep(1:3, length.out = nrow(balanced)))
  for(data in list(unbalanced = .R2_random_data(), balanced = balanced))
  for(contrast in c("orthonormal", "meandif", "treatment")){
    result <- .R2_random_compile(~ x + f + diag(1 + x + f | g) + (1 + x | k), data = data, formula_scale = list(x = TRUE),
      budget = prior_R2(random = R2_random(fixed_share = prior("beta", list(2, 2))), model = R2_model(contrast = contrast)))
    draws <- .R2_random_prior_draws(result)
    W <- draws[, "mu_R2"] / (1 - draws[, "mu_R2"])
    B <- draws[, "sigma"]^2 * W
    phi <- function(unit) .R2_random_weight(draws, "mu_R2_allocation", unit)
    units <- attr(result$prior_list$mu_R2_allocation, "R2_budget")$units
    lambda <- draws[, c("mu_R2_fixed_share_x", "mu_R2_fixed_share_f")]
    problems <- expectation_problems({
      for(block in c("g", "k")){
        design <- .R2_random_block(result, block)
        # the effective SD of each column, as the model's '_xRE_STDx' syntax
        # writes it: sigma times the SD node of the column
        lines <- regmatches(result$formula_syntax, gregexpr(paste0("mu__xREx__", block, "_xRE_STDx\\[[0-9]+\\] = sigma \\* [^\n]+"),
                                                             result$formula_syntax))[[1L]]
        leaves <- sub("^.* = sigma \\* ", "", lines)
        tau <- draws[, "sigma"] * draws[, leaves, drop = FALSE]
        terms <- design$term$sd_leaves$leaf_terms_by_column
        children <- split(seq_along(terms), ifelse(terms == "intercept", "intercept", sub("[[{].*$", "", terms)))
        for(child in names(children)){
          columns <- children[[child]]
          # the row-averaged variance of the child's contribution with the
          # correlations set to zero, from the exported design columns
          variance <- as.numeric(tau[, columns, drop = FALSE]^2 %*% colMeans(design$data[, columns, drop = FALSE]^2))
          unit <- if(child == "intercept") "random_intercept" else child
          expected <- B * phi(match(unit, units))
          if(unit == "x") expected <- expected * (1 - lambda[, "mu_R2_fixed_share_x"])
          if(unit == "f") expected <- expected * (1 - lambda[, "mu_R2_fixed_share_f"])
          if(unit %in% c("random_intercept", "x")){
            expected <- expected * .R2_random_weight(draws, paste0("mu_R2_children_", unit), match(block, c("g", "k")))
          }
          expect_equal(variance, expected, tolerance = 1e-12, info = paste(contrast, block, child))
        }
      }
      # the fixed parts: the signal variance of the coefficients of a term
      for(term in c("x", "f")){
        X <- result$data[[paste0("mu_data_", term)]]
        X <- sweep(as.matrix(X), 2, colMeans(as.matrix(X)))
        beta <- draws[, .bt_R2_coefficient_names(result$prior_list[[paste0("mu_", term)]], paste0("mu_", term)), drop = FALSE]
        signal <- rowSums((beta %*% crossprod(X) / nrow(X)) * beta)
        expect_equal(signal, W * phi(match(term, units)) * lambda[, paste0("mu_R2_fixed_share_", term)],
                     tolerance = 1e-12, info = paste(contrast, term))
      }
    })
    expect_identical(problems, character())
  }
})

test_that("the analytic R-squared of a prior draw is the declared total for orthogonal centred designs", {

  # a balanced design: x is centred and orthogonal to the factor within every
  # group, and the factor has equal cells
  data <- expand.grid(f = factor(c("a", "b", "c")), x = c(-1, 1), g = factor(1:4), k = factor(1:2))
  result <- .R2_random_compile(~ x + f + (1 + x | g) + (1 + f | k), data = data,
    budget = prior_R2(random = R2_random(), model = R2_model(contrast = "meandif")))
  draws <- .R2_random_prior_draws(result, seed = 9)
  sigma <- draws[, "sigma"]
  # fixed signal: the empirical variance of the fixed contributions
  fixed <- matrix(0, nrow(draws), nrow(data))
  for(term in c("x", "f")){
    X <- as.matrix(result$data[[paste0("mu_data_", term)]])
    beta <- draws[, .bt_R2_coefficient_names(result$prior_list[[paste0("mu_", term)]], paste0("mu_", term)), drop = FALSE]
    fixed <- fixed + sigma * (beta %*% t(X))
  }
  V_F <- apply(fixed, 1, function(row) mean((row - mean(row))^2))
  # random signal: the expected row-averaged variance of the group effects
  # (the cross terms vanish because every slope column has mean zero)
  V_R <- 0
  for(block in c("g", "k")){
    design <- .R2_random_block(result, block)
    leaves <- design$term$sd_parameter_names
    expect_true(all(abs(colMeans(design$data[, -1, drop = FALSE])) < 1e-15))
    tau <- sigma * draws[, leaves, drop = FALSE]
    V_R <- V_R + as.numeric(tau^2 %*% colMeans(design$data^2))
  }
  R2 <- (V_F + V_R) / (V_F + V_R + sigma^2)
  expect_equal(R2, unname(draws[, "mu_R2"]), tolerance = 1e-12)
})

test_that("a point fixed share of one gives zero SDs and of zero a zero coefficient", {

  result <- .R2_random_compile(~ x + z + (1 + x + z | g), budget = prior_R2(random = R2_random(
    fixed_share = list(x = prior("spike", list(1)), z = prior("spike", list(0))))))
  draws <- .R2_random_prior_draws(result, n = 50L)
  expect_identical(unname(draws[, "mu__xREx__g_x"]), rep(0, 50))
  expect_true(all(draws[, "mu__xREx__g_z"] > 0))
  expect_identical(unname(draws[, "mu_z"]), rep(0, 50))
  expect_true(all(draws[, "mu_x"] != 0))
})

test_that("prior laws of terms with random slopes and of owned SDs are unavailable, draws are not", {

  result <- .R2_random_compile(~ x + z + (1 + x | g))
  prior_x <- result$prior_list$mu_x
  expect_error(mpdf(prior_x, 0.1), class = "BayesTools_R2_density_unavailable")
  expect_error(mquant(prior_x, 0.5), class = "BayesTools_R2_density_unavailable")
  expect_length(rng(prior_x, 10), 10)
  # a term without random slopes keeps its law
  expect_true(is.finite(mpdf(result$prior_list$mu_z, 0.1)))
})

test_that("fitted budgets report the split, derive the owned SDs and recompute them for bridge sampling", {

  skip_if_not_installed("rjags")
  data <- .R2_random_data()
  set.seed(3)
  data$y <- 0.4 * data$x + stats::rnorm(6, 0, 0.6)[data$g] + stats::rnorm(3, 0, 0.4)[data$k] + stats::rnorm(nrow(data))
  fit <- JAGS_fit(
    model_syntax = "model{ for(i in 1:N){ y[i] ~ dnorm(mu[i], 1 / pow(sigma, 2)) } }",
    data = list(y = data$y, N = nrow(data)), prior_list = list(sigma = prior("invgamma", list(1, 1))),
    formula_list = list(mu = ~ x + (1 + x | g) + (1 | k)), formula_data_list = list(mu = data),
    formula_prior_list = list(mu = list(intercept = prior("normal", list(0, 5)), R2 = prior_R2(random = R2_random()))),
    formula_random_prior_list = list(mu = prior_random()), formula_scale_list = list(mu = list(x = TRUE)),
    chains = 1, adapt = 100, burnin = 100, sample = 300, seed = 3, silent = TRUE)

  quantities <- parameter_catalog(fit)$quantities
  owned <- quantities[quantities$owner_type == "r2_budget", , drop = FALSE]
  expect_setequal(owned$display_label[owned$quantity %in% c("share", "fixed_share", "weight", "marginal")], c(
    "(mu) R2[share: x]", "(mu) R2[share: random_intercept]", "(mu) R2[fixed share: x]",
    "(mu) R2[weight: random_intercept, g]", "(mu) R2[weight: random_intercept, k]", "(mu) R2{marginal}"))
  posterior <- as.matrix(.fit_to_posterior(fit))
  catalog <- parameter_catalog(fit)
  draws_of <- function(alias) as.numeric(as.matrix(parameter_draws(fit, parameter_catalog_resolve(catalog, alias = alias))))
  eta <- posterior[, paste0("prior_par_eta_mu_R2_children_random_intercept[", 1:2, "]")]
  expect_equal(draws_of("(mu) R2[weight: random_intercept, k]"), unname(eta[, 2] / rowSums(eta)), tolerance = 1e-12)
  phi <- posterior[, paste0("prior_par_eta_mu_R2_allocation[", 1:2, "]")]
  phi <- phi / rowSums(phi)
  expect_equal(draws_of("(mu) R2{marginal}"), unname(posterior[, "mu_R2"] * phi[, 1] * posterior[, "mu_R2_fixed_share_x"]),
               tolerance = 1e-12)
  expect_error(parameter_prior_density(fit, parameter_catalog_resolve(catalog, alias = "(mu) R2{marginal}")),
               class = "BayesTools_R2_density_unavailable")
  # the owned SDs are block SDs derived from the budget coordinates
  sd_rows <- quantities[quantities$quantity == "sd", , drop = FALSE]
  expect_true(all(sd_rows$source_type == "composite"))
  # (on the original scale of the standardized slope)
  expect_equal(draws_of("(mu) g: sd(x)"), unname(posterior[, "mu__xREx__g_x"]) / stats::sd(data$x), tolerance = 1e-12)
  expect_error(parameter_prior_density(fit, parameter_catalog_resolve(catalog, alias = "(mu) g: sd(x)")),
               class = "BayesTools_R2_density_unavailable")
  table <- runjags_estimates_table(fit)
  expect_true(all(c("(mu) R2{marginal}", "(mu) R2[weight: random_intercept, g]", "(mu) R2[fixed share: x]",
                    "(mu) g: sd(x)", "(mu) g: sd(intercept)", "(mu) k: sd(intercept)") %in% rownames(table)))
  expect_false(any(grepl("children", rownames(table))))

  # the SDs of bridge sampling are recomputed from the budget coordinates,
  # never read from the monitored SD columns
  random_term <- .R2_random_block(list(formula_design = attr(fit, "formula_design")$mu), "g")$term
  evaluator <- .bt_JAGS_bridge_compile_random_sd_evaluator(random_term, attr(fit, "prior_list"))
  expected <- posterior[, c("mu__xREx__g_intercept", "mu__xREx__g_x")]
  stale <- posterior
  stale[, c("mu__xREx__g_intercept", "mu__xREx__g_x")] <- 99
  expect_equal(evaluator$posterior_draws(stale), unname(expected), tolerance = 1e-12)
  expect_equal(evaluator$values(stale[7, ]), unname(expected[7, ]), tolerance = 1e-12)
  sd_draws <- .bt_random_effect_sd_draws(random_term, 2L, stale, attr(fit, "prior_list"), effective = TRUE)
  expect_equal(unname(sd_draws), unname(expected * posterior[, "sigma"]), tolerance = 1e-12)
})

test_that("an unbalanced factor block exports the design columns of the raw data in each coding", {

  # the block of the cached fits 'fit_R2_random_treatment' and
  # 'fit_R2_random_orthonormal', whose fitted effective SDs
  # test-priors-R2-random-fixture.R compares with these columns
  data <- .R2_random_data()
  x_scaled <- (data$x - mean(data$x)) / stats::sd(data$x)
  cells <- outer(as.integer(data$f), seq_len(3), "==") * 1
  helmert <- stats::contr.helmert(3)
  helmert <- sweep(helmert, 2, sqrt(colSums(helmert^2)), "/")
  factor_columns <- list(treatment = cells[, -1], orthonormal = helmert[as.integer(data$f), ])

  for(coding in names(factor_columns)){
    compiled <- JAGS_formula(~ x + f + (1 + x + f | g), "mu", data, list(intercept = prior("normal", list(0, 5)),
      R2 = prior_R2(random = R2_random(fixed_share = prior("beta", list(2, 2))), model = R2_model(contrast = coding))),
      prior_random = prior_random(g = random_block(contrasts = c(f = coding))), formula_scale = list(x = TRUE))
    design <- cbind(1, x_scaled, factor_columns[[coding]])
    expect_lt(max(abs(compiled$data$mu__xREx__g_xRE_DATAx - design)), 1e-14)
  }
})

test_that("the marginal R-squared of a split without fixed-effect terms is a structural zero", {

  skip_if_not_installed("rjags")
  data <- .R2_random_data()
  set.seed(6)
  data$y <- stats::rnorm(6, 0, 0.5)[data$g] + stats::rnorm(nrow(data))
  fit <- JAGS_fit(
    model_syntax = "model{ for(i in 1:N){ y[i] ~ dnorm(mu[i], 1 / pow(sigma, 2)) } }",
    data = list(y = data$y, N = nrow(data)), prior_list = list(sigma = prior("invgamma", list(1, 1))),
    formula_list = list(mu = ~ 1 + (1 | g)), formula_data_list = list(mu = data),
    formula_prior_list = list(mu = list(intercept = prior("normal", list(0, 5)), R2 = prior_R2(random = R2_random()))),
    formula_random_prior_list = list(mu = prior_random()),
    chains = 1, adapt = 100, burnin = 100, sample = 100, seed = 6, silent = TRUE)

  catalog <- parameter_catalog(fit)
  row <- catalog$quantities[catalog$quantities$display_label == "(mu) R2{marginal}", , drop = FALSE]
  expect_identical(nrow(row), 1L)
  expect_identical(row$status, "structural")
  expect_identical(row$fixed_value, 0)
  selection <- parameter_catalog_resolve(catalog, alias = "(mu) R2{marginal}")
  expect_identical(as.numeric(as.matrix(parameter_draws(fit, selection))), rep(0, 100))
  table <- runjags_estimates_table(fit)
  expect_true("(mu) R2{marginal}" %in% rownames(table))
  expect_identical(unname(table["(mu) R2{marginal}", "Mean"]), 0)
  density <- parameter_prior_density(fit, selection)
  expect_false(is.null(density))
  # point and region hypotheses refuse it as a fixed quantity
  for(statement in c("(mu) R2{marginal} = 0", "(mu) R2{marginal} > 0", "(mu) R2{marginal} >= 0")){
    expect_error(hypothesis_BF(fit, statement), "is fixed by the fitted model", class = "BayesTools_hypothesis_fixed",
                 info = statement)
  }
})

# The coefficient of a term whose fixed share is a point reads it from the
# budget priors (a defect of the split that bridge sampling refused). Both
# bridge-sampling estimates are compared with the log marginal likelihood
# integrated independently: the intercept (N(0, 1.3^2)) and the random slopes
# analytically (a Gaussian), the two directions of the coefficient with
# probability 1/2 each, and the Beta(2, 4) total by quadrature. Over 12 seeds
# of fits of 2 chains of 2000 draws, the estimates erred by SDs of at most
# 0.009 (conditional) and 0.010 (marginal); the tolerance is about five of
# these SDs. It separates a share of 1 from the other two (the reference
# differs by about 0.13), not 0 from 0.37 (their references differ by 0.008).
test_that("a point fixed share is a constant of bridge sampling", {

  skip_if_not_installed("rjags")
  skip_if_not_installed("bridgesampling")
  log_normal <- function(y, mean, covariance){
    factor <- chol(covariance)
    residual <- backsolve(factor, y - mean, transpose = TRUE)
    -0.5 * (length(y) * log(2 * pi) + sum(residual^2)) - sum(log(diag(factor)))
  }
  # a fixed and random slope, known residual variances 1.4^2 = sigma^2
  data <- data.frame(x = as.numeric(scale(c(-1, 0.2, -0.4, 0.8, -0.2, 1, 0.5))),
                     y = c(-0.14, -0.25, -0.2, 1.2, -0.12, 0.57, 0.33), v = rep(1.4^2, 7),
                     g = factor(c(1, 1, 2, 2, 2, 3, 3)))
  m <- mean(data$x^2)
  likelihood <- function(B, lambda){
    covariance <- diag(data$v) + 1.3^2 + B * (1 - lambda) * outer(data$x, data$x) * outer(data$g, data$g, "==") / m
    mean <- sqrt(B * lambda / m) * data$x
    (exp(log_normal(data$y, mean, covariance)) + exp(log_normal(data$y, -mean, covariance))) / 2
  }
  conditional <- function(parameters, data){
    sum(stats::dnorm(data$y, parameters[["mu"]], sqrt(data$v), log = TRUE))
  }
  marginal <- function(parameters, data, bridge_context){
    log_normal(data$y, parameters[["mu"]], diag(data$v) + bridge_context$marginalized_random$mu$covariance)
  }
  for(lambda in c(0, 0.37, 1)){
    # B = sigma^2 r / (1 - r) with r ~ Beta(2, 4)
    reference <- log(stats::integrate(Vectorize(function(r) stats::dbeta(r, 2, 4) * likelihood(1.4^2 * r / (1 - r), lambda)),
                                      0, 1, subdivisions = 200L, rel.tol = 1e-9, abs.tol = 1e-12)$value)
    fit <- JAGS_fit(
      model_syntax = "model{ for(i in 1:N){ y[i] ~ dnorm(mu[i], 1 / v[i]) } }",
      data = list(y = data$y, v = data$v, N = nrow(data)), prior_list = list(),
      formula_list = list(mu = ~ x + (0 + x | g)), formula_data_list = list(mu = data),
      formula_prior_list = list(mu = list(intercept = prior("normal", list(0, 1.3)),
        R2 = prior_R2(total = prior("beta", list(2, 4)), model = R2_model(sigma = 1.4),
                      random = R2_random(fixed_share = prior("spike", list(lambda)))))),
      formula_random_prior_list = list(mu = prior_random()),
      chains = 2, adapt = 500, burnin = 500, sample = 2000, seed = 1, silent = TRUE)
    estimates <- c(
      conditional = JAGS_bridgesampling(fit, log_posterior = conditional, data = list(y = data$y, v = data$v),
                                        seed = 1)$logml,
      marginal    = JAGS_bridgesampling(fit, log_posterior = marginal, data = list(y = data$y, v = data$v), seed = 1,
                                        bridge_context = "marginal",
                                        formula_random_effects_marginalize_list = list(mu = "g"))$logml
    )
    expect_lt(max(abs(estimates - reference)), 0.05, label = paste("fixed share", lambda))
  }
})
