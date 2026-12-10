skip_if_not_test_profile("unit")

# The orbit sampler of the full-model R-squared under gate_action = "remove"
# (the rule "r2_orbit" of sampler_policy = "default",
# src/samplers/BTR2Orbit.h): its kernel for the open share S = E_o / E given
# W_o = T / (1 - T), run through the package's test entry
# BayesTools_r2_orbit_kernel (the C++ code the sampler runs, with R's
# generator), against quadrature of the conditional density; the
# declarations JAGS_fit() hands the backend under "default", the policy
# record and its check; and their absence without a policy and under "jags".
# The live fits (prior-only laws, a Gaussian model against the fit without a
# policy, the guard, extension, parallel workers, bridge sampling and the
# draw rebuilds) are certified in the 'R2-orbit' case.

# The log density of theta = logit(S) under p(S | W_o), Jacobian included:
# (A_o + b) log S + A_c log(1 - S) - (a + b) log(S + W_o).
.orbit_log_density <- function(theta, a, b, A_o, A_c, W_o){
  log_s <- stats::plogis(theta, log.p = TRUE)
  log_1ms <- stats::plogis(theta, lower.tail = FALSE, log.p = TRUE)
  log_w <- log(W_o)
  log_s_w <- pmax(log_s, log_w) + log1p(exp(-abs(log_s - log_w)))
  (A_o + b) * log_s + A_c * log_1ms - (a + b) * log_s_w
}

# The distribution function of theta by adaptive quadrature, split at the mode.
.orbit_cdf <- function(par){
  log_f <- function(theta) do.call(.orbit_log_density, c(list(theta), par))
  mode <- stats::optimize(log_f, c(-60, 60), maximum = TRUE, tol = 1e-10)$maximum
  top <- log_f(mode)
  f <- function(theta) exp(log_f(theta) - top)
  piece <- function(lower, upper) stats::integrate(f, lower, upper, rel.tol = 1e-10, subdivisions = 2000L)$value
  below <- piece(-Inf, mode)
  total <- below + piece(mode, Inf)
  function(q) vapply(q, function(x){
    if(x <= mode) piece(-Inf, x) / total else (below + piece(mode, x)) / total
  }, numeric(1))
}

.orbit_quantiles <- function(cdf, levels){
  vapply(levels, function(p){
    stats::uniroot(function(x) cdf(x) - p, c(-5, 5), extendInt = "upX", tol = 1e-10)$root
  }, numeric(1))
}

.orbit_kernel <- function(par, start, n, steps = 3L, slice = FALSE){
  .Call("BayesTools_r2_orbit_kernel", c(par$a, par$b, par$A_o, par$A_c, par$W_o), start, as.integer(n),
        as.integer(steps), slice, PACKAGE = "BayesTools")
}

test_that("the quadrature reference reproduces the exact law at a = A", {

  # at a = A_o + A_c, z = W_o (1 - S) / (S + W_o) ~ Beta(A_c, A_o + b)
  for(W_o in c(1e-4, 1, 1e4)){
    par <- list(a = 3, b = 2, A_o = 2, A_c = 1, W_o = W_o)
    cdf <- .orbit_cdf(par)
    theta <- c(-8, -2, 0, 2, 8, 20)
    s <- stats::plogis(theta)
    exact <- stats::pbeta(W_o * (1 - s) / (s + W_o), par$A_c, par$A_o + par$b, lower.tail = FALSE)
    expect_lt(max(abs(cdf(theta) - exact)), 1e-7)
  }
})

test_that("the kernel leaves p(S | W_o) invariant", {

  # 'n' successive draws of the kernel's Markov chain from p(S | W_o); the
  # frequencies below the 0.1, 0.5 and 0.9 quantiles of the quadrature law
  # must lie within 5 batch-means standard errors (40 batches) of the level
  # plus 0.002 (the quantiles' root-finding and quadrature errors are far
  # smaller). The slice cases also pass the doubling procedure's step
  # budget: no exhausted step.
  set.seed(20261209)
  levels <- c(0.1, 0.5, 0.9)
  n <- 20000L
  batches <- 40L
  cases <- list()
  for(W_o in c(1e-4, 1, 1e4)){
    for(a in c(1, 3, 5)){
      cases[[length(cases) + 1L]] <- list(par = list(a = a, b = 2, A_o = 2, A_c = 1, W_o = W_o), slice = FALSE)
    }
    # the slice path also at a = A
    cases[[length(cases) + 1L]] <- list(par = list(a = 3, b = 2, A_o = 2, A_c = 1, W_o = W_o), slice = TRUE)
  }
  # a small closed concentration: most of S's mass within 1e-16 of 1
  for(a in c(0.5, 2.01, 4)){
    cases[[length(cases) + 1L]] <- list(par = list(a = a, b = 1, A_o = 2, A_c = 0.01, W_o = 1), slice = FALSE)
  }
  for(case in cases){
    label <- paste(names(case$par), unlist(case$par), sep = " = ", collapse = ", ")
    cdf <- .orbit_cdf(case$par)
    q <- .orbit_quantiles(cdf, levels)
    draws <- .orbit_kernel(case$par, start = 0, n = n, slice = case$slice)
    expect_true(all(is.finite(draws)), label = label)
    expect_identical(attr(draws, "exhausted"), 0, label = label)
    batch <- rep(seq_len(batches), each = n / batches)
    for(k in seq_along(levels)){
      hit <- as.numeric(draws <= q[k])
      se <- stats::sd(tapply(hit, batch, mean)) / sqrt(batches)
      expect_lt(abs(mean(hit) - levels[k]), 5 * se + 0.002, label = paste0(label, ", level ", levels[k]))
    }
  }
})

test_that("the exact draw at a = A matches the law with independent draws", {

  set.seed(1)
  par <- list(a = 3, b = 2, A_o = 2, A_c = 1, W_o = 1)
  cdf <- .orbit_cdf(par)
  q <- .orbit_quantiles(cdf, c(0.1, 0.5, 0.9))
  n <- 20000L
  draws <- .orbit_kernel(par, start = 0, n = n, slice = FALSE)
  # independent draws: no serial correlation beyond 7 standard errors (1 / sqrt(n))
  expect_gt(stats::cor(draws[-1L], draws[-n]), -0.05)
  expect_lt(stats::cor(draws[-1L], draws[-n]), 0.05)
  for(k in seq_along(q)){
    p <- c(0.1, 0.5, 0.9)[k]
    expect_lt(abs(mean(draws <= q[k]) - p), 5 * sqrt(p * (1 - p) / n))
  }
})

test_that("the kernel entry refuses invalid parameters", {

  expect_error(.Call("BayesTools_r2_orbit_kernel", c(1, 1, 1, 1), 0, 10L, 3L, FALSE, PACKAGE = "BayesTools"),
               "c(a, b, A_o, A_c, W_o)", fixed = TRUE)
  expect_error(.Call("BayesTools_r2_orbit_kernel", c(1, 1, 1, 0, 1), 0, 10L, 3L, FALSE, PACKAGE = "BayesTools"),
               "positive and finite")
})

# The model text and data JAGS_fit() hands the backend (captured before any
# sampling) for the list of its 'arguments' under the sampler policy 'policy'
# (NULL: none), and the error fit JAGS_fit() returns with its records.
.orbit_capture <- function(policy, arguments){
  calls <- list()
  testthat::local_mocked_bindings(
    .JAGS_run_backend = function(fun, model_call){
      calls[[length(calls) + 1L]] <<- model_call
      structure(class = c("simpleError", "error", "condition"), list(message = "captured backend call", call = NULL))
    },
    .JAGS_load_modules = function(jags_modules, ...) invisible(TRUE),
    .package = "BayesTools"
  )
  fit <- do.call(JAGS_fit, c(arguments, list(sampler_policy = policy)))
  c(calls[[1L]], list(fit = fit))
}

.orbit_data <- local({
  set.seed(2)
  data.frame(x1 = stats::rnorm(20), x2 = stats::rnorm(20), x3 = stats::rnorm(20), y = stats::rnorm(20))
})

.orbit_arguments <- function(R2, formula = ~ x1 + x2 + x3, ...){
  list(
    model_syntax = "model{\n  for(i in 1:N){\n    y[i] ~ dnorm(mu[i], 1)\n  }\n}\n",
    data = list(y = .orbit_data$y, N = 20L), formula_list = list(mu = formula),
    formula_data_list = list(mu = .orbit_data[c("x1", "x2", "x3")]),
    formula_prior_list = list(mu = list(intercept = prior("normal", list(0, 1)), R2 = R2)),
    chains = 1, adapt = 50, burnin = 50, sample = 100, seed = 1, ...
  )
}

.orbit_lines <- function(model){
  lines <- strsplit(model, "\n", fixed = TRUE)[[1L]]
  trimws(lines[grepl("dbt_r2_orbit", lines, fixed = TRUE)])
}

# The parts of a backend call that define the model and its chains.
.orbit_call <- function(call){
  call[c("model", "data", "inits", "monitor")]
}

.orbit_models <- list(
  gated = .orbit_arguments(prior_R2(inclusion = prior("spike", list(0.5)), gate_action = "remove")),
  spike = .orbit_arguments(prior_R2(total = prior_spike_and_slab(prior("beta", list(1, 1)),
                                                                 prior_inclusion = prior("spike", list(0.5))))),
  absent = .orbit_arguments(prior_R2(terms = c("x1", "x2", "x3"), allocation = R2_dirichlet(c(x1 = 0.05, x2 = 1, x3 = 2)),
                                     total = prior("beta", list(5, 2))), formula = ~ x1 + x3)
)

test_that("without a policy and under 'jags' the backend input has no orbit declaration, under 'default' only the marker is added", {

  skip_if_not_installed("rjags")
  for(name in names(.orbit_models)){
    arguments <- .orbit_models[[name]]
    none <- .orbit_capture(NULL, arguments)
    default <- .orbit_capture("default", arguments)
    jags <- .orbit_capture("jags", arguments)
    expect_length(.orbit_lines(none$model), 0L)
    expect_false(any(startsWith(names(none$data), "BayesTools_")))
    expect_null(attr(none$fit, "sampler_declarations", exact = TRUE))

    marker <- .orbit_lines(default$model)
    expect_length(marker, 1L)
    expect_identical(sub(paste0("  ", marker, "\n"), "", default$model, fixed = TRUE), none$model, label = name)
    expect_identical(default$data[names(default$data) != "BayesTools_orbit_1"], none$data, label = name)
    expect_identical(default$data$BayesTools_orbit_1, 0)
    expect_identical(default$inits, none$inits, label = name)
    expect_identical(default$monitor, none$monitor, label = name)

    # "jags" declares nothing
    expect_identical(.orbit_call(jags), .orbit_call(none), label = name)
    expect_null(attr(jags$fit, "sampler_declarations", exact = TRUE))
  }
})

test_that("a fit without a policy never reaches the orbit declarations and equals the fit of a rule set without them", {

  skip_if_not_installed("rjags")
  for(name in names(.orbit_models)){
    arguments <- .orbit_models[[name]]
    none <- local({
      testthat::local_mocked_bindings(
        .bt_sampler_r2_orbit_declarations = function(prior_list) stop("the orbit declarations were read"),
        .package = "BayesTools"
      )
      .orbit_capture(NULL, arguments)
    })
    # "default" with the rule set of development (no rule)
    stock <- local({
      testthat::local_mocked_bindings(.bt_sampler_policy_rules = function(policy) character(), .package = "BayesTools")
      .orbit_capture("default", arguments)
    })
    expect_identical(.orbit_call(none), .orbit_call(stock), label = name)
    expect_null(attr(none$fit, "sampler_policy", exact = TRUE))
    expect_identical(attr(stock$fit, "sampler_policy")$rules, character())
  }
})

test_that("the declaration names the total, every Gamma coordinate, the open flags, the Beta parameters and the shapes", {

  skip_if_not_installed("rjags")
  gated <- .orbit_capture("default", .orbit_models$gated)
  expect_identical(.orbit_lines(gated$model), paste0(
    "BayesTools_orbit_1 ~ dbt_r2_orbit(mu_R2_variable, prior_par_eta_mu_R2_allocation[1:3], ",
    "c(mu_R2_gate[1], mu_R2_gate[2], mu_R2_gate[3]), c(1, 1), c(1, 1, 1), 1)"))

  # a spike on the total: every unit is open with the budget indicator
  spike <- .orbit_capture("default", .orbit_arguments(prior_R2(
    total = prior_spike_and_slab(prior("beta", list(2, 3)), prior_inclusion = prior("spike", list(0.5))),
    allocation = R2_dirichlet(c(x1 = 0.5, x2 = 1, x3 = 2)))))
  expect_identical(.orbit_lines(spike$model), paste0(
    "BayesTools_orbit_1 ~ dbt_r2_orbit(mu_R2_variable, prior_par_eta_mu_R2_allocation[1:3], ",
    "c(mu_R2_indicator, mu_R2_indicator, mu_R2_indicator), c(2, 3), c(0.5, 1, 2), 1)"))

  # an absent unit without gates: its open flag is 0
  absent <- .orbit_capture("default", .orbit_arguments(prior_R2(terms = c("x1", "x2", "x3")), formula = ~ x1 + x2))
  expect_match(.orbit_lines(absent$model), "c(1, 1, 0), c(1, 1), c(1, 1, 1), 1)", fixed = TRUE)
})

# two formulas with an eligible budget each, and one whose budget has one unit
.orbit_two_arguments <- list(
  model_syntax = "model{\n  for(i in 1:N){\n    y[i] ~ dnorm(mu[i] + nu[i] + lambda[i], 1)\n  }\n}\n",
  data = list(y = .orbit_data$y, N = 20L),
  formula_list = list(mu = ~ x1 + x2, nu = ~ x2 + x3, lambda = ~ x1),
  formula_data_list = list(mu = .orbit_data, nu = .orbit_data, lambda = .orbit_data),
  formula_prior_list = list(
    mu  = list(intercept = prior("normal", list(0, 1)), R2 = prior_R2(inclusion = prior("spike", list(0.5)))),
    nu  = list(intercept = prior("normal", list(0, 1)), R2 = prior_R2(terms = c("x1", "x2", "x3"))),
    lambda = list(intercept = prior("normal", list(0, 1)), R2 = prior_R2(inclusion = prior("spike", list(0.5))))
  ),
  chains = 1, adapt = 50, burnin = 50, sample = 100, seed = 1
)

test_that("the policy record has one choice per declared core, and the declaration is recorded", {

  skip_if_not_installed("rjags")
  gated <- .orbit_capture("default", .orbit_models$gated)
  expect_identical(attr(gated$fit, "sampler_policy", exact = TRUE), list(
    name = "default", rules = "r2_orbit",
    choices = data.frame(rule = "r2_orbit", parameter = "mu", target = "mu_R2", value = "orbit",
                         replaced = NA_character_, reason = "gate_action = \"remove\" with 3 units",
                         stringsAsFactors = FALSE),
    ignored = character()
  ))
  declared <- attr(gated$fit, "sampler_declarations", exact = TRUE)$r2_orbit
  expect_identical(declared[c("id", "marker", "parameter", "prior", "total", "units")],
                   data.frame(id = 1L, marker = "BayesTools_orbit_1", parameter = "mu", prior = "mu_R2",
                              total = "mu_R2_variable", units = 3L, stringsAsFactors = FALSE))
  # (no backend ran: no decision)
  expect_identical(declared$status, "not reported")

  # two formulas with an eligible budget each, and one whose budget has one unit
  two <- .orbit_capture("default", .orbit_two_arguments)
  expect_identical(attr(two$fit, "sampler_declarations", exact = TRUE)$r2_orbit$parameter, c("mu", "nu"))
  record <- attr(two$fit, "sampler_policy", exact = TRUE)
  expect_identical(record$rules, "r2_orbit")
  expect_identical(record$choices$parameter, c("mu", "nu"))
  expect_identical(record$choices$target, c("mu_R2", "nu_R2"))
  expect_identical(record$choices$reason, c("gate_action = \"remove\" with 2 units", "gate_action = \"remove\" with 3 units"))
  expect_identical(.orbit_lines(two$model)[2L], paste0(
    "BayesTools_orbit_2 ~ dbt_r2_orbit(nu_R2_variable, prior_par_eta_nu_R2_allocation[1:3], ",
    "c(1, 1, 0), c(1, 1), c(1, 1, 1), 2)"))
})

test_that("cores of one unit, cores that redistribute and budgets without a core are not declared under 'default'", {

  skip_if_not_installed("rjags")
  ineligible <- list(
    # a budget without gates, spike or absent term has no core: its total is the full-model R-squared
    ungated = .orbit_arguments(prior_R2(allocation = R2_dirichlet(c(x1 = 0.05, x2 = 1, x3 = 2)))),
    one = .orbit_arguments(prior_R2(inclusion = prior("spike", list(0.5))), formula = ~ x1),
    redistribute = .orbit_arguments(prior_R2(inclusion = prior("spike", list(0.5)), gate_action = "redistribute"))
  )
  for(name in names(ineligible)){
    none <- .orbit_capture(NULL, ineligible[[name]])
    default <- .orbit_capture("default", ineligible[[name]])
    expect_identical(.orbit_call(default), .orbit_call(none), label = name)
    expect_null(attr(default$fit, "sampler_declarations", exact = TRUE))
    expect_identical(attr(default$fit, "sampler_policy", exact = TRUE), list(
      name = "default", rules = character(), choices = BayesTools:::.bt_sampler_policy_choices_table(),
      ignored = character()
    ), label = name)
  }
})

test_that("the orbit marker name is reserved under 'default' and the marker is refused under 'jags'", {

  skip_if_not_installed("rjags")
  arguments <- .orbit_models$gated
  arguments$data$BayesTools_orbit_1 <- 1
  expect_error(.orbit_capture("default", arguments), "BayesTools_orbit_1",
               class = "BayesTools_sampler_declaration_error")
  expect_error(BayesTools:::.bt_sampler_policy_check_markers(
    "model{ m ~ dbt_r2_orbit(r, eta[1:2], c(1, 1), c(1, 1), c(1, 1), 1) }"),
    "dbt_r2_orbit", class = "BayesTools_sampler_policy_error")
  # a model syntax with a hand-written marker
  manual <- .orbit_models$gated
  manual$model_syntax <- paste0(
    "model{\n  for(i in 1:N){\n    y[i] ~ dnorm(mu[i], 1)\n  }\n",
    "  manual ~ dbt_r2_orbit(mu_R2_variable, prior_par_eta_mu_R2_allocation[1:3], ",
    "c(mu_R2_gate[1], mu_R2_gate[2], mu_R2_gate[3]), c(1, 1), c(1, 1, 1), 1)\n}\n")
  manual$data$manual <- 0
  expect_error(.orbit_capture("jags", manual), "uses the BayesTools sampler marker distribution 'dbt_r2_orbit'",
               fixed = TRUE, class = "BayesTools_sampler_policy_error")
})

test_that("an orbit choice of a record is checked against the fitted designs and the fit's declarations", {

  skip_if_not_installed("rjags")
  check <- BayesTools:::.bt_sampler_policy_fit_record
  fit <- .orbit_capture("default", .orbit_models$gated)$fit
  designs <- attr(fit, "formula_design", exact = TRUE)
  record <- attr(fit, "sampler_policy", exact = TRUE)
  expect_identical(check(fit, designs), record)
  expect_identical(check(fit, BayesTools:::.bt_JAGS_bridge_formula_design_list(designs)), record)
  # the record is checked, never executed: the rule may be unknown to this version
  local({
    testthat::local_mocked_bindings(
      .bt_sampler_policy_rules = function(policy) character(),
      .bt_sampler_policy_rule = function(rule) stop("a rule was executed"),
      .package = "BayesTools"
    )
    expect_identical(check(fit, designs), record)
  })
  wrong <- list(
    target    = within(record, choices$target <- "mu_R3"),
    value     = within(record, choices$value <- "stock"),
    parameter = within(record, choices$parameter <- "nu")
  )
  for(name in names(wrong)){
    changed <- fit
    attr(changed, "sampler_policy") <- wrong[[name]]
    expect_identical(check(changed), wrong[[name]], label = name)
    expect_error(check(changed, designs), "fitted formula designs", class = "BayesTools_refit_required",
                 label = name)
  }
  # a fit without the declaration
  undeclared <- fit
  attr(undeclared, "sampler_declarations") <- NULL
  expect_error(check(undeclared, designs), class = "BayesTools_refit_required")
  # a choice without its rule in the record
  unruled <- fit
  attr(unruled, "sampler_policy")$rules <- character()
  expect_error(check(unruled), "malformed", class = "BayesTools_refit_required")

  # two budgets: each choice names its formula and its budget together, so
  # the targets exchanged between the two formulas fail
  two <- .orbit_capture("default", .orbit_two_arguments)$fit
  two_designs <- attr(two, "formula_design", exact = TRUE)
  expect_identical(check(two, two_designs), attr(two, "sampler_policy", exact = TRUE))
  swapped <- two
  attr(swapped, "sampler_policy")$choices$target <- rev(attr(two, "sampler_policy")$choices$target)
  expect_error(check(swapped, two_designs), "fitted formula designs", class = "BayesTools_refit_required")

  # the syntax, data and priors of JAGS_formula() passed to JAGS_fit(): no
  # formula of the fit owns the budget, so its formula is NA, and the record
  # passes without formula designs
  spec <- JAGS_formula(~ x1 + x2, "mu", .orbit_data[c("x1", "x2")],
                       list(intercept = prior("normal", list(0, 1)), R2 = prior_R2(inclusion = prior("spike", list(0.5)))))
  assembled <- .orbit_capture("default", list(
    model_syntax = paste0("model{\n  for(i in 1:N){\n    y[i] ~ dnorm(mu[i], 1)\n  }\n", spec$formula_syntax, "\n}\n"),
    data = c(list(y = .orbit_data$y, N = 20L), spec$data), prior_list = spec$prior_list,
    chains = 1, adapt = 50, burnin = 50, sample = 100, seed = 1))$fit
  assembled_record <- attr(assembled, "sampler_policy", exact = TRUE)
  expect_identical(assembled_record$choices$parameter, NA_character_)
  expect_identical(assembled_record$choices$target, "mu_R2")
  expect_identical(attr(assembled, "sampler_declarations", exact = TRUE)$r2_orbit$parameter, NA_character_)
  no_designs <- BayesTools:::.bt_JAGS_bridge_formula_design_list(attr(assembled, "formula_design", exact = TRUE))
  expect_identical(check(assembled, no_designs), assembled_record)
  named <- assembled
  attr(named, "sampler_policy")$choices$parameter <- "mu"
  expect_error(check(named, no_designs), "fitted formula designs", class = "BayesTools_refit_required")
})

test_that("the record of a fit sums the counters of workers and runs and keeps the latest decision", {

  declared <- data.frame(id = 1:2, marker = paste0("BayesTools_orbit_", 1:2), parameter = c("mu", "nu"),
                         prior = c("mu_R2", "nu_R2"), total = c("mu_R2_variable", "nu_R2_variable"),
                         units = c(3L, 2L), stringsAsFactors = FALSE)
  report <- function(proposals, accepted, status = c("owned", "declined"), reason = c(NA, "x"),
                     embedded = c("a", NA), claimed = c(4L, 0L)){
    out <- data.frame(id = 1:2, status = status, reason = reason, embedded = embedded,
                      units = c(3L, 2L), claimed = claimed, stringsAsFactors = FALSE)
    for(count in BayesTools:::.bt_r2_orbit_counts) out[[count]] <- 0
    out$proposals <- proposals
    out$accepted <- accepted
    out
  }
  # workers: counters summed; agreeing decisions kept, differing ones "mixed"
  merged <- BayesTools:::.bt_r2_orbit_workers(list(report(c(10, 0), c(9, 0)), report(c(5, 0), c(5, 0))))
  expect_identical(merged$proposals, c(15, 0))
  expect_identical(merged$accepted, c(14, 0))
  expect_identical(merged$status, c("owned", "declined"))
  expect_null(BayesTools:::.bt_r2_orbit_workers(list(NULL, NULL)))
  mixed <- BayesTools:::.bt_r2_orbit_workers(list(
    report(c(10, 0), c(9, 0)), report(c(0, 7), c(0, 7), status = c("declined", "owned"), reason = c("y", NA),
                                      embedded = c(NA, "b"), claimed = c(4L, 3L))))
  expect_identical(mixed$status, c("mixed", "mixed"))
  expect_identical(mixed$reason, c("worker 1: owned (4 nodes: a); worker 2: declined (y)",
                                   "worker 1: declined (x); worker 2: owned (3 nodes: b)"))
  expect_identical(mixed$proposals, c(10, 7))
  # a "mixed" row has no embedded samplers or claimed count where the
  # workers' values differ
  expect_identical(mixed$embedded, c(NA_character_, NA_character_))
  expect_identical(mixed$claimed, c(4L, NA))
  # owners with other embedded samplers or claimed nodes, in either order
  for(other in list(list(embedded = c("b", NA)), list(claimed = c(5L, 0L)))){
    for(order in list(1:2, 2:1)){
      owners <- BayesTools:::.bt_r2_orbit_workers(list(report(c(10, 0), c(9, 0)),
                                                       do.call(report, c(list(c(5, 0), c(5, 0)), other)))[order])
      expect_identical(owners$status, c("mixed", "declined"))
      expect_identical(owners$proposals, c(15, 0))
      expect_identical(owners$embedded, c(if(is.null(other$embedded)) "a" else NA_character_, NA))
      expect_identical(owners$claimed, c(if(is.null(other$claimed)) 4L else NA, 0L))
    }
  }
  # a core only one worker reports, in either order: every reported core,
  # its counters summed
  first_only <- report(c(4, 0), c(4, 0))[1L, ]
  for(order in list(1:2, 2:1)){
    overlap <- BayesTools:::.bt_r2_orbit_workers(list(first_only, report(c(10, 3), c(9, 3)))[order])
    expect_identical(overlap$id, 1:2)
    expect_identical(overlap$status, c("owned", "mixed"))
    expect_identical(overlap$proposals, c(14, 3))
    expect_identical(overlap$claimed, c(4L, NA))
    expect_identical(overlap$reason[2L], paste0("worker ", 1:2, ": ", c("not reported", "declined (x)")[order],
                                                collapse = "; "))
  }

  # runs: the decision of the latest run, counters summed (a run that declined
  # counts no moves)
  declined_first <- report(c(0, 0), c(0, 0), status = c("declined", "declined"), reason = c("z", "x"),
                           embedded = c(NA, NA), claimed = c(4L, 0L))
  runs <- BayesTools:::.bt_r2_orbit_runs(declined_first, report(c(6, 0), c(5, 0)))
  expect_identical(runs$status, c("owned", "declined"))
  expect_identical(runs$reason, c(NA, "x"))
  expect_identical(runs$proposals, c(6, 0))
  expect_identical(BayesTools:::.bt_r2_orbit_runs(NULL, declined_first), declined_first)
  # a core the latest run does not report is "not reported", its counters
  # kept, unless the run continued the same compiled model
  owned_first <- report(c(6, 0), c(5, 0))
  for(latest in list(NULL, report(c(2, 0), c(2, 0))[1L, ])){
    later <- BayesTools:::.bt_r2_orbit_runs(owned_first, latest)
    later <- later[order(later$id), ]
    expect_identical(later$status, c(if(is.null(latest)) "not reported" else "owned", "not reported"))
    expect_identical(later$reason, c(NA_character_, NA_character_))
    expect_identical(later$claimed, c(if(is.null(latest)) NA_integer_ else 4L, NA_integer_))
    expect_identical(later$proposals, c(if(is.null(latest)) 6 else 8, 0))
  }
  continued <- BayesTools:::.bt_r2_orbit_runs(owned_first, report(c(2, 0), c(2, 0))[1L, ], continued = TRUE)
  expect_identical(continued$status[order(continued$id)], c("owned", "declined"))
  expect_identical(continued$proposals[order(continued$id)], c(8, 0))
  # a continued run keeps the earlier decision of every core and adds only
  # its counters: a worker whose native store dropped a decline it reported
  # omits the core, and the workers' report, in either order, has it "mixed"
  both <- BayesTools:::.bt_r2_orbit_workers(list(owned_first, owned_first))
  for(order in list(1:2, 2:1)){
    fresh <- BayesTools:::.bt_r2_orbit_workers(list(report(c(2, 0), c(2, 0))[1L, ], report(c(3, 0), c(3, 0)))[order])
    expect_identical(fresh$status, c("owned", "mixed"))
    kept <- BayesTools:::.bt_r2_orbit_runs(both, fresh, continued = TRUE)
    kept <- kept[order(kept$id), ]
    expect_identical(kept$status, c("owned", "declined"))
    expect_identical(kept$reason, c(NA, "x"))
    expect_identical(kept$embedded, c("a", NA))
    expect_identical(kept$claimed, c(4L, 0L))
    expect_identical(kept$proposals, c(17, 0))
    expect_identical(kept$accepted, c(15, 0))
    # a run that compiled the models again: the decisions of its workers
    rebuilt <- BayesTools:::.bt_r2_orbit_runs(both, fresh)
    expect_identical(rebuilt$status[order(rebuilt$id)], c("owned", "mixed"))
  }
  # a core the earlier report lacks: the decision of the continued run
  added <- BayesTools:::.bt_r2_orbit_runs(owned_first[1L, ], owned_first, continued = TRUE)
  expect_identical(added$status[order(added$id)], c("owned", "declined"))
  expect_identical(added$reason[order(added$id)], c(NA, "x"))
  expect_identical(added$proposals[order(added$id)], c(12, 0))
  # a core first not reported, then owned: the counters of the run that has them
  not_first <- BayesTools:::.bt_r2_orbit_runs(owned_first[2L, ], owned_first)
  expect_identical(BayesTools:::.bt_r2_orbit_runs(BayesTools:::.bt_r2_orbit_runs(owned_first, NULL), owned_first)$proposals,
                   c(12, 0))
  expect_identical(not_first$status[order(not_first$id)], c("owned", "declined"))
  expect_identical(not_first$proposals[order(not_first$id)], c(6, 0))

  record <- BayesTools:::.bt_r2_orbit_record(declared, merged)
  expect_identical(record$status, c("owned", "declined"))
  expect_identical(record$reason, c(NA, "x"))
  extended <- BayesTools:::.bt_r2_orbit_record_extend(record, report(c(1, 0), c(1, 0)))
  expect_identical(extended$proposals, c(16, 0))
  # owned, then a successful extension without a report: "not reported", the
  # counters kept (a JAGS_extend() call whose extensions all failed returns
  # the input fit with its record, certified in 'R2-orbit'); not reported,
  # then an owned extension: its counters
  unreported <- BayesTools:::.bt_r2_orbit_record_extend(record, NULL)
  expect_identical(unreported$status, rep("not reported", 2L))
  expect_identical(c(unreported$reason, unreported$embedded), rep(NA_character_, 4L))
  expect_identical(unreported$claimed, rep(NA_integer_, 2L))
  expect_identical(unreported$proposals, c(15, 0))
  expect_identical(BayesTools:::.bt_r2_orbit_record_extend(record, merged[2L, ])$status, c("not reported", "declined"))
  reported <- BayesTools:::.bt_r2_orbit_record_extend(BayesTools:::.bt_r2_orbit_record(declared, NULL),
                                                       report(c(3, 0), c(2, 0)))
  expect_identical(reported$status, c("owned", "declined"))
  expect_identical(reported$embedded, c("a", NA))
  expect_identical(reported$proposals, c(3, 0))
  expect_identical(reported$accepted, c(2, 0))
  # an extension that decides otherwise: its decision, the counters summed
  changed <- BayesTools:::.bt_r2_orbit_record_extend(record, report(c(0, 3), c(0, 2), status = c("declined", "owned"),
                                                                    reason = c("z", NA), embedded = c(NA, "b"),
                                                                    claimed = c(4L, 3L)))
  expect_identical(changed$status, c("declined", "owned"))
  expect_identical(changed$reason, c("z", NA))
  expect_identical(changed$embedded, c(NA, "b"))
  expect_identical(changed$claimed, c(4L, 3L))
  expect_identical(changed$proposals, c(15, 3))
  expect_identical(BayesTools:::.bt_r2_orbit_record(declared, NULL)$status, rep("not reported", 2L))
})
