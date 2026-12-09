skip_if_not_test_profile("unit")

# The orbit sampler of the full-model R-squared under gate_action = "remove"
# (prototype behind the internal option BayesTools.prototype_R2_orbit,
# src/samplers/BTR2Orbit.h): its kernel for the open share S = E_o / E given
# W_o = T / (1 - T), run through the package's test entry
# BayesTools_r2_orbit_kernel (the C++ code the sampler runs, with R's
# generator), against quadrature of the conditional density; the
# declarations JAGS_fit() hands the backend with the option on; and their
# absence with the option off and under sampler_policy = "jags". The live
# fits (prior-only laws, a Gaussian model against the stock samplers, the
# guard, extension and bridge sampling) are certified in the 'R2-orbit' case.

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
# sampling) for the list of its 'arguments', with the prototype option at
# 'option' (NULL: unset).
.orbit_capture <- function(option, arguments){
  call <- NULL
  testthat::local_mocked_bindings(
    .JAGS_run_backend = function(fun, model_call){
      call <<- model_call
      stop(structure(class = c("captured_call", "condition"), list(message = "", call = NULL)))
    },
    .JAGS_load_modules = function(jags_modules, ...) invisible(TRUE),
    .package = "BayesTools"
  )
  withr::local_options(BayesTools.prototype_R2_orbit = option)
  tryCatch(do.call(JAGS_fit, arguments), captured_call = function(e) NULL)
  call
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

test_that("with the option off the backend input has no orbit declaration, and with it on only the marker is added", {

  skip_if_not_installed("rjags")
  models <- list(
    gated = .orbit_arguments(prior_R2(inclusion = prior("spike", list(0.5)), gate_action = "remove")),
    spike = .orbit_arguments(prior_R2(total = prior_spike_and_slab(prior("beta", list(1, 1)),
                                                                   prior_inclusion = prior("spike", list(0.5))))),
    absent = .orbit_arguments(prior_R2(terms = c("x1", "x2", "x3"), allocation = R2_dirichlet(c(x1 = 0.05, x2 = 1, x3 = 2)),
                                       total = prior("beta", list(5, 2))), formula = ~ x1 + x3)
  )
  for(name in names(models)){
    arguments <- models[[name]]
    unset <- .orbit_capture(NULL, arguments)
    off <- .orbit_capture(FALSE, arguments)
    on <- .orbit_capture(TRUE, arguments)
    expect_identical(unset$model, off$model, label = name)
    expect_identical(unset$data, off$data, label = name)
    expect_length(.orbit_lines(off$model), 0L)
    expect_false(any(startsWith(names(off$data), "BayesTools_")))

    marker <- .orbit_lines(on$model)
    expect_length(marker, 1L)
    expect_identical(sub(paste0("  ", marker, "\n"), "", on$model, fixed = TRUE), off$model, label = name)
    expect_identical(on$data[names(on$data) != "BayesTools_orbit_1"], off$data, label = name)
    expect_identical(on$data$BayesTools_orbit_1, 0)

    # "jags" drops the declaration
    jags_off <- .orbit_capture(FALSE, c(arguments, list(sampler_policy = "jags")))
    jags_on <- .orbit_capture(TRUE, c(arguments, list(sampler_policy = "jags")))
    expect_identical(jags_on$model, jags_off$model, label = name)
    expect_identical(jags_on$data, jags_off$data, label = name)
  }
})

test_that("the declaration names the total, every Gamma coordinate, the open flags, the Beta parameters and the shapes", {

  skip_if_not_installed("rjags")
  gated <- .orbit_capture(TRUE, .orbit_arguments(prior_R2(inclusion = prior("spike", list(0.5)), gate_action = "remove")))
  expect_identical(.orbit_lines(gated$model), paste0(
    "BayesTools_orbit_1 ~ dbt_r2_orbit(mu_R2_variable, prior_par_eta_mu_R2_allocation[1:3], ",
    "c(mu_R2_gate[1], mu_R2_gate[2], mu_R2_gate[3]), c(1, 1), c(1, 1, 1), 1)"))

  # a spike on the total: every unit is open with the budget indicator
  spike <- .orbit_capture(TRUE, .orbit_arguments(prior_R2(
    total = prior_spike_and_slab(prior("beta", list(2, 3)), prior_inclusion = prior("spike", list(0.5))),
    allocation = R2_dirichlet(c(x1 = 0.5, x2 = 1, x3 = 2)))))
  expect_identical(.orbit_lines(spike$model), paste0(
    "BayesTools_orbit_1 ~ dbt_r2_orbit(mu_R2_variable, prior_par_eta_mu_R2_allocation[1:3], ",
    "c(mu_R2_indicator, mu_R2_indicator, mu_R2_indicator), c(2, 3), c(0.5, 1, 2), 1)"))

  # an absent unit without gates: its open flag is 0
  absent <- .orbit_capture(TRUE, .orbit_arguments(prior_R2(terms = c("x1", "x2", "x3")), formula = ~ x1 + x2))
  expect_match(.orbit_lines(absent$model), "c(1, 1, 0), c(1, 1), c(1, 1, 1), 1)", fixed = TRUE)
})

test_that("cores of one unit, cores that redistribute and budgets without a core are not declared", {

  skip_if_not_installed("rjags")
  # a budget without gates, spike or absent term has no core: its total is the full-model R-squared
  ungated <- .orbit_capture(TRUE, .orbit_arguments(prior_R2(allocation = R2_dirichlet(c(x1 = 0.05, x2 = 1, x3 = 2)))))
  expect_identical(ungated, .orbit_capture(FALSE, .orbit_arguments(prior_R2(allocation = R2_dirichlet(c(x1 = 0.05, x2 = 1, x3 = 2))))))
  one <- .orbit_capture(TRUE, .orbit_arguments(prior_R2(inclusion = prior("spike", list(0.5))), formula = ~ x1))
  expect_length(.orbit_lines(one$model), 0L)
  redistribute <- .orbit_capture(TRUE, .orbit_arguments(prior_R2(inclusion = prior("spike", list(0.5)),
                                                                 gate_action = "redistribute")))
  expect_length(.orbit_lines(redistribute$model), 0L)
  expect_false(any(startsWith(names(redistribute$data), "BayesTools_")))
})

test_that("the orbit marker name is reserved with the option on and refused under 'jags'", {

  skip_if_not_installed("rjags")
  arguments <- .orbit_arguments(prior_R2(inclusion = prior("spike", list(0.5))))
  arguments$data$BayesTools_orbit_1 <- 1
  expect_error(.orbit_capture(TRUE, arguments), "BayesTools_orbit_1",
               class = "BayesTools_sampler_declaration_error")
  expect_error(BayesTools:::.bt_sampler_policy_check_markers(
    "model{ m ~ dbt_r2_orbit(r, eta[1:2], c(1, 1), c(1, 1), c(1, 1), 1) }"),
    "dbt_r2_orbit", class = "BayesTools_sampler_policy_error")
})

test_that("the record of a fit sums the counters of workers and extensions", {

  declared <- data.frame(id = 1:2, marker = paste0("BayesTools_orbit_", 1:2), prior = c("mu_R2", "nu_R2"),
                         total = c("mu_R2_variable", "nu_R2_variable"), units = c(3L, 2L), stringsAsFactors = FALSE)
  report <- function(proposals, accepted){
    out <- data.frame(id = 1:2, status = c("owned", "declined"), reason = c(NA, "x"), embedded = c("a", NA),
                      units = c(3L, 2L), claimed = c(4L, 0L), stringsAsFactors = FALSE)
    for(count in BayesTools:::.bt_r2_orbit_counts) out[[count]] <- 0
    out$proposals <- proposals
    out$accepted <- accepted
    out
  }
  merged <- BayesTools:::.bt_r2_orbit_add(report(c(10, 0), c(9, 0)), NULL, report(c(5, 0), c(5, 0)))
  expect_identical(merged$proposals, c(15, 0))
  expect_identical(merged$accepted, c(14, 0))
  expect_null(BayesTools:::.bt_r2_orbit_add(NULL, NULL))

  record <- BayesTools:::.bt_r2_orbit_record(declared, merged)
  expect_identical(record$status, c("owned", "declined"))
  expect_identical(record$reason, c(NA, "x"))
  extended <- BayesTools:::.bt_r2_orbit_record_extend(record, report(c(1, 0), c(1, 0)))
  expect_identical(extended$proposals, c(16, 0))
  expect_identical(BayesTools:::.bt_r2_orbit_record(declared, NULL)$status, rep("not reported", 2L))
})
