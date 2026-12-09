skip_if_not_test_profile("certification")
skip_if_not_installed("rjags")
skip_if_not_installed("bridgesampling")

# The orbit sampler of the full-model R-squared under gate_action = "remove"
# (prototype behind the option BayesTools.prototype_R2_orbit) in live fits.
# Prior-only fits must reproduce the prior: the total r ~ Beta(a, b), the
# configuration probabilities, and the realized R-squared T given the
# configuration, whose law is P(T / (1 - T) <= w | c) = E_r[pbeta(w (1 - r) /
# r, A_o, A_c)] by quadrature over r ~ Beta(a, b). A Gaussian model with
# three gated terms must agree with the stock samplers (option off), and r
# with its Rao-Blackwell estimate E[r | T, open] (quadrature of p(S | W_o)),
# with the option on and off; a model whose own syntax reads the full-model
# R-squared must keep its posterior with acceptance below one. Frequencies
# are compared with their expectations on 4 x 10000 draws with the standard
# errors of the indicator series' effective sample sizes: every
# standardized difference must be below 4.5 (about 200 comparisons; the
# probability of one exceeding 4.5 by chance is about 0.001). The posterior
# means of the option-on and option-off fits are compared with the combined
# Monte Carlo errors at the same bound, and the log marginal likelihoods of
# bridge sampling with the larger of the median bridge MCSE and the spread
# of 3 repetitions. The factory's declines are checked on hand-written
# declarations in models compiled directly, with the record the package
# reads.

.orbit_cert_bound <- 4.5

.orbit_cert_data <- local({
  set.seed(20261209)
  n <- 100L
  data <- data.frame(x1 = stats::rnorm(n), x2 = stats::rnorm(n), x3 = stats::rnorm(n))
  data$y <- 0.4 * data$x1 + 0.2 * data$x2 + stats::rnorm(n)
  data
})

.orbit_cert_gaussian <- "model{\n  for(i in 1:N){\n    y[i] ~ dnorm(mu[i], pow(sigma, -2))\n  }\n}\n"

# A fit of the formula mu ~ 'formula' with the budget 'R2'; without
# 'syntax', a prior-only fit (no likelihood).
.orbit_cert_fit <- function(option, R2, formula = ~ x1 + x2 + x3, syntax = NULL, data = NULL,
                            chains = 4, sample = 10000, seed = 1, ...){
  withr::local_options(BayesTools.prototype_R2_orbit = option)
  prior_only <- is.null(syntax)
  fit <- JAGS_fit(
    model_syntax = if(prior_only) "model{\n}\n" else syntax,
    data = if(prior_only) NULL else c(list(y = .orbit_cert_data$y, N = nrow(.orbit_cert_data)), data),
    # (the coefficients are scaled by sigma, a prior draw in a prior-only fit)
    prior_list = list(sigma = prior("normal", list(0, 2), list(0, Inf))),
    formula_list = list(mu = formula), formula_data_list = list(mu = .orbit_cert_data[c("x1", "x2", "x3")]),
    formula_prior_list = list(mu = list(intercept = prior("normal", list(0, 2)), R2 = R2)),
    chains = chains, adapt = 500, burnin = 1000, sample = sample, seed = seed, silent = TRUE, ...)
  expect_false(inherits(fit, "error"))
  fit
}

.orbit_cert_draws <- function(fit, columns){
  lapply(fit$mcmc, function(chain) as.matrix(chain)[, columns, drop = FALSE])
}

# The standardized difference of the mean of an indicator (or any) series,
# kept per chain, from 'expected', with the standard error from its
# effective sample size.
.orbit_cert_z <- function(series, expected){
  values <- unlist(series)
  if(stats::sd(values) == 0){
    return(if(mean(values) == expected) 0 else Inf)
  }
  ess <- sum(coda::effectiveSize(coda::mcmc.list(lapply(series, coda::mcmc))))
  (mean(values) - expected) / (stats::sd(values) / sqrt(max(ess, 1)))
}

# The configuration and realized quantities of each draw of a fit: the open
# flags (a unit is open when its allocation is positive), r, and T.
.orbit_cert_state <- function(fit, units = 3L){
  allocation <- paste0("mu_R2_allocation[", seq_len(units), "]")
  lapply(fit$mcmc, function(chain){
    chain <- as.matrix(chain)
    list(open = chain[, allocation, drop = FALSE] > 0, r = chain[, "mu_R2_variable"], T = chain[, "mu_R2"])
  })
}

# P(log(T / (1 - T)) <= log_w | c) for the open and closed concentrations
# A_o and A_c (both positive): T / (1 - T) = W S with S ~ Beta(A_o, A_c), so
# the probability is E_r[pbeta(w (1 - r) / r, A_o, A_c)], by quadrature over
# u = logit(r) (where w (1 - r) / r = exp(log_w - u)), split at -30, 30
# (the bulk of r) and at log_w.
.orbit_cert_T_cdf <- function(log_w, a, b, A_o, A_c){
  f <- function(u){
    log_r <- stats::plogis(u, log.p = TRUE)
    log_1mr <- stats::plogis(u, lower.tail = FALSE, log.p = TRUE)
    stats::pbeta(pmin(1, exp(log_w - u)), A_o, A_c) *
      exp(a * log_r + b * log_1mr - lbeta(a, b))
  }
  points <- c(-Inf, sort(unique(c(-30, 30, if(abs(log_w) < 30) log_w))), Inf)
  sum(vapply(seq_len(length(points) - 1L), function(k){
    stats::integrate(f, points[k], points[k + 1L], rel.tol = 1e-9, subdivisions = 2000L)$value
  }, numeric(1)))
}

.orbit_cert_T_quantile <- function(level, a, b, A_o, A_c){
  stats::uniroot(function(x) .orbit_cert_T_cdf(x, a, b, A_o, A_c) - level, c(-50, 50), extendInt = "upX",
                 tol = 1e-10)$root
}

# The checks of a prior-only fit: r ~ Beta(a, b) at five levels; each
# configuration's frequency against 'probability' (a function of the open
# flags); T exactly r when every unit is open and 0 when none is, and its
# conditional law at three levels in each configuration with both open and
# closed units of prior probability at least 0.02.
.orbit_cert_prior_checks <- function(fit, a, b, alpha, probability, label){

  state <- .orbit_cert_state(fit, length(alpha))
  for(level in c(0.1, 0.25, 0.5, 0.75, 0.9)){
    q <- stats::qbeta(level, a, b)
    z <- .orbit_cert_z(lapply(state, function(s) as.numeric(s$r <= q)), level)
    expect_lt(abs(z), .orbit_cert_bound, label = paste0(label, ": r at level ", level))
  }
  configurations <- as.matrix(expand.grid(rep(list(c(FALSE, TRUE)), length(alpha))))
  for(k in seq_len(nrow(configurations))){
    open <- configurations[k, ]
    p <- probability(open)
    in_configuration <- lapply(state, function(s) apply(s$open == matrix(open, nrow(s$open), length(open), byrow = TRUE), 1L, all))
    name <- paste0(label, ": configuration ", paste(as.integer(open), collapse = ""))
    z <- .orbit_cert_z(lapply(in_configuration, as.numeric), p)
    expect_lt(abs(z), .orbit_cert_bound, label = name)
    if(p == 0){
      next
    }
    if(all(open)){
      # (T = r / (1 - r + r) in floating point)
      expect_lt(max(0, unlist(Map(function(s, hit) abs(s$T[hit] - s$r[hit]), state, in_configuration))), 1e-12, label = name)
      next
    }
    if(!any(open)){
      expect_true(all(unlist(Map(function(s, hit) s$T[hit] == 0, state, in_configuration))), label = name)
      next
    }
    if(p < 0.02){
      next
    }
    A_o <- sum(alpha[open])
    A_c <- sum(alpha[!open])
    for(level in c(0.25, 0.5, 0.75)){
      log_w <- .orbit_cert_T_quantile(level, a, b, A_o, A_c)
      z <- .orbit_cert_z(Map(function(s, hit) as.numeric(hit & (log(s$T) - log1p(-s$T) <= log_w)), state, in_configuration),
                         p * level)
      expect_lt(abs(z), .orbit_cert_bound, label = paste0(name, ", T at level ", level))
    }
  }
  record <- attr(fit, "sampler_declarations")$r2_orbit
  expect_identical(record$status, "owned", label = label)
  expect_identical(record$accepted, record$proposals, label = label)
  .orbit_cert_partition(record, label)
  record
}

# The counters partition the moves (src/samplers/BTR2Orbit.cc).
.orbit_cert_partition <- function(record, label){
  moves <- record$moves_closed + record$moves_open + record$moves_orbit
  expect_identical(moves, record$rejected_domain + record$proposals, label = label)
  expect_identical(record$proposals, record$accepted + record$rejected_likelihood, label = label)
  expect_identical(record$exhausted, 0, label = label)
}

test_that("prior-only fits reproduce the prior of the full-model R-squared and of the configurations", {

  beta_binomial <- function(open) 1 / ((length(open) + 1) * choose(length(open), sum(open)))
  cases <- list(
    fixed_gates = list(
      R2 = prior_R2(inclusion = prior("spike", list(0.5))), a = 1, b = 1, alpha = c(1, 1, 1),
      probability = function(open) 0.5^length(open)),
    a_greater_A = list(
      R2 = prior_R2(total = prior("beta", list(5, 2)), inclusion = prior("spike", list(0.4))), a = 5, b = 2,
      alpha = c(1, 1, 1), probability = function(open) prod(ifelse(open, 0.4, 0.6))),
    a_equal_A = list(
      R2 = prior_R2(total = prior("beta", list(3, 2)), inclusion = prior("spike", list(0.5))), a = 3, b = 2,
      alpha = c(1, 1, 1), probability = function(open) 0.5^length(open)),
    spike = list(
      R2 = prior_R2(total = prior_spike_and_slab(prior("beta", list(2, 3)), prior_inclusion = prior("spike", list(0.5))),
                    allocation = R2_dirichlet(c(x1 = 0.5, x2 = 1, x3 = 2))), a = 2, b = 3, alpha = c(0.5, 1, 2),
      probability = function(open) if(all(open) || !any(open)) 0.5 else 0),
    shared_rate = list(
      R2 = prior_R2(inclusion = prior("beta", list(1, 1))), a = 1, b = 1, alpha = c(1, 1, 1),
      probability = beta_binomial),
    absent = list(
      R2 = prior_R2(terms = c("x1", "x2", "x3"), total = prior("beta", list(1.5, 2))), formula = ~ x1 + x2,
      a = 1.5, b = 2, alpha = c(1, 1, 1), probability = function(open) as.numeric(all(open == c(TRUE, TRUE, FALSE)))),
    small_alpha = list(
      R2 = prior_R2(allocation = R2_dirichlet(c(x1 = 0.05, x2 = 0.05, x3 = 0.05)), inclusion = prior("spike", list(0.5))),
      a = 1, b = 1, alpha = c(0.05, 0.05, 0.05), probability = function(open) 0.5^length(open))
  )
  records <- list()
  for(name in names(cases)){
    case <- cases[[name]]
    fit <- .orbit_cert_fit(TRUE, case$R2, formula = if(is.null(case$formula)) ~ x1 + x2 + x3 else case$formula,
                           seed = match(name, names(cases)))
    expect_true("BayesTools::R2Orbit" %in% fit$samplers$Sampler, label = name)
    records[[name]] <- .orbit_cert_prior_checks(fit, case$a, case$b, case$alpha, case$probability, name)
  }
  # the moves that each case exercises
  expect_gt(records$fixed_gates$moves_orbit, 0)
  expect_gt(records$fixed_gates$moves_closed, 0)
  expect_gt(records$fixed_gates$moves_open, 0)
  expect_identical(records$fixed_gates$exact_draws, 0)
  expect_identical(records$a_equal_A$exact_draws, records$a_equal_A$moves_orbit)
  expect_identical(records$spike$moves_orbit, 0)
  expect_identical(records$absent$moves_orbit, records$absent$proposals)
})

# E[r | T, open] of each draw: a / (a + b) when no unit is open, T when every
# unit is, and otherwise the mean of W_o / (S + W_o) under p(S | W_o)
# (quadrature in theta = logit(S), as in the unit tests).
.orbit_cert_rao_blackwell <- function(T, open, a, b, alpha){

  if(!any(open)) return(a / (a + b))
  if(all(open)) return(T)
  A_o <- sum(alpha[open])
  A_c <- sum(alpha[!open])
  log_w <- log(T) - log1p(-T)
  log_density <- function(theta){
    log_s <- stats::plogis(theta, log.p = TRUE)
    log_s_w <- pmax(log_s, log_w) + log1p(exp(-abs(log_s - log_w)))
    (A_o + b) * log_s + A_c * stats::plogis(theta, lower.tail = FALSE, log.p = TRUE) - (a + b) * log_s_w
  }
  mode <- stats::optimize(log_density, c(-60, 60), maximum = TRUE)$maximum
  top <- log_density(mode)
  piece <- function(f) stats::integrate(f, -Inf, mode, rel.tol = 1e-9)$value + stats::integrate(f, mode, Inf, rel.tol = 1e-9)$value
  ratio <- function(theta){
    log_s <- stats::plogis(theta, log.p = TRUE)
    exp(log_w - (pmax(log_s, log_w) + log1p(exp(-abs(log_s - log_w)))))
  }
  piece(function(theta) ratio(theta) * exp(log_density(theta) - top)) / piece(function(theta) exp(log_density(theta) - top))
}

.orbit_cert_rao_blackwell_z <- function(fit, a, b, alpha, thin = 4L){
  state <- .orbit_cert_state(fit, length(alpha))
  differences <- lapply(state, function(s){
    keep <- seq(1L, length(s$r), by = thin)
    vapply(keep, function(i) s$r[i] - .orbit_cert_rao_blackwell(s$T[i], s$open[i, ], a, b, alpha), numeric(1))
  })
  .orbit_cert_z(differences, 0)
}

.orbit_cert_compare_means <- function(on, off, columns, label){
  for(column in columns){
    m <- vapply(list(on, off), function(fit){
      series <- lapply(fit$mcmc, function(chain) as.numeric(as.matrix(chain)[, column]))
      values <- unlist(series)
      ess <- sum(coda::effectiveSize(coda::mcmc.list(lapply(series, coda::mcmc))))
      c(mean(values), stats::sd(values) / sqrt(max(ess, 1)))
    }, numeric(2))
    z <- (m[1L, 1L] - m[1L, 2L]) / sqrt(m[2L, 1L]^2 + m[2L, 2L]^2)
    expect_lt(abs(z), .orbit_cert_bound, label = paste0(label, ": ", column))
  }
}

test_that("a Gaussian model with three gated terms keeps its posterior", {

  R2 <- prior_R2(total = prior("beta", list(1.5, 2)), inclusion = prior("spike", list(0.5)))
  on <- .orbit_cert_fit(TRUE, R2, syntax = .orbit_cert_gaussian, seed = 11)
  off <- .orbit_cert_fit(FALSE, R2, syntax = .orbit_cert_gaussian, seed = 12)
  columns <- c("mu_R2_full", "mu_R2", "mu_R2_variable", "mu_x1", "mu_x2", "mu_x3", "sigma",
               paste0("mu_R2_gate[", 1:3, "]"), paste0("prior_par_eta_mu_R2_allocation[", 1:3, "]"))
  .orbit_cert_compare_means(on, off, columns, "gaussian")
  for(fit in list(on = on, off = off)){
    expect_lt(abs(.orbit_cert_rao_blackwell_z(fit, 1.5, 2, c(1, 1, 1))), .orbit_cert_bound)
  }
  record <- attr(on, "sampler_declarations")$r2_orbit
  expect_identical(record$status, "owned")
  expect_identical(record$accepted, record$proposals)
  .orbit_cert_partition(record, "gaussian")
  expect_null(attr(off, "sampler_declarations")$r2_orbit)
  expect_false("BayesTools::R2Orbit" %in% off$samplers$Sampler)
})

test_that("a model that reads the full-model R-squared keeps its posterior with acceptance below one", {

  syntax <- "model{\n  for(i in 1:N){\n    y[i] ~ dnorm(mu[i], pow(sigma, -2))\n  }\n  z ~ dnorm(mu_R2_full, 25)\n}\n"
  R2 <- prior_R2(total = prior("beta", list(1.5, 2)), inclusion = prior("spike", list(0.5)))
  on <- .orbit_cert_fit(TRUE, R2, syntax = syntax, data = list(z = 0.6), seed = 21)
  off <- .orbit_cert_fit(FALSE, R2, syntax = syntax, data = list(z = 0.6), seed = 22)
  .orbit_cert_compare_means(on, off, c("mu_R2_full", "mu_R2", "mu_x1", "mu_x2", "mu_x3",
                                       paste0("mu_R2_gate[", 1:3, "]")), "guard")
  record <- attr(on, "sampler_declarations")$r2_orbit
  expect_identical(record$status, "owned")
  expect_gt(record$rejected_likelihood, 0)
  expect_gt(record$accepted, 0)
  .orbit_cert_partition(record, "guard")
})

test_that("the owner composes with extension, parallel workers and bridge sampling", {

  R2 <- prior_R2(terms = c("x1", "x2", "x3"), total = prior("beta", list(1.5, 2)))
  formula <- ~ x1 + x2
  on <- .orbit_cert_fit(TRUE, R2, formula = formula, syntax = .orbit_cert_gaussian, chains = 2, sample = 5000, seed = 31)
  off <- .orbit_cert_fit(FALSE, R2, formula = formula, syntax = .orbit_cert_gaussian, chains = 2, sample = 5000, seed = 32)

  # the owner claims the total and every Gamma coordinate, absent ones included
  claimed <- on$samplers$Node[on$samplers$Sampler == "BayesTools::R2Orbit"]
  expect_setequal(claimed, c("mu_R2_full", paste0("prior_par_eta_mu_R2_allocation[", 1:3, "]")))
  record <- attr(on, "sampler_declarations")$r2_orbit
  expect_identical(record$embedded, paste(rep("base::RealSlicer", 4L), collapse = ","))
  expect_identical(record$claimed, 4L)
  # one move per iteration of each chain: adaptation, burn-in (with any
  # extension of the readiness check) and sampling
  expect_identical(record$moves_orbit, 2 * (500 + on$burnin + on$sample))

  control <- list(max_Rhat = NULL, min_ESS = NULL, max_error = NULL, max_SD_error = NULL,
                  max_time = list(time = 120, unit = "secs"), sample_extend = 1000, restarts = 1, max_extend = 1)
  extended <- withr::with_options(list(BayesTools.prototype_R2_orbit = TRUE),
                                  JAGS_extend(on, autofit_control = control, silent = TRUE))
  extended_record <- attr(extended, "sampler_declarations")$r2_orbit
  expect_gt(extended_record$proposals, record$proposals + 2 * 1000 - 1)
  .orbit_cert_partition(extended_record, "extension")

  parallel <- .orbit_cert_fit(TRUE, R2, formula = formula, syntax = .orbit_cert_gaussian, chains = 2, sample = 1000,
                              seed = 33, parallel = TRUE, cores = 2)
  parallel_record <- attr(parallel, "sampler_declarations")$r2_orbit
  expect_identical(parallel_record$status, "owned")
  expect_identical(parallel_record$moves_orbit, 2 * (500 + parallel$burnin + parallel$sample))

  logml <- lapply(list(on = on, off = off), function(fit){
    marglik <- JAGS_bridgesampling(fit,
      log_posterior = function(parameters, data) sum(stats::dnorm(data$y, parameters[["mu"]], parameters[["sigma"]], log = TRUE)),
      data = list(y = .orbit_cert_data$y, N = nrow(.orbit_cert_data)),
      prior_list = list(sigma = prior("normal", list(0, 2), list(0, Inf))), formula_list = list(mu = formula),
      formula_data_list = list(mu = .orbit_cert_data[c("x1", "x2", "x3")]),
      formula_prior_list = list(mu = list(intercept = prior("normal", list(0, 2)), R2 = R2)), repetitions = 3, seed = 9)
    c(marglik$logml, max(stats::median(marglik$repetitions$mcse), stats::sd(marglik$repetitions$logml) / sqrt(3)))
  })
  expect_lt(abs(logml$on[1L] - logml$off[1L]) / sqrt(logml$on[2L]^2 + logml$off[2L]^2), .orbit_cert_bound)

  # a core of one unit and a core that redistributes have no owner
  one <- .orbit_cert_fit(TRUE, prior_R2(inclusion = prior("spike", list(0.5))), formula = ~ x1,
                         syntax = .orbit_cert_gaussian, chains = 1, sample = 200, seed = 34)
  redistribute <- .orbit_cert_fit(TRUE, prior_R2(inclusion = prior("spike", list(0.5)), gate_action = "redistribute"),
                                  syntax = .orbit_cert_gaussian, chains = 1, sample = 200, seed = 35)
  for(fit in list(one, redistribute)){
    expect_false("BayesTools::R2Orbit" %in% fit$samplers$Sampler)
    expect_identical(NROW(attr(fit, "sampler_declarations")$r2_orbit), 0L)
  }
})

# Hand-written declarations compiled directly with the module: the factory's
# decision for each marker, and the counters of the moves it then runs.
.orbit_cert_declare <- function(lines, data = list(), iterations = 50L){
  syntax <- paste0("model{\n", paste0("  ", lines, collapse = "\n"), "\n}\n")
  connection <- textConnection(syntax)
  on.exit(close(connection))
  .bt_r2_orbit_reset()
  model <- rjags::jags.model(connection, data = data, n.chains = 1L, n.adapt = 0L, quiet = TRUE,
                             inits = list(.RNG.name = "base::Mersenne-Twister", .RNG.seed = 1L))
  stats::update(model, n.iter = iterations, progress.bar = "none")
  list(report = .bt_r2_orbit_take(), samplers = rjags::list.samplers(model))
}

test_that("the factory declines declarations it cannot verify and records why", {

  expect_true(.BayesTools_load_module(quiet = TRUE))
  core <- function(total = "r ~ dbeta(1, 1)", eta = "eta[u] ~ dgamma(1, 1)",
                   marker = "m ~ dbt_r2_orbit(r, eta[1:3], c(g[1], g[2], g[3]), c(1, 1), c(1, 1, 1), 1)",
                   extra = character()){
    c(total, paste0("for(u in 1:3){ ", eta, " }"), "for(u in 1:3){ g[u] ~ dbern(0.5) }",
      "W_o <- r / (1 - r) * inprod(g, eta) / sum(eta)", "realized <- W_o / (1 + W_o)",
      "y ~ dnorm(realized, 100)", marker, extra)
  }
  data <- list(y = 0.3, m = 0)
  decision <- function(lines, data_extra = list()){
    out <- .orbit_cert_declare(lines, c(data, data_extra))
    out$report
  }

  owned <- decision(core())
  expect_identical(owned$status, "owned")
  .orbit_cert_partition(owned, "hand-written")

  declines <- list(
    `the total: not an untruncated dbeta with fixed parameters` =
      core(total = "r ~ dbeta(1, 1) T(0.01, )"),
    `the total: not an untruncated dbeta with fixed parameters` =
      core(total = c("ra ~ dgamma(1, 1)", "r ~ dbeta(ra, 1)")),
    `a Gamma coordinate: not an untruncated dgamma(shape, 1) with a fixed shape` =
      core(eta = "eta[u] ~ dgamma(1, 2)"),
    `declaration: the Beta parameters differ from the total's` =
      core(marker = "m ~ dbt_r2_orbit(r, eta[1:3], c(g[1], g[2], g[3]), c(2, 1), c(1, 1, 1), 1)"),
    `declaration: the shapes differ from the Gamma coordinates'` =
      core(marker = "m ~ dbt_r2_orbit(r, eta[1:3], c(g[1], g[2], g[3]), c(1, 1), c(1, 1, 2), 1)"),
    `the open flags depend on a node of the core` =
      core(marker = "m ~ dbt_r2_orbit(r, eta[1:3], c(step(r - 0.5), g[2], g[3]), c(1, 1), c(1, 1, 1), 1)"),
    `declaration: id` =
      core(marker = "m ~ dbt_r2_orbit(r, eta[1:3], c(g[1], g[2], g[3]), c(1, 1), c(1, 1, 1), 1.5)"),
    `a node of the core has a gate marker` =
      core(extra = "gm ~ dbt_gate(eta[1], 1)")
  )
  for(k in seq_along(declines)){
    report <- decision(declines[[k]], if(any(grepl("gm ~", declines[[k]], fixed = TRUE))) list(gm = 0) else list())
    expect_identical(report$status, "declined", label = names(declines)[k])
    expect_identical(report$reason, names(declines)[k], label = names(declines)[k])
  }

  # a declared block with the total: its other node joins the claimed set and
  # the block's sampler is embedded (JAGS_fit() declares no such block yet:
  # sampler_blocks declines the leaves of an R-squared budget)
  blocked <- .orbit_cert_declare(core(extra = c("other ~ dnorm(0, 1)", "w ~ dnorm(other, 1)",
                                                "b1 ~ dbt_block(r, 1)", "b2 ~ dbt_block(other, 1)")),
                                 c(data, list(w = 0.2, b1 = 0, b2 = 0)))
  expect_identical(blocked$report$status, "owned")
  expect_identical(blocked$report$claimed, 5L)
  expect_identical(sort(strsplit(blocked$report$embedded, ",", fixed = TRUE)[[1L]]),
                   sort(c("BayesTools::FactorSlice", rep("base::RealSlicer", 3L))))
  owner_nodes <- unlist(blocked$samplers[names(blocked$samplers) == "BayesTools::R2Orbit"], use.names = FALSE)
  expect_setequal(owner_nodes, c("r", paste0("eta[", 1:3, "]"), "other"))
  .orbit_cert_partition(blocked$report, "block")

  # a second declaration of the same core
  twice <- decision(core(extra = "m2 ~ dbt_r2_orbit(r, eta[1:3], c(g[1], g[2], g[3]), c(1, 1), c(1, 1, 1), 2)"),
                    list(m2 = 0))
  expect_identical(twice$status[order(twice$id)], c("owned", "declined"))
  expect_identical(twice$reason[twice$id == 2L], "a node of the core is sampled by another sampler")

  # open flags that are not 0 or 1 leave every state skipped
  skipped <- decision(core(marker = "m ~ dbt_r2_orbit(r, eta[1:3], c(0.5, 1, 1), c(1, 1), c(1, 1, 1), 1)"))
  expect_identical(skipped$status, "owned")
  expect_identical(skipped$skipped, 50)
  expect_identical(skipped$proposals, 0)
})
