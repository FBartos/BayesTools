skip_if_not_test_profile("certification")
skip_if_not_installed("rjags")
skip_if_not_installed("bridgesampling")

# The orbit sampler of the full-model R-squared under gate_action = "remove"
# (the rule "r2_orbit" of sampler_policy = "default") in live fits.
# Prior-only fits must reproduce the prior: the total r ~ Beta(a, b), the
# configuration probabilities, and the realized R-squared T given the
# configuration, whose law is P(T / (1 - T) <= w | c) = E_r[pbeta(w (1 - r) /
# r, A_o, A_c)] by quadrature over r ~ Beta(a, b). A Gaussian model with
# three gated terms must agree with the fit without a policy (the stock
# samplers), and r with its Rao-Blackwell estimate E[r | T, open]
# (quadrature of p(S | W_o)), in both fits; a model whose own syntax reads the full-model
# R-squared must keep its posterior with acceptance below one. Frequencies
# are compared with their expectations on 4 x 10000 draws with the standard
# errors of the indicator series' effective sample sizes: every
# standardized difference must be below 4.5 (about 250 comparisons; the
# probability of one exceeding 4.5 by chance is about 0.002). Two units a
# formula never has, of unequal shapes, keep the law of their split, of the
# closed share of the Gamma mass, and of the mass. The posterior
# means of the fits under "default" and without a policy are compared with
# the combined Monte Carlo errors at the same bound, and the log marginal
# likelihoods of bridge sampling (conditional and with marginalized random
# intercepts) with the larger of the median bridge MCSE and the spread of 3
# repetitions. A fit without a policy, and a fit under "default" whose budget
# is not eligible, must equal the fit of a rule set without the rule (except
# for the policy record). Caller declarations beside the rule (sampler_blocks,
# sampler_gates, a sampler_joint callback, blocks in the model syntax) keep
# their samplers and leave the owner its exact nodes; a block of
# sampler_blocks that names the budget's total joins the owner, which embeds
# its factor slice sampler, and a prior-only fit with it reproduces the prior
# (r, the configurations, T given the configuration, and the block's other
# nodes); a Gaussian fit with it agrees with the fit without it and keeps it
# when extended; the totals of two budgets in one block have one owner (the
# other core is declined), in separate blocks two; and bridge sampling of a
# budget whose formula lacks a term agrees with and without its block (no
# policy). The factory's declines
# are checked on hand-written
# declarations in models compiled directly, with the record the package
# reads; a core that an observed sum or dsum constrains is declined and the
# sum's sampler keeps all its parents. Threaded chains give the draws of
# one-chain models with the same seeds. A JAGS_extend() call whose extension
# fails, or that the time limit stops before it compiles, returns the input
# fit with its record; one whose second extension fails has the record of a
# call stopped after the first. An automatic extension that continues the
# model keeps its decisions across a fit nested in the report callback, also
# one with retained parallel workers.

.orbit_cert_bound <- 4.5

.orbit_cert_data <- local({
  set.seed(20261209)
  n <- 100L
  data <- data.frame(x1 = stats::rnorm(n), x2 = stats::rnorm(n), x3 = stats::rnorm(n))
  data$y <- 0.4 * data$x1 + 0.2 * data$x2 + stats::rnorm(n)
  data
})

.orbit_cert_gaussian <- "model{\n  for(i in 1:N){\n    y[i] ~ dnorm(mu[i], pow(sigma, -2))\n  }\n}\n"

# A fit of the formula mu ~ 'formula' with the budget 'R2' under the sampler
# policy 'policy' (NULL: none); without 'syntax', a prior-only fit (no
# likelihood).
.orbit_cert_fit <- function(policy, R2, formula = ~ x1 + x2 + x3, syntax = NULL, data = NULL,
                            chains = 4, sample = 10000, seed = 1, prior_list = list(), ...){
  prior_only <- is.null(syntax)
  fit <- JAGS_fit(
    model_syntax = if(prior_only) "model{\n}\n" else syntax,
    data = if(prior_only) NULL else c(list(y = .orbit_cert_data$y, N = nrow(.orbit_cert_data)), data),
    # (the coefficients are scaled by sigma, a prior draw in a prior-only fit)
    prior_list = c(list(sigma = prior("normal", list(0, 2), list(0, Inf))), prior_list),
    formula_list = list(mu = formula), formula_data_list = list(mu = .orbit_cert_data[c("x1", "x2", "x3")]),
    formula_prior_list = list(mu = list(intercept = prior("normal", list(0, 2)), R2 = R2)),
    chains = chains, adapt = 500, burnin = 1000, sample = sample, seed = seed, silent = TRUE,
    sampler_policy = policy, ...)
  expect_false(inherits(fit, "error"))
  fit
}

.orbit_cert_draws <- function(fit, columns){
  lapply(coda::as.mcmc.list(fit), function(chain) as.matrix(chain)[, columns, drop = FALSE])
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
  lapply(coda::as.mcmc.list(fit), function(chain){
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
    fit <- .orbit_cert_fit("default", case$R2, formula = if(is.null(case$formula)) ~ x1 + x2 + x3 else case$formula,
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

test_that("a prior-only fit with two absent units of unequal shapes keeps the law of the closed share and of the total mass", {

  # x3 and x4 are never in the formula, so they are always closed: their
  # shares q_C ~ Dirichlet(0.5, 3.5), the closed share of the Gamma mass
  # G / E ~ Beta(A_c, A_o) = Beta(4, 2), and the mass E ~ Gamma(A) = Gamma(6)
  alpha <- c(1, 1, 0.5, 3.5)
  R2 <- prior_R2(terms = c("x1", "x2", "x3", "x4"), total = prior("beta", list(1.5, 2)),
                 allocation = R2_dirichlet(c(x1 = 1, x2 = 1, x3 = 0.5, x4 = 3.5)))
  fit <- .orbit_cert_fit("default", R2, formula = ~ x1 + x2, seed = 81)
  record <- .orbit_cert_prior_checks(fit, 1.5, 2, alpha, function(open) as.numeric(all(open == c(TRUE, TRUE, FALSE, FALSE))),
                                     "absent units")
  expect_identical(record$moves_orbit, record$proposals)
  eta <- .orbit_cert_draws(fit, paste0("prior_par_eta_mu_R2_allocation[", 1:4, "]"))
  laws <- list(
    mass = list(value = function(e) rowSums(e), quantile = function(level) stats::qgamma(level, sum(alpha))),
    closed_share = list(value = function(e) rowSums(e[, 3:4]) / rowSums(e),
                        quantile = function(level) stats::qbeta(level, 4, 2)),
    closed_split = list(value = function(e) e[, 3] / rowSums(e[, 3:4]),
                        quantile = function(level) stats::qbeta(level, 0.5, 3.5)))
  for(name in names(laws)){
    for(level in c(0.1, 0.25, 0.5, 0.75, 0.9)){
      q <- laws[[name]]$quantile(level)
      z <- .orbit_cert_z(lapply(eta, function(e) as.numeric(laws[[name]]$value(e) <= q)), level)
      expect_lt(abs(z), .orbit_cert_bound, label = paste0("absent units: ", name, " at level ", level))
    }
  }
  # every move redraws the closed split and the mass, so their lag-one
  # autocorrelation is near 0 (about 0.65 with the stock samplers alone; the
  # laws above hold either way)
  for(name in c("mass", "closed_split")){
    lag_one <- vapply(eta, function(e){
      x <- laws[[name]]$value(e)
      stats::cor(x[-length(x)], x[-1L])
    }, numeric(1))
    expect_true(all(abs(lag_one) < 0.1), label = paste0("absent units: lag-one autocorrelation of the ", name))
  }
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
      series <- lapply(coda::as.mcmc.list(fit), function(chain) as.numeric(as.matrix(chain)[, column]))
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
  on <- .orbit_cert_fit("default", R2, syntax = .orbit_cert_gaussian, seed = 11)
  off <- .orbit_cert_fit(NULL, R2, syntax = .orbit_cert_gaussian, seed = 12)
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

  # (z reads the total, za an allocation)
  syntax <- paste0("model{\n  for(i in 1:N){\n    y[i] ~ dnorm(mu[i], pow(sigma, -2))\n  }\n",
                   "  z ~ dnorm(mu_R2_full, 25)\n  za ~ dnorm(mu_R2_allocation[1], 25)\n}\n")
  R2 <- prior_R2(total = prior("beta", list(1.5, 2)), inclusion = prior("spike", list(0.5)))
  on <- .orbit_cert_fit("default", R2, syntax = syntax, data = list(z = 0.6, za = 0.3), seed = 21)
  off <- .orbit_cert_fit(NULL, R2, syntax = syntax, data = list(z = 0.6, za = 0.3), seed = 22)
  .orbit_cert_compare_means(on, off, c("mu_R2_full", "mu_R2", "mu_x1", "mu_x2", "mu_x3",
                                       paste0("mu_R2_gate[", 1:3, "]"), "mu_R2_allocation[1]"), "guard")
  record <- attr(on, "sampler_declarations")$r2_orbit
  expect_identical(record$status, "owned")
  expect_gt(record$rejected_likelihood, 0)
  expect_gt(record$accepted, 0)
  .orbit_cert_partition(record, "guard")
})

# A fit without its policy record and without the session identifier of its
# parameter map (process ID and time), the only stamp of a fit.
.orbit_cert_comparable <- function(fit){
  attr(fit, "sampler_policy") <- NULL
  map <- attr(fit, "parameter_map", exact = TRUE)
  attr(map, "runtime_cache_id") <- NULL
  attr(fit, "parameter_map") <- map
  # Independent fits have distinct owners even when their executions match.
  list(source = bt_source_id(fit), execution = .bt_open_execution(fit))
}

# The nodes of a sampler table: JAGS names the total by either of its names
# (<total>_variable or its copy <total>_full).
.orbit_cert_nodes <- function(nodes) sub("_R2_full$", "_R2_variable", nodes)
.orbit_cert_owned <- c("mu_R2_variable", paste0("prior_par_eta_mu_R2_allocation[", 1:3, "]"))
.orbit_cert_owner_nodes <- function(fit){
  .orbit_cert_nodes(fit$samplers$Node[fit$samplers$Sampler == "BayesTools::R2Orbit"])
}

# The moves of a core's record: one per iteration of each chain.
.orbit_cert_moves <- function(record){
  record$skipped + record$moves_closed + record$moves_open + record$moves_orbit
}

test_that("without a policy, and under 'default' for a budget the rule does not apply to, a fit is the fit without the rule", {

  # the rule set of a version without the rule
  without_rule <- function(code){
    testthat::with_mocked_bindings(code, .bt_sampler_policy_rules = function(policy) character(), .package = "BayesTools")
  }
  eligible <- list(
    gated = prior_R2(total = prior("beta", list(1.5, 2)), inclusion = prior("spike", list(0.5))),
    spike = prior_R2(total = prior_spike_and_slab(prior("beta", list(2, 3)), prior_inclusion = prior("spike", list(0.5))))
  )
  for(name in names(eligible)){
    fit <- function(policy) .orbit_cert_fit(policy, eligible[[name]], syntax = .orbit_cert_gaussian, chains = 2,
                                            sample = 500, seed = 41)
    none <- fit(NULL)
    stock <- without_rule(fit("default"))
    default <- fit("default")
    expect_false(grepl("dbt_r2_orbit", bt_execution(none)$model, fixed = TRUE), label = name)
    expect_false(any(startsWith(none$samplers$Sampler, "BayesTools::")), label = name)
    expect_null(attr(none, "sampler_declarations", exact = TRUE))
    expect_identical(.orbit_cert_comparable(none), .orbit_cert_comparable(stock), label = name)

    # under the rule: one marker line more, the core's nodes sampled by the
    # owner, and every other node by the sampler it has without the rule
    lines <- strsplit(bt_execution(default)$model, "\n", fixed = TRUE)[[1L]]
    marker <- grepl("dbt_r2_orbit", lines, fixed = TRUE)
    expect_identical(sum(marker), 1L, label = name)
    expect_identical(paste0(paste(lines[!marker], collapse = "\n"), "\n"), bt_execution(none)$model, label = name)
    expect_setequal(.orbit_cert_owner_nodes(default), .orbit_cert_owned)
    owned <- default$samplers$Sampler == "BayesTools::R2Orbit"
    others <- !.orbit_cert_nodes(none$samplers$Node) %in% .orbit_cert_owned
    expect_setequal(paste(default$samplers$Sampler, .orbit_cert_nodes(default$samplers$Node))[!owned],
                    paste(none$samplers$Sampler, .orbit_cert_nodes(none$samplers$Node))[others])
    expect_identical(attr(default, "sampler_declarations")$r2_orbit$status, "owned", label = name)
  }

  # budgets the rule does not apply to: one unit, "redistribute", and no core
  ineligible <- list(
    one          = list(R2 = prior_R2(inclusion = prior("spike", list(0.5))), formula = ~ x1),
    redistribute = list(R2 = prior_R2(inclusion = prior("spike", list(0.5)), gate_action = "redistribute")),
    ungated      = list(R2 = prior_R2(allocation = R2_dirichlet(c(x1 = 0.5, x2 = 1, x3 = 2))))
  )
  for(name in names(ineligible)){
    fit <- function(policy) .orbit_cert_fit(policy, ineligible[[name]]$R2,
                                            formula = if(is.null(ineligible[[name]]$formula)) ~ x1 + x2 + x3 else ineligible[[name]]$formula,
                                            syntax = .orbit_cert_gaussian, chains = 2, sample = 300, seed = 42)
    none <- fit(NULL)
    default <- fit("default")
    expect_identical(.orbit_cert_comparable(default), .orbit_cert_comparable(none), label = name)
    expect_identical(attr(default, "sampler_policy", exact = TRUE), list(
      name = "default", rules = character(), choices = BayesTools:::.bt_sampler_policy_choices_table(),
      ignored = character()
    ), label = name)
  }
})

# A model with a budget whose formula lacks one of its terms (bridge sampling
# is unavailable for gated and spiked budgets, and a budget in a formula with
# random effects must own them and cannot be gated) and a random intercept in
# a second formula, for the rebuilds of bridge sampling (conditional, and
# with the intercepts marginalized) and of the formula draws.
.orbit_cert_mixed <- local({
  set.seed(31)
  data <- .orbit_cert_data[c("x1", "x2", "x3")]
  data$g <- factor(rep(seq_len(10L), each = 10L))
  data$y <- .orbit_cert_data$y + stats::rnorm(10L, 0, 0.5)[as.integer(data$g)]
  data
})
.orbit_cert_mixed_inputs <- list(
  formula_list = list(mu = ~ x1 + x2, nu = ~ 1 + (1 | g)),
  formula_data_list = list(mu = .orbit_cert_mixed, nu = .orbit_cert_mixed),
  formula_prior_list = list(
    mu = list(intercept = prior("normal", list(0, 2)),
              R2 = prior_R2(terms = c("x1", "x2", "x3"), total = prior("beta", list(1.5, 2)))),
    nu = list(intercept = prior("point", list(0)))
  ),
  formula_random_prior_list = list(nu = prior_random(sd = prior("normal", list(0, 1), list(0, Inf))))
)
.orbit_cert_mixed_data <- list(y = .orbit_cert_mixed$y, N = nrow(.orbit_cert_mixed))
.orbit_cert_mixed_syntax <- "model{\n  for(i in 1:N){\n    y[i] ~ dnorm(mu[i] + nu[i], pow(sigma, -2))\n  }\n}\n"
.orbit_cert_mixed_fit <- function(policy, ...){
  fit <- do.call(JAGS_fit, c(
    list(model_syntax = .orbit_cert_mixed_syntax, data = .orbit_cert_mixed_data,
         prior_list = list(sigma = prior("normal", list(0, 2), list(0, Inf))), sampler_policy = policy,
         adapt = 500, burnin = 1000, silent = TRUE),
    .orbit_cert_mixed_inputs, list(...)))
  expect_false(inherits(fit, "error"))
  fit
}

.orbit_cert_gaussian_log_density <- function(residual, covariance){
  root <- chol(covariance)
  z <- backsolve(root, residual, transpose = TRUE)
  -0.5 * (length(residual) * log(2 * pi) + sum(z^2)) - sum(log(diag(root)))
}

# The log marginal likelihood of a fit and its error (see the header), with
# the latent intercepts as bridge coordinates or integrated out.
.orbit_cert_mixed_bridge <- function(fit, marginal){
  arguments <- c(
    list(fit = fit, data = .orbit_cert_mixed_data, prior_list = list(sigma = prior("normal", list(0, 2), list(0, Inf))),
         repetitions = 3, seed = 9),
    .orbit_cert_mixed_inputs
  )
  if(marginal){
    arguments$log_posterior <- function(parameters, data, bridge_context){
      covariance <- bridge_context$marginalized_random$nu$covariance + parameters$sigma^2 * diag(length(data$y))
      .orbit_cert_gaussian_log_density(data$y - parameters$mu - parameters$nu, covariance)
    }
    arguments$bridge_context <- "marginal"
    arguments$formula_random_effects_marginalize_list <- list(nu = "g")
  }else{
    arguments$log_posterior <- function(parameters, data){
      sum(stats::dnorm(data$y, parameters$mu + parameters$nu, parameters$sigma, log = TRUE))
    }
  }
  marglik <- do.call(JAGS_bridgesampling, arguments)
  c(marglik$logml, max(stats::median(marglik$repetitions$mcse), stats::sd(marglik$repetitions$logml) / sqrt(3)))
}

# The draws of both formulas rebuilt from the fit's draws with its design.
.orbit_cert_mixed_draws <- function(fit){
  draws <- as.matrix(coda::as.mcmc.list(fit))
  attr(draws, "formula_design") <- attr(fit, "formula_design", exact = TRUE)
  inputs <- .orbit_cert_mixed_inputs
  lapply(c(mu = "mu", nu = "nu"), function(parameter){
    as.matrix(JAGS_formula_draws(draws, inputs$formula_list[[parameter]], parameter, .orbit_cert_mixed,
                                 inputs$formula_prior_list[[parameter]],
                                 prior_random = inputs$formula_random_prior_list[[parameter]]))
  })
}

test_that("a fit under the rule passes extension, parallel workers, bridge sampling and the draw rebuilds", {

  default  <- .orbit_cert_mixed_fit("default", chains = 2, sample = 4000, seed = 31)
  none     <- .orbit_cert_mixed_fit(NULL, chains = 2, sample = 4000, seed = 32)
  parallel <- .orbit_cert_mixed_fit("default", chains = 2, sample = 1000, seed = 33, parallel = TRUE, cores = 2)

  record <- attr(default, "sampler_policy", exact = TRUE)
  expect_identical(record, list(
    name = "default", rules = "r2_orbit",
    choices = data.frame(rule = "r2_orbit", parameter = "mu", target = "mu_R2", value = "orbit",
                         replaced = NA_character_, reason = "gate_action = \"remove\" with 3 units",
                         stringsAsFactors = FALSE),
    ignored = character()
  ))
  expect_identical(attr(parallel, "sampler_policy", exact = TRUE), record)
  expect_null(attr(none, "sampler_policy", exact = TRUE))

  control <- list(max_Rhat = NULL, min_ESS = NULL, max_error = NULL, max_SD_error = NULL,
                  max_time = list(time = 120, unit = "secs"), sample_extend = 1000, restarts = 1, max_extend = 1)
  none_draws <- .orbit_cert_mixed_draws(none)
  for(name in c("default", "parallel")){
    fit <- list(default = default, parallel = parallel)[[name]]
    # the owner claims the total and every Gamma coordinate (the absent one
    # included), each embedded with its slice sampler
    expect_setequal(.orbit_cert_owner_nodes(fit), .orbit_cert_owned)
    orbit <- attr(fit, "sampler_declarations")$r2_orbit
    expect_identical(orbit$status, "owned", label = name)
    expect_identical(orbit$embedded, paste(rep("base::RealSlicer", 4L), collapse = ","), label = name)
    expect_identical(orbit$claimed, 4L, label = name)
    .orbit_cert_partition(orbit, name)
    # one move per iteration of each chain: adaptation, burn-in (with any
    # extension of the readiness check) and sampling; every move is an orbit
    # move (the absent unit is always closed, the others always open)
    expect_identical(.orbit_cert_moves(orbit), 2 * (500 + bt_execution(fit)$burnin + bt_execution(fit)$sample), label = name)
    expect_identical(orbit$moves_orbit, .orbit_cert_moves(orbit), label = name)

    # the extension continues the move, one per iteration of each chain: the
    # adaptation of the rebuilt sampler and the added draws
    extended <- JAGS_extend(fit, autofit_control = control, silent = TRUE)
    added <- JAGS_draw_geometry(extended)$total_draws - JAGS_draw_geometry(fit)$total_draws
    adapted <- utils::tail(attr(extended, "adaptation", exact = TRUE)$extensions$adapt, 1L)
    expect_identical(as.numeric(added), 2 * 1000, label = name)
    extended_orbit <- attr(extended, "sampler_declarations")$r2_orbit
    expect_identical(.orbit_cert_moves(extended_orbit) - .orbit_cert_moves(orbit), as.numeric(added + 2 * adapted),
                     label = name)
    .orbit_cert_partition(extended_orbit, paste(name, "extension"))
    expect_identical(attr(extended, "sampler_policy", exact = TRUE), record, label = name)
    expect_identical(bt_execution(extended)$model, bt_execution(fit)$model, label = name)

    # the draw rebuilds and the catalog draws
    rebuilt <- .orbit_cert_mixed_draws(fit)
    for(parameter in names(rebuilt)){
      expect_identical(colnames(rebuilt[[parameter]]), colnames(none_draws[[parameter]]), label = name)
      expect_identical(nrow(rebuilt[[parameter]]), nrow(as.matrix(coda::as.mcmc.list(fit))), label = name)
    }
    full <- parameter_draws(fit, parameter_catalog_resolve(parameter_catalog(fit), alias = "R2{full}"))
    expect_identical(as.numeric(as.matrix(full)), unname(as.matrix(coda::as.mcmc.list(fit))[, "mu_R2_full"]), label = name)
  }

  # bridge sampling with the formula rebuild (which checks the record), with
  # the latent intercepts and with the intercepts marginalized: the log
  # marginal likelihood of the fit without a policy
  for(marginal in c(FALSE, TRUE)){
    with_rule <- .orbit_cert_mixed_bridge(default, marginal)
    without   <- .orbit_cert_mixed_bridge(none, marginal)
    expect_lt(abs(with_rule[1L] - without[1L]) / sqrt(with_rule[2L]^2 + without[2L]^2), .orbit_cert_bound,
              label = paste("bridge sampling, marginal:", marginal))
    expect_true(is.finite(.orbit_cert_mixed_bridge(parallel, marginal)[1L]))
  }
})

# A fit under the rule whose 'sampler_blocks' declares the block of the
# intercept, sigma and the budget's total: the owner claims the block's
# other nodes and embeds its factor slice sampler.
.orbit_cert_declared_block_checks <- function(fit, label){
  expect_identical(attr(fit, "sampler_declarations")$blocks$node, c("mu_intercept", "sigma", "mu_R2_variable"),
                   label = label)
  expect_identical(nrow(attr(fit, "sampler_declarations")$declined), 0L, label = label)
  orbit <- attr(fit, "sampler_declarations")$r2_orbit
  expect_identical(orbit$status, "owned", label = label)
  expect_identical(orbit$claimed, 6L, label = label)
  expect_identical(sort(strsplit(orbit$embedded, ",", fixed = TRUE)[[1L]]),
                   sort(c("BayesTools::FactorSlice", rep("base::RealSlicer", 3L))), label = label)
  expect_setequal(.orbit_cert_owner_nodes(fit), c(.orbit_cert_owned, "mu_intercept", "sigma"))
  expect_false("BayesTools::FactorSlice" %in% fit$samplers$Sampler, label = label)
  .orbit_cert_partition(orbit, label)
  orbit
}

test_that("a caller's sampler blocks keep their samplers, and a declared block with the total joins the owner", {

  R2 <- prior_R2(total = prior("beta", list(1.5, 2)), inclusion = prior("spike", list(0.5)))
  # a block of other priors: its sampler and the owner side by side
  blocked <- .orbit_cert_fit("default", R2, syntax = .orbit_cert_gaussian, chains = 1, sample = 500, seed = 51,
                             sampler_blocks = list(c("mu_intercept", "sigma")))
  expect_setequal(blocked$samplers$Node[blocked$samplers$Sampler == "BayesTools::FactorSlice"], c("mu_intercept", "sigma"))
  expect_setequal(.orbit_cert_owner_nodes(blocked), .orbit_cert_owned)
  expect_identical(attr(blocked, "sampler_declarations")$r2_orbit$claimed, 4L)

  # a block written into the model syntax with the total: the owner claims
  # the block's other node and embeds the block's sampler
  syntax <- sub("}\n$", "  block_total ~ dbt_block(mu_R2_variable, 1)\n  block_sigma ~ dbt_block(sigma, 1)\n}\n",
                .orbit_cert_gaussian)
  manual <- .orbit_cert_fit("default", R2, syntax = syntax, data = list(block_total = 0, block_sigma = 0), chains = 1,
                            sample = 500, seed = 52, jags_modules = "BayesTools")
  orbit <- attr(manual, "sampler_declarations")$r2_orbit
  expect_identical(orbit$status, "owned")
  expect_identical(orbit$claimed, 5L)
  expect_identical(sort(strsplit(orbit$embedded, ",", fixed = TRUE)[[1L]]),
                   sort(c("BayesTools::FactorSlice", rep("base::RealSlicer", 3L))))
  expect_setequal(.orbit_cert_owner_nodes(manual), c(.orbit_cert_owned, "sigma"))
  .orbit_cert_partition(orbit, "block")

  # the same through 'sampler_blocks' naming the budget's total
  declared <- .orbit_cert_fit("default", prior_R2(total = prior("beta", list(1.5, 2)), inclusion = prior("spike", list(0.5)),
                                                  gate_action = "remove"),
                              syntax = .orbit_cert_gaussian, chains = 1, sample = 500, seed = 53,
                              sampler_blocks = list(c("mu_intercept", "sigma", "mu_R2")))
  .orbit_cert_declared_block_checks(declared, "declared block")
})

test_that("a prior-only fit with a declared block of the intercept, sigma and the total reproduces the prior", {

  R2 <- prior_R2(total = prior("beta", list(1.5, 2)), inclusion = prior("spike", list(0.5)), gate_action = "remove")
  fit <- .orbit_cert_fit("default", R2, seed = 54, sampler_blocks = list(c("mu_intercept", "sigma", "mu_R2")))
  .orbit_cert_declared_block_checks(fit, "declared block, prior only")
  record <- .orbit_cert_prior_checks(fit, 1.5, 2, c(1, 1, 1), function(open) 0.5^length(open), "declared block, prior only")
  expect_gt(record$moves_orbit, 0)
  # the block's other nodes keep their priors: Normal(0, 2) and Normal(0, 2) on (0, Inf)
  draws <- .orbit_cert_draws(fit, c("mu_intercept", "sigma"))
  quantiles <- list(mu_intercept = function(level) stats::qnorm(level, 0, 2),
                    sigma = function(level) stats::qnorm((1 + level) / 2, 0, 2))
  for(name in names(quantiles)){
    for(level in c(0.1, 0.5, 0.9)){
      z <- .orbit_cert_z(lapply(draws, function(d) as.numeric(d[, name] <= quantiles[[name]](level))), level)
      expect_lt(abs(z), .orbit_cert_bound, label = paste0("declared block, prior only: ", name, " at level ", level))
    }
  }
})

test_that("a Gaussian fit with a declared block of the total keeps its posterior and its block when extended", {

  R2 <- prior_R2(total = prior("beta", list(1.5, 2)), inclusion = prior("spike", list(0.5)), gate_action = "remove")
  blocked <- .orbit_cert_fit("default", R2, syntax = .orbit_cert_gaussian, seed = 55,
                             sampler_blocks = list(c("mu_intercept", "sigma", "mu_R2")))
  plain   <- .orbit_cert_fit("default", R2, syntax = .orbit_cert_gaussian, seed = 56)
  .orbit_cert_declared_block_checks(blocked, "gaussian, declared block")
  .orbit_cert_compare_means(blocked, plain, c("mu_R2_full", "mu_R2", "mu_R2_variable", "mu_intercept", "sigma",
                                              paste0("mu_R2_gate[", 1:3, "]")), "gaussian, declared block")

  control <- list(max_Rhat = NULL, min_ESS = NULL, max_error = NULL, max_SD_error = NULL,
                  max_time = list(time = 120, unit = "secs"), sample_extend = 500, restarts = 1, max_extend = 1)
  extended <- JAGS_extend(blocked, autofit_control = control, silent = TRUE)
  expect_identical(as.numeric(JAGS_draw_geometry(extended)$total_draws - JAGS_draw_geometry(blocked)$total_draws), 4 * 500)
  expect_identical(attr(extended, "sampler_declarations")$blocks, attr(blocked, "sampler_declarations")$blocks)
  .orbit_cert_declared_block_checks(extended, "gaussian, declared block, extension")
})

test_that("two budgets in one declared block have one owner, and in separate blocks two", {

  R2 <- prior_R2(total = prior("beta", list(1.5, 2)), inclusion = prior("spike", list(0.5)), gate_action = "remove")
  fit <- function(blocks){
    fit <- JAGS_fit(
      model_syntax = "model{\n  for(i in 1:N){\n    y[i] ~ dnorm(mu[i] + nu[i], pow(sigma, -2))\n  }\n}\n",
      data = list(y = .orbit_cert_data$y, N = nrow(.orbit_cert_data)),
      prior_list = list(sigma = prior("normal", list(0, 2), list(0, Inf))),
      formula_list = list(mu = ~ x1 + x2, nu = ~ x2 + x3),
      formula_data_list = list(mu = .orbit_cert_data[c("x1", "x2")], nu = .orbit_cert_data[c("x2", "x3")]),
      formula_prior_list = list(mu = list(intercept = prior("normal", list(0, 2)), R2 = R2),
                                nu = list(intercept = prior("normal", list(0, 2)), R2 = R2)),
      chains = 1, adapt = 500, burnin = 500, sample = 500, seed = 57, silent = TRUE, sampler_policy = "default",
      sampler_blocks = blocks)
    expect_false(inherits(fit, "error"))
    fit
  }
  nodes <- function(fit, sampler) .orbit_cert_nodes(fit$samplers$Node[fit$samplers$Sampler == sampler])
  eta <- function(budget) paste0("prior_par_eta_", budget, "_allocation[", 1:2, "]")

  # one block: one core's owner claims it with the other budget's total, and
  # the other core is declined and keeps the stock samplers of its coordinates
  shared <- fit(list(c("mu_intercept", "mu_R2", "nu_intercept", "nu_R2", "sigma")))
  record <- attr(shared, "sampler_declarations")$r2_orbit
  expect_setequal(record$status, c("owned", "declined"))
  owner <- record$prior[record$status == "owned"]
  other <- record$prior[record$status == "declined"]
  expect_identical(record$reason[record$status == "declined"], "a node of the core is sampled by another sampler")
  expect_true(grepl("BayesTools::FactorSlice", record$embedded[record$status == "owned"], fixed = TRUE))
  expect_setequal(nodes(shared, "BayesTools::R2Orbit"),
                  c(paste0(c(owner, other), "_variable"), eta(owner), "mu_intercept", "nu_intercept", "sigma"))
  expect_identical(shared$samplers$Sampler[shared$samplers$Node %in% eta(other)], rep("base::RealSlicer", 2L))
  expect_false("BayesTools::FactorSlice" %in% shared$samplers$Sampler)

  # separate blocks: both cores are owned, each embedding its block
  separate <- fit(list(c("mu_intercept", "mu_R2", "sigma"), c("nu_intercept", "nu_R2")))
  record <- attr(separate, "sampler_declarations")$r2_orbit
  expect_identical(record$status, c("owned", "owned"))
  expect_true(all(grepl("BayesTools::FactorSlice", record$embedded, fixed = TRUE)))
  expect_setequal(nodes(separate, "BayesTools::R2Orbit"),
                  c("mu_R2_variable", "nu_R2_variable", eta("mu_R2"), eta("nu_R2"), "mu_intercept", "nu_intercept", "sigma"))
  expect_false("BayesTools::FactorSlice" %in% separate$samplers$Sampler)
})

test_that("bridge sampling of a budget whose formula lacks a term gives the same marginal likelihood with its block", {

  # (without a policy, so that the factor slice sampler samples the block)
  blocked <- .orbit_cert_mixed_fit(NULL, chains = 2, sample = 4000, seed = 34,
                                   sampler_blocks = list(c("mu_intercept", "sigma", "mu_R2")))
  plain   <- .orbit_cert_mixed_fit(NULL, chains = 2, sample = 4000, seed = 32)
  expect_setequal(.orbit_cert_nodes(blocked$samplers$Node[blocked$samplers$Sampler == "BayesTools::FactorSlice"]),
                  c("mu_intercept", "sigma", "mu_R2_variable"))
  with_block <- .orbit_cert_mixed_bridge(blocked, FALSE)
  without    <- .orbit_cert_mixed_bridge(plain, FALSE)
  expect_lt(abs(with_block[1L] - without[1L]) / sqrt(with_block[2L]^2 + without[2L]^2), .orbit_cert_bound)
})

# Hand-written declarations compiled directly with the module: the factory's
# decision for each marker, and the counters of the moves it then runs (read
# with the model's compile generation).
.orbit_cert_declare <- function(lines, data = list(), iterations = 50L){
  syntax <- paste0("model{\n", paste0("  ", lines, collapse = "\n"), "\n}\n")
  connection <- textConnection(syntax)
  on.exit(close(connection))
  generation <- .bt_r2_orbit_reset()
  model <- rjags::jags.model(connection, data = data, n.chains = 1L, n.adapt = 0L, quiet = TRUE,
                             inits = list(.RNG.name = "base::Mersenne-Twister", .RNG.seed = 1L))
  stats::update(model, n.iter = iterations, progress.bar = "none")
  list(report = .bt_r2_orbit_take(generation), samplers = rjags::list.samplers(model), model = model,
       generation = generation)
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
  # declarations that reach the factory's other checks: an unobserved marker,
  # a vector node in place of the Gamma coordinates, shapes that are not
  # fixed, and a coordinate listed twice (the remaining reasons guard states
  # that compilation refuses, such as open flags of another length, or that
  # the factories' order rules out)
  other <- list(
    `declaration: marker` = list(core(), list(y = 0.3)),
    `declaration: the Gamma coordinates` = list(c(
      "r ~ dbeta(1, 1)", "eta[1:3] ~ ddirch(c(1, 1, 1))", "for(u in 1:3){ g[u] ~ dbern(0.5) }",
      "y ~ dnorm(r * inprod(g, eta), 100)",
      "m ~ dbt_r2_orbit(r, eta[1:3], c(g[1], g[2], g[3]), c(1, 1), c(1, 1, 1), 1)"), data),
    `declaration: shapes` = list(
      core(marker = "m ~ dbt_r2_orbit(r, eta[1:3], c(g[1], g[2], g[3]), c(1, 1), c(1, 1, g[1]), 1)"), data),
    `declaration: overlapping nodes` = list(
      core(marker = "m ~ dbt_r2_orbit(r, eta[index], c(g[1], g[2], g[3]), c(1, 1), c(1, 1, 1), 1)"),
      c(data, list(index = c(1L, 1L, 2L))))
  )
  for(reason in names(other)){
    report <- .orbit_cert_declare(other[[reason]][[1L]], other[[reason]][[2L]])$report
    expect_identical(report$status, "declined", label = reason)
    expect_identical(report$reason, reason, label = reason)
  }
  # a concatenation in place of the aggregate that R writes
  concatenated <- decision(core(marker = "m ~ dbt_r2_orbit(r, c(eta[1], eta[2], eta[3]), c(g[1], g[2], g[3]), c(1, 1), c(1, 1, 1), 1)"))
  expect_identical(concatenated$status, "declined")
  expect_identical(concatenated$reason, "declaration: the Gamma coordinates")

  # a declared block with the total: its other node joins the claimed set and
  # the block's sampler is embedded (JAGS_fit() declares such a block when
  # 'sampler_blocks' names the budget's total: the tests above)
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

  # two cores declared with one id: both declined (the record and the
  # counters are per id), their nodes left to the other samplers
  shared <- .orbit_cert_declare(c(core(), "r2 ~ dbeta(1, 1)", "for(u in 1:2){ e2[u] ~ dgamma(1, 1) }",
                                  "y2 ~ dnorm(r2 * e2[1] / sum(e2), 100)",
                                  "m2 ~ dbt_r2_orbit(r2, e2[1:2], c(1, 0), c(1, 1), c(1, 1), 1)"),
                                c(data, list(y2 = 0.4, m2 = 0)))
  expect_identical(shared$report$status, "declined")
  expect_identical(shared$report$reason, "declaration: the id of another declaration")
  expect_false("BayesTools::R2Orbit" %in% names(shared$samplers))
  # a duplicate that only the first of the factory's passes shows: the owner
  # of core 2 claims the total of core 1 through a declared block, and JAGS
  # asks the factory again without it, where a third marker has id 1 alone;
  # the id stays shared and the third core declined
  passes <- .orbit_cert_declare(c(core(), "r2 ~ dbeta(1, 1)", "for(u in 1:2){ e2[u] ~ dgamma(1, 1) }",
                                  "y2 ~ dnorm(r2 * e2[1] / sum(e2), 100)",
                                  "m2 ~ dbt_r2_orbit(r2, e2[1:2], c(1, 0), c(1, 1), c(1, 1), 2)",
                                  "b1 ~ dbt_block(r, 7)", "b2 ~ dbt_block(r2, 7)",
                                  "rx ~ dbeta(1, 1)", "for(u in 1:2){ ex[u] ~ dgamma(1, 1) }",
                                  "yx ~ dnorm(rx * ex[1] / sum(ex), 100)",
                                  "mx ~ dbt_r2_orbit(rx, ex[1:2], c(1, 0), c(1, 1), c(1, 1), 1)"),
                                c(data, list(y2 = 0.4, m2 = 0, b1 = 0, b2 = 0, yx = 0.2, mx = 0)))
  expect_identical(passes$report$status[order(passes$report$id)], c("declined", "owned"))
  expect_identical(passes$report$reason[passes$report$id == 1L], "declaration: the id of another declaration")
  expect_setequal(unlist(passes$samplers[names(passes$samplers) == "BayesTools::R2Orbit"], use.names = FALSE),
                  c("r2", "e2[1]", "e2[2]", "r"))

  # the counters of a model compiled before another stay its own
  first <- .orbit_cert_declare(core(), data, iterations = 45L)
  second <- .orbit_cert_declare(core(), data, iterations = 17L)
  stats::update(first$model, n.iter = 21L, progress.bar = "none")
  expect_identical(.orbit_cert_moves(first$report), 45)
  expect_identical(.orbit_cert_moves(second$report), 17)
  expect_identical(.orbit_cert_moves(.bt_r2_orbit_take(first$generation)), 21)
})

test_that("threaded chains give the draws, end states and counters of one-chain models", {

  # one owner serves every chain, concurrently on a threaded build: four
  # seeded chains of a hand-written core with a != A (slice steps of S)
  # against four one-chain models compiled with the same seeds, a serial
  # reference on every backend (JAGS built with GCD, on macOS, reports one
  # thread and still runs the chains in parallel)
  expect_true(.BayesTools_load_module(quiet = TRUE))
  syntax <- paste0("model{\n", paste0("  ", c(
    "r ~ dbeta(1.5, 2)", "eta[1] ~ dgamma(0.5, 1)", "eta[2] ~ dgamma(1, 1)", "eta[3] ~ dgamma(2, 1)",
    "for(u in 1:3){ g[u] ~ dbern(0.5) }", "W_o <- r / (1 - r) * inprod(g, eta) / sum(eta)",
    "realized <- W_o / (1 + W_o)", "y ~ dnorm(realized, 100)",
    "m ~ dbt_r2_orbit(r, eta[1:3], c(g[1], g[2], g[3]), c(1.5, 2), c(0.5, 1, 2), 1)"), collapse = "\n"), "\n}\n")
  run <- function(seeds, threads){
    connection <- textConnection(syntax)
    on.exit(close(connection))
    inits <- lapply(seeds, function(seed) list(.RNG.name = "base::Mersenne-Twister", .RNG.seed = seed))
    generation <- .bt_r2_orbit_reset()
    model <- rjags::jags.model(connection, data = list(y = 0.3, m = 0), inits = inits, n.chains = length(seeds),
                               n.threads = threads, n.adapt = 0L, quiet = TRUE)
    draws <- rjags::coda.samples(model, c("r", "eta", "g"), n.iter = 2000L, progress.bar = "none")
    list(draws = draws, state = model$state(internal = TRUE), report = .bt_r2_orbit_take(generation))
  }
  seeds <- 100L + 1:4
  threaded <- run(seeds, 4L)
  single <- lapply(seeds, run, threads = 1L)
  expect_identical(threaded$report$status, "owned")
  expect_gt(threaded$report$moves_orbit, 0)
  expect_gt(threaded$report$evaluations, 0)
  for(k in seq_along(seeds)){
    expect_identical(threaded$draws[[k]], single[[k]]$draws[[1L]], label = paste("draws of chain", k))
    expect_identical(threaded$state[[k]], single[[k]]$state[[1L]], label = paste("end state of chain", k))
    expect_identical(single[[k]]$report$status, "owned")
  }
  for(count in .bt_r2_orbit_counts){
    expect_identical(threaded$report[[count]], sum(vapply(single, function(one) one$report[[count]], numeric(1))),
                     label = count)
  }
})

test_that("a core that an observed sum or dsum constrains is declined, and the sum's sampler keeps its parents", {

  # total = r + h observed at 1 with h ~ N(1 - r, 1/4): on the constraint h's
  # density is at its mode for every r, so r keeps its prior Beta(2, 3)
  # (mean 0.4, SD 0.2); JAGS samples r and h jointly (bugs::RealDSum)
  fit <- JAGS_fit(
    model_syntax = "model{\n  h ~ dnorm(1 - mu_R2_full, 4)\n  total ~ dsum(mu_R2_full, h)\n}\n",
    data = list(total = 1), add_parameters = "h",
    formula_list = list(mu = ~ x1 + x2), formula_data_list = list(mu = .orbit_cert_data[c("x1", "x2")]),
    formula_prior_list = list(mu = list(intercept = prior("normal", list(0, 2)),
                                        R2 = prior_R2(total = prior("beta", list(2, 3)), inclusion = prior("spike", list(0.5))))),
    prior_list = list(sigma = prior("spike", list(1))),
    chains = 2, adapt = 1000, burnin = 300, sample = 3000, seed = 61, silent = TRUE, sampler_policy = "default")
  expect_false(inherits(fit, "error"))
  control <- list(max_Rhat = NULL, min_ESS = NULL, max_error = NULL, max_SD_error = NULL, sample_extend = 3000,
                  restarts = 1, max_extend = 1)
  extended <- JAGS_extend(fit, autofit_control = control, silent = TRUE)
  for(name in c("fit", "extension")){
    current <- list(fit = fit, extension = extended)[[name]]
    sum_nodes <- .orbit_cert_nodes(current$samplers$Node[current$samplers$Sampler == "bugs::RealDSum"])
    expect_setequal(sum_nodes, c("mu_R2_variable", "h"))
    record <- attr(current, "sampler_declarations")$r2_orbit
    expect_identical(record$status, "declined", label = name)
    expect_identical(record$reason, "a node of the core is a parent of an observed sum", label = name)
    expect_identical(record$proposals, 0, label = name)
    # the draws of this run: their spread in each chain and their mean
    series <- lapply(coda::as.mcmc.list(current), function(chain) utils::tail(as.numeric(as.matrix(chain)[, "mu_R2_full"]), 3000L))
    expect_true(all(vapply(series, stats::sd, numeric(1)) > 0.15), label = name)
    expect_lt(abs(.orbit_cert_z(series, 0.4)), .orbit_cert_bound, label = name)
  }

  # sum(): the observed sum, at 10, of the budget's two Gamma(1, 1)
  # coordinates and of h, k ~ Gamma(2, 1) outside it: the share of h and k is
  # Beta(4, 2) (mean 2/3, SD 0.178); JAGS samples the four jointly (bugs::Sum)
  eta <- paste0("prior_par_eta_mu_R2_allocation[", 1:2, "]")
  sum_fit <- function(syntax, monitor, seed){
    fit <- JAGS_fit(
      model_syntax = syntax, data = list(total = 10), add_parameters = monitor,
      formula_list = list(mu = ~ x1 + x2), formula_data_list = list(mu = .orbit_cert_data[c("x1", "x2")]),
      formula_prior_list = list(mu = list(intercept = prior("normal", list(0, 2)),
                                          R2 = prior_R2(inclusion = prior("spike", list(0.5))))),
      prior_list = list(sigma = prior("spike", list(1))),
      chains = 2, adapt = 500, burnin = 300, sample = 3000, seed = seed, silent = TRUE, sampler_policy = "default")
    expect_false(inherits(fit, "error"))
    fit
  }
  four <- sum_fit(paste0("model{\n  h ~ dgamma(2, 1)\n  k ~ dgamma(2, 1)\n  outside_share <- (h + k) / 10\n",
                         "  total ~ sum(prior_par_eta_mu_R2_allocation[1:2], h, k)\n}\n"), c("h", "k", "outside_share"), 62)
  extended <- JAGS_extend(four, autofit_control = control, silent = TRUE)
  fits <- list(`four parents` = four, `four parents, extension` = extended)
  for(name in names(fits)){
    current <- fits[[name]]
    sum_rows <- current$samplers$Sampler == "bugs::Sum"
    expect_setequal(current$samplers$Node[sum_rows], c(eta, "h", "k"))
    expect_length(unique(current$samplers$Index.No[sum_rows]), 1L)
    record <- attr(current, "sampler_declarations")$r2_orbit
    expect_identical(record$status, "declined", label = name)
    expect_identical(record$reason, "a node of the core is a parent of an observed sum", label = name)
    expect_identical(record$proposals, 0, label = name)
    series <- lapply(coda::as.mcmc.list(current), function(chain) utils::tail(as.numeric(as.matrix(chain)[, "outside_share"]), 3000L))
    expect_true(all(vapply(series, stats::sd, numeric(1)) > 0.12), label = name)
    expect_lt(abs(.orbit_cert_z(series, 2 / 3)), .orbit_cert_bound, label = name)
    for(level in c(0.1, 0.9)){
      z <- .orbit_cert_z(lapply(series, function(x) as.numeric(x <= stats::qbeta(level, 4, 2))), level)
      expect_lt(abs(z), .orbit_cert_bound, label = paste0(name, ": the share at level ", level))
    }
  }
  # one Gamma node outside the budget: the model fits as without a policy,
  # with one sampler of the sum's three parents
  three <- sum_fit("model{\n  h ~ dgamma(2, 1)\n  total ~ sum(prior_par_eta_mu_R2_allocation[1:2], h)\n}\n", "h", 63)
  expect_setequal(three$samplers$Node[three$samplers$Sampler == "bugs::Sum"], c(eta, "h"))
  expect_identical(attr(three, "sampler_declarations")$r2_orbit$reason, "a node of the core is a parent of an observed sum")
})

test_that("a fit assembled from JAGS_formula() output owns its core and extends", {

  # the syntax, data and priors of JAGS_formula() passed to JAGS_fit(): no
  # formula design is stored, and the budget's formula is recorded as NA
  # (the coefficients are scaled by sigma)
  spec <- JAGS_formula(~ x1 + x2, "mu", .orbit_cert_data[c("x1", "x2")],
                       list(intercept = prior("normal", list(0, 2)),
                            R2 = prior_R2(total = prior("beta", list(1.5, 2)), inclusion = prior("spike", list(0.5)))))
  fit <- JAGS_fit(
    model_syntax = paste0("model{\n  for(i in 1:N){\n    y[i] ~ dnorm(mu[i], 1)\n  }\n", spec$formula_syntax, "\n}\n"),
    data = c(list(y = .orbit_cert_data$y, N = nrow(.orbit_cert_data)), spec$data),
    prior_list = c(list(sigma = prior("spike", list(1))), spec$prior_list),
    chains = 1, adapt = 200, burnin = 100, sample = 120, seed = 64, silent = TRUE, sampler_policy = "default")
  expect_false(inherits(fit, "error"))
  expect_identical(attr(fit, "sampler_policy")$choices$parameter, NA_character_)
  orbit <- attr(fit, "sampler_declarations")$r2_orbit
  expect_identical(orbit$status, "owned")
  control <- list(max_Rhat = NULL, min_ESS = NULL, max_error = NULL, max_SD_error = NULL, sample_extend = 60,
                  restarts = 1, max_extend = 1)
  extended <- JAGS_extend(fit, autofit_control = control, silent = TRUE)
  expect_false(inherits(extended, "error"))
  expect_identical(nrow(as.matrix(coda::as.mcmc.list(extended))), 180L)
  expect_identical(attr(extended, "sampler_policy"), attr(fit, "sampler_policy"))
  expect_gt(.orbit_cert_moves(attr(extended, "sampler_declarations")$r2_orbit), .orbit_cert_moves(orbit))
})

test_that("caller gates and a sampler_joint callback beside the rule keep their nodes, and the owner its own", {

  R2 <- prior_R2(total = prior("beta", list(1.5, 2)), inclusion = prior("spike", list(0.5)))
  policies <- list(default = "default", none = NULL)
  # the samplers of the nodes outside the owner's
  outside <- function(fit, owned){
    rows <- !(.orbit_cert_nodes(fit$samplers$Node) %in% owned)
    sort(paste(fit$samplers$Sampler[rows], fit$samplers$Node[rows]))
  }

  # the gate of another prior (sampler_gates = TRUE): its sampler and the
  # owner side by side, every other node with the sampler of the fit
  # without a policy
  bias <- prior_mixture(list(prior_none(), prior_PET("normal", list(0, 1), list(0, Inf))), is_null = c(TRUE, FALSE))
  se <- seq(0.1, 0.6, length.out = nrow(.orbit_cert_data))
  syntax <- "model{\n  for(i in 1:N){\n    y[i] ~ dnorm(mu[i] + PET * se[i], pow(sigma, -2))\n  }\n}\n"
  gates <- lapply(policies, function(policy){
    .orbit_cert_fit(policy, R2, syntax = syntax, data = list(se = se), prior_list = list(bias = bias), chains = 1,
                    sample = 300, seed = 71, sampler_gates = TRUE)
  })
  for(name in names(gates)){
    samplers <- gates[[name]]$samplers
    expect_identical(samplers$Node[samplers$Sampler == "BayesTools::GatedSlice"], "PET_1", label = name)
  }
  expect_setequal(.orbit_cert_owner_nodes(gates$default), .orbit_cert_owned)
  expect_identical(outside(gates$default, .orbit_cert_owned), outside(gates$none, .orbit_cert_owned))
  orbit <- attr(gates$default, "sampler_declarations")$r2_orbit
  expect_identical(orbit$status, "owned")
  expect_identical(orbit$claimed, 4L)
  .orbit_cert_partition(orbit, "gates")

  # a public sampler_joint block of an allocation coordinate and sigma: the
  # owner claims sigma as well and embeds the block's sampler
  joint <- function(prior_list, formula_design, data){
    list(markers = list(
      list(name = "joint_eta", distribution = "dbt_block", arguments = list("prior_par_eta_mu_R2_allocation[1]", 19)),
      list(name = "joint_sigma", distribution = "dbt_block", arguments = list("sigma", 19))))
  }
  joined <- lapply(policies, function(policy){
    .orbit_cert_fit(policy, R2, syntax = .orbit_cert_gaussian, chains = 1, sample = 300, seed = 72,
                    sampler_joint = joint, jags_modules = "BayesTools")
  })
  expect_setequal(joined$none$samplers$Node[joined$none$samplers$Sampler == "BayesTools::FactorSlice"],
                  c("sigma", "prior_par_eta_mu_R2_allocation[1]"))
  owned <- c(.orbit_cert_owned, "sigma")
  expect_setequal(.orbit_cert_owner_nodes(joined$default), owned)
  expect_identical(outside(joined$default, owned), outside(joined$none, owned))
  orbit <- attr(joined$default, "sampler_declarations")$r2_orbit
  expect_identical(orbit$status, "owned")
  expect_identical(orbit$claimed, 5L)
  expect_identical(sort(strsplit(orbit$embedded, ",", fixed = TRUE)[[1L]]),
                   sort(c("BayesTools::FactorSlice", rep("base::RealSlicer", 3L))))
  .orbit_cert_partition(orbit, "joint")
})

# A Gaussian model whose core the factory owns, and one whose core it
# declines (an observed sum of two of its Gamma coordinates and h).
.orbit_cert_record_cases <- list(
  owned = list(syntax = .orbit_cert_gaussian, data = list()),
  declined = list(syntax = paste0("model{\n  for(i in 1:N){\n    y[i] ~ dnorm(mu[i], pow(sigma, -2))\n  }\n",
                                  "  h ~ dgamma(2, 1)\n  total ~ sum(prior_par_eta_mu_R2_allocation[1:2], h)\n}\n"),
                  data = list(total = 10))
)
.orbit_cert_sum_reason <- "a node of the core is a parent of an observed sum"

test_that("a JAGS_extend() call records the extensions it returns", {

  # with the intercept's end state corrupted the rebuilt model cannot
  # initialize, and the call returns the input fit with a warning; no draw
  # comes from the failed run, so the record stays: the owner, the decline
  # with its reason, the counters
  R2 <- prior_R2(inclusion = prior("spike", list(0.5)))
  control <- list(max_Rhat = NULL, min_ESS = NULL, max_error = NULL, max_SD_error = NULL, sample_extend = 100,
                  restarts = 1, max_extend = 1)
  # extensions until 'max_extend', and a backend whose second attempt fails
  more <- control
  more$min_ESS <- 1e6
  backend_extend <- .bt_rjags_extend
  fail_second <- function(...){
    attempts <<- attempts + 1L
    if(attempts == 2L) stop("injected failure of the second extension")
    backend_extend(...)
  }
  for(case in names(.orbit_cert_record_cases)){
    fit <- .orbit_cert_fit("default", R2, syntax = .orbit_cert_record_cases[[case]]$syntax,
                           data = .orbit_cert_record_cases[[case]]$data, chains = 2, sample = 200, seed = 81)
    orbit <- attr(fit, "sampler_declarations")$r2_orbit
    expect_identical(orbit$status, case)
    expect_identical(orbit$reason, if(case == "declined") .orbit_cert_sum_reason else NA_character_)
    fail_first <- function(fit, ...){
      fit$end_state[[1L]]$mu_intercept <- NaN
      backend_extend(fit, ...)
    }
    expect_warning(extended <- testthat::with_mocked_bindings(
      JAGS_extend(fit, autofit_control = control, silent = TRUE),
      .bt_rjags_extend = fail_first, .package = "BayesTools"), "returning the last valid fit")
    expect_identical(coda::as.mcmc.list(extended), coda::as.mcmc.list(fit), label = case)
    expect_identical(attr(extended, "sampler_declarations")$r2_orbit, orbit, label = case)

    # stopped by the time limit (on a clock that reads one second) before it
    # compiles: the input fit with its record
    timed <- testthat::with_mocked_bindings(
      JAGS_extend(fit, autofit_control = c(control, list(max_time = list(time = 0, unit = "secs"))), silent = TRUE),
      .bt_autofit_elapsed = function(start_time, max_time) c(time = 1, secs = 1), .package = "BayesTools")
    expect_identical(coda::as.mcmc.list(timed), coda::as.mcmc.list(fit), label = case)
    expect_identical(attr(timed, "sampler_declarations")$r2_orbit, orbit, label = case)

    # a successful extension and a failed second one: the draws and the
    # record (decision and counters) of a call stopped after the first
    first <- JAGS_extend(fit, autofit_control = more, silent = TRUE)
    twice <- more
    twice$max_extend <- 2
    attempts <- 0L
    expect_warning(partial <- testthat::with_mocked_bindings(
      JAGS_extend(fit, autofit_control = twice, silent = TRUE),
      .bt_rjags_extend = fail_second, .package = "BayesTools"), "returning the last valid fit")
    expect_identical(coda::as.mcmc.list(partial), coda::as.mcmc.list(first), label = case)
    expect_identical(attr(partial, "sampler_declarations")$r2_orbit,
                     attr(first, "sampler_declarations")$r2_orbit, label = case)
  }
})

test_that("an automatic extension that continues the model keeps its decisions across a fit nested in the report callback", {

  # a fit nested in the runtime_report callback compiles another model, so
  # the native store drops the outer model's declines that R has read; the
  # extension continues the outer model (the factory does not decide
  # again), so the record keeps the decline with its reason, and an owned
  # core keeps its owner and counts every move
  R2 <- prior_R2(inclusion = prior("spike", list(0.5)))
  control <- list(max_Rhat = NULL, min_ESS = 1e6, max_error = NULL, max_SD_error = NULL, burnin_max_Rhat = NULL,
                  sample_extend = 50, max_extend = 1, restarts = 1)
  for(case in names(.orbit_cert_record_cases)){
    nested <- new.env()
    report <- function(context){
      if(context$phase == "report" && is.null(nested$record)){
        inner <- .orbit_cert_fit("default", R2, chains = 1, sample = 100, seed = 82)
        nested$record <- attr(inner, "sampler_declarations")$r2_orbit
      }
      NULL
    }
    fit <- .orbit_cert_fit("default", R2, syntax = .orbit_cert_record_cases[[case]]$syntax,
                           data = .orbit_cert_record_cases[[case]]$data, chains = 2, sample = 300, seed = 83,
                           autofit = TRUE, autofit_control = control, runtime_report = report)
    expect_identical(nested$record$status, "owned", label = case)
    expect_identical(nrow(coda::as.mcmc.list(fit)[[1L]]), 350L, label = case)
    expect_identical(attr(fit, "adaptation")$extensions$rebuilt, FALSE, label = case)
    orbit <- attr(fit, "sampler_declarations")$r2_orbit
    expect_identical(orbit$status, case)
    expect_identical(orbit$reason, if(case == "declined") .orbit_cert_sum_reason else NA_character_)
    expect_identical(.orbit_cert_moves(orbit), if(case == "declined") 0 else 2 * (500 + bt_execution(fit)$burnin + 350), label = case)
    .orbit_cert_partition(orbit, case)
  }
})

test_that("an automatic extension with retained workers keeps their decline across a fit nested on one worker", {

  # JASP's automatic fit continues its workers' models; a fit nested in the report callback
  # of worker 1 compiles another model there, and the unanimous decline stays one with its reason
  nest <- function(context){
    if(context$phase == "report" && identical(context$process_id, 1L) && !isTRUE(getOption("orbit_cert_nested"))){
      options(orbit_cert_nested = TRUE)
      inner <- BayesTools::JAGS_fit(model_syntax = "model{\n  z ~ dnorm(m, 1)\n}\n", data = list(z = 0.2),
                                    prior_list = list(m = BayesTools::prior("normal", list(0, 1))),
                                    chains = 1, adapt = 50, burnin = 50, sample = 100, seed = 5, silent = TRUE)
      NROW(coda::as.mcmc.list(inner)[[1L]])
    }
  }
  environment(nest) <- globalenv()
  control <- list(max_Rhat = NULL, min_ESS = 1e6, max_error = NULL, max_SD_error = NULL, burnin_max_Rhat = NULL,
                  sample_extend = 50, max_extend = 2, restarts = 1)
  declined <- .orbit_cert_record_cases$declined
  fit <- .orbit_cert_fit("default", prior_R2(inclusion = prior("spike", list(0.5))), syntax = declined$syntax,
                         data = declined$data, chains = 3, sample = 200, seed = 4, parallel = TRUE, cores = 2,
                         autofit = TRUE, autofit_control = control, is_JASP = TRUE, runtime_report = nest)
  expect_identical(unlist(attr(fit, "runtime_report_values")), 100L)
  expect_identical(attr(fit, "adaptation")$extensions$rebuilt, c(FALSE, FALSE))
  orbit <- attr(fit, "sampler_declarations")$r2_orbit
  expect_identical(orbit$status, "declined")
  expect_identical(orbit$reason, .orbit_cert_sum_reason)
})
