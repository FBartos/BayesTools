skip_if_not_test_profile("unit")

# The prior law of the realized total R2{total} of a prior_R2() budget whose
# terms can close (inclusion gates, a spike-and-slab total) or are absent from
# the formula, under gate_action = "remove" (R/priors-R2-gates.R,
# .bt_R2_core_total_components()): T = r S / (1 - r + r S) with the
# full-model total r ~ Beta(a, b) and, given the open units O, the open share
# S ~ Beta(A_O, A - A_O) independent of r. The references are independent of
# the package's signal law: one-dimensional quadrature over r of the Beta law
# of S in base R, the closed form T | O ~ Beta(A_O, b) when a = A, and the
# gate configurations written out by hand or by the dilution oracle
# (helper-R2-dilution.R).

.R2_total_data <- function(){
  set.seed(11)
  data <- data.frame(x = stats::rnorm(60), z = stats::rnorm(60), f = factor(rep(c("a", "b", "c"), 20)),
                     w = stats::rnorm(60))
  data$y <- 0.5 * data$x + 0.4 * (data$f == "b") + stats::rnorm(60)
  data
}
.R2_total_info <- function(budget, formula = ~ x + z + f, formula_scale = NULL){
  JAGS_formula(formula, "mu", .R2_total_data(), list(intercept = prior("normal", list(0, 1)), R2 = budget),
               formula_scale = formula_scale)
}
# A fit whose draws are prior draws of the budget (no JAGS).
.R2_total_fit <- function(budget, formula = ~ x + z + f, n = 4000L, seed = 1L, formula_scale = NULL){
  info <- .R2_total_info(budget, formula, formula_scale)
  draws <- .generate_prior_sample_matrix(info$prior_list, n, seed = seed)
  .parameter_catalog_test_fit(coda::mcmc.list(coda::mcmc(draws)), info$prior_list,
                              formula_design = list(mu = info$formula_design))
}
# P(T <= t | O) = P(r <= t) + int_t^1 f_r(r) P(S <= t (1 - r) / (r (1 - t))) dr
# (T <= r), and P(T > t | O) = int_t^1 f_r(r) P(S > t (1 - r) / (r (1 - t))) dr
.R2_total_ref_cdf <- function(t, a, b, open, A, lower.tail = TRUE){
  vapply(t, function(t){
    tail <- stats::integrate(function(r){
      stats::dbeta(r, a, b) * stats::pbeta(t * (1 - r) / (r * (1 - t)), open, A - open, lower.tail = lower.tail)
    }, t, 1, rel.tol = 1e-11, abs.tol = 0)$value
    if(lower.tail) stats::pbeta(t, a, b) + tail else tail
  }, numeric(1))
}
# its density: int_t^1 f_r(r) f_S(s) ds/dt dr with s = t (1 - r) / (r (1 - t))
.R2_total_ref_pdf <- function(t, a, b, open, A){
  vapply(t, function(t){
    stats::integrate(function(r){
      stats::dbeta(r, a, b) * stats::dbeta(t * (1 - r) / (r * (1 - t)), open, A - open) * (1 - r) / (r * (1 - t)^2)
    }, t, 1, rel.tol = 1e-11, abs.tol = 0)$value
  }, numeric(1))
}
# The law of a core from its configuration table: the atom at zero, the Beta
# total of the full configuration and the realized totals of the others
# ('open': their concentrations, 'weight': their probabilities).
.R2_total_ref_mixture <- function(t, a, b, A, atom, full, open, weight, density = FALSE){
  states <- vapply(seq_along(open), function(k){
    weight[[k]] * if(density) .R2_total_ref_pdf(t, a, b, open[[k]], A) else .R2_total_ref_cdf(t, a, b, open[[k]], A)
  }, numeric(length(t)))
  continuous <- rowSums(matrix(states, nrow = length(t)))
  if(density){
    continuous + full * stats::dbeta(t, a, b)
  }else{
    continuous + full * stats::pbeta(t, a, b) + atom
  }
}
.R2_total_relative <- function(x, reference) max(abs(x / reference - 1))
.R2_total_spike <- function(p, slab) prior_spike_and_slab(slab, prior_inclusion = prior("spike", list(p)))
# The probability of a configuration with k of K gates open under a shared
# Beta(alpha, beta) gate rate (beta-binomial).
.R2_total_shared_weight <- function(k, K, alpha, beta) exp(lbeta(alpha + k, beta + K - k) - lbeta(alpha, beta))
# The distribution function or density of a prior mixture (a spike at zero
# and continuous components) from its components.
.R2_total_law_values <- function(law, t, density = FALSE){
  parts <- lapply(seq_along(law), function(k) law[[k]])
  weights <- vapply(parts, `[[`, numeric(1), "prior_weights")
  weights <- weights / sum(weights)
  Reduce(`+`, lapply(seq_along(parts), function(k){
    part <- parts[[k]]
    value <- if(is.prior.point(part)){
      if(density) 0 * t else as.numeric(t >= part$parameters$location)
    }else{
      if(density) mpdf(part, t) else mcdf(part, t)
    }
    weights[[k]] * value
  }))
}
# E[T^j] of one open set: int_0^1 j t^(j - 1) P(T > t) dt with the tail of
# .R2_total_ref_cdf(), on t = u^4 and r = v^2 (both resolve the mass near zero)
.R2_total_ref_raw_moment <- function(j, a, b, open, A){
  tail <- function(t) vapply(t, function(t){
    stats::integrate(function(v){
      r <- v^2
      2 * v * stats::dbeta(r, a, b) * stats::pbeta(t * (1 - r) / (r * (1 - t)), open, A - open, lower.tail = FALSE)
    }, sqrt(t), 1, rel.tol = 1e-12, abs.tol = 0, subdivisions = 1000L)$value
  }, numeric(1))
  stats::integrate(function(u) 4 * j * u^(4 * j - 1) * tail(u^4), 0, 1, rel.tol = 1e-11, abs.tol = 0,
                   subdivisions = 1000L)$value
}
# E[T^j] of one open set over the percentiles u of r ~ Beta(a, b) and v of
# S ~ Beta(open, A - open) (1 - r from the opposite tail): a bounded
# integrand for wide laws, whose densities diverge at both ends; with
# 'complement = TRUE' E[(1 - T)^j], for laws near one (small moments, so a
# relative tolerance only)
.R2_total_ref_percentile_moment <- function(j, a, b, open, A, complement = FALSE){
  abs_tol <- if(complement) 0 else 1e-10
  inner <- function(u) vapply(u, function(u){
    r <- stats::qbeta(u, a, b)
    rest <- stats::qbeta(u, b, a, lower.tail = FALSE)
    stats::integrate(function(v){
      rs <- r * stats::qbeta(v, open, A - open)
      ((if(complement) rest else rs) / (rest + rs))^j
    }, 0, 1, rel.tol = 1e-10, abs.tol = abs_tol, subdivisions = 1000L)$value
  }, numeric(1))
  stats::integrate(inner, 0, 1, rel.tol = 1e-10, abs.tol = abs_tol, subdivisions = 1000L)$value
}
# Bounds of the mean and variance of T = X / (1 + X), X = W S with
# W ~ BetaPrime(a, b) and S ~ Beta(open, A - open) independent, from
# E[X^k] = B(a + k, b - k) / B(a, b) * B(open + k, A - open) / B(open, A - open)
# (k < b): the partial sums of x / (1 + x) = sum_k (-1)^(k - 1) x^k and of
# x^2 / (1 + x)^2 = sum_k (-1)^k (k - 1) x^k alternate around the function at
# every x >= 0, so that two consecutive partial sums bound each moment.
.R2_total_series_moments <- function(a, b, open, A, K = 12L){
  k <- seq_len(K + 1L)
  x <- exp(lbeta(a + k, b - k) - lbeta(a, b) + lbeta(open + k, A - open) - lbeta(open, A - open))
  first <- cumsum((-1)^(k - 1) * x)[K + 0:1]
  second <- cumsum((-1)^k * (k - 1) * x)[K + 0:1]
  list(mean = range(first), var = c(min(second) - max(first)^2, max(second) - min(first)^2))
}

test_that("the realized total of one open set: the closed form at a = A, quadrature otherwise, and its boundaries", {

  t <- c(1e-3, 0.02, 0.1, 0.3, 0.6, 0.9, 0.99)
  # a = A: T | O ~ Beta(A_O, b)
  closed <- .bt_R2_total_state(a = 2.5, b = 1.7, open = 1.1, A = 2.5)
  expect_lt(.R2_total_relative(.bt_R2_total_state_cdf(closed, t), stats::pbeta(t, 1.1, 1.7)), 1e-10)
  expect_lt(.R2_total_relative(.bt_R2_total_state_cdf(closed, t, lower.tail = FALSE),
                               stats::pbeta(t, 1.1, 1.7, lower.tail = FALSE)), 1e-10)
  expect_lt(max(abs(.bt_R2_total_state_log_pdf(closed, t) - stats::dbeta(t, 1.1, 1.7, log = TRUE))), 1e-10)

  # a != A: the quadrature over r
  for(shapes in list(c(1.3, 2.1, 1.7, 5.2), c(0.6, 4, 0.3, 1.1), c(6, 0.8, 2.4, 2.9))){
    state <- .bt_R2_total_state(shapes[[1L]], shapes[[2L]], open = shapes[[3L]], A = shapes[[4L]])
    reference <- .R2_total_ref_cdf(t, shapes[[1L]], shapes[[2L]], shapes[[3L]], shapes[[4L]])
    expect_lt(.R2_total_relative(.bt_R2_total_state_cdf(state, t), reference), 1e-8)
    expect_lt(.R2_total_relative(.bt_R2_total_state_cdf(state, t, lower.tail = FALSE),
                                 .R2_total_ref_cdf(t, shapes[[1L]], shapes[[2L]], shapes[[3L]], shapes[[4L]], lower.tail = FALSE)), 1e-7)
    expect_lt(.R2_total_relative(exp(.bt_R2_total_state_log_pdf(state, t)),
                                 .R2_total_ref_pdf(t, shapes[[1L]], shapes[[2L]], shapes[[3L]], shapes[[4L]])), 1e-7)
  }

  # the ends of the support: zero outside, the share of the open units at one
  state <- .bt_R2_total_state(1.3, 2.1, open = 1.7, A = 5.2)
  expect_identical(.bt_R2_total_state_cdf(state, c(-0.5, 0, 1, 2)), c(0, 0, 1, 1))
  expect_identical(.bt_R2_total_state_log_pdf(state, c(-0.5, 1.5)), c(-Inf, -Inf))
  expect_equal(.bt_R2_total_state_log_pdf(state, 1), stats::dbeta(1, 1.3, 2.1, log = TRUE) + log(1.7 / 5.2))
  # with b = 1 the density at one is finite, a A_O / A (the Beta(a, 1)
  # density at one times E[S]), and the limit of the density from inside
  ends <- .bt_R2_total_state(1.3, 1, open = 1.7, A = 5.2)
  expect_equal(.bt_R2_total_state_log_pdf(ends, 1), log(1.3 * 1.7 / 5.2), tolerance = 1e-12)
  expect_lt(abs(.R2_total_ref_pdf(1 - 1e-6, 1.3, 1, 1.7, 5.2) / (1.3 * 1.7 / 5.2) - 1), 1e-4)
  expect_lt(abs(exp(.bt_R2_total_state_log_pdf(ends, 1 - 1e-6)) / (1.3 * 1.7 / 5.2) - 1), 1e-4)

  # the open share near one: the law of r to rounding (the boundary state with
  # every unit open is the Beta total itself, tested on the cores below)
  near_full <- .bt_R2_total_state(1.3, 2.1, open = 5.2 * (1 - 1e-8), A = 5.2)
  expect_lt(max(abs(.bt_R2_total_state_cdf(near_full, t) - stats::pbeta(t, 1.3, 2.1))), 1e-7)
})

test_that("the components of a core: the atom, the Beta total of the full configuration and the open sets in between", {

  # three gated terms with fixed probabilities: the empty configuration is the
  # atom at zero, the full one the Beta total, the six others realized totals
  budget <- prior_R2(terms = c("x", "z", "w"), total = prior("beta", list(1.5, 2)),
                     allocation = R2_dirichlet(c(x = 1, z = 0.5, w = 2)), model = R2_model(sigma = 1),
                     inclusion = list(x = prior("spike", list(0.6)), z = prior("spike", list(0.5)), w = prior("spike", list(0.3))))
  core <- .R2_total_info(budget, ~ x + z + w)$prior_list$mu_R2
  components <- .bt_R2_core_total_components(core)
  expect_equal(components$atom, 0.4 * 0.5 * 0.7, tolerance = 1e-15)
  expect_equal(unname(components$shapes), matrix(c(1.5, 2), 1L))
  expect_equal(components$weights, 0.6 * 0.5 * 0.3, tolerance = 1e-15)
  open <- vapply(components$states, `[[`, numeric(1), "open")
  table <- data.frame(open = c(1, 0.5, 2, 1.5, 3, 2.5),
                      weight = c(0.6 * 0.5 * 0.7, 0.4 * 0.5 * 0.7, 0.4 * 0.5 * 0.3, 0.6 * 0.5 * 0.7, 0.6 * 0.5 * 0.3, 0.4 * 0.5 * 0.3))
  expect_setequal(open, table$open)
  expect_equal(components$state_weights, table$weight[match(open, table$open)], tolerance = 1e-14)
  expect_true(all(vapply(components$states, `[[`, numeric(1), "A") == 3.5))

  # the law: the spike at zero and the Beta total are plain priors
  law <- .bt_R2_core_total_law(core)
  parts <- lapply(seq_along(law), function(k) law[[k]])
  expect_identical(parts[[1L]]$distribution, "point")
  expect_identical(parts[[2L]]$distribution, "beta")
  expect_identical(unname(unlist(parts[[2L]]$parameters)), c(1.5, 2))
  expect_true(all(vapply(parts[-(1:2)], .bt_R2_is_total_state, logical(1))))

  # the distribution function and density of the core against the
  # configuration table and the quadrature
  t <- c(1e-3, 0.05, 0.2, 0.5, 0.8, 0.99)
  reference <- .R2_total_ref_mixture(t, 1.5, 2, 3.5, components$atom, components$weights, table$open, table$weight)
  expect_lt(.R2_total_relative(mcdf(core, t), reference), 1e-8)
  expect_equal(mcdf(core, c(-1, 0, 1)), c(0, components$atom, 1), tolerance = 1e-14)
  density <- .R2_total_ref_mixture(t, 1.5, 2, 3.5, components$atom, components$weights, table$open, table$weight, density = TRUE)
  expect_lt(.R2_total_relative(mpdf(core, t), density), 1e-7)
  expect_lt(max(abs(mlpdf(core, t) - log(density))), 1e-7)
  # one value at a time: the same density (every component counted once)
  expect_lt(.R2_total_relative(vapply(t, function(x) mpdf(core, x), numeric(1)), density), 1e-7)
  expect_lt(max(abs(vapply(t, function(x) mlpdf(core, x), numeric(1)) - log(density))), 1e-7)

  # the ends of the support with b = 1 (the shapes 1, 1.5 and 2, A = 4.5): at
  # one the Beta(1.5, 1) density 1.5 of the full configuration and
  # a A_O / A = A_O / 3 of the others; at zero the open set {x} alone
  # (A_O = 1): its share has the density A - 1 at zero and the odds
  # W ~ BetaPrime(1.5, 1) the inverse mean E[1 / W] = b / (a - 1) = 2
  # (shapes above one have density zero there)
  ends <- prior_R2(terms = c("x", "z", "w"), total = prior("beta", list(1.5, 1)),
                   allocation = R2_dirichlet(c(x = 1, z = 1.5, w = 2)), model = R2_model(sigma = 1),
                   inclusion = list(x = prior("spike", list(0.6)), z = prior("spike", list(0.5)), w = prior("spike", list(0.3))))
  core <- .R2_total_info(ends, ~ x + z + w)$prior_list$mu_R2
  configuration <- as.matrix(expand.grid(x = 0:1, z = 0:1, w = 0:1))
  weight <- apply(configuration, 1L, function(open) prod(ifelse(open == 1, c(0.6, 0.5, 0.3), c(0.4, 0.5, 0.7))))
  open <- as.vector(configuration %*% c(1, 1.5, 2))
  at_one <- sum(weight * 1.5 * open / 4.5)
  at_zero <- weight[open == 1] * 3.5 * 2
  expect_equal(mpdf(core, c(0, 1)), c(at_zero, at_one), tolerance = 1e-10)
  expect_equal(c(mpdf(core, 0), mpdf(core, 1)), c(at_zero, at_one), tolerance = 1e-10)
  expect_equal(c(mlpdf(core, 0), mlpdf(core, 1)), log(c(at_zero, at_one)), tolerance = 1e-10)
  inside <- c(1e-12, 1 - 1e-8)
  expect_lt(.R2_total_relative(vapply(inside, function(x) mpdf(core, x), numeric(1)), c(at_zero, at_one)), 1e-4)

  # a core without a fully open state (z absent, no Beta component): at zero
  # the share density A - 1 = 1.5 times E[1 / W] = b / (a - 1) = 4, at one
  # zero (b = 2), one value at a time and as a vector
  partial <- prior_R2(terms = c("x", "z"), total = prior("beta", list(1.5, 2)), allocation = R2_dirichlet(c(x = 1, z = 1.5)),
                      model = R2_model(sigma = 1))
  core <- .R2_total_info(partial, ~ x)$prior_list$mu_R2
  expect_equal(mpdf(core, c(0, 1)), c(6, 0), tolerance = 1e-10)
  expect_equal(c(mpdf(core, 0), mpdf(core, 1)), c(6, 0), tolerance = 1e-10)
  expect_equal(mlpdf(core, c(0, 1)), c(log(6), -Inf), tolerance = 1e-10)
  expect_equal(c(mlpdf(core, 0), mlpdf(core, 1)), c(log(6), -Inf), tolerance = 1e-10)
})

test_that("the mean and variance of the realized total: ordinary, wide and concentrated laws against independent references", {

  # a = A: T | O ~ Beta(A_O, b), its Beta moments
  closed <- prior_R2(terms = c("x", "z"), total = prior("beta", list(2.5, 1.7)), allocation = R2_dirichlet(c(x = 1.1, z = 1.4)),
                     model = R2_model(sigma = 1))
  closed_core <- .R2_total_info(closed, ~ x)$prior_list$mu_R2
  expect_lt(abs(mean(closed_core) / (1.1 / 2.8) - 1), 1e-6)
  expect_lt(abs(var(closed_core) / (1.1 * 1.7 / (2.8^2 * 3.8)) - 1), 1e-6)
  # and near one: Beta(2000, b) with the shapes 1999 and 1, T | O ~ Beta(1999, b)
  for(b in 1:2){
    near_one <- prior_R2(terms = c("x", "z"), total = prior("beta", list(2000, b)), allocation = R2_dirichlet(c(x = 1999, z = 1)),
                         model = R2_model(sigma = 1))
    core <- .R2_total_info(near_one, ~ x)$prior_list$mu_R2
    expect_lt(abs(mean(core) / (1999 / (1999 + b)) - 1), 1e-6)
    expect_lt(abs(var(core) / (1999 * b / ((1999 + b)^2 * (2000 + b))) - 1), 1e-6)
  }

  # wide laws (U-shaped and J-shaped totals with a small open share): the
  # moments over the percentiles of r and S
  for(case in list(list(a = 0.2, b = 0.2, alpha = c(x = 0.1, z = 0.9)), list(a = 1, b = 0.3, alpha = c(x = 0.05, z = 9.95)))){
    wide <- prior_R2(terms = c("x", "z"), total = prior("beta", list(case$a, case$b)), allocation = R2_dirichlet(case$alpha),
                     model = R2_model(sigma = 1))
    core <- .R2_total_info(wide, ~ x)$prior_list$mu_R2
    raw <- vapply(1:2, .R2_total_ref_percentile_moment, numeric(1), a = case$a, b = case$b, open = case$alpha[["x"]],
                  A = sum(case$alpha))
    expect_lt(abs(mean(core) / raw[[1L]] - 1), 1e-6)
    expect_lt(abs(var(core) / (raw[[2L]] - raw[[1L]]^2) - 1), 1e-6)
  }

  # a mixture of the atom, the Beta total and six open sets (the core of the
  # test above): the moments of the configurations by quadrature
  budget <- prior_R2(terms = c("x", "z", "w"), total = prior("beta", list(1.5, 2)),
                     allocation = R2_dirichlet(c(x = 1, z = 0.5, w = 2)), model = R2_model(sigma = 1),
                     inclusion = list(x = prior("spike", list(0.6)), z = prior("spike", list(0.5)), w = prior("spike", list(0.3))))
  core <- .R2_total_info(budget, ~ x + z + w)$prior_list$mu_R2
  configuration <- as.matrix(expand.grid(x = 0:1, z = 0:1, w = 0:1))
  weight <- apply(configuration, 1L, function(open) prod(ifelse(open == 1, c(0.6, 0.5, 0.3), c(0.4, 0.5, 0.7))))
  open <- as.vector(configuration %*% c(1, 0.5, 2))
  raw <- vapply(open, function(o){
    if(o == 0) return(c(0, 0))
    if(o == 3.5) return(c(1.5 / 3.5, 1.5 * 2.5 / (3.5 * 4.5)))
    c(.R2_total_ref_raw_moment(1, 1.5, 2, o, 3.5), .R2_total_ref_raw_moment(2, 1.5, 2, o, 3.5))
  }, numeric(2))
  reference <- c(mean = sum(weight * raw[1L, ]), var = sum(weight * raw[2L, ]) - sum(weight * raw[1L, ])^2)
  expect_lt(abs(mean(core) / reference[["mean"]] - 1), 1e-6)
  expect_lt(abs(var(core) / reference[["var"]] - 1), 1e-6)

  # laws concentrated near zero (one open term of a small share and absent
  # terms, a total Beta(a, b) with a small a and a large b): the bounds from
  # the series of the Beta-prime and Beta moments, within 1e-9 of each other
  data <- .R2_total_data()
  for(name in c("x2", "x3", "x4", "x5", "x6")) data[[name]] <- stats::rnorm(nrow(data))
  cases <- list(
    list(a = 0.1,  b = 50, alpha = c(x = 0.05, z = 20)),
    list(a = 0.5,  b = 30, alpha = c(x = 0.1, z = 49.9)),
    list(a = 0.05, b = 50, alpha = c(x = 0.05, x2 = 49.95, x3 = 50, x4 = 50, x5 = 50, x6 = 50)),
    list(a = 1,    b = 200, alpha = c(x = 0.5, z = 499.5))
  )
  for(case in cases){
    budget <- prior_R2(terms = names(case$alpha), total = prior("beta", list(case$a, case$b)),
                       allocation = R2_dirichlet(case$alpha), model = R2_model(sigma = 1))
    core <- JAGS_formula(~ x, "mu", data, list(intercept = prior("normal", list(0, 1)), R2 = budget))$prior_list$mu_R2
    bounds <- .R2_total_series_moments(case$a, case$b, case$alpha[["x"]], sum(case$alpha))
    expect_lt(diff(bounds$mean) / mean(bounds$mean), 1e-9)
    expect_lt(diff(bounds$var) / mean(bounds$var), 1e-9)
    expect_lt(abs(mean(core) / mean(bounds$mean) - 1), 1e-6)
    expect_lt(abs(var(core) / mean(bounds$var) - 1), 1e-6)
  }

  # a mean request does not evaluate the variance: mean() of one state runs
  # exactly one integral, var() three (the mean and the two variance tails)
  count_integrals <- function(moment){
    integrals <- 0L
    invisible(suppressMessages(trace("integrate", where = asNamespace("stats"), print = FALSE,
                                     tracer = function() integrals <<- integrals + 1L)))
    on.exit(suppressMessages(untrace("integrate", where = asNamespace("stats"))))
    moment(closed_core)
    integrals
  }
  expect_identical(count_integrals(mean), 1L)
  expect_identical(count_integrals(var), 3L)
  # the evaluations of the distribution function by mean()
  original <- .bt_R2_total_state_cdf
  calls <- 0L
  counting <- function(...){
    calls <<- calls + 1L
    original(...)
  }
  testthat::with_mocked_bindings(mean(closed_core), .bt_R2_total_state_cdf = counting, .package = "BayesTools")
  mean_calls <- calls
  # a failing distribution function (from its first evaluation for mean(),
  # after those of the mean for var()) refuses the moment it was integrating
  failing <- function(after){
    force(after)
    function(...){
      calls <<- calls + 1L
      if(calls > after) stop("a failure of the distribution function")
      original(...)
    }
  }
  calls <- 0L
  testthat::with_mocked_bindings(
    expect_error(mean(closed_core), "^The mean of the realized R-squared total .*a failure of the distribution function",
                 class = "BayesTools_R2_density_unavailable"),
    .bt_R2_total_state_cdf = failing(0L), .package = "BayesTools")
  calls <- 0L
  testthat::with_mocked_bindings(
    expect_error(var(closed_core), "^The variance of the realized R-squared total .*a failure of the distribution function",
                 class = "BayesTools_R2_density_unavailable"),
    .bt_R2_total_state_cdf = failing(mean_calls), .package = "BayesTools")
})

test_that("the mean and variance of the realized total near one, beside a narrow total and with a tiny total shape", {

  # one open set of x (the other allocation terms absent from the formula)
  core_of <- function(a, b, alpha, formula = ~ x){
    budget <- prior_R2(terms = names(alpha), total = prior("beta", list(a, b)), allocation = R2_dirichlet(alpha),
                       model = R2_model(sigma = 1))
    .R2_total_info(budget, formula)$prior_list$mu_R2
  }
  beta_moments <- function(p, q) c(p / (p + q), p * q / ((p + q)^2 * (p + q + 1)))
  public_moments <- function(core) c(mean(core), var(core), sd(core))
  with_sd <- function(moments) c(moments, sqrt(moments[[2L]]))
  # the reference of a state near one from the percentiles of 1 - T
  complement_moments <- function(a, b, open, A){
    raw <- vapply(1:2, .R2_total_ref_percentile_moment, numeric(1), a = a, b = b, open = open, A = A, complement = TRUE)
    c(1 - raw[[1L]], raw[[2L]] - raw[[1L]]^2)
  }

  # ordinary totals whose open set leaves the realized total near one, or
  # beside a narrow total (independent quadrature of the reviews, or Beta
  # moments at a = A: T | O ~ Beta(A_O, b)); the state (1, 2, 200, 201) is
  # the open set {x, z} of three allocation terms
  rows <- list(
    list(core = core_of(1, 2, c(x = 100, z = 100, w = 1), ~ x + z), reference = c(0.332500837485, 0.0554448608992)),
    list(core = core_of(2, 0.04, c(x = 1, z = 1)), reference = beta_moments(1, 0.04)),
    list(core = core_of(10, 0.05, c(x = 50, z = 50)), reference = complement_moments(10, 0.05, 50, 100)),
    list(core = core_of(30, 0.05, c(x = 20, z = 0.5)), reference = c(0.998293914993, 5.62205275653e-5)),
    list(core = core_of(100, 0.05, c(x = 50, z = 50)), reference = beta_moments(50, 0.05)),
    list(core = core_of(100, 1, c(x = 99, z = 1.1)), reference = c(0.989990101188, 9.82119880192e-5))
  )
  for(row in rows){
    expect_lt(max(abs(public_moments(row$core) / with_sd(row$reference) - 1)), 1e-8)
  }

  # the prior summary of plot_ensemble_models(): the prior mean 1 / 1.04 and the
  # central interval of Beta(1, 0.04) of the second row
  core <- rows[[2L]]$core
  set.seed(1)
  draws <- rng(core, 1000)
  summary <- data.frame(Mean = mean(draws), "0.025" = unname(stats::quantile(draws, 0.025)),
                        "0.975" = unname(stats::quantile(draws, 0.975)), check.names = FALSE)
  class(summary) <- c("BayesTools_table", "BayesTools_runjags_summary", "data.frame")
  attr(summary, "parameters") <- "mu_R2"
  models <- list(list(fit = structure(list(), prior_list = list(mu_R2 = core)), fit_summary = summary,
                      inference = list(prior_prob = 1, post_prob = 1, inclusion_BF = NA_real_)))
  figure <- plot_ensemble_models(models, list(mu_R2 = structure(draws, class = "mixed_posteriors", prior_list = list(core))),
                        list(mu_R2 = structure(list(), is_null = FALSE)), "mu_R2", plot_type = "ggplot", prior = TRUE)
  layers <- ggplot2::ggplot_build(figure)$data
  expect_lt(min(abs(unlist(lapply(layers, `[[`, "x")) * 1.04 - 1), na.rm = TRUE), 1e-8)
  # (the prior interval is the upper of the two interval layers; both of its ends)
  intervals <- Filter(function(layer) all(c("xmin", "xmax") %in% names(layer)), layers)
  expect_length(intervals, 2L)
  prior_interval <- intervals[[which.max(vapply(intervals, function(layer) layer$y[[1L]], numeric(1)))]]
  expect_lt(abs(prior_interval$xmin[[1L]] / stats::qbeta(0.025, 1, 0.04) - 1), 1e-6)
  expect_lt(abs(prior_interval$xmax[[1L]] / stats::qbeta(0.975, 1, 0.04) - 1), 1e-6)

  # states near one that the standardized logit scale refused: the Beta
  # moments at a = A and mpmath references (40 digits)
  state_moments <- function(a, b, open, A) .bt_R2_total_state_moments(.bt_R2_total_state(a, b, open, A), "var")
  expect_lt(max(abs(state_moments(800, 0.05, 799, 800) / beta_moments(799, 0.05) - 1)), 1e-8)
  expect_lt(max(abs(state_moments(1000, 2, 500, 500.5) / c(0.99800199800799195982, 1.9900358722914287798e-6) - 1)), 1e-8)
  expect_lt(max(abs(state_moments(1000, 1000, 1000, 1001) / c(0.49975012506228139107, 0.00012499984390656909421) - 1)), 1e-8)
  # a tiny total shape a = 0.001 (about half of the mass of Beta(0.001, 20)
  # lies below the smallest positive double)
  expect_lt(max(abs(state_moments(0.001, 20, 1, 2) / c(2.54155939719e-05, 8.33041866360e-07) - 1)), 1e-8)
  # a narrow total beside a tiny open share (mpmath), where the standardized
  # logit scale converged falsely
  core <- core_of(100, 100, c(x = 0.01, z = 0.99))
  expect_lt(max(abs(public_moments(core) / with_sd(c(0.0069321435073451, 0.0019189978658)) - 1)), 1e-8)
  expect_lt(max(abs(state_moments(80, 80, 0.008, 1.1) / c(0.005129056977089394531, 0.0013775768539618417769) - 1)), 1e-8)
  # a total with a small shape a beside a large open share: the mean of the
  # review (ten digits) and the variance over the percentiles of r and S
  shapes <- c(0.0613030210447696, 24.969657870264, 60.686963841718, 61.7728313226549)
  raw <- vapply(1:2, .R2_total_ref_percentile_moment, numeric(1), a = shapes[[1L]], b = shapes[[2L]], open = shapes[[3L]],
                A = shapes[[4L]])
  expect_lt(max(abs(do.call(state_moments, as.list(shapes)) / c(0.002407737917, raw[[2L]] - raw[[1L]]^2) - 1)), 1e-6)

  # a near-one core with an always open term (x = 100) and gated terms
  # (z = 1, w = 0.5) of a total Beta(200, 1): the Beta total and three
  # open sets (mpmath reference of the mixture)
  budget <- prior_R2(terms = c("x", "z", "w"), total = prior("beta", list(200, 1)), allocation = R2_dirichlet(c(x = 100, z = 1, w = 0.5)),
                     model = R2_model(sigma = 1), inclusion = list(z = prior("spike", list(0.3)), w = prior("spike", list(0.6))))
  core <- .R2_total_info(budget, ~ x + z + w)$prior_list$mu_R2
  expect_length(.bt_R2_core_total_components(core)$states, 3L)
  expect_lt(max(abs(public_moments(core) / with_sd(c(0.99498023973933917526, 0.000024949791882034926882)) - 1)), 1e-8)
})

test_that("the law of the realized total is refused when the sum of the allocation shapes cannot resolve a unit", {

  # 1e15 + 0.01 == 1e15 in doubles: the open sets that miss z cannot be told
  # from the full one
  budget <- prior_R2(terms = c("x", "z", "w"), total = prior("beta", list(2.1, 1.3)),
                     allocation = R2_dirichlet(c(x = 1e15, z = 0.01, w = 0.05)), model = R2_model(sigma = 1),
                     inclusion = list(z = prior("spike", list(0.2)), w = prior("spike", list(0.6))))
  core <- .R2_total_info(budget, ~ x + z + w)$prior_list$mu_R2
  expect_error(mcdf(core, 0.3), "differ by more than double precision resolves (1e+15 and 0.01", fixed = TRUE,
               class = "BayesTools_R2_density_unavailable")
  # an always open unit of 1 beside a gated 1e17: the open set {x} has
  # A - A_O == A
  budget <- prior_R2(terms = c("x", "z"), total = prior("beta", list(1.5, 2)), allocation = R2_dirichlet(c(x = 1, z = 1e17)),
                     model = R2_model(sigma = 1), inclusion = list(z = prior("spike", list(0.5))))
  core <- .R2_total_info(budget, ~ x + z)$prior_list$mu_R2
  expect_error(mcdf(core, c(0.1, 0.5)), "differ by more than double precision resolves (1e+17 and 1 ", fixed = TRUE,
               class = "BayesTools_R2_density_unavailable")
})

test_that("the law of a core with always open, gated and absent terms: its methods agree with each other and with draws", {

  # x always open (0.7), z and w gated (1 each, 0.5 and 0.3), f absent (2.5),
  # a spike-and-slab total: the open sets {x, z} and {x, w} merge (A_O = 1.7)
  budget <- prior_R2(terms = c("x", "z", "w", "f"), total = .R2_total_spike(0.8, prior("beta", list(1.3, 2.1))),
                     allocation = R2_dirichlet(c(x = 0.7, z = 1, w = 1, f = 2.5)), model = R2_model(sigma = 1),
                     inclusion = list(z = prior("spike", list(0.5)), w = prior("spike", list(0.3))))
  core <- .R2_total_info(budget, ~ x + z + w)$prior_list$mu_R2
  components <- .bt_R2_core_total_components(core)
  expect_equal(components$atom, 0.2, tolerance = 1e-15)
  expect_identical(nrow(components$shapes), 0L)
  open <- vapply(components$states, `[[`, numeric(1), "open")
  expect_equal(sort(open), c(0.7, 1.7, 2.7), tolerance = 1e-15)
  weights <- 0.8 * c(0.5 * 0.7, 0.5 * 0.7 + 0.5 * 0.3, 0.5 * 0.3)
  expect_equal(components$state_weights[order(open)], weights, tolerance = 1e-14)

  t <- c(0.02, 0.1, 0.3, 0.6, 0.9)
  reference <- .R2_total_ref_mixture(t, 1.3, 2.1, 5.2, 0.2, 0, c(0.7, 1.7, 2.7), weights)
  expect_lt(.R2_total_relative(mcdf(core, t), reference), 1e-8)
  expect_lt(.R2_total_relative(mccdf(core, t), 1 - reference), 1e-7)
  expect_lt(.R2_total_relative(mpdf(core, t), .R2_total_ref_mixture(t, 1.3, 2.1, 5.2, 0.2, 0, c(0.7, 1.7, 2.7), weights,
                                                                     density = TRUE)), 1e-7)

  # the density integrates to one minus the atom (a power law at zero)
  mass <- stats::integrate(function(x) mpdf(core, x), 0, 1, rel.tol = 1e-10)$value
  expect_lt(abs(mass - 0.8), 1e-7)
  # the density is the derivative of the distribution function
  h <- 1e-5
  derivative <- (mcdf(core, t + h) - mcdf(core, t - h)) / (2 * h)
  expect_lt(.R2_total_relative(derivative, mpdf(core, t)), 1e-6)
  # the quantiles invert the distribution function; within the atom, zero
  p <- c(0.1, 0.15, 0.25, 0.5, 0.9, 0.999)
  q <- mquant(core, p)
  expect_identical(q[1:2], c(0, 0))
  expect_lt(max(abs(mcdf(core, q[-(1:2)]) - p[-(1:2)])), 1e-9)
  # the moments are those of the density
  moments <- c(mean = stats::integrate(function(x) x * mpdf(core, x), 0, 1, rel.tol = 1e-10)$value,
               second = stats::integrate(function(x) x^2 * mpdf(core, x), 0, 1, rel.tol = 1e-10)$value)
  expect_lt(abs(mean(core) - moments[["mean"]]), 1e-7)
  expect_lt(abs(var(core) - (moments[["second"]] - moments[["mean"]]^2)), 1e-7)

  # the joint prior draws of the budget and the draws of a single open set
  # agree with the distribution functions (within 4.5 binomial standard
  # errors at each value)
  set.seed(1)
  draws <- rng(core, 40000)
  se <- function(p, n) sqrt(p * (1 - p) / n)
  expect_lt(abs(mean(draws == 0) - 0.2), 4.5 * se(0.2, 40000))
  expect_true(all(abs(vapply(t, function(v) mean(draws <= v), numeric(1)) - reference) <= 4.5 * se(reference, 40000)))
  law <- .bt_R2_core_total_law(core)
  state <- law[[which(vapply(seq_along(law), function(k) .bt_R2_is_total_state(law[[k]]), logical(1)))[[1L]]]]
  set.seed(2)
  state_draws <- rng(state, 40000)
  state_cdf <- mcdf(state, t)
  expect_true(all(abs(vapply(t, function(v) mean(state_draws <= v), numeric(1)) - state_cdf) <= 4.5 * se(state_cdf, 40000)))
  expect_lt(abs(mean(state_draws) - mean(state)), 4.5 * sqrt(var(state) / 40000))
  # a state prints as the realized total of its open set
  expect_match(capture.output(print(state)),
               "R2 realized total of budget 'R2': R2 ~ Beta(1.3, 2.1) in the full model, open allocation 2.7 of 5.2", fixed = TRUE)
})

test_that("the states of a shared gate rate and of a diluted budget enter as the configurations of the budget", {

  t <- c(0.02, 0.1, 0.3, 0.6, 0.9)
  alpha <- c(x = 1, z = 0.5, w = 2)
  subsets <- list(c("x"), c("z"), c("w"), c("x", "z"), c("x", "w"), c("z", "w"))
  open <- vapply(subsets, function(terms) sum(alpha[terms]), numeric(1))

  # a shared Beta(1, 1) rate: k of 3 gates open with probability 1/4 each
  shared <- prior_R2(terms = names(alpha), total = prior("beta", list(1.5, 2)), allocation = R2_dirichlet(alpha),
                     inclusion = prior("beta", list(1, 1)), model = R2_model(sigma = 1))
  core <- .R2_total_info(shared, ~ x + z + w)$prior_list$mu_R2
  reference <- .R2_total_ref_mixture(t, 1.5, 2, 3.5, 1 / 4, 1 / 4, open, rep(1 / 12, 6))
  expect_lt(.R2_total_relative(mcdf(core, t), reference), 1e-8)
  # its density, at a vector and one value at a time
  density <- .R2_total_ref_mixture(t, 1.5, 2, 3.5, 1 / 4, 1 / 4, open, rep(1 / 12, 6), density = TRUE)
  expect_lt(.R2_total_relative(mpdf(core, t), density), 1e-7)
  expect_lt(.R2_total_relative(vapply(t, function(x) mpdf(core, x), numeric(1)), density), 1e-7)
  expect_lt(max(abs(vapply(t, function(x) mlpdf(core, x), numeric(1)) - log(density))), 1e-7)

  # equal shapes (1, 1, 2) under a shared Beta(1.3, 2.1) rate: the open sets
  # {w} (one gate) and {x, z} (two gates) have the same A_O = 2 and different
  # probabilities; the realized total sums them
  equal <- prior_R2(terms = c("x", "z", "w"), total = prior("beta", list(1.5, 2)), allocation = R2_dirichlet(c(x = 1, z = 1, w = 2)),
                    inclusion = prior("beta", list(1.3, 2.1)), model = R2_model(sigma = 1))
  core <- .R2_total_info(equal, ~ x + z + w)$prior_list$mu_R2
  configuration <- as.matrix(expand.grid(x = 0:1, z = 0:1, w = 0:1))
  weight <- .R2_total_shared_weight(rowSums(configuration), 3, 1.3, 2.1)
  open <- as.vector(configuration %*% c(1, 1, 2))
  between <- open > 0 & open < 4
  components <- .bt_R2_core_total_components(core)
  state_open <- vapply(components$states, `[[`, numeric(1), "open")
  expect_equal(sort(state_open), c(1, 2, 3))
  expect_equal(components$state_weights[order(state_open)], as.vector(tapply(weight[between], open[between], sum)), tolerance = 1e-14)
  reference <- .R2_total_ref_mixture(t, 1.5, 2, 4, weight[open == 0], weight[open == 4], open[between], weight[between])
  expect_lt(.R2_total_relative(mcdf(core, t), reference), 1e-8)

  # dilution: the configuration law of the oracle (gate i the bit i of the
  # row, the empty configuration first and the full one last)
  diluted <- prior_R2(terms = names(alpha), total = prior("beta", list(1.5, 2)), allocation = R2_dirichlet(alpha),
                      inclusion = prior("spike", list(0.5)), dilution = 1, model = R2_model(sigma = 1))
  core <- .R2_total_info(diluted, ~ x + z + w)$prior_list$mu_R2
  X <- stats::model.matrix(~ x + z + w, .R2_total_data())
  oracle <- R2_oracle_law(X, list(x = 2, z = 3, w = 4), 1, omega = 1, pi = rep(0.5, 3))
  configuration <- as.matrix(oracle[, names(alpha)])
  between <- 2:7
  reference <- .R2_total_ref_mixture(t, 1.5, 2, 3.5, oracle$on[[1L]], oracle$on[[8L]],
    as.vector(configuration[between, ] %*% alpha), oracle$on[between])
  expect_lt(.R2_total_relative(mcdf(core, t), reference), 1e-8)
  # and the prior draws of the diluted budget (4.5 binomial standard errors)
  set.seed(3)
  draws <- rng(core, 40000)
  expect_lt(abs(mean(draws == 0) - oracle$on[[1L]]), 4.5 * sqrt(oracle$on[[1L]] * (1 - oracle$on[[1L]]) / 40000))
  expect_true(all(abs(vapply(t, function(v) mean(draws <= v), numeric(1)) - reference) <=
                    4.5 * sqrt(reference * (1 - reference) / 40000)))
})

test_that("a factor and its interaction under a kernel law: their coded coefficients are the units of the open sets", {

  # ~ x * f with the three-level factor f: f and x:f have two coded
  # coefficients each, each with its term's concentration (A = 1 + 2 * 1.3 +
  # 2 * 2.1 = 7.8); the three terms gated independently
  budget <- prior_R2(terms = c("x", "f", "x:f"), total = prior("beta", list(1.5, 2)),
                     allocation = R2_dirichlet(c(x = 1, f = 1.3, "x:f" = 2.1)), model = R2_model(law = "normal", sigma = 1),
                     inclusion = list(x = prior("spike", list(0.5)), f = prior("spike", list(0.4)), "x:f" = prior("spike", list(0.7))))
  core <- .R2_total_info(budget, ~ x * f)$prior_list$mu_R2
  configuration <- as.matrix(expand.grid(x = 0:1, f = 0:1, xf = 0:1))
  weight <- apply(configuration, 1L, function(open) prod(ifelse(open == 1, c(0.5, 0.4, 0.7), c(0.5, 0.6, 0.3))))
  open <- as.vector(configuration %*% c(1, 2 * 1.3, 2 * 2.1))
  count <- rowSums(configuration)
  between <- count > 0 & count < 3
  components <- .bt_R2_core_total_components(core)
  expect_equal(components$atom, weight[count == 0], tolerance = 1e-15)
  expect_equal(components$weights, weight[count == 3], tolerance = 1e-15)

  t <- c(0.02, 0.1, 0.3, 0.6, 0.9)
  reference <- .R2_total_ref_mixture(t, 1.5, 2, 7.8, weight[count == 0], weight[count == 3], open[between], weight[between])
  expect_lt(.R2_total_relative(mcdf(core, t), reference), 1e-8)
  density <- .R2_total_ref_mixture(t, 1.5, 2, 7.8, weight[count == 0], weight[count == 3], open[between], weight[between],
                                   density = TRUE)
  expect_lt(.R2_total_relative(mpdf(core, t), density), 1e-7)
})

test_that("the realized total conditioned on another term of its budget is the law of the open sets that contain it", {

  t <- c(0.02, 0.1, 0.3, 0.6, 0.9)
  # independent gates: x always open (0.7), z and w gated (1 each, 0.5 and
  # 0.3), f absent (2.5), the spike 0.8; given z open (the spike and its gate)
  # the open sets {x, z} and {x, z, w}, of probabilities 0.7 and 0.3
  budget <- prior_R2(terms = c("x", "z", "w", "f"), total = .R2_total_spike(0.8, prior("beta", list(1.3, 2.1))),
                     allocation = R2_dirichlet(c(x = 0.7, z = 1, w = 1, f = 2.5)), model = R2_model(sigma = 1),
                     inclusion = list(z = prior("spike", list(0.5)), w = prior("spike", list(0.3))))
  fit <- .R2_total_fit(budget, ~ x + z + w, n = 1000L)
  mixed <- as_mixed_posteriors(fit, c("mu_R2", "mu_z"), conditional = "mu_z")
  law <- attr(mixed$mu_R2, "prior_list")
  expect_lt(.R2_total_relative(.R2_total_law_values(law, t), .R2_total_ref_mixture(t, 1.3, 2.1, 5.2, 0, 0, c(1.7, 2.7), c(0.7, 0.3))), 1e-8)
  expect_lt(.R2_total_relative(.R2_total_law_values(law, t, density = TRUE),
                               .R2_total_ref_mixture(t, 1.3, 2.1, 5.2, 0, 0, c(1.7, 2.7), c(0.7, 0.3), density = TRUE)), 1e-7)

  # a shared Beta(1.3, 2.1) rate over x, z and w (1, 0.5 and 2): the
  # configurations with z open, reweighted by their beta-binomial
  # probabilities; the full one is the Beta total
  shared <- prior_R2(terms = c("x", "z", "w"), total = prior("beta", list(1.5, 2)), allocation = R2_dirichlet(c(x = 1, z = 0.5, w = 2)),
                     inclusion = prior("beta", list(1.3, 2.1)), model = R2_model(sigma = 1))
  fit <- .R2_total_fit(shared, ~ x + z + w, n = 1000L)
  mixed <- as_mixed_posteriors(fit, c("mu_R2", "mu_z"), conditional = "mu_z")
  law <- attr(mixed$mu_R2, "prior_list")
  configuration <- as.matrix(expand.grid(x = 0:1, z = 0:1, w = 0:1))
  configuration <- configuration[configuration[, "z"] == 1, ]
  weight <- .R2_total_shared_weight(rowSums(configuration), 3, 1.3, 2.1)
  weight <- weight / sum(weight)
  open <- as.vector(configuration %*% c(1, 0.5, 2))
  partial <- open < 3.5
  expect_lt(.R2_total_relative(.R2_total_law_values(law, t),
                               .R2_total_ref_mixture(t, 1.5, 2, 3.5, 0, weight[!partial], open[partial], weight[partial])), 1e-8)
  expect_lt(.R2_total_relative(.R2_total_law_values(law, t, density = TRUE),
                               .R2_total_ref_mixture(t, 1.5, 2, 3.5, 0, weight[!partial], open[partial], weight[partial],
                                                     density = TRUE)), 1e-7)
})

test_that("hypothesis_BF() tests the realized total: intervals and points, conditional and marginal", {

  budget <- prior_R2(terms = c("x", "z", "w", "f"), total = .R2_total_spike(0.8, prior("beta", list(1.3, 2.1))),
                     allocation = R2_dirichlet(c(x = 0.7, z = 1, w = 1, f = 2.5)), model = R2_model(sigma = 1),
                     inclusion = list(z = prior("spike", list(0.5)), w = prior("spike", list(0.3))))
  fit <- .R2_total_fit(budget, ~ x + z + w)
  core <- attr(fit, "prior_list")$mu_R2
  draws <- as.matrix(coda::as.mcmc.list(fit))[, "mu_R2"]
  atom <- 0.2
  probabilities <- function(hypothesis, conditional){
    table <- hypothesis_BF(fit, hypothesis, conditional = conditional, include_probabilities = TRUE)
    c(BF = table$BF, prior = table$prior_prob_alt, posterior = table$posterior_prob_alt)
  }
  odds <- function(p) p / (1 - p)

  # a region: the prior probability from the law, the posterior from the
  # draws, conditional on a nonzero total by default
  marginal <- probabilities("R2{total} > 0.3", conditional = FALSE)
  expect_equal(marginal[["prior"]], mccdf(core, 0.3), tolerance = 1e-12)
  expect_identical(marginal[["posterior"]], mean(draws > 0.3))
  expect_equal(marginal[["BF"]], odds(marginal[["posterior"]]) / odds(marginal[["prior"]]), tolerance = 1e-12)
  conditional <- probabilities("R2{total} > 0.3", conditional = TRUE)
  expect_equal(conditional[["prior"]], mccdf(core, 0.3) / (1 - atom), tolerance = 1e-12)
  expect_equal(conditional[["posterior"]], mean(draws[draws > 0] > 0.3), tolerance = 1e-12)
  # a two-sided interval
  interval <- probabilities("0.1 < R2{total} < 0.4", conditional = TRUE)
  expect_equal(interval[["prior"]], (mcdf(core, 0.4) - mcdf(core, 0.1)) / (1 - atom), tolerance = 1e-10)
  expect_equal(interval[["posterior"]], mean(draws[draws > 0] > 0.1 & draws[draws > 0] < 0.4), tolerance = 1e-12)
  # the atoms: a nonzero total against zero
  nonzero <- probabilities("R2{total} > 0", conditional = FALSE)
  expect_equal(nonzero[["prior"]], 1 - atom, tolerance = 1e-12)
  expect_identical(nonzero[["posterior"]], mean(draws > 0))
  # the model-level form
  model <- hypothesis_BF_model(fit, "R2{total} > 0.3")
  expect_s3_class(model, "BayesTools_hypothesis_BF")
  expect_true(is.finite(as.data.frame(model)$BF10))

  # a point: the Savage-Dickey ratio with the exact prior ordinate
  for(conditional in c(TRUE, FALSE)){
    point <- hypothesis_BF(fit, "R2{total} = 0.3", conditional = conditional)
    diagnostics <- attr(point, "numerical_diagnostics")[[1L]]
    expect_equal(diagnostics$log_prior, log(mpdf(core, 0.3) / if(conditional) 1 - atom else 1), tolerance = 1e-10)
    expect_lt(abs(log(as.data.frame(point)$BF10) - (diagnostics$log_prior - diagnostics$log_posterior)), 1e-12)
  }
  # zero: a bound of the support given a nonzero total, the atom otherwise
  # (as for the other totals with a spike-and-slab: its inclusion Bayes factor)
  expect_error(hypothesis_BF(fit, "R2{total} = 0", conditional = TRUE), "is a bound of its support",
               class = "BayesTools_hypothesis_target")
  expect_error(hypothesis_BF(fit, "R2{total} = 0", conditional = FALSE), class = "BayesTools_point_mass_at_null")

  # standardized predictors: the total is the same on the fitted and the
  # original scale; its prior probability is that of the configuration table
  # (the open sets {x}, {x, z} or {x, w}, and {x, z, w}) by quadrature
  scaled <- .R2_total_fit(budget, ~ x + z + w, formula_scale = list(x = TRUE, z = TRUE))
  expect_true(length(attr(scaled, "formula_scale")$mu) > 0L)
  scaled_draws <- as.matrix(coda::as.mcmc.list(scaled))[, "mu_R2"]
  above <- 1 - .R2_total_ref_mixture(0.3, 1.3, 2.1, 5.2, 0.2, 0, c(0.7, 1.7, 2.7), 0.8 * c(0.35, 0.5, 0.15))
  for(transform_scaled in c(FALSE, TRUE)){
    for(conditional in c(FALSE, TRUE)){
      table <- hypothesis_BF(scaled, "R2{total} > 0.3", conditional = conditional, transform_scaled = transform_scaled,
                             include_probabilities = TRUE)
      expect_equal(table$prior_prob_alt, above / if(conditional) 0.8 else 1, tolerance = 1e-8,
                   info = paste(transform_scaled, conditional))
      kept <- if(conditional) scaled_draws[scaled_draws > 0] else scaled_draws
      expect_equal(table$posterior_prob_alt, mean(kept > 0.3), tolerance = 1e-12, info = paste(transform_scaled, conditional))
      expect_equal(as.numeric(table$BF), odds(mean(kept > 0.3)) / odds(above / if(conditional) 0.8 else 1), tolerance = 1e-8,
                   info = paste(transform_scaled, conditional))
    }
  }
})

test_that("parameter_prior_density() and the prior plots of the realized total follow its law", {

  budget <- prior_R2(terms = c("x", "z", "w", "f"), total = .R2_total_spike(0.8, prior("beta", list(1.3, 2.1))),
                     allocation = R2_dirichlet(c(x = 0.7, z = 1, w = 1, f = 2.5)), model = R2_model(sigma = 1),
                     inclusion = list(z = prior("spike", list(0.5)), w = prior("spike", list(0.3))))
  fit <- .R2_total_fit(budget, ~ x + z + w, n = 1000L)
  core <- attr(fit, "prior_list")$mu_R2
  selection <- parameter_catalog_resolve(parameter_catalog(fit), alias = "R2{total}")
  density <- parameter_prior_density(fit, selection)
  # the exact ordinate and the atom
  expect_equal(prior_density_ordinate(density, 0.3)$log_density, log(mpdf(core, 0.3)), tolerance = 1e-10)
  expect_equal(density$points$p, 0.2, tolerance = 1e-14)
  # the display grid: the density of the continuous part given a nonzero
  # total, as for the spike-and-slab totals that had a law before; the grid
  # renormalizes each component by its discretized mass (log offsets of about
  # 1e-4 here; 9e-5 for a Beta(0.7, 2) slab)
  grid <- density$density
  inner <- which(grid$x > 1e-3 & grid$x < 0.999)
  inner <- inner[seq(1L, length(inner), length.out = 40L)]
  expect_lt(max(abs(log(grid$y[inner]) - (mlpdf(core, grid$x[inner]) - log(0.8)))), 1e-3)
  spiked <- .R2_total_fit(prior_R2(terms = c("x", "z", "f"), total = .R2_total_spike(0.5, prior("beta", list(1.5, 2))),
                                   model = R2_model(sigma = 1)), n = 1000L)
  spiked_grid <- parameter_prior_density(spiked, parameter_catalog_resolve(parameter_catalog(spiked), alias = "R2{total}"))$density
  expect_lt(max(abs(log(spiked_grid$y[inner]) - stats::dbeta(spiked_grid$x[inner], 1.5, 2, log = TRUE))), 1e-3)

  # the prior plot of the core, on both routes, is its law
  plot <- plot(core, plot_type = "ggplot", n_points = 200)
  expect_s3_class(plot, "ggplot")
  layers <- function(plot) lapply(ggplot2::ggplot_build(plot)$data, function(layer) layer[, intersect(c("x", "y"), names(layer))])
  expect_equal(layers(plot_prior_list(list(core), plot_type = "ggplot", n_points = 200)), layers(plot), tolerance = 1e-12)
  curve <- Filter(function(layer) nrow(layer) > 10L, layers(plot))[[1L]]
  curve <- curve[curve$x > 0 & curve$x < 1, ]
  expect_lt(.R2_total_relative(curve$y, mpdf(core, curve$x)), 1e-10)
  # and the prior overlay of the mixed posterior: the prior layers (drawn
  # first) and then the layers of the plot without the prior (the posterior
  # curve and the spike of its zero draws); the prior curve is the
  # unconditional density, mpdf() to 1e-6 (the display interpolates the log
  # density of each state to 1e-6), and the prior spike is the atom 0.2 at
  # zero, its height divided by the scale of the secondary axis
  mixed <- as_mixed_posteriors(fit, parameters = "mu_R2")
  draws <- as.numeric(mixed$mu_R2)
  overlay <- plot_posterior(mixed, parameter = "mu_R2", prior = TRUE, plot_type = "ggplot")
  posterior_only <- plot_posterior(mixed, parameter = "mu_R2", prior = FALSE, plot_type = "ggplot")
  built <- ggplot2::ggplot_build(overlay)$data
  posterior_built <- ggplot2::ggplot_build(posterior_only)$data
  is_spike <- function(layer) "yend" %in% names(layer)
  xy <- function(layers){
    curve <- Filter(Negate(is_spike), layers)
    expect_length(curve, 1L)
    curve[[1L]][, c("x", "y")]
  }
  spike_mass <- function(layers){
    spike <- Filter(is_spike, layers)
    expect_length(spike, 1L)
    expect_equal(c(spike[[1L]]$x, spike[[1L]]$xend), c(0, 0))
    spike[[1L]]$yend / overlay$bt_scale_y2_state$scale_y2
  }
  expect_length(posterior_built, 2L)
  expect_length(built, 4L)
  prior_layers <- built[1:2]
  posterior_layers <- built[3:4]
  expect_equal(xy(posterior_layers), xy(posterior_built))
  prior_curve <- xy(prior_layers)
  prior_curve <- prior_curve[prior_curve$x > 0 & prior_curve$x < 1, ]
  expect_gt(nrow(prior_curve), 100L)
  expect_lt(.R2_total_relative(prior_curve$y, mpdf(core, prior_curve$x)), 1e-6)
  expect_equal(spike_mass(prior_layers), 0.2, tolerance = 1e-10)
  expect_equal(spike_mass(posterior_layers), mean(draws == 0), tolerance = 1e-10)
})

test_that("'redistribute' and binary-share budgets keep the values of BayesTools 08834fad", {

  # literals computed at 08834fad (before the realized total of the open sets
  # had a law); every value is reproduced to rounding
  spike <- function(p) .R2_total_spike(p, prior("beta", list(1.5, 2)))
  budgets <- list(
    redistribute_gated = list(budget = prior_R2(terms = c("x", "z", "f"), total = spike(0.6), allocation = R2_dirichlet(c(1, 0.5, 2)),
                                                inclusion = prior("beta", list(1, 1)), model = R2_model(sigma = 1), gate_action = "redistribute")),
    redistribute_absent = list(budget = prior_R2(terms = c("x", "z", "f", "w"), allocation = R2_dirichlet(c(x = 1, z = 0.5, f = 2, w = 1.5)),
                                                 inclusion = list(x = prior("spike", list(0.3)), f = prior("beta", list(2, 2))),
                                                 model = R2_model(sigma = 1), gate_action = "redistribute")),
    redistribute_linked = list(budget = prior_R2(terms = c("x", "z", "f"), total = prior("beta", list(3.5, 2)), allocation = R2_dirichlet(c(1, 0.5, 2)),
                                                 inclusion = prior("beta", list(1, 1)), model = R2_model(convention = "linked", sigma = 1),
                                                 gate_action = "redistribute")),
    remove_spike_only = list(budget = prior_R2(terms = c("x", "z", "f"), total = spike(0.5), model = R2_model(sigma = 1))),
    remove_single_gated = list(budget = prior_R2(terms = "x", inclusion = prior("spike", list(0.4)), total = prior("beta", list(2, 3)),
                                                 model = R2_model(sigma = 1)), formula = ~ x),
    redistribute_diluted = list(budget = prior_R2(terms = c("x", "z", "f"), inclusion = prior("spike", list(0.5)), dilution = 1,
                                                  model = R2_model(sigma = 1), gate_action = "redistribute"))
  )
  expected <- list(
    redistribute_gated = list(
      mcdf = c(0, 0.40000000000000002, 0.40004740570440361, 0.41626739453631101, 0.51806438921198894, 0.77123106012293752, 0.9581225671839475, 0.99999887537507037, 1, 1),
      mpdf = c(0.071080096106434759, 0.47795953019058007, 0.80498447189992428, 0.79549512883486606, 0.40249223594996214, 0.0022488747186092898),
      mquant = c(0, 0, 0, 0.10832007698274017, 0.17720919621187686, 0.41362749312256203, 0.78063182763770189, 0.97003487796181787, 1),
      moments = c(0.25714285714285712, 0.076734693877551011),
      region_u = c(1.0172717936318925, 0.39789037628059376, 0.40200000000000002),
      region_c = c(1.02870085418198, 0.66315062713432293, 0.6694421315570358),
      point_c = c(1.0591657199890248)
    ),
    redistribute_absent = list(
      mcdf = c(0, 0, 0.0010000000000000002, 0.05000000000000001, 0.20000000000000001, 0.5, 0.80000000000000004, 0.999, 1, 1),
      mpdf = c(1, 1, 1, 1, 1, 1),
      mquant = c(0, 0.01, 0.20000000000000001, 0.45000000000000001, 0.5, 0.69999999999999996, 0.94999999999999996, 0.999, 1),
      moments = c(0.5, 0.083333333333333329),
      region_u = c(0.96515679442508706, 0.69999999999999996, 0.6925),
      region_c = c(0.96515679442508706, 0.69999999999999996, 0.6925),
      point_c = c(0.98463506727434758)
    ),
    redistribute_linked = list(
      mcdf = c(0, 0.25, 0.25412495633715004, 0.28870107879495999, 0.36737704392412612, 0.59933777854478953, 0.89862104776989327, 0.99999665035200669, 1, 1),
      mpdf = c(2.1513430082444684, 0.52621046129761173, 0.57746396359130214, 0.96494173423694241, 0.86635160084414964, 0.0066947794727733132),
      mquant = c(0, 0, 0, 0.3260090345432255, 0.38969259775142462, 0.60010543017526574, 0.86605316802487453, 0.98252815275252114, 1),
      moments = c(0.37721260221260222, 0.09651814153948593),
      region_u = c(0.96784492914275633, 0.56878356440208344, 0.56074999999999997),
      region_c = c(0.96052104217455214, 0.75837808586944455, 0.75092065617676595),
      point_c = c(0.98190897267506394)
    ),
    remove_spike_only = list(
      mcdf = c(0, 0.5, 0.50003950475366965, 0.51355616211359245, 0.59838699100999082, 0.8093592167691146, 0.96510213931995625, 0.99999906281255857, 1, 1),
      mpdf = c(0.059233413422028966, 0.39829960849215007, 0.67082039324993692, 0.66291260736238844, 0.33541019662496846, 0.0018740622655077416),
      mquant = c(0, 0, 0, 0, 0, 0.34379607442047616, 0.75863747936542969, 0.96715875630875803, 1),
      moments = c(0.21428571428571427, 0.07312925170068027),
      region_u = c(0.95960104317179584, 0.33157531356716147, 0.32250000000000001),
      region_c = c(0.92550764618330927, 0.66315062713432293, 0.64564564564564564),
      point_c = c(0.97711575375594417)
    ),
    remove_single_gated = list(
      mcdf = c(0, 0.59999999999999998, 0.60000239680119993, 0.60560749999999997, 0.67232000000000003, 0.875, 0.98912, 0.99999999840120002, 1, 1),
      mpdf = c(0.0047904048000000053, 0.21660000000000001, 0.61440000000000006, 0.6000000000000002, 0.15359999999999999, 4.7952000000000079e-06),
      mquant = c(0, 0, 0, 0, 0, 0.24302208375607623, 0.65155528673357554, 0.91254574310653247, 1),
      moments = c(0.16, 0.054400000000000004),
      region_u = c(0.99001185380769563, 0.26068000000000008, 0.25874999999999998),
      region_c = c(0.96200705846248225, 0.65170000000000017, 0.6428571428571429),
      point_c = c(1.0128312713625442)
    ),
    redistribute_diluted = list(
      mcdf = c(0, 0.12646285864794862, 0.12733639578930067, 0.1701397157155512, 0.3011702869183589, 0.56323142932397419, 0.82529257172958959, 0.9991264628586477, 0.99999999999999978, 0.99999999999999978),
      mpdf = c(0.87353714135205118, 0.87353714135205118, 0.87353714135205118, 0.87353714135205118, 0.87353714135205118, 0.87353714135205118),
      mquant = c(0, 0, 0.084183187950350236, 0.37037594171586585, 0.42761449246896899, 0.65656869548138141, 0.94276144924689709, 0.99885522898493817, 1),
      moments = c(0.43676857067602559, 0.10041226278697202),
      region_u = c(0.99068363376861845, 0.61147599894643589, 0.60924999999999996),
      region_c = c(0.98068410462776667, 0.69999999999999996, 0.69588806396344949),
      point_c = c(0.96639572429104481)
    )
  )
  q <- c(-0.1, 0, 1e-3, 0.05, 0.2, 0.5, 0.8, 0.999, 1, 1.2)
  p <- c(0, 0.01, 0.2, 0.45, 0.5, 0.7, 0.95, 0.999, 1)
  same <- function(x, y) max(abs(x - y) / pmax(abs(y), 1e-300)) <= 1e-12
  for(name in names(budgets)){
    case <- budgets[[name]]
    reference <- expected[[name]]
    formula <- if(is.null(case$formula)) ~ x + z + f else case$formula
    core <- .R2_total_info(case$budget, formula)$prior_list$mu_R2
    expect_length(.bt_R2_core_total_components(core)$states, 0L)
    expect_true(same(mcdf(core, q), reference$mcdf), info = name)
    expect_true(same(mpdf(core, q[3:8]), reference$mpdf), info = name)
    expect_true(same(mquant(core, p), reference$mquant), info = name)
    expect_true(same(c(mean(core), var(core)), reference$moments), info = name)
    fit <- .R2_total_fit(case$budget, formula)
    hypothesis <- function(statement, conditional){
      table <- hypothesis_BF(fit, statement, conditional = conditional, include_probabilities = TRUE)
      c(table$BF, table$prior_prob_alt, table$posterior_prob_alt)
    }
    expect_true(same(hypothesis("R2{total} > 0.3", FALSE), reference$region_u), info = name)
    expect_true(same(hypothesis("R2{total} > 0.3", TRUE), reference$region_c), info = name)
    expect_true(same(hypothesis_BF(fit, "R2{total} = 0.3", conditional = TRUE)$BF, reference$point_c), info = name)
  }
})
