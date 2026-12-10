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
.R2_total_info <- function(budget, formula = ~ x + z + f){
  JAGS_formula(formula, "mu", .R2_total_data(), list(intercept = prior("normal", list(0, 1)), R2 = budget))
}
# A fit whose draws are prior draws of the budget (no JAGS).
.R2_total_fit <- function(budget, formula = ~ x + z + f, n = 4000L, seed = 1L){
  info <- .R2_total_info(budget, formula)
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
  # and the prior of the mixed posterior
  mixed <- as_mixed_posteriors(fit, parameters = "mu_R2")
  expect_s3_class(plot_posterior(mixed, parameter = "mu_R2", prior = TRUE, plot_type = "ggplot"), "ggplot")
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
