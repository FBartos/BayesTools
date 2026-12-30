# A Gaussian regression with a flat intercept, the prior 1/sigma and a normal
# slope, whose posterior needs one integral over log(sigma)
jeffreys_case <- function(n = 8, seed = 4) {
  set.seed(seed)
  data <- data.frame(x = stats::rnorm(n))
  y <- 30 + data$x + stats::rnorm(n, sd = 2)
  list(design = bt_design(~ x, data), y = y, n = n)
}

jeffreys_fit <- function(case, gated = FALSE, sample = 10000, laws = list(), ...) {
  slope <- prior("normal", list(0, 1.5))
  all <- list(intercept = prior_jeffreys("location"), x = slope, sigma = prior_jeffreys("scale"))
  all[names(laws)] <- laws
  laws <- all
  nulls <- if (gated) list(x = prior("point", list(0))) else list()
  likelihood <- bt_gaussian(case$design, case$y)
  model <- bt_regression(case$design, character(), list(), laws, nulls, gaussian = list(likelihood = likelihood))
  joint <- bt_gaussian_sampler(model, sd = "sigma")
  list(fit = bt_fit(model, chains = 2, sample = sample, burnin = 200, adapt = 200, seed = 3, silent = TRUE,
                    samplers = list(gates = TRUE, gaussian = joint), ...), likelihood = likelihood, joint = joint)
}

# The marginal density of the data and moments of the posterior, by quadrature
jeffreys_exact <- function(case, slope = TRUE, at = NULL) {
  X <- case$design$matrix
  t <- seq(-4, 6, length.out = 4001)
  value <- vapply(t, function(t) {
    V <- exp(2 * t) * diag(case$n) + if (slope) 1.5^2 * tcrossprod(X[, 2]) else 0
    R <- chol(V)
    one <- backsolve(R, rep(1, case$n), transpose = TRUE)
    z <- backsolve(R, case$y, transpose = TRUE)
    w <- sum(one^2)
    m <- sum(one * z) / w
    # The prior 1/sigma is flat in log(sigma).
    c(-sum(log(diag(R))) - (case$n - 1) / 2 * log(2 * pi) - .5 * log(w) - .5 * sum((z - one * m)^2), m, 1 / w)
  }, numeric(3))
  top <- max(value[1, ])
  p <- exp(value[1, ] - top)
  average <- function(x) sum(p * x) / sum(p)
  list(logml = top + log(sum(p) * diff(t[1:2])), log_sigma = c(average(t), sqrt(average(t^2) - average(t)^2)),
       intercept = c(average(value[2, ]), sqrt(average(value[2, ]^2 + value[3, ]) - average(value[2, ])^2)),
       density = vapply(at, function(a) average(stats::dnorm(a, value[2, ], sqrt(value[3, ]))), 0))
}

expect_draws <- function(x, chain, expected) {
  expect_lt(abs(mean(x) - expected[1]) / bt_mean_mcse(x, chain), 4.5)
  expect_lt(abs(stats::sd(x) / expected[2] - 1), .05)
}

test_that("Jeffreys priors are laws without probabilities, draws or limits", {
  flat <- prior_jeffreys("location")
  scale <- prior_jeffreys("scale")
  shape <- prior_jeffreys("gamma_shape")
  expect_equal(bt_log_density(flat, c(-1e8, 0, 3)), c(0, 0, 0))
  expect_equal(bt_log_density(scale, c(-1, .1, 4)), c(-Inf, -log(.1), -log(4)))
  a <- c(1e-9, 1e-3, .4, 3, 49, 51, 1e3, 1e9)
  high <- a > 100
  expected <- log(trigamma(a) - 1 / a)
  large <- a[high]
  expected[high] <- -log(2 * large^2) + log1p((1 / 3 - 1 / (15 * large^2)) / large)
  expect_equal(bt_log_density(shape, a), .5 * expected, tolerance = 1e-9)
  expect_identical(vapply(list(flat, scale, shape), bt_tail_index, 0), numeric(3))
  expect_identical(vapply(list(flat, scale, shape), function(law) bt_law_info(law)$label, ""),
                   c("Flat", "Jeffreys(scale)", "Jeffreys(gamma shape)"))
  improper <- "BayesTools_prior_improper"
  for (law in list(flat, scale, shape)) {
    expect_error(bt_rng(law, 2), "no probabilities", class = improper)
    expect_error(bt_quantile(law, .5), class = improper)
    expect_error(bt_cdf(law, 1), class = improper)
    expect_error(bt_law_probability(law, 1), class = improper)
    expect_error(bt_cdf(law, Inf), class = improper)
    expect_error(bt_law_probability(law, 0), class = improper)
    expect_error(bt_mixture(list(law, prior("normal", list(0, 1)))), "mixture", class = improper)
    expect_error(bt_gate(law), "excluded", class = improper)
  }
  expect_error(bt_cdf(1, 0), class = "BayesTools_invalid_law")
  expect_error(bt_law_probability(1, 0), class = "BayesTools_invalid_law")
  expect_error(prior("reciprocal", list(), list(1, 3)), "truncated", class = improper)
  expect_error(prior_regularized("ridge", scale), "shrinkage scale", class = improper)
  expect_error(prior_g(scale), "prior of g", class = improper)
  expect_error(random_block(sd = scale), "random-effect SD", class = improper)
  expect_error(random_block(terms = list(intercept = scale)), "random-effect SD", class = improper)
  expect_error(prior_random(sd = list(intercept = scale)), "random-effect SD", class = improper)
  expect_error(prior_jeffreys(), "Name the kind", class = "BayesTools_invalid_law")
  expect_error(prior_jeffreys("shape"), class = "BayesTools_invalid_law")
})

test_that("flat intercepts and the prior 1/sigma reproduce the exact posterior", {
  skip_if_not_installed("rjags")
  case <- jeffreys_case()
  exact <- jeffreys_exact(case, at = c(29, 31))
  own <- jeffreys_fit(case)
  fit <- own$fit
  expect_true(all(c("coefficient1", "sigma") %in% own$joint$nodes))
  chain <- bt_sample_info(fit$population)$chain
  draws <- as.matrix(fit$population)
  expect_draws(log(draws[, "sigma"]), chain, exact$log_sigma)
  expect_draws(draws[, case$design$ids[1L]], chain, exact$intercept)
  density <- bt_gaussian_ordinate(fit, own$likelihood, stats::setNames(1, case$design$ids[1L]), c(29, 31), sd = draws[, "sigma"])
  expect_lt(max(abs(density$values / exact$density - 1) / density$relative_mcse), 4.5)
  bridge <- bt_bridge(fit, seed = 1)
  expect_lt(abs(bridge$logml - exact$logml), .03)
  expect_identical(bridge$improper_priors, stats::setNames(c("flat", "reciprocal"), c(case$design$ids[1L], "sigma")))

  # The probability of a term that both models share the improper priors with
  gated <- jeffreys_fit(case, gated = TRUE)
  odds <- exact$logml - jeffreys_exact(case, FALSE)$logml
  expect_lt(abs(bt_gaussian_inclusion(gated$fit, gated$likelihood, sd = as.matrix(gated$fit$population)[, "sigma"])$log_odds - odds), .02)
  events <- as.numeric(gated$fit$events[, "x"])
  expect_lt(abs(mean(events) - stats::plogis(odds)) / bt_mean_mcse(events, chain), 4.5)

  # The samplers of JAGS use the same distributions.
  plain <- bt_fit(fit$model, chains = 2, sample = 10000, burnin = 1000, adapt = 500, seed = 5, silent = TRUE)
  draws <- as.matrix(plain$population)
  expect_draws(log(draws[, "sigma"]), chain, exact$log_sigma)
  expect_draws(draws[, case$design$ids[1L]], chain, exact$intercept)
})

test_that("marginal likelihoods need the same improper priors", {
  skip_if_not_installed("rjags")
  case <- jeffreys_case()
  bridge <- function(...) bridge_sampler(jeffreys_fit(case, sample = 500, laws = list(...))$fit, seed = 1)
  full <- bridge()
  proper <- bridge(sigma = prior("lognormal", list(0, 1)))
  expect_s3_class(bf(full, bridge(x = prior("normal", list(0, .5)))), "bt_bf")
  expect_error(bf(full, proper), "'sigma'", class = "BayesTools_improper_prior_mismatch")
  expect_error(post_prob(full, proper), class = "BayesTools_improper_prior_mismatch")
  expect_error(bf(full, -20), class = "BayesTools_improper_prior_mismatch")

  # Packages can add the units of the priors.
  units <- function(x) {
    attr(full$improper_priors, "units") <- list(x = matrix(x), intercept = "flat")
    full
  }
  x <- c(-0.1, 0, 0.1)
  expect_s3_class(bf(units(x), units(x + 1e-17)), "bt_bf")
  expect_error(bf(units(x), units(2 * x)), class = "BayesTools_improper_prior_mismatch")
  expect_error(bf(units(x), full), class = "BayesTools_improper_prior_mismatch")
})

test_that("models without a posterior or a prior for their inclusion are refused", {
  case <- jeffreys_case()
  expect_error(jeffreys_fit(case, gated = TRUE, laws = list(x = prior_jeffreys("location"))), "excluded", class = "BayesTools_prior_improper")
  case$design <- bt_design(~ x, data.frame(x = rep(1, 8)), scale = FALSE, center = FALSE)
  expect_error(jeffreys_fit(case, laws = list(x = prior_jeffreys("location"))), "do not determine", class = "BayesTools_improper_posterior")
  skip_if_not_installed("rjags")
  idle <- bt_model("model { y ~ dnorm(0, 1) }", list(y = 0), list(mu = prior_jeffreys("location")))
  expect_error(bt_fit(idle, chains = 1, sample = 10, burnin = 0, adapt = 0, silent = TRUE), "no data")
})

test_that("the prior of a gamma shape and a flat factor reproduce their exact posteriors", {
  skip_if_not_installed("rjags")
  set.seed(8)
  y <- stats::rgamma(6, 3, 1)
  model <- bt_model("model { for (i in 1:n) { y[i] ~ dgamma(shape, shape / 3) } }", list(y = y, n = 6), list(shape = prior_jeffreys("gamma_shape")))
  fit <- bt_fit(model, chains = 2, sample = 10000, burnin = 500, adapt = 500, seed = 1, silent = TRUE)
  t <- seq(-6, 6, length.out = 4001)
  p <- vapply(exp(t), function(a) sum(stats::dgamma(y, a, a / 3, log = TRUE)), 0) + t + .5 * log(trigamma(exp(t)) - 1 / exp(t))
  p <- exp(p - max(p)) / sum(exp(p - max(p)))
  mean <- sum(p * t)
  expect_draws(log(as.matrix(fit$population)[, "shape"]), bt_sample_info(fit$population)$chain, c(mean, sqrt(sum(p * t^2) - mean^2)))

  # Flat coefficients and 1/sigma have the least squares posterior in any coding.
  data <- data.frame(f = factor(rep(c("a", "b", "c"), 5)))
  y <- c(1, 4, 5)[data$f] + stats::rnorm(15)
  for (contrast in c("treatment", "meandif", "orthonormal")) {
    design <- bt_design(~ f, data, contrast = contrast)
    laws <- list(intercept = prior_jeffreys("location"), f = prior_factor("flat", list(), contrast = contrast), sigma = prior_jeffreys("scale"))
    model <- bt_regression(design, character(), list(), laws, gaussian = list(likelihood = bt_gaussian(design, y)))
    fit <- bt_fit(model, chains = 2, sample = 5000, burnin = 200, adapt = 100, seed = 2, silent = TRUE,
                  samplers = list(gaussian = bt_gaussian_sampler(model, sd = "sigma")))
    draws <- as.matrix(fit$population)
    ols <- stats::lm(y ~ 0 + f, data)
    sigma2 <- draws[, "sigma"]^2
    expect_draws(1 / sigma2, bt_sample_info(fit$population)$chain, c(1, sqrt(2 / 12)) / summary(ols)$sigma^2)
    level <- draws[, design$ids] %*% design$matrix[2, ]
    expect_draws(drop(level), bt_sample_info(fit$population)$chain, c(stats::coef(ols)[[2]], summary(ols)$sigma / sqrt(5) * sqrt(12 / 10)))
  }
})

test_that("a flat prior of a factor does not depend on the order of its levels", {
  data <- data.frame(f = gl(3, 4), h = gl(2, 1, 12))
  flat <- prior_jeffreys("location")
  for (contrast in c("treatment", "meandif", "orthonormal")) {
    design <- bt_design(~ f * h, data, contrast = contrast)
    laws <- bt_expand_priors(design, list(f = flat, h = flat, "f:h" = flat))
    expect_length(laws, 5L)
    expect_identical(unique(vapply(laws, `[[`, "", "distribution")), "flat")
  }
})

test_that("a distribution with another factor replaces an improper prior in the program", {
  y <- c(1.2, .4, 2.1, 1.7, .9)
  design <- bt_design(~ 1, data.frame(row.names = seq_along(y)))
  declare <- function(improper, nulls = list()) {
    bt_regression(design, "for(i in 1:N){ y[i] ~ dnorm(eta[i], pow(sigma, -2)) }", list(y = y),
                  list(intercept = prior("normal", list(0, 1)), sigma = prior_jeffreys("scale")), nulls = nulls, improper = improper)
  }
  model <- declare(c(sigma = "dbtreciprocal(2)"))
  expect_match(model$program, "sigma ~ dbtreciprocal(2)", fixed = TRUE)
  fit <- bt_fit(model, chains = 1, sample = 200, burnin = 100, adapt = 100, seed = 1, silent = TRUE)
  expect_error(bt_bridge(fit), class = "bt_bridge_error")
  expect_error(declare(c(intercept = "dbtflat(1)")), "improper")
  expect_error(declare("dbtreciprocal(2)"), "improper")
})
