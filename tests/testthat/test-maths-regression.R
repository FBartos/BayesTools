test_that("a scale kernel and its additional factor enter the bridge once", {
  skip_if_not_installed("rjags")
  # y | b, tau ~ N(b + log(tau), 1), b ~ N(0, 1), kernel exp(b)/tau.
  # Integration over log(tau) leaves exp(b) phi(b) = exp(1/2) phi(b - 1).
  design <- bt_design(~ 1, data.frame(y = .4))
  model <- bt_regression(design, "y ~ dnorm(eta[1] + log(tau), 1)", list(y = .4),
    list(intercept = prior("normal", list(0, 1)), tau = prior_jeffreys("scale")),
    improper = c(tau = "dbtreciprocal(exp(coefficient1))"))
  fit <- bt_fit(model, chains = 1L, sample = 3000L, burnin = 500L, adapt = 500L, seed = 41L)
  x <- as.matrix(fit$population)
  b <- x[, "mu_intercept"]
  expect_lt(abs(mean(b) - 1), 5 * bt_mean_mcse(b, rep(1L, length(b))))
  likelihood <- function(theta) {
    b <- theta[["mu_intercept"]]
    stats::dnorm(.4, b + log(theta[["tau"]]), 1, log = TRUE) + b
  }
  result <- bt_bridge(fit, likelihood, seed = 7L)
  expect_equal(result$improper_priors, c(tau = "reciprocal"))
  expect_lt(abs(result$logml - .5), max(.015, 5 * result$bridge$mcse_logml))

  # Independently express the full target on (b, log(tau)).
  joint <- function(v) {
    stats::dnorm(v[["b"]], 1, 1, log = TRUE) + .5 +
      stats::dnorm(v[["t"]], .4 - v[["b"]], 1, log = TRUE)
  }
  external <- bt_bridge_draws(bt_draws(cbind(b = b, t = log(x[, "tau"]))), joint, seed = 7L)
  expect_equal(external$logml, result$logml, tolerance = 1e-9)
})

test_that("one shared gate gives two states even when the contrast cancels", {
  skip_if_not_installed("rjags")
  on <- prior("point", list(.6), prior_weights = 3)
  off <- prior("point", list(0))
  model <- bt_model("model { y ~ dnorm(a + b, 1) }", list(y = .4),
                    list(a = on, b = on), groups = c("pair", "pair"),
                    nulls = list(a = off, b = off))
  fit <- bt_fit(model, chains = 1L, sample = 100L, burnin = 10L, adapt = 0L, seed = 8L)
  evidence <- .25 * stats::dnorm(.4) + .75 * stats::dnorm(.4, 1.2)
  expect_equal(bt_bridge(fit)$logml, log(evidence), tolerance = 1e-12)
  included <- as.matrix(fit$population)[, "a"] == .6
  expect_true(any(included) && any(!included))
  contrast <- bt_project(fit, rbind(c(a = 1, b = -1)), conditional = TRUE)
  expect_identical(contrast$event, unname(included))
  expect_true(all(contrast$atom) && all(contrast$values == 0))
})

test_that("a reduced regression scores the dense model in original predictor units", {
  skip_if_not_installed("rjags")
  x <- c(1, 3, 5)
  y <- c(.1, -.4, .7)
  w <- c(2, 1, .5)
  group <- c(1, 1, 2)
  design <- bt_design(~ x, data.frame(x = x))
  likelihood <- bt_gaussian(design, y, weights = w,
    random = list(g = list(Z = matrix(1, 3, 1), group = group)))
  slope <- prior("normal", list(0, 1))
  attr(slope, "multiply_by") <- "tau"
  model <- bt_regression(design, character(), list(),
    list(intercept = prior("point", list(.2)), x = slope,
         sigma = prior("point", list(.7)), tau = prior("point", list(.4))),
    gaussian = list(likelihood = likelihood, loadings = list(g = matrix("tau / sigma"))))
  fit <- bt_fit(model, chains = 1L, sample = 10L, burnin = 10L, adapt = 500L, seed = 3L)
  draws <- cbind(mu_intercept = .2, mu_x = c(-.3, .9), tau = .4)
  beta <- .4 * draws[, "mu_x"] / 2
  expected <- .2 + outer(beta, x - 3)
  expect_equal(unname(bt_formula_at(fit, coefficients = draws)), expected)
  original <- bt_basis_inputs(model, draws)
  expect_equal(original[, "mu_intercept"], .2 - 3 * beta)
  expect_equal(original[, "mu_x"], draws[, "mu_x"] / 2)
  V <- diag(.7^2 / w) + .4^2 * outer(group, group, "==")
  dense <- apply(expected, 1, function(eta) {
    r <- y - eta
    -.5 * (3 * log(2 * pi) + log(det(V)) + sum(r * solve(V, r)))
  })
  expect_equal(as.numeric(bt_jags_target(fit)(draws)), dense, tolerance = 1e-10)
})
