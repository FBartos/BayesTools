smoothed <- function(...) exp(.log_smoothed_density(...))

test_that("smoothed densities agree with convolutions", {

  normal <- prior("normal", list(0.3, 0.7))
  for (ratio in 10^(-3:3)) {
    at <- 0.3 + c(-1, 0.4, 2.5) * 0.7 * max(ratio, 1)
    expect_equal(smoothed(normal, at, 0.7 * ratio), stats::dnorm(at, 0.3, 0.7 * sqrt(1 + ratio^2)), tolerance = 1e-4)
  }

  # a truncated prior, and a cusp
  half <- prior("normal", list(0, 1), list(0, Inf))
  expect_equal(smoothed(half, c(0, 0.2), 0.3),
               2 * stats::dnorm(c(0, 0.2), 0, sqrt(1.09)) * stats::pnorm(c(0, 0.2) / (0.3 * sqrt(1.09))))
  expect_equal(smoothed(prior("laplace", list(0, 1)), 0, 0.4), exp(0.08) * stats::pnorm(-0.4), tolerance = 1e-7)
})

test_that("a smoothed density covers a window that disagrees with the prior", {
  # A bound far above the center: exact for a truncated Normal prior
  half <- prior("normal", list(0, 1), list(0, Inf))
  for (z in c(3, 7.8, 7.95, 15, 40)) {
    at <- -.1 * z
    s <- .1 / sqrt(1.01)
    exact <- log(2) + stats::dnorm(at, 0, sqrt(1.01), log = TRUE) + stats::pnorm(at / 1.01 / s, log.p = TRUE)
    expect_lt(abs(.log_smoothed_density(half, at, .1) - exact), 1e-6)
  }
  # The mass is between the prior and the window.
  narrow <- prior("t", list(0, .1, 4))
  exact <- stats::integrate(function(x) exp(bt_log_density(narrow, x)) * stats::dnorm(x, .938, .1), -1, 2, rel.tol = 1e-10)$value
  expect_lt(abs(smoothed(narrow, .938, .1) / exact - 1), 1e-6)
})

test_that("the components of a mixture are smoothed separately", {
  parts <- list(prior("normal", list(.5, 1), prior_weights = .9), prior("normal", list(0, .01), prior_weights = .1))
  at <- c(-.4, .15, 2)
  exact <- .9 * stats::dnorm(at, .5, sqrt(1.0625)) + .1 * stats::dnorm(at, 0, sqrt(.0626))
  expect_equal(smoothed(bt_mixture(parts), at, .25), exact, tolerance = 1e-10)
  expect_error(smoothed(bt_mixture(list(parts[[1]], prior("point", list(0)))), 0, .25), "point mass", class = "bt_ordinate_error")
  expect_error(smoothed(prior("point", list(0)), 0, .25), "point mass", class = "bt_ordinate_error")
  # The cusp of a Laplace prior is known, and half of the nodes give another result.
  laplace <- prior("laplace", list(0, 1))
  expect_equal(smoothed(laplace, 0, .4), exp(.08) * stats::pnorm(-.4), tolerance = 1e-7)
  cut <- prior("laplace", list(0, 1), list(-.01, Inf))
  part <- function(from, to) stats::integrate(function(x) exp(bt_log_density(cut, x)) * stats::dnorm(x, 0, .2), from, to, rel.tol = 1e-12)$value
  expect_lt(abs(smoothed(cut, 0, .2) / (part(-.01, 0) + part(0, 1) + part(1, 3)) - 1), 1e-8)
  inverse <- prior("invmoment", list(.1, 2))
  expect_gt(abs(smoothed(inverse, 0, .1, 20) / smoothed(inverse, 0, .1, 10) - 1), .01)
})

test_that("declared priors with a pole at a bound are integrated", {
  # In v = x^a the prior x^(a - 1) has no pole.
  average <- function(f, a, to) stats::integrate(function(v) f(v^(1 / a)) / a, 0, to^a, rel.tol = 1e-10, subdivisions = 2000L)$value
  for (a in c(.1, .2, .3, .5, .9)) for (at in c(.05, .1, .5)) for (sd in c(.05, .1)) {
    exact <- average(function(x) exp(-x) * stats::dnorm(x, at, sd), a, 8) / gamma(a)
    expect_lt(abs(smoothed(prior("gamma", list(a, 1)), at, sd) / exact - 1), if (a < .5) 2e-4 else 1e-5)
    exact <- average(function(x) (1 - x)^(a - 1) * (stats::dnorm(x, at, sd) + stats::dnorm(x, 1 - at, sd)), a, .5) / beta(a, a)
    expect_lt(abs(smoothed(prior("beta", list(a, a)), at, sd) / exact - 1), if (a < .5) 2e-4 else 1e-5)
    # The two poles have equal accuracy.
    expect_equal(smoothed(prior("beta", list(a, 2)), at, sd), smoothed(prior("beta", list(2, a)), 1 - at, sd),
                 tolerance = 1e-5)
  }
  for (a in c(.05, .1)) for (lower in c(.5, .75)) {
    exact <- average(function(x) (1 - x) * stats::dnorm(x, .05, .05), a, 1 - lower) / (beta(a, 2) * stats::pbeta(1 - lower, a, 2))
    expect_lt(abs(smoothed(prior("beta", list(2, a), list(lower, 1)), .95, .05) / exact - 1), 2e-4)
  }
})
