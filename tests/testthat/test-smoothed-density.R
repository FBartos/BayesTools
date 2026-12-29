test_that("smoothed densities agree with convolutions", {

  normal <- prior("normal", list(0.3, 0.7))
  for (ratio in 10^(-3:3)) {
    at <- 0.3 + c(-1, 0.4, 2.5) * 0.7 * max(ratio, 1)
    expect_equal(bt_smoothed_density(normal, at, 0.7 * ratio), stats::dnorm(at, 0.3, 0.7 * sqrt(1 + ratio^2)), tolerance = 1e-4)
  }

  # a truncated prior, and a cusp at a declared break
  half <- prior("normal", list(0, 1), list(0, Inf))
  expect_equal(bt_smoothed_density(half, c(0, 0.2), 0.3),
               2 * stats::dnorm(c(0, 0.2), 0, sqrt(1.09)) * stats::pnorm(c(0, 0.2) / (0.3 * sqrt(1.09))))
  laplace <- function(x) exp(-abs(x)) / 2
  expect_equal(bt_smoothed_density(laplace, 0, 0.4, breaks = 0), exp(0.08) * stats::pnorm(-0.4))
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
  expect_lt(abs(bt_smoothed_density(narrow, .938, .1) / exact - 1), 1e-6)
})

test_that("the components of a mixture are smoothed separately", {
  parts <- list(prior("normal", list(.5, 1), prior_weights = .9), prior("normal", list(0, .01), prior_weights = .1))
  at <- c(-.4, .15, 2)
  exact <- .9 * stats::dnorm(at, .5, sqrt(1.0625)) + .1 * stats::dnorm(at, 0, sqrt(.0626))
  expect_equal(bt_smoothed_density(bt_mixture(parts), at, .25), exact, tolerance = 1e-10)
  expect_error(bt_smoothed_density(bt_mixture(list(parts[[1]], prior("point", list(0)))), 0, .25), "point mass", class = "bt_ordinate_error")
  expect_error(bt_smoothed_density(prior("point", list(0)), 0, .25), "point mass", class = "bt_ordinate_error")
  # The cusp of a Laplace prior is known, and half of the nodes give another result.
  laplace <- prior("laplace", list(0, 1))
  expect_equal(bt_smoothed_density(laplace, 0, .4), exp(.08) * stats::pnorm(-.4), tolerance = 1e-7)
  cut <- prior("laplace", list(0, 1), list(-.01, Inf))
  part <- function(from, to) stats::integrate(function(x) exp(bt_log_density(cut, x)) * stats::dnorm(x, 0, .2), from, to, rel.tol = 1e-12)$value
  expect_lt(abs(bt_smoothed_density(cut, 0, .2) / (part(-.01, 0) + part(0, 1) + part(1, 3)) - 1), 1e-8)
  # A break outside of the support changes nothing.
  above <- prior("normal", list(0, 1), list(1, Inf))
  expect_identical(.log_smoothed_density(above, -5, .1, breaks = c(-10, 0)), .log_smoothed_density(above, -5, .1))
  inverse <- prior("invmoment", list(.1, 2))
  expect_gt(abs(bt_smoothed_density(inverse, 0, .1, 20) / bt_smoothed_density(inverse, 0, .1, 10) - 1), .01)
})

test_that("a density ratio is not biased by a cusp of the prior", {

  set.seed(1)
  draws <- stats::rexp(1e5) * sample(c(-1, 1), 1e5, TRUE)
  laplace <- function(x) exp(-abs(x)) / 2
  expect_equal(bt_density_ratio(draws, 0, laplace, breaks = 0), 1, tolerance = 0.03)

  # a Normal posterior and a Normal prior
  draws <- stats::rnorm(1e5, 0.2, 0.3)
  wide <- prior("normal", list(0, 1))
  exact <- stats::dnorm(0, 0.2, 0.3) / stats::dnorm(0)
  expect_equal(bt_density_ratio(draws, 0, wide), exact, tolerance = 0.03)
  expect_equal(bt_density_ratio(draws, 0, wide, "normal"), exact, tolerance = 0.03)
  expect_error(bt_density_ratio(rep(1, 10), 0, wide), class = "bt_ordinate_error")
  # Also where the squares of the heights are not representable
  for (far in c(5, 30)) {
    expect_warning(bt_density_ratio(draws, max(draws) + far * stats::bw.nrd0(draws), wide), "Few posterior draws", class = "bt_ordinate_warning")
  }
  expect_error(bt_density_ratio(draws, -5, prior("normal", list(0, 1), list(0, Inf)), "normal"), class = "bt_ordinate_error")
})

test_that("draws of an atom are not smoothed", {

  set.seed(4)
  slab  <- stats::rnorm(4e4, 1, 0.5)
  draws <- c(slab, numeric(1e4))
  prior <- function(x) 0.5 * stats::dnorm(x)
  ratio <- bt_density_ratio(draws, 0.5, prior, continuous = draws != 0)
  expect_equal(ratio, 0.8 * bt_density_ratio(slab, 0.5, prior))
  expect_lt(abs(ratio / (0.8 * stats::dnorm(0.5, 1, 0.5) / prior(0.5)) - 1), 0.05)
  expect_error(bt_density_ratio(draws, 0.5, prior, continuous = TRUE), class = "bt_ordinate_error")
})

test_that("densities with a pole at a break are integrated", {

  # u^(a - 1) on (0, 1) averaged over a Normal window
  for (a in c(0.15, 0.3, 0.6)) {
    pole  <- function(x) ifelse(x > 0 & x < 1, a * abs(x)^(a - 1), 0)
    for (at in c(0, 0.05)) {
      exact <- stats::integrate(function(v) stats::dnorm(at, v^(1 / a), 0.1), 0, 1, rel.tol = 1e-10)$value
      expect_equal(bt_smoothed_density(pole, at, 0.1, breaks = 0:1), exact, tolerance = 0.01)
      # The mirrored pole at one, where points round to the pole
      expect_equal(bt_smoothed_density(function(x) ifelse(x == 1, Inf, pole(1 - x)), 1 - at, 0.1, breaks = 0:1), exact, tolerance = 0.01)
    }
  }
  expect_error(bt_density_ratio(stats::qexp(stats::ppoints(50)), -0.1, stats::dexp, breaks = 0), "outside", class = "bt_ordinate_error")
})

test_that("a density ratio at a bound of the prior compares both sides of it", {

  # half-normal prior and posterior: the kernel loses the same half of both
  set.seed(5)
  draws <- abs(stats::rnorm(1e5, 0, 0.4))
  half  <- prior("normal", list(0, 1), list(0, Inf))
  expect_equal(bt_density_ratio(draws, 0, half), 2.5, tolerance = 0.03)
  expect_error(bt_density_ratio(draws, 0, half, "normal"), "bound", class = "bt_ordinate_error")
  expect_error(bt_density_ratio(draws, -0.1, half), "support", class = "bt_ordinate_error")
  # A function that is smooth in the window needs few evaluations.
  calls <- 0
  own <- function(at) { calls <<- calls + length(at); stats::dnorm(at) }
  expect_equal(bt_density_ratio(draws, .5, own), bt_density_ratio(draws, .5, prior("normal", list(0, 1))), tolerance = 1e-5)
  expect_lt(calls, 10)
  expect_equal(bt_density_ratio(draws, .05, function(x) 2 * stats::dnorm(x) * (x > 0), breaks = 0), bt_density_ratio(draws, .05, half), tolerance = 1e-3)
})

test_that("a null value far from the draws is reported", {

  set.seed(6)
  draws <- stats::rnorm(2000, 5)
  expect_warning(bt_density_ratio(draws, 0, prior("normal", list(0, 5))), "Few posterior draws", class = "bt_ordinate_warning")
  expect_silent(bt_density_ratio(draws, 4, prior("normal", list(0, 5))))
})

test_that("declared priors with a pole at a bound are integrated", {
  # In v = x^a the prior x^(a - 1) has no pole.
  average <- function(f, a, to) stats::integrate(function(v) f(v^(1 / a)) / a, 0, to^a, rel.tol = 1e-10, subdivisions = 2000L)$value
  for (a in c(.1, .2, .3, .5, .9)) for (at in c(.05, .1, .5)) for (sd in c(.05, .1)) {
    exact <- average(function(x) exp(-x) * stats::dnorm(x, at, sd), a, 8) / gamma(a)
    expect_lt(abs(bt_smoothed_density(prior("gamma", list(a, 1)), at, sd) / exact - 1), if (a < .5) 2e-4 else 1e-5)
    exact <- average(function(x) (1 - x)^(a - 1) * (stats::dnorm(x, at, sd) + stats::dnorm(x, 1 - at, sd)), a, .5) / beta(a, a)
    expect_lt(abs(bt_smoothed_density(prior("beta", list(a, a)), at, sd) / exact - 1), if (a < .5) 2e-4 else 1e-5)
    # The two poles have equal accuracy.
    expect_equal(bt_smoothed_density(prior("beta", list(a, 2)), at, sd), bt_smoothed_density(prior("beta", list(2, a)), 1 - at, sd),
                 tolerance = 1e-5)
  }
  for (a in c(.05, .1)) for (lower in c(.5, .75)) {
    exact <- average(function(x) (1 - x) * stats::dnorm(x, .05, .05), a, 1 - lower) / (beta(a, 2) * stats::pbeta(1 - lower, a, 2))
    expect_lt(abs(bt_smoothed_density(prior("beta", list(2, a), list(lower, 1)), .95, .05) / exact - 1), 2e-4)
  }
})
