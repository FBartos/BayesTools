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
})

test_that("a null value far from the draws is reported", {

  set.seed(6)
  draws <- stats::rnorm(2000, 5)
  expect_warning(bt_density_ratio(draws, 0, prior("normal", list(0, 5))), "Few posterior draws", class = "bt_ordinate_warning")
  expect_silent(bt_density_ratio(draws, 4, prior("normal", list(0, 5))))
})
