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

test_that("an atom away from the null is not smoothed", {

  set.seed(4)
  slab  <- stats::rnorm(4e4, 1, 0.5)
  draws <- c(slab, numeric(1e4))
  prior <- function(x) 0.5 * stats::dnorm(x)
  ratio <- bt_density_ratio(draws, 0.5, prior, atom = 0)
  expect_equal(ratio, 0.8 * bt_density_ratio(slab, 0.5, prior))
  expect_lt(abs(ratio / (0.8 * stats::dnorm(0.5, 1, 0.5) / prior(0.5)) - 1), 0.05)
  expect_error(bt_density_ratio(draws, 0, prior, atom = 0), class = "bt_ordinate_error")
})
