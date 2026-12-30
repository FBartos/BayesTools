test_that("a density ratio has the exact height of the prior", {

  # A Normal posterior and a Normal prior
  set.seed(1)
  draws <- stats::rnorm(1e5, 0.2, 0.3)
  wide  <- prior("normal", list(0, 1))
  exact <- stats::dnorm(0, 0.2, 0.3) / stats::dnorm(0)
  expect_equal(bt_density_ratio(draws, 0, wide), exact, tolerance = 0.03)
  expect_equal(bt_density_ratio(draws, 0, wide, "normal"), exact, tolerance = 0.03)

  # The ratio times the height is the kernel density, whatever the prior is.
  kernel <- bt_reflect_kde(draws, 0)
  expect_equal(exp(bt_draws_log_density(draws, 0)), kernel)
  for (law in list(wide, prior("laplace", list(0, .1)), bt_mixture(list(wide, prior("normal", list(0, .01)))))) {
    height <- function(x) exp(bt_log_density(law, x))
    expect_equal(bt_density_ratio(draws, 0, law), kernel / height(0))
    expect_equal(bt_density_ratio(draws, 0, height), kernel / height(0))
  }

  # A cusp of the posterior is smoothed, and that of the prior is not.
  draws <- stats::rexp(1e5) * sample(c(-1, 1), 1e5, TRUE)
  bw    <- stats::bw.nrd0(draws)
  expect_equal(bt_density_ratio(draws, 0, prior("laplace", list(0, 1))), 2 * exp(bw^2 / 2) * stats::pnorm(-bw), tolerance = 0.03)
})

test_that("draws at a bound of the prior keep their mass", {

  set.seed(5)
  draws <- abs(stats::rnorm(1e5, 0, 0.4))
  half  <- prior("normal", list(0, 1), list(0, Inf))
  expect_equal(bt_density_ratio(draws, 0, half), 2.5, tolerance = 0.03)
  expect_equal(bt_density_ratio(draws, 0, function(x) 2 * stats::dnorm(x) * (x >= 0)), bt_density_ratio(draws, 0, half))
  expect_equal(bt_density_ratio(draws, 0.05, half), exp(-0.05^2 / 2 * (1 / 0.16 - 1)) * 2.5, tolerance = 0.03)
  # Two bounds
  draws <- stats::runif(1e5)
  for (at in c(0, 0.02, 0.5, 1)) expect_equal(bt_density_ratio(draws, at, prior("uniform", list(0, 1))), 1, tolerance = 0.03)
  # Every part of a prior has bounds, and its draws are not those of another.
  parts <- bt_mixture(list(prior("uniform", list(-2, -1)), prior("uniform", list(1, 2))))
  draws <- c(-1, 1) * (1 + stats::runif(1e5))
  for (at in c(-2, -1.9, -1, 1, 1.5, 2)) expect_equal(bt_density_ratio(draws, at, parts), 1, tolerance = 0.03)
  expect_error(bt_density_ratio(draws, 1, parts, "normal"), "bound", class = "bt_ordinate_error")
  # A zero or an unknown height at one point is no bound.
  hole <- function(x) ifelse(x == 0, 0, ifelse(x == .05, NA, stats::dnorm(x)))
  near <- stats::rnorm(1e4)
  expect_equal(bt_density_ratio(near, .1, hole), bt_density_ratio(near, .1, stats::dnorm))

  expect_error(bt_density_ratio(draws, 0, half, "normal"), "bound", class = "bt_ordinate_error")
  expect_error(bt_density_ratio(draws, -0.1, half), "positive finite density", class = "bt_ordinate_error")
  expect_error(bt_draws_log_density(draws, 2, bounds = c(0, 1)), "outside", class = "bt_ordinate_error")
})

test_that("a prior without a positive finite density at the null is refused", {

  set.seed(2)
  draws <- stats::rbeta(1000, 2, 5)
  expect_error(bt_density_ratio(draws, 0, prior("beta", list(.5, .5))), "positive finite density", class = "bt_ordinate_error")
  expect_error(bt_density_ratio(draws, 0, prior("beta", list(2, 2))), "positive finite density", class = "bt_ordinate_error")
  expect_error(bt_density_ratio(draws, .1, function(x) NA), "positive finite density", class = "bt_ordinate_error")
  expect_error(bt_density_ratio(draws, .1, prior("point", list(.1))), "point mass", class = "bt_ordinate_error")
  expect_error(bt_density_ratio(draws, .1, 1), "function", class = "bt_ordinate_error")
  expect_error(bt_density_ratio(rep(1, 10), 0, prior("normal", list(0, 1))), "vary", class = "bt_ordinate_error")
})

test_that("draws of an atom are not smoothed", {

  set.seed(4)
  slab   <- stats::rnorm(4e4, 1, 0.5)
  draws  <- c(slab, numeric(1e4))
  height <- function(x) 0.5 * stats::dnorm(x)
  ratio  <- bt_density_ratio(draws, 0.5, height, continuous = draws != 0)
  expect_equal(ratio, 0.8 * bt_density_ratio(slab, 0.5, height))
  expect_lt(abs(ratio / (0.8 * stats::dnorm(0.5, 1, 0.5) / height(0.5)) - 1), 0.05)
  expect_error(bt_density_ratio(draws, 0.5, height, continuous = TRUE), class = "bt_ordinate_error")
})

test_that("a null value far from the draws is reported", {

  set.seed(6)
  draws <- stats::rnorm(2000, 5)
  wide  <- prior("normal", list(0, 5))
  expect_warning(bt_density_ratio(draws, 0, wide), "Few posterior draws", class = "bt_ordinate_warning")
  expect_silent(bt_density_ratio(draws, 4, wide))
  expect_warning(bt_density_ratio(draws, max(draws) + 5 * stats::bw.nrd0(draws), wide), "Few posterior draws", class = "bt_ordinate_warning")
  # The logarithm is finite where the density is not representable.
  expect_true(is.finite(bt_draws_log_density(draws, -500)))
})
