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

bt_draws_height <- function(x, at) exp(bt_draws_log_density(x, at))

test_that("draws at a bound of the prior keep their mass", {

  set.seed(5)
  draws <- abs(stats::rnorm(1e5, 0, 0.4))
  half  <- prior("normal", list(0, 1), list(0, Inf))
  expect_equal(bt_density_ratio(draws, 0, half), 2.5, tolerance = 0.03)
  expect_equal(bt_density_ratio(draws, 0, function(x) 2 * stats::dnorm(x) * (x >= 0)), bt_density_ratio(draws, 0, half), tolerance = 1e-3)
  expect_equal(bt_density_ratio(draws, 0.05, half), exp(-0.05^2 / 2 * (1 / 0.16 - 1)) * 2.5, tolerance = 0.03)
  # Two bounds
  draws <- stats::runif(1e5)
  for (at in c(0, 0.02, 0.5, 1)) expect_equal(bt_density_ratio(draws, at, prior("uniform", list(0, 1))), 1, tolerance = 0.03)
  # Every part of a prior has bounds, and its draws are not those of another.
  parts <- bt_mixture(list(prior("uniform", list(-2, -1)), prior("uniform", list(1, 2))))
  draws <- c(-1, 1) * (1 + stats::runif(1e5))
  for (at in c(-2, -1.9, -1, 1, 1.5, 2)) expect_equal(bt_density_ratio(draws, at, parts), 1, tolerance = 0.03)
  expect_error(bt_density_ratio(draws, 1, parts, "normal"), "bound", class = "bt_ordinate_error")
  # A narrow gap, and parts that are narrow relative to their distance
  gap <- bt_mixture(list(prior("uniform", list(-1, -.01), prior_weights = 3), prior("uniform", list(.01, 1))))
  expect_equal(bt_density_ratio(bt_quantile(gap, stats::ppoints(4000)), .01, gap), 1, tolerance = 0.02)
  far <- bt_mixture(list(prior("uniform", list(-10, -9)), prior("uniform", list(9, 10))))
  expect_equal(bt_density_ratio(bt_quantile(far, stats::ppoints(4000)), 9, far), 1, tolerance = 0.02)
  expect_warning(expect_error(bt_density_ratio(c(-9.5, -9.4, 9.5), 9.5, far), "No posterior draws", class = "bt_ordinate_error"), NA)
  # A density that is too small for a double is no bound.
  tiny <- prior("invmoment", list(mode = .1, df = 1, order = 3))
  near <- seq(.03, .12, length.out = 1000)
  expect_equal(bt_density_ratio(near, .075, tiny), bt_draws_height(near, .075) / exp(bt_log_density(tiny, .075)))
  # A pole near the null keeps all draws.
  pole <- prior("beta", list(.1, 1))
  near <- bt_quantile(pole, stats::ppoints(4000))
  expect_equal(bt_density_ratio(near, .01, function(x) bt_law_probability(pole, x)$density), bt_density_ratio(near, .01, pole), tolerance = 1e-3)
  # The search finds a narrow gap next to the null.
  expect_equal(.density_interval(function(x) bt_law_probability(gap, x)$density, .011, .3), c(.01, Inf), tolerance = 1e-4)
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

test_that("a budget law is zero outside of its support", {

  total <- prior("uniform", list(.2, .5))
  share <- prior("beta", list(1, 1))
  half  <- prior("uniform", list(.2, .6))
  for (shares in list(list(share), list(half), list(share, half), list(share, share, half))) {
    top <- .5 * prod(vapply(shares, function(law) law$upper, 0))
    out <- lapply(top * c(.5, 1.001, 1.5), function(at) bt_r2_probability(total, at, shares, "r2"))
    expect_gt(out[[1L]]$density, 0)
    for (one in out[-1L]) expect_equal(unlist(one[c("density", "below", "above")], use.names = FALSE), c(0, 1, 0))
    # The search finds both ends.
    low   <- .2 * prod(vapply(shares, function(law) law$lower, 0))
    law   <- function(at) bt_r2_probability(total, at, shares, "r2")$density
    ends  <- .density_interval(law, .9 * top, .15 * top)
    expect_equal(ends, c(if (low > 0) low else -Inf, top), tolerance = 1e-3)
  }
  # Effects in every direction have the bounds of the odds.
  out <- bt_r2_probability(total, 3, list(share), quantity = "coefficient", dimension = 2)
  expect_equal(c(out$density, out$below), c(0, 1))
})

test_that("a lower bound of R-squared separates the signs of a coefficient", {

  total <- prior("uniform", list(.05, .8))
  law   <- function(at) bt_r2_probability(total, at, quantity = "coefficient")$density
  inner <- sqrt(.05 / .95)
  size  <- sqrt(exp(stats::qlogis(bt_quantile(total, stats::ppoints(4000)))))
  # The gap counts at every distance and for both signs.
  for (at in c(.23, .366, 1, 1.9)) {
    expect_equal(.density_interval(law, at, .1)[1L], inner, tolerance = 1e-3)
    expect_equal(.density_interval(law, -at, .1)[2L], -inner, tolerance = 1e-3)
  }
  draws <- c(size, -size)
  heights <- vapply(c(.364, .365, .366, .367), function(at) bt_density_ratio(draws, at, law), 0)
  expect_equal(heights, rep(1, 4), tolerance = .05)
  # Without a lower bound, the density is only small next to zero.
  open <- function(at) bt_r2_probability(prior("uniform", list(0, .8)), at, quantity = "coefficient")$density
  expect_identical(.density_interval(open, .366, .1), c(-Inf, Inf))
})
