test_that("a signed contrast agrees with integration over the first coordinate", {
  # T = 1/4 - 2 X + 3 Y. Given X the remaining variable is uniform.
  m <- bt_model("model { obs ~ dnorm(x + y + k, 1) }", list(obs = 0),
                list(x = prior("beta", list(2, 3)), y = prior("uniform", list(0, 1)),
                     k = prior("point", list(.25))))
  w <- c(x = -2, y = 3, k = 1)
  t <- .75
  average <- function(f) stats::integrate(function(x) {
    stats::dbeta(x, 2, 3) * f(t, .25 - 2 * x, 3.25 - 2 * x)
  }, 0, 1, rel.tol = 1e-11)$value
  p <- average(stats::punif)
  expected <- c(average(stats::dunif), p, 1 - p, 0)
  expect_equal(unname(unlist(bt_linear_probability(m, w, t))), expected, tolerance = 1e-8)
  expect_equal(bt_linear_partition(m, w, t), c(p, 0, 1 - p), tolerance = 1e-8)
})

test_that("a reflected ordinate keeps the posterior mass and exact prior height", {
  x <- seq(.001, .8, length.out = 200)
  draws <- c(x, rep(-1, 50))
  h <- stats::bw.nrd0(x)
  # Half-normal continuous prior with mass 0.6 and an atom at -1.
  height <- function(t) .6 * 2 * stats::dnorm(t) * (t >= 0)
  kernel <- mean(stats::dnorm(0, x, h) + stats::dnorm(0, -x, h))
  bounds <- c(0, Inf)
  expect_equal(bt_reflect_kde(x, 0, bounds), kernel)
  ratio <- bt_density_ratio(draws, 0, height, support = bounds, continuous = draws > 0)
  expect_equal(ratio, .8 * kernel / height(0))
})

test_that("point and region scores use restricted marginal likelihoods", {
  # Prior masses at -1, 0, 1 are .2, .3, .5. A binary observation has
  # likelihoods .15, .20, .42, giving posterior counts 1, 2, 7 out of ten.
  x <- rep(c(-1, 0, 1), c(1, 2, 7))
  event <- rep(TRUE, length(x))
  source <- bt_hypothesis_source(
    contrast = function(left, right) list(weights = c(x = 1), offset = 0, label = left),
    prior = function(target, bounds, contrasts = NULL) {
      if (is.null(contrasts)) return(c(.2, .3, .5))
      atoms <- Map(function(v, p) list(values = rep(v, length(contrasts)), probability = p),
                   -1:1, c(.2, .3, .5))
      list(continuous = numeric(2 * length(bounds) + 1), atoms = atoms)
    },
    draws = function(target, bounds) list(values = x, atom = event, event = event, groups = "x"),
    point = function(target, at, label) list(p = .3, indicator = x == 0, event = event, groups = "x"),
    chain = rep(1, length(x)))
  evidence <- function(statement) {
    tests <- bt_hypothesis(statement, source)$tests
    exp(vapply(tests, function(test) test$log_bf, 0))
  }
  likelihood <- c(.15, .20, .42)
  expect_equal(evidence("x = 0"), (.2 * .15 + .5 * .42) / .7 / .20)
  expect_equal(evidence("x >= 0"), (.3 * .20 + .5 * .42) / .8 / .15)
  expect_equal(evidence("x < 0 vs x = 0 vs x > 0"),
               vapply(1:3, function(i) likelihood[i] / mean(likelihood[-i]), 0))
})

test_that("beta products agree with integration on the original scale", {
  u <- .37
  density <- stats::integrate(function(x) {
    stats::dbeta(x, 2, 2) * stats::dbeta(u / x, 1, 2) / x
  }, u, 1, rel.tol = 1e-12)$value
  expect_equal(bt_beta_product_log_pdf(c(2, 1), c(2, 2), u), log(density))
  expect_equal(bt_beta_product_log_pdf(c(2, 1), c(2, 2), -log(u), log_scale = TRUE),
               log(u * density))
})
