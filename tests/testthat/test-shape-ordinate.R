test_that("the density of a shape is its conditional density averaged over the draws", {
  y <- c(0, 3, 1, 8, 2, 0, 5, 1)
  set.seed(1)
  linear <- matrix(stats::rnorm(16, 1, .4), 8)
  sd <- c(.8, 2)
  at <- c(.3, 1, 4, 60)
  laws <- list(negbinomial = prior("invgamma", list(.4, .3)), student = prior("gamma", list(2, .1), list(.2, Inf)),
               negbinomial = prior("lognormal", list(0, 1), list(.1, 50)))
  for (i in seq_along(laws)) {
    family <- names(laws)[i]
    law <- laws[[i]]
    likelihood <- function(shape, s) vapply(shape, function(a) exp(sum(if (family == "student") {
      stats::dt((y - linear[, s]) / sd[s], a, log = TRUE)
    } else stats::dnbinom(y, size = a, mu = exp(linear[, s]), log = TRUE)) + 15), 0)
    # Each half of the draws has one predictor.
    draws <- exp(stats::rnorm(400, .5, 1))
    out <- bt_shape_ordinate(bt_latent_gaussian(bt_design(~ 1, data.frame(y)), y, family), linear[, rep(1:2, each = 200)], draws, law, at,
                             sd = if (family == "student") rep(sd, each = 200), chain = rep(1:2, each = 200))
    exact <- rowMeans(vapply(1:2, function(s) {
      height <- function(h) exp(bt_log_density(law, exp(h)) + h) * likelihood(exp(h), s)
      breaks <- c(max(log(law$lower), -12), -1, 1, 3, min(log(law$upper), 8))
      total <- sum(vapply(1:4, function(j) stats::integrate(height, breaks[j], breaks[j + 1], rel.tol = 1e-10)$value, 0))
      if (law$upper == Inf) total <- total + (1 - bt_cdf(law, exp(8))) * likelihood(1e9, s)
      likelihood(at, s) / total
    }, numeric(4)))
    inside <- at < law$upper
    expect_equal(out$ratio[inside], exact[inside], tolerance = 1e-4)
    expect_equal(out$values, ifelse(inside, out$ratio * exp(bt_log_density(law, at)), 0))
    expect_lt(max(out$quadrature_relative_change), 1e-2)
    expect_identical(out$draws, 400L)
  }
  expect_equal(bt_shape_ordinate(bt_latent_gaussian(bt_design(~ 1, data.frame(y)), y, "negbinomial"), linear[, rep(1, 400)], draws, laws[[1]],
                                 at, max_draws = 10L)[c("relative_mcse", "draws")], list(relative_mcse = rep(0, 4), draws = 10L))
})

test_that("the density of a shape covers priors with extreme quantiles", {
  y <- c(0, 3, 1, 8, 2, 0, 5, 1)
  set.seed(2)
  draws <- exp(stats::rnorm(400, .5, 1))
  likelihood <- function(shape) vapply(shape, function(a) exp(sum(stats::dnbinom(y, size = a, mu = 2.5, log = TRUE)) + 15), 0)
  rows <- bt_latent_gaussian(bt_design(~ 1, data.frame(y)), y, "negbinomial")
  # The last two priors have quantiles beyond the range of doubles.
  for (law in list(prior("gamma", list(.01, .01)), prior("invgamma", list(.01, .01)),
                   prior("gamma", list(.001, .001)), prior("invgamma", list(.003, .003)))) {
    out <- bt_shape_ordinate(rows, matrix(log(2.5), 8, 400), draws, law, c(1, 5))
    height <- function(h) exp(bt_log_density(law, exp(h)) + h) * likelihood(exp(h))
    breaks <- c(-30, -10, -3, 0, 2, 5, 10, 20)
    total <- sum(vapply(1:7, function(j) stats::integrate(height, breaks[j], breaks[j + 1L], rel.tol = 1e-10)$value, 0)) +
      bt_law_probability(law, exp(20))$above * likelihood(1e9)
    expect_equal(out$ratio, likelihood(c(1, 5)) / total, tolerance = 1e-3)
    expect_lt(max(out$quadrature_relative_change), .02)
  }
  # One event in five counts, whose likelihood vanishes slowly for small shapes
  y <- c(1, 0, 0, 0, 0)
  law <- prior("gamma", list(.001, .001))
  height <- function(h) exp(.001 * h - .001 * exp(h) - (5 * exp(h) + 1) * log1p(.2 * exp(-h)))
  total <- sum(vapply(-40:19, function(h) stats::integrate(height, h, h + 1, rel.tol = 1e-10)$value, 0))
  out <- bt_shape_ordinate(bt_latent_gaussian(bt_design(~ 1, data.frame(y)), y, "negbinomial"),
                           matrix(log(.2), 5, 400), draws, law, 1)
  expect_equal(out$values, height(0) / total, tolerance = 1e-3)
})

test_that("the density of a shape needs one scale, or one per draw", {
  y <- c(0, 3, 1, 8)
  rows <- bt_latent_gaussian(bt_design(~ 1, data.frame(y)), y, "student")
  value <- function(...) bt_shape_ordinate(rows, matrix(2, 4, 40), 2 + 1:40, prior("gamma", list(2, .1)), 3, ...)
  expect_equal(value(sd = 2)$ratio, value(sd = rep(2, 40))$ratio)
  for (sd in list(NULL, c(1, 2), rep(1, 80), factor(rep(1, 40)))) expect_error(value(sd = sd), "positive 'sd'", class = "bt_error")
  expect_error(value(sd = 1, chain = rep(1:2, each = 40)), "'chain'", class = "bt_error")
})

test_that("the likelihood of a shape is accurate for counts and shapes of any size", {
  set.seed(3)
  y <- c(rep(0:3, each = 9), 150, 2e4, 0)
  eta <- c(stats::rnorm(36, 0, 2), 4, 10, 80)
  sd <- .7
  shapes <- c(1e-3, .2, 1, 30, 1e4, 1e9, 1e15)
  # Differences to the first shape, because terms without the shape are free
  own <- function(family, y, eta) {
    x <- .Call(C_bt_shape_values, bt_latent_gaussian(bt_design(~ 1, data.frame(y)), y, family)$rows, matrix(eta), sd, shapes)
    x - x[1]
  }
  exact <- vapply(shapes, function(a) sum(stats::dnbinom(y[-39], size = a, mu = exp(eta[-39]), log = TRUE)), 0)
  expect_equal(own("negbinomial", y[-39], eta[-39]), matrix(exact - exact[1]), tolerance = 1e-9)
  # A mean of exp(80) without an event: shape * log(1 + mean / shape)
  far <- -shapes * (80 - log(shapes))
  expect_equal(own("negbinomial", y[39], eta[39])[1:5], (far - far[1])[1:5], tolerance = 1e-10)
  z <- c(stats::rnorm(40), 25, 1e4)
  exact <- vapply(shapes, function(a) sum(stats::dt(z[1:41] / sd, a, log = TRUE)), 0)
  expect_equal(own("student", z[1:41], numeric(41)), matrix(exact - exact[1]), tolerance = 1e-9)
})

test_that("the ordinate of a shape is checked", {
  y <- c(0, 3, 1, 8)
  design <- bt_design(~ 1, data.frame(y))
  record <- bt_latent_gaussian(design, y, "negbinomial")
  linear <- matrix(0, 4, 3)
  law <- prior("invgamma", list(.4, .3))
  bad <- "bt_invalid_model"
  expect_error(bt_shape_ordinate(bt_latent_gaussian(design, y, "poisson"), linear, 1:3, law, 1), "with a shape", class = bad)
  expect_error(bt_shape_ordinate(record, linear, c(1, 1, 1), law, 1), "vary", class = bad)
  expect_error(bt_shape_ordinate(record, linear, 1:3, prior("point", list(1)), 1), "prior law", class = bad)
  expect_error(bt_shape_ordinate(record, linear, 1:3, law, 0), "positive points", class = bad)
  expect_error(bt_shape_ordinate(bt_latent_gaussian(design, y, "student"), linear, 1:3, law, 1), "'sd'", class = bad)
})
