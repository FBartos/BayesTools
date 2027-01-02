test_that("a gated negative increment keeps its scale, tail direction and atom", {
  d <- bt_design(~ g, data.frame(g = ordered(letters[1:3])), contrast = "cumulative")
  m <- bt_regression(d, "for(i in 1:N){ y[i] ~ dnorm(eta[i], 1) }", list(y = rep(0, 3)),
    priors = list(intercept = prior("point", list(0)),
                  g = prior_ordered(prior("uniform", list(1, 2)), list(alpha = c(2, 3)))),
    nulls = list(g = prior("point", list(0))))
  w <- setNames(c(0, -3, 0), d$ids)

  # Condition on the total instead of integrating over the share.
  density <- stats::integrate(function(t) stats::dbeta(1 / (3 * t), 2, 3) / (3 * t), 1, 2)$value
  below <- stats::integrate(function(t) stats::pbeta(1 / (3 * t), 2, 3, lower.tail = FALSE), 1, 2)$value
  expect_equal(bt_linear_density(m, w, -1)$density, density, tolerance = 1e-10)
  got <- bt_linear_density(m, w, c(-1, 0), conditional = FALSE)
  expect_equal(got$density, c(density / 2, 0), tolerance = 1e-10)
  expect_equal(got$atom, c(0, .5))
  cells <- bt_linear_partition(m, w, c(-1, 0), conditional = FALSE)
  expect_equal(cells, c(below, 0, 1 - below, 1, 0) / 2, tolerance = 1e-10)
})

test_that("a three-weight contrast agrees with areas of the uniform triangle", {
  d <- bt_design(~ g, data.frame(g = ordered(letters[1:4])), contrast = "cumulative")
  m <- bt_regression(d, "for(i in 1:N){ y[i] ~ dnorm(eta[i], 1) }", list(y = rep(0, 4)),
    priors = list(intercept = prior("point", list(0)),
                  g = prior_ordered(prior("uniform", list(1, 2)))))
  w <- setNames(c(0, -1, 1, 2), d$ids)

  # At s < 1 the triangle cut off at -1 has side fractions (s+1)/2
  # and (s+1)/3. At s > 1 remove the opposite triangle at 2.
  area <- function(s) ifelse(s < 1, (s + 1)^2 / 6, 1 - (2 - s)^2 / 3)
  slope <- function(s) ifelse(s < 1, (s + 1) / 3, 2 * (2 - s) / 3)
  density <- stats::integrate(function(t) slope(1.5 / t) / t, 1, 2, rel.tol = 1e-11)$value
  below <- stats::integrate(function(t) area(1.5 / t), 1, 2, rel.tol = 1e-11)$value
  got <- bt_linear_density(m, w, 1.5)
  expect_equal(got$density, density, tolerance = 1e-7)
  expect_equal(got$below, below, tolerance = 1e-7)
})

test_that("equally spaced weights give the volume of a clipped cube", {
  d <- bt_design(~ g, data.frame(g = ordered(letters[1:5])), contrast = "cumulative")
  m <- bt_regression(d, "for(i in 1:N){ y[i] ~ dnorm(eta[i], 1) }", list(y = rep(0, 5)),
    priors = list(intercept = prior("point", list(0)),
                  g = prior_ordered(prior("gamma", list(3, 2)))))
  w <- setNames(c(0, -2, 0, 2, 4), d$ids)
  # S = 2 X - 2. At X = 1 the simplex in the unit cube has volume
  # 1/6 and derivative 1/2. The independent total is positive.
  inv <- stats::integrate(function(t) stats::dgamma(t, 3, rate = 2) / t, 0, Inf,
                          rel.tol = 1e-11)$value
  got <- bt_linear_density(m, w, 0)
  expect_equal(got$density, inv / 4, tolerance = 1e-10)
  expect_equal(got$below, 1 / 6, tolerance = 1e-10)
})

test_that("an effect with the shares of two ordered terms has the law of its draws", {
  data <- expand.grid(o = factor(c("a", "b", "c"), ordered = TRUE), x = c(1, 2, 4))
  design <- bt_design(~ o * x, data, contrast = "cumulative")
  ordered <- prior_ordered(prior("normal", list(0, 1)))
  flat <- prior("normal", list(0, 1))
  model <- bt_regression(design, "for(i in 1:N){ y[i] ~ dnorm(eta[i], 1) }", list(y = rep(0, 9)), list(intercept = flat, x = flat, o = ordered, "o:x" = ordered))
  weight <- stats::setNames(c(1, -1.5), design$ids[match(c("o", "o:x"), design$terms)])
  at <- c(-1, 0, .4)
  law <- bt_linear_density(model, weight, at)
  set.seed(1)
  n <- 1e6
  draws <- rnorm(n) * runif(n) - 1.5 * rnorm(n) * runif(n)
  expect_lt(max(abs(law$below - vapply(at, function(t) mean(draws < t), 0))), .003)
  share <- vapply(at, function(t) mean(abs(draws - t) < .02), 0)
  expect_lt(abs(law$density[1L] / (share[1L] / .04) - 1), .05)
  expect_identical(bt_linear_density(model, weight, at), law)
  # E[dnorm(0) / sqrt(U^2 + k^2 V^2)] for uniform U and V
  k <- 1.5
  middle <- bt_linear_density(model, weight, 0)
  expect_lt(abs(middle$density / (stats::dnorm(0) * (asinh(k) / k + asinh(1 / k))) - 1), .02)
  expect_lte(middle$error, .01 * middle$density)
  # The same integral diverges for arcsine shares.
  arcsine <- prior_ordered(prior("normal", list(0, 1)), allocation = list(alpha = c(.5, .5)))
  model <- bt_regression(design, "for(i in 1:N){ y[i] ~ dnorm(eta[i], 1) }", list(y = rep(0, 9)), list(intercept = flat, x = flat, o = arcsine, "o:x" = arcsine))
  expect_identical(bt_linear_density(model, weight, 0)$density, Inf)
  expect_true(is.finite(bt_linear_density(model, weight, .1)$density))
})
