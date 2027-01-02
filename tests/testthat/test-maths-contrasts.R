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

test_that("the ends of sums of ordered terms have the order of their totals and shares", {
  beta <- function(a, b) prior("beta", list(a, b))
  group <- function(total, alpha, c_vec = c(1, 0), c_fixed = c(0, 0)) list(alpha = alpha, c_fixed = c_fixed, cont = if (!is.null(total)) list(list(law = total, c_vec = c_vec)))
  ends <- function(...) {
    out <- .sum_ends(list(...), list(), numeric(), 0)
    stats::setNames(out$density, out$at)
  }
  # P(TU < e) is of the order e^min(a, b), with log(1 / e) if a = b. Two parts add their orders.
  expect_identical(ends(group(beta(.5, 1), c(.5, 1)), group(beta(.5, 1), c(.5, 1)))[["0"]], Inf)
  expect_identical(ends(group(prior("gamma", list(.5, 1)), c(.5, 1)), group(prior("gamma", list(.5, 1)), c(.5, 1)))[["0"]], Inf)
  # Order .5 + .5 without a logarithm jumps from zero to 9 pi
  expect_identical(ends(group(beta(.6, 1), c(.5, 1)), group(beta(.6, 1), c(.5, 1)))[["0"]], NA_real_)
  expect_identical(ends(group(beta(1, 1), c(1, 1)), group(beta(1, 1), c(1, 1)))[["0"]], 0)
  # P(1 - TU < e) is of the order e^(.25 + .25), so that the density jumps at two, to beta(.25, .25)^2 pi / 256
  upper <- ends(group(beta(1, .25), c(1, .25)), group(beta(1, .25), c(1, .25)))
  expect_identical(upper[["2"]], NA_real_)
  # Opposite signs have values on both sides of zero, and a logarithm
  expect_identical(ends(group(beta(.6, 1), c(.5, 1)), group(beta(.6, 1), c(.5, 1), c(-1, 0)))[["0"]], Inf)
  # Shares alone
  arcsine <- group(NULL, c(.5, .5), c_fixed = c(1, 0))
  expect_identical(ends(arcsine, arcsine)[c("0", "1", "2")], c("0" = NA_real_, "1" = Inf, "2" = NA_real_))

  # A simulation of the jump at two
  set.seed(1)
  product <- function() stats::rbeta(4e6, 1, .25) * stats::rbeta(4e6, 1, .25)
  expect_equal(mean(2 - product() - product() < 5e-3) / 5e-3, base::beta(.25, .25)^2 * pi / 256, tolerance = .05)
})

test_that("sums of ordered terms have the singularities of their shares", {
  data <- expand.grid(q = factor(c("a", "b", "c"), ordered = TRUE), r = factor(c("u", "v", "w"), ordered = TRUE), x = 1:2)
  law <- function(total, alpha, weights, at) {
    term <- prior_ordered(total, allocation = list(alpha = alpha))
    design <- bt_design(~ q + r, data, contrast = "cumulative")
    model <- bt_regression(design, "for(i in 1:N){ y[i] ~ dnorm(eta[i], 1) }", list(y = rep(0, nrow(data))),
                           list(intercept = prior("normal", list(0, 1)), q = term, r = term))
    bt_linear_density(model, stats::setNames(weights, design$ids[match(c("q", "r"), design$terms)]), at)
  }
  one <- prior("point", list(1))
  # The density of U + V for arcsine U and V is an elliptic integral: 1 / pi at the ends, infinite in the middle.
  arcsine <- function(s) {
    b <- min(s, 2 - s)
    stats::integrate(function(angle) 2 / pi^2 / sqrt((1 - b * sin(angle)^2) * (1 - b * cos(angle)^2)), 0, pi / 2, rel.tol = 1e-9)$value
  }
  expect_equal(arcsine(1e-9), 1 / pi, tolerance = 1e-6)
  at <- c(0, .3, .8, 1.5, 2)
  sums <- law(one, c(.5, .5), c(1, 1), at)
  expect_lt(max(abs(sums$density / vapply(at, arcsine, 0) - 1)), .03)
  expect_identical(law(one, c(.5, .5), c(1, 1), 1)$density, Inf)
  difference <- law(one, c(.5, .5), c(1, -1), c(-1, -.7, 0, .5))$density
  expect_identical(difference[3L], Inf)
  expect_lt(max(abs(difference[-3L] / vapply(c(0, .3, .5), arcsine, 0) - 1)), .03)
  # Orders .3 + .3 at zero and .7 + .3 at one are infinite, .7 + .7 at two is zero.
  expect_identical(law(one, c(.3, .7), c(1, 1), c(0, 1, 2))$density, c(Inf, Inf, 0))
  # Triangular densities 2 u: the sum has density 2 s^3 / 3 below one.
  expect_equal(law(one, c(2, 1), c(1, 1), c(.5, 1))$density, c(2 / 3 * .5^3, 2 / 3), tolerance = .005)
  # Totals between one and two: near zero the density is E(T^(-1/2))^2 / pi.
  expect_equal(law(prior("uniform", list(1, 2)), c(.5, .5), c(1, 1), 0)$density, (2 * (sqrt(2) - 1))^2 / pi, tolerance = .04)
  # At a jump this is a value next to it, which is no density of a point.
  expect_identical(sums$error[c(1, 5)], c(Inf, Inf))
  expect_true(all(sums$error[2:4] < .03))
})
