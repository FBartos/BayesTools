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
