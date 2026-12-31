group_record <- function(family, y, trials = NULL) {
  bt_latent_gaussian(bt_design(~ 1, data.frame(x = seq_along(y))), y, family, trials)
}

group_density <- function(family, y, trials, eta, sd, shape) {
  sum(switch(family, logit = stats::dbinom(y, trials, stats::plogis(eta), log = TRUE), probit = stats::dbinom(y, trials, stats::pnorm(eta), log = TRUE),
             poisson = stats::dpois(y, exp(eta), log = TRUE), negbinomial = stats::dnbinom(y, size = shape, mu = exp(eta), log = TRUE),
             student = stats::dt((y - eta) / sd, shape, log = TRUE) - log(sd)))
}

test_that("Student groups with several clusters of responses keep every mode", {
  z <- seq(-9, 9, length.out = 6001)
  exact <- function(y, tau, sd, df) {
    h <- vapply(z, function(a) group_density("student", y, NULL, tau * a, sd, df), 0) + stats::dnorm(z, log = TRUE)
    max(h) + log(sum(exp(h - max(h))) * (z[2] - z[1]))
  }
  value <- function(y, tau, sd, df) {
    bt_group_loglik(group_record("student", y), matrix(0, length(y), 1), rep(1, length(y)),
                    list(list(Z = matrix(1, length(y), 1), loadings = array(tau, c(1, 1, 1)))), sd, df)
  }
  cases <- list(list(c(0, .01, -.02, 1.48, 1.5, 1.51), 1, .1, 3), list(c(-3, 3), 3, 1, 4), list(c(-3, 3), 3, .05, 4),
                list(c(-2, -2.1, 0, .1, 2.5, 2.4), 2, .2, 5), list(c(.1, .2, -.1, .3, 8), 1, .3, 4))
  for (case in cases) {
    own <- do.call(value, case)
    expect_lt(abs(own$values - do.call(exact, case)), .01)
    expect_lt(own$quadrature_change, .02)
  }

  # A random slope: two clusters at both ends of x
  y <- c(1.5, 1.52, -1.5, -1.48, 1.4, -1.6)
  x <- c(0, 0, 0, 0, 1, 1)
  L <- array(diag(c(1.2, .4)), c(1, 2, 2))
  own <- bt_group_loglik(group_record("student", y), matrix(0, 6, 1), rep(1, 6), list(list(Z = cbind(1, x), loadings = L)), .1, 4)
  grid <- seq(-6, 6, length.out = 1201)
  density <- 0
  for (i in 1:6) density <- density + outer(grid, grid, function(a, b) stats::dt((y[i] - 1.2 * a - .4 * x[i] * b) / .1, 4, log = TRUE) - log(.1))
  density <- density + outer(stats::dnorm(grid, log = TRUE), stats::dnorm(grid, log = TRUE), "+")
  expect_lt(abs(own$values - max(density) - log(sum(exp(density - max(density))) * .01^2)), .03)

  # Clusters of responses in several directions: every combination of their solutions counts.
  # The predictors of the rows are independent, so the integral is a product.
  joint <- function(y, tau, sd, df) {
    q <- length(y)
    row <- rep(seq_len(q), lengths(y))
    y <- unlist(y)
    bt_group_loglik(group_record("student", y), matrix(0, length(y), 1), rep(1, length(y)),
                    list(list(Z = diag(q)[row, , drop = FALSE], loadings = array(diag(tau, q), c(1, q, q)))), sd, df)
  }
  a <- c(.69, .70, .71, .72, .73, .68, .67, 1.02, 1.03, 1.04, 1.05)
  b <- c(-.75, -.74, -.76, 1, 1.01, .99)
  both <- c(-1, 1, -1, 1)
  for (case in list(list(list(b, b), 1, .1, 4), list(list(a, b), 1, .1, 4), list(list(b, a, b), 1, .1, 4), list(list(both, both), .5, .13, 5))) {
    own <- do.call(joint, case)
    expect_lt(abs(own$values - sum(vapply(case[[1L]], exact, 0, case[[2L]], case[[3L]], case[[4L]]))), .01)
    expect_lt(own$quadrature_change, .01)
  }

  # Two correlated predictors, a - b and a + b, with the SDs 1.5 and .8 of a and b
  y <- c(-.75, -.74, -.76, 1, 1.01, .99, -.68, -.70, -.74, .94, 1, .95)
  x <- rep(c(-1, 1), each = 6)
  at <- seq(-6, 6, by = .02)
  for (shift in c(0, 1.6)) {
    own <- bt_group_loglik(group_record("student", y + shift), matrix(0, 12, 1), rep(1, 12),
                           list(list(Z = cbind(1, x), loadings = array(diag(c(1.5, .8)), c(1, 2, 2)))), .1, 4)
    rows <- function(y) vapply(at, function(u) group_density("student", y + shift, NULL, u, .1, 4), 0)
    h <- outer(rows(y[1:6]), rows(y[7:12]), "+") +
      outer(at, at, function(u, v) stats::dnorm((u + v) / 2, 0, 1.5, log = TRUE) + stats::dnorm((v - u) / 2, 0, .8, log = TRUE) - log(2))
    expect_lt(abs(own$values - max(h) - log(sum(exp(h - max(h))) * .02^2)), .002)
  }

  # One row with a large value of x supports another solution, although the first one is close to every response.
  y <- c(rep(.16, 10), -.18)
  x <- c(rep(1, 10), 10)
  own <- bt_group_loglik(group_record("student", y), matrix(0, 11, 1), rep(1, 11), list(list(Z = matrix(x), loadings = array(1, c(1, 1, 1)))), .1, 4)
  h <- vapply(z, function(a) group_density("student", y, NULL, x * a, .1, 4), 0) + stats::dnorm(z, log = TRUE)
  expect_lt(abs(own$values - max(h) - log(sum(exp(h - max(h))) * (z[2] - z[1]))), .01)
})

test_that("the effects of a group are integrated out of every likelihood", {
  set.seed(41)
  group <- rep(1:4, c(1, 3, 6, 2))
  x <- stats::rnorm(12)
  trials <- c(1, 4, 9, 2, 1, 1, 3, 20, 5, 2, 1, 6)
  linear <- matrix(stats::rnorm(24, .2, .5), 12)
  tau <- c(.4, 1.1)
  slope <- c(.3, .8)
  loadings <- array(0, c(2, 2, 2))
  loadings[, 1, 1] <- tau
  loadings[, 2, 1] <- c(.1, -.5)
  loadings[, 2, 2] <- slope
  sd <- c(.7, 1.3)
  shape <- c(3, 11)
  # A fixed grid over 9 standard deviations in both directions
  rule <- bt_gl_rule(150)
  z <- 18 * rule$x - 9
  mass <- 18 * rule$w * stats::dnorm(z)
  for (family in c("logit", "probit", "poisson", "negbinomial", "student")) {
    binomial <- family %in% c("logit", "probit")
    y <- switch(family, student = stats::rnorm(12, 0, 2), poisson = , negbinomial = stats::rpois(12, 2), stats::rbinom(12, trials, .6))
    record <- group_record(family, y, if (binomial) trials)
    one <- bt_group_loglik(record, linear, group, list(list(Z = matrix(1, 12, 1), loadings = array(tau, c(2, 1, 1)))), sd, shape)
    two <- bt_group_loglik(record, linear, group, list(list(Z = cbind(1, x), loadings = loadings)), sd, shape)
    apart <- bt_group_loglik(record, linear, group, list(list(Z = matrix(1, 12, 1), loadings = array(tau, c(2, 1, 1))),
                                                         list(Z = matrix(x), loadings = array(slope, c(2, 1, 1)))), sd, shape)
    for (s in 1:2) for (g in 1:4) {
      i <- which(group == g)
      value <- function(eta) exp(group_density(family, y[i], trials[i], eta, sd[s], shape[s]))
      grid <- vapply(z, function(a) value(linear[i, s] + tau[s] * a), 0)
      expect_lt(abs(one$values[g, s] - log(sum(mass * grid))), 1e-4)
      if (g == 3L) next
      at <- expand.grid(a = z, b = z)
      for (L in list(loadings[s, , ], diag(c(tau[s], slope[s])))) {
        u <- as.matrix(at) %*% t(L)
        density <- 0
        for (j in i) density <- density + vapply(split(linear[j, s] + u[, 1] + x[j] * u[, 2], rep(1:15, each = 1500)), function(eta) {
          switch(family, logit = stats::dbinom(y[j], trials[j], stats::plogis(eta), log = TRUE), probit = stats::dbinom(y[j], trials[j], stats::pnorm(eta), log = TRUE),
                 poisson = stats::dpois(y[j], exp(eta), log = TRUE), negbinomial = stats::dnbinom(y[j], size = shape[s], mu = exp(eta), log = TRUE),
                 student = stats::dt((y[j] - eta) / sd[s], shape[s], log = TRUE) - log(sd[s]))
        }, numeric(1500))
        exact <- log(sum(outer(mass, mass) * exp(as.numeric(density))))
        own <- if (L[2, 1] == 0) apart else two
        expect_lt(abs(own$values[g, s] - exact), 1e-3)
      }
    }
    expect_lt(max(one$quadrature_change, two$quadrature_change, apart$quadrature_change), 2e-3)
  }
})

test_that("up to four effects per group reproduce the normal law", {
  set.seed(42)
  group <- rep(1:3, each = 7)
  y <- stats::rnorm(21)
  linear <- matrix(stats::rnorm(63), 21)
  Z <- cbind(1, matrix(stats::rnorm(63), 21))
  loadings <- array(0, c(3, 4, 4))
  for (s in 1:3) loadings[s, , ] <- random_loading(4)
  out <- bt_group_loglik(group_record("student", y), linear, group, list(list(Z = Z, loadings = loadings)), .8, 1e8)
  for (s in 1:3) for (g in 1:3) {
    i <- group == g
    R <- chol(tcrossprod(Z[i, ] %*% loadings[s, , ]) + diag(.64, 7))
    exact <- -.5 * sum(backsolve(R, y[i] - linear[i, s], transpose = TRUE)^2) - sum(log(diag(R))) - 3.5 * log(2 * pi)
    expect_lt(abs(out$values[g, s] - exact), 1e-5)
  }
  # Seven effects in three rows are three dimensions, and closed gates none.
  small <- rep(1:7, each = 3)
  wide <- list(list(Z = cbind(Z, Z[, -1] + 1), loadings = array(rep(diag(7), each = 3), c(3, 7, 7))))
  out <- bt_group_loglik(group_record("student", y), linear, small, wide, .8, 1e8)
  i <- small == 2
  R <- chol(tcrossprod(wide[[1]]$Z[i, ]) + diag(.64, 3))
  expect_lt(abs(out$values[2, 1] + .5 * sum(backsolve(R, y[i] - linear[i, 1], transpose = TRUE)^2) + sum(log(diag(R))) + 1.5 * log(2 * pi)), 1e-5)
  counts <- stats::rpois(21, 2)
  closed <- bt_group_loglik(group_record("poisson", counts), linear, group, list(list(Z = Z, loadings = 0 * loadings)))
  expect_equal(closed$values, rowsum(matrix(stats::dpois(counts, exp(linear), log = TRUE), 21), group), ignore_attr = TRUE, tolerance = 1e-12)
  expect_identical(closed$quadrature_change, 0)
})

test_that("the rank of the effects of a group decides the number of dimensions", {
  y <- c(1, 0, 2, 3, 1, 1, 0, 2, 4, 1)
  record <- group_record("poisson", y)
  linear <- matrix(.2, 10, 60)
  # A group sees two of five levels, in five rows.
  day <- c(1, 1, 1, 2, 2, 4, 4, 5, 5, 5)
  tau <- stats::runif(60, .1, .5)
  full <- list(Z = diag(5)[day, ], loadings = array(outer(tau, diag(5)), c(60, 5, 5)))
  own <- bt_group_loglik(record, linear, rep(1:2, each = 5), list(full))
  apart <- bt_group_loglik(record, linear, rep(1:4, c(3, 2, 2, 3)), list(list(Z = matrix(1, 10, 1), loadings = array(tau, c(60, 1, 1)))))
  expect_equal(own$values, apart$values[c(1, 3), ] + apart$values[c(2, 4), ], tolerance = 1e-5)
  expect_error(bt_group_loglik(record, linear, rep(1, 10), list(list(Z = diag(10)[, 1:5] + 1, loadings = full$loadings))), "more than 4 effects",
               class = "bt_quadrature_unavailable")
  # A single draw with a large SD decides the change under a finer rule.
  hard <- list(Z = matrix(1, 10, 1), loadings = array(replace(tau, 38, 40), c(60, 1, 1)))
  alone <- list(Z = hard$Z, loadings = array(40, c(1, 1, 1)))
  expect_equal(bt_group_loglik(record, linear, rep(1:2, each = 5), list(hard))$quadrature_change,
               bt_group_loglik(record, linear[, 1, drop = FALSE], rep(1:2, each = 5), list(alone))$quadrature_change)
})

test_that("large predictors and effects keep the integral finite", {
  linear <- matrix(c(-650, 700, 3), 6, 3, byrow = TRUE)
  term <- list(list(Z = matrix(1, 6, 1), loadings = array(c(1, 2, 30), c(3, 1, 1))))
  group <- rep(1:2, each = 3)
  record <- group_record("logit", c(1, 1, 1, 0, 0, 1))
  out <- bt_group_loglik(record, linear, group, term)
  # Three successes far in the tail: exp(3 eta) with the normal effect integrated
  expect_equal(out$values[1, 1], -1950 + 9 / 2, tolerance = 1e-8)
  expect_equal(out$values[2, 2], -1400 + 4 * 4 / 2, tolerance = 1e-8)
  exact <- stats::integrate(function(z) stats::plogis(3 + 30 * z)^3 * stats::dnorm(z), -10, 10, rel.tol = 1e-10, subdivisions = 2000L)$value
  expect_lt(abs(out$values[1, 3] - log(exact)), .1)
  expect_gt(out$quadrature_change, .001)

  # A negative binomial law with a huge shape is a Poisson law, and a t law with
  # as many degrees of freedom a normal one.
  counts <- c(0, 3, 1, 150, 2, 0)
  linear <- matrix(.3, 6, 4)
  term <- list(list(Z = matrix(1, 6, 1), loadings = array(.5, c(4, 1, 1))))
  limit <- bt_group_loglik(group_record("poisson", counts), linear, group, term)$values
  own <- bt_group_loglik(group_record("negbinomial", counts), linear, group, term, shape = c(1e9, 1e12, 1e15, 1e18))$values
  expect_lt(max(abs(own - limit)), 1e-4)
  own <- bt_group_loglik(group_record("student", counts / 100), linear, group, term, 1, c(1e9, 1e12, 1e15, 1e18))$values
  expect_lt(max(abs(own - own[, 4])), 1e-7)
})

test_that("group effects of a likelihood are checked", {
  record <- group_record("negbinomial", c(1, 0, 4, 2, 2, 1))
  linear <- matrix(0, 6, 2)
  term <- list(Z = matrix(1, 6, 1), loadings = array(1, c(2, 1, 1)))
  bad <- "bt_invalid_model"
  expect_error(bt_group_loglik(record, linear, rep(1:2, 3), list(term)), "'shape'", class = bad)
  expect_error(bt_group_loglik(record, linear, rep(c(1, 3), 3), list(term), shape = 1), "consecutively", class = bad)
  expect_error(bt_group_loglik(record, linear[-1, ], rep(1:2, 3), list(term), shape = 1), "linear predictor", class = bad)
  expect_error(bt_group_loglik(record, linear, rep(1:2, 3), list(list(Z = term$Z, loadings = matrix(1, 2, 1))), shape = 1), "loadings", class = bad)
})
