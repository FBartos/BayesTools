group_record <- function(family, y, trials = NULL) {
  bt_latent_gaussian(bt_design(~ 1, data.frame(x = seq_along(y))), y, family, trials)
}

group_density <- function(family, y, trials, eta, sd, shape) {
  sum(switch(family, logit = stats::dbinom(y, trials, stats::plogis(eta), log = TRUE), probit = stats::dbinom(y, trials, stats::pnorm(eta), log = TRUE),
             poisson = stats::dpois(y, exp(eta), log = TRUE), negbinomial = stats::dnbinom(y, size = shape, mu = exp(eta), log = TRUE),
             student = stats::dt((y - eta) / sd, shape, log = TRUE) - log(sd)))
}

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

test_that("group effects of a likelihood are checked", {
  record <- group_record("negbinomial", c(1, 0, 4, 2, 2, 1))
  linear <- matrix(0, 6, 2)
  term <- list(Z = matrix(1, 6, 1), loadings = array(1, c(2, 1, 1)))
  bad <- "bt_invalid_model"
  expect_error(bt_group_loglik(record, linear, rep(1:2, 3), list(term)), "'shape'", class = bad)
  expect_error(bt_group_loglik(record, linear, rep(c(1, 3), 3), list(term), shape = 1), "consecutively", class = bad)
  expect_error(bt_group_loglik(record, linear[-1, ], rep(1:2, 3), list(term), shape = 1), "linear predictor", class = bad)
  expect_error(bt_group_loglik(record, linear, rep(1:2, 3), list(list(Z = term$Z, loadings = matrix(1, 2, 1))), shape = 1), "loadings", class = bad)
  many <- list(Z = matrix(stats::rnorm(30), 6), loadings = array(1, c(2, 5, 5)))
  expect_error(bt_group_loglik(record, linear, rep(1, 6), list(many), shape = 1), "limit is 4", class = "bt_quadrature_unavailable")
})
