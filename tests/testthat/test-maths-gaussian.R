test_that("a change of response units preserves the conditional innovations", {
  x <- c(-1, .2, .5, 1, 2)
  design <- bt_design(~ x, data.frame(x))
  y <- c(.2, -.8, 1.4, .3, 1.8)
  o <- c(.4, .1, -.2, 0, -.3)
  w <- c(2, .5, 3, 1, 1.5)
  beta <- c(.3, -.4)
  s <- 1.3
  B <- cbind(c(1, .25, 0, .6, .2), c(0, .75, 1, .4, .8))
  Z <- cbind(1, x)
  A <- rbind(c(.7, 0), c(-.2, .4))
  terms <- list(g = list(Z = Z, members = B))
  # Covariances of (y, z) in observation units, group varying fastest.
  F <- s * cbind(B * drop(Z %*% A[, 1]), B * drop(Z %*% A[, 2]))
  V <- tcrossprod(F) + diag(s^2 / w)
  residual <- y - o - drop(design$matrix %*% beta)
  ell <- -.5 * (length(y) * log(2 * pi) + log(det(V)) + sum(residual * solve(V, residual)))
  gain <- t(F) %*% solve(V)
  mu <- drop(gain %*% residual)
  covariance <- diag(4) - gain %*% F
  draws <- 5000L
  repeat_row <- function(v) matrix(v, draws, length(v), byrow = TRUE)
  for (unit in c(1, 7)) {
    model <- bt_gaussian(design, unit * y, w, unit * o, terms)
    load <- A[lower.tri(A, diag = TRUE)]
    score <- bt_gaussian_loglik(model, rbind(unit * beta), unit * s, rbind(load))
    expect_equal(score, ell - length(y) * log(unit), tolerance = 1e-11)
    z <- bt_gaussian_effects(model, repeat_row(unit * beta), rep(unit * s, draws), repeat_row(load), seed = 814)
    # Five standard errors of each mean and sample covariance under normality.
    se <- sqrt((outer(diag(covariance), diag(covariance)) + covariance^2) / (draws - 1))
    expect_lt(max(abs(colMeans(z) - mu) / sqrt(diag(covariance) / draws)), 5)
    expect_lt(max(abs(stats::cov(z) - covariance) / se), 5)
  }
})

test_that("latent plans integrate the row kernel with its own constants", {
  y <- c(1, 0, 3)
  design <- bt_design(~ 1, data.frame(y))
  o <- c(.2, -.4, .6)
  Z <- matrix(c(-.5, 1, .2))
  terms <- list(g = list(Z = Z, group = rep(1, 3)))
  w <- c(.8, 2.2, 1.4)
  for (family in c("logit", "student")) {
    student <- family == "student"
    s <- if (student) 1.7 else 1
    k <- if (student) w * y else y - 1.5
    rows <- bt_latent_gaussian(design, y, family, if (!student) rep(3, 3), o, terms)
    plan <- .Call(BayesTools:::C_bt_latent_plan, rows$rows, c(w, k))
    actual <- .Call(BayesTools:::C_bt_gaussian_values, plan, matrix(.3), s, matrix(.6), FALSE)
    joint <- function(z) {
      eta <- .3 + o + s * drop(Z) * .6 * z
      kernel <- if (student) {
        prod(stats::dnorm(y, eta, s / sqrt(w)) / sqrt(w))
      } else {
        exp(sum(k * eta - w * eta^2 / 2))
      }
      stats::dnorm(z) * kernel
    }
    integral <- stats::integrate(Vectorize(joint), -Inf, Inf, rel.tol = 1e-11)$value
    expect_equal(drop(actual), log(integral), tolerance = 1e-9)
  }
})

test_that("integrating a slope prior gives the contrast and the gate mass", {
  x <- c(-1, 0, .8, 1.2)
  y <- c(-.2, .4, 1.1, .6)
  design <- bt_design(~ x, data.frame(x))
  w <- c(.5, 1, 2, 3)
  s <- 1.2
  model <- bt_gaussian(design, y, w)
  # Hold the intercept at .4. Compare a zero slope and a N(.3, .7^2)
  # coordinate for a slope equal to -1.5 times that coordinate.
  precision <- array(c(NA_real_, NA, NA, NA, NA, .7^-2), c(2, 1, 3))
  value <- array(c(.4, 0), c(2, 1, 3))
  actual <- .Call(BayesTools:::C_bt_gaussian_conditional, model$plan, matrix(c(.4, 0)),
                  matrix(c(1, -1.5)), s, matrix(0, 0, 1), precision, .3 * precision, value,
                  cbind(c(-1L, 0L), c(-1L, 1L)), matrix(c(1, 2), 2, 2), list(),
                  NULL, NULL, TRUE, NULL, NULL)
  density <- function(t) {
    mean <- drop(design$matrix %*% c(.4, -1.5 * t))
    prod(stats::dnorm(y, mean, s / sqrt(w)))
  }
  moment <- function(j) {
    integrand <- function(t) density(t) * stats::dnorm(t, .3, .7) * (.4 - 3 * t)^j
    stats::integrate(Vectorize(integrand), -Inf, Inf, rel.tol = 1e-11)$value
  }
  mass <- moment(0)
  mean <- moment(1) / mass
  expect_equal(actual[c(1, 2, 4, 5)], c(.4, 0, mean, sqrt(moment(2) / mass - mean^2)), tolerance = 1e-9)
  expect_equal(actual[6] - actual[3], log(mass / density(0)), tolerance = 1e-9)
})

test_that("shape densities normalize separately in the original shape units", {
  y <- c(1, 0, 2)
  eta <- cbind(c(.2, -.1, .6), c(.8, .2, -.5))
  at <- c(.7, 2.1, 3.5)
  for (family in c("student", "negbinomial")) {
    student <- family == "student"
    rows <- bt_latent_gaussian(bt_design(~ 1, data.frame(y)), y, family)
    out <- bt_shape_ordinate(rows, eta[, rep(1:2, 10)], seq(.6, 3.8, length.out = 20),
                             prior("uniform", list(.5, 4)), at, if (student) 1.4)
    expected <- vapply(1:2, function(j) {
      likelihood <- Vectorize(function(a) {
        if (student) prod(stats::dt((y - eta[, j]) / 1.4, a) / 1.4) else
          prod(stats::dnbinom(y, size = a, mu = exp(eta[, j])))
      })
      likelihood(at) / stats::integrate(likelihood, .5, 4, rel.tol = 1e-11)$value
    }, numeric(length(at)))
    expect_equal(out$values, rowMeans(expected), tolerance = 1e-9)
    expect_equal(out$ratio, 3.5 * rowMeans(expected), tolerance = 1e-9)
  }
})

test_that("a group shares one effect in predictor units across all its rows", {
  rule <- BayesTools:::.hermite_rule(5L)
  moments <- vapply(0:9, function(j) sum(exp(rule[, 2]) * rule[, 1]^j), 0)
  expect_equal(moments, c(1, 0, 1, 0, 3, 0, 15, 0, 105, 0), tolerance = 1e-10)
  y <- c(.5, -.8, .2, .9)
  o <- c(.1, -.3, 0, .2)
  rows <- bt_latent_gaussian(bt_design(~ 1, data.frame(y)), y, "student", offset = o)
  eta <- o + .25
  g <- c(1, 2, 1, 2)
  term <- list(Z = matrix(c(1, -.8, .4, 1)), loadings = array(.45, c(1, 1, 1)))
  out <- bt_group_loglik(rows, matrix(eta), g, list(term), sd = 1.6, shape = 4)
  expected <- vapply(1:2, function(j) {
    joint <- function(z) {
      residual <- y - eta - drop(term$Z) * .45 * z
      stats::dnorm(z) * prod(stats::dt(residual[g == j] / 1.6, 4) / 1.6)
    }
    log(stats::integrate(Vectorize(joint), -Inf, Inf, rel.tol = 1e-11)$value)
  }, 0)
  expect_equal(drop(out$values), expected, tolerance = 1e-9)
})
