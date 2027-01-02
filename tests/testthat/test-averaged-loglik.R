# Log density of y ~ N(mean, V)
.normal_log_density <- function(r, V) {
  R <- chol(V)
  -sum(log(diag(R))) - .5 * (length(r) * log(2 * pi) + sum(backsolve(R, r, transpose = TRUE)^2))
}

.normal_rows <- function(y, sd, W) function(z, draw) {
  x <- 0
  for (j in seq_len(ncol(z))) x <- x + matrix(W[draw, , j], length(draw)) * z[, j]
  matrix(vapply(seq_along(y), function(i) dnorm(y[i], x[, i], sd[i], log = TRUE), numeric(length(draw))), length(draw))
}

test_that("normal likelihoods have closed-form averages", {
  y <- c(.31, .12, .45, -.2, .9)
  sd <- c(.1, .3, .2, .15, .25)
  scale <- matrix(rep(y / sd, each = 3), 3)
  # One effect, zero in the last draw, with and without each row
  W <- array(outer(c(.2, 3, 0), c(1, 1, -.5, 1, 2)), c(3, 5, 1))
  rows <- .normal_rows(y, sd, W)
  loadings <- sweep(W, 2, sd, "/")
  out <- bt_averaged_loglik(function(z, draw) {
    l <- rows(z, draw)
    cbind(rowSums(l), rowSums(l) - l)
  }, scale, loadings[, , 1])
  for (d in 1:3) {
    V <- diag(sd^2) + tcrossprod(W[d, , 1])
    expect_lt(abs(out$values[d, 1] - .normal_log_density(y, V)), 1e-8)
    for (i in 1:5) expect_lt(abs(out$values[d, i + 1] - .normal_log_density(y[-i], V[-i, -i])), 1e-8)
  }
  expect_identical(range(out$error), c(0, 0))

  # Nested effects: a study with three labs has three directions, and one lab only in the last draw.
  lab <- c(1, 1, 2, 3, 3)
  W <- array(0, c(3, 5, 4))
  W[, , 1] <- c(.2, .5, .3)
  for (l in 1:3) W[, , 1 + l] <- outer(c(.1, .8, 0), (lab == l) + 0)
  rows <- .normal_rows(y, sd, W)
  set.seed(1)
  state <- .Random.seed
  out <- bt_averaged_loglik(function(z, draw) rowSums(rows(z, draw)), scale, sweep(W, 2, sd, "/"))
  expect_identical(.Random.seed, state)
  expected <- vapply(1:3, function(d) .normal_log_density(y, diag(sd^2) + tcrossprod(W[d, , ])), 0)
  expect_lt(max(abs(out$values - expected)), 1e-3)
  expect_lt(max(out$error), 1e-3)
})

test_that("selected likelihoods agree with adaptive integration", {
  y <- c(.31, .12, .45)
  sd <- c(.01, .3, .2)
  omega <- c(.3, .05)
  effect <- c(.25, .6)
  row <- function(i, x, draw) {
    dnorm(y[i], x, sd[i], log = TRUE) - log(omega[draw] + (1 - omega[draw]) * pnorm(x / sd[i] - 1.96))
  }
  rows <- function(x, draw) matrix(vapply(1:3, function(i) row(i, x[, i], draw), numeric(nrow(x))), nrow(x))
  # Without the precise first row the average of its tail needs its small SD.
  out <- bt_averaged_loglik(function(z, draw) {
    l <- rows(matrix(effect[draw] * z[, 1], length(draw), 3), draw)
    cbind(rowSums(l), rowSums(l[, -1, drop = FALSE]), rowSums(l[, -1, drop = FALSE]) + pnorm(y[1], effect[draw] * z[, 1], sd[1], log.p = TRUE))
  }, matrix(rep(y / sd, each = 2), 2), outer(effect, 1 / sd))$values
  for (d in 1:2) {
    exact <- function(f) {
      at <- sort(c(seq(-9, 9, .5), y[1] / effect[d] + sd[1] / effect[d] * seq(-8, 8, .5)))
      log(sum(vapply(seq_along(at[-1]), function(k) integrate(f, at[k], at[k + 1], rel.tol = 1e-10)$value, 0)))
    }
    L <- function(i, z) exp(row(i, effect[d] * z, d))
    expect_lt(abs(out[d, 1] - exact(function(z) dnorm(z) * L(1, z) * L(2, z) * L(3, z))), 1e-4)
    expect_lt(abs(out[d, 2] - exact(function(z) dnorm(z) * L(2, z) * L(3, z))), 1e-4)
    expect_lt(abs(out[d, 3] - exact(function(z) dnorm(z) * L(2, z) * L(3, z) * pnorm(y[1], effect[d] * z, sd[1]))), 1e-4)
  }
  # Two correlated effects on a grid
  W <- array(0, c(2, 3, 2))
  W[, , 1] <- effect
  W[, 2:3, 2] <- c(.4, .2)
  sd[1] <- .1
  out <- bt_averaged_loglik(function(z, draw) {
    rowSums(rows(matrix(W[draw, , 1], length(draw)) * z[, 1] + matrix(W[draw, , 2], length(draw)) * z[, 2], draw))
  }, matrix(rep(y / sd, each = 2), 2), sweep(W, 2, sd, "/"))
  z <- as.matrix(expand.grid(seq(-8, 8, .02), seq(-8, 8, .02)))
  for (d in 1:2) {
    l <- rowSums(rows(tcrossprod(z, W[d, , ]), rep(d, nrow(z)))) - .5 * rowSums(z^2)
    expect_lt(abs(out$values[d, 1] - (max(l) + log(sum(exp(l - max(l))) * .02^2 / (2 * pi)))), .03)
  }
  expect_lt(max(out$error), .05)
})

test_that("likelihoods without some rows can be much wider", {
  # Without its two precise rows the likelihood covers directions that the other rows hardly restrict.
  y <- c(1.2, -.8, .1, .4)
  sd <- c(.1, .1, .5, .5)
  W <- array(c(1, 0, .7, 0, 0, 1, 0, .7), c(4, 2))
  W <- aperm(array(c(W, W / 2), c(4, 2, 2)), c(3, 1, 2))
  rows <- .normal_rows(y, sd, W)
  likelihood <- function(z, draw) {
    l <- rows(z, draw)
    cbind(rowSums(l), rowSums(l[, 3:4, drop = FALSE]))
  }
  scale <- matrix(rep(y / sd, each = 2), 2)
  for (weights in list(NULL, cbind(1, c(0, 0, 1, 1)))) {
    out <- bt_averaged_loglik(likelihood, scale, sweep(W, 2, sd, "/"), weights)
    for (d in 1:2) for (s in 1:2) {
      use <- if (s == 1) 1:4 else 3:4
      V <- diag(sd[use]^2) + tcrossprod(W[d, use, ])
      expect_lt(abs(out$values[d, s] - .normal_log_density(y[use], V)), .04)
    }
  }
  expect_lt(max(out$error), .05)
})

test_that("draws can differ in the directions of their effects", {
  # The first row adds a direction in the first draw only, the last row in the second draw only.
  y <- c(.5, -.3, .8)
  W <- array(0, c(2, 3, 2))
  W[1, , ] <- cbind(c(1, 0, 0), c(0, 1, 0))
  W[2, , ] <- cbind(c(0, 1, 1), c(0, 0, 2))
  average <- function(W) bt_averaged_loglik(function(z, draw) rowSums(.normal_rows(y, rep(1, 3), W)(z, draw)), matrix(y, dim(W)[1], 3, byrow = TRUE), W)$values
  expected <- vapply(1:2, function(d) .normal_log_density(y, diag(3) + tcrossprod(W[d, , ])), 0)
  expect_lt(max(abs(average(W) - expected)), .01)
  for (d in 1:2) expect_lt(abs(average(W[d, , , drop = FALSE]) - expected[d]), .01)
  # More draws than one part has
  many <- average(W[rep(1:2, 2501), , , drop = FALSE])
  expect_lt(max(abs(many - expected)), .03)
})

test_that("rows without effects and invalid inputs", {
  flat <- bt_averaged_loglik(function(z, draw) draw + 0, matrix(0, 2, 1), array(0, c(2, 1, 3)))
  expect_identical(flat$values, matrix(c(1, 2)))
  none <- bt_averaged_loglik(function(z, draw) cbind(0 * draw), matrix(0, 2, 0), matrix(0, 2, 0))
  expect_lt(max(abs(none$values)), 1e-8)
  expect_error(bt_averaged_loglik(function(z, draw) NA, matrix(0, 1, 1), matrix(1)), "without missing", class = "bt_invalid_model")
  expect_error(bt_averaged_loglik(function(z, draw) 0, matrix(0, 1, 1), matrix(1, 1, 2)), "loadings", class = "bt_invalid_model")
  expect_error(bt_averaged_loglik(function(z, draw) 1:2, matrix(0, 4, 1), matrix(1, 4, 1)), "one row of values", class = "bt_invalid_model")
  expect_error(bt_averaged_loglik(function(z, draw) numeric(), matrix(0, 4, 1), matrix(1, 4, 1)), "one row of values", class = "bt_invalid_model")
  expect_error(bt_averaged_loglik(function(z, draw) 0 * draw, matrix(0, 4, 1), matrix(1, 4, 1), cbind(1, 0)), "number of columns", class = "bt_invalid_model")
})

test_that("a likelihood that is zero at all nodes has a zero average", {
  # The second column is a part of a moment. No effects, one effect and two effects that change the means
  for (loadings in list(array(0, c(3, 2, 2)), matrix(1, 3, 2), array(rep(c(1, 0, .5, 1), each = 3), c(3, 2, 2)))) {
    out <- bt_averaged_loglik(function(z, draw) cbind(-.5 * rowSums(z^2), -Inf), matrix(.3, 3, 2), loadings)
    expect_true(all(out$values[, 2] == -Inf) && all(is.finite(out$values[, 1])) && all(is.finite(out$error)))
  }
  # zero only at the first node. The loading gives a step that resolves this likelihood.
  expect_equal(bt_averaged_loglik(function(z, draw) -1 / z[, 1]^2, matrix(0), matrix(6))$values[1], -sqrt(2), tolerance = 1e-6)
})

test_that("averages over four effects have little bias with strong publication weights", {
  # Four independent cell means, so that the average is a product of integrals over one effect.
  set.seed(1)
  cell <- rep(1:4, each = 10)
  se <- stats::runif(40, .09, .15)
  cut <- se * stats::qnorm(.95)
  sd <- sqrt(se^2 + .05^2)
  loadings <- .24 * diag(4)[cell, ]
  y <- stats::rnorm(40, .1 + drop(loadings %*% stats::rnorm(4)), sd)
  hidden <- which(y < cut & stats::runif(40) > .05)
  y[hidden] <- cut[hidden] + stats::rexp(length(hidden), 20)
  row <- function(mean, i) {
    stats::dnorm(y[i], mean, sd[i], log = TRUE) + log(ifelse(y[i] > cut[i], 1, .05)) - log(.05 + .95 * stats::pnorm(mean - cut[i], sd = sd[i]))
  }
  z <- seq(-10, 10, .005)
  exact <- sum(vapply(1:4, function(k) {
    l <- rowSums(vapply(which(cell == k), function(i) row(.1 + .24 * z, i), z)) + stats::dnorm(z, log = TRUE)
    max(l) + log(sum(exp(l - max(l))) * .005)
  }, 0))
  out <- bt_averaged_loglik(function(z, draw) {
    mean <- .1 + tcrossprod(z, loadings)
    rowSums(vapply(1:40, function(i) row(mean[, i], i), numeric(length(draw))))
  }, matrix((y - .1) / sd, 60, 40, byrow = TRUE), array(rep(loadings / sd, each = 60), c(60, 40, 4)))
  expect_lt(abs(mean(out$values) - exact), .006)
  expect_lt(sqrt(mean((out$values - exact)^2)), .03)
})
