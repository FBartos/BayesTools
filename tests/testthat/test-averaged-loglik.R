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
  expect_lt(max(out$error), .005)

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
  expect_lt(max(out$error), .005)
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
  # Likelihoods without a column of weights use the law of the first one.
  three <- bt_averaged_loglik(function(z, draw) cbind(0 * draw, 1, 2), matrix(0, 4, 2), aperm(array(diag(2), c(2, 2, 4)), c(3, 1, 2)), cbind(1, c(1, 0)))
  expect_lt(max(abs(three$values - rep(0:2, each = 4))), .03)
  expect_error(bt_averaged_loglik(function(z, draw) if (z[1] > 0) cbind(0 * draw, 0) else 0 * draw, matrix(0, 4, 1), matrix(1, 4, 1)), "number of columns", class = "bt_invalid_model")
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
    rowSums(matrix(vapply(1:40, function(i) row(mean[, i], i), numeric(length(draw))), length(draw)))
  }, matrix((y - .1) / sd, 60, 40, byrow = TRUE), array(rep(loadings / sd, each = 60), c(60, 40, 4)))
  expect_lt(abs(mean(out$values) - exact), .006)
  expect_lt(sqrt(mean((out$values - exact)^2)), .03)
})

test_that("averages over many effects follow the publication weights", {
  # A common effect and one effect for each of 30 groups with three rows. Nested integrals over one effect give the reference.
  set.seed(3)
  groups <- 30L
  group <- rep(seq_len(groups), each = 3L)
  k <- length(group)
  se <- stats::runif(k, .08, .2)
  cut <- se * stats::qnorm(.95)
  sd <- sqrt(se^2 + .05^2)
  y <- .1 + .15 * stats::rnorm(1) + .25 * stats::rnorm(groups)[group] + stats::rnorm(k, 0, sd)
  hidden <- which(y < cut & stats::runif(k) > .05)
  y[hidden] <- cut[hidden] + stats::rexp(length(hidden), 15)
  rows <- function(mean) {
    each <- rep(seq_len(k), each = nrow(mean))
    matrix(-log(.05 + .95 * stats::pnorm((mean - cut[each]) / sd[each])), nrow(mean))
  }
  normal <- function(mean) matrix(stats::dnorm(rep(y, each = nrow(mean)), mean, rep(sd, each = nrow(mean)), log = TRUE), nrow(mean))
  z <- seq(-8, 8, .1)
  log_sum <- function(l) max(l) + log(sum(exp(l - max(l))) * .1)
  exact <- log_sum(stats::dnorm(z, log = TRUE) + vapply(z, function(a) {
    l <- .1 + .15 * a + .25 * matrix(z, length(z), k)
    l <- rows(l) + normal(l)
    sum(vapply(seq_len(groups), function(g) log_sum(rowSums(l[, group == g]) + stats::dnorm(z, log = TRUE)), 0))
  }, 0))
  W <- cbind(.15, .25 * diag(groups)[group, ])
  n <- 40L
  loadings <- array(rep(W, each = n), c(n, k, groups + 1L))
  residual <- matrix((y - .1) / sd, n, k, byrow = TRUE)
  scaled <- array(rep(W / sd, each = n), dim(loadings))
  calls <- 0
  law <- bt_effect_law(function(mean, step) {
    calls <<- calls + 1
    rows(.1 + mean + step)
  }, loadings, residual, scaled)
  expect_lte(calls, 50)
  expect_identical(dim(law$loadings), c(n, 2L * (groups + 1L), groups + 1L))
  nodes <- 0
  out <- bt_averaged_loglik(function(z, draw) {
    nodes <<- nodes + length(draw)
    mean <- .1 + tcrossprod(z, W)
    rowSums(rows(mean) + normal(mean))
  }, law$residual, law$loadings, law$weights, law$search)
  expect_lt(abs(mean(out$values) - exact), .015)
  expect_lt(sqrt(mean((out$values - exact)^2)), .04)
  expect_lt(nodes / n, 1000)
})

test_that("the normal law of effects needs no normal part and has the moments of the likelihood", {
  # Counts of independent groups, so that one-dimensional integrals give the moments
  y <- c(0, 3, 9)
  size <- .8
  loadings <- array(rep(size * diag(3), each = 2), c(2, 3, 3))
  law <- bt_effect_law(function(mean, step) matrix(y, 2, 3, byrow = TRUE) * step - exp(mean + step), loadings)
  rows <- law$loadings[1, , ] * law$weights
  P <- diag(3) + crossprod(rows)
  center <- solve(P, crossprod(rows, law$residual[1, ]))
  z <- seq(-8, 8, .01)
  for (j in 1:3) {
    weight <- stats::dnorm(z) * stats::dpois(y[j], exp(size * z))
    mean <- sum(z * weight) / sum(weight)
    expect_equal(center[j], mean, tolerance = .01)
    expect_equal(solve(P)[j, j], sum((z - mean)^2 * weight) / sum(weight), tolerance = .02)
  }
  # A likelihood that is wider than the prior can only shrink its terms.
  wide <- bt_effect_law(function(mean, step) .6 * (mean + step)^2, array(1, c(2, 1, 2)))
  expect_true(all(is.finite(unlist(wide))))
  # Effects without any row
  none <- bt_effect_law(function(mean, step) 0 * step, array(0, c(2, 1, 2)))
  expect_identical(none, list(residual = matrix(0, 2, 4), loadings = array(0, c(2, 4, 2)), weights = c(1, 1, 0, 0), search = FALSE))
  expect_error(bt_effect_law(1, loadings), "function", class = "bt_invalid_model")
  expect_error(bt_effect_law(function(mean, step) step, matrix(1)), "array", class = "bt_invalid_model")
  expect_error(bt_effect_law(function(mean, step) step, loadings, matrix(0, 2, 1)), "together", class = "bt_invalid_model")
  expect_error(bt_effect_law(function(mean, step) 1, loadings), "matrix of draws by rows", class = "bt_invalid_model")
})

test_that("effects that change a likelihood only together are averaged, in any units", {
  # The likelihood is flat along each effect at the mean, so that its normal approximation does not depend on them.
  n <- 200L
  loadings <- array(rep(diag(2), each = n), c(n, 2, 2))
  likelihood <- function(x) stats::dnorm(x[, 1] * x[, 2], sd = .5, log = TRUE)
  law <- bt_effect_law(function(mean, step) {
    cbind(likelihood(cbind(mean[, 1] + step[, 1], mean[, 2])), likelihood(cbind(mean[, 1], mean[, 2] + step[, 2])))
  }, loadings)
  out <- bt_averaged_loglik(function(z, draw) likelihood(z), law$residual, law$loadings, law$weights, law$search)
  # x y given x is normal
  exact <- log(stats::integrate(function(x) stats::dnorm(x) * stats::dnorm(0, 0, sqrt(.25 + x^2)), -Inf, Inf, rel.tol = 1e-10)$value)
  expect_lt(abs(mean(out$values) - exact), .005)
  expect_gt(min(out$error), 0)

  y <- c(1, -1)
  average <- function(unit) {
    law <- bt_effect_law(function(mean, step) stats::plogis(rep(y, each = n) * (mean + step) / unit, log.p = TRUE), loadings * unit)
    bt_averaged_loglik(function(z, draw) rowSums(stats::plogis(rep(y, each = n) * z, log.p = TRUE)), law$residual, law$loadings, law$weights, law$search)$values
  }
  expect_equal(average(1e-7), average(1), tolerance = 1e-8)
  expect_equal(mean(average(1)), 2 * log(.5), tolerance = 1e-4)

  # A single effect keeps the resolution of the normal part, whose rows have the power zero.
  sharp <- bt_effect_law(function(mean, step) 0 * step, array(.3, c(1, 1, 1)), matrix(0), array(15, c(1, 1, 1)), 0)
  value <- bt_averaged_loglik(function(z, draw) -log1p(-.95 * stats::pnorm(5 - 15 * z[, 1])), sharp$residual, sharp$loadings, sharp$weights)$values
  expect_equal(drop(value), log(stats::integrate(function(z) stats::dnorm(z) / (1 - .95 * stats::pnorm(5 - 15 * z)), -10, 10, rel.tol = 1e-10)$value), tolerance = 1e-6)
  # Loadings of very different sizes
  for (A in c(1e6, 1e11, 1e13, 1e14)) {
    W <- rbind(c(A, 0), c(A, .9))
    both <- bt_averaged_loglik(function(z, draw) rowSums(stats::dnorm(c(0, 0) - z %*% t(W), log = TRUE)), matrix(0, 1, 2), array(W, c(1, 2, 2)))$values
    expect_equal(drop(both), -log(2 * pi) - .5 * (log1p(2 * A^2) + log1p(.81 * (1 + A^2) / (1 + 2 * A^2))), tolerance = 1e-5)
  }
})

test_that("one effect gets smaller steps until its average is accurate", {
  # Two effects with one sum of SD 8 and a transition that the normal approximation does not show
  design <- matrix(c(4.8, 6.4), 1)
  f <- bt_effect_loglik(1, "probit", matrix(-1), design)
  law <- bt_effect_law(function(mean, step) matrix(stats::pnorm(-1 + mean + step, log.p = TRUE), 1), array(design, c(1, 1, 2)))
  value <- bt_averaged_loglik(f, law$residual, law$loadings, law$weights, law$search)
  expect_equal(drop(value$values), stats::pnorm(-1 / sqrt(65), log.p = TRUE), tolerance = 1e-6)
  expect_lt(value$error, .01)
  # Two narrow peaks. The even and the odd nodes of the first step miss them by the same factor.
  for (case in list(c(2, .3), c(4, .1), c(2.9, .05))) {
    y <- c(-1, 1) * case[1]
    sigma <- case[2]
    ratio <- function(mean, step) stats::dt((matrix(y, 1) - mean - step) / sigma, 3, log = TRUE)
    exact <- log(2 * sum(vapply(list(c(0, y[2]), c(y[2], Inf)), function(at) {
      stats::integrate(function(z) stats::dnorm(z) * stats::dt((y[1] - z) / sigma, 3) * stats::dt((y[2] - z) / sigma, 3) / sigma^2, at[1], at[2], rel.tol = 1e-10, abs.tol = 0)$value
    }, 0)))
    # Two effects that change all locations alike are one effect.
    law  <- bt_effect_law(ratio, array(rep(c(.6, .8), each = 2), c(1, 2, 2)))
    both <- bt_effect_loglik(y, "student", matrix(0, 2, 1), matrix(c(.6, .8), 2, 2, byrow = TRUE), parameters = list(sigma = sigma, nu = 3))
    expect_lt(abs(bt_averaged_loglik(both, law$residual, law$loadings, law$weights, law$search)$values - exact), .005)
    student <- bt_effect_loglik(y, "student", matrix(0, 2, 1), matrix(1, 2), parameters = list(sigma = sigma, nu = 3))
    for (known in c(FALSE, TRUE)) {
      # the scale of the observations as rows without a power
      normal <- if (known) list(matrix(0, 1, 2), array(1 / sigma, c(1, 2, 1)), c(0, 0))
      law <- bt_effect_law(ratio, array(1, c(1, 2, 1)), normal[[1]], normal[[2]], normal[[3]])
      expect_lt(abs(bt_averaged_loglik(student, law$residual, law$loadings, law$weights, law$search)$values - exact), .005)
    }
  }
  # A likelihood that is zero for one sign, and one that is zero everywhere
  value <- bt_averaged_loglik(function(z, draw) cbind(log(z[, 1] > .1234), -Inf), matrix(0), matrix(1))
  expect_lt(abs(value$values[1] - stats::pnorm(-.1234, log.p = TRUE)), .01)
  expect_identical(value$values[2], -Inf)
  expect_identical(value$error[2], 0)
})

test_that("second peaks of one effect are found in any units and for any mixture of draws", {
  # Student-t observations at two places, with the scale of the observations, without it, and with a normal observation
  reference <- function(y, sigma, normal) {
    z <- seq(-12, 12, by = sigma / 40)
    value <- stats::dnorm(z, log = TRUE) + if (is.null(normal)) 0 else stats::dnorm(z, 0, normal, log = TRUE)
    for (x in y) value <- value + stats::dt((x - z) / sigma, 3, log = TRUE) - log(sigma)
    max(value) + log(sum(exp(value - max(value))) * sigma / 40)
  }
  check <- function(y, sigma, scale = 1, known = FALSE, normal = NULL) {
    k <- length(y)
    density <- function(x) stats::dt((matrix(scale * y, nrow(x), k, byrow = TRUE) - x) / (scale * sigma), 3, log = TRUE) - log(scale * sigma)
    rows <- c(if (known) rep(1 / sigma, k), if (!is.null(normal)) 1 / normal)
    law <- bt_effect_law(function(mean, step) density(mean + step), array(scale, c(1, k, 1)), if (length(rows)) matrix(0, 1, length(rows)),
                         if (length(rows)) array(rows, c(1, length(rows), 1)), if (length(rows)) c(if (known) rep(0, k), if (!is.null(normal)) 1))
    value <- bt_averaged_loglik(function(z, draw) rowSums(density(scale * matrix(z, nrow(z), k))) + if (is.null(normal)) 0 else stats::dnorm(z[, 1], 0, normal, log = TRUE),
                                law$residual, law$loadings, law$weights, law$search)
    expect_lt(abs(value$values - reference(y, sigma, normal) + k * log(scale)), 1e-4)
  }
  check(c(-2, 2.1), .1, known = TRUE)
  check(rep(c(-1, 1.3), each = 3), .05, known = TRUE)
  check(c(-2.5, 2.5), .05)
  check(c(-2.35, 2.35), .1, normal = 1)
  check(c(-4.8, 4.8), .05, normal = 10)
  for (scale in c(1, 1000, 1e5)) check(c(-1, 1), 1, scale)

  # One draw with two directions changes nothing for the others.
  n <- 20L
  loadings <- array(rep(c(.6, .8), each = 2 * n), c(n, 2, 2))
  average <- function(loadings) {
    density <- function(x) stats::dt((rep(c(-4, 4), each = nrow(x)) - x) / .1, 3, log = TRUE)
    law <- bt_effect_law(function(mean, step) density(mean + step), loadings, matrix(0, n, 2), loadings / .1, c(0, 0))
    bt_averaged_loglik(function(z, draw) rowSums(density(matrix(loadings[draw, , 1] * z[, 1] + loadings[draw, , 2] * z[, 2], ncol = 2))), law$residual, law$loadings, law$weights, law$search)$values
  }
  one <- average(loadings)
  loadings[n, 2, 2] <- -.8
  two <- average(loadings)
  expect_identical(two[-n], one[-n])
  expect_lt(abs(one[1] + 2 * log(10) - reference(c(-4, 4), .1, NULL)), 1e-4)
})

test_that("no direction is dropped because it is small", {
  for (size in c(1, 1e8, 1e15)) {
    rows <- rbind(c(size, 0), c(size, .9))
    # the first observation, and the second given the first
    exact <- stats::dnorm(.3, 0, sqrt(1 + size^2), log = TRUE) + stats::dnorm(.8, .3 * size^2 / (1 + size^2), sqrt(1 + .81 + size^2 / (1 + size^2)), log = TRUE)
    out <- bt_averaged_loglik(function(z, draw) stats::dnorm(.3, size * z[, 1], log = TRUE) + stats::dnorm(.8, size * z[, 1] + .9 * z[, 2], log = TRUE),
                              matrix(c(.3, .8), 1), array(rows, c(1, 2, 2)))
    expect_lt(abs(out$values - exact), .002)
  }
  # equal and proportional rows with rounding errors
  basis <- .effect_basis(list(array(outer(c(.1, .2, .3, .7), c(.3, .1, .7)), c(1, 4, 3))))
  expect_length(basis, 1L)
})

test_that("a rare joint region of several effects is not missed", {
  # A publication is unlikely only if all four effects are low. The exact average is a geometric series.
  z <- seq(-10, 10, by = .005)
  below <- function(x) stats::pnorm((qnorm(.95) * .02 - .1 - x) / .02)
  exact <- log(sum(.84^(0:400) * vapply(0:400, function(j) sum(stats::dnorm(z) * .005 * below(.2 * z)^j), 0)^4))
  n <- 600L
  loadings <- array(rep(diag(4), each = n), c(n, 4, 4))
  law <- bt_effect_law(function(mean, step) {
    value <- step
    for (i in 1:4) value[, i] <- -log1p(-.84 * below(mean[, i] + step[, i]) * apply(below(mean[, -i]), 1, prod))
    value
  }, .2 * loadings, matrix(0, n, 4), 10 * loadings, rep(0, 4))
  value <- bt_averaged_loglik(function(z, draw) -log1p(-.84 * apply(below(.2 * z), 1, prod)), law$residual, law$loadings, law$weights, law$search)
  expect_lt(abs(mean(value$values) - exact), .003)
  expect_lt(mean(abs(value$values - exact) > .05), .01)

  # Other data narrow the law of each effect, which stays wide for the estimates of the publication.
  informed <- function(mean, step) {
    value <- step
    for (i in 1:4) value[, i] <- -log1p(-.95 * below(mean[, i] + step[, i]) * apply(below(mean[, -i]), 1, prod))
    value
  }
  rows <- array(0, c(n, 8, 4))
  rows[, 1:4, ] <- 10 * loadings
  rows[, 5:8, ] <- 1.4 * loadings
  law <- bt_effect_law(informed, .2 * loadings, matrix(0, n, 8), rows, rep(0:1, each = 4))
  value <- bt_averaged_loglik(function(z, draw) {
    rowSums(stats::dnorm(1.4 * z, log = TRUE)) - log1p(-.95 * apply(below(.2 * z), 1, prod))
  }, law$residual, law$loadings, law$weights, law$search)
  exact <- log(sum(.95^(0:800) * vapply(0:800, function(j) sum(stats::dnorm(z) * stats::dnorm(1.4 * z) * .005 * below(.2 * z)^j), 0)^4))
  expect_lt(abs(mean(value$values) - exact), .003)
  expect_lt(mean(abs(value$values - exact) > .05), .01)

  # A region that is 100 or 1000 times less published needs its own law.
  some <- seq_len(200L)
  for (size in c(.99, .999)) {
    joint <- function(mean, step) {
      value <- step
      for (i in 1:4) value[, i] <- -log1p(-size * below(mean[, i] + step[, i]) * apply(below(mean[, -i]), 1, prod))
      value
    }
    region <- function(mean, step) .1 * (1 / (1 - size) - 1) * log(below(mean + step))
    law <- bt_effect_law(list(joint, region), .2 * loadings[some, , ], matrix(0, 200, 8), rows[some, , ], rep(0:1, each = 4))
    expect_identical(ncol(law$weights), 2L)
    value <- bt_averaged_loglik(function(z, draw) {
      rowSums(stats::dnorm(1.4 * z, log = TRUE)) - log1p(-size * apply(below(.2 * z), 1, prod))
    }, law$residual, law$loadings, law$weights, law$search)
    grid  <- seq(-8, 8, by = .02)
    term  <- stats::dnorm(grid) * stats::dnorm(1.4 * grid) * .02
    factor <- below(.2 * grid)
    total <- 0
    for (j in 0:ceiling(log(1e-9) / log(size))) {
      total <- total + size^j * sum(term)^4
      term  <- term * factor
    }
    exact <- log(total)
    expect_lt(abs(mean(value$values) - exact), .002)
    expect_lt(max(abs(value$values - exact)), .05)
  }
  expect_error(bt_effect_law(list(joint, 1), .2 * loadings), "'ratio'", class = "bt_invalid_model")
})

test_that("separate peaks of Student observations are found", {
  density <- function(y, x, sd, df) rowSums(vapply(y, function(value) stats::dt((value - x) / sd, df, log = TRUE) - log(sd), 0 * x))
  # One effect, in both directions: peaks that are narrow, far away and close to each other
  cases <- list(list(rep(c(-1, 1.05), each = 15), .02, 3), list(rep(c(-2, 2.1), each = 6), .01, 3), list(rep(c(-6.8, 7), each = 6), .1, 3), list(rep(c(-.9, 1.1), each = 20), .2, 4))
  for (case in cases) for (sign in c(-1, 1)) {
    y <- case[[1]]
    own <- function(x) density(y, x, case[[2]], case[[3]])
    law <- bt_effect_law(function(mean, step) own(mean[, 1] + step[, 1]) |> matrix(ncol = 1), array(sign, c(2, 1, 1)),
                         matrix(0, 2, 1), array(sign / case[[2]], c(2, 1, 1)), 0)
    value <- bt_averaged_loglik(function(z, draw) own(sign * z[, 1]), law$residual, law$loadings, law$weights, law$search)$values
    grid  <- seq(-9, 9, by = case[[2]] / 20)
    term  <- own(grid) + stats::dnorm(grid, log = TRUE)
    exact <- max(term) + log(sum(exp(term - max(term))) * case[[2]] / 20)
    expect_lt(max(abs(value - exact)), 1e-4)
  }

  # Two effects with two peaks each. The likelihood is a product, so the average is a sum.
  y <- list(rep(c(-1.5, 1.6), each = 5), rep(c(-1, 1.3), each = 4))
  each <- function(x) cbind(density(y[[1]], x[, 1], .2, 3), density(y[[2]], x[, 2], .2, 3))
  grid  <- seq(-9, 9, by = .005)
  exact <- sum(log(colSums(exp(each(cbind(grid, grid))) * stats::dnorm(grid) * .005)))
  draws <- 100L
  law <- bt_effect_law(function(mean, step) each(mean + step), aperm(array(diag(2), c(2, 2, draws)), c(3, 1, 2)),
                       matrix(0, draws, 2), aperm(array(diag(2) / .2, c(2, 2, draws)), c(3, 1, 2)), c(0, 0))
  expect_true(law$search)
  value <- bt_averaged_loglik(function(z, draw) rowSums(each(z)), law$residual, law$loadings, law$weights, law$search)$values
  expect_lt(max(abs(value - exact)), .1)
  expect_lt(abs(mean(value) - exact), .01)

  # A log-concave likelihood of several effects needs no search.
  count <- function(mean, step) matrix(stats::dpois(3, exp(mean + step), log = TRUE), nrow(mean))
  expect_false(bt_effect_law(count, array(diag(2), c(1, 2, 2)))$search)
})

test_that("the normal law recovers from a mean far from the likelihood", {
  # SDs of six groups with 20 observations each, whose likelihoods are steep for too small values
  set.seed(5)
  group <- rep(1:6, each = 20)
  squares <- 20 * exp(c(-3, -1.5, 0, 0, 1, 2))[group]^2 * stats::rchisq(120, 1) / 20
  ratio <- function(mean, step) -(mean + step) - .5 * rep(squares, each = nrow(mean)) * exp(-2 * (mean + step))
  law <- bt_effect_law(ratio, array(2.1 * outer(group, 1:6, `==`), c(1, 120, 6)))
  own <- matrix(law$loadings[1, , ], ncol = 6) * law$weights
  P <- crossprod(own) + diag(6)
  center <- 2.1 * solve(P, crossprod(own, law$residual[1, ]))
  expect_equal(drop(center), log(tapply(squares, group, mean)) / 2, tolerance = .15, ignore_attr = TRUE)
  expect_equal(2.1 * sqrt(diag(solve(P))), rep(1 / sqrt(40), 6), tolerance = .1)
  # Counts far above the mean, whose likelihood is nearly flat there, and successes that saturate
  for (case in list(list(y = 50, size = NULL, family = "poisson"), list(y = 100, size = NULL, family = "poisson"), list(y = 10, size = rep(10, 10), family = "logit"))) {
    y <- rep(c(case$y, if (case$family == "poisson") 1 else 0), each = 5)
    center <- if (case$family == "poisson") 0 else -4
    density <- function(x, y) if (case$family == "poisson") stats::dpois(y, exp(x), log = TRUE) else stats::dbinom(y, 10, stats::plogis(x), log = TRUE)
    exact <- sum(vapply(unique(y), function(y) {
      value <- stats::dnorm(grid <- seq(-10, 10, by = .002), log = TRUE) + 5 * density(center + 1.5 * grid, y)
      max(value) + log(sum(exp(value - max(value))) * .002)
    }, 0))
    design <- 1.5 * outer(y, unique(y), `==`)
    single <- bt_effect_loglik(y, case$family, matrix(center, 10, 1), diag(10), 1:10, size = case$size)
    joint  <- bt_effect_loglik(y, case$family, matrix(center, 10, 1), design, size = case$size)
    for (passes in 19:20) {
      law <- bt_effect_law(function(mean, step) single(mean + step), array(design, c(1, 10, 2)), passes = passes)
      expect_lt(abs(bt_averaged_loglik(joint, law$residual, law$loadings, law$weights, law$search)$values - exact), .02)
    }
  }
  expect_error(bt_effect_law(ratio, array(1, c(1, 120, 1)), passes = 1.5), "'passes'", class = "bt_invalid_model")
})

test_that("compiled likelihoods of several effects agree with the densities of the families", {
  set.seed(3)
  n <- 7L
  draws <- 3L
  center <- matrix(stats::rnorm(n * draws, 0, .5), n)
  design <- cbind(rep(1, n), stats::rnorm(n), c(0, 0, 1, 1, 0, 0, 0))
  part <- c(1, 1, 2, 2, 3, 3, 3)
  draw <- c(1, 3, 3, 2, 1)
  effects <- matrix(stats::rnorm(15), 5)
  count <- c(0, 2, 5, 1, 0, 3, 7)
  size <- c(3, 2, 9, 1, 4, 5, 7)
  positive <- stats::rgamma(n, 2)
  scale <- exp(stats::rnorm(draws, 0, .3))
  by_row <- matrix(exp(stats::rnorm(n * draws, 0, .3)), n)
  for (family in c("poisson", "gamma")) {
    expect_error(bt_effect_loglik(numeric(0), family, matrix(0, 0, 2), matrix(0, 0, 1)), class = "bt_invalid_model")
  }
  check <- function(y, family, density, parameters = list(), size = NULL) {
    f <- bt_effect_loglik(y, family, center, design, part, parameters, size)
    expected <- t(vapply(seq_along(draw), function(k) tapply(density(drop(center[, draw[k]] + design %*% effects[k, ]), draw[k]), part, sum), numeric(3)))
    expect_equal(f(effects, draw), unname(expected), tolerance = 1e-10, ignore_attr = TRUE)
    # large locations use the scalar code
    far <- effects * if (family == "student") 1e101 else 300
    if (family %in% c("logit", "student")) expect_equal(f(far, draw), t(vapply(seq_along(draw), function(k)
      tapply(density(drop(center[, draw[k]] + design %*% far[k, ]), draw[k]), part, sum), numeric(3))), tolerance = 1e-10, ignore_attr = TRUE)
  }
  check(count, "poisson", function(eta, s) stats::dpois(count, exp(eta), log = TRUE))
  check(count, "logit", function(eta, s) lchoose(size, count) + count * stats::plogis(eta, log.p = TRUE) + (size - count) * stats::plogis(-eta, log.p = TRUE), size = size)
  check(count, "probit", function(eta, s) stats::dbinom(count, size, stats::pnorm(eta), log = TRUE), size = size)
  check(count, "negbinomial", function(eta, s) stats::dnbinom(count, scale[s], mu = exp(eta), log = TRUE), list(shape = scale))
  check(count, "negbinomial", function(eta, s) stats::dnbinom(count, by_row[, s], mu = exp(eta), log = TRUE), list(shape = by_row))
  check(positive, "student", function(eta, s) stats::dt((positive - eta) / by_row[, s], 1 + scale[s], log = TRUE) - log(by_row[, s]), list(sigma = by_row, nu = 1 + scale))
  check(positive, "gamma", function(eta, s) stats::dgamma(positive, scale[s], scale[s] / exp(eta), log = TRUE), list(shape = scale))

  f <- bt_effect_loglik(count, "poisson", center, design)
  expect_identical(dim(f(effects, draw)), c(5L, 1L))
  expect_error(f(effects, 1:2), "one row per element of 'draw'", class = "bt_invalid_model")
  for (wrong in list(c(1, 2, 3, 4, 1), factor(draw), as.character(draw), draw + .5, c(draw[-1], NA))) expect_error(f(effects, wrong), "'draw'", class = "bt_invalid_model")
  expect_error(f(effects / 0, draw), "'effects'", class = "bt_invalid_model")
  expect_error(bt_effect_loglik(count, "poisson", center, design[-1, ]), "'design'", class = "bt_invalid_model")
  for (wrong in list(c(0, 1, 2, 2, 2, 2, 2), c(NA, part[-1]), c(Inf, part[-1]), part + .5)) {
    expect_error(bt_effect_loglik(count, "poisson", center, design, wrong), "'part'", class = "bt_invalid_model")
  }
  expect_error(bt_effect_loglik(-count, "poisson", center, design), "count", class = "bt_invalid_model")
})

test_that("normal rows with shared effects have the density and law of their covariance matrix", {
  set.seed(4)
  n <- 3L
  rows <- 5L
  residual <- matrix(stats::rnorm(n * rows), n)
  loadings <- array(stats::rnorm(n * rows * 2), c(n, rows, 2))
  draw <- c(3, 1, 1, 2)
  sd <- matrix(exp(stats::rnorm(length(draw) * rows, 0, .5)), length(draw))
  own <- c(4, 2)
  value <- bt_normal_effects(residual, loadings, own)(sd, draw)
  for (e in seq_along(draw)) {
    shared <- tcrossprod(loadings[draw[e], , ])
    V <- shared + diag(sd[e, ]^2)
    solved <- solve(V, cbind(residual[draw[e], ], shared[, own]))
    expect_equal(value$log_lik[e], -.5 * (rows * log(2 * pi) + as.numeric(determinant(V)$modulus) + sum(residual[draw[e], ] * solved[, 1])), tolerance = 1e-12)
    expect_equal(value$mean[e, ], drop(shared[own, ] %*% solved[, 1]), tolerance = 1e-12)
    expect_equal(value$variance[e, ], diag(shared[own, own] - shared[own, ] %*% solved[, -1]), tolerance = 1e-12)
  }
  # No effects
  none <- bt_normal_effects(residual, array(0, c(n, rows, 0L)))(sd, draw)
  expect_equal(none$log_lik, rowSums(stats::dnorm(residual[draw, ], 0, sd, log = TRUE)), tolerance = 1e-12)
  expect_identical(none$variance, 0 * sd)
  expect_error(bt_normal_effects(residual, loadings)(-sd, draw), "positive", class = "bt_invalid_model")
  expect_error(bt_normal_effects(residual, loadings)(sd, 1:3), "evaluations by rows", class = "bt_invalid_model")
  expect_error(bt_normal_effects(residual, loadings)(sd, draw + 1), "'draw'", class = "bt_invalid_model")
  expect_error(bt_normal_effects(residual, loadings, 6), "'rows'", class = "bt_invalid_model")
})

test_that("normal rows with a large common effect keep their precision", {
  # Sums of squares at the effect zero are 10^10 times larger than the result.
  e <- 1e5 + c(.1, -.2, .3)
  value <- bt_normal_effects(matrix(e, 1), array(1e5, c(1, 3, 1)))(matrix(1, 1, 3))$log_lik
  m <- mean(e)
  exact <- sum(stats::dnorm(e, m, log = TRUE)) + .5 * log(2 * pi / 3) + stats::dnorm(m, 0, sqrt(1e10 + 1 / 3), log = TRUE)
  expect_lt(abs(value - exact), 1e-4)
  expect_error(bt_normal_effects(matrix(e, 1), array(1e5, c(1, 3, 1)))(matrix(Inf, 1, 3)), "finite", class = "bt_invalid_model")
})

test_that("a peak far outside of the distribution of the effect is found", {
  grid <- seq(-15, 15, by = .002)
  for (case in list(c(-2, 7.5, .2), c(-1, 7.3, .17), c(-2, 8, .1))) {
    y <- c(case[1] + .8 * case[3] * seq(-1, 1, length.out = 6), case[2] + .8 * case[3] * seq(-1, 1, length.out = 8))
    likelihood <- function(z) rowSums(stats::dt(outer(-z, y, `+`) / case[3], 3, log = TRUE))
    value <- likelihood(grid) - .5 * grid^2
    exact <- max(value) + log(sum(exp(value - max(value))) * .002) - .5 * log(2 * pi)
    law <- bt_effect_law(function(mean, step) stats::dt((rep(y, each = nrow(mean)) - mean - step) / case[3], 3, log = TRUE) - stats::dt((rep(y, each = nrow(mean)) - mean) / case[3], 3, log = TRUE),
                         array(1, c(1, 14, 1)), matrix(0, 1, 1), array(1 / case[3], c(1, 1, 1)), 0)
    out <- bt_averaged_loglik(function(z, draw) likelihood(z[, 1]), law$residual, law$loadings, law$weights, law$search)
    expect_lt(abs(out$values - exact), 1e-4)
  }
})

test_that("a law that is wide or without nodes does not hide a narrow peak", {
  y <- rep(c(-.9, 1.1), each = 20) + .08 * seq(-1, 1, length.out = 20)
  n <- 100
  student <- function(z) rowSums(stats::dt(outer(-z, y, `+`) / .2, 3, log = TRUE) - log(.2))
  likelihood <- function(z, draw) student(z[, 1]) + stats::dnorm(0, z[, 2], .02, log = TRUE)
  grid  <- seq(-8, 8, by = .002)
  value <- student(grid) - .5 * grid^2
  exact <- max(value) + log(sum(exp(value - max(value))) * .002) - .5 * log(2 * pi) + stats::dnorm(0, 0, sqrt(1 + .02^2), log = TRUE)
  ratio <- function(mean, step) stats::dt((rep(y, each = nrow(mean)) - mean - step) / .2, 3, log = TRUE) - stats::dt((rep(y, each = nrow(mean)) - mean) / .2, 3, log = TRUE)
  loadings <- array(0, c(n, 40, 2))
  loadings[, , 1] <- 1
  rows <- array(0, c(n, 2, 2))
  rows[, 1, 2] <- 1 / .02
  rows[, 2, 1] <- 1 / .2
  law <- bt_effect_law(ratio, loadings, matrix(0, n, 2), rows, c(1, 0))
  expect_true(law$search)
  for (weights in list(law$weights, cbind(law$weights, 0))) {
    error <- bt_averaged_loglik(likelihood, law$residual, law$loadings, weights, law$search)$values - exact
    expect_lt(max(abs(error)), .05)
    expect_lt(abs(mean(error)), .005)
  }
})

test_that("normal effects with proportional loadings in many precise rows keep their accuracy", {
  set.seed(4)
  k <- 20000
  e <- 100 + .01 * stats::rnorm(k)
  both <- bt_normal_effects(matrix(e, 1), array(rep(c(100, 60), each = k), c(1, k, 2)), 1L)
  one  <- bt_normal_effects(matrix(e, 1), array(sqrt(100^2 + 60^2), c(1, k, 1)), 1L)
  for (sd in c(.01, .01001, .01005, .0101)) {
    a <- both(matrix(sd, 1, k))
    b <- one(matrix(sd, 1, k))
    expect_lt(abs(a$log_lik - b$log_lik), 1e-4)
    expect_equal(c(a$mean, a$variance), c(b$mean, b$variance), tolerance = 1e-6)
  }
})

test_that("the curvature of normal rows counts once against several rows that are not log-concave", {
  y <- rep(c(-1, .85), c(6, 8))
  n <- 50
  student <- function(x) stats::dt(x / .1, 3, log = TRUE) - log(.1)
  loadings <- array(0, c(n, 14, 2))
  loadings[, , 1] <- 1
  rows <- array(0, c(n, 4, 2))
  rows[, 1, 1] <- 1 / .3
  rows[, 2, 2] <- 1
  rows[, 3, 1] <- 1 / .1
  rows[, 4, 2] <- 1
  residual <- matrix(c(-1 / .3, 0, 0, 0), n, 4, byrow = TRUE)
  own <- rep(y, each = n)
  law <- bt_effect_law(function(mean, step) student(own - mean - step) - student(own - mean), loadings, residual, rows, c(1, 1, 0, 0))
  expect_true(law$search)
  out <- bt_averaged_loglik(function(z, draw) rowSums(student(outer(-z[, 1], y, `+`))) + stats::dnorm(-1, z[, 1], .3, log = TRUE) + stats::dnorm(0, z[, 2], log = TRUE),
                            law$residual, law$loadings, law$weights, law$search)$values
  grid  <- seq(-8, 8, by = .001)
  value <- rowSums(student(outer(-grid, y, `+`))) + stats::dnorm(-1, grid, .3, log = TRUE) + stats::dnorm(grid, log = TRUE)
  exact <- max(value) + log(sum(exp(value - max(value))) * .001) + stats::dnorm(0, 0, sqrt(2), log = TRUE)
  expect_lt(max(abs(out - exact)), .02)
  # A log-concave likelihood needs no search.
  counts <- rep(c(0, 3, 8, 1, 2, 4, 0), 2)
  poisson <- function(x) rep(counts, each = n) * x - exp(x)
  expect_false(bt_effect_law(function(mean, step) poisson(mean + step) - poisson(mean), loadings, residual, rows, c(1, 1, 0, 0))$search)
})

test_that("the search resolves a slope of daily observations over a year", {
  # Its range has more steps than the limit of the search outside of it.
  x <- 1:365
  y <- .25 * x + rep_len(c(.3, -1.2, .8, .1, -.4, 1.5, -.9), 365)
  likelihood <- function(z, draw) rowSums(stats::dnorm(outer(z[, 1], x) - rep(y, each = length(draw)), log = TRUE))
  out <- bt_averaged_loglik(likelihood, matrix(y, 1), matrix(x, 1))
  precision <- 1 + sum(x^2)
  mean <- sum(x * y) / precision
  expect_lt(abs(out$values - sum(stats::dnorm(y, mean * x, log = TRUE)) + mean^2 / 2 + log(precision) / 2), 1e-6)
})
