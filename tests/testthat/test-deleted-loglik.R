# Scores from their definition on a fine grid. 'density' gives the log densities of all rows at their locations.
deleted_reference <- function(density, center, loading, i) {
  z <- seq(-12, 12, length.out = 24001L)
  rows <- vapply(seq_along(center), function(j) density(center[j] + loading[j] * z, j), z)
  log_mean <- function(x) max(x) + log(mean(exp(x - max(x))))
  prior <- stats::dnorm(z, log = TRUE)
  others <- rowSums(rows[, -i, drop = FALSE]) + prior
  weight <- exp(others - max(others))
  c(score = log_mean(rowSums(rows) + prior) - log_mean(others), mean = sum(weight * z) / sum(weight))
}

test_that("scores of deleted observations match their definition for every family", {
  logistic <- function(tau, disc, x) stats::plogis(disc * (tau - x))
  counts <- c(0, 2, 7, 1, 40)
  trials <- c(5, 2, 9, 4, 60)
  shape <- c(1.5, 20)
  extra <- c(.3, .05)
  tau <- cbind(c(-1, -.5), c(.5, 1.5))
  rising <- function(a, k) lgamma(a + k) - lgamma(a)
  cases <- list(
    poisson = list(counts, function(x, j, s) stats::dpois(counts[j], exp(x), log = TRUE)),
    logit = list(counts, function(x, j, s) stats::dbinom(counts[j], trials[j], stats::plogis(x), log = TRUE), size = trials),
    probit = list(counts, function(x, j, s) lchoose(trials[j], counts[j]) + counts[j] * stats::pnorm(x, log.p = TRUE) +
                    (trials[j] - counts[j]) * stats::pnorm(-x, log.p = TRUE), size = trials),
    negbinomial = list(counts, function(x, j, s) stats::dnbinom(counts[j], size = shape[s], mu = exp(x), log = TRUE), parameters = list(shape = shape)),
    student = list(c(-.4, .2, .5, .1, 6), function(x, j, s) stats::dt((c(-.4, .2, .5, .1, 6)[j] - x) / c(.5, .05)[s], c(2, 30)[s], log = TRUE) - log(c(.5, .05)[s]),
                   parameters = list(sigma = c(.5, .05), nu = c(2, 30))),
    gamma = list(counts + .5, function(x, j, s) stats::dgamma(counts[j] + .5, shape[s], shape[s] / exp(x), log = TRUE), parameters = list(shape = shape)),
    inverse_gaussian = list(counts + .5, function(x, j, s) {
      y <- counts[j] + .5
      .5 * log(shape[s] / (2 * pi * y^3)) - shape[s] * (y - exp(x))^2 / (2 * exp(2 * x) * y)
    }, parameters = list(shape = shape)),
    beta = list(c(.1, .4, .8, .5, .97), function(x, j, s) {
      stats::dbeta(c(.1, .4, .8, .5, .97)[j], shape[s] * stats::plogis(x), shape[s] * stats::plogis(-x), log = TRUE)
    }, parameters = list(phi = shape)),
    beta_binomial = list(counts, function(x, j, s) {
      lchoose(trials[j], counts[j]) + rising(shape[s] * stats::plogis(x), counts[j]) + rising(shape[s] * stats::plogis(-x), trials[j] - counts[j]) -
        rising(shape[s], trials[j])
    }, size = trials, parameters = list(phi = shape)),
    zero_inflated_poisson = list(counts, function(x, j, s) log(extra[s] * (counts[j] == 0) + (1 - extra[s]) * stats::dpois(counts[j], exp(x))),
                                 parameters = list(zi = extra)),
    hurdle_negbinomial = list(counts, function(x, j, s) {
      if (counts[j] == 0) return(rep(log(extra[s]), length(x)))
      log1p(-extra[s]) + stats::dnbinom(counts[j], size = shape[s], mu = exp(x), log = TRUE) -
        stats::pnbinom(0, size = shape[s], mu = exp(x), lower.tail = FALSE, log.p = TRUE)
    }, parameters = list(shape = shape, hu = extra)),
    cloglog = list(counts, function(x, j, s) {
      lchoose(trials[j], counts[j]) + (if (counts[j]) counts[j] * log(-expm1(-exp(x))) else 0) - (trials[j] - counts[j]) * exp(x)
    }, size = trials),
    zero_inflated_negbinomial = list(counts, function(x, j, s) {
      log(extra[s] * (counts[j] == 0) + (1 - extra[s]) * stats::dnbinom(counts[j], size = shape[s], mu = exp(x)))
    }, parameters = list(shape = shape, zi = extra)),
    hurdle_poisson = list(counts, function(x, j, s) {
      if (counts[j] == 0) return(rep(log(extra[s]), length(x)))
      log1p(-extra[s]) + stats::dpois(counts[j], exp(x), log = TRUE) - log(-expm1(-exp(x)))
    }, parameters = list(hu = extra)),
    cumulative_logit = list(c(1, 2, 3, 3, 1), function(x, j, s) {
      bounds <- c(-Inf, tau[s, ], Inf)
      k <- c(1, 2, 3, 3, 1)[j]
      log(logistic(bounds[k + 1], c(1, 3)[s], x) - logistic(bounds[k], c(1, 3)[s], x))
    }, size = 3, parameters = list(disc = c(1, 3), threshold1 = tau[, 1], threshold2 = tau[, 2])),
    cumulative_probit = list(c(1, 2, 3, 3, 1), function(x, j, s) {
      bounds <- c(-Inf, tau[s, ], Inf)
      k <- c(1, 2, 3, 3, 1)[j]
      # the smaller tails keep their digits
      side <- ifelse(x > bounds[k], -1, 1)
      log(abs(stats::pnorm(side * (bounds[k + 1] - x)) - stats::pnorm(side * (bounds[k] - x))))
    }, size = 3, parameters = list(disc = c(1, 1), threshold1 = tau[, 1], threshold2 = tau[, 2]))
  )
  center <- matrix(c(.3, -.2, .5, 0, 1.2), 5, 2)
  loading <- cbind(c(.5, .5, .8, -.3, 1), c(1.5, .2, .9, 0, .7))
  for (family in names(cases)) {
    case <- cases[[family]]
    out <- bt_deleted_loglik(case[[1L]], family, center, loading, parameters = if (is.null(case$parameters)) list() else case$parameters,
                             size = case$size, nodes = TRUE)
    for (s in 1:2) for (i in 1:5) {
      exact <- deleted_reference(function(x, j) case[[2L]](x, j, s), center[, s], loading[, s], i)
      expect_lt(abs(out$values[i, s] - exact[["score"]]), if (family == "inverse_gaussian") 5e-4 else 1e-5)
      expect_lt(abs(sum(out$weights[i, s, ]) - 1), 1e-6)
      expect_lt(abs(sum(out$weights[i, s, ] * out$z[, s]) - exact[["mean"]]), 1e-4)
    }
  }
})

test_that("parameters by observation, a start and a subset change no score", {
  y <- c(0, 2, 7, 1)
  center <- matrix(c(.3, -.2, .5, 0), 4, 2)
  loading <- matrix(.6, 4, 2)
  all <- bt_deleted_loglik(y, "negbinomial", center, loading, parameters = list(shape = c(2, 5)))
  part <- bt_deleted_loglik(y, "negbinomial", center, loading, deleted = 3:2, start = c(1, -2),
                            parameters = list(shape = matrix(c(2, 5), 4, 2, byrow = TRUE)))
  expect_equal(part, all[3:2, ], tolerance = 1e-6)
  # the density of an observation without an effect, or without others
  expect_equal(bt_deleted_loglik(y, "poisson", center, 0 * loading), matrix(stats::dpois(y, exp(center), log = TRUE), 4), tolerance = 1e-8)
  group <- bt_group_loglik(bt_latent_gaussian(bt_design(~ 1, data.frame(y = 7)), 7, "poisson"), matrix(.5, 1, 2), 1L,
                           list(list(Z = matrix(1), loadings = array(.6, c(2, 1, 1)))))
  expect_equal(bt_deleted_loglik(7, "poisson", center[3, , drop = FALSE], loading[3, , drop = FALSE]), group$values, tolerance = 1e-5)
})

test_that("invalid deletions are refused", {
  center <- matrix(0, 2, 3)
  expect_error(bt_deleted_loglik(1:2, "gaussian", center, center), "'family'", class = "bt_invalid_model")
  expect_error(bt_deleted_loglik(1:2, "poisson", center, center[, 1:2]), "'center' and 'loading'", class = "bt_invalid_model")
  expect_error(bt_deleted_loglik(1:2, "negbinomial", center, center), "'shape'", class = "bt_invalid_model")
  expect_error(bt_deleted_loglik(1:2, "poisson", center, center, deleted = 3), "'deleted'", class = "bt_invalid_model")
  expect_error(bt_deleted_loglik(1:2, "cumulative_logit", center, center, size = 3, parameters = list(disc = rep(1, 3), threshold1 = rep(1, 3), threshold2 = rep(0, 3))),
               "increasing", class = "bt_invalid_model")
  expect_error(bt_deleted_loglik(1:2, "poisson", center + 800, center), "not representable", class = "bt_invalid_model")
  expect_error(bt_deleted_loglik(1:2, "logit", center, center, size = c(1, 1)), "trials", class = "bt_invalid_model")
})

test_that("the start does not matter for several modes and steep likelihoods", {
  # two clusters of responses in one group
  y <- rep(c(-1, 1), each = 6) + rep(c(-.05, -.03, -.01, .01, .03, .05), 2)
  density <- function(x, j) stats::dt((y[j] - x) / .06, 4, log = TRUE) - log(.06)
  out <- bt_deleted_loglik(y, "student", matrix(0, 12, 4), matrix(1, 12, 4), deleted = 1, start = c(-1, 0, 1, 4), parameters = list(sigma = rep(.06, 4), nu = rep(4, 4)))
  expect_lt(max(abs(out - deleted_reference(density, numeric(12), rep(1, 12), 1)[["score"]])), 1e-3)
  # the other mode is narrower than the one of the start
  sd <- rep(c(.5, .05), c(37, 10))
  y <- c(-1 + seq(-.02, .02, length.out = 37), 1 + seq(-.002, .002, length.out = 10))
  density <- function(x, j) stats::dt((y[j] - x) / sd[j], 4, log = TRUE) - log(sd[j])
  z <- seq(-8, 8, by = .0005)
  terms <- vapply(seq_along(y), density, z, x = z)
  total <- rowSums(terms) - z^2 / 2
  exact <- max(total) + log(sum(exp(total - max(total)))) - vapply(c(1, 38), function(j) max(total - terms[, j]) + log(sum(exp(total - terms[, j] - max(total - terms[, j])))), 0)
  out <- bt_deleted_loglik(y, "student", matrix(0, 47, 3), matrix(1, 47, 3), deleted = c(1, 38), start = c(-1, 0, 1), parameters = list(sigma = matrix(sd, 47, 3), nu = rep(4, 3)))
  expect_lt(max(abs(out - exact)), 1e-5)
  # an inverse Gaussian density falls steeply below its peak
  y <- c(7.7, 8.9, 9.3)
  density <- function(x, j) .5 * log(39.6 / (2 * pi * y[j]^3)) - 39.6 * (y[j] - exp(x))^2 / (2 * exp(2 * x) * y[j])
  out <- bt_deleted_loglik(y, "inverse_gaussian", matrix(1.3, 3, 5), matrix(2.5, 3, 5), deleted = 1, start = c(-4, -1, .3, 1, 5), parameters = list(shape = rep(39.6, 5)))
  expect_lt(max(abs(out - deleted_reference(density, rep(1.3, 3), rep(2.5, 3), 1)[["score"]])), 1e-3)
})

test_that("many trials with the same outcome have exact scores", {
  n <- 500
  cases <- list(cloglog = list(log(log(n)), function(x, j) n * log(-expm1(-exp(x)))), probit = list(2.9, function(x, j) n * stats::pnorm(x, log.p = TRUE)),
                logit = list(log(n), function(x, j) n * stats::plogis(x, log.p = TRUE)))
  for (family in names(cases)) for (shift in c(-.5, 0, 1)) {
    center <- cases[[family]][[1L]] + shift
    exact <- deleted_reference(cases[[family]][[2L]], center, 2, 1)[["score"]]
    expect_lt(abs(bt_deleted_loglik(n, family, matrix(center), matrix(2), size = n) - exact), 1e-5)
  }
})

test_that("nodes average the square of a mean with a log link", {
  out <- bt_deleted_loglik(0, "poisson", matrix(-1), matrix(3), nodes = TRUE)
  mean <- exp(-1 + 3 * out$z[, 1])
  expect_equal(c(sum(out$weights * mean), sum(out$weights * mean^2)), exp(c(-1 + 4.5, -2 + 18)), tolerance = 1e-6)
  # and the variance of an inverse Gaussian response, which has the cube of the mean
  for (loading in c(3, 5)) {
    out <- bt_deleted_loglik(1, "inverse_gaussian", matrix(-1), matrix(loading), parameters = list(shape = 2), nodes = TRUE)
    moments <- vapply(1:3, function(j) sum(out$weights * exp(j * (-1 + loading * out$z[, 1]))), 0)
    expect_equal(log(moments), -(1:3) + (1:3)^2 * loading^2 / 2, tolerance = 1e-6)
  }
})

test_that("large groups with slopes have exact scores", {
  n <- 150
  x <- seq(-1, 1, length.out = n)
  center <- -.5 + .4 * x
  loading <- .6 + .3 * x
  u <- (seq_len(n) * 0.618034) %% 1
  p <- stats::plogis(center + .5 * loading)
  tau <- c(-.5, .8)
  cases <- list(
    logit = list(as.numeric(u < p), function(y, x) stats::dbinom(y, 1, stats::plogis(x), log = TRUE)),
    poisson = list(stats::qpois(u, exp(center)), function(y, x) stats::dpois(y, exp(x), log = TRUE)),
    negbinomial = list(stats::qnbinom(u, size = 3, mu = exp(center)), function(y, x) stats::dnbinom(y, size = 3, mu = exp(x), log = TRUE), list(shape = 3)),
    gamma = list(stats::qgamma(u, 3, 3 / exp(center)), function(y, x) stats::dgamma(y, 3, 3 / exp(x), log = TRUE), list(shape = 3)),
    student = list(center + .3 * stats::qt(u, 4), function(y, x) stats::dt((y - x) / .3, 4, log = TRUE) - log(.3), list(sigma = .3, nu = 4)),
    cumulative_logit = list(1 + (u > .4) + (u > .7), function(y, x) {
      bounds <- c(-Inf, tau, Inf)
      log(stats::plogis(bounds[y + 1] - x) - stats::plogis(bounds[y] - x))
    }, list(disc = 1, threshold1 = tau[1], threshold2 = tau[2]), 3)
  )
  zero <- (seq_len(n) * 0.754878) %% 1 < .2
  positive <- function(y) ifelse(zero, 0, pmax(y, 1))
  beta_binomial <- function(y, size, a, b) lchoose(size, y) + lbeta(y + a, size - y + b) - lbeta(a, b)
  size <- rep(c(1, 6, 40), length.out = n)
  counts <- list(poisson = cases$poisson[[2L]], negbinomial = cases$negbinomial[[2L]])
  cases <- c(cases, list(
    inverse_gaussian = list(exp(center + stats::qnorm(u, 0, .6)), function(y, x) .5 * log(2 / (2 * pi * y^3)) - (y / exp(x) - 1)^2 / y, list(shape = 2)),
    beta = list(stats::qbeta(u, 2, 2), function(y, x) stats::dbeta(y, 4 * stats::plogis(x), 4 * stats::plogis(-x), log = TRUE), list(phi = 4)),
    beta_binomial = list(round(size * u), function(y, x, j) beta_binomial(y, size[j], 3 * stats::plogis(x), 3 * stats::plogis(-x)), list(phi = 3), size),
    cloglog = list(stats::qbinom(u, size, 1 - exp(-exp(center))), function(y, x, j) stats::dbinom(y, size[j], -expm1(-exp(x)), log = TRUE), list(), size),
    zero_inflated_poisson = list(ifelse(zero, 0, cases$poisson[[1L]]), function(y, x) log(.1 * (y == 0) + .9 * exp(counts$poisson(y, x))), list(zi = .1)),
    zero_inflated_negbinomial = list(ifelse(zero, 0, cases$negbinomial[[1L]]), function(y, x) log(.1 * (y == 0) + .9 * exp(counts$negbinomial(y, x))), list(shape = 3, zi = .1)),
    hurdle_poisson = list(positive(cases$poisson[[1L]]), function(y, x) if (y == 0) rep(log(.2), length(x)) else log(.8) + counts$poisson(y, x) - log1p(-exp(counts$poisson(0, x))), list(hu = .2)),
    hurdle_negbinomial = list(positive(cases$negbinomial[[1L]]), function(y, x) if (y == 0) rep(log(.2), length(x)) else log(.8) + counts$negbinomial(y, x) - log1p(-exp(counts$negbinomial(0, x))),
                              list(shape = 3, hu = .2))
  ))
  for (family in names(cases)) {
    case <- cases[[family]]
    arguments <- list(case[[1L]], family, matrix(center), matrix(loading), parameters = if (length(case) > 2L) case[[3L]] else list(), size = if (length(case) > 3L) case[[4L]])
    all <- do.call(bt_deleted_loglik, arguments)
    exact <- deleted_reference(function(x, j) if (length(formals(case[[2L]])) > 2L) case[[2L]](case[[1L]][j], x, j) else case[[2L]](case[[1L]][j], x), center, loading, 140L)[["score"]]
    expect_lt(abs(all[140L] - exact), 1e-5, label = family)
    # one or all deletions use different sums
    expect_equal(do.call(bt_deleted_loglik, c(arguments, list(deleted = 140L)))[1L], all[140L], tolerance = 1e-10)
  }
})

test_that("large and small odds in one group have exact scores in every order", {
  for (case in list(list(n = 256L, rest = 28, high = 34, loading = 2, first = 0), list(n = 1024L, rest = 5, high = 16, loading = 8, first = 5))) {
    x <- rep(case$rest, case$n)
    x[seq(64, case$n, 64)] <- case$high
    x[1] <- case$first
    score <- function(x, ...) bt_deleted_loglik(rep(1, length(x)), "logit", matrix(x), matrix(case$loading, length(x), 1), ...)[1L]
    z <- seq(-9, 9, length.out = 20001L)
    rows <- function(x) rowSums(vapply(unique(x), function(v) sum(x == v) * stats::plogis(v + case$loading * z, log.p = TRUE), z)) - z^2 / 2
    log_sum <- function(x) max(x) + log(sum(exp(x - max(x))))
    exact <- log_sum(rows(x)) - log_sum(rows(x[-1]))
    expect_lt(abs(score(x, deleted = 1L) - exact), 1e-6)
    expect_lt(abs(score(x) - exact), 1e-6)
    expect_equal(score(c(x[1], sort(x[-1])), deleted = 1L), score(x, deleted = 1L), tolerance = 1e-10)
  }
})

test_that("nodes reach distant modes", {
  # Rows at two distant places can have a mode at each. The nodes between them are negligible.
  n <- 60
  low <- rep(c(TRUE, FALSE), c(30, 30))
  center <- rep(0, n)
  loading <- rep(2, n)
  cases <- list(
    beta = list(ifelse(low, 1e-5, 1 - 1e-5), function(y, x) stats::dbeta(y, .5 * stats::plogis(x), .5 * stats::plogis(-x), log = TRUE), list(phi = .5)),
    zero_inflated_poisson = list(ifelse(low, 0, 50), function(y, x) if (y > 0) log(.5) + stats::dpois(y, exp(x), log = TRUE) else log(.5 + .5 * exp(-exp(x))), list(zi = .5)),
    hurdle_negbinomial = list(ifelse(low, 1, 300), function(y, x) log(.5) + stats::dnbinom(y, size = .2, mu = exp(x), log = TRUE) - log(-expm1(-.2 * log1p(exp(x) / .2))), list(shape = .2, hu = .5)),
    student = list(ifelse(low, -6, 6), function(y, x) stats::dt((y - x) / .2, 1, log = TRUE) - log(.2), list(sigma = .2, nu = 1))
  )
  for (family in names(cases)) {
    case <- cases[[family]]
    for (start in c(-2.5, 2.5)) {
      score <- bt_deleted_loglik(case[[1L]], family, matrix(center), matrix(loading), deleted = c(1L, n), start = start, parameters = case[[3L]])
      for (k in 1:2) {
        exact <- deleted_reference(function(x, j) case[[2L]](case[[1L]][j], x), center, loading, c(1L, n)[k])[["score"]]
        expect_lt(abs(score[k] - exact), 1e-4, label = paste(family, start, k))
      }
    }
  }
})

test_that("many zero counts can have a mode without a peak of any observation", {
  density <- function(y) function(x, j) log(.1 * (y[j] == 0) + .9 * stats::dpois(y[j], exp(x)))
  cases <- list(
    # The second mode starts after nodes that are left out.
    list(y = c(rep(0, 95), 1, 40, 40), center = log(c(rep(40, 95), exp(.22), 40, 40)), loading = c(rep(1, 95), .1, 1, 1), deleted = 98L),
    list(y = rep(c(25, 0), c(2, 98)), center = rep(log(25), 100), loading = rep(.4, 100), deleted = 1L)
  )
  for (case in cases) {
    exact <- deleted_reference(density(case$y), case$center, case$loading, case$deleted)
    for (start in c(0, -6)) {
      score <- function(...) bt_deleted_loglik(case$y, "zero_inflated_poisson", matrix(case$center), matrix(case$loading), start = start, parameters = list(zi = .1), ...)
      out <- score(deleted = case$deleted, nodes = TRUE)
      expect_lt(abs(out$values[1L] - exact[["score"]]), 1e-4)
      expect_lt(abs(sum(out$weights[1L, 1L, ] * out$z[, 1L]) - exact[["mean"]]), 1e-4)
      expect_lt(abs(score()[case$deleted] - exact[["score"]]), 1e-4)
    }
  }
})

test_that("scores of large groups end where the integrands do", {
  rising <- function(a, k) lgamma(a + k) - lgamma(a)
  beta_binomial <- function(y, size, phi) function(x, j) {
    p <- stats::plogis(x)
    lchoose(size, y[j]) + rising(phi * p, y[j]) + rising(phi * (1 - p), size - y[j]) - rising(phi, size)
  }
  group <- rep(c(TRUE, FALSE, FALSE, FALSE, FALSE), 20)
  few <- rep(c(0, 0, 0, 0, 0, 0, 1, 2, 1, 3), 20)
  half <- ifelse(group, 0, 250)
  outlier <- c(rep(c(-.04, .04), 10), 1000)
  cases <- list(
    list(y = rep(c(1, 2), 250), family = "hurdle_negbinomial", center = rep(0, 500), loading = rep(2, 500), parameters = list(shape = 3, hu = .1),
         density = function(x, j) log(.9) + stats::dnbinom(rep(c(1, 2), 250)[j], 3, mu = exp(x), log = TRUE) - log(-expm1(-3 * log1p(exp(x) / 3)))),
    list(y = few, family = "beta_binomial", center = rep(-4.25, 200), loading = rep(2, 200), parameters = list(phi = 50), size = rep(50, 200),
         density = beta_binomial(few, 50, 50)),
    list(y = half, family = "beta_binomial", center = ifelse(group, -log(2500), 0), loading = rep(1, 100), parameters = list(phi = 500),
         size = rep(500, 100), density = beta_binomial(half, 500, 500)),
    list(y = outlier, family = "student", center = rep(0, 21), loading = rep(10, 21), parameters = list(sigma = .04, nu = 3),
         density = function(x, j) stats::dt((outlier[j] - x) / .04, 3, log = TRUE) - log(.04))
  )
  for (case in cases) {
    exact <- deleted_reference(case$density, case$center, case$loading, 1L)[["score"]]
    score <- function(...) bt_deleted_loglik(case$y, case$family, matrix(case$center), matrix(case$loading), parameters = case$parameters, size = case$size, ...)
    expect_lt(abs(score(deleted = 1L) - exact), 1e-4)
    scores <- score()
    expect_true(all(is.finite(scores)))
    expect_lt(abs(scores[1L] - exact), 1e-4)
  }
})

test_that("positive hurdle counts have a finite density at tiny means", {
  density <- function(family, parameters) vapply(c(1, 2), function(y) bt_deleted_loglik(c(y, 1), family, matrix(-800, 2), matrix(0, 2), deleted = 1L, parameters = parameters)[1L], 0)
  expect_equal(density("hurdle_negbinomial", list(shape = .5, hu = .1)), c(log(.9), log(.9) - 800 + log(1.5)))
  expect_equal(density("hurdle_poisson", list(hu = .1)), c(log(.9), log(.9) - 800 - log(2)))

  # The search for modes reaches such means of the first observation.
  set.seed(1)
  y <- stats::rnbinom(2000, mu = 100, size = .5)
  y <- c(1, y[y > 0][1:1000])
  z <- seq(-1, 1, length.out = 4001L)
  rows <- function(y, x) stats::dnbinom(y, .5, mu = exp(x), log = TRUE) - log(-expm1(-.5 * log1p(exp(x) / .5)))
  counts <- table(y[-1L])
  others <- drop(vapply(as.numeric(names(counts)), rows, z, x = log(100) + 3 * z) %*% as.numeric(counts)) - z^2 / 2
  log_sum <- function(x) max(x) + log(sum(exp(x - max(x))))
  score <- bt_deleted_loglik(y, "hurdle_negbinomial", matrix(c(0, rep(log(100), 1000))), matrix(c(6, rep(3, 1000))), deleted = 1L, parameters = list(shape = .5, hu = .1))
  expect_lt(abs(score[1L] - log(.9) - log_sum(others + rows(1, 6 * z)) + log_sum(others)), 1e-6)
})
