test_that("the conditional law of coefficients equals the dense calculation", {
  set.seed(51)
  n <- 40
  data <- data.frame(x = stats::rnorm(n), z = stats::rnorm(n), f = factor(rep(c("a", "b", "c", "d"), 10)))
  design <- bt_design(~ x * z + f, data)
  X <- design$matrix
  p <- ncol(X)
  terms <- list(a = list(Z = cbind(1, data$x), group = rep(1:8, 5)), b = list(Z = matrix(1, n, 1), group = rep(1:5, each = 8)))
  y <- stats::rnorm(n, sd = 2)
  offset <- stats::rnorm(n)
  w <- stats::runif(n, .5, 2)
  draws <- 6
  theta <- matrix(stats::rnorm(p * draws), p)
  multiplier <- matrix(exp(stats::rnorm(p * draws)), p)
  sd <- exp(stats::rnorm(draws, sd = .5))
  # The prior of each coefficient in the draw, under a closed and an open gate
  value <- array(stats::rnorm(p * draws * 3), c(p, draws, 3))
  precision <- array(stats::rexp(p * draws * 3), c(p, draws, 3))
  precision[sample(length(precision), 30)] <- NA
  precision[5:7, , ] <- 0
  precision[6, 1:2, ] <- NA
  linear <- precision * stats::rnorm(length(precision))
  linear[5:7, , ] <- 0
  gram <- crossprod(matrix(stats::rnorm(9), 3))
  scale <- stats::rexp(draws)
  states <- cbind(-1L, rep(0:1, length.out = p), 1L)
  weights <- cbind(stats::rnorm(p), c(0, 1, rep(0, p - 2)), 1)
  # Integrated group effects, or an offset of every draw
  for (random in list(terms, list())) {
    gaussian <- bt_gaussian(design, y, weights = w, offset = offset, random = random)
    L <- lapply(seq_len(draws), function(i) lapply(random, function(term) random_loading(ncol(term$Z))))
    loadings <- if (length(random)) vapply(L, lower_values, numeric(4)) else matrix(0, 0, draws)
    shift <- matrix(if (length(random)) 0 else stats::rnorm(n * draws), n, draws)
    law <- .Call(BayesTools:::C_bt_gaussian_conditional, gaussian$plan, theta, multiplier, sd, loadings, precision, linear, value,
                 states, weights, list(list(columns = 4:6, gram = as.numeric(gram), scale = scale)), NULL,
                 if (!length(random)) crossprod(X * w, shift))
    for (i in seq_len(draws)) {
      V <- diag(sd[i]^2 / w)
      for (id in names(random)) {
        V <- V + sd[i]^2 * tcrossprod(random[[id]]$Z %*% L[[i]][[id]]) * outer(random[[id]]$group, random[[id]]$group, "==")
      }
      M <- X %*% diag(multiplier[, i])
      expected <- vapply(1:3, function(k) {
        own <- cbind(seq_len(p), i, states[, k] + 2L)
        free <- !is.na(precision[own])
        Q <- diag(precision[own])
        Q[5:7, 5:7] <- Q[5:7, 5:7] + scale[i] * gram
        Q <- Q[free, free]
        rest <- y - offset - shift[, i] - M[, !free, drop = FALSE] %*% value[own][!free]
        prior <- solve(Q, linear[own][free])
        covariance <- solve(crossprod(M[, free], solve(V, M[, free])) + Q)
        mean <- covariance %*% (crossprod(M[, free], solve(V, rest)) + linear[own][free])
        # The marginal density of the data
        S <- V + M[, free] %*% solve(Q, t(M[, free]))
        r <- rest - M[, free] %*% prior
        c(sum(weights[free, k] * mean) + sum((weights[, k] * value[own])[!free]),
          sqrt(sum(weights[free, k] * covariance %*% weights[free, k])),
          -.5 * c(determinant(S)$modulus) - .5 * sum(r * solve(S, r)))
      }, c(0, 0, 0))
      own <- matrix(law[, i], 3)
      expect_lt(max(abs(own[1:2, ] - expected[1:2, ])), 1e-9)
      expect_lt(max(abs(own[3, ] - own[3, 1] - expected[3, ] + expected[3, 1])), 1e-8 * max(1, abs(expected[3, ])))
    }
  }
})

test_that("models that the chain does not visit enter in proportion to their probabilities", {
  skip_if_not_installed("rjags")
  # Two orthogonal predictors with strong effects and a known residual SD
  data <- expand.grid(x = c(-1, 1), z = c(-1, 1))[rep(1:4, 25), ]
  design <- bt_design(~ x + z, data, scale = FALSE)
  X <- design$matrix
  ids <- design$ids
  y <- drop(X %*% c(0, .55, .55)) + drop(stats::residuals(stats::lm(sin(1:100) ~ X)))
  slab <- prior("normal", list(0, 1))
  spike <- stats::setNames(rep(list(prior("point", list(0))), 2), ids[2:3])
  likelihood <- bt_gaussian(design, y)
  fit <- function(law, ...) {
    laws <- c(stats::setNames(c(list(slab), rep(list(law), 2)), ids), list(sigma = prior("point", list(1))))
    model <- bt_regression(design, character(), list(), laws, spike, gaussian = list(likelihood = likelihood), ...)
    bt_fit(model, chains = 1, sample = 500, burnin = 100, adapt = 100, seed = 1, silent = TRUE)
  }
  s <- 1 / sqrt(101)
  m <- 100 * .55 / 101
  K <- s * exp(m^2 / (2 * s^2))
  own <- fit(slab)
  expect_true(all(own$events))
  out <- bt_gaussian_ordinate(own, likelihood, stats::setNames(c(1, 1), ids[2:3]), c(0, .8))
  exact <- (2 * stats::dnorm(c(0, .8), m, s) + K * stats::dnorm(c(0, .8), 2 * m, sqrt(2) * s)) / (2 + K)
  expect_lt(max(abs(out$values / exact - 1)), 1e-8)
  odds <- bt_gaussian_inclusion(own, likelihood)
  expect_identical(odds$gate, unname(own$model$groups[ids[2:3]]))
  expect_lt(max(abs(odds$log_odds - log(K))), 1e-8)
  expect_lt(max(odds$relative_mcse), 1e-8)
  # Prior weights of the four models
  weights <- c(.1, .2, .3, .4)
  joint <- bt_gate_prior(stats::setNames(c(.5, .5), own$model$groups[ids[2:3]]), weight = function(open) log(weights[1 + open %*% 1:2]))
  joint <- fit(slab, gate_prior = joint)
  expect_true(all(joint$events))
  out <- bt_gaussian_ordinate(joint, likelihood, stats::setNames(c(1, 1), ids[2:3]), c(0, .8))
  exact <- (.5 * stats::dnorm(c(0, .8), m, s) + .4 * K * stats::dnorm(c(0, .8), 2 * m, sqrt(2) * s)) / (.5 + .4 * K)
  expect_lt(max(abs(out$values / exact - 1)), 1e-8)
  expect_lt(max(abs(bt_gaussian_inclusion(joint, likelihood)$log_odds - log(K * .4 / weights[3:2]))), 1e-8)
  # A truncated t prior, by quadrature
  half <- prior("t", list(0, .5, 4), list(.1, Inf))
  odds <- bt_gaussian_inclusion(fit(half), likelihood)
  marginal <- stats::integrate(function(b) exp(bt_log_density(half, b) - 50 * (b - .55)^2), .1, 3, rel.tol = 1e-10)$value
  expect_lt(max(abs(odds$log_odds - log(marginal) - 50 * .55^2)), 1e-6)
})

test_that("sampled coefficients, offsets and multipliers enter the density", {
  skip_if_not_installed("rjags")
  set.seed(6)
  data <- data.frame(x = stats::rnorm(30))
  data$z <- .6 * data$x + stats::rnorm(30)
  y <- .4 * data$x - .3 * data$z + stats::rnorm(30)
  design <- bt_design(~ x + z, data, scale = FALSE)
  X <- design$matrix
  ids <- design$ids
  likelihood <- bt_gaussian(design, y)
  normal <- stats::setNames(rep(list(prior("normal", list(0, 1))), 3), ids)
  run <- function(laws, code = character(), ...) {
    model <- bt_regression(design, code, list(), c(laws, list(sigma = prior("point", list(1)))), gaussian = list(likelihood = likelihood, ...))
    bt_fit(model, chains = 2, sample = 4000, burnin = 200, adapt = 200, seed = 1, silent = TRUE)
  }
  # The marginal posterior of the slope of x that has 'multiplier' times its prior
  exact <- function(at, multiplier = 1) {
    M <- X %*% diag(c(1, multiplier, 1))
    V <- solve(crossprod(M) + diag(3))
    stats::dnorm(at, (V %*% crossprod(M, y))[2], sqrt(V[2, 2]))
  }
  at <- c(-.2, 0, .5)
  slope <- stats::setNames(1, ids[2])
  fit <- run(normal)
  z <- as.matrix(fit$population)[, ids[3], drop = FALSE]
  fixed <- bt_gaussian_ordinate(fit, likelihood, slope, at, fixed = z)
  expect_true(all(fixed$relative_mcse > 0))
  expect_lt(max(abs(fixed$values / exact(at) - 1) / fixed$relative_mcse), 4.5)
  offset <- bt_gaussian_ordinate(fit, likelihood, slope, at, offset = outer(z[, 1], X[, 3]), fixed = 0 * z)
  expect_equal(offset$values, fixed$values)
  unavailable <- "BayesTools_ordinate_unavailable"
  expect_error(bt_gaussian_ordinate(fit, likelihood, stats::setNames(1, ids[3]), 0, fixed = z), class = unavailable)

  # The model declares the slope as a multiple of its coordinate.
  fit <- run(normal, "slope <- 3 * coefficient2", coefficients = c("coefficient1", "slope", "coefficient3"))
  expect_error(bt_gaussian_ordinate(fit, likelihood, slope, 0), class = unavailable)
  out <- bt_gaussian_ordinate(fit, likelihood, slope, at / 3, coefficients = stats::setNames(list(1, 3, 1), ids))
  expect_equal(out$values, exact(at / 3, 3), tolerance = 1e-8)
  expect_error(bt_gaussian_ordinate(fit, likelihood, slope, 0, coefficients = stats::setNames(list(1, "tau", 1), ids)), "'tau'")
  fit <- run(normal, "slope <- sigma * coefficient2", coefficients = c("coefficient1", "slope", "coefficient3"))
  out <- bt_gaussian_ordinate(fit, likelihood, slope, at, coefficients = stats::setNames(list(1, "sigma", 1), ids))
  expect_equal(out$values, exact(at), tolerance = 1e-8)

  # A prior with a point has no density there.
  normal[[2]] <- bt_mixture(list(prior("point", list(0)), prior("normal", list(0, 1))))
  expect_error(bt_gaussian_ordinate(run(normal), likelihood, slope, 0), class = unavailable)
})

# The log odds of every term agree with the share of the draws that include it.
expect_inclusion <- function(fit, likelihood, gates, ...) {
  out <- bt_gaussian_inclusion(fit, likelihood, seed = 2, ...)
  expect_identical(out$gate, gates)
  for (j in seq_along(gates)) {
    open <- as.numeric(fit$events[, gates[j]])
    error <- bt_mean_mcse(open, rep(1:2, each = length(open) / 2))
    p <- stats::plogis(out$log_odds[j])
    expect_lt(abs(p - mean(open)), 4.5 * (error + p * (1 - p) * out$relative_mcse[j]), label = paste("deviation of", gates[j]))
    expect_lt(p * (1 - p) * out$relative_mcse[j], error)
  }
}

# The density integrated over an interval is the share of the draws in it.
expect_ordinates <- function(fit, likelihood, weights, conditional = TRUE, ...) {
  x <- drop(as.matrix(fit$population)[, names(weights), drop = FALSE] %*% weights)
  terms <- intersect(fit$model$groups[names(weights)], names(fit$model$gates))
  open <- if (length(terms) < length(unique(fit$model$groups[names(weights)]))) rep(TRUE, length(x)) else
    rowSums(fit$events[, terms, drop = FALSE]) > 0
  event <- if (conditional) open else rep(TRUE, length(x))
  ends <- unname(stats::quantile(x[open], c(.002, .02, .1, .25, .5, .75, .9, .98, .998)))
  rule <- bt_gl_rule(8)
  at <- c(outer(rule$x, diff(ends)) + rep(ends[-length(ends)], each = 8))
  out <- bt_gaussian_ordinate(fit, likelihood, weights, at, conditional = conditional, seed = 1, ...)
  mass <- colSums(matrix(out$values, 8) * rule$w) * diff(ends)
  inside <- vapply(seq_along(mass), function(j) (x > ends[j] & x < ends[j + 1L] & open) - mass[j] * event, x)
  batch <- rowsum(inside, rep(1:40, each = nrow(inside) / 40)) / nrow(inside) * 40
  expect_lt(max(abs(colMeans(inside)) / (apply(batch, 2, stats::sd) / sqrt(40))), 4.5,
            label = paste("deviation for", paste(names(weights), collapse = " ")))
  expect_lt(max(out$quadrature_relative_change), 1e-4)
  expect_lt(abs(out$event - mean(event)) / max(bt_mean_mcse(as.numeric(event), rep(1:2, each = length(event) / 2)), 1e-8), 4.5)
  invisible(out)
}

test_that("ordinates of a Gaussian model reproduce the posterior", {
  skip_if_not_installed("rjags")
  case <- sampler_case()
  model <- case$model
  likelihood <- case$likelihood
  fit <- bt_fit(model, chains = 2, sample = 20000, burnin = 1000, adapt = 1000, seed = 3, silent = TRUE,
                samplers = list(gates = TRUE, blocks = TRUE, gaussian = bt_gaussian_sampler(model, sd = "sigma")))
  ids <- model$design$ids
  for (id in ids) expect_ordinates(fit, likelihood, stats::setNames(1, id))
  expect_ordinates(fit, likelihood, stats::setNames(-2, ids[4]))
  expect_ordinates(fit, likelihood, stats::setNames(c(1, -.5), ids[2:3]))
  expect_ordinates(fit, likelihood, stats::setNames(c(1, 2), ids[c(1, 5)]))
  expect_ordinates(fit, likelihood, stats::setNames(c(1, .4, -1), ids[c(5, 6, 7)]))
  expect_ordinates(fit, likelihood, stats::setNames(1, ids[6]), conditional = FALSE)
  expect_inclusion(fit, likelihood, unname(model$groups[ids[c(2, 5, 6)]]))
  # A truncated prior needs a contrast of its own.
  expect_error(bt_gaussian_ordinate(fit, likelihood, stats::setNames(c(1, 1), ids[c(2, 4)]), 0), class = "BayesTools_ordinate_unavailable")
})

test_that("ordinates of a binomial mixed model reproduce the posterior", {
  skip_if_not_installed("rjags")
  case <- binomial_case()
  case$laws[[2L]] <- prior("t", list(0, 1, 4))
  model <- bt_regression(case$design, character(), list(), case$laws, auxiliary = case$auxiliary, gaussian = case$binding)
  fit <- bt_fit(model, chains = 2, sample = 20000, burnin = 500, adapt = 500, seed = 4, silent = TRUE)
  draws <- as.matrix(fit$population)
  ids <- case$design$ids
  for (weights in list(stats::setNames(1, ids[1]), stats::setNames(1, ids[2]), stats::setNames(c(1, .5), ids))) {
    expect_ordinates(fit, case$binding$likelihood, weights, loadings = draws[, "tau", drop = FALSE],
                     effects = draws[, names(case$auxiliary)])
  }
  model <- bt_regression(case$design, character(), list(), case$laws, stats::setNames(list(prior("point", list(0))), ids[2]),
                         auxiliary = case$auxiliary, gaussian = case$binding)
  fit <- bt_fit(model, chains = 2, sample = 20000, burnin = 500, adapt = 500, seed = 5, silent = TRUE)
  draws <- as.matrix(fit$population)
  expect_inclusion(fit, case$binding$likelihood, unname(model$groups[ids[2]]), loadings = draws[, "tau", drop = FALSE],
                   effects = draws[, names(case$auxiliary)])
  expect_error(bt_gaussian_ordinate(fit, case$binding$likelihood, stats::setNames(1, ids[2]), 0, loadings = draws[, "tau", drop = FALSE]),
               "innovations")
})
