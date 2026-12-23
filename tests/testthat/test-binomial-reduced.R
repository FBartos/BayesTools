test_that("Polya-Gamma draws have the exact Laplace transform and moments", {
  set.seed(31)
  n <- 40000L
  for (trials in c(1, 3, 4, 5, 30, 1000)) for (x in c(0, .7, -4, 9, 14, 25)) {
    w <- .Call(BayesTools:::C_bt_polya_gamma, n, trials, x)
    half <- abs(x) / 2
    mean <- trials * if (x == 0) .25 else tanh(half) / (4 * half)
    variance <- trials * if (x == 0) 1 / 24 else (sinh(abs(x)) - abs(x)) / (4 * abs(x)^3 * cosh(half)^2)
    rate <- 1 / mean
    log_cosh <- function(z) z + log1p(exp(-2 * z)) - log(2)
    transform <- exp(trials * (log_cosh(half) - log_cosh(sqrt((x^2 / 2 + rate) / 2))))
    values <- cbind(w, (w - mean)^2, exp(-rate * w))
    z <- (colMeans(values) - c(mean, variance, transform)) / (apply(values, 2, stats::sd) / sqrt(n))
    expect_lt(max(abs(z)), 4.5, label = sprintf("deviation for %g trials at %g", trials, x))
  }
})

test_that("the weighted reduction equals the dense Gaussian density", {
  set.seed(32)
  n <- 50
  data <- data.frame(x = stats::rnorm(n), f = factor(sample(letters[1:3], n, TRUE)))
  design <- bt_design(~ x * f, data)
  a <- sample(rep(1:10, length.out = n))
  b <- sample(rep(1:7, length.out = n))
  Z <- cbind(1, data$x)
  trials <- sample(c(1, 1, 5, 40), n, TRUE)
  y <- stats::rbinom(n, trials, .3)
  offset <- stats::rnorm(n)
  for (terms in list(list(), list(a = list(Z = Z, group = a)),
                     list(a = list(Z = Z, group = a), b = list(Z = Z[, 1, drop = FALSE], group = b)))) {
    model <- bt_binomial(design, y, trials, offset, terms)
    w <- stats::rexp(n) * trials
    beta <- stats::rnorm(ncol(design$matrix))
    L <- lapply(terms, function(term) { L <- matrix(stats::rnorm(ncol(term$Z)^2), ncol(term$Z)); L[upper.tri(L)] <- 0; L })
    lower <- unlist(lapply(L, function(L) L[lower.tri(L, diag = TRUE)]))
    value <- .Call(BayesTools:::C_bt_gaussian_values, .Call(BayesTools:::C_bt_binomial_plan, model$rows, w),
                   matrix(beta), 1, matrix(as.double(lower), ncol = 1L), FALSE)
    V <- diag(1 / w)
    for (id in names(terms)) V <- V + tcrossprod(terms[[id]]$Z %*% L[[id]]) * outer(terms[[id]]$group, terms[[id]]$group, "==")
    k <- y - trials / 2
    R <- chol(V)
    z <- backsolve(R, k / w - offset - drop(design$matrix %*% beta), transpose = TRUE)
    # E exp(k'eta - eta'w eta/2) from the density of the working responses k/w
    dense <- -.5 * sum(z^2) - sum(log(diag(R))) - .5 * sum(log(w)) + sum(k^2 / w) / 2
    expect_lt(abs(drop(value) - dense), 1e-8)
  }
})

test_that("binomial mixed models reproduce the posterior", {
  skip_if_not_installed("rjags")
  case <- binomial_case()
  model <- bt_regression(case$design, character(), list(), case$laws, auxiliary = case$auxiliary, gaussian = case$binding)
  fit <- bt_fit(model, chains = 2, sample = 8000, burnin = 500, adapt = 500, seed = 4, silent = TRUE)
  expect_true("BayesTools::LogitWeights" %in% names(fit$execution$samplers))
  fit <- bt_refit(fit, sample = 4000)
  draws <- as.matrix(fit$population)
  expect_identical(nrow(draws), 24000L)
  z <- draws[, names(case$auxiliary)]
  x <- cbind(draws[, case$design$ids], log(draws[, "tau"]), z, draws[, "tau"] * z[, 1], z[, 4]^2)

  # Hermite nodes from the eigenvalues of the Jacobi matrix
  J <- matrix(0, 40, 40)
  J[cbind(1:39, 2:40)] <- J[cbind(2:40, 1:39)] <- sqrt(1:39)
  nodes <- eigen(J, symmetric = TRUE)
  mass <- nodes$vectors[1, ]^2
  nodes <- nodes$values
  grid <- expand.grid(b0 = seq(-3.5, 1.5, length.out = 26), b1 = seq(-1.5, 3, length.out = 26), tau = exp(seq(-6, 1.5, length.out = 31)))
  value <- stats::dnorm(grid$b0, 0, 1.5, TRUE) + stats::dnorm(grid$b1, 0, 1, TRUE) + stats::dnorm(grid$tau, 0, 1, TRUE) + log(grid$tau)
  first <- second <- matrix(0, nrow(grid), 10)
  for (g in 1:10) {
    density <- 0
    for (i in which(case$group == g)) {
      eta <- outer(grid$b0 + case$data$x[i] * grid$b1 + case$offset[i], rep(1, 40)) + outer(grid$tau, nodes)
      density <- density + case$y[i] * eta - case$trials[i] * log1p(exp(eta))
    }
    top <- max(density)
    density <- exp(density - top)
    total <- drop(density %*% mass)
    first[, g] <- density %*% (mass * nodes) / total
    second[, g] <- density %*% (mass * nodes^2) / total
    value <- value + log(total)
  }
  weight <- exp(value - max(value))
  weight <- weight / sum(weight)
  expected <- colSums(weight * cbind(grid$b0, grid$b1, log(grid$tau), first, grid$tau * first[, 1], second[, 4]))
  batch <- rowsum(unname(x), rep(1:48, each = 500)) / 500
  expect_lt(max(abs(colMeans(x) - expected) / (apply(batch, 2, stats::sd) / sqrt(48))), 4.5)
})

test_that("the weights and effects of a binomial likelihood have starts", {
  case <- binomial_case()
  model <- bt_regression(case$design, character(), list(), case$laws, auxiliary = case$auxiliary, gaussian = case$binding)
  starts <- list(btWeight = case$trials / 4, btEffect = numeric(10))
  expect_equal(.auxiliary_starts(model, NULL), starts, ignore_attr = TRUE)
  own <- list(btEffect = rep(1, 10), tau = 2)
  expect_equal(.auxiliary_starts(model, own)[c("btWeight", "btEffect", "tau")], c(starts[1], own), ignore_attr = TRUE)
  chains <- .auxiliary_starts(model, list(list(tau = 1), own))
  expect_equal(chains[[1]][c("tau", "btWeight", "btEffect")], c(list(tau = 1), starts), ignore_attr = TRUE)
  expect_equal(chains[[2]]$btEffect, own$btEffect)
  # Other models may use the names of the data.
  plain <- bt_model("model { y ~ dbin(p, btTrials) }", list(y = 2, btTrials = 4), list(p = prior("beta", list(1, 1))))
  expect_null(.auxiliary_starts(plain, NULL))
  design <- bt_design(~ x, data.frame(x = c(-1, 0, 1, 2)), scale = FALSE)
  normal <- prior("normal", list(0, 1))
  for (name in c("btTrials", "btRows", "btRowsExtra")) {
    reduced <- bt_regression(design, sprintf("z ~ dbin(p, %s)", name), stats::setNames(list(2, 4), c("z", name)),
                             c(stats::setNames(list(normal, normal), design$ids), list(sigma = prior("lognormal", list(0, 1)), p = prior("beta", list(1, 1)))),
                             gaussian = list(likelihood = bt_gaussian(design, c(.1, .4, -.3, .8))))
    expect_null(.auxiliary_starts(reduced, NULL))
  }
})

test_that("binomial likelihoods are checked", {
  case <- binomial_case()
  terms <- list(g = list(Z = matrix(1, 20, 1), group = case$group))
  bad <- "bt_invalid_model"
  expect_error(bt_binomial(case$design, case$y + .5, case$trials, random = terms), "whole number of successes", class = bad)
  expect_error(bt_binomial(case$design, case$trials + 1, case$trials, random = terms), "successes", class = bad)
  expect_error(bt_binomial(case$design, case$y, 0 * case$trials, random = terms), "trials", class = bad)
  expect_error(bt_binomial(case$design, case$y, case$trials, random = terms, max_work = 1), class = "bt_gaussian_work_error")
  bind <- function(...) bt_regression(case$design, character(), list(), case$laws, auxiliary = case$auxiliary,
                                      gaussian = utils::modifyList(case$binding, list(...)))
  expect_error(bind(sd = "tau"), class = bad)
  expect_error(bind(effects = case$binding$effects[-1]), "auxiliary law per group effect", class = bad)
  expect_error(bind(replay = character()), class = bad)

  # The reduction assumes standard normal innovations and the same design.
  wide <- case$auxiliary
  wide[[3]] <- prior("normal", list(0, 2))
  expect_error(bt_regression(case$design, character(), list(), case$laws, auxiliary = wide, gaussian = case$binding),
               "standard normal", class = bad)
  other <- bt_design(~ x, transform(case$data, x = 2 * x), scale = FALSE)
  expect_error(bt_regression(other, character(), list(), stats::setNames(case$laws, c(other$ids, "tau")),
                             auxiliary = case$auxiliary, gaussian = case$binding), "same design", class = bad)
})

test_that("joint budget updates reproduce the posterior of rare events", {
  skip_if_not_installed("rjags")
  set.seed(35)
  group <- rep(1:6, each = 4)
  data <- data.frame(x = stats::rnorm(24))
  trials <- rep(c(1, 4, 30, 60), 6)
  y <- stats::rbinom(24, trials, stats::plogis(-4 + .6 * data$x + stats::rnorm(6, 0, .5)[group]))
  design <- bt_design(~ x, data)
  X <- design$matrix
  effects <- sprintf("z%d", 1:6)
  half <- function(law) { law$weight <- .5; law }
  laws <- c(stats::setNames(list(prior("normal", list(-3, 1)), half(prior("normal", list(0, 1), prior_weights = 1))), design$ids),
            list(r = prior("beta", list(1, 3)), part = prior("beta", list(1, 1.5)), random = half(prior("point", list(1)))))
  code <- c("W <- r / (1 - r)", "slope <- sqrt(W * part) * coefficient2 / (abs(coefficient2) + equals(coefficient2, 0))",
            "loading <- sqrt(W * (1 - part)) * random")
  model <- bt_regression(design, code, list(), laws,
    nulls = c(stats::setNames(list(prior("point", list(0), prior_weights = .5)), design$ids[2]),
              list(random = prior("point", list(0), prior_weights = .5))),
    auxiliary = stats::setNames(rep(list(prior("normal", list(0, 1))), 6), effects),
    gaussian = list(likelihood = bt_binomial(design, y, trials, random = list(g = list(Z = matrix(1, 24, 1), group = group))),
      coefficients = c("coefficient1", "slope"), loadings = list(g = matrix("loading")), effects = effects,
      replay = c(sprintf("u[%d] <- loading * %s", 1:6, effects),
                 "for (i in 1:N) { y[i] ~ dbin(ilogit(coefficient1 * X[i,1] + slope * X[i,2] + u[g[i]]), trials[i]) }"),
      replay_data = list(y = y, trials = trials, g = group)))
  joint <- bt_gaussian_sampler(model, budget = list(r2 = "r", parts = "part", units = list(
    list(coefficients = design$ids[2], columns = 2L, map = matrix(1), gate = "x"), list(random = "random", rows = list(g = 1)))))
  fit <- bt_fit(model, chains = 2, sample = 15000, burnin = 500, adapt = 1000, seed = 6, silent = TRUE,
                samplers = list(gates = TRUE, blocks = TRUE, gaussian = joint))
  used <- names(fit$execution$samplers)
  expect_true("BayesTools::GaussianReduced" %in% used)
  expect_false("BayesTools::LogitWeights" %in% used)
  values <- function(b0, gate, r, part, sign, z) {
    W <- r / (1 - r)
    slope <- gate[, 1] * sqrt(W * part) * sign
    u <- gate[, 2] * sqrt(W * (1 - part)) * z
    cbind(b0, b0^2, gate, gate[, 1] * gate[, 2], r, log(W), part, slope, u[, 1:3], z[, 4], z[, 5]^2)
  }
  draws <- as.matrix(fit$population)
  x <- values(draws[, design$ids[1]], fit$events[, c("x", "random")] == 1, draws[, "r"], draws[, "part"],
              sign(draws[, design$ids[2]]), draws[, effects])

  # Means and errors of 1.6e7 independent draws from the prior, weighted by
  # the likelihood (effective sample size 205,000)
  expected <- c(-3.48604, 12.23652, .84285, .52734, .44014, .32770, -.91998, .49453, .43060, -.12052, .11340, .18027, -.25879, .95562)
  error <- c(.00086, .00670, .00040, .00105, .00121, .00054, .00268, .00046, .00109, .00129, .00142, .00139, .00213, .00315)
  batch <- rowsum(unname(x), rep(1:60, each = 500)) / 500
  expect_lt(max(abs(colMeans(x) - expected) / sqrt(error^2 + apply(batch, 2, stats::var) / 60)), 4.5)
})

test_that("a total is sampled over the flat likelihood of separated data", {
  skip_if_not_installed("rjags")
  # The coefficient sqrt(r / (1 - r)) has a uniform r and 100 trials on each
  # side of zero that the sign of x separates.
  data <- data.frame(x = rep(c(-1, 1), 20))
  design <- bt_design(~ x, data, scale = FALSE)
  X <- design$matrix
  model <- bt_regression(design, "slope <- sqrt(r / (1 - r)) * coefficient2 / abs(coefficient2)", list(),
    c(stats::setNames(list(prior("point", list(0)), prior("normal", list(0, 1))), design$ids), list(r = prior("beta", list(1, 1)))),
    gaussian = list(likelihood = bt_binomial(design, 5 * (data$x > 0), rep(5, 40)), coefficients = c("coefficient1", "slope"),
      effects = character(), replay = "for (i in 1:N) { y[i] ~ dbin(ilogit(slope * X[i,2]), 5) }", replay_data = list(y = 5 * (data$x > 0))))
  joint <- bt_gaussian_sampler(model, budget = list(r2 = "r", parts = character(), units = list(
    list(coefficients = design$ids[2], columns = 2L, map = matrix(1)))))
  fit <- bt_fit(model, chains = 2, sample = 10000, burnin = 500, adapt = 500, seed = 6, silent = TRUE,
                samplers = list(gaussian = joint))
  draws <- as.matrix(fit$population)
  slope <- sqrt(draws[, "r"] / (1 - draws[, "r"])) * sign(draws[, design$ids[2]])
  density <- function(b) stats::plogis(b)^200 * b / (1 + b^2)^2
  above <- function(at) stats::integrate(density, at, Inf, rel.tol = 1e-10)$value
  at <- c(5, 8, 12, 20)
  x <- outer(slope, at, ">")
  batch <- rowsum(1 * x, rep(1:40, each = 500)) / 500
  error <- apply(batch, 2, stats::sd) / sqrt(40)
  expect_lt(max(abs(colMeans(x) - vapply(at, above, 0) / above(0)) / error), 4.5)
  expect_lt(max(error), .012)
})
