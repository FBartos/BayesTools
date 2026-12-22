# The oracle forms the complete covariance of the observations. It shares
# neither the reduction nor the factorization with the native calculation.
dense_loglik <- function(X, y, beta, sd, weights, offset, terms, loadings) {
  V <- diag(sd^2 / weights, length(y))
  for (b in seq_along(terms)) {
    L <- loadings[[b]]
    U <- sd * terms[[b]]$Z %*% L
    V <- V + tcrossprod(U) * outer(terms[[b]]$group, terms[[b]]$group, "==")
  }
  R <- chol(V)
  z <- backsolve(R, y - offset - drop(X %*% beta), transpose = TRUE)
  -0.5 * (length(y) * log(2 * pi) + sum(z^2)) - sum(log(diag(R)))
}

random_term <- function(Z, group, stem) {
  q <- ncol(Z)
  list(Z = Z, group = as.integer(group), loadings = outer(seq_len(q), seq_len(q), function(i, j) paste0(stem, "L", i, "x", j)),
       ids = outer(seq_len(max(group)), seq_len(q), function(g, k) paste0(stem, "g", g, "axis", k)))
}

random_loading <- function(q) {
  L <- matrix(stats::rnorm(q^2), q)
  L[upper.tri(L)] <- 0
  L
}

lower_values <- function(loadings) unlist(lapply(loadings, function(L) L[lower.tri(L, diag = TRUE)]))

compare_density <- function(design, terms, weights = NULL, offset = NULL, draws = 5L) {
  X <- design$matrix
  n <- nrow(X)
  y <- stats::rnorm(n, sd = 3)
  model <- bt_gaussian(design, y, weights = weights, offset = offset, random = terms)
  if (is.null(weights)) weights <- rep(1, n)
  if (is.null(offset)) offset <- rep(0, n)
  beta <- matrix(stats::rnorm(draws * ncol(X)), draws)
  sd <- exp(stats::rnorm(draws, sd = .5))
  loadings <- lapply(seq_len(draws), function(i) lapply(terms, function(term) random_loading(ncol(term$Z))))
  value <- bt_gaussian_loglik(model, beta, sd, if (length(terms)) do.call(rbind, lapply(loadings, lower_values)))
  expected <- vapply(seq_len(draws), function(i) {
    dense_loglik(X, y, beta[i, ], sd[i], weights, offset, terms, loadings[[i]])
  }, 0)
  expect_lt(max(abs(value - expected)), 1e-8)
}

test_that("the reduced likelihood equals the dense Gaussian density", {
  set.seed(1)
  n <- 60
  data <- data.frame(x = stats::rnorm(n), f = factor(sample(letters[1:3], n, TRUE)))
  design <- bt_design(~ x * f, data)
  a <- sample(rep(1:12, length.out = n))
  b <- sample(rep(1:7, length.out = n))
  nested <- match(a * 100 + rep(1:2, length.out = n), sort(unique(a * 100 + rep(1:2, length.out = n))))
  Z <- cbind(1, data$x)
  w <- stats::runif(n, .2, 4)
  o <- stats::rnorm(n)

  compare_density(design, list())
  compare_density(design, list(), w, o)
  compare_density(design, list(a = random_term(Z[, 1, drop = FALSE], a, "a")))
  compare_density(design, list(a = random_term(Z, a, "a")), w, o)
  compare_density(design, list(a = random_term(Z, a, "a"), b = random_term(Z[, 1, drop = FALSE], b, "b")), w)
  compare_density(design, list(a = random_term(Z, a, "a"), b = random_term(cbind(Z, data$x^2), b, "b"),
                               c = random_term(Z[, 2, drop = FALSE], nested, "c")), w, o)
})

test_that("the reduction needs no full-rank predictor matrix", {
  set.seed(2)
  data <- data.frame(x = stats::rnorm(8))
  data$copy <- data$x
  data$near <- data$x + 1e-9 * stats::rnorm(8)
  for (j in 1:9) data[[paste0("v", j)]] <- stats::rnorm(8)
  g <- c(1, 1, 2, 2, 3, 3, 4, 4)
  terms <- list(g = random_term(matrix(1, 8, 1), g, "g"))
  compare_density(bt_design(~ x + copy + near, data), terms)
  compare_density(bt_design(stats::reformulate(names(data)), data), terms)
})

test_that("closed and dominant covariance components keep their exact likelihood", {
  # Balanced one-way layout with known eigenvalues.
  groups <- 20
  size <- 5
  g <- rep(seq_len(groups), each = size)
  set.seed(3)
  y <- stats::rnorm(groups * size)
  design <- bt_design(~ 1, data.frame(y = y))
  model <- bt_gaussian(design, y, random = list(g = random_term(matrix(1, length(y), 1), g, "g")))
  oracle <- function(beta, sd, tau) {
    means <- tapply(y, g, mean)
    total <- sd^2 + size * tau^2
    -.5 * (length(y) * log(2 * pi) + groups * log(total) + groups * (size - 1) * log(sd^2) +
             sum((y - means[g])^2) / sd^2 + size * sum((means - beta)^2) / total)
  }
  for (tau in c(0, 1e-8, 1, 1e3, 1e5)) for (sd in c(.01, 1, 100)) {
    value <- bt_gaussian_loglik(model, matrix(.3), sd, matrix(tau / sd))
    expect_lt(abs(value - oracle(.3, sd, tau)), 1e-5 * max(1, abs(value) * 1e-3))
  }
  crossed <- list(a = random_term(cbind(1, y), g, "a"), b = random_term(matrix(1, length(y), 1), rep(1:size, groups), "b"))
  model <- bt_gaussian(design, y, random = crossed)
  L <- list(rbind(c(0, 0), c(0, .7)), matrix(0))
  expect_equal(bt_gaussian_loglik(model, matrix(.3), 1.2, matrix(lower_values(L), 1)),
               dense_loglik(design$matrix, y, .3, 1.2, rep(1, 100), rep(0, 100), crossed, L), tolerance = 1e-10)
})

test_that("a model above the work limit is refused before its factor is formed", {
  data <- expand.grid(a = 1:40, b = 1:40)
  terms <- lapply(c(a = "a", b = "b"), function(id) random_term(matrix(1, 1600, 1), data[[id]], id))
  design <- bt_design(~ 1, data)
  expect_error(bt_gaussian(design, stats::rnorm(1600), random = terms, max_work = 1e3), class = "bt_gaussian_work_error")
  expect_s3_class(bt_gaussian(design, stats::rnorm(1600), random = terms), "bt_gaussian")
})

test_that("sampling and evidence use the integrated likelihood", {
  skip_if_not_installed("rjags")
  set.seed(4)
  g <- rep(1:15, each = 4)
  data <- data.frame(x = stats::rnorm(60))
  y <- .5 + .4 * data$x + stats::rnorm(15)[g] + stats::rnorm(60, sd = .8)
  design <- bt_design(~ x, data)
  term <- random_term(matrix(1, 60, 1), g, "g")
  term$loadings[] <- "tau/sigma"
  gaussian <- bt_gaussian(design, y, random = list(g = term))
  laws <- c(setNames(list(prior("normal", list(0, 2)), prior("normal", list(0, 1))), design$ids),
            list(sigma = prior("normal", list(0, 1), list(0, Inf)), tau = prior("normal", list(0, 1), list(0, Inf))))
  model <- bt_regression(design, character(), list(), laws, gaussian = gaussian)
  fit <- bt_fit(model, chains = 2, sample = 4000, burnin = 1000, adapt = 500, seed = 1, silent = TRUE)
  draws <- as.matrix(fit$population)

  # Integrate the coefficients too and use a two-dimensional grid.
  S <- diag(c(4, 1))
  X <- design$matrix
  G <- outer(g, g, "==")
  target <- function(sigma, tau) {
    V <- X %*% S %*% t(X) + tau^2 * G + diag(sigma^2, 60)
    R <- chol(V)
    exp(-.5 * (60 * log(2 * pi) + sum(backsolve(R, y, transpose = TRUE)^2)) - sum(log(diag(R))) + 80) *
      4 * stats::dnorm(sigma) * stats::dnorm(tau)
  }
  nodes <- 40
  J <- diag(0, nodes)
  i <- seq_len(nodes - 1)
  J[cbind(i, i + 1)] <- J[cbind(i + 1, i)] <- i / sqrt(4 * i^2 - 1)
  legendre <- eigen(J, symmetric = TRUE)
  rule <- list(x = (legendre$values + 1) / 2, w = legendre$vectors[1, ]^2)
  s <- .3 + rule$x * 1.5
  u <- rule$x * 4
  grid <- outer(s, u, Vectorize(target)) * outer(rule$w * 1.5, rule$w * 4)
  evidence <- log(sum(grid)) - 80
  expect_lt(abs(bt_bridge(fit, seed = 1)$logml - evidence), .02)
  expect_lt(abs(mean(draws[, "tau"]) - sum(grid %*% u) / sum(grid)), .03)
  expect_lt(abs(mean(draws[, "sigma"]) - sum(s * rowSums(grid)) / sum(grid)), .01)

  # E(z | y) and its precision from the direct normal equation.
  effects <- bt_gaussian_effects(gaussian, draws[, design$ids], draws[, "sigma"], draws[, "tau", drop = FALSE] / draws[, "sigma"])
  expect_identical(colnames(effects), c(term$ids))
  ratio <- draws[, "tau"] / draws[, "sigma"]^2
  precision <- 1 + 4 * ratio * draws[, "tau"]
  residual <- y - X %*% t(draws[, design$ids])
  expected <- ratio * t(rowsum(residual, g)) / precision
  standardized <- (effects - expected) * sqrt(precision)
  expect_lt(abs(mean(standardized)), 4 / sqrt(length(standardized)))
  expect_lt(abs(stats::var(c(standardized)) - 1), 4 * sqrt(2 / length(standardized)))
})

test_that("group effects follow their joint conditional law under crossed terms", {
  set.seed(5)
  n <- 40
  x <- stats::rnorm(n)
  a <- rep(1:5, 8)
  b <- rep(1:4, each = 10)
  terms <- list(a = random_term(cbind(1, x), a, "a"), b = random_term(matrix(1, n, 1), b, "b"))
  design <- bt_design(~ x, data.frame(x = x))
  y <- stats::rnorm(n)
  w <- stats::runif(n, .5, 2)
  model <- bt_gaussian(design, y, weights = w, random = terms)
  L <- list(rbind(c(.8, 0), c(-.5, .6)), matrix(1.1))
  beta <- c(.2, -.3)
  sd <- .7
  draws <- 40000
  z <- bt_gaussian_effects(model, matrix(beta, draws, 2, byrow = TRUE), rep(sd, draws),
                           matrix(lower_values(L), draws, 4, byrow = TRUE))
  # Columns follow terms, then random coefficients, then groups.
  U <- sd * cbind(kronecker(t(L[[1]][1, ]), outer(a, 1:5, "==")) + x * kronecker(t(L[[1]][2, ]), outer(a, 1:5, "==")),
                  L[[2]][1] * outer(b, 1:4, "=="))
  precision <- diag(ncol(U)) + crossprod(U, w * U) / sd^2
  covariance <- solve(precision)
  mean <- drop(covariance %*% crossprod(U, w * (y - design$matrix %*% beta)) / sd^2)
  spread <- sqrt(diag(covariance))
  expect_lt(max(abs(colMeans(z) - mean) / spread), 4.5 / sqrt(draws))
  observed <- stats::cov(z) / outer(spread, spread)
  expect_lt(max(abs(observed - covariance / outer(spread, spread))), 4.5 * sqrt(2 / draws))
})
