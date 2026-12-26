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

random_term <- function(Z, group) {
  list(Z = Z, group = as.integer(group))
}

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
  compare_density(design, list(a = random_term(Z[, 1, drop = FALSE], a)))
  compare_density(design, list(a = random_term(Z, a)), w, o)
  compare_density(design, list(a = random_term(Z, a), b = random_term(Z[, 1, drop = FALSE], b)), w)
  compare_density(design, list(a = random_term(Z, a), b = random_term(cbind(Z, data$x^2), b),
                               c = random_term(Z[, 2, drop = FALSE], nested)), w, o)
})

test_that("observations can belong to several groups or to related ones", {
  set.seed(6)
  n <- 50
  data <- data.frame(x = stats::rnorm(n), g = sample(rep(1:9, length.out = n)))
  design <- bt_design(~ x, data)
  Z <- cbind(1, data$x)
  indicator <- outer(data$g, 1:9, "==") + 0
  two <- .4 * indicator + .6 * indicator[sample(n), ]
  related <- stats::cov2cor(crossprod(matrix(stats::rnorm(90), 10)))
  root <- indicator %*% t(chol(related))
  y <- stats::rnorm(n, sd = 2)
  w <- stats::runif(n, .5, 2)
  terms <- list(a = list(Z = Z, members = two), b = list(Z = Z[, 1, drop = FALSE], group = rep(1:5, 10)), c = list(Z = Z, members = root))
  model <- bt_gaussian(design, y, weights = w, random = terms)
  expect_identical(c(model$size, model$groups), c(a = 2L, b = 1L, c = 2L, a = 9L, b = 5L, c = 9L))
  A <- list(random_loading(2L), random_loading(1L), random_loading(2L))
  covariance <- diag(1 / w) + tcrossprod(two) * (Z %*% tcrossprod(A[[1L]]) %*% t(Z)) + outer(rep(1:5, 10), rep(1:5, 10), "==") * A[[2L]][1L]^2 +
    related[data$g, data$g] * (Z %*% tcrossprod(A[[3L]]) %*% t(Z))
  beta <- c(.3, -.4)
  loadings <- lower_values(A)
  R <- chol(.49 * covariance)
  residual <- y - drop(design$matrix %*% beta)
  expect_equal(bt_gaussian_loglik(model, rbind(beta), .7, rbind(loadings)),
               -sum(log(diag(R))) - n * log(2 * pi) / 2 - sum(backsolve(R, residual, transpose = TRUE)^2) / 2)

  # The effects have their conditional mean and covariance.
  draws <- 4000L
  z <- bt_gaussian_effects(model, matrix(beta, draws, 2, byrow = TRUE), rep(.7, draws), matrix(loadings, draws, length(loadings), byrow = TRUE), seed = 1)
  expect_identical(colnames(z)[c(1, 2, 10, 19, 24)], c("a[1,1]", "a[2,1]", "a[1,2]", "b[1,1]", "c[1,1]"))
  rows <- function(members, Z, A) do.call(cbind, lapply(seq_len(ncol(A)), function(j) drop(Z %*% A[, j]) * members))
  loading <- .7 * cbind(rows(two, Z, A[[1L]]), rows(outer(rep(1:5, 10), 1:5, "=="), Z[, 1, drop = FALSE], A[[2L]]), rows(root, Z, A[[3L]]))
  variance <- solve(diag(ncol(loading)) + crossprod(loading, loading * w / .49))
  mean <- drop(variance %*% crossprod(loading, residual * w / .49))
  expect_lt(max(abs(colMeans(z) - mean) / sqrt(diag(variance) / draws)), 4.5)
  expect_lt(max(abs(stats::cov(z) - variance)), .1)

  for (members in list(two[-1, ], two * NA, cbind(two, 0), "a")) {
    expect_error(bt_gaussian(design, y, random = list(a = list(Z = Z, members = members))), "'members'", class = "bt_invalid_model")
  }
})

test_that("the reduction needs no full-rank predictor matrix", {
  set.seed(2)
  data <- data.frame(x = stats::rnorm(8))
  data$copy <- data$x
  data$near <- data$x + 1e-9 * stats::rnorm(8)
  for (j in 1:9) data[[paste0("v", j)]] <- stats::rnorm(8)
  g <- c(1, 1, 2, 2, 3, 3, 4, 4)
  terms <- list(g = random_term(matrix(1, 8, 1), g))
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
  model <- bt_gaussian(design, y, random = list(g = random_term(matrix(1, length(y), 1), g)))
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
  crossed <- list(a = random_term(cbind(1, y), g), b = random_term(matrix(1, length(y), 1), rep(1:size, groups)))
  model <- bt_gaussian(design, y, random = crossed)
  L <- list(rbind(c(0, 0), c(0, .7)), matrix(0))
  expect_equal(bt_gaussian_loglik(model, matrix(.3), 1.2, matrix(lower_values(L), 1)),
               dense_loglik(design$matrix, y, .3, 1.2, rep(1, 100), rep(0, 100), crossed, L), tolerance = 1e-10)
})

test_that("a model above the work limit is refused before its factor is formed", {
  data <- expand.grid(a = 1:40, b = 1:40)
  terms <- lapply(c(a = "a", b = "b"), function(id) random_term(matrix(1, 1600, 1), data[[id]]))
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
  term <- random_term(matrix(1, 60, 1), g)
  gaussian <- bt_gaussian(design, y, random = list(g = term))
  laws <- c(setNames(list(prior("normal", list(0, 2)), prior("normal", list(0, 1))), design$ids),
            list(sigma = prior("normal", list(0, 1), list(0, Inf)), tau = prior("normal", list(0, 1), list(0, Inf))))
  model <- bt_regression(design, character(), list(), laws,
                         gaussian = list(likelihood = gaussian, loadings = list(g = matrix("tau/sigma"))))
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
  expect_identical(colnames(effects), sprintf("g[%d,1]", 1:15))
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
  terms <- list(a = random_term(cbind(1, x), a), b = random_term(matrix(1, n, 1), b))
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
