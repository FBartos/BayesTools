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
  precision <- matrix(stats::rexp(p * draws), p)
  precision[sample(length(precision), 12)] <- NA
  precision[5:7, ] <- 0
  precision[6, 1:2] <- NA
  linear <- precision * stats::rnorm(length(precision))
  gram <- crossprod(matrix(stats::rnorm(9), 3))
  scale <- stats::rexp(draws)
  weights <- cbind(stats::rnorm(p), c(0, 1, rep(0, p - 2)))
  # Integrated group effects, or an offset of every draw
  for (random in list(terms, list())) {
    gaussian <- bt_gaussian(design, y, weights = w, offset = offset, random = random)
    L <- lapply(seq_len(draws), function(i) lapply(random, function(term) random_loading(ncol(term$Z))))
    loadings <- if (length(random)) vapply(L, lower_values, numeric(4)) else matrix(0, 0, draws)
    shift <- matrix(if (length(random)) 0 else stats::rnorm(n * draws), n, draws)
    value <- .Call(BayesTools:::C_bt_gaussian_conditional, gaussian$plan, theta, multiplier, sd, loadings, precision, linear,
                   list(list(columns = 4:6, gram = as.numeric(gram), scale = scale)), weights, NULL,
                   if (!length(random)) crossprod(X * w, shift))
    for (i in seq_len(draws)) {
      V <- diag(sd[i]^2 / w)
      for (id in names(random)) {
        V <- V + sd[i]^2 * tcrossprod(random[[id]]$Z %*% L[[i]][[id]]) * outer(random[[id]]$group, random[[id]]$group, "==")
      }
      M <- X %*% diag(multiplier[, i])
      free <- !is.na(precision[, i])
      A <- crossprod(M, solve(V, M)) + diag(ifelse(free, precision[, i], 0))
      A[5:7, 5:7] <- A[5:7, 5:7] + scale[i] * gram
      b <- crossprod(M, solve(V, y - offset - shift[, i] - M[, !free, drop = FALSE] %*% theta[!free, i])) + ifelse(free, linear[, i], 0)
      covariance <- solve(A[free, free])
      expected <- vapply(1:2, function(k) {
        c(sum(weights[free, k] * covariance %*% b[free]) + sum(weights[!free, k] * theta[!free, i]),
          sqrt(sum(weights[free, k] * covariance %*% weights[free, k])))
      }, c(0, 0))
      expect_lt(max(abs(value[, i] - expected)), 1e-9)
    }
  }
})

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
  expect_equal(out$event, mean(event))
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
  expect_error(bt_gaussian_ordinate(fit, case$binding$likelihood, stats::setNames(1, ids[2]), 0, loadings = draws[, "tau", drop = FALSE]),
               "innovations")
})
