batch_error <- function(x, size = 100L) {
  count <- nrow(x) %/% size
  means <- rowsum(unname(x[seq_len(size * count), , drop = FALSE]), rep(seq_len(count), each = size)) / size
  sqrt(apply(means, 2, stats::var) / count)
}

# log marginal likelihood of exp(e'g - e'P e/2) for e ~ N(m, V), and the mean of e
normal_cell <- function(P, g, m, V) {
  if (!length(g)) return(list(log = 0, mean = numeric()))
  L <- solve(V)
  A <- P + L
  b <- g + L %*% m
  mean <- drop(solve(A, b))
  list(log = .5 * sum(b * mean) - .5 * sum(m * (L %*% m)) -
         .5 * as.numeric(determinant(A)$modulus + determinant(V)$modulus), mean = mean)
}

normal_chain <- function(columns, units, odds, scales, gram, P, g, sd, n) {
  t(.Call(BayesTools:::C_bt_normal_chain, columns, lapply(units, as.integer), odds, scales, as.numeric(gram), P, g, sd, as.integer(n)))
}

test_that("collapsed gates and a shared scale reproduce enumeration", {
  set.seed(11)
  X <- scale(matrix(stats::rnorm(150), 30) %*% chol(.5 + .5 * diag(5)), scale = FALSE)
  y <- X %*% c(.5, 0, .3, .3, 0) + stats::rnorm(30)
  P <- crossprod(X)
  g <- drop(crossprod(X, y))
  G <- crossprod(X) / 30
  units <- list(0L, 1L, 2:3, 4L)
  odds <- c(0, -.5, .5, 1)
  grid <- seq(-7, 8, length.out = 201)
  prior <- -grid - exp(-2 * grid) / 16
  states <- as.matrix(expand.grid(rep(list(0:1), 4)))
  cells <- lapply(seq_len(16), function(i) {
    S <- unlist(units[states[i, ] == 1]) + 1L
    t(vapply(grid, function(at) {
      x <- normal_cell(P[S, S, drop = FALSE], g[S], 0 * S, exp(2 * at) * solve(G[S, S, drop = FALSE]))
      c(x$log, replace(numeric(5), S, x$mean))
    }, numeric(6)))
  })
  weight <- vapply(cells, function(x) x[, 1L], grid) + prior + rep(states %*% odds, each = length(grid))
  weight <- exp(weight - max(weight)) / sum(exp(weight - max(weight)))
  exact <- c(colSums(weight) %*% states, sum(rowSums(weight) * grid),
             Reduce(`+`, lapply(1:16, function(i) colSums(weight[, i] * cells[[i]][, -1L]))))
  draws <- normal_chain(list(at = 0:4, base = rep(1, 5), mean = numeric(5), raw = rep(FALSE, 5)), units, odds,
                        list(list(columns = 0:4, df = 0, a = .5, b = 1/16)), G, P, g, 1, 40000)
  # Every second update runs in the reversed order.
  for (rows in list(seq(1, 40000, 2), seq(2, 40000, 2))) {
    x <- draws[rows, ]
    expect_lt(max(abs(colMeans(x) - exact) / batch_error(x)), 4)
  }
})

test_that("t and Laplace priors, prior means and raw units reproduce numerical integration", {
  P <- matrix(c(9, 4, -2, 4, 7, 1, -2, 1, 5), 3)
  g <- c(6, 3, -2)
  sd <- 2
  mean <- c(0, .5, 1) * c(1/2, 1/2, 1)
  base <- c(1, .7, 1.5) * c(1/2, 1/2, 1)
  odds <- c(.3, -.2)
  grid <- seq(-14, 14, length.out = 561)
  for (df in c(1.5, -1)) {   # -1 denotes the Laplace prior
    latent <- if (df > 0) -df * grid - df / 2 * exp(-2 * grid) else 2 * grid - exp(2 * grid)
    latent <- exp(latent - max(latent)) / sum(exp(latent - max(latent)))
    total <- 0
    sum <- numeric(5)
    for (i in 1:4) {
      open <- c(i %in% c(2, 4), i > 2)
      S <- which(c(open, TRUE))
      for (u in if (open[1]) which(latent > 1e-12) else 1L) {
        scale <- base * c(exp(grid[u]), 1, 1)
        x <- normal_cell(P[S, S, drop = FALSE], g[S], mean[S], diag(scale[S]^2, length(S)))
        w <- exp(x$log + sum(odds[open])) * if (open[1]) latent[u] else 1
        total <- total + w
        sum <- sum + w * c(open, replace(numeric(3), S, x$mean))
      }
    }
    set.seed(12)
    draws <- normal_chain(list(at = 0:2, base = c(1, .7, 1.5), mean = c(0, .5, 1), raw = c(TRUE, TRUE, FALSE)), as.list(0:2),
                          c(odds, Inf), list(list(columns = 0L, df = df, a = 0, b = 0)), numeric(), P, g, sd, 40000)
    x <- draws[, c(1, 2, 5:7)]
    expect_true(all(draws[, 3] == 1))
    expect_lt(max(abs(colMeans(x) - sum / total) / batch_error(x)), 4)
  }
})

test_that("scales without information follow their prior", {
  set.seed(13)
  draws <- normal_chain(list(at = 0:1, base = c(1, 1), mean = c(0, 0), raw = c(FALSE, FALSE)), list(0L, 1L), c(0, 1),
                        list(list(columns = 0:1, df = 0, a = .2, b = .1)), matrix(c(1, .8, .8, 1), 2), matrix(0, 2, 2), numeric(2), 1, 40000)
  x <- cbind(draws[, 1:2], stats::pgamma(exp(-2 * draws[, 3]), .2, .1))
  x <- cbind(x, x[, 3]^2)
  expect_lt(max(abs(colMeans(x) - c(.5, stats::plogis(1), 1/2, 1/3)) / batch_error(x)), 4)
})
