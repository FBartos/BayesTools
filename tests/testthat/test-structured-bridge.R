test_that("a structured bridge recovers marginal likelihoods on the observation scale", {
  y <- c(.25, .6, -.2)
  d <- bt_design(~ g, data.frame(g = factor(letters[1:3])), contrast = "cumulative")
  likelihood <- "for(i in 1:N){ y[i] ~ dnorm(eta[i],1) }"
  score <- function(theta) sum(stats::dnorm(y, d$matrix %*% theta[d$ids], 1, log = TRUE))
  model <- bt_regression(d, likelihood, list(y = y),
    list(intercept = prior("point", list(0)),
         g = prior_ordered(prior("point", list(.8)), list(alpha = c(2, 3)))))
  fit <- bt_fit(model, chains = 2L, adapt = 2000L, burnin = 100L, sample = 2000L, seed = 49L)
  integrated <- stats::integrate(function(s) stats::dnorm(y[2], .8 * s) * stats::dbeta(s, 2, 3),
                                 0, 1)$value
  expected <- log(integrated) + sum(stats::dnorm(y[c(1, 3)], c(0, .8), 1, log = TRUE))
  expect_lt(abs(bt_bridge(fit, score, seed = 321L)$logml - expected), .03)
  expect_equal(bt_bridge(fit,seed=321L)$logml,bt_bridge(fit,score,seed=321L)$logml,tolerance=1e-8)

  d <- bt_design(~x, data.frame(x = c(-1, 0, 1)))
  model <- bt_regression(d, likelihood, list(y = y),
    list(intercept = prior("point", list(0)), x = prior_regularized("ridge", .5)))
  fit <- bt_fit(model, chains = 2L, adapt = 1000L, burnin = 100L, sample = 1000L, seed = 49L)
  V <- diag(3) + .25 * tcrossprod(d$matrix[, 2L])
  expected <- -.5 * (3 * log(2 * pi) + log(det(V)) + sum(y * solve(V, y)))
  expect_lt(abs(bt_bridge(fit, score, seed = 321L)$logml - expected), .02)
})

test_that("the structured bridge retains each simplex and global scale exactly once", {
  d <- bt_design(~g*x + z, data.frame(g = factor(rep(letters[1:4], 3)), x = 1:12, z = (1:12)^2),
                 contrast = "cumulative")
  law <- prior_ordered(prior("normal", list(0, 1)), list(alpha = c(1, 2, 3)), id = "linked")
  for (family in c("lasso", "horseshoe")) {
    scale <- prior("normal", list(0, .25), list(0, Inf))
    regular <- prior_regularized(family, scale, terms = c("x", "z"),
                                 slab_scale = if (family == "horseshoe") 2)
    laws <- list(intercept = prior("point", list(0)), g = law, "g:x" = law, slopes = regular)
    model <- bt_regression(d, "for(i in 1:N){ y[i] ~ dnorm(eta[i],1) }", list(y = rep(0,12)), laws)
    set.seed(138)
    x <- as.matrix(bt_structured_rng(d, laws, 24L))
    x <- cbind(x, mu_intercept = 0)
    mapped <- .structured_bridge(model$structured, model$priors, x[, d$ids], x)
    expect_length(grep("^ordered_share", names(mapped$laws)), 2L)
    expect_length(grep("^regularization_scale", names(mapped$laws)), 1L)
    recovered <- t(apply(mapped$block, 1L, .bridge_coefficients, mapping = mapped$mapping))
    expect_equal(unname(recovered), unname(x[, d$ids]), tolerance = 1e-10)
  }
})

test_that("an interaction of two ordered factors has the evidence and the posterior of its product", {
  cells <- expand.grid(a = factor(1:3), b = factor(1:3))
  y <- c(-.2, .1, .4, .3, .2, .9, .1, .8, 1.6)
  d <- bt_design(~ a * b, cells, contrast = "cumulative")
  model <- bt_regression(d, "for(i in 1:N){ y[i] ~ dnorm(eta[i],4) }", list(y = y),
    list(intercept = prior("point", list(0)), a = prior_ordered(prior("normal", list(0, .5))),
         b = prior_ordered(prior("point", list(.4)), c(.3, .7)),
         "a:b" = prior_ordered(prior("normal", list(0, 1)), list(a = list(alpha = c(2, 1))))))
  fit <- bt_fit(model, chains = 2L, adapt = 1000L, burnin = 500L, sample = 4000L, seed = 3L)
  # The totals are normal given the shares of a, and those of a and b in a:b.
  nodes <- (seq_len(24) - .5) / 24
  grid <- expand.grid(s = nodes, u = stats::qbeta(nodes, 2, 1), v = nodes)
  effect <- function(first) cbind(0, first, 1)
  A <- effect(grid$s)[, rep(1:3, 3)]
  AB <- effect(grid$u)[, rep(1:3, 3)] * effect(grid$v)[, rep(1:3, each = 3)]
  residual <- y - .4 * c(0, .3, 1)[rep(1:3, each = 3)]
  parts <- vapply(seq_len(nrow(grid)), function(i) {
    X <- cbind(A[i, ], AB[i, ])
    precision <- crossprod(X) * 4 + diag(c(4, 1))
    b <- drop(solve(precision, crossprod(X, residual) * 4))
    root <- determinant(precision)$modulus
    c(sum(stats::dnorm(residual, 0, .5, log = TRUE)) + (sum(b * (precision %*% b)) + log(4) - root) / 2, b[2], grid$u[i] * grid$v[i] * b[2])
  }, numeric(3))
  weight <- exp(parts[1, ] - max(parts[1, ]))
  expect_lt(abs(bt_bridge(fit, seed = 1L)$logml - max(parts[1, ]) - log(mean(weight))), .03)
  draws <- cbind(bt_structured_draws(fit, "a:b", "total"), bt_structured_draws(fit, "a:b", "levels")[, "a:b[2,2]"])
  error <- apply(draws, 2L, stats::sd) / sqrt(bt_chain_stats(draws, rep(1:2, each = 4000))$ESS)
  expect_lt(max(abs(colMeans(draws) - parts[2:3, ] %*% weight / sum(weight)) / error), 4)
  expect_identical(colnames(bt_structured_draws(fit, "a:b", "allocation")),
                   c("ordered_share_3[1]", "ordered_share_3[2]", "ordered_share_4[1]", "ordered_share_4[2]"))
})
