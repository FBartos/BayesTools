test_that("relative log scales imply the conditional Gaussian scores and precisions", {
  y <- c(-.3, .7, 1.4)
  size <- c(2, 1, 4)
  mu <- c(.1, -.2, .5)
  ratio <- c(.6, 1.4, 1)
  average <- 1.3
  rows <- bt_rows(y, "gaussian", list(
    mu = list(design = bt_design(~ 1, data.frame(y))),
    sigma = list(design = bt_design(~ 1, data.frame(y), prefix = "sigma"))
  ), size = size, average = TRUE)
  # Fix the common multiplier from the weighted sum of squared scales.
  unit <- average * sqrt(sum(size) / sum(size * ratio^2))
  variance <- (unit * ratio)^2 / size
  parameters <- list(mu = matrix(mu), sigma = matrix(log(ratio) + 2), average = average)
  score <- bt_row_loglik(rows, parameters)
  expect_equal(drop(score), stats::dnorm(y, mu, sqrt(variance), log = TRUE), tolerance = 1e-12)
  forms <- .Call(BayesTools:::C_bt_row_draws, as.double(rows$data),
                 c(mu, parameters$sigma), log(average), 1L, 1L)
  expect_equal(drop(forms), c(1 / variance, y / variance), tolerance = 1e-12)
})

test_that("a correlated probit pair has its joint orthant probability", {
  y <- c(1, 0)
  rows <- bt_latent_gaussian(bt_design(~ 1, data.frame(y)), y, "probit")
  Z <- rbind(c(1, -.3), c(1, .7))
  L <- rbind(c(.45, 0), c(.2, .5))
  term <- list(Z = Z, loadings = array(L, c(1, 2, 2)))
  score <- bt_group_loglik(rows, matrix(0, 2, 1), c(1, 1), list(term))
  # Independent unit normal residuals plus the shared bivariate effect.
  # The angular width of the opposite-sign wedge is acos(rho).
  V <- diag(2) + Z %*% L %*% t(L) %*% t(Z)
  rho <- stats::cov2cor(V)[1, 2]
  probability <- acos(rho) / (2 * pi)
  expect_lt(abs(drop(score$values) - log(probability)), 1e-8)
})

test_that("mixing a binomial probability gives the beta-binomial mass", {
  y <- 0:5
  rows <- bt_rows(y, "beta_binomial", list(mu = list(design = bt_design(~ 1, data.frame(y)))),
                  size = rep(5, 6))
  parameters <- list(mu = matrix(log(2 / 3), 6, 1), phi = 5)
  mass <- vapply(y, function(k) {
    stats::integrate(function(p) stats::dbinom(k, 5, p) * stats::dbeta(p, 2, 3), 0, 1)$value
  }, numeric(1))
  expect_equal(drop(exp(bt_row_loglik(rows, parameters))), mass, tolerance = 1e-12)
})
