# Two groups, a half-normal SD when included and equal prior gate odds.
row_gate_draws <- function(rows, predictor, fixed, scalars) {
  normal <- prior("normal", list(0, 1))
  model <- bt_regression(rows$design, character(), list(),
    c(stats::setNames(fixed, rows$design$ids), list(tau = prior("normal", list(0, 1), list(0, Inf)))),
    nulls = list(tau = prior("point", list(0))), auxiliary = list(z1 = normal, z2 = normal),
    gaussian = list(likelihood = rows, loadings = list(g = matrix("tau")),
                    effects = c("z1", "z2"), scalars = scalars))
  sampler <- bt_gaussian_sampler(model, if (predictor == "sigma") character(),
    loadings = list(tau = list(rows = list(g = 1))), predictor = predictor)
  fit <- bt_fit(model, chains = 1, sample = 12000, burnin = 300, adapt = 500, seed = 193,
                silent = TRUE, samplers = list(gaussian = sampler))
  cbind(as.matrix(fit$population), open = fit$events[, "tau"])
}

# Consecutive batches allow for autocorrelation in the fixed-seed chain.
check_row_moments <- function(draws, expected) {
  batch <- rowsum(draws, rep(1:40, each = nrow(draws) / 40)) / (nrow(draws) / 40)
  se <- apply(batch, 2, stats::sd) / sqrt(40)
  expect_lt(max(abs(colMeans(draws) - expected) / se), 5)
}

test_that("a Gaussian row gate and its effects agree with dense Gaussian conditioning", {
  skip_if_not_installed("rjags")
  y <- c(-1.3, -1.6, -.4, .5, 1.1, 1.4)
  size <- c(.5, 1, 2, 1, 1.5, 1)
  group <- rep(1:2, each = 3)
  mu <- list(design = bt_design(~ 1, data.frame(y)), random = list(g = list(Z = matrix(1, 6), group = group)))
  rows <- bt_rows(y, "gaussian", list(mu = mu), size = size)
  draws <- row_gate_draws(rows, "mu", list(prior("normal", list(0, 1))), list(sigma = .8))

  # Integrate the intercept and both innovations jointly, then the open SD.
  moments <- function(tau) {
    X <- cbind(1, tau * (group == 1), tau * (group == 2))
    V <- tcrossprod(X) + diag(.8^2 / size)
    score <- solve(V, y)
    density <- exp(-sum(y * score) / 2) / sqrt(det(V))
    mean <- drop(crossprod(X, score))
    variance <- diag(3) - crossprod(X, solve(V, X))
    density * c(1, mean[1], mean[2], variance[2, 2] + mean[2]^2)
  }
  open <- vapply(1:4, function(j) stats::integrate(Vectorize(function(tau) {
    2 * stats::dnorm(tau) * moments(tau)[j]
  }), 0, 8, rel.tol = 1e-9)$value, 0)
  both <- moments(0) + open
  check_row_moments(cbind(draws[, c("open", rows$design$ids, "z1")], draws[, "z1"]^2),
                    c(open[1], both[-1]) / both[1])
})

test_that("a gate on normalized Gaussian scales agrees with contrast quadrature", {
  skip_if_not_installed("rjags")
  y <- c(-.2, .15, -.3, 1.1, -1.4, 1.5)
  size <- c(1, 2, .5, 1, .5, 1)
  group <- rep(1:2, each = 3)
  mu <- list(design = bt_design(~ 1, data.frame(y)))
  sigma <- list(design = bt_design(~ 1, data.frame(y), prefix = "sigma"),
                random = list(g = list(Z = matrix(1, 6), group = group)))
  rows <- bt_rows(y, "gaussian", list(mu = mu, sigma = sigma), size = size, average = TRUE)
  draws <- row_gate_draws(rows, "sigma", rep(list(prior("point", list(0))), 2), list(average = 1.2))

  # The common innovation integrates to one. The independent contrast
  # d = (z1 - z2)/sqrt(2) is standard normal under either gate state.
  likelihood <- function(tau, d) {
    ratio <- exp(sqrt(2) * tau * d)
    second <- 1.2 * sqrt(sum(size) / (sum(size[1:3]) * ratio^2 + sum(size[4:6])))
    value <- 1
    for (i in seq_along(y)) {
      sd <- if (group[i] == 1) ratio * second else second
      value <- value * stats::dnorm(y[i], 0, sd / sqrt(size[i]))
    }
    value
  }
  # Midpoint quadrature out to eight prior SDs in both coordinates.
  h <- .025
  tau <- seq(h / 2, 8, by = h)
  d <- c(-rev(tau), tau)
  mass <- outer(tau, d, likelihood) * outer(2 * stats::dnorm(tau), stats::dnorm(d)) * h^2
  total <- likelihood(0, 0) + sum(mass)
  check_row_moments(cbind(draws[, c("open", "tau")], (draws[, "z1"] - draws[, "z2"]) / sqrt(2)),
                    c(sum(mass), sum(tau * rowSums(mass)), sum(d * colSums(mass))) / total)
})

# Two groups with an effect at x = 0 and its change at x = 1. The loadings of the
# change are functions of one parameter with the given prior.
pair_counts <- c(8, 1, 22, 25)
pair_chance <- function(eta) -expm1(-exp(eta))
pair_draws <- function(slope, law, ...) {
  rows <- bt_rows(pair_counts, "cloglog", list(mu = list(design = bt_design(~ 1, data.frame(y = pair_counts)),
    random = list(g = list(Z = cbind(1, c(0, 1, 0, 1)), group = c(1, 1, 2, 2))))), size = rep(25, 4))
  z <- paste0("z", 1:4)
  model <- bt_regression(rows$design, character(), list(),
    c(stats::setNames(list(prior("point", list(0))), rows$design$ids), law),
    auxiliary = stats::setNames(rep(list(prior("normal", list(0, 1))), 4), z),
    gaussian = list(likelihood = rows, loadings = list(g = matrix(c("1", slope[1], "0", slope[2]), 2)), effects = z))
  sampler <- bt_gaussian_sampler(model, character(), predictor = "mu", ...)
  fit <- bt_fit(model, chains = 1, sample = 12000, burnin = 300, adapt = 500, seed = 193, silent = TRUE,
                samplers = list(gaussian = sampler))
  as.matrix(fit$population)[, names(law)]
}

test_that("the SD of an effect that follows from another one has the exact posterior", {
  # Both effects of a group have one innovation u, so the predictor is
  # (1 + tau x) u and no change of tau keeps both effects.
  h <- .02
  tau <- seq(h / 2, 8, by = h)
  u <- c(-rev(tau), tau)
  pair <- function(y) {
    first <- dnorm(u) * dbinom(y[1], 25, pair_chance(u)) * h
    vapply(tau, function(b) sum(first * dbinom(y[2], 25, pair_chance((1 + b) * u))), 0)
  }
  draws <- pair_draws(c("tau", "0"), list(tau = prior("normal", list(0, 1), list(0, Inf))), loadings = list(tau = list(rows = list(g = 2))))
  check_row_moments(cbind(tau = draws), weighted.mean(tau, dnorm(tau) * pair(pair_counts[1:2]) * pair(pair_counts[3:4])))
})

test_that("a correlation that reaches one has the exact posterior", {
  # The correlation min(2 rho, 1) is one for half of the prior, where both
  # effects of a group share an innovation. Integrate the innovations on a grid.
  h <- .08
  u <- seq(-8 + h / 2, 8, by = h)
  likelihood <- function(r) {
    eta <- outer((1 + r) * u, sqrt(1 - r^2) * u, "+")
    pair <- function(y) {
      first <- dnorm(u) * dbinom(y[1], 25, pair_chance(u)) * h
      sum(first * (dbinom(y[2], 25, pair_chance(eta)) %*% (dnorm(u) * h)))
    }
    pair(pair_counts[1:2]) * pair(pair_counts[3:4])
  }
  below <- stats::integrate(Vectorize(likelihood), 0, 1, rel.tol = 1e-6)$value
  draws <- pair_draws(c("min(2*rho,1)", "sqrt(1-min(2*rho,1)^2)"), list(rho = prior("uniform", list(0, 1))), correlations = c(rho = "g"))
  check_row_moments(cbind(one = as.numeric(draws >= .5)), likelihood(1) / (likelihood(1) + below))
})
