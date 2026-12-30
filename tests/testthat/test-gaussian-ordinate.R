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
  for (random in list(terms, list())) for (multiplied in c(FALSE, TRUE)) {
    gaussian <- bt_gaussian(design, y, weights = w, offset = offset, random = random)
    L <- lapply(seq_len(draws), function(i) lapply(random, function(term) random_loading(ncol(term$Z))))
    loadings <- if (length(random)) vapply(L, lower_values, numeric(4)) else matrix(0, 0, draws)
    shift <- matrix(if (length(random)) 0 else stats::rnorm(n * draws), n, draws)
    law <- .Call(BayesTools:::C_bt_gaussian_conditional, gaussian$plan, theta, multiplier, sd, loadings, precision, linear, value,
                 states, weights, list(list(columns = 4:6, gram = as.numeric(gram), scale = scale)), NULL,
                 if (!length(random)) crossprod(X * w, shift), multiplied, NULL, NULL)
    for (i in seq_len(draws)) {
      V <- diag(sd[i]^2 / w)
      for (id in names(random)) {
        V <- V + sd[i]^2 * tcrossprod(random[[id]]$Z %*% L[[i]][[id]]) * outer(random[[id]]$group, random[[id]]$group, "==")
      }
      M <- X %*% diag(multiplier[, i])
      contrast <- if (multiplied) weights * multiplier[, i] else weights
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
        c(sum(contrast[free, k] * mean) + sum((contrast[, k] * value[own])[!free]),
          sqrt(sum(contrast[free, k] * covariance %*% contrast[free, k])),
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

test_that("a density has the event, the configurations and the points of its prior", {
  skip_if_not_installed("rjags")
  data <- expand.grid(x = c(-1, 1), z = c(-1, 1))[rep(1:4, 25), ]
  design <- bt_design(~ x + z, data, scale = FALSE)
  X <- design$matrix
  ids <- design$ids
  noise <- drop(stats::residuals(stats::lm(sin(1:100) ~ X)))
  point <- function(x) prior("point", list(x))
  slab <- prior("normal", list(0, 1))
  spikes <- list(x = point(0), z = point(0))
  # The intercept is zero and the residual SD is one.
  fit <- function(slopes, x = slab, z = slab, nulls = spikes, draws = 300, gate = NULL, more = list(), scale = NULL, intercept = point(0),
                  sigma = point(1)) {
    likelihood <- bt_gaussian(design, drop(X %*% c(0, slopes)) + noise)
    laws <- c(list(intercept = intercept, x = x, z = z, sigma = sigma), more)
    model <- bt_regression(design, character(), list(), laws[!vapply(laws, is.null, NA)], nulls, gate_prior = gate,
                           gaussian = c(list(likelihood = likelihood), if (!is.null(scale)) list(coefficients = scale)))
    start <- if (!is.null(gate)) stats::setNames(as.list(gate$mode), model$gates[gate$gates])
    list(fit = bt_fit(model, chains = 2, sample = draws, burnin = 100, adapt = 100, seed = 1, silent = TRUE, inits = start),
         likelihood = likelihood)
  }
  ordinate <- function(case, weights, at, ...) bt_gaussian_ordinate(case$fit, case$likelihood, stats::setNames(weights, ids[seq_along(weights)]), at, ...)
  s <- 1 / sqrt(101)
  factor <- function(slope) s * exp((100 * slope)^2 / 202)

  # A constant shifts a contrast and is not part of its event.
  weak <- fit(c(.2, .2))
  out <- ordinate(weak, c(1, 1), .1)
  expect_equal(out$values, stats::dnorm(.1, 20 / 101, s), tolerance = 1e-8)
  expect_equal(out[c("values", "event")], ordinate(weak, c(0, 1), .1)[c("values", "event")])
  expect_error(ordinate(weak, 1, 0), "constant", class = "BayesTools_ordinate_unavailable")
  expect_error(ordinate(weak, c(0, 1), 0, nodes = 10), "quadrature nodes")
  # No draw includes a term with little evidence against its absence.
  none <- fit(c(0, 0), x = prior("normal", list(1, .1)))
  expect_false(any(none$fit$events[, "x"]))
  expect_equal(ordinate(none, c(0, 1), .5)$values, stats::dnorm(.5, .5, .1 / sqrt(2)), tolerance = 1e-8)
  # The event has a posterior probability below the smallest number.
  far <- fit(c(-8, 0), x = prior("normal", list(0, 1), list(1, Inf)))
  upper <- function(b) stats::dnorm(b, -800 / 101, s, log = TRUE) - stats::pnorm(1, -800 / 101, s, lower.tail = FALSE, log.p = TRUE)
  out <- ordinate(far, c(0, 1), c(1.05, .5))
  expect_equal(out$values, c(exp(upper(1.05)), 0), tolerance = 1e-6)
  expect_identical(out$max_weight_share[2], NA_real_)
  # A narrow component of a mixture
  mixture <- bt_mixture(list(prior("normal", list(.5, 1), prior_weights = .9), prior("t", list(0, .01, 5), prior_weights = .1)))
  narrow <- fit(c(.15, 0), x = mixture)
  marginal <- .9 * stats::dnorm(.15, .5, sqrt(1.01)) +
    .1 * stats::integrate(function(b) exp(bt_log_density(prior("t", list(0, .01, 5)), b)) * stats::dnorm(.15, b, .1), -.5, .5, rel.tol = 1e-10)$value
  odds <- bt_gaussian_inclusion(narrow$fit, narrow$likelihood)
  expect_equal(odds$log_odds[1], log(marginal / stats::dnorm(.15, 0, .1)), tolerance = 1e-6)
  expect_lt(max(odds$quadrature_change), 1e-6)
  # The error of a coarse rule is its difference from half of the nodes.
  inverse <- fit(c(.05, 0), x = prior("invmoment", list(.1, 2)))
  coarse <- lapply(c(20, 40), function(nodes) bt_gaussian_inclusion(inverse$fit, inverse$likelihood, nodes = nodes))
  expect_equal(coarse[[2]]$quadrature_change[1], abs(diff(vapply(coarse, function(x) x$log_odds[1], 0))), tolerance = 1e-8)
  expect_gt(coarse[[2]]$quadrature_change[1], 1e-3)

  # A gate that multiplies both slopes keeps the states of the others.
  switched <- slab
  attr(switched, "multiply_by") <- "A"
  for (weighted in c(FALSE, TRUE)) {
    gate <- bt_gate_prior(c(x = .5, z = .5, A = .5), total = "A", weight = if (weighted) function(open) rowSums(open))
    case <- fit(c(.2, .1), switched, switched, c(spikes, list(A = point(0))), 2000, gate, list(A = point(1)))
    states <- as.matrix(expand.grid(x = 0:1, z = 0:1, A = 0:1))
    height <- exp(.gate_log_mass(case$fit$model, states)) * (factor(.2)^states[, 1] * factor(.1)^states[, 2])^states[, 3]
    exact <- log(c(sum(height[states[, 1] == 1]) / sum(height[states[, 1] == 0]), sum(height[states[, 2] == 1]) / sum(height[states[, 2] == 0])))
    odds <- bt_gaussian_inclusion(case$fit, case$likelihood)
    expect_lt(max(abs(odds$log_odds - exact) / (odds$relative_mcse + 1e-3)), 4.5)
    open <- states[, 1] == 1
    exact <- sum((height * ifelse(states[, 3] == 1, stats::dnorm(0, 20 / 101, s), stats::dnorm(0)))[open]) / sum(height[open])
    out <- ordinate(case, c(0, 1), 0)
    expect_lt(abs(out$values / exact - 1) / (out$relative_mcse + 1e-3), 4.5)
  }
  # The likelihood is constant in a slope that is multiplied by zero.
  slab_t <- prior("t", list(0, 1, 3))
  attr(slab_t, "multiply_by") <- "A"
  case <- fit(c(.2, 0), slab_t, NULL, list(x = point(0), z = NULL, A = point(0))[c("x", "A")], 3000,
              bt_gate_prior(c(x = .5, A = .5), total = "A"), list(z = point(0), A = point(1)))
  joint_t <- function(b) exp(bt_log_density(prior("t", list(0, 1, 3)), b) - 50 * ((b - .2)^2 - .04))
  K <- stats::integrate(joint_t, -2, 3, rel.tol = 1e-10)$value
  mass <- function(x, A) exp(.gate_log_mass(case$fit$model, cbind(x = x, A = A)))
  open <- c(mass(1, 1) * K, mass(1, 0))
  odds <- bt_gaussian_inclusion(case$fit, case$likelihood)
  expect_lt(abs(odds$log_odds - log(sum(open) / (mass(0, 1) + mass(0, 0)))) / (odds$relative_mcse + 1e-3), 4.5)
  out <- ordinate(case, c(0, 1), .1)
  exact <- (open[1] * joint_t(.1) / K + open[2] * exp(bt_log_density(prior("t", list(0, 1, 3)), .1))) / sum(open)
  expect_lt(abs(out$values / exact - 1) / (out$relative_mcse + 1e-3), 4.5)
  # Without draws that could close the only term, its odds are missing.
  case <- fit(c(.6, 0), z = prior("normal", list(1, .1)), gate = bt_gate_prior(c(x = .5, z = .5), required = TRUE))
  odds <- bt_gaussian_inclusion(case$fit, case$likelihood)
  expect_identical(is.na(odds$log_odds), c(TRUE, FALSE))
  expect_equal(odds$log_odds[2], log(stats::dnorm(0, 1, sqrt(.02)) / stats::dnorm(0, 0, .1)), tolerance = 1e-8)
  case <- fit(c(.2, 0), gate = bt_gate_prior(c(x = .5, z = .5), weight = function(open) ifelse(open[, "z"], -Inf, 0)))
  expect_error(ordinate(case, c(0, 0, 1), 0), "no posterior probability", class = "bt_ordinate_error")
  expect_identical(is.na(bt_gaussian_inclusion(case$fit, case$likelihood)$log_odds), c(FALSE, TRUE))

  # The density of a coefficient with a horseshoe prior has a pole at zero.
  case <- fit(c(.2, .2), x = prior_regularized("horseshoe", scale = 1, terms = "x"))
  expect_error(ordinate(case, c(0, 1), 0), "infinite", class = "bt_ordinate_error")
  expect_error(ordinate(case, c(1, 1, 1), 0), "infinite", class = "bt_ordinate_error")
  expect_true(is.finite(ordinate(case, c(0, 1), .1)$values))
  # In every model, the other term removes it.
  case <- fit(c(.2, .2), x = prior_regularized("horseshoe", scale = 1, terms = "x"), nulls = spikes["x"])
  expect_true(is.finite(ordinate(case, c(0, 1, 1), 0)$values))
  heredity <- bt_gate_prior(c(x = .5, z = .5), weight = function(open) ifelse(open[, "x"] & !open[, "z"], -Inf, 0))
  case <- fit(c(.2, .2), x = prior_regularized("horseshoe", scale = 1, terms = "x"), gate = heredity)
  expect_true(is.finite(ordinate(case, c(0, 1, 1), 0)$values))
  # The constants give the place of the pole up to rounding.
  horseshoe <- prior_regularized("horseshoe", scale = 1, terms = "x")
  case <- fit(c(.2, .2), x = horseshoe, z = point(.1), nulls = list(), intercept = point(.3))
  expect_error(ordinate(case, c(0, 1, 3), .3), "infinite", class = "bt_ordinate_error")
  expect_error(ordinate(case, c(1, 1, -3), 0), "infinite", class = "bt_ordinate_error")
  # The model with this pole includes z, which no draw does.
  heredity <- bt_gate_prior(c(intercept = .5, x = .5, z = .5), weight = function(open) ifelse(open[, "x"] & !open[, "z"], -Inf, 0))
  case <- fit(c(0, 0), x = horseshoe, z = prior("normal", list(.8, .1)), nulls = c(spikes, list(intercept = point(0))), gate = heredity,
              intercept = slab)
  expect_false(any(case$fit$events[, "z"]))
  expect_error(ordinate(case, c(1, 1), 0), "infinite", class = "bt_ordinate_error")
  # A constant in residual SDs has no density given the residual SD.
  relative <- function(law) { attr(law, "multiply_by") <- "sigma"; law }
  case <- fit(c(1, 0), x = relative(point(1)), z = relative(slab), nulls = spikes["z"], sigma = prior("uniform", list(.5, 2)))
  expect_error(ordinate(case, c(0, 1, 1), 1, conditional = FALSE, multiplied = TRUE), "constant times a parameter",
               class = "BayesTools_ordinate_unavailable")
  expect_true(is.finite(ordinate(case, c(0, 1, 1), 1, multiplied = TRUE)$values))
  expect_true(is.finite(ordinate(case, c(0, 1, 1), 1.1, conditional = FALSE)$values))
  # Such constants can cancel up to rounding.
  wide <- bt_design(~ x + z + w, transform(data, w = x * z), scale = FALSE)
  own <- bt_gaussian(wide, drop(X %*% c(0, .2, .1)) + noise)
  model <- bt_regression(wide, character(), list(), list(intercept = point(0), x = horseshoe, z = relative(point(.1)), w = relative(point(.3)),
                                                         sigma = prior("uniform", list(.5, 2))), gaussian = list(likelihood = own))
  held <- bt_fit(model, chains = 1, sample = 300, burnin = 100, adapt = 100, seed = 1, silent = TRUE)
  expect_error(bt_gaussian_ordinate(held, own, stats::setNames(c(1, 3, -1), wide$ids[2:4]), 0, multiplied = TRUE), "infinite", class = "bt_ordinate_error")
  # A discrete multiplier keeps a constant at one of its places.
  switched <- function(law) { attr(law, "multiply_by") <- "A"; law }
  either <- list(A = bt_mixture(list(point(0), point(1))))
  case <- fit(c(.5, .1), x = switched(point(1)), nulls = spikes["z"], draws = 3000, more = either)
  out <- ordinate(case, c(0, 1, 1), 1, conditional = FALSE, multiplied = TRUE)
  exact <- factor(.1) / (1 + factor(.1)) * stats::dnorm(0, 10 / 101, s) / 2
  expect_lt(abs(out$values / exact - 1) / (out$relative_mcse + 1e-3), 4.5)
  # The other term is zero in some of the draws.
  case <- fit(c(.5, .1), x = relative(point(1)), z = switched(slab), nulls = list(), more = either, sigma = prior("uniform", list(.5, 2)))
  expect_error(ordinate(case, c(0, 1, 1), 1, multiplied = TRUE), "constant times a parameter", class = "BayesTools_ordinate_unavailable")
  # The global scale of a ridge prior has mass near zero as well.
  ridge <- function(scale) fit(c(.2, .2), x = NULL, z = NULL, nulls = list(), more = list(slopes = prior_regularized("ridge", scale = scale)))
  expect_error(ordinate(ridge(prior("cauchy", list(0, 1), list(0, Inf))), c(0, 1, -1), 0), "infinite", class = "bt_ordinate_error")
  expect_true(is.finite(ordinate(ridge(1), c(0, 1, -1), 0)$values))

  # Coefficients of a joint prior and multipliers cannot stay at their values.
  case <- fit(c(.2, .1), x = NULL, z = NULL, nulls = list(), more = list(slopes = prior_g(g = .1)))
  held <- as.matrix(case$fit$population)[, ids[3], drop = FALSE]
  expect_error(ordinate(case, c(0, 1), 0, fixed = held), "joint law", class = "BayesTools_ordinate_unavailable")
  expect_error(bt_gaussian_inclusion(case$fit, case$likelihood, fixed = held), "joint law", class = "BayesTools_ordinate_unavailable")
  case <- fit(c(.2, .1), nulls = list(), scale = c("coefficient1", "coefficient2", "coefficient2 * coefficient3"))
  expect_error(ordinate(case, c(0, 1), 0, coefficients = stats::setNames(list(1, 1, ids[2]), ids)), "multiply each other",
               class = "BayesTools_ordinate_unavailable")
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
  product <- bt_gaussian_ordinate(fit, likelihood, slope, at, coefficients = stats::setNames(list(1, 3, 1), ids), multiplied = TRUE)
  expect_equal(product$values, exact(at / 3, 3) / 3, tolerance = 1e-8)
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
expect_ordinates <- function(fit, likelihood, weights, conditional = TRUE, event = NULL, ...) {
  x <- drop(as.matrix(fit$population)[, names(weights), drop = FALSE] %*% weights)
  terms <- intersect(fit$model$groups[names(weights)], names(fit$model$gates))
  open <- if (length(terms) < length(unique(fit$model$groups[names(weights)]))) rep(TRUE, length(x)) else
    rowSums(fit$events[, terms, drop = FALSE]) > 0
  named <- event
  event <- if (!is.null(named)) rowSums(fit$events[, named, drop = FALSE]) > 0 else if (conditional) open else rep(TRUE, length(x))
  open <- open & event
  ends <- unname(stats::quantile(x[open], c(.002, .02, .1, .25, .5, .75, .9, .98, .998)))
  rule <- bt_gl_rule(8)
  at <- c(outer(rule$x, diff(ends)) + rep(ends[-length(ends)], each = 8))
  out <- bt_gaussian_ordinate(fit, likelihood, weights, at, conditional = conditional, event = named, seed = 1, ...)
  mass <- colSums(matrix(out$values, 8) * rule$w) * diff(ends)
  inside <- vapply(seq_along(mass), function(j) (x > ends[j] & x < ends[j + 1L] & open) - mass[j] * event, x)
  batch <- rowsum(inside, rep(1:40, each = nrow(inside) / 40)) / nrow(inside) * 40
  expect_lt(max(abs(colMeans(inside)) / (apply(batch, 2, stats::sd) / sqrt(40))), 4.5,
            label = paste("deviation for", paste(names(weights), collapse = " ")))
  expect_lt(max(out$quadrature_relative_change), 1e-4)
  expect_lt(abs(out$event - mean(event)) / max(bt_mean_mcse(as.numeric(event), rep(1:2, each = length(event) / 2)), 1e-8), 4.5)
  invisible(out)
}

test_that("contrasts of effects in units of a sampled scale are exact", {
  skip_if_not_installed("rjags")
  set.seed(9)
  data <- data.frame(x = stats::rnorm(25), z = stats::rnorm(25))
  y <- 1 + .5 * data$x + stats::rnorm(25)
  design <- bt_design(~ x + z, data, scale = FALSE)
  X <- design$matrix
  ids <- design$ids
  likelihood <- bt_gaussian(design, y)
  half <- prior("normal", list(0, 1), list(0, Inf))
  # The slopes are in units of the residual SD and the intercept is not.
  rule <- bt_gl_rule(200)
  s <- .3 + 2 * rule$x
  given <- lapply(s, function(s) {
    M <- X %*% diag(c(1, s, s))
    S <- s^2 * diag(25) + tcrossprod(M)
    V <- solve(crossprod(M) / s^2 + diag(3))
    list(mean = drop(V %*% crossprod(M, y)) / s^2, V = V,
         log = -.5 * c(determinant(S)$modulus) - .5 * sum(y * solve(S, y)) - s^2 / 2)
  })
  p <- vapply(given, `[[`, 0, "log")
  p <- rule$w * exp(p - max(p))
  p <- p / sum(p)
  exact <- function(w, at) sum(p * vapply(seq_along(s), function(i) {
    w <- w * c(1, s[i], s[i])
    stats::dnorm(at, sum(w * given[[i]]$mean), sqrt(drop(w %*% given[[i]]$V %*% w)))
  }, 0))
  run <- function(slope) {
    relative <- function(law) { attr(law, "multiply_by") <- "sigma"; law }
    normal <- prior("normal", list(0, 1))
    laws <- stats::setNames(list(normal, relative(slope), relative(normal), half), c(ids, "sigma"))
    model <- bt_regression(design, character(), list(), laws, gaussian = list(likelihood = likelihood))
    bt_fit(model, chains = 2, sample = 4000, burnin = 500, adapt = 500, seed = 1, silent = TRUE,
           samplers = list(gaussian = bt_gaussian_sampler(model, sd = "sigma")))
  }
  fit <- run(prior("normal", list(0, 1)))
  for (case in list(list(w = c(0, 1, 0), at = c(0, .4)), list(w = c(1, -.4, .3), at = c(.8, 1.2)), list(w = c(0, 1, -1), at = c(-.4, .2)))) {
    out <- bt_gaussian_ordinate(fit, likelihood, stats::setNames(case$w, ids), case$at, multiplied = TRUE)
    expect_lt(max(abs(out$values / c(exact(case$w, case$at[1]), exact(case$w, case$at[2])) - 1) / out$relative_mcse), 4.5)
    expect_lt(max(out$relative_mcse), .01)
  }
  # A prior of a single slope that is not Normal
  fit <- run(half)
  slope <- stats::setNames(1, ids[2])
  mass <- stats::integrate(function(x) bt_gaussian_ordinate(fit, likelihood, slope, x, multiplied = TRUE, nodes = 40)$values, 0, 3)
  expect_equal(mass$value, 1, tolerance = 1e-4)
  effect <- as.matrix(fit$population)[, ids[2]] * as.matrix(fit$population)[, "sigma"]
  below <- stats::integrate(function(x) bt_gaussian_ordinate(fit, likelihood, slope, x, multiplied = TRUE, nodes = 40)$values, 0, .5)
  expect_lt(abs(below$value - mean(effect < .5)), 4.5 * bt_mean_mcse(as.numeric(effect < .5), rep(1:2, each = 4000)))
})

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
  # Draws that include a named term
  groups <- unname(model$groups[ids])
  expect_ordinates(fit, likelihood, stats::setNames(c(1, .4), ids[c(5, 6)]), event = groups[6])
  # A projection takes the draws of any group.
  for (event in list(groups[6], unique(groups[c(2, 6)]))) {
    open <- unname(rowSums(fit$events[, event, drop = FALSE]) > 0)
    drawn <- bt_project(fit, matrix(1, 1, 1, dimnames = list(NULL, ids[6])), conditional = TRUE, event = event)
    expect_identical(unname(drawn$event), open)
    expect_equal(as.vector(drawn$values), unname(as.matrix(fit$population)[open, ids[6]]))
  }
  expect_error(bt_gaussian_ordinate(fit, likelihood, stats::setNames(1, ids[6]), 0, event = groups[c(2, 6)]), "terms of the contrast",
               class = "BayesTools_ordinate_unavailable")
  expect_inclusion(fit, likelihood, unname(model$groups[ids[c(2, 5, 6)]]))
  # A truncated prior needs a contrast of its own.
  expect_error(bt_gaussian_ordinate(fit, likelihood, stats::setNames(c(1, 1), ids[c(2, 4)]), 0), class = "BayesTools_ordinate_unavailable")
})

test_that("ordinates of a binomial mixed model reproduce the posterior", {
  skip_if_not_installed("rjags")
  case <- latent_case("logit")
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

test_that("ordinates of likelihoods with a shape and a scale reproduce the posterior", {
  skip_if_not_installed("rjags")
  for (family in c("negbinomial", "student")) {
    case <- latent_case(family)
    ids <- case$design$ids
    model <- latent_model(case)
    fit <- bt_fit(model, chains = 2, sample = 20000, burnin = 500, adapt = 500, seed = 4, silent = TRUE)
    draws <- as.matrix(fit$population)
    # The loadings of a t model are in units of its scale.
    loadings <- draws[, "tau", drop = FALSE] / if (family == "student") draws[, "sigma"] else 1
    expect_ordinates(fit, case$binding$likelihood, stats::setNames(1, ids[1]), loadings = loadings, effects = draws[, names(case$auxiliary)])
  }
  counts <- bt_latent_gaussian(case$design, rep(0:1, 10), "poisson", random = list(g = list(Z = matrix(1, 20, 1), group = case$group)))
  expect_error(bt_gaussian_ordinate(fit, counts, stats::setNames(1, ids[1]), 0, loadings = loadings,
                                    effects = draws[, names(case$auxiliary)]), "likelihood of the fitted model")
})
