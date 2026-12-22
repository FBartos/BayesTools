test_that("support maps invert and retain their absolute density Jacobians", {
  x <- rbind(c(.2, 1.4, 1.6, .3), c(-3, 5, -.8, -1.6))
  lo <- c(-Inf, .3, -Inf, -2)
  hi <- c(Inf, Inf, 2, 1)
  z <- .bridge_forward(x, lo, hi)
  expect_equal(.bridge_inverse(z, lo, hi), x, tolerance = 1e-10)
  jac <- (x[, 2] - .3) * (2 - x[, 3]) * (x[, 4] + 2) * (1 - x[, 4]) / 3
  expect_equal(.bridge_log_jacobian(z, lo, hi), log(jac), tolerance = 1e-10)
  bad <- z
  bad[1, 4] <- 1000
  expect_error(.bridge_inverse(bad, lo, hi), class = "bt_bridge_error")
  # An exact dependence in physical units can disappear after a log map.
  tied <- cbind(a = 1:8, b = 1 + 1:8)
  expect_error(.bridge_rank(tied, c(0, -Inf), c(Inf, Inf)),
               class = "BayesTools_marglik_rank_deficiency")
  scaled <- cbind(a = 1:8 * 1e-150, b = sin(1:8) * 1e150)
  space <- .bridge_space(scaled, c(-Inf, -Inf), c(Inf, Inf))
  w <- .bridge_whiten(scaled, space)
  expect_equal(unname(stats::cov(w)), diag(2), tolerance = 1e-10)
  expect_equal(.bridge_unwhiten(w, space) / scaled, scaled^0, tolerance = 1e-10)
})

test_that("Warp-III reflection removes a known skew factor after whitening", {
  # For h(x) = 2 phi(x) Phi(3 x), (h(x) + h(-x))/2 = phi(x).
  z <- matrix(seq(-5, 5, length.out = 123), ncol = 1L, dimnames = list(NULL, "x"))
  space <- .bridge_space(matrix(c(-1, 0, 1), ncol = 1L, dimnames = list(NULL, "x")), -Inf, Inf)
  kernel <- function(theta) log(2) + stats::pnorm(3 * theta[["x"]], log.p = TRUE)
  prior_block <- list(ids = "x", context = .law_context(prior("normal", list(0, 1))))
  target <- list(ids = "x", callback = kernel, blocks = list(prior_block))
  plain <- .bridge_scores(z, z, NULL, target, space, FALSE, NULL)
  warp <- .bridge_scores(z, z, NULL, target, space, TRUE, NULL)
  expect_equal(plain, log(2) + stats::pnorm(3 * z[, 1L], log.p = TRUE), tolerance = 1e-10)
  expect_lt(max(abs(warp)), 1e-10)
  exact <- .bridge_solve(warp, warp, rep(1, nrow(z)), "warp3", 100L)
  expect_true(exact$converged)
  expect_lt(abs(exact$logml), 1e-10)
  expect_lt(exact$mcse_logml, 1e-10)
  expect_equal(exact$overlap, 1, tolerance = 1e-10)
})

test_that("the log-scale bridge root remains stable under large evidence shifts", {
  p <- rep(c(-1, .2, 1, 3.2, 5), each = 30)
  q <- rep(c(-3.2, -1.2, .5, 1.3, 2), 30)
  chain <- rep(1:3, each = 50)
  equation <- function(b) mean(stats::plogis(q - b)) - mean(stats::plogis(b - p))
  reference <- stats::uniroot(equation, c(-10, 10), tol = 1e-12)$root
  for (shift in c(-1e5, 0, 1e5)) {
    result <- .bridge_solve(p + shift, q + shift, chain, "normal", 100L)
    expect_equal(result$logml - shift, reference, tolerance = 1e-8)
    expect_true(result$converged && result$residual < 1e-8)
    expect_true(result$overlap > 0 && result$overlap <= 1)
    expect_true(result$cv > 0 && is.finite(result$cv))
    expect_equal(result$percentage, 100 * result$cv)
  }
  alternating <- .bridge_solve(rep(c(-1, .2, 1, 3.2, 5), 30), q, chain, "normal", 100L)
  expect_lt(alternating$mcse_logml, result$mcse_logml)
  expect_gt(alternating$posterior_ess, result$posterior_ess)
  trial <- .bridge_solve(p, q, chain, "normal", 1L)
  expect_false(trial$converged)
  expect_equal(trial$niter, 1L)
  expect_true(is.na(trial$mcse_logml))
  expect_warning(status <- .bridge_repetitions(trial, 1L, 1L),
                 class = "BayesTools_marglik_iteration_limit")
  expect_true(status$success && status$iteration_limit_exceeded)
  for (miss in list(rep(-Inf, length(q)), q - 1e5)) {
    failed <- .bridge_solve(p, miss, chain, "normal", 100L)
    expect_error(.bridge_repetitions(failed, 1L, 100L), class = "bt_bridge_overlap_error")
  }
})

test_that("both bridges recover a beta-binomial and upper-truncated Normal integral", {
  model <- bt_model("model{ y ~ dbin(p, 12); z ~ dnorm(x, 4) }",
    list(y = 7L, z = -.35), list(p = prior("beta", list(2, 3)),
      x = prior("normal", list(0, .6), list(-Inf, 0))))
  fit <- bt_fit(model, chains = 2L, sample = 1201L, burnin = 150L, adapt = 1000L, seed = 49L)
  score <- function(theta, shift) {
    stats::dbinom(7, 12, theta[["p"]], log = TRUE) +
      stats::dnorm(-.35, theta[["x"]], .5, log = TRUE) + shift
  }
  exact <- lchoose(12, 7) + lbeta(9, 8) - lbeta(2, 3) + log(stats::integrate(function(x) {
    2 * stats::dnorm(x, 0, .6) * stats::dnorm(-.35, x, .5)
  }, -Inf, 0, rel.tol = 1e-11)$value)
  for (method in c("normal", "warp3")) {
    evaluate <- function(shift) bt_bridge(fit, score, shift = shift, seed = 93L, method = method, repetitions = 3L)
    base <- evaluate(0)
    expect_s3_class(base$bridge, "bt_bridge_result")
    expect_lt(max(abs(base$bridge$logml - exact)), .12)
    expect_equal(base$bridge$n_train, 1200L)
    expect_equal(base$bridge$n_posterior, 1202L)
    expect_identical(base$bridge$diagnostics, base$repetitions)
    expect_equal(length(unique(base$bridge$logml)), 3L)
    expect_true(all(is.finite(base$bridge$mcse_logml)))
    for (offset in c(-1e5, 1e5)) {
      translated <- evaluate(offset)
      expect_lt(max(abs(translated$bridge$logml - offset - base$bridge$logml)), 1e-7)
    }
  }
})

test_that("seeded PSOCK and serial evaluation share the same proposal sets", {
  model <- bt_model("model{ y ~ dnorm(x, 4) }", list(y = .1),
                    list(x = prior("normal", list(0, .8))))
  fit <- bt_fit(model, chains = 2L, sample = 201L, burnin = 100L, adapt = 500L, seed = 13L)
  score <- function(theta, y) stats::dnorm(y, theta[["x"]], .5, log = TRUE)
  batch <- function(theta, y) stats::dnorm(y, theta[, "x"], .5, log = TRUE)
  environment(score) <- environment(batch) <- baseenv()
  set.seed(87L)
  saved <- .Random.seed
  one <- bt_bridge(fit, score, y = .1, method = "warp3", seed = 45L, repetitions = 2L)
  attr(score, "bt_batch") <- batch
  two <- bt_bridge(fit, score, y = .1, method = "warp3", seed = 45L, repetitions = 2L, cores = 2L)
  expect_identical(two, one)
  expect_identical(saved, .Random.seed)
  attr(score, "bt_batch") <- function(theta, y) 0
  expect_error(bt_bridge(fit, score, y = .1, seed = 45L), class = "bt_bridge_error")
  expect_identical(saved, .Random.seed)
  expect_error(bt_bridge(fit, extra = identity), class = "bt_bridge_error")
  expect_error(bt_bridge(fit, integrated_auxiliary = "x"), class = "bt_bridge_error")
})
