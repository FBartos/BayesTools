test_that("a binding exposes declared IDs, normalized laws and exact fixed parameters", {
  y <- c(.1, -.2, .15, .12, -.04, .09)
  model <- bt_model("model{ for(i in 1:6){ y[i] ~ dnorm(mu, pow(sd, -2)) } }",
    list(y = y), list(effect = prior("normal", list(0, .5), list(0, Inf)),
                      scale = prior("point", list(.25))), nodes = c("mu", "sd"))
  fit <- bt_fit(model, chains = 2L, sample = 1200L, burnin = 150L, adapt = 500L, seed = 12L)
  likelihood <- function(parameters, outcome) {
    sum(dnorm(outcome, parameters[["effect"]], parameters[["scale"]], log = TRUE))
  }
  expected <- log(integrate(function(x) {
    vapply(x, function(mu) 2 * dnorm(mu, 0, .5) * prod(dnorm(y, mu, .25)), 0)
  }, 0, Inf, rel.tol = 1e-10)$value)
  set.seed(91L)
  before <- .Random.seed
  one <- bt_bridge(fit, likelihood, outcome = y, seed = 13L)
  expect_identical(before, .Random.seed)
  expect_equal(one$source, fit$source)
  expect_s3_class(one$bridge, "bridge")
  expect_lt(abs(one$logml - expected), .12)
  restored <- unserialize(serialize(fit, NULL))
  expect_equal(one$logml, bt_bridge(restored, likelihood, outcome = y, seed = 13L)$logml)
  other <- bt_bridge(fit, likelihood, outcome = y, method = "warp3", repetitions = 2L, seed = 14L)
  expect_s3_class(other$bridge, "bridge_list")
  expect_lt(max(abs(other$bridge$logml - expected)), .12)
  expect_identical(other$logml, median(other$bridge$logml))
  expect_error(bt_bridge(fit, function(x) rep(0, 2), seed = 1L), class = "bt_bridge_error")
  expect_identical(before, .Random.seed)
  wrong <- function(draws) list(values = draws[1L, , drop = FALSE], laws = model$priors)
  expect_error(bt_bridge(fit, likelihood, outcome = y, extra = wrong), class = "bt_bridge_error")
})

test_that("a fixed model has an exact likelihood and no proposal", {
  model <- bt_model("model { y ~ dnorm(mu, 1) }", list(y = -.1),
                    list(mu = prior("point", list(.2))))
  fit <- bt_fit(model, chains = 1L, sample = 20L, burnin = 0L, adapt = 0L, seed = 13L)
  f <- function(x) dnorm(-.1, x[["mu"]], 1, log = TRUE)
  result <- bt_bridge(fit, f)
  expect_null(result$bridge)
  expect_identical(result$method, "exact")
  expect_equal(result$logml, dnorm(-.1, .2, 1, log = TRUE))
  expect_error(bt_bridge(fit, function(x) NA_real_), class = "bt_bridge_error")
  expect_error(bt_bridge(fit, f, seed = -1L), class = "bt_bridge_error")
  mixture <- bt_model("model { y ~ dnorm(mu, 1) }", list(y = -.1),
                      list(mu = prior("normal", list(0, .5))),
                      nulls = list(mu = prior("point", list(0))))
  averaged <- bt_fit(mixture, chains = 2L, sample = 600L, burnin = 100L, adapt = 100L, seed = 7L)
  exact_avg <- log(0.5 * dnorm(-.1, 0, sqrt(1 + .5^2)) + 0.5 * dnorm(-.1, 0, 1))
  res_avg <- bt_bridge(averaged, f, seed = 7L)
  expect_true(isTRUE(res_avg$product_space))
  expect_lt(abs(res_avg$logml - exact_avg), max(0.05, 4 * res_avg$bridge$mcse_logml))
})

test_that("regression evidence retains the original full likelihood", {
  y <- c(.01, -.1, .25, .12, .31)
  d <- bt_design(~x, data.frame(x = seq_along(y)))
  normal <- prior("normal", list(0, .2))
  model <- bt_regression(d, "for(i in 1:N){ y[i] ~ dnorm(eta[i], 4) }",
    list(y = y), list(mu_intercept = normal, mu_x = normal))
  fit <- bt_fit(model, chains = 2L, sample = 1000L, burnin = 100L, adapt = 350L, seed = 23L)
  f <- function(parameters, outcome, design) {
    mean <- as.numeric(design$matrix %*% parameters[design$ids])
    sum(dnorm(outcome, mean, .5, log = TRUE))
  }
  M <- diag(.25, length(y)) + .2^2 * tcrossprod(d$matrix)
  expected <- -.5 * (length(y) * log(2*pi) + as.numeric(determinant(M)$modulus) +
                    sum(y * solve(M, y)))
  expect_lt(abs(bt_bridge(fit, f, outcome = y, design = d, seed = 3L)$logml - expected), .06)
})

test_that("a marginal callback can integrate only declared auxiliary effects", {
  y <- c(.12, -.08)
  design <- bt_design(~1, data.frame(y = y))
  model <- bt_regression(design, "for(i in 1:N) { y[i] ~ dnorm(eta[i] + auxiliary1, 4) }",
    list(y = y), list(mu_intercept = prior("point", list(0))),
    auxiliary = list(b = prior("normal", list(0, .4))))
  fit <- bt_fit(model, chains = 1L, sample = 25L, burnin = 100L, adapt = 100L, seed = 41L)
  marginal <- function(theta) {
    stopifnot(identical(names(theta), "mu_intercept"))
    sum(dnorm(c(sum(y), diff(y))/sqrt(2), sd = sqrt(c(.25 + 2*.4^2, .25)), log = TRUE))
  }
  result <- bt_bridge(fit, marginal, integrated_auxiliary = "b")
  expect_equal(result$logml, marginal(c(mu_intercept = 0)))
  expect_identical(result$integrated_auxiliary, "b")
  expect_error(bt_bridge(fit, marginal, integrated_auxiliary = "mu_intercept"), class = "bt_bridge_error")
  expect_error(bt_bridge(fit, marginal, integrated_auxiliary = c("b", "b")), class = "bt_bridge_error")
})

test_that("bridge rank and repetition diagnostics retain counts and failed identities", {
  x <- cbind(mu = 1:6, tau = exp(1:6))
  err <- tryCatch(.bridge_rank(x, c(-Inf, 0), c(Inf, Inf)), error = identity)
  expect_s3_class(err, "BayesTools_marglik_rank_deficiency")
  expect_equal(err$rank, 1)
  expect_equal(err$reason, "dependent_coordinates")
  short <- tryCatch(.bridge_rank(x[1:2, ], c(-Inf, 0), c(Inf, Inf)), error = identity)
  expect_equal(short$reason, "insufficient_draws")
  result <- list(logml = c(-1, -2), niter = c(4, 7))
  expect_warning(info <- .bridge_repetitions(result, 2L, 5L), class = "BayesTools_marglik_iteration_limit")
  expect_true(info$success)
  expect_true(info$iteration_limit_exceeded)
  expect_identical(info$repetitions$within_maxiter, c(TRUE, FALSE))
  result$niter <- NULL
  expect_true(is.na(.bridge_repetitions(result, 2L, 5L)$iteration_limit_exceeded))
  result$logml[2] <- NA
  err <- tryCatch(.bridge_repetitions(result, 2L, 5L), error = identity)
  expect_s3_class(err, "BayesTools_marglik_repetition_failure")
  expect_identical(err$repetitions$repetition, 2L)
})

test_that("improper priors of extra coordinates enter the comparison", {
  skip_if_not_installed("rjags")
  fit <- bt_fit(bt_model("model { y ~ dnorm(mu, 1) }", list(y = .1), list(mu = prior("normal", list(0, 1)))),
                chains = 2L, sample = 300L, seed = 1L)
  gated <- bt_fit(bt_model("model { y ~ dnorm(mu, 1) }", list(y = .1), list(mu = prior("normal", list(0, 1))),
                           nulls = list(mu = prior("point", list(0)))), chains = 2L, sample = 300L, seed = 1L)
  likelihood <- function(x) stats::dnorm(.1, x[["mu"]], 1, log = TRUE) + stats::dnorm(x[["z"]], 0, 1, log = TRUE)
  bridge <- function(fit, law) {
    extra <- function(draws) list(values = matrix(bt_with_seed(3, stats::rnorm(nrow(draws))), dimnames = list(NULL, "z")), laws = list(z = law))
    bt_bridge(fit, likelihood, extra = extra, seed = 1L)$bridge
  }
  for (own in list(fit, gated)) {
    flat <- bridge(own, prior_jeffreys("location"))
    proper <- bridge(own, prior("normal", list(0, 1)))
    expect_identical(flat$improper_priors, c(z = "flat"))
    expect_null(proper$improper_priors)
    expect_error(bf(flat, proper), "'z'", class = "BayesTools_improper_prior_mismatch")
    expect_s3_class(bf(flat, flat), "bt_bf")
  }

  # Discrete states with different improper priors have no relative probability.
  state <- rep_len(c("A", "B"), nrow(as.matrix(fit$population)))
  states <- function(flat) {
    extra <- function(key, rows, physical) {
      list(values = matrix(bt_with_seed(3, stats::rnorm(length(rows))), dimnames = list(NULL, "z")),
           laws = list(z = if (key %in% flat) prior_jeffreys("location") else prior("normal", list(0, 1))))
    }
    bt_bridge(fit, likelihood, discrete = list(state = state, log_prior = log(c(A = .5, B = .5)), extra = extra), seed = 1L)$bridge
  }
  expect_error(states("A"), class = "BayesTools_improper_prior_mismatch")
  expect_error(states("B"), class = "BayesTools_improper_prior_mismatch")
  expect_identical(states(c("A", "B"))$improper_priors, c(z = "flat"))
  expect_null(states(character())$improper_priors)
})
