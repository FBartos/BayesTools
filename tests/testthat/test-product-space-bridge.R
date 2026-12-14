test_that("product-space bridge matches exact analytic logml for gated Normal-Normal model (normal and warp3)", {
  y <- 0.8
  se <- 0.5
  p_on <- 0.6
  m <- bt_model(
    "model { y ~ dnorm(mu, 1 / (se * se)) }",
    list(y = y, se = se),
    list(mu = prior("normal", list(0, 1), prior_weights = p_on)),
    nulls = list(mu = prior("point", list(0), prior_weights = 1 - p_on))
  )
  fit <- bt_fit(m, chains = 2L, sample = 1500L, burnin = 300L, adapt = 300L, seed = 101L, silent = TRUE)

  # Exact marginal likelihood: log(p_on * N(y; 0, sqrt(1 + se^2)) + (1 - p_on) * N(y; 0, se))
  l_on <- log(p_on) + stats::dnorm(y, 0, sqrt(1 + se^2), log = TRUE)
  l_off <- log(1 - p_on) + stats::dnorm(y, 0, se, log = TRUE)
  exact_logml <- max(l_on, l_off) + log(sum(exp(c(l_on, l_off) - max(l_on, l_off))))

  # Default log_likelihood = NULL uses internal physical replay target
  br_norm <- bt_bridge(fit, method = "normal", seed = 11L)
  expect_true(isTRUE(br_norm$product_space))
  expect_true(isTRUE(br_norm$usable_evidence))
  expect_equal(br_norm$n_states_covered, 2L)
  expect_equal(br_norm$coverage_rate, 1)
  expect_lt(abs(br_norm$logml - exact_logml), max(0.03, 4 * br_norm$bridge$mcse_logml))

  br_w3 <- bt_bridge(fit, method = "warp3", seed = 12L)
  expect_true(isTRUE(br_w3$usable_evidence))
  expect_lt(abs(br_w3$logml - exact_logml), max(0.03, 4 * br_w3$bridge$mcse_logml))
})

test_that("product-space bridge handles nonzero continuous nulls and scalar mixtures", {
  y <- 0.3
  se <- 0.6
  m <- bt_model(
    "model { y ~ dnorm(mu, 1 / (se * se)) }",
    list(y = y, se = se),
    list(mu = prior("normal", list(1, 0.8), prior_weights = 0.5)),
    nulls = list(mu = prior("normal", list(-0.5, 0.4), prior_weights = 0.5))
  )
  fit <- bt_fit(m, chains = 2L, sample = 1500L, burnin = 300L, adapt = 300L, seed = 102L, silent = TRUE)
  l1 <- log(0.5) + stats::dnorm(y, 1, sqrt(0.8^2 + se^2), log = TRUE)
  l0 <- log(0.5) + stats::dnorm(y, -0.5, sqrt(0.4^2 + se^2), log = TRUE)
  exact <- max(l1, l0) + log(sum(exp(c(l1, l0) - max(l1, l0))))

  br <- bt_bridge(fit, seed = 13L)
  expect_equal(br$n_states_covered, 2L)
  expect_equal(br$bridge$states$dim, c(1L, 1L))
  expect_lt(abs(br$logml - exact), max(0.03, 4 * br$bridge$mcse_logml))

  # Scalar bt_mixture combining point + continuous
  mix <- bt_mixture(list(prior("point", list(0), prior_weights = 0.4),
                         prior("normal", list(0.5, 1), prior_weights = 0.6)))
  m2 <- bt_model("model { y ~ dnorm(mu, 4) }", list(y = 0.4), list(mu = mix))
  fit2 <- bt_fit(m2, chains = 2L, sample = 1500L, burnin = 300L, adapt = 300L, seed = 103L, silent = TRUE)
  lm0 <- log(0.4) + stats::dnorm(0.4, 0, 0.5, log = TRUE)
  lm1 <- log(0.6) + stats::dnorm(0.4, 0.5, sqrt(1.25), log = TRUE)
  exact2 <- max(lm0, lm1) + log(sum(exp(c(lm0, lm1) - max(lm0, lm1))))

  br2 <- bt_bridge(fit2, seed = 14L)
  expect_equal(sort(br2$bridge$states$dim), c(0L, 1L))
  expect_lt(abs(br2$logml - exact2), max(0.03, 4 * br2$bridge$mcse_logml))
})

test_that("product-space bridge handles pure 0-D discrete ensembles and uncovered high-mass states without bias", {
  # Pure 0-D gated point ensemble
  y <- 0.4
  m <- bt_model(
    "model { y ~ dnorm(mu, 4) }",
    list(y = y),
    list(mu = prior("point", list(0.8), prior_weights = 0.6)),
    nulls = list(mu = prior("point", list(0), prior_weights = 0.4))
  )
  fit <- bt_fit(m, chains = 2L, sample = 1000L, burnin = 200L, adapt = 200L, seed = 104L, silent = TRUE)
  l1 <- log(0.6) + stats::dnorm(y, 0.8, 0.5, log = TRUE)
  l0 <- log(0.4) + stats::dnorm(y, 0, 0.5, log = TRUE)
  exact <- max(l1, l0) + log(sum(exp(c(l1, l0) - max(l1, l0))))
  br <- bt_bridge(fit, seed = 15L)
  expect_identical(br$method, "exact")
  expect_true(isTRUE(br$usable_evidence))
  expect_equal(br$n_states_declared, 2L)
  expect_equal(br$logml, exact, tolerance = 1e-12)

  # Direct solver check: omit a state carrying >60% of posterior mass (post_covered = 35% TRUE)
  set.seed(202)
  log_pi1 <- log(0.35); log_z1 <- -1.2
  log_pi2 <- log(0.65); log_z2 <- -1.0
  exact_z <- max(log_pi1 + log_z1, log_pi2 + log_z2) +
    log(sum(exp(c(log_pi1 + log_z1, log_pi2 + log_z2) - max(log_pi1 + log_z1, log_pi2 + log_z2))))
  p1 <- exp(log_pi1 + log_z1 - exact_z) # < 0.40, so omitted state has > 60% mass!
  expect_lt(p1, 0.40)

  n <- 8000L
  in_s <- stats::rbinom(n, 1L, p1) == 1L
  post_scores <- numeric(n)
  # Inside S (state 1, r1 = 1), exact proposal matches posterior so log(q1/g1) = log_pi1 + log_z1
  post_scores[in_s] <- log_pi1 + log_z1 + stats::rnorm(sum(in_s), 0, 0.1)
  # Wait: add exact Jensen correction for N(0, 0.1) or use constant exact density ratio:
  post_scores[in_s] <- log_pi1 + log_z1
  prop_scores <- rep(log_pi1 + log_z1, n)
  chain <- rep(1:2, each = n / 2L)
  sol <- BayesTools:::.bridge_solve(post_scores, prop_scores, chain, "normal", 200L, post_covered = in_s)
  expect_true(sol$usable_evidence)
  expect_lt(sol$coverage_rate, 0.45)
  expect_lt(abs(sol$logml - exact_z), 4 * sol$mcse_logml)
})

test_that("product-space bridge explicitly refuses un-monitored sparse Beta inside scalar mixture", {
  mix <- bt_mixture(list(prior("beta", list(0.2, 0.2), prior_weights = 0.5),
                         prior("beta", list(2, 2), prior_weights = 0.5)))
  m <- bt_model("model { y ~ dnorm(p, 4) }", list(y = 0.5), list(p = mix))
  fit <- bt_fit(m, chains = 2L, sample = 100L, burnin = 50L, adapt = 300L, seed = 105L, silent = TRUE)
  expect_error(bt_bridge(fit, seed = 16L), "Sparse Beta component inside scalar mixture", class = "bt_bridge_error")
})
