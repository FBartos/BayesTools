test_that("P1.2: pure 0-D discrete ensembles enumerate all declared states even when MCMC stays stuck", {
  pt <- function(x) prior("point", list(x))
  for (sgn in c(-1, 1)) {
    y <- if (sgn == 1) 1 else 0
    m <- bt_model(
      sprintf("model { y ~ dnorm(x + (%d) * z, 400) }", sgn),
      list(y = y),
      list(x = pt(1), z = pt(1)),
      nulls = list(x = pt(0), z = pt(0))
    )
    fit <- bt_fit(m, chains = 3L, sample = 200L, adapt = 100L, burnin = 50L, seed = 315L, silent = TRUE)
    exact <- log(mean(stats::dnorm(y, c(0, 1, sgn, 1 + sgn), 0.05)))
    br <- bt_bridge(fit, seed = 13L)
    expect_identical(br$method, "exact")
    expect_true(isTRUE(br$usable_evidence))
    expect_equal(br$n_states_declared, 4L)
    expect_equal(br$logml, exact, tolerance = 1e-12)
  }
})

test_that("P1.2: product-space bridge marks unexplored continuous discrete axes unusable", {
  pt <- function(x) prior("point", list(x))
  # Strongly separated bimodal continuous model where chains get trapped in one gate state
  x <- c(-1, -.8, -.4, -.2, .2, .4, .8, 1)
  z <- x + c(.04, -.03, .02, -.05, .05, -.02, .03, -.04)
  y <- .2 * (x + z) + c(.05, -.04, .02, -.06, -.06, .02, -.04, .05)
  m <- bt_model(
    "model { for (i in 1:N) { y[i] ~ dnorm(b1 * x[i] + b2 * z[i], 1 / (0.08 * 0.08)) } }",
    list(N = length(y), y = y, x = x, z = z),
    list(b1 = prior("normal", list(.4, .05)), b2 = prior("normal", list(.4, .05))),
    nulls = list(b1 = pt(0), b2 = pt(0))
  )
  # Fit with initialization trapped at b1 = on, b2 = off so both gates stay constant
  fit <- bt_fit(m, chains = 2L, sample = 400L, adapt = 100L, burnin = 50L, seed = 2L, silent = TRUE)
  if (length(unique(fit$events[, "b1"])) == 1L || length(unique(fit$events[, "b2"])) == 1L) {
    br <- NULL
    expect_warning(br <- bt_bridge(fit, seed = 1L), class = "BayesTools_marglik_unexplored_states")
    expect_false(isTRUE(br$state_exploration_adequate))
    expect_false(isTRUE(br$usable_evidence))
    expect_error(logml(br$bridge), class = "BayesTools_marglik_unusable")
  } else {
    # If this seed actually mixed well, verify direct diagnostic helper catches stuck axes
    part <- BayesTools:::.bridge_discrete_partition(fit, NULL)
    part$gate_mat[, "b1"] <- TRUE
    part$keys <- rep("1,0||", nrow(part$gate_mat))
    split <- BayesTools:::.bridge_split(bt_sample_info(fit$population)$chain)
    dd <- BayesTools:::.bridge_discrete_diagnostics(part, split, fit, NULL)
    expect_true("b1" %in% dd$unvisited_axes)
    expect_equal(dd$n_transitions, 0L)
  }

  # Between-chain disagreement: chain 1 stuck in state A, chain 2 stuck in state B
  part_split <- BayesTools:::.bridge_discrete_partition(fit, NULL)
  ch <- bt_sample_info(fit$population)$chain
  part_split$keys <- ifelse(ch == 1L, "1,0||", "0,1||")
  split <- BayesTools:::.bridge_split(ch)
  dd_split <- BayesTools:::.bridge_discrete_diagnostics(part_split, split, fit, NULL)
  expect_false(dd_split$state_mixing_adequate)
})

test_that("P1.3: bt_beta_product_log_pdf is accurate for concentrated and singular Beta products", {
  # Exact 1D direct multiplicative convolution for iid Beta(a, b) * Beta(a, b)
  ref_iid <- function(a, b, u) {
    val <- 2 * stats::integrate(function(x) {
      stats::dbeta(x, a, b) * stats::dbeta(u / x, a, b) / x
    }, sqrt(u), 1, rel.tol = 1e-11, abs.tol = 0)$value
    log(val)
  }
  for (sh in c(10, 20, 30, 50, 100)) {
    for (u in c(0.15, 0.25, 0.35)) {
      got <- bt_beta_product_log_pdf(c(sh, sh), c(sh, sh), u)
      ref <- ref_iid(sh, sh, u)
      expect_equal(got, ref, tolerance = 1e-7)
    }
  }
  # Mixed singular + concentrated pair: Beta(0.4, 30) * Beta(30, 0.4)
  u_mix <- 0.005
  ref_mix <- log(stats::integrate(function(x) {
    stats::dbeta(x, 0.4, 30) * stats::dbeta(u_mix / x, 30, 0.4) / x
  }, u_mix, 1, rel.tol = 1e-10, abs.tol = 0)$value)
  expect_equal(bt_beta_product_log_pdf(c(0.4, 30), c(30, 0.4), u_mix), ref_mix, tolerance = 1e-6)
})

test_that("P2.3: mixture quantiles preserve exact symmetry and raw-weight rescaling", {
  means <- c(-1, -1.2, -1.4, 1, 1.2, 1.4)
  weights <- rep(c(15, 6, 1), 2)
  m_sym <- bt_mixture(Map(function(mu, w) prior("normal", list(mu, 0.05), prior_weights = w), means, weights))
  expect_equal(bt_quantile(m_sym, 0.5), 0, tolerance = 1e-12)

  # Discrete 6-point equal-weight mixture rescaled by 0.01 vs 1 at p = 5/6
  m1 <- bt_mixture(lapply(1:6, function(i) prior("point", list(i), prior_weights = 1)))
  m2 <- bt_mixture(lapply(1:6, function(i) prior("point", list(i), prior_weights = 0.01)))
  expect_identical(bt_quantile(m1, 5 / 6), 5)
  expect_identical(bt_quantile(m2, 5 / 6), 5)
})

test_that("P3.1 and P3.3: codec validates categorical support and bt_covariance_at enforces correlation bounds", {
  # P3.3: correlation bounds in bt_covariance_at
  Z <- diag(3)
  colnames(Z) <- paste0("a", 1:3)
  plan_cs <- bt_covariance(Z, matrix(1, 3, 3), "cs", prior("normal", list(0, 1), list(atanh(-0.5), Inf)), cor_scale = "fisher_z")
  expect_error(bt_covariance_at(plan_cs, cbind(correlation = -0.8)), class = "bt_invalid_model")
  expect_true(all(is.finite(bt_covariance_at(plan_cs, cbind(correlation = -0.5))$weights)))

  plan_car <- bt_covariance(Z, matrix(1, 3, 3), "car", prior("beta", list(2, 2)), index = c(1, 2.5, 4))
  expect_error(bt_covariance_at(plan_car, cbind(correlation = -0.2)), class = "bt_invalid_model")
  expect_true(all(is.finite(bt_covariance_at(plan_car, cbind(correlation = c(0, 0.5, 1)))$weights)))

  # P3.1: non-integer branches rejected before encoding, and mismatched support rejected by JAGS factory
  m_cat <- bt_model("model { branch ~ dcat(probs[]); y ~ dnorm(mu + 0.01 * branch, 1) }",
                    list(probs = c(0.2, 0.3, 0.5), y = 0.5),
                    list(mu = prior("point", list(0))), derived = c(label = "branch"))
  sites <- list(branch = list(id = "label", node = "branch", role = "branch", scale = 1))
  groups <- list(list(method = "FiniteReadout", nodes = "branch", coarse = FALSE))
  expect_error(bt_sampler_program(m_cat, groups, sites, branches = 2.7), class = "bt_invalid_model")
  prog_bad <- bt_sampler_program(m_cat, groups, sites, branches = 2L)
  expect_error(bt_fit(prog_bad, chains = 1L, sample = 20L, burnin = 0L, adapt = 0L, seed = 12L, silent = TRUE))
  prog_ok <- bt_sampler_program(m_cat, groups, sites, branches = 3L)
  fit_ok <- bt_fit(prog_ok, chains = 1L, sample = 200L, burnin = 20L, adapt = 50L, seed = 12L, silent = TRUE)
  expect_true(all(c(1, 2, 3) %in% as.matrix(fit_ok$population)[, "label"]))
})

test_that("R2 P1.1 & P2.1: product-space bridge catches missing levels, missing isolated 0-D states, diluted stuck chains, and accepts zero-likelihood 0-D states", {
  pt <- function(v) prior("point", list(v))

  # R2 P2.1: exact 0-D enumeration permits legitimate -Inf zero-likelihood states
  m_zero <- bt_model(
    "model { y ~ dbern(q) }",
    list(y = 1L),
    list(q = bt_mixture(list(pt(0), pt(0.5))))
  )
  fit_zero <- bt_fit(m_zero, chains = 2L, sample = 200L, burnin = 50L, adapt = 100L, seed = 1L, silent = TRUE)
  br_zero <- bt_bridge(fit_zero, seed = 1L)
  expect_identical(br_zero$method, "exact")
  expect_true(isTRUE(br_zero$usable_evidence))
  expect_equal(br_zero$logml, log(0.25), tolerance = 1e-10)

  # R2 P1.1A: 3-component mixture missing level 3 (carrying 20.6% mass) flagged unusable
  mix3 <- bt_mixture(list(pt(0), pt(0.02), pt(1)))
  m_mix3 <- bt_model(
    "model { y ~ dnorm(x - z, 400); u ~ dnorm(b, 1) }",
    list(y = 0, u = 0.1),
    list(x = mix3, z = mix3, b = prior("normal", list(0, 1)))
  )
  fit_mix3 <- bt_fit(m_mix3, chains = 3L, sample = 600L, burnin = 200L, adapt = 300L, seed = 8L, silent = TRUE)
  expect_warning(br_mix3 <- bt_bridge(fit_mix3, seed = 8L), class = "BayesTools_marglik_unexplored_states")
  expect_false(isTRUE(br_mix3$usable_evidence))
  expect_error(logml(br_mix3$bridge), class = "BayesTools_marglik_unusable")

  # R2 P1.1B: 3 binary gates where all marginal levels visited but isolated 0-D state (1,1,1) missed
  off <- prior("uniform", list(-0.05, 0.05))
  m_iso <- bt_model(
    "model { y ~ dnorm(a * c * (1 - d) + a * d * (1 - c) + c * d * (1 - a), 400)
             a <- step(x - 0.5); c <- step(z - 0.5); d <- step(w - 0.5) }",
    list(y = 0),
    list(x = pt(1), z = pt(1), w = pt(1)),
    nulls = list(x = off, z = off, w = off)
  )
  fit_iso <- bt_fit(m_iso, chains = 3L, sample = 600L, adapt = 200L, burnin = 200L, seed = 1L, silent = TRUE)
  if (!any(fit_iso$events[, "x"] & fit_iso$events[, "z"] & fit_iso$events[, "w"])) {
    expect_warning(br_iso <- bt_bridge(fit_iso, seed = 4L), class = "BayesTools_marglik_unexplored_states")
    expect_false(isTRUE(br_iso$usable_evidence))
    expect_error(logml(br_iso$bridge), class = "BayesTools_marglik_unusable")
  }

  # R2 P1.1C: 6 neutral binary gates diluting joint states below 2% still catch stuck chains on marginal mixture axis
  nm <- paste0("a", 1:6)
  lines <- paste(sprintf("v[%d] ~ dnorm(%s, 1)", 1:6, nm), collapse = "; ")
  pri <- setNames(lapply(nm, function(id) pt(0.1)), nm)
  nul <- setNames(lapply(nm, function(id) pt(0)), nm)
  m_dil <- bt_model(
    paste0("model { y ~ dnorm(x - z, 400); u ~ dnorm(b + 2 * x, 1); ", lines, " }"),
    list(y = 0, u = 0.1, v = rep(0.05, 6L)),
    c(list(x = bt_mixture(list(pt(1), pt(0))), z = bt_mixture(list(pt(1), pt(0))), b = prior("normal", list(0, 1))), pri),
    nulls = nul
  )
  fit_dil <- bt_fit(m_dil, chains = 3L, sample = 600L, adapt = 100L, burnin = 150L, seed = 1L, silent = TRUE)
  tab_x <- table(fit_dil$choices$x$on, bt_sample_info(fit_dil$population)$chain)
  if (nrow(tab_x) == 2L && any(tab_x == 0L)) {
    warns <- character()
    br_dil <- withCallingHandlers(
      bt_bridge(fit_dil, seed = 4L),
      warning = function(w) {
        warns <<- union(warns, class(w))
        invokeRestart("muffleWarning")
      }
    )
    expect_true("BayesTools_marglik_unexplored_states" %in% warns)
    expect_false(isTRUE(br_dil$usable_evidence))
  }
})

test_that("R2 P2.3, P2.6 & P2.7: bt_ordinate rejects narrow missed spike, mixture CDF/quantile round-trip matches, and 3-factor Beta product is batch-invariant", {
  # R2 P2.3: narrow spike inside [0, 1] is NOT falsely certified
  set.seed(55)
  x <- ifelse(stats::rbinom(500L, 1L, 0.5) == 1L, stats::rnorm(500L, 0.018, 0.001), stats::runif(500L))
  k <- function(i, v) log1p(stats::dnorm(v, 0.018, 0.001))
  res <- bt_ordinate(x = x, at = 0.25, log_kernel = k, lower = 0, upper = 1, chain = rep(1:2, each = 250L))
  expect_false(is.finite(res$normalization_relative_error))

  # R2 P2.6: compensated CDF matches quantile at every discrete jump and endpoint
  for (n in c(4L, 6L, 10L)) {
    for (w in c(1, 0.1, 0.01)) {
      law <- bt_mixture(lapply(seq_len(n), function(v) prior("point", list(v), prior_weights = w)))
      expect_equal(bt_quantile(law, bt_cdf(law, 3)), 3, tolerance = 0)
      expect_identical(bt_cdf(law, n), 1)
      expect_equal(bt_quantile(law, bt_cdf(law, n)), n, tolerance = 0)
    }
  }

  # R2 P2.7: 3-factor Beta-product density is batch-invariant and resolves u = 1 - 1e-13
  a1 <- c(0.5, 500, 501.5)
  b1 <- c(0.05, 10, 0.1)
  s_one <- bt_beta_product_log_pdf(a1, b1, 0.97)
  s_bat <- bt_beta_product_log_pdf(a1, b1, c(0.1, 0.5, 0.97))[3L]
  expect_equal(s_bat, s_one, tolerance = 1e-8)

  a2 <- c(1, 1, 1)
  b2 <- c(0.05, 0.05, 0.05)
  u_hi <- 1 - 1e-13
  hi_one <- bt_beta_product_log_pdf(a2, b2, u_hi)
  hi_bat <- bt_beta_product_log_pdf(a2, b2, c(0.5, u_hi))[2L]
  expect_equal(hi_one, hi_bat, tolerance = 1e-7)

  # R3: log_scale = TRUE preserves upper-tail precision down to s = 1e-40
  ls_tiny <- bt_beta_product_log_pdf(c(0.7, 0.5), c(0.025, 0.025), c(1e-40, 1e-10), log_scale = TRUE)
  expect_true(all(is.finite(ls_tiny)))
})

test_that("R3 P1.1: product-space bridge catches missing continuous joint states and enumerates 9-gate pure point ensembles exactly", {
  pt <- function(v) prior("point", list(v))
  off <- prior("uniform", list(-0.05, 0.05))

  # R3 P1.1A: 3 interaction gates + independent continuous b ~ N(0, 1)
  m_cont <- bt_model(
    "model { y ~ dnorm(a * c * (1 - d) + a * d * (1 - c) + c * d * (1 - a), 400)
             u ~ dnorm(b, 1)
             a <- step(x - 0.5); c <- step(z - 0.5); d <- step(w - 0.5) }",
    list(y = 0, u = 0.1),
    list(x = pt(1), z = pt(1), w = pt(1), b = prior("normal", list(0, 1))),
    nulls = list(x = off, z = off, w = off)
  )
  fit_cont <- bt_fit(m_cont, chains = 3L, sample = 600L, adapt = 200L, burnin = 200L, seed = 1L, silent = TRUE)
  if (!any(fit_cont$events[, "x"] & fit_cont$events[, "z"] & fit_cont$events[, "w"])) {
    expect_warning(br_cont <- bt_bridge(fit_cont, seed = 4L), class = "BayesTools_marglik_unexplored_states")
    expect_false(isTRUE(br_cont$usable_evidence))
    expect_error(logml(br_cont$bridge), class = "BayesTools_marglik_unusable")
  }

  # R3 P1.1B: 9 binary gates (512 pure-point states > 256) enumerated exactly
  nm <- paste0("g", 1:6)
  lines <- paste(sprintf("v[%d] ~ dnorm(%s, 1)", 1:6, nm), collapse = "; ")
  m_9 <- bt_model(
    paste0("model { y ~ dnorm(x * z * (1 - w) + x * w * (1 - z) + z * w * (1 - x), 400); ", lines, " }"),
    list(y = 0, v = rep(0.05, 6L)),
    c(list(x = pt(1), z = pt(1), w = pt(1)), setNames(lapply(nm, function(k) pt(0.1)), nm)),
    nulls = c(list(x = pt(0), z = pt(0), w = pt(0)), setNames(lapply(nm, function(k) pt(0)), nm))
  )
  fit_9 <- bt_fit(m_9, chains = 2L, sample = 300L, adapt = 100L, burnin = 100L, seed = 1L, silent = TRUE)
  br_9 <- bt_bridge(fit_9, seed = 1L)
  exact_9 <- log((5 * stats::dnorm(0, 0, 0.05) + 3 * stats::dnorm(0, 1, 0.05)) / 8) +
    6 * stats::dnorm(0.05, 0, 1, log = TRUE)
  expect_identical(br_9$method, "exact")
  expect_true(isTRUE(br_9$usable_evidence))
  expect_equal(br_9$logml, exact_9, tolerance = 1e-10)
})

test_that("R4 P1.1: declared-state cardinality is exact and budget-independent for gates + mixtures", {
  pt <- function(v) prior("point", list(v))
  mix2 <- bt_mixture(list(prior("normal", list(-0.5, 1)), prior("normal", list(0.5, 1))))

  # 9 binary gates + 1 ungated 2-component mixture = 1024 exact states regardless of max_states
  ids6 <- paste0("g", 1:6)
  lines6 <- paste(sprintf("v[%d] ~ dnorm(%s, 1)", 1:6, ids6), collapse = "; ")
  m_9m <- bt_model(
    paste0("model { y ~ dnorm(x * z * (1 - w) + x * w * (1 - z) + z * w * (1 - x), 400); u ~ dnorm(b, 1); ", lines6, " }"),
    list(y = 0, u = 0, v = rep(0.05, 6L)),
    c(list(x = pt(1), z = pt(1), w = pt(1), b = mix2), setNames(lapply(ids6, function(i) pt(0.1)), ids6)),
    nulls = c(list(x = pt(0), z = pt(0), w = pt(0)), setNames(lapply(ids6, function(i) pt(0)), ids6))
  )
  fit_9m <- bt_fit(m_9m, chains = 2L, sample = 1200L, burnin = 150L, adapt = 150L, seed = 1L, silent = TRUE)
  expect_equal(BayesTools:::.bridge_declared_states(fit_9m, NULL, 256L)$total, 1024)
  expect_equal(BayesTools:::.bridge_declared_states(fit_9m, NULL, 1024L)$total, 1024)
  warns_9m <- character()
  br_9m <- withCallingHandlers(
    bt_bridge(fit_9m, seed = 4L),
    warning = function(w) {
      warns_9m <<- union(warns_9m, class(w))
      invokeRestart("muffleWarning")
    }
  )
  expect_true("BayesTools_marglik_unexplored_states" %in% warns_9m)
  expect_equal(br_9m$n_states_declared, 1024)
  expect_false(isTRUE(br_9m$usable_evidence))
  expect_error(logml(br_9m$bridge), class = "BayesTools_marglik_unusable")

  # Shared gate with conditional on/off mixtures: gate g has (3 * 2) on + (1 * 2) off = 8 states
  mix3 <- bt_mixture(list(pt(1), pt(2), pt(3)))
  mix_off <- bt_mixture(list(pt(-1), pt(-2)))
  m_sh <- bt_model(
    "model { y ~ dnorm(a + b, 1) }",
    list(y = 0),
    list(a = mix3, b = mix2),
    nulls = list(a = prior("point", list(0), prior_weights = 3), b = mix_off),
    groups = c(a = "g", b = "g")
  )
  fit_sh <- bt_fit(m_sh, chains = 2L, sample = 50L, burnin = 20L, adapt = 20L, seed = 1L, silent = TRUE)
  d_small <- BayesTools:::.bridge_declared_states(fit_sh, NULL, 4L)
  d_full <- BayesTools:::.bridge_declared_states(fit_sh, NULL, 64L)
  expect_equal(d_small$total, 8)
  expect_equal(d_full$total, 8)
  expect_equal(length(d_full$descriptors), 8L)

  # 8 binary gates + 2-component mixture = 512 exact states (> 256 budget), all 512 visited -> usable
  ids8 <- paste0("g", 1:8)
  lines8 <- paste(sprintf("v[%d] ~ dnorm(%s, 1)", 1:8, ids8), collapse = "; ")
  m_8m <- bt_model(
    paste0("model { u ~ dnorm(b, 1); ", lines8, " }"),
    list(u = 0, v = rep(0.05, 8L)),
    c(setNames(lapply(ids8, function(i) pt(0.1)), ids8), list(b = mix2)),
    nulls = setNames(lapply(ids8, function(i) pt(0)), ids8)
  )
  fit_8m <- bt_fit(m_8m, chains = 3L, sample = 5000L, burnin = 200L, adapt = 200L, seed = 1L, silent = TRUE)
  expect_equal(BayesTools:::.bridge_declared_states(fit_8m, NULL, 256L)$total, 512)
  br_8m <- bt_bridge(fit_8m, seed = 4L)
  expect_equal(br_8m$n_states_declared, 512)
  if (br_8m$n_states_visited == 512L) {
    exact_8m <- 8 * stats::dnorm(0.05, 0, 1, log = TRUE) + stats::dnorm(0, 0.5, sqrt(2), log = TRUE)
    expect_true(isTRUE(br_8m$state_exploration_adequate))
    expect_true(isTRUE(br_8m$usable_evidence))
    expect_lt(abs(logml(br_8m$bridge) - exact_8m), max(0.05, 5 * br_8m$bridge$mcse_logml))
  }
})

test_that("R4 P1.2: unvisited positive-dimensional discrete states are never certified by heuristic probes", {
  pt <- function(v) prior("point", list(v))

  # Two-gate probit model with concentrated unvisited (1,1) branch carrying ~16.8% evidence
  m_prob <- bt_model(
    "model { y ~ dbin(0.05 + 0.9 * phi((b + g * h) / 0.01), 30) }",
    list(y = 15L),
    list(g = pt(1), h = pt(1), b = prior("normal", list(0, 1))),
    nulls = list(g = pt(0), h = pt(0))
  )
  fit_prob <- bt_fit(m_prob, chains = 3L, sample = 600L, adapt = 200L, burnin = 200L, seed = 1L, silent = TRUE)
  if (!any(fit_prob$events[, "g"] & fit_prob$events[, "h"])) {
    expect_warning(br_prob <- bt_bridge(fit_prob, seed = 4L), class = "BayesTools_marglik_unexplored_states")
    expect_false(isTRUE(br_prob$state_exploration_adequate))
    expect_false(isTRUE(br_prob$usable_evidence))
    expect_error(logml(br_prob$bridge), class = "BayesTools_marglik_unusable")
  }

  # Single-gate narrow uniform likelihood where unvisited state carries ~37.8% evidence
  m_unif <- bt_model(
    "model { y ~ dunif(b + g - 0.01, b + g + 0.01) }",
    list(y = 0),
    list(g = pt(1), b = prior("normal", list(0, 1))),
    nulls = list(g = pt(0))
  )
  fit_unif <- bt_fit(m_unif, chains = 3L, sample = 600L, adapt = 200L, burnin = 200L, seed = 2L, silent = TRUE)
  if (length(unique(fit_unif$events[, "g"])) < 2L) {
    expect_warning(br_unif <- bt_bridge(fit_unif, seed = 4L), class = "BayesTools_marglik_unexplored_states")
    expect_false(isTRUE(br_unif$state_exploration_adequate))
    expect_false(isTRUE(br_unif$usable_evidence))
    expect_error(logml(br_unif$bridge), class = "BayesTools_marglik_unusable")
  }
})

test_that("R7 P1.3: two-coordinate convolution and bt_linear_partition resolve heavy Student-t tails, negative weights, and singular endpoints", {
  m_nt <- bt_model(
    "model { y ~ dnorm(x + z, 1) }",
    list(y = 0),
    list(x = prior("normal", list(0, 0.1)), z = prior("t", list(0, 0.05, 5)))
  )
  w_sum <- c(x = 1, z = 1)
  ref_abv <- function(a) {
    stats::integrate(function(u) stats::dnorm(u, 0, 0.1) * stats::pt((a - u) / 0.05, 5, lower.tail = FALSE),
                     -Inf, Inf, rel.tol = 1e-11, abs.tol = 0)$value
  }
  ref_dens <- function(a) {
    stats::integrate(function(u) stats::dnorm(u, 0, 0.1) * stats::dt((a - u) / 0.05, 5) / 0.05,
                     -Inf, Inf, rel.tol = 1e-11, abs.tol = 0)$value
  }
  for (at in c(0.6, 1.0, 1.1, 1.2, -1.0)) {
    got <- bt_linear_probability(m_nt, w_sum, at, conditional = FALSE)
    expect_equal(got$below + got$above, 1, tolerance = 1e-10)
    expect_equal(got$density, ref_dens(at), tolerance = 1e-8)
    if (at > 0) {
      expect_equal(got$above, ref_abv(at), tolerance = 1e-8)
    } else {
      expect_equal(got$below, ref_abv(-at), tolerance = 1e-8)
    }
  }
  # Partition cells on (1, 1.1) and (1.1, 1.2) match exact tail differences
  part <- bt_linear_partition(m_nt, w_sum, c(1.0, 1.1, 1.2), conditional = FALSE)
  expect_equal(sum(part), 1, tolerance = 1e-10)
  expect_equal(part[3L], ref_abv(1.0) - ref_abv(1.1), tolerance = 1e-8)
  expect_equal(part[5L], ref_abv(1.1) - ref_abv(1.2), tolerance = 1e-8)
  expect_equal(part[7L], ref_abv(1.2), tolerance = 1e-8)

  # Negative weights and spike-and-slab partition preserving exact atom mass
  m_sp <- bt_model(
    "model { y ~ dnorm(a + b, 1) }",
    list(y = 0),
    list(a = prior("point", list(0.45)), b = prior("normal", list(0, 0.2))),
    nulls = list(b = prior("point", list(0)))
  )
  p_pos <- bt_linear_partition(m_sp, c(a = 1, b = 3), c(-1, 0.45), conditional = FALSE)
  expect_equal(p_pos[4L], 0.5, tolerance = 1e-14)
  p_neg <- bt_linear_partition(m_sp, c(a = -1, b = -3), c(-0.45, 1), conditional = FALSE)
  expect_equal(p_neg[2L], 0.5, tolerance = 1e-14)

  # Bounded singular pair: Beta(0.5, 0.5) + Beta(0.5, 0.5) (exact density at 1 is 2/pi * ... wait: int_0^1 dbeta(z,.5,.5)*dbeta(1-z,.5,.5) dz)
  m_bb <- bt_model(
    "model { y ~ dnorm(u + v, 1) }",
    list(y = 1),
    list(u = prior("beta", list(0.5, 0.5)), v = prior("beta", list(0.5, 0.5)))
  )
  g_bb <- bt_linear_probability(m_bb, c(u = 1, v = 1), 0.3, conditional = FALSE)
  ref_bb_bel <- stats::integrate(function(th) (2 / pi) * stats::pbeta(0.3 - sin(th)^2, 0.5, 0.5),
                                 0, asin(sqrt(0.3)), rel.tol = 1e-11, abs.tol = 0)$value
  expect_equal(g_bb$below, ref_bb_bel, tolerance = 1e-7)
  expect_equal(g_bb$below + g_bb$above, 1, tolerance = 1e-10)
  g_bb1 <- bt_linear_probability(m_bb, c(u = 1, v = 1), 1.0, conditional = FALSE)
  expect_true(is.infinite(g_bb1$density) && g_bb1$density > 0)
  expect_equal(g_bb1$below, 0.5, tolerance = 1e-7)
  expect_equal(g_bb1$above, 0.5, tolerance = 1e-7)
})

test_that("R8 P2.1: convolution preserves endpoint distances for singular Beta/Gamma sums, differences, and meeting densities", {
  # Case A: Beta(0.25, 0.25) + Beta(0.25, 0.25) away from meeting singularity
  m_b25 <- bt_model(
    "model { y ~ dnorm(x + z, 1) }",
    list(y = 1),
    list(x = prior("beta", list(0.25, 0.25)), z = prior("beta", list(0.25, 0.25)))
  )
  ref_b25_abv <- stats::integrate(function(u) {
    d <- 0.75 * u^4
    exp(-lbeta(0.25, 0.25) - 0.75 * log(d) - 0.75 * log1p(-d)) *
      stats::pbeta(0.25 + d, 0.25, 0.25, lower.tail = FALSE) * 3 * u^3
  }, 0, 1, rel.tol = 1e-11, abs.tol = 0)$value
  p_b25 <- bt_linear_probability(m_b25, c(x = 1, z = 1), 1.25, conditional = FALSE)
  expect_equal(p_b25$above, ref_b25_abv, tolerance = 1e-8)
  expect_equal(p_b25$below + p_b25$above, 1, tolerance = 1e-10)
  part_b25 <- bt_linear_partition(m_b25, c(x = 1, z = 1), 1.25, conditional = FALSE)
  expect_equal(part_b25[3L], ref_b25_abv, tolerance = 1e-8)

  # Case B: Beta(0.6, 0.6) sum at 1.0 and difference at 0.0 (exact meeting density B(0.2, 0.2) / B(0.6, 0.6)^2)
  m_b6 <- bt_model(
    "model { y ~ dnorm(x + z, 1) }",
    list(y = 1),
    list(x = prior("beta", list(0.6, 0.6)), z = prior("beta", list(0.6, 0.6)))
  )
  exact_b6 <- exp(lbeta(0.2, 0.2) - 2 * lbeta(0.6, 0.6))
  p_sum <- bt_linear_probability(m_b6, c(x = 1, z = 1), 1.0, conditional = FALSE)
  expect_equal(p_sum$density, exact_b6, tolerance = 1e-7)
  expect_equal(p_sum$below, 0.5, tolerance = 1e-7)
  expect_equal(p_sum$above, 0.5, tolerance = 1e-7)
  p_diff <- bt_linear_probability(m_b6, c(x = 1, z = -1), 0.0, conditional = FALSE)
  expect_equal(p_diff$density, exact_b6, tolerance = 1e-7)
  expect_equal(p_diff$below, 0.5, tolerance = 1e-7)
  expect_equal(p_diff$above, 0.5, tolerance = 1e-7)

  # Case C: Gamma(0.25, 1) + Gamma(0.25, 1) == Gamma(0.5, 1) exact closure
  m_g25 <- bt_model(
    "model { y ~ dnorm(x + z, 1) }",
    list(y = 0.5),
    list(x = prior("gamma", list(0.25, 1)), z = prior("gamma", list(0.25, 1)))
  )
  for (at in c(0.05, 0.3, 1.5)) {
    pg <- bt_linear_probability(m_g25, c(x = 1, z = 1), at, conditional = FALSE)
    expect_equal(pg$density, stats::dgamma(at, 0.5, 1), tolerance = 1e-7)
    expect_equal(pg$below, stats::pgamma(at, 0.5, 1), tolerance = 1e-7)
    expect_equal(pg$above, stats::pgamma(at, 0.5, 1, lower.tail = FALSE), tolerance = 1e-7)
  }

  # separate_atoms = TRUE returns continuous partition and exact discrete locations separately
  m_sp <- bt_model(
    "model { y ~ dnorm(a + b, 1) }",
    list(y = 0),
    list(a = prior("point", list(0.45)), b = prior("normal", list(0, 0.2))),
    nulls = list(b = prior("point", list(0)))
  )
  sep <- bt_linear_partition(m_sp, c(a = 6, b = 6), c(-6, 2.7), conditional = FALSE, separate_atoms = TRUE)
  expect_equal(sum(sep$continuous), 0.5, tolerance = 1e-12)
  expect_length(sep$atoms, 1L)
  expect_equal(sep$atoms[[1L]]$probability, 0.5, tolerance = 1e-14)
  expect_equal(unname(sep$atoms[[1L]]$locations[c("a", "b")]), c(0.45, 0), tolerance = 0)
})

test_that("R9 P1.1, P2.2, P2.3 & P3.2: exact structural-atom dot products, touching boundary limits, near-boundary singular warps, and empty partitions", {
  # P1.1: multi-coordinate fixed atom 0.1 + 0.2 + 0.3 == 0.6 agrees identically across bt_project and bt_linear_partition
  pt <- function(v) prior("point", list(v))
  m_multi <- bt_model(
    "model { y ~ dnorm(a + b + c + u, 1) }",
    list(y = 0.6),
    list(a = pt(0.1), b = pt(0.2), c = pt(0.3), u = prior("normal", list(0, 0.2))),
    nulls = list(u = pt(0))
  )
  fit_multi <- bt_fit(m_multi, chains = 2L, sample = 200L, burnin = 50L, adapt = 50L, seed = 91L, silent = TRUE)
  w1 <- c(a = 1, b = 1, c = 1, u = 1)
  w3 <- c(a = 3, b = 3, c = 3, u = 3)
  w10 <- c(a = 10, b = 10, c = 10, u = 10)
  proj <- bt_project(fit_multi, rbind(w1, w3, w10), conditional = FALSE)
  sep <- bt_linear_partition(m_multi, w1, 0.6, conditional = FALSE, separate_atoms = TRUE,
                             eval_weights = list(w1, w3, w10))
  at1 <- as.logical(proj$atom[, 1L])
  expect_true(any(at1))
  expect_identical(unique(proj$values[at1, 1L]), sep$atoms[[1L]]$values[1L])
  expect_identical(unique(proj$values[at1, 2L]), sep$atoms[[1L]]$values[2L])
  expect_identical(unique(proj$values[at1, 3L]), sep$atoms[[1L]]$values[3L])
  expect_identical(unique(proj$values[at1, 1L]), 0.6)

  # P2.2: exact touching outer boundary limits for Gamma(a, r) + Gamma(a, r) at 0
  for (spec in list(list(a = 0.25, exp_d = Inf), list(a = 0.5, exp_d = 2), list(a = 0.75, exp_d = 0))) {
    g <- prior("gamma", list(spec$a, 2))
    mg <- bt_model("model { y ~ dnorm(x + z, 1) }", list(y = 1), list(x = g, z = g))
    p_pos <- bt_linear_probability(mg, c(x = 1, z = 1), 0, conditional = FALSE)
    p_neg <- bt_linear_probability(mg, c(x = -1, z = -1), 0, conditional = FALSE)
    expect_equal(p_pos$density, spec$exp_d, tolerance = 1e-12)
    expect_equal(p_neg$density, spec$exp_d, tolerance = 1e-12)
  }

  # P2.3: weighted singular Beta(1, 0.25) - 0.3 * Uniform(0, 1) at decimal 0.7 and integer rescaling 7
  m_bu <- bt_model(
    "model { y ~ dnorm(x + z, 1) }",
    list(y = 0.7),
    list(x = prior("beta", list(1, 0.25)), z = prior("uniform", list(0, 1)))
  )
  p_dec <- bt_linear_probability(m_bu, c(x = 1, z = -0.3), 0.7, conditional = FALSE)
  p_int <- bt_linear_probability(m_bu, c(x = 10, z = -3), 7, conditional = FALSE)
  ref_dec <- ((1 - 0.7)^0.25 - (2^(-54))^0.25) / 0.3
  ref_int <- 0.3^(-0.75)
  expect_equal(p_dec$density, ref_dec, tolerance = 1e-7)
  expect_equal(p_int$density * 10, ref_int, tolerance = 1e-7)

  # P3.2: empty threshold partition with 3+ gated continuous laws returns continuous mass and atoms cleanly
  g2 <- prior("gamma", list(2, 2))
  m3 <- bt_model(
    "model { y ~ dnorm(x + z + w, 1) }",
    list(y = 1),
    list(x = g2, z = g2, w = g2),
    nulls = list(x = pt(0), z = pt(0), w = pt(0))
  )
  empty_sep <- bt_linear_partition(m3, c(x = 3, z = 2, w = -1), numeric(0),
                                   conditional = FALSE, separate_atoms = TRUE)
  expect_equal(empty_sep$continuous, 0.875, tolerance = 1e-14)
  expect_length(empty_sep$atoms, 1L)
  expect_equal(empty_sep$atoms[[1L]]$probability, 0.125, tolerance = 1e-14)

  # Separate-atoms reconstruction agrees with bt_linear_partition on 3*0.1 + 2*0.3 - 0.4 == 0.5
  n_mix <- prior("normal", list(0.1, 0.35))
  m_sep <- bt_model(
    "model { y ~ dnorm(x + u + z, 1) }",
    list(y = 1),
    list(x = pt(0.1), u = bt_mixture(list(pt(0.3), pt(-0.1), n_mix)), z = n_mix),
    nulls = list(z = pt(0.4))
  )
  w_sep <- c(x = 3, u = 2, z = -1)
  t_sep <- c(-1, -0.3, 0, 0.5, 1.5)
  p_sep <- bt_linear_partition(m_sep, w_sep, t_sep, conditional = FALSE)
  r_sep <- bt_linear_partition(m_sep, w_sep, t_sep, conditional = FALSE, separate_atoms = TRUE)
  rec_sep <- r_sep$continuous
  for (at_item in r_sep$atoms) {
    val <- sum(w_sep * at_item$locations[names(w_sep)])
    idx <- 1L + 2L * sum(t_sep < val) + as.integer(any(t_sep == val))
    rec_sep[idx] <- rec_sep[idx] + at_item$probability
  }
  expect_equal(rec_sep, p_sep, tolerance = 1e-14)

  # Unclipped selected singular endpoint preserves exact 0 gap (no spurious ULP cutoff)
  m_gscale <- bt_model(
    "model { y ~ dnorm(x + z, 1) }",
    list(y = 1),
    list(x = prior("gamma", list(0.1, 1)), z = prior("gamma", list(2, 0.01)))
  )
  p_gs <- bt_linear_probability(m_gscale, c(x = 1, z = 0.01), 1e-4, conditional = FALSE)
  expect_equal(p_gs$density, stats::dgamma(1e-4, shape = 2.1, rate = 1), tolerance = 1e-6)
  expect_equal(p_gs$below, stats::pgamma(1e-4, shape = 2.1, rate = 1), tolerance = 1e-6)

  m_bsing <- bt_model(
    "model { y ~ dnorm(x + z, 1) }",
    list(y = 0.5),
    list(x = prior("beta", list(0.1, 0.3)), z = prior("uniform", list(0, 1)))
  )
  p_bs <- bt_linear_probability(m_bsing, c(x = 1, z = 1), 1e-10, conditional = FALSE)
  expect_equal(p_bs$density, stats::pbeta(1e-10, 0.1, 0.3), tolerance = 1e-6)
})
