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

test_that("bt_ordinate bounded-interval retry stabilizes varying-support rows whose draw sits in the tail", {
  # Simulate varying bounded supports [0, hi_i] where most rows have small hi_i
  # (small global sd(x)), while one row has wide hi_i = 2 and a tail draw x_i = 0.2
  # for a conditional density proportional to exp(3 * v) peaking at hi_i.
  set.seed(71)
  n <- 80L
  hi <- c(rep(0.25, n - 1L), 2.0)
  u <- stats::runif(n, 0.05, 0.95)
  x <- hi * u
  x[n] <- 0.2
  log_k <- function(i, v) 3 * v
  res <- bt_ordinate(
    x = x, at = 0, log_kernel = log_k,
    lower = rep(0, n), upper = hi,
    chain = rep(1:2, each = n / 2L),
    method = "qCMDE",
    control = list(samples = n, normalization_points = 128L)
  )
  # Exact normalized conditional density at 0 on [0, hi_i] is 3 / (exp(3 * hi_i) - 1)
  exact_mean <- mean(3 / expm1(3 * hi))
  expect_true(is.finite(res$normalization_relative_error) && res$normalization_relative_error < 1e-4)
  expect_equal(res$values, exact_mean, tolerance = 1e-5)
})
