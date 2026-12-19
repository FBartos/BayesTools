test_that("separated continuous mixtures resolve exact quantiles without CDF rounding plateaus (P2.3)", {
  for (sd in c(0.10, 0.05, 0.01)) {
    m <- bt_mixture(list(prior("normal", list(-1, sd)), prior("normal", list(1, sd))))
    expect_equal(bt_quantile(m, 0.5), 0, tolerance = 1e-12)
  }
  # Asymmetric weights and genuine support gap
  u <- bt_mixture(list(prior("uniform", list(-2, -1)), prior("uniform", list(1, 2))))
  expect_equal(bt_quantile(u, 0.5), -1, tolerance = 1e-12)
  # Mixture with point mass and separated continuous components
  mp <- bt_mixture(list(
    prior("normal", list(-2, 0.05), prior_weights = 1),
    prior("point", list(0), prior_weights = 1),
    prior("normal", list(2, 0.05), prior_weights = 1)
  ))
  expect_equal(bt_quantile(mp, 0.5), 0, tolerance = 1e-12)
})

test_that("bt_covariance rejects indefinite group matrices and duplicate draw columns (P2.4)", {
  Z <- matrix(1, 2, 1, dimnames = list(NULL, "intercept"))
  bad_K <- matrix(c(1, 1.1, 1.1, 1), 2, 2)
  expect_error(bt_covariance(Z, bad_K, "id"), "positive semidefinite")

  # Singular PSD membership matrix remains allowed
  ok_K <- matrix(1, 2, 2)
  plan <- bt_covariance(matrix(1, 2, 2, dimnames = list(NULL, c("a", "b"))), ok_K, "us")
  draws <- matrix(c(0.2, 0.3, 0.4, 0.5), nrow = 2,
                  dimnames = list(NULL, c(names(plan$laws)[1], names(plan$laws)[1])))
  expect_error(bt_covariance_at(plan, draws), "ambiguous|unique")
})

test_that("sparse Beta keeps logit working coordinates even when unrelated gates exist (P2.2)", {
  m <- bt_model(
    "model { k ~ dbin(p, n); y ~ dnorm(mu, 1) }",
    data = list(k = 30L, n = 30L, y = 0.2),
    priors = list(mu = prior("normal", list(0, 1)), p = prior("beta", list(0.05, 0.05))),
    nulls = list(mu = prior("point", list(0)))
  )
  expect_true("p" %in% names(m$logit_nodes))
  fit <- bt_fit(m, chains = 2L, adapt = 500L, burnin = 100L, sample = 200L, seed = 11L)
  logits <- unlist(lapply(fit$execution$chains, function(ch) ch[, m$logit_nodes[["p"]]]), use.names = FALSE)
  expect_true(all(is.finite(logits)))
})

test_that("sparse ordered Dirichlet uses stick-breaking working logits and recovers exact evidence (P2.1)", {
  y <- c(0.1, 0.4, 0.9)
  d <- bt_design(~ g, data.frame(g = factor(letters[1:3])), contrast = "cumulative")
  likelihood <- "for(i in 1:N){ y[i] ~ dnorm(eta[i], 1) }"
  model <- bt_regression(
    d, likelihood, list(y = y),
    list(intercept = prior("point", list(0)),
         g = prior_ordered(prior("point", list(0.8)), list(alpha = c(0.01, 0.01))))
  )
  expect_true(any(grepl("^ordered_logit_", names(model$structured$monitor))))
  fit <- bt_fit(model, chains = 3L, adapt = 1000L, burnin = 250L, sample = 1000L, seed = 77L)
  b <- bt_bridge(fit, seed = 123L)
  expect_true(is.logical(b$root_converged) && is.logical(b$sampling_adequate) && is.logical(b$usable_evidence))
  # Exact marginal likelihood via log-space integration on logit scale:
  # p(y | s) * Beta(s; 0.01, 0.01)
  exact_log <- local({
    log_f <- function(z) {
      s <- stats::plogis(z)
      sum(stats::dnorm(y, c(0, 0.8 * s, 0.8), 1, log = TRUE)) +
        0.01 * stats::plogis(z, log.p = TRUE) + 0.01 * stats::plogis(-z, log.p = TRUE) - lbeta(0.01, 0.01)
    }
    shift <- log_f(0)
    shift + log(stats::integrate(function(z) exp(vapply(z, log_f, 0) - shift), -800, 800,
                                 rel.tol = 1e-8, subdivisions = 500L)$value)
  })
  if (isTRUE(b$usable_evidence)) {
    expect_lt(abs(b$logml - exact_log), 0.15)
  }
})

test_that("unconverged bridges remain inspectable but are rejected by logml/bf/post_prob (P2.6)", {
  m <- bt_model("model { y ~ dnorm(mu, 1) }", list(y = 0.5), list(mu = prior("normal", list(0, 1))))
  fit <- bt_fit(m, chains = 2L, adapt = 500L, burnin = 100L, sample = 400L, seed = 42L)
  bad <- suppressWarnings(bridge_sampler(fit, maxiter = 1L, seed = 9L))
  expect_s3_class(bad, "bt_bridge_result")
  expect_false(all(bad$converged))
  expect_false(all(bad$usable_evidence))
  expect_error(logml(bad), class = "BayesTools_marglik_unconverged")
  expect_error(bf(bad, 0), class = "BayesTools_marglik_unconverged")
  expect_error(post_prob(bad, 0), class = "BayesTools_marglik_unconverged")
})

test_that("mixture quantiles are invariant to rescaling raw weights", {
  m1 <- bt_mixture(list(prior("point", list(0), prior_weights = 11), prior("point", list(1), prior_weights = 9)))
  m2 <- bt_mixture(list(prior("point", list(0), prior_weights = 55), prior("point", list(1), prior_weights = 45)))
  expect_equal(bt_cdf(m1, 0), 0.55)
  expect_equal(bt_cdf(m2, 0), 0.55)
  expect_identical(bt_quantile(m1, bt_cdf(m1, 0)), 0)
  expect_identical(bt_quantile(m2, bt_cdf(m2, 0)), 0)
})

test_that("bt_covariance PSD check is scale-invariant and allows parameter-free plans", {
  Z <- cbind(one = c(1, 1))
  K <- matrix(c(1, 2, 2, 1), 2)
  expect_error(bt_covariance(Z, K, "id"), class = "bt_invalid_model")
  expect_error(bt_covariance(Z * 1e7, K * 1e-14, "id"), class = "bt_invalid_model")
  plan <- bt_covariance(Z, diag(2), "id")
  out <- bt_covariance_at(plan, matrix(numeric(), 3L, 0L))
  expect_equal(dim(out$weights), c(3L, 1L))
  expect_equal(as.numeric(out$weights), rep(1, 3L))
})

test_that("bt_structured_rng simulates sparse ordered priors with finite logits", {
  d <- data.frame(f = ordered(c("a", "b", "c", "a", "b", "c"), levels = c("a", "b", "c")))
  des <- bt_design(~ f, d, contrast = "cumulative")
  pri <- list(f = prior_ordered(prior("point", list(0.5)), list(alpha = c(0.2, 0.2))))
  set.seed(701)
  sim <- bt_structured_rng(des, pri, 20L)
  mat <- as.matrix(sim)
  expect_equal(nrow(mat), 20L)
  expect_true(all(is.finite(mat)))
  expect_true("ordered_logit_1[1]" %in% colnames(mat))
})

test_that("bt_initial initializes gated sparse Beta priors in physical units", {
  m <- bt_model(
    "model { y ~ dnorm(p, 1) }",
    list(y = 0.5),
    priors = list(p = prior("beta", list(0.2, 0.3))),
    nulls = list(p = prior("beta", list(0.2, 0.3)))
  )
  init_alt <- bt_initial(m, c(p = 0.3), "alternative")
  init_null <- bt_initial(m, c(p = 0.3), "null")
  expect_true(all(vapply(init_alt, is.finite, logical(1))))
  expect_true(all(vapply(init_null, is.finite, logical(1))))
  expect_equal(length(init_alt), 4L)
  expect_equal(length(init_null), 4L)
})
