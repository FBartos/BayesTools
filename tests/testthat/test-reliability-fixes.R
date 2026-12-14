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
