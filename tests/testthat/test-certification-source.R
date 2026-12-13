skip_if_not_test_profile("certification")

test_that("a source binds every retained iteration to a continuable state", {
  skip_if_not_installed("rjags")
  declaration <- bt_model(
    "model { for (i in 1:N) { y[i] ~ dnorm(mu, 1) } }",
    data = list(y = c(-0.2, 0, 0.2), N = 3L),
    priors = list(mu = prior("normal", list(0, 1)))
  )
  fit <- bt_fit(declaration, chains = 2L, sample = 500L, burnin = 100L, adapt = 100L,
                seed = 12L, thin = 2L, silent = TRUE)
  expect_s3_class(fit, "bt_fit")
  source <- bt_source_id(fit)
  view <- bt_samples(bt_draws(fit), "mu")
  expect_equal(bt_sample_info(view)$iteration, rep(seq(401, by = 2, length.out = 500), 2))
  x <- as.matrix(view)[, "mu"]
  expect_equal(unname(x), as.numeric(coda::as.mcmc(fit)))
  # Conjugate reference N(0,1/4). Five independent-draw standard errors.
  expect_lt(abs(mean(x)), 5 * 0.5 / sqrt(length(x)))
  expect_lt(abs(stats::var(x) - 0.25), 5 * 0.25 * sqrt(2 / (length(x) - 1)))
  detached <- bt_execution(fit)
  detached$mcmc[[1L]][1L, 1L] <- 100
  expect_identical(bt_source_id(fit), source)
  expect_false(identical(detached$mcmc, coda::as.mcmc.list(fit)))
  restored <- unserialize(serialize(fit, NULL))
  expect_identical(bt_source_id(restored), source)
  expect_identical(bt_execution(restored)$end_state, bt_execution(fit)$end_state)
  inconsistent <- fit
  inconsistent$mcmc <- detached$mcmc
  expect_error(bt_source_id(inconsistent), class = "BayesTools_refit_required")
  expect_error(bt_fit(declaration, data = list()), class = "BayesTools_invalid_request")
  expect_error(bt_fit(declaration, burn = 20), class = "BayesTools_invalid_request")
})

test_that("malformed declarations fail before compilation", {
  expect_error(bt_model("model {}", list(a = 1, a = 2)), class = "BayesTools_invalid_request")
  expect_error(bt_model("model {}", predictors = list(x = ~1)), class = "BayesTools_invalid_request")
  expect_error(bt_predictor(~a, 1, list()), class = "BayesTools_invalid_request")
  expect_error(bt_model("model {}", predictors = list(bt_predictor(~x, data.frame(x=1), list()))),
               class = "BayesTools_invalid_request")
})
