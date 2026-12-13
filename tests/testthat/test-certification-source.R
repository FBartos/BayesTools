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

test_that("fixed-predictor proposals have an explicit basis and no continuation rights", {
  x <- data.frame(x = c(1, 3, 5))
  model <- bt_model(
    "model { for (i in 1:3) { y[i] ~ dnorm(mu[i], 4) } }",
    data = list(y = c(0, 1, 2)),
    predictors = list(mu = bt_predictor(~x, x, list(
      intercept = prior("normal", list(0, 1)), x = prior("normal", list(0, 1))), scale = TRUE))
  )
  fit <- bt_fit(model, chains = 2L, sample = 100L, adapt = 100L, burnin = 100L, seed = 4L)
  selected <- bt_samples(bt_draws(fit), c("mu_intercept", "mu_x"), rows = c(158L, 3L, 19L))
  proposal <- as.matrix(selected)
  expected <- outer(proposal[, "mu_x"], c(-1, 0, 1)) + proposal[, "mu_intercept"]
  expect_lt(max(abs(bt_formula_at(fit, "mu", selected) - expected)), 1e-5)
  expected_new <- proposal[, "mu_intercept"] + 2 * proposal[, "mu_x"]
  expect_lt(max(abs(bt_formula_at(fit, "mu", proposal, data.frame(x = 7)) - expected_new)), 1e-5)
  external <- bt_samples(bt_population(proposal, bt_source_id(fit)), colnames(proposal))
  expect_error(bt_formula_at(fit, "mu", external), class = "BayesTools_population_error")
  expect_error(bt_source_id(selected), class = "BayesTools_invalid_request")
  values <- bt_coefficients(fit, c("mu_intercept", "mu_x"))
  values$mu_x[] <- rev(as.numeric(values$mu_x))
  expect_error(marginal_posterior(values, "mu_x", formula = ~x),
               class = "BayesTools_incompatible_population")
})

test_that("a binding identifies the fit, each input block and the predictor basis", {
  declaration <- bt_model(
    "model { for (i in 1:3) { y[i] ~ dnorm(mu[i], 4) } }",
    data = list(y = c(-1, 0, 1)),
    predictors = list(mu = bt_predictor(~x, data.frame(x = c(8, 10, 12)), list(
      intercept = prior("normal", list(0, 1)), x = prior("normal", list(0, 1))), scale = TRUE))
  )
  fit <- bt_fit(declaration, chains = 2L, sample = 200L, adapt = 100L, burnin = 100L, seed = 5L)
  declaration$data$y <- c(0, 0, 2)
  other <- bt_fit(declaration, chains = 2L, sample = 200L, adapt = 100L, burnin = 100L, seed = 5L)
  changed <- fit
  changed$source <- other$source
  expect_error(bt_source_id(changed), class = "BayesTools_refit_required")
  expect_error(JAGS_extend(changed), class = "BayesTools_refit_required")
  expect_error(coda::as.mcmc(changed), class = "BayesTools_refit_required")
  prior_format <- .bt_open_execution(fit)
  class(prior_format) <- "BayesTools_fit"
  attr(prior_format, "fit_contract")$schema_version <- 2L
  expect_error(coda::as.mcmc(prior_format), class = "BayesTools_refit_required")
  attr(prior_format, "fit_contract") <- NULL
  expect_error(coda::as.mcmc.list(prior_format), class = "BayesTools_refit_required")
  coefficients <- function(x, original = FALSE) {
    bt_coefficients(x, c("mu_intercept", "mu_x"), transform_scaled = original)
  }
  levels <- function(x) marginal_posterior(x, "mu_x", ~x, prior_samples = TRUE)
  mixed <- coefficients(fit)
  mixed$mu_x <- coefficients(other)$mu_x
  expect_error(levels(mixed), class = "BayesTools_incompatible_population")
  for (original in c(FALSE, TRUE)) {
    grid <- bt_marginal_grid(fit, levels(coefficients(fit, original)))
    expect_equal(grid$data$x, if (original) -1:1 else c(8, 10, 12))
    state <- as.matrix(coda::as.mcmc(fit))
    expected <- state[, "mu_intercept"] + outer(state[, "mu_x"], (grid$data$x - 10) / 2)
    expect_lt(max(abs(expected - grid$draws)), 1e-5)
  }
})


test_that("a standalone weight law named bias retains its declared p-value scale", {
  for(side in c("one-sided", "two-sided")){
    law <- prior_weightfunction(side, .05, wf_fixed(c(1, .4)))
    declaration <- bt_model(
      "model { for (i in 1:3) { y[i] ~ dnorm(mu, 4) } }",
      data = list(y = c(.1, .2, .3)),
      priors = list(mu = prior("normal", list(0, 1)), bias = law)
    )
    fit <- bt_fit(declaration, chains = 2L, sample = 100L, burnin = 50L,
                  adapt = 50L, seed = 1L, silent = TRUE)
    ids <- c("omega[2]", "omega[1]")
    population <- bt_draws(fit, quantities = ids)
    block <- as.matrix(bt_samples(population, ids))
    expect_identical(colnames(block), ids)
    expect_equal(block[, 1L], rep(.4, 200))
    expect_error(bt_samples(population, "mu"), class = "BayesTools_population_error")
    bands <- bt_bias_plot_data(fit, "weightfunction", prior = TRUE)
    for(layer in c("prior", "posterior")){
      expect_equal(bands$curves[[layer]]$x, c(0, .05, .05, 1))
      expect_equal(bands$curves[[layer]]$y, c(1, 1, .4, .4))
    }
    expect_error(bt_bias_plot_data(fit, "weightfunction", transformation_settings = TRUE),
                 class = "BayesTools_invalid_request")
  }
})
