skip_if_not_test_profile("certification")
skip_if_not_installed("rjags")

.fi_fit <- function(f, d, p, n = 2000L){
  JAGS_fit("model{ }", data = list(), prior_list = list(), formula_list = list(mu = f),
           formula_prior_list = list(mu = p), formula_data_list = list(mu = d), chains = 2,
           adapt = 100, burnin = 150, sample = n, seed = 66, parallel = FALSE)
}

test_that("a joint polynomial slab and transformed terms each retain one indicator", {

  set.seed(55)
  d <- data.frame(x = rnorm(70), y = rnorm(70), z = rnorm(70))
  d$z <- d$x + 0.6 * d$z
  normal <- prior("normal", list(0, 1))
  p <- list(intercept = normal, "poly(x, 2)" = prior("mnormal", list(0, 1, 2)),
            "I(z^2)" = prior_spike_and_slab(normal, prior("point", list(0.44))),
            selection = formula_inclusion("poly(x,2)", prior("spike", list(0.5)), dilution = 1),
            signal = prior_R2(terms = "I(y^2)", inclusion = prior("point", list(0.25)),
                              model = R2_model(sigma = 1)))
  f <- ~ poly(x, 2) + I(y^2) + I(z^2)
  fit <- .fi_fit(f, d, p)
  expect_s3_class(fit, "BayesTools_fit")
  draws <- as.matrix(coda::as.mcmc.list(fit))
  priors <- attr(fit, "prior_list")
  joint <- .bt_fi_record(priors)
  expect_length(joint$gated, 3L)
  for(term in names(joint$ordinary)){
    member <- joint$ordinary[[term]]
    gate <- draws[, member$node]
    columns <- draws[, .JAGS_prior_coefficient_names(member$name, priors[[member$name]]), drop = FALSE]
    expect_true(all((rowSums(abs(columns)) == 0) == (gate == 0)))
    # Six batch standard errors, allowing for autocorrelation.
    batches <- colMeans(matrix(gate, 100))
    expect_lt(abs(mean(gate) - .bt_fi_probability(priors[[member$name]])), 6 * stats::sd(batches) / sqrt(length(batches)))
  }
  expect_no_error(JAGS_estimates_table(fit))
  expect_no_error(JAGS_inference_table(fit))
})

test_that("a large joint fit keeps its declared spike probability under a constant likelihood", {

  set.seed(55)
  d <- as.data.frame(matrix(rnorm(1300), 100, 13, dimnames = list(NULL, paste0("x", 1:13))))
  d$x1 <- d$x1 + 1.6 * d$x12
  normal <- prior("normal", list(0, 1))
  spike <- prior_spike_and_slab(prior("beta", list(1.5, 2)), prior("spike", list(0.4)))
  p <- list(intercept = normal, "__default_continuous" = normal,
            selection = formula_inclusion(names(d)[1:10], prior("beta", list(2, 3)), dilution = 1),
            signal = prior_R2(terms = names(d)[11:13], inclusion = prior("point", list(0.25)),
                              total = spike, model = R2_model(sigma = 1)))
  fit <- .fi_fit(stats::reformulate(names(d)), d, p)
  expect_s3_class(fit, "BayesTools_fit")
  draws <- as.matrix(coda::as.mcmc.list(fit))
  priors <- attr(fit, "prior_list")
  expect_equal(draws[, "mu_x1_inclusion"], draws[, "mu_x2_inclusion"])
  expect_true(all(draws[, "mu_signal_open[2]"] == draws[, "mu_signal_indicator"] * draws[, "mu_signal_gate[2]"]))
  expected <- c(mu_x1_indicator = .bt_fi_probability(priors$mu_x1), mu_signal_indicator = 0.4)
  for(name in names(expected)){
    batches <- colMeans(matrix(draws[, name], 100))
    expect_lt(abs(mean(batches) - expected[[name]]), 6 * stats::sd(batches) / sqrt(length(batches)))
  }
  expect_no_error(JAGS_inference_table(fit))
  p$selection <- formula_inclusion(names(d), prior("point", list(0.4)), 0.5)
  p$signal <- NULL
  fit <- .fi_fit(stats::reformulate(names(d)), d, p, 200L)
  expect_s3_class(fit, "BayesTools_fit")
  selection <- parameter_catalog_resolve(parameter_catalog(fit), "mu_x1")
  states <- parameter_gate_states(fit, selection)
  expect_true(states$known)
  expect_null(states$prior_atoms)
  expect_no_error(JAGS_estimates_table(fit))
  expect_error(JAGS_inference_table(fit), class = "BayesTools_formula_inclusion_unavailable")
  expect_error(parameter_prior_density(fit, selection), class = "BayesTools_formula_inclusion_unavailable")
})

test_that("ordinary and R2 gates use the full candidate design and recover separate-model odds", {

  set.seed(13)
  d <- data.frame(x = rnorm(30), z = rnorm(30))
  d$z <- d$z + 0.7 * d$x
  y <- 0.2 * d$x - 0.12 * d$z + rnorm(30)
  normal <- prior("normal", list(0, 1))
  rate <- prior("beta", list(2, 3))
  p <- list(intercept = normal, x = normal, z = normal,
            choose = formula_inclusion(c("x", "z"), rate, 1))
  budget <- prior_R2(terms = c("x", "z"), inclusion = rate, dilution = 1, model = R2_model(sigma = 1))
  alternate <- JAGS_formula(~ x + z, "mu", d, list(intercept = normal, signal = budget))
  fit <- JAGS_fit("model{ for(i in 1:N_mu){ y[i] ~ dnorm(mu[i], 1) } }",
                  data = list(y = y), prior_list = list(), formula_list = list(mu = ~ x + z),
                  formula_data_list = list(mu = d), formula_prior_list = list(mu = p),
                  chains = 2, adapt = 200, burnin = 500, sample = 5000, seed = 83, parallel = FALSE)
  expect_s3_class(fit, "BayesTools_fit")
  joint <- .bt_fi_record(attr(fit, "prior_list"))
  expect_equal(joint$log_prob, alternate$prior_list$mu_signal$gates$dilution$log_slab)
  # Four separate Gaussian models. With independent N(0,1) coefficients
  # and unit noise, integrating the coefficients gives y ~ N(0, I + X X').
  X <- model.matrix(~ x + z, d)
  configurations <- as.matrix(expand.grid(x = c(FALSE, TRUE), z = c(FALSE, TRUE)))
  evidence <- apply(configurations, 1, function(g){
    V <- diag(nrow(X)) + tcrossprod(X[, c(TRUE, g), drop = FALSE])
    exp(-sum(y * solve(V, y)) / 2) / sqrt(det(V))
  })
  prior_mass <- c(12, 6, 6, 6 * (1 - cor(d$x, d$z)^2))
  expect_equal(exp(joint$log_prob), prior_mass / sum(prior_mass))
  posterior <- prior_mass * evidence / sum(prior_mass * evidence)
  draws <- as.matrix(coda::as.mcmc.list(fit))
  code <- 1 + draws[, "mu_x_indicator"] + 2 * draws[, "mu_z_indicator"]
  for(i in 1:4){
    batches <- colMeans(matrix(code == i, 100))
    expect_lt(abs(mean(batches) - posterior[i]), 6 * stats::sd(batches) / sqrt(length(batches)))
  }
})
