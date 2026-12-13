skip_if_not_test_profile("certification")
skip_if_not_installed("rjags")

.large_fit <- function(d, priors, n = 300L){

  JAGS_fit(model_syntax = "model{ }", data = list(), prior_list = list(),
           formula_list = list(mu = stats::reformulate(names(d))), formula_data_list = list(mu = d),
           formula_prior_list = list(mu = priors), parallel = FALSE, chains = 2,
           adapt = 100, burnin = 150, sample = n, seed = 198)
}

test_that("posterior-only calls work without an exact prior provider", {

  d <- .large_design()
  p <- .large_priors(omega = 0.5)
  fit <- .large_fit(d, p)
  expect_s3_class(fit, "BayesTools_fit")
  catalog <- parameter_catalog(fit)
  selection <- parameter_catalog_resolve(catalog, "mu_x1")
  states <- parameter_gate_states(fit, selection)
  expect_true(states$known)
  expect_null(states$prior_atoms)
  draws <- as.matrix(parameter_draws(fit, selection))
  expect_true(all(draws[!states$event, ] == 0))
  estimates <- JAGS_estimates_table(fit)
  diagnostics <- attr(estimates, "dilution_diagnostics")
  expect_equal(nrow(diagnostics), 2 * ncol(d))
  for(i in 1:2){
    chain <- as.matrix(coda::as.mcmc.list(fit)[[i]])[, "mu_R2_open[1]"]
    row <- diagnostics[diagnostics$term == "x1" & diagnostics$chain == i, ]
    expect_equal(row$occupancy, mean(chain))
    expect_equal(row$transitions, sum(diff(chain) != 0))
  }
  expect_no_error(JAGS_estimates_table(fit, conditional = TRUE))
  expect_error(JAGS_inference_table(fit), class = "BayesTools_R2_dilution_prior_unavailable")
  expect_error(parameter_prior_density(fit, selection), class = "BayesTools_R2_dilution_prior_unavailable")
  expect_error(.bt_R2_core_draws(attr(fit, "prior_list")$mu_R2, 1L),
               class = "BayesTools_R2_dilution_prior_unavailable")
})

test_that("a live active-Gram fit keeps both the spike rate and the raw tilted gates", {

  d <- .large_design()
  fit <- .large_fit(d, .large_priors(shared = FALSE, spike = TRUE), n = 1500L)
  expect_s3_class(fit, "BayesTools_fit")
  draws <- as.matrix(coda::as.mcmc.list(fit))
  indicator <- draws[, "mu_R2_indicator"]
  raw <- draws[, paste0("mu_R2_gate[", 1:13, "]")]
  realized <- draws[, paste0("mu_R2_open[", 1:13, "]")]
  expect_true(all(rowSums(raw) > 0))
  expect_true(all(realized == indicator * raw))
  # Independent reference from det(I - P + sqrt(P) C sqrt(P)).
  C <- stats::cor(d)
  p <- rep(0.45, 13)
  Z <- function(q) det(diag(1 - q) + tcrossprod(sqrt(q)) * C)
  ref <- p[1L] * Z(replace(p, 1L, 1)) / (Z(p) - prod(1 - p))
  expect_equal(JAGS_inference_table(fit)["(mu) x1", "prior_prob"], 0.4 * ref, tolerance = 1e-12)
  # Batch-means uncertainty for the spike and each joint event.
  event <- cbind(indicator, (1 - indicator) * raw[, 1L], indicator * raw[, 1L])
  means <- rowsum(event, rep(1:30, each = 100)) / 100
  se <- apply(means, 2, stats::sd) / sqrt(30)
  expect_true(all(abs(colMeans(event) - c(0.4, 0.6 * ref, 0.4 * ref)) < 6 * se))
})

test_that("the spike indicator keeps its declared prior without gate marginals", {

  fit <- .large_fit(.large_design(), .large_priors(omega = 0.5, spike = TRUE))
  expect_s3_class(fit, "BayesTools_fit")
  catalog <- parameter_catalog(fit)
  selected <- parameter_catalog_resolve(catalog, "mu_R2_indicator")
  prior <- parameter_prior_density(fit, selected)
  expect_equal(prior$points$x, c(0, 1))
  expect_equal(prior$points$p, c(0.6, 0.4), tolerance = 1e-12)
  expect_error(parameter_prior_density(fit, parameter_catalog_resolve(catalog, "mu_x1")),
               class = "BayesTools_R2_dilution_prior_unavailable")
})

test_that("the native determinant includes every column of a selected factor", {

  set.seed(561)
  f <- factor(rep(1:3, each = 30))
  B <- qr.Q(qr(cbind(stats::model.matrix(~ f), matrix(stats::rnorm(90 * 12), 90))))
  d <- data.frame(f = f, B[, 4:15])
  d[, 2] <- d[, 2] + B[, 2]
  fit <- .large_fit(d, .large_priors(omega = 2, shared = FALSE), n = 2500L)
  expect_s3_class(fit, "BayesTools_fit")
  # The two-dimensional factor owns one gate. Half the slope's squared
  # length is in its span, so selecting both incurs a weight of (1/2)^2.
  p <- 0.45
  joint <- (p^2 / 4) / (1 - p^2 + p^2 / 4)
  gates <- as.matrix(coda::as.mcmc.list(fit))[, c("mu_R2_open[1]", "mu_R2_open[2]")]
  batches <- rowsum(gates[, 1L] * gates[, 2L], rep(1:50, each = 100)) / 100
  se <- stats::sd(as.numeric(batches)) / sqrt(50)
  expect_lt(abs(mean(batches) - joint), 6 * se)
})
