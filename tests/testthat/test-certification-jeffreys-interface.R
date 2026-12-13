skip_if_not_test_profile("certification")
skip_if_not_installed("rjags")
skip_if_not_installed("bridgesampling")
skip_if_not_installed("BayesFactor")

# The R interface of the improper Jeffreys priors (prior_jeffreys()) in live
# fits: JAGS_fit() and JAGS_bridgesampling() against the closed forms of the
# normal model, the JZS regression Bayes factor against BayesFactor::lmBF(),
# refused and accepted model comparisons, a standardized formula with a flat
# intercept, a formula with a random intercept bridged conditionally and
# marginally (also with its SD in units of the residual SD), coefficient
# hypotheses under an improper and a diffuse proper residual SD, the exact
# rescaling of the outcome, and runtime cases. The bounds are fixed in
# advance: posterior quantiles within 4 Monte Carlo
# standard errors (ten comparisons per fit, all of which hold with
# probability 0.9994 under a correct sampler), log marginal likelihoods within
# 4 bridge standard errors (the square root of the relative mean-squared error
# of bridgesampling::error_measures()), combined in quadrature for two bridges
# with a floor of 0.005, and log Bayes factors of the two residual-SD priors
# within 0.05 (the effect of changing that prior) plus 4 paired standard
# errors of four replicates. The mixed-model bridges and the coefficient Bayes
# factor are also checked against independent references computed here: the
# Gaussian model integrated over the coefficients (and, for the SD in units
# of the residual SD, over the residual SD) in closed form, the remaining
# integral by stats::integrate() (relative tolerance 1e-9, below
# 1e-8 in the log), each bridge within 4 of its standard errors (floor
# 0.005), and the mean log Bayes factor of four replicates within 4 of their
# standard errors of the reference shifted by the smoothing bias of the
# kernel ordinate.

.jeffreys_y <- c(4.9765, 2.101, 4.0312, 4.2662, 2.7318, 0.6181, 3.8379, 3.8986, 1.0609, 0.3713, 3.0863, 2.1737)

# log of the integral of the normal likelihood times 1 / sigma over mu and sigma
.jeffreys_closed_logml <- function(y){

  n  <- length(y)
  SS <- sum((y - mean(y))^2)
  lgamma((n - 1) / 2) - (n - 1) / 2 * log(pi) - 0.5 * log(n) - (n - 1) / 2 * log(SS) - log(2)
}

.jeffreys_log_lik <- function(parameters, data){

  sum(stats::dnorm(data$y, parameters$mu, parameters$sigma, log = TRUE))
}

.jeffreys_normal_prior_list <- function(y){

  mu    <- prior_jeffreys("location")
  sigma <- prior_jeffreys("scale")
  attr(mu, "init_range")    <- mean(y) + c(-1, 1) * stats::sd(y) / sqrt(length(y))
  attr(sigma, "init_range") <- stats::sd(y) * c(0.5, 2)
  list(mu = mu, sigma = sigma)
}

.jeffreys_normal_fit <- function(y, seed = 1, sample = 25000){

  prior_list <- .jeffreys_normal_prior_list(y)
  data <- list(y = y, N = length(y))
  fit <- JAGS_fit("model{ for(i in 1:N){ y[i] ~ dnorm(mu, 1 / pow(sigma, 2)) } }", data = data,
                  prior_list = prior_list, chains = 4, adapt = 500, burnin = 1000, sample = sample,
                  seed = seed)
  marglik <- JAGS_bridgesampling(fit, .jeffreys_log_lik, data = data, prior_list = prior_list, seed = seed)
  list(fit = fit, marglik = marglik)
}

# z values of the posterior quantiles of mu and sigma against the closed forms:
# mu = ybar + s / sqrt(n) t_{n-1}, SS / sigma^2 ~ chi^2_{n-1}; the MCSE of a
# quantile is sqrt(p (1 - p) / ESS) over the exact density at the exact
# quantile, ESS that of the indicator below it
.jeffreys_quantile_z <- function(fit, y){

  n <- length(y); df <- n - 1; ybar <- mean(y); SS <- sum((y - ybar)^2)
  s <- sqrt(SS / df / n)
  probs <- c(0.025, 0.25, 0.5, 0.75, 0.975)
  exact <- list(
    mu    = list(quantile = ybar + s * stats::qt(probs, df),
                 density  = function(q) stats::dt((q - ybar) / s, df) / s),
    sigma = list(quantile = sqrt(SS / stats::qchisq(1 - probs, df)),
                 density  = function(q) stats::dchisq(SS / q^2, df) * 2 * SS / q^3)
  )
  chains <- coda::as.mcmc.list(fit)
  unlist(lapply(c("mu", "sigma"), function(parameter){
    draws    <- lapply(chains, function(chain) as.numeric(chain[, parameter]))
    estimate <- stats::quantile(unlist(draws), probs, names = FALSE)
    truth    <- exact[[parameter]]
    ess <- vapply(seq_along(probs), function(k){
      sum(coda::effectiveSize(coda::as.mcmc.list(lapply(draws, function(x){
        coda::mcmc(as.numeric(x <= truth$quantile[k]))
      }))))
    }, numeric(1))
    (estimate - truth$quantile) / (sqrt(probs * (1 - probs) / ess) / truth$density(truth$quantile))
  }))
}

.jeffreys_bridge_se <- function(marglik){

  sqrt(bridgesampling::error_measures(marglik)$re2)
}

test_that("JAGS_fit() and JAGS_bridgesampling() reproduce the normal model's closed forms", {

  y <- .jeffreys_y
  result <- .jeffreys_normal_fit(y)
  fit <- result$fit

  # the module distributions and the default samplers of both nodes
  expect_true("BayesTools" %in% attr(fit, "jags_modules"))
  expect_lt(max(abs(.jeffreys_quantile_z(fit, y))), 4)

  marglik <- result$marglik
  expect_identical(.jeffreys_closed_logml(y), -22.047898037620275)
  expect_lt(abs(marglik$logml - .jeffreys_closed_logml(y)), 4 * .jeffreys_bridge_se(marglik))
  expect_identical(marglik$improper_priors, c(mu = "location", sigma = "scale"))
  line <- "defined up to a constant shared by models with the same improper priors: mu Jeffreys(location), sigma Jeffreys(scale)"
  expect_output(print(marglik), line, fixed = TRUE)
  expect_output(print(summary(marglik)), line, fixed = TRUE)
  models <- models_inference(list(list(fit = fit, marglik = marglik, prior_weights = 1)))
  expect_output(print(model_summary_table(models[[1L]])), "sigma ~ Jeffreys(scale)", fixed = TRUE)

  # a bridge whose callback evaluates the fitted kernel of 'sigma' (passed as
  # an additional parameter) records it all the same, so its comparison with a
  # model with a proper 'sigma' prior is refused as the ordinary bridge's
  data       <- list(y = y, N = length(y))
  prior_list <- attr(fit, "prior_list")
  moved <- JAGS_bridgesampling(fit, function(parameters, data){
    .jeffreys_log_lik(parameters, data) - log(parameters[["sigma"]])
  }, data = data, prior_list = prior_list["mu"], add_parameters = "sigma",
  add_bounds = list(lb = c(sigma = 0), ub = c(sigma = Inf)), seed = 1)
  expect_identical(moved$improper_priors, c(mu = "location", sigma = "scale"))
  proper_fit <- JAGS_fit("model{ for(i in 1:N){ y[i] ~ dnorm(mu, 1 / pow(sigma, 2)) } }", data = data,
                         prior_list = list(mu = prior_list$mu, sigma = prior("lognormal", list(0, 1))),
                         chains = 2, adapt = 500, burnin = 500, sample = 2000, seed = 1)
  proper_marglik <- JAGS_bridgesampling(proper_fit, .jeffreys_log_lik, data = data, seed = 1)
  expect_identical(proper_marglik$improper_priors, c(mu = "location"))
  for(bridge in list(marglik, moved)){
    condition <- tryCatch(models_inference(list(list(fit = fit, marglik = bridge, prior_weights = 1),
                                                list(fit = proper_fit, marglik = proper_marglik, prior_weights = 1))),
                          error = function(e) e)
    expect_s3_class(condition, "BayesTools_improper_prior_mismatch")
  }

  # a failed model without 'mu': 'drop' removes it before the prior families
  # are resolved; 'zero' keeps it in the prior model space, where the mixed
  # prior of 'mu' is undefined
  no_mu <- JAGS_fit("model{ for(i in 1:N){ y[i] ~ dnorm(0, 1 / pow(sigma, 2)) } }", data = data,
                    prior_list = prior_list["sigma"], chains = 2, adapt = 200, burnin = 200, sample = 500, seed = 1)
  failed <- list(list(fit = fit, marglik = marglik, prior_weights = 1),
                 list(fit = no_mu, marglik = bridgesampling_object(NA_real_, improper_priors = c(sigma = "scale")),
                      prior_weights = 1))
  dropped <- suppressWarnings(mix_posteriors(failed, "mu", list(mu = c(FALSE, TRUE)), seed = 1, n_samples = 200,
                                             on_failure = "drop"))
  expect_true(all(as.numeric(dropped$mu) %in% as.matrix(coda::as.mcmc.list(fit))[, "mu"]))
  expect_identical(posterior_metadata(dropped$mu, "measure_unavailable")$cause, "improper_prior")
  zero <- tryCatch(suppressWarnings(mix_posteriors(failed, "mu", list(mu = c(FALSE, TRUE)), seed = 1,
                                                   n_samples = 200, on_failure = "zero")),
                   error = function(e) e)
  expect_s3_class(zero, "BayesTools_improper_prior_mismatch")
  expect_identical(zero$models, 1:2)
  expect_output(print(ensemble_summary_table(models, parameters = c("mu", "sigma"))), "Jeffreys(location)", fixed = TRUE)

  # post-fit summaries and continuation
  expect_true(isTRUE(as.logical(JAGS_check_convergence(fit, attr(fit, "prior_list")))))
  table <- runjags_estimates_table(fit)
  expect_identical(rownames(table), c("mu", "sigma"))
  catalog <- parameter_catalog(fit)
  selection <- parameter_catalog_resolve(catalog, "sigma")
  expect_identical(as.numeric(unlist(parameter_draws(fit, selection))),
                   as.numeric(as.matrix(coda::as.mcmc.list(fit))[, "sigma"]))
  support <- catalog$quantities$support[[match("sigma", catalog$quantities$canonical_name)]]
  expect_identical(support$bounds, c(0, Inf))
  extended <- JAGS_extend(fit, autofit_control = list(sample_extend = 100))
  expect_identical(nrow(as.matrix(coda::as.mcmc.list(extended))), nrow(as.matrix(coda::as.mcmc.list(fit))) + 400L)

  # the prior law is declared unavailable; the posterior is plotted without it
  density <- tryCatch(parameter_prior_density(fit, selection), error = function(e) e)
  expect_s3_class(density, "BayesTools_formula_measure_unavailable")
  expect_s3_class(density, "BayesTools_prior_improper")
  expect_identical(density$reason, "improper_prior")
  expect_identical(density$improper_priors, c(sigma = "scale"))
  mixed <- as_mixed_posteriors(fit, parameters = c("mu", "sigma"))
  expect_identical(as.numeric(mixed$sigma), as.numeric(as.matrix(coda::as.mcmc.list(fit))[, "sigma"]))
  expect_identical(posterior_metadata(mixed$sigma, "measure_unavailable")$cause, "improper_prior")
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  expect_warning(plot_posterior(mixed, "sigma", prior = TRUE), class = "BayesTools_prior_curve_unavailable")
  expect_silent(plot_posterior(mixed, "sigma", prior = FALSE))

  # hypotheses about the parameters with improper priors are undefined
  for(statement in c("sigma > 1", "mu = 0")){
    condition <- tryCatch(hypothesis_BF(fit, statement), error = function(e) e)
    expect_s3_class(condition, "BayesTools_hypothesis_improper_prior")
    expect_identical(condition$statement, statement)
    expect_identical(condition$parameters, sub(" .*$", "", statement))
  }
})

test_that("the normal model's posterior and marginal likelihood rescale exactly with the outcome", {

  y <- .jeffreys_y
  n <- length(y)
  for(scale in c(1e-4, 1e4)){
    # log m(c y) = log m(y) - (n - 1) log c holds for the closed form to rounding
    expect_lt(abs(.jeffreys_closed_logml(scale * y) - (.jeffreys_closed_logml(y) - (n - 1) * log(scale))), 1e-12)
    result <- .jeffreys_normal_fit(scale * y, seed = 2)
    expect_lt(max(abs(.jeffreys_quantile_z(result$fit, scale * y))), 4)
    expect_lt(abs(result$marglik$logml - (.jeffreys_closed_logml(y) - (n - 1) * log(scale))),
              4 * .jeffreys_bridge_se(result$marglik))
  }
})

# A regression with BayesFactor's JZS prior on three slopes. Its centered
# design has X'X / n = I, so beta | g, sigma ~ N(0, g sigma^2 I) with
# g ~ InverseGamma(1/2, r^2 / 2) is the multivariate Cauchy prior with scale r
# on the slopes in units of sigma: the likelihood multiplies the slopes by
# sigma (the 'multiply_by = "sigma"' of a formula; several slopes cannot share
# one formula prior).
.jeffreys_regression <- local({

  set.seed(20261204)
  n <- 50L
  Z <- scale(matrix(stats::rnorm(n * 3L), n, 3L), scale = FALSE)
  X <- sqrt(n) * qr.Q(qr(Z))
  colnames(X) <- c("x1", "x2", "x3")
  y <- 1.5 + 0.8 * (0.35 * X[, 1L] + 0.2 * X[, 2L]) + stats::rnorm(n, 0, 0.8)
  list(n = n, X = X, y = y, r = sqrt(2) / 4)
})

.jeffreys_regression_fit <- function(full, sigma = prior_jeffreys("scale"), seed = 1){

  regression <- .jeffreys_regression
  mu <- prior_jeffreys("location")
  attr(mu, "init_range")    <- mean(regression$y) + c(-0.2, 0.2)
  attr(sigma, "init_range") <- stats::sd(regression$y) * c(0.5, 1.5)
  prior_list <- list(mu = mu, sigma = sigma)
  data <- list(y = regression$y, N = regression$n)
  if(full){
    prior_list$beta <- prior("mcauchy", list(location = 0, scale = regression$r, K = 3))
    data$X <- regression$X
    syntax <- "model{ for(i in 1:N){ y[i] ~ dnorm(mu + sigma * inprod(X[i, ], beta), 1 / pow(sigma, 2)) } }"
    log_lik <- function(parameters, data){
      sum(stats::dnorm(data$y, parameters$mu + parameters$sigma * as.vector(data$X %*% parameters$beta),
                       parameters$sigma, log = TRUE))
    }
  }else{
    syntax <- "model{ for(i in 1:N){ y[i] ~ dnorm(mu, 1 / pow(sigma, 2)) } }"
    log_lik <- .jeffreys_log_lik
  }
  fit <- JAGS_fit(syntax, data = data, prior_list = prior_list, chains = 4, adapt = 1000, burnin = 1000,
                  sample = 10000, seed = seed)
  marglik <- JAGS_bridgesampling(fit, log_lik, data = data, prior_list = prior_list, seed = seed)
  list(fit = fit, marglik = marglik, prior_list = prior_list)
}

test_that("the bridge-sampled JZS Bayes factor equals BayesFactor::lmBF()", {

  regression <- .jeffreys_regression
  expect_lt(max(abs(crossprod(regression$X) / regression$n - diag(3))), 1e-12)
  full <- .jeffreys_regression_fit(TRUE)
  null <- .jeffreys_regression_fit(FALSE)
  expect_identical(full$marglik$improper_priors, c(mu = "location", sigma = "scale"))
  expect_identical(null$marglik$improper_priors, c(mu = "location", sigma = "scale"))
  log_BF <- full$marglik$logml - null$marglik$logml

  reference <- BayesFactor::extractBF(BayesFactor::lmBF(
    y ~ x1 + x2 + x3, data = data.frame(y = regression$y, regression$X),
    rscaleCont = regression$r, progress = FALSE))
  # BayesFactor's value is the one-dimensional integral of Liang et al. (2008)
  # on its scale of g (Liang's g is n g)
  n <- regression$n; p <- 3
  R2 <- 1 - sum(stats::lm.fit(cbind(1, regression$X), regression$y)$residuals^2) /
    sum((regression$y - mean(regression$y))^2)
  integrand <- function(g){
    exp((n - 1 - p) / 2 * log1p(n * g) - (n - 1) / 2 * log1p(n * g * (1 - R2)) +
          0.5 * log(regression$r^2 / 2) - lgamma(0.5) - 1.5 * log(g) - regression$r^2 / (2 * g))
  }
  liang <- log(stats::integrate(integrand, 0, Inf, rel.tol = 1e-12)$value)
  expect_lt(abs(log(reference$bf) - liang), 1e-8)

  bound <- 4 * sqrt(.jeffreys_bridge_se(full$marglik)^2 + .jeffreys_bridge_se(null$marglik)^2) + reference$error
  expect_lt(abs(log_BF - log(reference$bf)), bound)
})

test_that("model comparisons require the same improper priors", {

  full   <- .jeffreys_regression_fit(TRUE)
  null   <- .jeffreys_regression_fit(FALSE)
  proper <- .jeffreys_regression_fit(TRUE, sigma = prior("invgamma", list(1, 1)))
  expect_identical(proper$marglik$improper_priors, c(mu = "location"))

  mismatch <- list(list(fit = full$fit,   marglik = full$marglik,   prior_weights = 1),
                   list(fit = proper$fit, marglik = proper$marglik, prior_weights = 1))
  calls <- list(
    function() ensemble_inference(mismatch, "beta", list(beta = c(FALSE, FALSE))),
    function() models_inference(mismatch),
    function() mix_posteriors(mismatch, "sigma", list(sigma = c(FALSE, FALSE)), seed = 1)
  )
  for(call in calls){
    condition <- tryCatch(call(), error = function(e) e)
    expect_s3_class(condition, "BayesTools_improper_prior_mismatch")
    expect_identical(condition$models, 1:2)
    expect_identical(condition$signatures, list(c(mu = "location", sigma = "scale"), c(mu = "location")))
  }

  same <- list(list(fit = full$fit, marglik = full$marglik, prior_weights = 1),
               list(fit = null$fit, marglik = null$marglik, prior_weights = 1))
  inference <- ensemble_inference(same, "beta", list(beta = c(FALSE, TRUE)))
  expect_equal(inference$beta$BF, exp(full$marglik$logml - null$marglik$logml), tolerance = 1e-12)
  expect_length(models_inference(same), 2L)

  # the draws of a parameter improper in every model mix as usual; its mixed
  # prior is the improper prior, without prior draws or a prior law
  mixed <- mix_posteriors(same, c("mu", "sigma"), list(mu = c(FALSE, FALSE), sigma = c(FALSE, FALSE)), seed = 1)
  draws <- rbind(as.matrix(coda::as.mcmc.list(full$fit))[, c("mu", "sigma")],
                 as.matrix(coda::as.mcmc.list(null$fit))[, c("mu", "sigma")])
  expect_true(all(as.numeric(mixed$sigma) %in% draws[, "sigma"]))
  expect_identical(posterior_metadata(mixed$sigma, "measure_unavailable")$cause, "improper_prior")
  expect_true(is.prior.improper(attr(mixed$sigma, "prior_list")[[1L]]))
  condition <- tryCatch(marginal_posterior(mixed, "mu", prior_samples = TRUE), error = function(e) e)
  expect_s3_class(condition, "BayesTools_prior_improper")
  expect_identical(condition$reason, "improper_prior")

  # plot_ensemble_models() draws the posterior summaries and omits the prior ones
  models <- lapply(models_inference(same), function(model){
    model$fit_summary <- runjags_estimates_table(model$fit)
    model
  })
  inference <- ensemble_inference(same, c("mu", "sigma"), list(mu = c(FALSE, FALSE), sigma = c(FALSE, FALSE)))
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  expect_warning(plot <- plot_ensemble_models(models, mixed, inference, "sigma", prior = TRUE, plot_type = "ggplot"),
                 class = "BayesTools_prior_curve_unavailable")
  expect_s3_class(plot, "ggplot")
})

test_that("a standardized formula with a flat intercept keeps its original-scale intercept and slope hypotheses", {

  set.seed(31)
  n <- 60L
  data <- data.frame(x = stats::rnorm(n, 2, 1.5), f = factor(rep(c("a", "b", "c"), length.out = n)))
  y <- 1 + 0.3 * data$x + c(a = 0, b = 0.4, c = -0.2)[as.character(data$f)] + stats::rnorm(n)
  intercept <- prior_jeffreys("location")
  sigma     <- prior_jeffreys("scale")
  attr(intercept, "init_range") <- mean(y) + c(-0.3, 0.3)
  attr(sigma, "init_range")     <- stats::sd(y) * c(0.5, 1.5)
  slope <- prior("cauchy", list(0, sqrt(2) / 4))
  attr(slope, "multiply_by") <- "sigma"
  factor_prior <- prior_factor("mcauchy", list(location = 0, scale = 0.5), contrast = "orthonormal")
  attr(factor_prior, "multiply_by") <- "sigma"
  model_syntax <- "model{ for(i in 1:N){ y[i] ~ dnorm(mu[i], 1 / pow(sigma, 2)) } }"
  formula_prior_list <- list(mu = list(intercept = intercept, x = slope, f = factor_prior))
  fit <- JAGS_fit(model_syntax, data = list(y = y, N = n), prior_list = list(sigma = sigma),
                  formula_list = list(mu = ~ x + f), formula_data_list = list(mu = data),
                  formula_prior_list = formula_prior_list, formula_scale_list = list(mu = list(x = TRUE)),
                  chains = 2, adapt = 500, burnin = 500, sample = 4000, seed = 3,
                  sampler_blocks = list(c("mu_intercept", "sigma")))
  expect_identical(attr(fit, "sampler_declarations")$blocks$node, c("mu_intercept", "sigma"))

  # the original-scale intercept is the fitted intercept minus the standardized
  # slope's contribution at the mean of x (in units of sigma)
  fitted <- as.matrix(coda::as.mcmc.list(fit))
  expected <- fitted[, "mu_intercept"] - fitted[, "sigma"] * fitted[, "mu_x"] * mean(data$x) / stats::sd(data$x)
  mixed <- as_mixed_posteriors(fit, parameters = "mu_intercept", transform_scaled = TRUE, apply_modifiers = FALSE)
  expect_equal_each(as.numeric(mixed$mu_intercept), expected, tolerance = 1e-12)
  # its prior is the flat improper prior shifted by a quantity independent of
  # the intercept, which is the same flat prior: the law is unavailable
  density <- tryCatch(posterior_measure_check(mixed$mu_intercept, "prior_density"), error = function(e) e)
  expect_s3_class(density, "BayesTools_prior_improper")
  expect_identical(density$reason, "improper_prior")
  # the flat intercept makes it atom-free: its posterior plots, with the prior
  # curve declared unavailable
  expect_true(posterior_measure_check(mixed$mu_intercept, "atoms"))
  expect_length(.posterior_atoms_get(mixed$mu_intercept)$mass, 0L)
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  expect_s3_class(plot_posterior(mixed, "mu_intercept", plot_type = "ggplot"), "ggplot")
  expect_warning(plot_posterior(mixed, "mu_intercept", plot_type = "ggplot", prior = TRUE),
                 class = "BayesTools_prior_curve_unavailable")
  # prior draws of the fit are refused with the typed condition
  expect_error(transform_prior_samples(fit, n_samples = 64, seed = 6), class = "BayesTools_prior_improper")

  # the catalog keeps this intercept on the fitted scale (the slope's
  # multiplier is a model state) and records its improper prior
  catalog <- parameter_catalog(fit, apply_modifiers = FALSE)
  selection <- parameter_catalog_resolve(catalog, "mu_intercept")
  expect_identical(as.numeric(unlist(parameter_draws(fit, selection))), as.numeric(fitted[, "mu_intercept"]))
  record <- tryCatch(parameter_prior_density(fit, selection), error = function(e) e)
  expect_s3_class(record, "BayesTools_formula_measure_unavailable")
  expect_identical(record$reason, "improper_prior")
  expect_identical(record$improper_priors, c(mu_intercept = "location"))
  support <- catalog$quantities$support[[match("mu_intercept", catalog$quantities$canonical_name)]]
  expect_identical(support$bounds, c(-Inf, Inf))

  # hypotheses on the slope and the factor levels evaluate; those on the
  # intercept are undefined, also on the original scale
  for(statement in c("mu_x = 0", "mu_x > 0", "mu_f[b] = mu_f[c]", "mu_f[b] > mu_f[c]")){
    result <- hypothesis_BF(fit, statement, apply_modifiers = FALSE)
    expect_true(is.finite(result$BF[[1L]]) && result$BF[[1L]] > 0, info = statement)
  }
  condition <- tryCatch(hypothesis_BF(fit, "mu_intercept = 0", apply_modifiers = FALSE), error = function(e) e)
  expect_s3_class(condition, "BayesTools_hypothesis_improper_prior")
  expect_identical(condition$parameters, "mu_intercept")
  condition <- tryCatch(hypothesis_BF(fit, "mu_intercept > 0", transform_scaled = TRUE, apply_modifiers = FALSE),
                        error = function(e) e)
  expect_s3_class(condition, "BayesTools_hypothesis_improper_prior")
  expect_identical(condition$parameters, c("mu_intercept", "sigma"))

  # marginal means include the intercept: no Bayes factor, with the reason
  inference <- suppressWarnings(as_marginal_inference(
    model = fit, parameters = c("mu_intercept", "mu_x", "mu_f"), marginal_parameters = "mu_f",
    conditional_list = list(mu_f = "mu_f"), conditional_rule = "AND", formula = ~ f, silent = TRUE))
  expect_true(all(is.na(unlist(inference$inference$mu_f))))
  expect_identical(attr(inference$inference$mu_f$b, "warnings"),
                   "Prior density for 'b' is unavailable: the priors of 'mu_intercept' and 'sigma' are improper.")
  # and their hypotheses name those priors and the statement as submitted
  means <- inference$conditional$mu_f
  for(statement in c("mu_f[b] > 0", "mu_f[b] > mu_f[c]", "mu_f[b] < 0 vs mu_f[b] = 0 vs mu_f[b] > 0")){
    condition <- tryCatch(hypothesis_BF(means, hypothesis = statement, parameter = "mu_f", seed = 1),
                          error = function(e) e)
    expect_s3_class(condition, "BayesTools_hypothesis_improper_prior")
    expect_identical(condition$statement, statement)
    expect_identical(condition$parameters, c("mu_intercept", "sigma"))
  }
  condition <- tryCatch(hypothesis_BF(means$b, hypothesis = "b > 0", parameter = "b", seed = 1), error = function(e) e)
  expect_s3_class(condition, "BayesTools_hypothesis_improper_prior")
  expect_identical(condition$parameters, c("mu_intercept", "sigma"))
  statement <- "sigma < 0.8 vs sigma = 0.8 vs sigma > 0.8"
  condition <- tryCatch(hypothesis_BF(fit, statement), error = function(e) e)
  expect_s3_class(condition, "BayesTools_hypothesis_improper_prior")
  expect_identical(condition$statement, statement)

  # a statement parsed and resolved against the catalog is refused by every
  # entry point that evaluates it
  ast <- hypothesis_parse("sigma > 1", catalog = catalog)
  expect_s3_class(hypothesis_resolve(ast, catalog), "BayesTools_hypothesis_resolution")
  statement <- hypothesis_render(ast)
  draws <- marginal_posterior(as_mixed_posteriors(fit, parameters = "sigma"), "sigma")
  conditions <- list(
    hypothesis_BF       = tryCatch(hypothesis_BF(fit, statement), error = function(e) e),
    hypothesis_BF_model = tryCatch(hypothesis_BF_model(fit, statement), error = function(e) e),
    draws               = tryCatch(hypothesis_BF(draws, hypothesis = ast, parameter = "sigma", seed = 1),
                                   error = function(e) e)
  )
  for(entry in names(conditions)){
    expect_s3_class(conditions[[entry]], "BayesTools_hypothesis_improper_prior")
    expect_identical(conditions[[entry]]$parameters, "sigma", info = entry)
  }

  # the bridge reads the intercept's kernel and records the improper priors
  marglik <- JAGS_bridgesampling(
    fit, log_posterior = function(parameters, data){
      sum(stats::dnorm(data$y, parameters[["mu"]], parameters[["sigma"]], log = TRUE))
    },
    data = list(y = y, N = n), prior_list = list(sigma = sigma), formula_list = list(mu = ~ x + f),
    formula_data_list = list(mu = data), formula_prior_list = formula_prior_list,
    formula_scale_list = list(mu = list(x = TRUE)), seed = 3)
  expect_true(is.finite(marglik$logml))
  expect_identical(marglik$improper_priors, c(mu_intercept = "location", sigma = "scale"))
})

test_that("fits refuse improper priors that JAGS would draw or that no data inform", {

  y <- .jeffreys_y
  prior_list <- .jeffreys_normal_prior_list(y)
  syntax <- "model{ for(i in 1:N){ y[i] ~ dnorm(mu, 1 / pow(sigma, 2)) } }"
  data <- list(y = y, N = length(y))

  # without the attribute (before JAGS runs)
  without_range <- prior_list
  attr(without_range$sigma, "init_range") <- NULL
  condition <- tryCatch(JAGS_fit(syntax, data = data, prior_list = without_range, chains = 1, seed = 1),
                        error = function(e) e)
  expect_s3_class(condition, "BayesTools_init_range_invalid")
  expect_identical(condition$reason, "required")

  # prior-only sampling: a node that the model never reads
  unused <- c(prior_list, list(nu = prior_list$mu))
  condition <- tryCatch(JAGS_fit(syntax, data = data, prior_list = unused, chains = 1, seed = 1),
                        error = function(e) e)
  expect_s3_class(condition, "BayesTools_prior_improper_unsupported")
  expect_identical(condition$parameter, "nu")
  expect_error(JAGS_fit("model{}", prior_list = prior_list["mu"], chains = 1, seed = 1),
               class = "BayesTools_prior_improper_unsupported")
})

# A formula with a standardized predictor, coefficients in units of sigma and
# a random intercept (the data of the review's numerical check).
.jeffreys_mixed <- local({

  set.seed(499)
  n <- 48L
  group <- factor(rep(letters[1:4], each = 12))
  x <- stats::rnorm(n, 2, 1.4)
  f <- factor(rep(letters[1:3], length.out = n))
  y <- 0.7 + 0.18 * as.numeric(scale(x)) + 0.08 * (f == "b") + c(-0.6, 0.25, 0.45, -0.15)[group] + stats::rnorm(n)
  list(data = list(y = y, N = n), predictors = data.frame(x = x, f = f, g = group))
})

.jeffreys_mixed_fit <- function(sigma, random = TRUE, sample = 10000, seed = 431){

  mixed <- .jeffreys_mixed
  y <- mixed$data$y
  intercept <- prior_jeffreys("location")
  attr(intercept, "init_range") <- mean(y) + stats::sd(y) * c(-0.5, 0.5)
  slope <- prior("normal", list(0, 0.6))
  attr(slope, "multiply_by") <- "sigma"
  factor_prior <- prior_factor("mnormal", list(0, 0.6), contrast = "orthonormal")
  attr(factor_prior, "multiply_by") <- "sigma"
  JAGS_fit("model{ for(i in 1:N){ y[i] ~ dnorm(mu[i], 1 / pow(sigma, 2)) } }", data = mixed$data,
           prior_list = list(sigma = sigma),
           formula_list = list(mu = if(random) ~ x + f + (1 | g) else ~ x + f),
           formula_data_list = list(mu = mixed$predictors),
           formula_prior_list = list(mu = list(intercept = intercept, x = slope, f = factor_prior)),
           formula_scale_list = list(mu = list(x = TRUE)),
           formula_random_prior_list = if(random) list(mu = prior_random(g = random_block(
             sd = prior("normal", list(0, 1), truncation = list(0, Inf))))),
           chains = 4, adapt = 1000, burnin = 1500, sample = sample, seed = seed)
}

.jeffreys_mixed_sigma <- function(){

  sigma <- prior_jeffreys("scale")
  attr(sigma, "init_range") <- stats::sd(.jeffreys_mixed$data$y) * c(0.65, 1.6)
  sigma
}

# The model of .jeffreys_mixed_fit() with the coefficients integrated out:
# y ~ N(1 b0, V) after the flat intercept b0 and with V = sigma^2 (I + 0.36
# (x_s x_s' + E (I - J / 3) E')) + tau^2 Z Z' (the slope and the orthonormal
# factor coefficients N(0, (0.6 sigma)^2), whatever the orthonormal coding,
# the random intercepts N(0, tau^2)); the log of its density with b0
# integrated out, from the data and the design built here.
.jeffreys_mixed_reference <- local({

  mixed <- .jeffreys_mixed
  y <- mixed$data$y; n <- length(y); ones <- rep(1, n)
  x <- mixed$predictors$x
  x_s <- (x - mean(x)) / stats::sd(x)
  E <- stats::model.matrix(~ f - 1, mixed$predictors)
  Z <- stats::model.matrix(~ g - 1, mixed$predictors)
  factor_cov <- 0.36 * E %*% (diag(3) - 1 / 3) %*% t(E)
  log_density <- function(sigma, tau, slope = TRUE){
    cov <- sigma^2 * (diag(n) + factor_cov + if(slope) 0.36 * tcrossprod(x_s) else 0) + tau^2 * tcrossprod(Z)
    upper <- chol(cov)
    a <- backsolve(upper, ones, transpose = TRUE)
    b <- backsolve(upper, y, transpose = TRUE)
    -(n - 1) / 2 * log(2 * pi) - sum(log(diag(upper))) - log(sum(a^2)) / 2 -
      (sum(b^2) - sum(a * b)^2 / sum(a^2)) / 2
  }
  list(
    # log marginal likelihood with the random intercept: the integral over
    # log(sigma) (p(sigma) = 1 / sigma) and tau ~ N+(0, 1), on limits outside
    # of which the integrand is negligible (wider ones change it by < 1e-10)
    logml = function(){
      shift <- -log_density(1, 0.5)
      inner <- function(tau) vapply(tau, function(t){
        stats::integrate(function(s) vapply(s, function(si) exp(log_density(exp(si), t) + shift), 0),
                         log(0.2), log(5), rel.tol = 1e-10)$value
      }, 0)
      log(stats::integrate(function(tau) inner(tau) * 2 * stats::dnorm(tau), 0, 6, rel.tol = 1e-9)$value) - shift
    },
    # log BF10 of 'mu_x = 0' without the random intercept: with V = sigma^2 W,
    # int sigma^-n exp(-Q / (2 sigma^2)) dsigma = Gamma((n - 1) / 2) (Q / 2)^(-(n - 1) / 2) / 2
    # cancels to the ratio of |W|, 1' W^-1 1 and Q of the two models
    log_BF10_slope = function(){
      terms <- function(slope){
        W <- diag(n) + factor_cov + if(slope) 0.36 * tcrossprod(x_s) else 0
        upper <- chol(W)
        a <- backsolve(upper, ones, transpose = TRUE)
        b <- backsolve(upper, y, transpose = TRUE)
        -sum(log(diag(upper))) - log(sum(a^2)) / 2 - (n - 1) / 2 * log(sum(b^2) - sum(a * b)^2 / sum(a^2))
      }
      terms(TRUE) - terms(FALSE)
    }
  )
})

# The shift of the log posterior ordinate at zero by the kernel smoothing of
# the hypothesis (a Gaussian kernel with bandwidth h = bw.nrd0()): for a normal
# posterior N(m, s^2) the smoothed density is N(m, s^2 + h^2), so the log
# ordinate changes by -log(1 + r) / 2 + z^2 r / (2 (1 + r)) with r = h^2 / s^2
# and z = m / s.
.jeffreys_kernel_shift <- function(draws){

  r <- (stats::bw.nrd0(draws) / stats::sd(draws))^2
  z <- mean(draws) / stats::sd(draws)
  -log(1 + r) / 2 + z^2 * r / (2 * (1 + r))
}

# The likelihood with the random intercepts integrated out:
# y ~ N(mu, Z G Z' + sigma^2 I).
.jeffreys_marginal_log_lik <- function(parameters, data, bridge_context){

  covariance <- bridge_context$marginalized_random$mu$covariance + diag(parameters$sigma^2, length(data$y))
  upper <- chol(covariance)
  z <- backsolve(upper, data$y - parameters$mu, transpose = TRUE)
  -length(z) * log(2 * pi) / 2 - sum(log(diag(upper))) - sum(z^2) / 2
}

test_that("the conditional and marginalized bridges of a formula with a random intercept agree", {

  fit  <- .jeffreys_mixed_fit(.jeffreys_mixed_sigma())
  data <- .jeffreys_mixed$data
  conditional <- JAGS_bridgesampling(fit, .jeffreys_log_lik, data = data, seed = 432)
  marginal <- JAGS_bridgesampling(fit, .jeffreys_marginal_log_lik, data = data, bridge_context = "marginal",
                                  formula_random_effects_marginalize_list = list(mu = "g"), seed = 432)

  # each bridge against the independent reference (-72.1689693843 on the
  # development machine), and the two against each other
  reference <- .jeffreys_mixed_reference$logml()
  for(marglik in list(conditional, marginal)){
    expect_identical(marglik$improper_priors, c(mu_intercept = "location", sigma = "scale"))
    expect_lt(abs(marglik$logml - reference), max(0.005, 4 * .jeffreys_bridge_se(marglik)))
  }
  bound <- max(0.005, 4 * sqrt(.jeffreys_bridge_se(conditional)^2 + .jeffreys_bridge_se(marginal)^2))
  expect_lt(abs(conditional$logml - marginal$logml), bound)
})

# The remedy of a refused improper SD source: a proper half-normal SD of a
# random intercept in units of the residual SD (multiply_by = "sigma") under
# p(sigma) = 1 / sigma and a flat intercept (the data of the review's check).
.jeffreys_unit_sd <- list(
  data       = list(y = c(-0.24, 0.15, 0.5, 0.12, -0.5, 0.77, -0.2, 0.3), N = 8L),
  predictors = data.frame(g = factor(rep(letters[1:4], each = 2L)))
)

# Its log marginal likelihood: with tau = rho sigma, rho ~ N+(0, 1), the
# random intercepts and the flat intercept b0 integrated out leave
# y ~ N(1 b0, sigma^2 W), W = I + rho^2 Z Z', and
# (2 pi sigma^2)^(-(n - 1) / 2) |W|^(-1 / 2) (1' W^-1 1)^(-1 / 2) exp(-Q / (2 sigma^2))
# with Q = y' W^-1 y - (1' W^-1 y)^2 / 1' W^-1 1; times 1 / sigma, the integral
# over sigma is Gamma((n - 1) / 2) (Q / 2)^(-(n - 1) / 2) / 2, and the one over
# rho is left to stats::integrate().
.jeffreys_unit_sd_reference <- function(){

  y <- .jeffreys_unit_sd$data$y; n <- length(y); ones <- rep(1, n)
  ZZ <- tcrossprod(stats::model.matrix(~ g - 1, .jeffreys_unit_sd$predictors))
  log_given_rho <- function(rho){
    upper <- chol(diag(n) + rho^2 * ZZ)
    a <- backsolve(upper, ones, transpose = TRUE)
    b <- backsolve(upper, y, transpose = TRUE)
    Q <- sum(b^2) - sum(a * b)^2 / sum(a^2)
    -(n - 1) / 2 * log(2 * pi) - sum(log(diag(upper))) - log(sum(a^2)) / 2 +
      lgamma((n - 1) / 2) - (n - 1) / 2 * log(Q / 2) - log(2)
  }
  shift <- -log_given_rho(1)
  integrand <- function(rho) vapply(rho, function(r) exp(log_given_rho(r) + shift), 0) * 2 * stats::dnorm(rho)
  log(stats::integrate(integrand, 0, Inf, rel.tol = 1e-9)$value) - shift
}

test_that("a random-intercept SD in units of the improper residual SD bridges to its reference", {

  sigma <- prior_jeffreys("scale")
  attr(sigma, "init_range") <- c(0.4, 1)
  intercept <- prior_jeffreys("location")
  attr(intercept, "init_range") <- c(-0.3, 0.3)
  sd <- prior("normal", list(0, 1), truncation = list(0, Inf))
  attr(sd, "multiply_by") <- "sigma"
  data <- .jeffreys_unit_sd$data
  fit <- JAGS_fit("model{ for(i in 1:N){ y[i] ~ dnorm(mu[i], 1 / pow(sigma, 2)) } }", data = data,
                  prior_list = list(sigma = sigma), formula_list = list(mu = ~ 1 + (1 | g)),
                  formula_data_list = list(mu = .jeffreys_unit_sd$predictors),
                  formula_prior_list = list(mu = list(intercept = intercept)),
                  formula_random_prior_list = list(mu = prior_random(g = random_block(sd = sd))),
                  chains = 2, adapt = 800, burnin = 1500, sample = 10000, seed = 433)
  conditional <- JAGS_bridgesampling(fit, .jeffreys_log_lik, data = data, seed = 434)
  marginal <- JAGS_bridgesampling(fit, .jeffreys_marginal_log_lik, data = data, bridge_context = "marginal",
                                  formula_random_effects_marginalize_list = list(mu = "g"), seed = 434)

  # each bridge against the independent reference (-5.9226244442 on the
  # development machine)
  reference <- .jeffreys_unit_sd_reference()
  for(marglik in list(conditional, marginal)){
    expect_identical(marglik$improper_priors, c(mu_intercept = "location", sigma = "scale"))
    expect_lt(abs(marglik$logml - reference), max(0.005, 4 * .jeffreys_bridge_se(marglik)))
  }
})

test_that("a coefficient hypothesis under the improper residual SD agrees with a diffuse proper one", {

  # coefficients in units of sigma are tested on the scale of their prior, so
  # the Bayes factor of 'mu_x = 0' barely depends on the prior of sigma: the
  # improper one against InvGamma(0.001, 0.001) truncated to [0.02, 25], each
  # fitted with four paired seeds
  improper <- .jeffreys_mixed_sigma()
  proper   <- prior("invgamma", list(0.001, 0.001), truncation = list(0.02, 25))
  attr(proper, "init_range") <- attr(improper, "init_range")
  # each replicate: the log Bayes factor and the kernel shift of its ordinate
  log_BF <- function(sigma, seed){
    fit <- .jeffreys_mixed_fit(sigma, random = FALSE, sample = 3000, seed = seed)
    c(log_BF = log(hypothesis_BF(fit, "mu_x = 0", seed = seed, apply_modifiers = FALSE)$BF[[1L]]),
      shift  = .jeffreys_kernel_shift(as.matrix(coda::as.mcmc.list(fit))[, "mu_x"]))
  }
  improper_BF <- vapply(701:704, function(seed) log_BF(improper, seed), numeric(2))
  proper_BF   <- vapply(701:704, function(seed) log_BF(proper, seed), numeric(2))
  difference  <- improper_BF["log_BF", ] - proper_BF["log_BF", ]
  bound <- 0.05 + 4 * stats::sd(difference) / sqrt(length(difference))
  expect_lt(abs(mean(difference)), bound)

  # the improper fits against the closed form (log BF10 = -1.1962963915 on
  # the development machine): the kernel ordinate differs from the posterior
  # density by the smoothing shift (about -0.005 here), the log Bayes factor
  # (log prior ordinate minus log posterior ordinate) by minus it
  expected <- .jeffreys_mixed_reference$log_BF10_slope() - mean(improper_BF["shift", ])
  bound <- 4 * stats::sd(improper_BF["log_BF", ]) / sqrt(ncol(improper_BF))
  expect_lt(abs(mean(improper_BF["log_BF", ]) - expected), bound)
})

test_that("fits with improper priors restart, take joint sampler markers and read data through deterministic nodes", {

  y <- .jeffreys_y
  data <- list(y = y, N = length(y))
  prior_list <- .jeffreys_normal_prior_list(y)

  # a node that reaches the data through two deterministic steps fits:
  # y_i ~ N(2 (mu + 1), 1) gives mu | y ~ N(mean(y) / 2 - 1, 1 / (4 N))
  flat <- prior_jeffreys("location")
  attr(flat, "init_range") <- c(-1, 2)
  fit <- JAGS_fit("model{ a <- mu + 1; for(i in 1:N){ m[i] <- 2 * a; y[i] ~ dnorm(m[i], 1) } }", data = data,
                  prior_list = list(mu = flat), chains = 2, adapt = 500, burnin = 500, sample = 4000, seed = 1)
  draws <- as.numeric(as.matrix(coda::as.mcmc.list(fit))[, "mu"])
  mcse  <- stats::sd(draws) / sqrt(coda::effectiveSize(coda::as.mcmc.list(fit))[["mu"]])
  expect_lt(abs(mean(draws) - (mean(y) / 2 - 1)), 4 * mcse)

  # joint sampler markers on both improper nodes: the factor slice sampler
  # updates them, and the posterior quantiles are the closed forms'
  joint <- function(prior_list, formula_design, data){
    list(markers = list(
      list(name = "jeffreys_joint_mu",    distribution = "dbt_block", arguments = list("mu", 1)),
      list(name = "jeffreys_joint_sigma", distribution = "dbt_block", arguments = list("sigma", 1))
    ))
  }
  fit <- JAGS_fit("model{ for(i in 1:N){ y[i] ~ dnorm(mu, 1 / pow(sigma, 2)) } }", data = data,
                  prior_list = prior_list, chains = 2, adapt = 500, burnin = 500, sample = 5000, seed = 1,
                  sampler_joint = joint, jags_modules = "BayesTools")
  samplers <- fit$samplers$Sampler[fit$samplers$Node %in% c("mu", "sigma")]
  expect_identical(samplers, rep("BayesTools::FactorSlice", 2L))
  expect_lt(max(abs(.jeffreys_quantile_z(fit, y))), 4)

  # an attempt whose start is outside the support of the model restarts with
  # new starts drawn from 'init_range' (the first seed whose first starts
  # include a negative 'mu' and whose restart starts are positive)
  start <- prior_jeffreys("location")
  attr(start, "init_range") <- c(-1, 1)
  seed <- which(vapply(seq_len(200), function(i){
    first  <- .JAGS_fit_inits(list(mu = start), chains = 2L, seed = i)
    second <- .JAGS_fit_inits(list(mu = start), chains = 2L, seed = .JAGS_restart_seeds(i, 1L)[[1L]],
                              spread_starts = FALSE)
    any(vapply(first, function(x) x$mu < 0, logical(1))) && all(vapply(second, function(x) x$mu > 0, logical(1)))
  }, logical(1)))[[1L]]
  restarted <- JAGS_fit("model{ y ~ dnorm(mu, 1); present ~ dbern(step(mu)) }", data = list(y = 0.3, present = 1),
                        prior_list = list(mu = start), chains = 2, adapt = 250, burnin = 100, sample = 220, seed = seed,
                        autofit = TRUE, autofit_control = list(restarts = 2, sample_extend = 1, max_extend = 1,
                          min_ESS = NULL, max_Rhat = NULL, max_error = NULL, max_SD_error = NULL, burnin_max_Rhat = NULL))
  expect_s3_class(restarted, "BayesTools_fit")
  expect_true(any(grepl("JAGS fitting attempt 1 failed and was restarted", attr(restarted, "warnings"), fixed = TRUE)))
  expect_true(all(as.matrix(coda::as.mcmc.list(restarted))[, "mu"] >= 0))
})
