if (file.exists("helper-scenarios.R")) source("helper-scenarios.R") else source("tests/scenarios/helper-scenarios.R")
scenario_start("r2-random")
# testthat::test_file("tests/scenarios/test-r2-random.R")

### Description
# an R-squared budget that owns the random effects of the lme4 sleepstudy
# model, Reaction ~ Days + (1 + Days | Subject) with Days standardized: the
# budget's total (the conditional R-squared), the shares of Days and of the
# random intercept, the fixed share of Days and the marginal R-squared, and
# the effective fixed slope, residual SD, random-effect SDs and correlation
# on the response scale compared with the lme4 maximum-likelihood fit; the
# R-squared quantities of lme4 are the plug-in variance shares of its
# estimates, computed as the budget defines them (second moments over the
# fitted rows, correlations not allocated)

testthat::test_that("sleepstudy random intercept and slope under an R-squared budget", {

  data("sleepstudy", package = "lme4")
  sleepstudy$Subject    <- factor(sleepstudy$Subject)
  sleepstudy$Reaction_z <- as.numeric(scale(sleepstudy$Reaction))
  sleepstudy$Days_s     <- as.numeric(scale(sleepstudy$Days))

  likelihood <- "model{
    for(i in 1:N){
      Reaction_z[i] ~ dnorm(mu[i], pow(sigma, -2))
    }
  }
  "
  data_list <- list(Reaction_z = sleepstudy$Reaction_z, N = nrow(sleepstudy))
  sd_prior  <- prior("normal", list(mean = 0, sd = 1), truncation = list(0, Inf))
  budget    <- prior_R2(random = R2_random())

  ### model fits ----
  fit_lme4 <- lme4::lmer(Reaction_z ~ Days_s + (1 + Days_s | Subject), data = sleepstudy, REML = FALSE)
  budget_fit <- scenario_fit("fit_budget", {
    arguments <- list(
      data = data_list, prior_list = list(sigma = sd_prior),
      formula_list = list(mu = ~ Days + (1 + Days | Subject)), formula_data_list = list(mu = sleepstudy),
      formula_prior_list = list(mu = list(intercept = prior("normal", list(0, 1)), R2 = budget)),
      formula_random_prior_list = list(mu = prior_random()),
      formula_scale_list = list(mu = list(Days = TRUE))
    )
    fit <- bt_fit(
      bt_model(
        syntax = likelihood, data = arguments$data, priors = arguments$prior_list,
        predictors = list(mu = bt_predictor(
          formula = arguments$formula_list$mu, data = arguments$formula_data_list$mu,
          priors = arguments$formula_prior_list$mu,
          random = arguments$formula_random_prior_list$mu,
          scale = arguments$formula_scale_list$mu
        ))
      ),
      chains = 4, adapt = 1000, burnin = 1000, sample = 4000, seed = 1
    )
    log_posterior <- function(parameters, data){
      sum(stats::dnorm(data[["Reaction_z"]], parameters[["mu"]], parameters[["sigma"]], log = TRUE))
    }
    list(fit = fit, marglik = do.call(JAGS_bridgesampling, c(list(fit = fit, log_posterior = log_posterior, seed = 1),
                                                             arguments)))
  })
  fit <- budget_fit[["fit"]]

  ### model summaries ----
  fit_lme4
  print(budget)
  scenario_text("estimates", JAGS_estimates_table(fit))
  scenario_text("marginal-likelihood", round(budget_fit[["marglik"]]$logml, 2))

  ### lme4 comparison ----
  # the BayesTools coefficients and SDs are in residual-SD units of the
  # standardized Days; on the response scale they are multiplied by sigma
  draws <- as.matrix(.fit_to_posterior(fit))
  units <- attr(attr(fit, "prior_list")$mu_R2_allocation, "R2_budget")$units
  eta   <- draws[, paste0("prior_par_eta_mu_R2_allocation[", seq_along(units), "]")]
  phi   <- eta / rowSums(eta)
  colnames(phi) <- units
  sigma <- draws[, "sigma"]
  correlation <- JAGS_estimates_table(fit, return_samples = TRUE)[, "(mu) cor(intercept,Days)"]
  bayestools_draws <- cbind(
    slope          = sigma * draws[, "mu_Days"],
    sigma          = sigma,
    sd_intercept   = sigma * draws[, "mu__xREx__Subject_intercept"],
    sd_slope       = sigma * draws[, "mu__xREx__Subject_Days"],
    correlation    = correlation,
    R2_total       = draws[, "mu_R2"],
    R2_marginal    = draws[, "mu_R2"] * phi[, "Days"] * draws[, "mu_R2_fixed_share_Days"],
    share_Days     = phi[, "Days"],
    share_intercept = phi[, "random_intercept"],
    fixed_share    = draws[, "mu_R2_fixed_share_Days"]
  )

  # lme4's plug-in quantities: the fixed signal is the variance of the fitted
  # fixed slope over the rows, the random children's variances are the SDs
  # squared times the second moments of their columns (1 and (n - 1) / n)
  n  <- nrow(sleepstudy)
  vc <- lme4::VarCorr(fit_lme4)[["Subject"]]
  sd_lme4 <- attr(vc, "stddev")
  slope_lme4 <- lme4::fixef(fit_lme4)[["Days_s"]]
  V_fixed  <- slope_lme4^2 * (n - 1) / n
  V_random <- c(intercept = sd_lme4[[1L]]^2, Days = sd_lme4[[2L]]^2 * (n - 1) / n)
  V_total  <- V_fixed + sum(V_random)
  lme4_values <- c(
    slope           = slope_lme4,
    sigma           = stats::sigma(fit_lme4),
    sd_intercept    = sd_lme4[[1L]],
    sd_slope        = sd_lme4[[2L]],
    correlation     = attr(vc, "correlation")[2L, 1L],
    R2_total        = V_total / (V_total + stats::sigma(fit_lme4)^2),
    R2_marginal     = V_fixed / (V_total + stats::sigma(fit_lme4)^2),
    share_Days      = (V_fixed + V_random[["Days"]]) / V_total,
    share_intercept = V_random[["intercept"]] / V_total,
    fixed_share     = V_fixed / (V_fixed + V_random[["Days"]])
  )

  scenario_comparison(
    "lme4-comparison", names(lme4_values), label = "fit",
    main = "Sleepstudy under an R-squared budget",
    references = list(lme4 = lme4_values),
    posteriors = list(BayesTools = bayestools_draws)
  )
})
