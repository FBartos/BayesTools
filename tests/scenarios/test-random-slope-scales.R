if (file.exists("helper-scenarios.R")) source("helper-scenarios.R") else source("tests/scenarios/helper-scenarios.R")
scenario_start("random-slope-scales")

### Description
# Fit each sleepstudy model in BayesTools and lme4 on the same predictors.
# Compare on the original predictor units, including a subject's random slope.

testthat::test_that("sleepstudy random slopes on fitted and original scales", {

  data <- lme4::sleepstudy
  data$Reaction_z <- as.numeric(scale(data$Reaction))
  data$Late <- pmax(data$Days - 4.5, 0)
  data$Phase <- factor(ifelse(data$Days < 5, "early", "late"))
  contrasts(data$Phase) <- stats::contr.treatment(levels(data$Phase))
  subject <- data[data$Subject == "308" & data$Days %in% c(0, 1), ]
  days_scales <- list(raw = character(), scaled = "Days")
  two_scales <- list(raw = character(), partial = "Days", scaled = c("Days", "Late"))

  likelihood <- "model{
    for(i in 1:N){
      Reaction_z[i] ~ dnorm(mu[i], pow(sigma, -2))
    }
  }"
  normal <- function(sd) prior("normal", list(mean = 0, sd = sd))
  half_normal <- function(sd) prior("normal", list(mean = 0, sd = sd), truncation = list(0, Inf))

  fit_bayestools <- function(formula, scaled, random_prior, samples = 4000) {
    # Express the continuous slope prior widths in each fitted design's units.
    width <- function(x) if (x %in% scaled) 2 else 2 / stats::sd(data[[x]])
    fixed <- list(intercept = normal(2), Days = normal(width("Days")), Late = normal(width("Late")),
                  Phase = prior_factor("normal", list(mean = 0, sd = 2), contrast = "treatment"))
    terms <- c("intercept", all.vars(reformulas::nobars(formula)))
    JAGS_fit(
      model_syntax = likelihood, data = list(Reaction_z = data$Reaction_z, N = nrow(data)),
      prior_list = list(sigma = half_normal(1)),
      formula_list = list(mu = formula), formula_data_list = list(mu = data),
      formula_prior_list = list(mu = fixed[terms]),
      formula_random_prior_list = list(mu = random_prior(half_normal, width)),
      formula_scale_list = list(mu = stats::setNames(as.list(rep(TRUE, length(scaled))), scaled)),
      chains = 4, adapt = 1000, burnin = 2000, sample = samples, seed = 219
    )
  }

  fit_lme4 <- function(formula, scales) {
    lapply(scales, function(scaled) {
      fitted_data <- data
      fitted_data[scaled] <- lapply(fitted_data[scaled], function(x) as.numeric(scale(x)))
      lme4::lmer(stats::update(formula, Reaction_z ~ .), data = fitted_data, REML = FALSE)
    })
  }

  lme4_reference <- function(fit, scaled, name, correlated) {
    # If b is on fitted units, A b and A V A' are on original units.
    fixed <- names(lme4::fixef(fit))
    random <- colnames(lme4::VarCorr(fit)$Subject)
    A <- diag(length(fixed))
    dimnames(A) <- list(fixed, fixed)
    for (x in scaled) {
      A[x, x] <- 1 / stats::sd(data[[x]])
      A["(Intercept)", x] <- -mean(data[[x]]) * A[x, x]
    }
    B <- A[random, random, drop = FALSE]
    labels <- function(x) sub("^Phaselate$", "Phase[late]", sub("^[(]Intercept[)]$", "intercept", x))
    pairs <- which(lower.tri(B) & (correlated | tcrossprod(B) != 0), arr.ind = TRUE)
    population <- function(model) {
      V <- B %*% as.matrix(lme4::VarCorr(model)$Subject) %*% t(B)
      sd <- sqrt(diag(V))
      rho <- V[pairs] / (sd[pairs[, 1L]] * sd[pairs[, 2L]])
      rho[!is.finite(rho)] <- NA_real_
      names(rho) <- if (nrow(pairs)) paste0("cor(", labels(random[pairs[, 2L]]), ",", labels(random[pairs[, 1L]]), ")")
      c(stats::setNames(drop(A %*% lme4::fixef(model)), labels(fixed)), sigma = stats::sigma(model),
        stats::setNames(sd, paste0("sd(", labels(random), ")")), rho)
    }
    reference <- scenario_fit(paste0("lme4_ci_", name), {
      boot <- lme4::bootMer(fit, population, nsim = 499, seed = 319)
      cbind(estimate = boot$t0, t(apply(boot$t, 2L, stats::quantile, c(.025, .975), na.rm = TRUE)))
    })
    colnames(reference) <- c("estimate", "lCI", "uCI")
    reference <- cbind(reference, SE = c(sqrt(diag(A %*% as.matrix(stats::vcov(fit)) %*% t(A))),
                                        rep(NA_real_, nrow(reference) - length(fixed))))
    if (!correlated && !length(scaled) && "(Intercept)" %in% random) {
      reference <- rbind(reference, "cor(intercept,Days)" = c(0, 0, 0, NA))
    }
    # Conditional Days slope for subject 308, in original units.
    effects <- lme4::ranef(fit, condVar = TRUE)$Subject
    i <- match("308", rownames(effects))
    j <- match("Days", names(effects))
    slope <- effects[i, j] * B["Days", "Days"]
    se <- sqrt(attr(effects, "postVar")[j, j, i]) * B["Days", "Days"]
    rbind(reference, "Subject 308 slope" = c(slope, slope + stats::qnorm(c(.025, .975)) * se, se))
  }

  compare <- function(bayes_fits, lme4_fits, scales, model, correlated = FALSE) {
    references <- Map(lme4_reference, lme4_fits, scales, paste(model, names(scales), sep = "_"),
                      MoreArgs = list(correlated = correlated))
    posteriors <- Map(function(fit, reference, scaled) {
      draws <- JAGS_estimates_table(fit, return_samples = TRUE, transform_scaled = TRUE,
                                   random_effects_summary = "full")
      coefficients <- setdiff(rownames(reference), "Subject 308 slope")
      induced <- "cor(intercept,Days)" %in% coefficients && !correlated
      if (induced) coefficients <- setdiff(coefficients, "cor(intercept,Days)")
      draws <- scenario_draws(draws, stats::setNames(ifelse(coefficients == "sigma", "sigma",
                                                           paste0("(mu) ", coefficients)), coefficients))
      # The fitted zero becomes a covariance of -mean(Days) * var(Days) after centering.
      if (induced) {
        shift <- if ("Days" %in% scaled) mean(data$Days) else 0
        draws <- cbind(draws, "cor(intercept,Days)" = -shift * draws[, "sd(Days)"] / draws[, "sd(intercept)"])
      }
      prediction <- JAGS_predict_formula(fit, "mu", data = subject, formula_target = "conditional", components = TRUE)
      random <- prediction$value - prediction$components$fixed
      cbind(draws, "Subject 308 slope" = random[2L, ] - random[1L, ])
    }, bayes_fits, references, scales)
    names(references) <- paste("lme4", names(scales))
    names(posteriors) <- paste("BayesTools", names(scales))
    list(parameters = unique(unlist(lapply(references, rownames))), references = references, posteriors = posteriors)
  }

  ### 1. Random slope without a random intercept ----
  slope_only <- ~ Days + diag(0 + Days | Subject)
  slope_only_prior <- function(sd, width) prior_random(Subject = random_block(sd = sd(width("Days"))))
  slope_only_lme4 <- fit_lme4(slope_only, days_scales)
  slope_only_raw <- scenario_fit("slope_only_raw", { fit_bayestools(slope_only, character(), slope_only_prior) })
  slope_only_scaled <- scenario_fit("slope_only_scaled", { fit_bayestools(slope_only, "Days", slope_only_prior) })
  slopes <- compare(list(slope_only_raw, slope_only_scaled), slope_only_lme4, days_scales, "slope_only")
  scenario_comparison("slope-only", slopes$parameters, slopes$references, slopes$posteriors,
                      main = "Random slope only (original units)", paired = TRUE)

  ### 2. Correlated random intercept and slope ----
  intercept_slope <- ~ Days + (1 + Days | Subject)
  intercept_slope_prior <- function(sd, width) prior_random(Subject = random_block(
    terms = list(intercept = sd(2), Days = sd(width("Days"))), cor = prior_lkj(eta = 1)
  ))
  intercept_slope_lme4 <- fit_lme4(intercept_slope, days_scales)
  intercept_slope_raw <- scenario_fit("intercept_slope_raw", { fit_bayestools(intercept_slope, character(), intercept_slope_prior) })
  intercept_slope_scaled <- scenario_fit("intercept_slope_scaled", { fit_bayestools(intercept_slope, "Days", intercept_slope_prior) })
  intercepts <- compare(list(intercept_slope_raw, intercept_slope_scaled), intercept_slope_lme4, days_scales,
                        "intercept_slope", correlated = TRUE)
  scenario_comparison("intercept-slope", intercepts$parameters, intercepts$references, intercepts$posteriors,
                      main = "Correlated intercept and slope (original units)", paired = TRUE)

  ### 3. Independent intercept and slope on fitted units ----
  diagonal <- ~ Days + diag(1 + Days | Subject)
  diagonal_prior <- function(sd, width) prior_random(Subject = random_block(
    terms = list(intercept = sd(2), Days = sd(width("Days")))
  ))
  diagonal_lme4 <- fit_lme4(diagonal, days_scales)
  diagonal_raw <- scenario_fit("diagonal_raw", { fit_bayestools(diagonal, character(), diagonal_prior) })
  diagonal_scaled <- scenario_fit("diagonal_scaled", { fit_bayestools(diagonal, "Days", diagonal_prior) })
  independent <- compare(list(diagonal_raw, diagonal_scaled), diagonal_lme4, days_scales, "diagonal")
  scenario_comparison("diagonal", independent$parameters, independent$references, independent$posteriors,
                      main = "Diagonal fitted covariance (original units)", paired = TRUE)

  ### 4. Two numeric random slopes and an unstructured covariance ----
  two_slopes <- ~ Days + Late + (1 + Days + Late | Subject)
  two_slopes_prior <- function(sd, width) prior_random(Subject = random_block(
    terms = list(intercept = sd(2), Days = sd(width("Days")), Late = sd(width("Late"))), cor = prior_lkj(eta = 1)
  ))
  two_slopes_lme4 <- fit_lme4(two_slopes, two_scales)
  two_slopes_raw <- scenario_fit("two_slopes_raw", { fit_bayestools(two_slopes, character(), two_slopes_prior) })
  two_slopes_partial <- scenario_fit("two_slopes_partial", { fit_bayestools(two_slopes, "Days", two_slopes_prior) })
  two_slopes_scaled <- scenario_fit("two_slopes_scaled", { fit_bayestools(two_slopes, c("Days", "Late"), two_slopes_prior) })
  two_slopes_fits <- list(raw = two_slopes_raw, partial = two_slopes_partial, scaled = two_slopes_scaled)
  two <- compare(two_slopes_fits, two_slopes_lme4, two_scales, "two_slopes", correlated = TRUE)
  scenario_comparison("two-slopes", two$parameters, two$references, two$posteriors,
                      main = "Two numeric random slopes (original units)", paired = TRUE)
  scenario_text("two-slopes-fitted", {
    # These quantities are on each model's fitted units. For example, scaling
    # Days multiplies its coefficient by sd(Days) and shifts the intercept.
    columns <- c(Days = "(mu) Days", Late = "(mu) Late", "sd(intercept)" = "(mu) sd(intercept)",
                 "cor(intercept,Days)" = "(mu) cor(intercept,Days)", "cor(Days,Late)" = "(mu) cor(Days,Late)")
    references <- lapply(two_slopes_lme4, function(fit) {
      V <- lme4::VarCorr(fit)$Subject
      rho <- attr(V, "correlation")
      c(lme4::fixef(fit)[c("Days", "Late")], "sd(intercept)" = sqrt(V[1L, 1L]),
        "cor(intercept,Days)" = rho["(Intercept)", "Days"], "cor(Days,Late)" = rho["Days", "Late"])
    })
    posteriors <- lapply(two_slopes_fits, function(fit) {
      scenario_draws(JAGS_estimates_table(fit, return_samples = TRUE, transform_scaled = FALSE), columns)
    })
    names(references) <- paste("lme4", names(two_scales))
    names(posteriors) <- paste("BayesTools", names(two_scales))
    scenario_comparison_table(names(columns), references, posteriors, paired = TRUE)
  })
  scenario_text("partial-scale-lkj-prior", {
    # LKJ(1) in dimension three gives (rho + 1) / 2 a Beta(3/2, 3/2) law.
    catalog <- parameter_catalog(two_slopes_partial, transform_scaled = FALSE)
    selection <- parameter_catalog_resolve(catalog, "(mu) cor(intercept,Days)")
    density <- parameter_prior_density(two_slopes_partial, selection)
    ordinate <- if (is.null(density)) NA_real_ else exp(prior_density_ordinate(density, 0)$log_density)
    round(c(BayesTools = ordinate, LKJ = 2 / pi), 6)
  })

  ### 5. A numeric slope and a factor effect ----
  factor_slope <- ~ Days + Phase + diag(1 + Days + Phase | Subject)
  factor_slope_prior <- function(sd, width) prior_random(Subject = random_block(
    terms = list(intercept = sd(2), Days = sd(width("Days")), Phase = sd(2))
  ))
  factor_slope_lme4 <- fit_lme4(factor_slope, days_scales)
  factor_slope_raw <- scenario_fit("factor_slope_raw", { fit_bayestools(factor_slope, character(), factor_slope_prior) })
  factor_slope_scaled <- scenario_fit("factor_slope_scaled", { fit_bayestools(factor_slope, "Days", factor_slope_prior) })
  factor <- compare(list(factor_slope_raw, factor_slope_scaled), factor_slope_lme4, days_scales, "factor_slope")
  scenario_comparison("factor-slope", factor$parameters, factor$references, factor$posteriors,
                      main = "Numeric and factor random slopes (original units)", paired = TRUE)

  ### 6. A common prior SD allocated over the diagonal block ----
  # Same ML references as step 3. The allocation couples the prior SDs.
  allocation_centered_prior <- function(sd, width) prior_random(
    Subject = random_block(parameterization = "mean_centered"),
    components = random_variance_allocation(
      name = "components", terms = "Subject", target = "sd_component", sd = sd(1),
      weights = prior("dirichlet", list(alpha = c(1, 1)))
    )
  )
  allocation_raw <- scenario_fit("allocation_raw", { fit_bayestools(diagonal, character(), allocation_centered_prior, samples = 8000) })
  allocation_scaled <- scenario_fit("allocation_scaled", { fit_bayestools(diagonal, "Days", allocation_centered_prior, samples = 8000) })
  allocated <- compare(list(allocation_raw, allocation_scaled), diagonal_lme4, days_scales, "diagonal")
  scenario_comparison("allocation", allocated$parameters, allocated$references, allocated$posteriors,
                      main = "Allocated SDs (original units)", paired = TRUE)

  ### Compare the same posterior draws in both views ----
  scenario_text("scale-replay", {
    check <- function(fit, label, divisor) {
      read <- function(original) {
        catalog <- parameter_catalog(fit, transform_scaled = original)
        selection <- parameter_catalog_resolve(catalog, paste0("(mu) ", label))
        parameter_mixed_posterior(fit, selection, transform_scaled = original)
      }
      fitted <- read(FALSE)
      original <- read(TRUE)
      log_density <- function(draws, x) prior_density_ordinate(posterior_metadata(draws, "prior_density"), x)$log_density
      c(draw_error = max(abs(as.numeric(original) - as.numeric(fitted) / divisor)),
        log_prior_error = log_density(original, 1 / divisor) - log_density(fitted, 1) - log(divisor))
    }
    s <- stats::sd(data$Days)
    round(rbind(
      "scaled Days SD" = check(slope_only_scaled, "sd(Days)", s),
      "scaled Days variance" = check(slope_only_scaled, "var(Days)", s^2),
      "unscaled Late SD" = check(two_slopes_partial, "sd(Late)", 1),
      "factor SD" = check(factor_slope_scaled, "sd(Phase[late])", 1)
    ), 12)
  })
})
