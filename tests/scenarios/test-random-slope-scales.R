if (file.exists("helper-scenarios.R")) source("helper-scenarios.R") else source("tests/scenarios/helper-scenarios.R")
scenario_start("random-slope-scales")
# testthat::test_file("tests/scenarios/test-random-slope-scales.R")

### Description
# How do random slopes for the lme4 sleepstudy data change across predictor
# scales? Each BayesTools fit has an ML lme4 fit on the same design. Tables
# compare fixed coefficients, residual and random-effect SDs, variances,
# correlations, and individual subjects' contributions. The figures compare
# fits on the original predictor units.

testthat::test_that("sleepstudy random slopes on fitted and original scales", {

  data <- lme4::sleepstudy
  data$Reaction_z <- as.numeric(scale(data$Reaction))
  data$Late <- pmax(data$Days - 4.5, 0)  # change in slope after the midpoint
  data$Phase <- factor(ifelse(data$Days < 5, "early", "late"))
  contrasts(data$Phase) <- stats::contr.treatment(levels(data$Phase))
  observed_rows <- which((data$Subject == "308" & data$Days %in% c(0, 9)) |
                           (data$Subject == "335" & data$Days == 7))
  likelihood <- "model{
    for(i in 1:N){
      Reaction_z[i] ~ dnorm(mu[i], pow(sigma, -2))
    }
  }
  "

  fit_bayestools <- function(formula, scaled, random_prior, samples = 4000) {

    coefficient_prior <- function(sd) prior("normal", list(mean = 0, sd = sd))
    random_sd_prior <- function(sd) prior("normal", list(mean = 0, sd = sd), truncation = list(0, Inf))
    # Use weak priors and adjust the width of a continuous slope prior for
    # its units. Centering still changes the joint prior on the coefficients.
    width <- function(predictor) if (predictor %in% scaled) 2 else 2 / stats::sd(data[[predictor]])
    fixed <- intersect(c("Days", "Late", "Phase"), all.vars(reformulas::nobars(formula)))
    fixed_priors <- list(
      Days = coefficient_prior(width("Days")), Late = coefficient_prior(width("Late")),
      Phase = prior_factor("normal", list(mean = 0, sd = 2), contrast = "treatment")
    )
    JAGS_fit(
      model_syntax = likelihood, data = list(Reaction_z = data$Reaction_z, N = nrow(data)),
      prior_list = list(sigma = random_sd_prior(1)),
      formula_list = list(mu = formula), formula_data_list = list(mu = data),
      formula_prior_list = list(mu = c(list(intercept = coefficient_prior(2)), fixed_priors[fixed])),
      formula_random_prior_list = list(mu = random_prior(random_sd_prior, width)),
      formula_scale_list = list(mu = stats::setNames(as.list(rep(TRUE, length(scaled))), scaled)),
      chains = 4, adapt = 1000, burnin = 2000, sample = samples, seed = 219
    )
  }

  # The same predictor columns go to lme4. The matrix A maps fitted-scale
  # coefficients to original units, including the centering shift. Thus the
  # covariance of either the fixed or random coefficients becomes A V A'.
  lme4_reference <- function(formula, scaled, random_design) {

    fitted_data <- data
    fitted_data[scaled] <- lapply(fitted_data[scaled], function(x) as.numeric(scale(x)))
    fit <- lme4::lmer(formula, data = fitted_data, REML = FALSE)
    fixed <- lme4::fixef(fit)
    covariance <- as.matrix(lme4::VarCorr(fit)$Subject)
    random <- colnames(covariance)
    A <- diag(length(fixed))
    dimnames(A) <- list(names(fixed), names(fixed))
    for (predictor in scaled) {
      A[predictor, predictor] <- 1 / stats::sd(data[[predictor]])
      A["(Intercept)", predictor] <- -mean(data[[predictor]]) * A[predictor, predictor]
    }
    # In a slope-only block, the slope converts to original units even
    # though the centering-induced subject intercept is outside that block.
    B <- A[random, random, drop = FALSE]
    fit_random <- lme4::ranef(fit, condVar = TRUE)$Subject
    Z <- stats::model.matrix(random_design, fitted_data)[observed_rows, random, drop = FALSE]
    subjects <- match(as.character(data$Subject[observed_rows]), rownames(fit_random))
    conditional_var <- attr(fit_random, "postVar")
    re <- rowSums(Z * as.matrix(fit_random)[subjects, random, drop = FALSE])
    re_sd <- vapply(seq_along(subjects), function(i) {
      sqrt(drop(Z[i, , drop = FALSE] %*% conditional_var[, , subjects[i]] %*% Z[i, ]))
    }, numeric(1))
    names(re) <- names(re_sd) <- paste0("Subject ", data$Subject[observed_rows], " day ", data$Days[observed_rows])
    list(
      A = A, B = B, fixed = fixed, vcov = as.matrix(stats::vcov(fit)),
      covariance = covariance, sigma = stats::sigma(fit), re = re, re_sd = re_sd
    )
  }

  coefficient_label <- function(x) {
    x[x == "(Intercept)"] <- "intercept"
    x[x == "Phaselate"] <- "Phase[late]"
    x
  }

  scale_comparison <- function(fit, reference, original, correlated, re_draws, fitted_draws = NULL) {

    A <- reference$A
    B <- reference$B
    if (!original) {
      A[] <- diag(nrow(A))
      B[] <- diag(nrow(B))
    }
    fixed_labels <- coefficient_label(rownames(A))
    random_labels <- coefficient_label(rownames(B))
    fixed <- stats::setNames(drop(A %*% reference$fixed), fixed_labels)
    fixed_se <- stats::setNames(sqrt(diag(A %*% reference$vcov %*% t(A))), fixed_labels)
    covariance <- B %*% reference$covariance %*% t(B)
    names_sd <- paste0("sd(", random_labels, ")")
    names_var <- paste0("var(", random_labels, ")")
    pairs <- which(lower.tri(covariance) & (correlated | tcrossprod(B) != 0), arr.ind = TRUE)
    names_cor <- if (nrow(pairs)) paste0("cor(", random_labels[pairs[, 2L]], ",", random_labels[pairs[, 1L]], ")")
    lme4_values <- c(fixed, sigma = reference$sigma, stats::setNames(
      c(sqrt(diag(covariance)), diag(covariance), stats::cov2cor(covariance)[pairs]),
      c(names_sd, names_var, names_cor)
    ), reference$re)

    # Fixed coefficients come from the estimates table. The random quantities
    # use the public catalog for the requested scale, as in downstream callers.
    fixed_draws <- scenario_draws(
      JAGS_estimates_table(fit, transform_scaled = original, return_samples = TRUE),
      c(stats::setNames(paste0("(mu) ", fixed_labels), fixed_labels), sigma = "sigma")
    )
    catalog <- parameter_catalog(fit, transform_scaled = original)
    random_names <- c(names_sd, names_var, if (correlated) names_cor)
    random_draws <- vapply(random_names, function(label) {
      selection <- parameter_catalog_resolve(catalog, paste0("(mu) ", label))
      as.numeric(as.matrix(parameter_draws(fit, selection)))
    }, numeric(nrow(fixed_draws)))
    # Diagonal blocks do not expose correlations in the catalog. Compute the
    # induced covariance from the fitted variances and divide by the SDs in
    # original units. The lme4 reference uses its own estimated covariance.
    if (!correlated && nrow(pairs)) {
      covariance_weights <- B[pairs[, 1L], , drop = FALSE] * B[pairs[, 2L], , drop = FALSE]
      covariance_draws <- fitted_draws[, names_var, drop = FALSE] %*% t(covariance_weights)
      correlation_draws <- covariance_draws /
        (random_draws[, names_sd[pairs[, 1L]], drop = FALSE] * random_draws[, names_sd[pairs[, 2L]], drop = FALSE])
      colnames(correlation_draws) <- names_cor
      random_draws <- cbind(random_draws, correlation_draws)
    }
    draws <- cbind(fixed_draws, random_draws, re_draws)
    posterior <- t(apply(draws, 2L, scenario_posterior_summary))
    lme4_se <- c(fixed_se, reference$re_sd)
    detail <- data.frame(
      parameter = names(lme4_values), lme4 = unname(lme4_values),
      lme4_se = unname(lme4_se[names(lme4_values)]),
      mean = posterior[, "estimate"], posterior_sd = apply(draws, 2L, stats::sd),
      lower_95 = posterior[, "lCI"], upper_95 = posterior[, "uCI"], row.names = NULL
    )
    detail[-1L] <- lapply(detail[-1L], round, digits = 4)
    list(values = lme4_values, draws = draws, detail = detail)
  }

  compare_fit <- function(fit, formula, scaled, random_design, correlated = FALSE) {

    reference <- lme4_reference(formula, scaled, random_design)
    prediction <- JAGS_predict_formula(fit, "mu", data = data[observed_rows, ],
                                       formula_target = "conditional", components = TRUE)
    re_draws <- t(prediction$value - prediction$components$fixed)
    colnames(re_draws) <- names(reference$re)
    if (!length(scaled)) {
      original <- scale_comparison(fit, reference, original = TRUE, correlated, re_draws)
      return(list(original = original, detail = data.frame(view = "both", original$detail)))
    }
    fitted <- scale_comparison(fit, reference, original = FALSE, correlated, re_draws)
    original <- scale_comparison(fit, reference, original = TRUE, correlated, re_draws, fitted$draws)
    list(original = original, detail = rbind(data.frame(view = "fitted", fitted$detail),
                                             data.frame(view = "original", original$detail)))
  }

  # Figures show population quantities on common units. The companion table
  # includes both views and three per-observation random contributions.
  comparison_inputs <- function(fits) {

    original <- lapply(fits, `[[`, "original")
    references <- lapply(original, `[[`, "values")
    posteriors <- lapply(original, `[[`, "draws")
    parameters <- unique(unlist(lapply(references, names), use.names = FALSE))
    parameters <- parameters[!grepl("^(var\\(|Subject )", parameters)]
    names(references) <- paste("lme4", names(fits))
    names(posteriors) <- names(fits)
    detail <- do.call(rbind, Map(function(fit, name) data.frame(scaling = name, fit$detail), fits, names(fits)))
    rownames(detail) <- NULL
    list(parameters = parameters, references = references, posteriors = posteriors, detail = detail)
  }

  # Compare the very same posterior draws without ML or Monte Carlo variation.
  # A slope SD divides by s and its variance by s^2. At the corresponding
  # point, the original prior density is the fitted density times the divisor.
  slope_scale_replay <- function(fit, term, s) {

    fitted <- parameter_catalog(fit, transform_scaled = FALSE)
    original <- parameter_catalog(fit, transform_scaled = TRUE)
    labels <- paste0("(mu) ", c("sd", "var"), "(", term, ")")
    rows <- Map(function(label, divisor) {
      fit_selection <- parameter_catalog_resolve(fitted, label)
      original_selection <- parameter_catalog_resolve(original, label)
      fitted_draws <- parameter_mixed_posterior(fit, fit_selection, transform_scaled = FALSE)
      original_draws <- parameter_mixed_posterior(fit, original_selection)
      fitted_prior <- posterior_metadata(fitted_draws, "prior_density")
      original_prior <- posterior_metadata(original_draws, "prior_density")
      prior_error <- NA_real_
      if (!is.null(fitted_prior) && !is.null(original_prior)) {
        fitted_log_density <- prior_density_ordinate(fitted_prior, 1)$log_density
        original_log_density <- prior_density_ordinate(original_prior, 1 / divisor)$log_density
        prior_error <- abs(original_log_density - fitted_log_density - log(divisor))
      }
      data.frame(
        parameter = label, divisor = round(divisor, 4),
        max_draw_error = round(max(abs(as.numeric(original_draws) - as.numeric(fitted_draws) / divisor)), 12),
        log_prior_error = round(prior_error, 12)
      )
    }, labels, c(s, s^2))
    do.call(rbind, unname(rows))
  }

  ### 1. Random slope without a random intercept ----
  slope_only <- ~ Days + diag(0 + Days | Subject)
  slope_only_lme4 <- stats::update(slope_only, Reaction_z ~ .)
  slope_only_prior <- function(sd_prior, width) prior_random(Subject = random_block(sd = sd_prior(width("Days"))))
  slope_only_raw <- scenario_fit("slope_only_raw", {
    fit_bayestools(slope_only, character(), slope_only_prior)
  })
  slope_only_scaled <- scenario_fit("slope_only_scaled", {
    fit_bayestools(slope_only, "Days", slope_only_prior)
  })
  slope_only_comparison <- comparison_inputs(list(
    raw = compare_fit(slope_only_raw, slope_only_lme4, character(), ~ 0 + Days),
    scaled = compare_fit(slope_only_scaled, slope_only_lme4, "Days", ~ 0 + Days)
  ))
  scenario_comparison(
    "slope-only", slope_only_comparison$parameters, references = slope_only_comparison$references,
    posteriors = slope_only_comparison$posteriors, main = "Random slope only (original predictor units)"
  )
  scenario_text("slope-only-details", slope_only_comparison$detail)
  scenario_text("slope-only-scale-replay", slope_scale_replay(slope_only_scaled, "Days", stats::sd(data$Days)))

  ### 2. Correlated random intercept and slope ----
  intercept_slope <- ~ Days + (1 + Days | Subject)
  intercept_slope_lme4 <- stats::update(intercept_slope, Reaction_z ~ .)
  intercept_slope_prior <- function(sd_prior, width) prior_random(Subject = random_block(
    terms = list(intercept = sd_prior(2), Days = sd_prior(width("Days"))),
    cor = prior_lkj(eta = 1)
  ))
  intercept_slope_raw <- scenario_fit("intercept_slope_raw", {
    fit_bayestools(intercept_slope, character(), intercept_slope_prior)
  })
  intercept_slope_scaled <- scenario_fit("intercept_slope_scaled", {
    fit_bayestools(intercept_slope, "Days", intercept_slope_prior)
  })
  intercept_slope_comparison <- comparison_inputs(list(
    raw = compare_fit(intercept_slope_raw, intercept_slope_lme4, character(), ~ 1 + Days, correlated = TRUE),
    scaled = compare_fit(intercept_slope_scaled, intercept_slope_lme4, "Days", ~ 1 + Days, correlated = TRUE)
  ))
  scenario_comparison(
    "intercept-slope", intercept_slope_comparison$parameters, references = intercept_slope_comparison$references,
    posteriors = intercept_slope_comparison$posteriors, main = "Correlated intercept and slope (original units)"
  )
  scenario_text("intercept-slope-details", intercept_slope_comparison$detail)

  ### 3. Independent random intercept and slope on fitted units ----
  # Centering induces a correlation on the original units. Transform the
  # fitted diagonal covariance; a diagonal ML refit on raw Days is a different model.
  diagonal <- ~ Days + diag(1 + Days | Subject)
  diagonal_lme4 <- stats::update(diagonal, Reaction_z ~ .)
  diagonal_prior <- function(sd_prior, width) prior_random(Subject = random_block(
    terms = list(intercept = sd_prior(2), Days = sd_prior(width("Days")))
  ))
  diagonal_raw <- scenario_fit("diagonal_raw", {
    fit_bayestools(diagonal, character(), diagonal_prior)
  })
  diagonal_scaled <- scenario_fit("diagonal_scaled", {
    fit_bayestools(diagonal, "Days", diagonal_prior)
  })
  diagonal_comparison <- comparison_inputs(list(
    raw = compare_fit(diagonal_raw, diagonal_lme4, character(), ~ 1 + Days),
    scaled = compare_fit(diagonal_scaled, diagonal_lme4, "Days", ~ 1 + Days)
  ))
  scenario_comparison(
    "diagonal", diagonal_comparison$parameters, references = diagonal_comparison$references,
    posteriors = diagonal_comparison$posteriors, main = "Diagonal fitted covariance (original units)"
  )
  scenario_text("diagonal-details", diagonal_comparison$detail)

  ### 4. Add a numeric random slope and an unstructured covariance ----
  # The partially scaled fit centers and divides Days by its sample SD;
  # Late stays in its original units. Both are standardized in the last fit.
  two_slopes <- ~ Days + Late + (1 + Days + Late | Subject)
  two_slopes_lme4 <- stats::update(two_slopes, Reaction_z ~ .)
  two_slopes_prior <- function(sd_prior, width) prior_random(Subject = random_block(
    terms = list(intercept = sd_prior(2), Days = sd_prior(width("Days")), Late = sd_prior(width("Late"))),
    cor = prior_lkj(eta = 1)
  ))
  two_slopes_raw <- scenario_fit("two_slopes_raw", {
    fit_bayestools(two_slopes, character(), two_slopes_prior)
  })
  two_slopes_partial <- scenario_fit("two_slopes_partial", {
    fit_bayestools(two_slopes, "Days", two_slopes_prior)
  })
  two_slopes_scaled <- scenario_fit("two_slopes_scaled", {
    fit_bayestools(two_slopes, c("Days", "Late"), two_slopes_prior)
  })
  two_slopes_comparison <- comparison_inputs(list(
    raw = compare_fit(two_slopes_raw, two_slopes_lme4, character(), ~ 1 + Days + Late, correlated = TRUE),
    partial = compare_fit(two_slopes_partial, two_slopes_lme4, "Days", ~ 1 + Days + Late, correlated = TRUE),
    scaled = compare_fit(two_slopes_scaled, two_slopes_lme4, c("Days", "Late"), ~ 1 + Days + Late, correlated = TRUE)
  ))
  scenario_comparison(
    "two-slopes", two_slopes_comparison$parameters, references = two_slopes_comparison$references,
    posteriors = two_slopes_comparison$posteriors, main = "Two numeric random slopes (original units)"
  )
  scenario_text("two-slopes-details", two_slopes_comparison$detail)
  scenario_text("partial-scale-replay", slope_scale_replay(two_slopes_partial, "Late", 1))
  scenario_text("partial-scale-lkj-prior", {
    # LKJ(1) in dimension three gives (rho + 1) / 2 a Beta(3/2, 3/2) law.
    # Read the fitted-coordinate prior through the catalog selection itself.
    label <- "(mu) cor(intercept,Days)"
    fitted_catalog <- parameter_catalog(two_slopes_partial, transform_scaled = FALSE)
    selection <- parameter_catalog_resolve(fitted_catalog, label)
    density <- parameter_prior_density(two_slopes_partial, selection)
    ordinate <- if (is.null(density)) NA_real_ else exp(prior_density_ordinate(density, 0)$log_density)
    data.frame(parameter = label, rho = 0, bayestools_density = round(ordinate, 6), lkj_density = round(2 / pi, 6))
  })

  ### 5. Replace the second numeric slope with a factor slope ----
  # The late-phase coefficient has its own SD and keeps its units when Days is scaled.
  factor_slope <- ~ Days + Phase + diag(1 + Days + Phase | Subject)
  factor_slope_lme4 <- stats::update(factor_slope, Reaction_z ~ .)
  factor_slope_prior <- function(sd_prior, width) prior_random(Subject = random_block(
    terms = list(intercept = sd_prior(2), Days = sd_prior(width("Days")), Phase = sd_prior(2))
  ))
  factor_slope_raw <- scenario_fit("factor_slope_raw", {
    fit_bayestools(factor_slope, character(), factor_slope_prior)
  })
  factor_slope_scaled <- scenario_fit("factor_slope_scaled", {
    fit_bayestools(factor_slope, "Days", factor_slope_prior)
  })
  factor_slope_comparison <- comparison_inputs(list(
    raw = compare_fit(factor_slope_raw, factor_slope_lme4, character(), ~ 1 + Days + Phase),
    scaled = compare_fit(factor_slope_scaled, factor_slope_lme4, "Days", ~ 1 + Days + Phase)
  ))
  scenario_comparison(
    "factor-slope", factor_slope_comparison$parameters, references = factor_slope_comparison$references,
    posteriors = factor_slope_comparison$posteriors, main = "Numeric and factor random slopes (original units)"
  )
  scenario_text("factor-slope-details", factor_slope_comparison$detail)
  scenario_text("factor-slope-scale-replay", slope_scale_replay(factor_slope_scaled, "Phase[late]", 1))

  ### 6. Allocate a common prior SD over the diagonal covariance ----
  # lme4's reference likelihood is the same as in step 3. The allocation
  # couples the Bayesian SD priors on the fitted coefficient units.
  allocation_centered_prior <- function(sd_prior, width) prior_random(
    Subject = random_block(parameterization = "mean_centered"),
    components = random_variance_allocation(
      name = "components", terms = "Subject", target = "sd_component", sd = sd_prior(1),
      weights = prior("dirichlet", list(alpha = c(1, 1)))
    )
  )
  allocation_raw <- scenario_fit("allocation_raw", {
    fit_bayestools(diagonal, character(), allocation_centered_prior, samples = 8000)
  })
  allocation_scaled <- scenario_fit("allocation_scaled", {
    fit_bayestools(diagonal, "Days", allocation_centered_prior, samples = 8000)
  })
  allocation_comparison <- comparison_inputs(list(
    raw = compare_fit(allocation_raw, diagonal_lme4, character(), ~ 1 + Days),
    scaled = compare_fit(allocation_scaled, diagonal_lme4, "Days", ~ 1 + Days)
  ))
  scenario_comparison(
    "allocation", allocation_comparison$parameters, references = allocation_comparison$references,
    posteriors = allocation_comparison$posteriors, main = "Allocated diagonal covariance (original units)"
  )
  scenario_text("allocation-details", allocation_comparison$detail)
  scenario_text("allocation-scale-replay", slope_scale_replay(allocation_scaled, "Days", stats::sd(data$Days)))
})
