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
      fit = fit, A = A, B = B, fixed = fixed, vcov = as.matrix(stats::vcov(fit)),
      covariance = covariance, sigma = stats::sigma(fit), re = re, re_sd = re_sd
    )
  }

  coefficient_label <- function(x) {
    x[x == "(Intercept)"] <- "intercept"
    x[x == "Phaselate"] <- "Phase[late]"
    x
  }

  # Columns for both the observed ML fit and each parametric bootstrap refit.
  # A zero SD makes the corresponding bootstrap correlation undefined.
  population_values <- function(fixed, covariance, sigma, A, B, pairs) {

    labels <- coefficient_label(rownames(B))
    covariance <- B %*% covariance %*% t(B)
    sds <- sqrt(diag(covariance))
    names_sd <- paste0("sd(", labels, ")")
    names_var <- paste0("var(", labels, ")")
    names_cor <- if (nrow(pairs)) paste0("cor(", labels[pairs[, 2L]], ",", labels[pairs[, 1L]], ")")
    cors <- covariance[pairs] / (sds[pairs[, 1L]] * sds[pairs[, 2L]])
    cors[!is.finite(cors)] <- NA_real_
    c(
      stats::setNames(drop(A %*% fixed), coefficient_label(rownames(A))), sigma = sigma,
      stats::setNames(c(sds, diag(covariance), cors), c(names_sd, names_var, names_cor))
    )
  }

  lme4_intervals <- function(name, reference, correlated) {

    A <- reference$A
    B <- reference$B
    pairs <- which(lower.tri(B) & (correlated | tcrossprod(B) != 0), arr.ind = TRUE)
    scenario_fit(paste0("lme4_ci_", name), {
      boot <- lme4::bootMer(reference$fit, nsim = 499, seed = 319, type = "parametric", FUN = function(model) {
        population_values(lme4::fixef(model), as.matrix(lme4::VarCorr(model)$Subject), stats::sigma(model), A, B, pairs)
      })
      intervals <- t(apply(boot$t, 2L, stats::quantile, probs = c(.025, .975), na.rm = TRUE))
      rownames(intervals) <- names(boot$t0)
      colnames(intervals) <- c("lower", "upper")
      # Report how many refits estimated each correlation, including when a
      # zero SD leaves its correlation undefined.
      cbind(intervals, refits = colSums(is.finite(boot$t)))
    })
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
    fixed_se <- stats::setNames(sqrt(diag(A %*% reference$vcov %*% t(A))), fixed_labels)
    names_sd <- paste0("sd(", random_labels, ")")
    names_var <- paste0("var(", random_labels, ")")
    pairs <- which(lower.tri(B) & (correlated | tcrossprod(B) != 0), arr.ind = TRUE)
    names_cor <- if (nrow(pairs)) paste0("cor(", random_labels[pairs[, 2L]], ",", random_labels[pairs[, 1L]], ")")
    lme4_values <- c(population_values(reference$fixed, reference$covariance, reference$sigma, A, B, pairs), reference$re)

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
      bayes_mean = posterior[, "estimate"], bayes_sd = apply(draws, 2L, stats::sd),
      bayes_lower = posterior[, "lCI"], bayes_upper = posterior[, "uCI"], row.names = NULL
    )
    detail[-1L] <- lapply(detail[-1L], round, digits = 4)
    list(draws = draws, detail = detail)
  }

  compare_fit <- function(name, fit, formula, scaled, random_design, correlated = FALSE) {

    reference <- lme4_reference(formula, scaled, random_design)
    prediction <- JAGS_predict_formula(fit, "mu", data = data[observed_rows, ],
                                       formula_target = "conditional", components = TRUE)
    re_draws <- t(prediction$value - prediction$components$fixed)
    colnames(re_draws) <- names(reference$re)
    intervals <- lme4_intervals(name, reference, correlated)
    # The conditional-mode intervals are normal intervals at the fitted ML
    # parameters. They are distinct from the population bootstrap intervals.
    z <- stats::qnorm(.975)
    intervals <- rbind(intervals, cbind(lower = reference$re - z * reference$re_sd,
                                      upper = reference$re + z * reference$re_sd, refits = NA_real_))
    if (!length(scaled)) {
      original <- scale_comparison(fit, reference, original = TRUE, correlated, re_draws)
      return(list(intervals = intervals, detail = data.frame(view = "both", original$detail)))
    }
    fitted <- scale_comparison(fit, reference, original = FALSE, correlated, re_draws)
    original <- scale_comparison(fit, reference, original = TRUE, correlated, re_draws, fitted$draws)
    list(intervals = intervals, detail = rbind(data.frame(view = "fitted", fitted$detail),
                                             data.frame(view = "original", original$detail)))
  }

  # Figures show population quantities on common units. The companion table
  # includes both views and three per-observation random contributions.
  comparison_inputs <- function(fits) {

    detail <- do.call(rbind, Map(function(fit, name) data.frame(scaling = name, fit$detail), fits, names(fits)))
    rownames(detail) <- NULL
    # The original-scale rows carry the matching lme4 confidence intervals.
    intervals <- do.call(rbind, lapply(fits, function(fit) fit$intervals))
    original_rows <- detail$view != "fitted"
    detail[original_rows, c("lme4_lower", "lme4_upper", "lme4_boot_refits")] <- round(intervals, 4)
    detail <- detail[, c("scaling", "view", "parameter", "lme4", "lme4_se", "lme4_lower", "lme4_upper",
                         "bayes_mean", "bayes_sd", "bayes_lower", "bayes_upper", "lme4_boot_refits")]
    list(original = detail[original_rows, ], detail = detail)
  }

  # Each row of a panel pairs lme4 with BayesTools from the same fit design.
  plot_comparison <- function(comparison, main, subjects = FALSE) {

    data <- comparison$original
    is_subject <- startsWith(data$parameter, "Subject ")
    data <- data[if (subjects) is_subject else !is_subject & !startsWith(data$parameter, "var("), ]
    data$parameter <- factor(data$parameter, levels = unique(data$parameter))
    scalings <- rev(unique(data$scaling))
    row <- match(data$scaling, scalings)
    intervals <- rbind(
      data.frame(parameter = data$parameter, row = row + .10, engine = "lme4",
                 estimate = data$lme4, lower = data$lme4_lower, upper = data$lme4_upper),
      data.frame(parameter = data$parameter, row = row - .10, engine = "BayesTools",
                 estimate = data$bayes_mean, lower = data$bayes_lower, upper = data$bayes_upper)
    )
    columns <- if (nlevels(data$parameter) == 4L) 2L else 3L
    lme4_interval <- if (subjects) "conditional interval" else "bootstrap confidence interval"
    ggplot2::ggplot(intervals, ggplot2::aes(x = estimate, y = row, colour = engine, shape = engine)) +
      ggplot2::geom_segment(ggplot2::aes(x = lower, xend = upper, yend = row), linewidth = .5, na.rm = TRUE) +
      ggplot2::geom_point(size = 1.7) +
      ggplot2::facet_wrap(~ parameter, scales = "free_x", ncol = columns) +
      ggplot2::scale_y_continuous(breaks = seq_along(scalings), labels = scalings, limits = c(.6, length(scalings) + .4)) +
      ggplot2::scale_colour_manual(values = c(lme4 = "#242424", BayesTools = "#0072B2"), breaks = c("lme4", "BayesTools")) +
      ggplot2::scale_shape_manual(values = c(lme4 = 5, BayesTools = 19), breaks = c("lme4", "BayesTools")) +
      ggplot2::labs(title = main, x = NULL, y = NULL, colour = NULL, shape = NULL,
                    caption = paste0("95% intervals: lme4 ", lme4_interval, " and BayesTools credible interval")) +
      ggplot2::theme_bw(base_size = 9) +
      ggplot2::theme(legend.position = "top", panel.grid.minor = ggplot2::element_blank(),
                     aspect.ratio = if (subjects) .55 else NULL,
                     plot.caption = ggplot2::element_text(hjust = 0))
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
    raw = compare_fit("slope_only_raw", slope_only_raw, slope_only_lme4, character(), ~ 0 + Days),
    scaled = compare_fit("slope_only_scaled", slope_only_scaled, slope_only_lme4, "Days", ~ 0 + Days)
  ))
  scenario_plot("slope-only", plot_comparison(slope_only_comparison, "Random slope only (original units)"))
  scenario_plot("slope-only-subjects", plot_comparison(slope_only_comparison, "Random contributions with a slope only", subjects = TRUE))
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
    raw = compare_fit("intercept_slope_raw", intercept_slope_raw, intercept_slope_lme4, character(), ~ 1 + Days, correlated = TRUE),
    scaled = compare_fit("intercept_slope_scaled", intercept_slope_scaled, intercept_slope_lme4, "Days", ~ 1 + Days, correlated = TRUE)
  ))
  scenario_plot("intercept-slope", plot_comparison(intercept_slope_comparison, "Correlated intercept and slope (original units)"))
  scenario_plot("intercept-slope-subjects", plot_comparison(intercept_slope_comparison, "Random contributions with a correlated slope", subjects = TRUE))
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
    raw = compare_fit("diagonal_raw", diagonal_raw, diagonal_lme4, character(), ~ 1 + Days),
    scaled = compare_fit("diagonal_scaled", diagonal_scaled, diagonal_lme4, "Days", ~ 1 + Days)
  ))
  scenario_plot("diagonal", plot_comparison(diagonal_comparison, "Diagonal fitted covariance (original units)"))
  scenario_plot("diagonal-subjects", plot_comparison(diagonal_comparison, "Random contributions with a diagonal covariance", subjects = TRUE))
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
    raw = compare_fit("two_slopes_raw", two_slopes_raw, two_slopes_lme4, character(), ~ 1 + Days + Late, correlated = TRUE),
    partial = compare_fit("two_slopes_partial", two_slopes_partial, two_slopes_lme4, "Days", ~ 1 + Days + Late, correlated = TRUE),
    scaled = compare_fit("two_slopes_scaled", two_slopes_scaled, two_slopes_lme4, c("Days", "Late"), ~ 1 + Days + Late, correlated = TRUE)
  ))
  scenario_plot("two-slopes", plot_comparison(two_slopes_comparison, "Two numeric random slopes (original units)"))
  scenario_plot("two-slopes-subjects", plot_comparison(two_slopes_comparison, "Random contributions with two numeric slopes", subjects = TRUE))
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
    raw = compare_fit("factor_slope_raw", factor_slope_raw, factor_slope_lme4, character(), ~ 1 + Days + Phase),
    scaled = compare_fit("factor_slope_scaled", factor_slope_scaled, factor_slope_lme4, "Days", ~ 1 + Days + Phase)
  ))
  scenario_plot("factor-slope", plot_comparison(factor_slope_comparison, "Numeric and factor random slopes (original units)"))
  scenario_plot("factor-slope-subjects", plot_comparison(factor_slope_comparison, "Random contributions with a factor slope", subjects = TRUE))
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
    raw = compare_fit("diagonal_raw", allocation_raw, diagonal_lme4, character(), ~ 1 + Days),
    scaled = compare_fit("diagonal_scaled", allocation_scaled, diagonal_lme4, "Days", ~ 1 + Days)
  ))
  scenario_plot("allocation", plot_comparison(allocation_comparison, "Allocated diagonal covariance (original units)"))
  scenario_plot("allocation-subjects", plot_comparison(allocation_comparison, "Random contributions with allocated SDs", subjects = TRUE))
  scenario_text("allocation-details", allocation_comparison$detail[allocation_comparison$detail$view != "original", ])
})
