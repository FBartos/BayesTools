skip_if_not_test_profile("fixture")
source(testthat::test_path("common-functions.R"))
skip_if_missing_fits(c("fit_formula_multiplier_state", "fit_formula_multiplier_zero",
  "fit_formula_multiplier_missing"))

test_that("actual multiplier fits preserve predictors, gates and physical rows", {

  fit <- readRDS(file.path(temp_fits_dir, "fit_formula_multiplier_state.RDS"))
  source <- as.matrix(.fit_to_posterior(fit))
  ordinary <- as_mixed_posteriors(fit, "sigma", transform_scaled = TRUE)
  expect_identical(as.numeric(ordinary$sigma), unname(source[, "sigma"]))
  expect_null(.bt_formula_state_get(ordinary))
  expect_error(as_mixed_posteriors(fit, c("mu_intercept", "mu_x"), transform_scaled = TRUE),
               class = "BayesTools_apply_modifiers_gated")
  original <- as_mixed_posteriors(fit, c("mu_intercept", "mu_x"), transform_scaled = TRUE, apply_modifiers = FALSE)
  fitted <- as_mixed_posteriors(fit, c("mu_intercept", "mu_x"), apply_modifiers = FALSE)
  expect_equal(as.numeric(original$mu_intercept), 5 - 4 * source[, "sigma"], tolerance = 1e-12)
  expect_equal(as.numeric(original$mu_x), rep(.2, nrow(source)), tolerance = 1e-14)
  for(at in c(0, 1)){
    fitted_row <- marginal_posterior(fitted, "mu_intercept", ~ x, list(x = at), prior_samples = TRUE)$intercept
    original_row <- marginal_posterior(original, "mu_intercept", ~ x,
      list(x = 20 + 10 * at), prior_samples = TRUE)$intercept
    expect_equal(as.numeric(fitted_row), source[, paste0("mu[", at + 2, "]")], tolerance = 1e-12)
    expect_identical(as.numeric(fitted_row), as.numeric(original_row))
    expect_identical(.posterior_atoms_get(fitted_row), .posterior_atoms_get(original_row))
  }
  row <- marginal_posterior(fitted, "mu_intercept", ~ x, list(x = 1), prior_samples = TRUE)$intercept
  expect_identical(.posterior_atoms_get(row)$mass, mean(source[, "sigma_indicator"] == 1))
  expect_identical(.posterior_support_get(row)$bounds, c(5, Inf))
  expect_identical(.posterior_components_get(row)$index, as.integer(source[, "sigma_indicator"]))
  conditional <- as_mixed_posteriors(fit, c("mu_intercept", "mu_x", "sigma"), conditional = "sigma",
                                      apply_modifiers = FALSE)
  selected <- conditional[c("mu_intercept", "mu_x")]
  positive <- which(source[, "sigma_indicator"] == 2)
  expect_identical(.bt_formula_state_get(selected)$draw_index, positive)
  row <- marginal_posterior(selected, "mu_intercept", ~ x, list(x = 1))$intercept
  expect_equal(as.numeric(row), 5 + 2 * source[positive, "sigma"], tolerance = 1e-12)
  expect_length(.posterior_atoms_get(row)$mass, 0L)
  view <- JAGS_with_draws(fit, coda::as.mcmc.list(fit))
  expect_identical(as.numeric(as_mixed_posteriors(view, "mu_intercept", transform_scaled = TRUE,
                                                apply_modifiers = FALSE)$mu_intercept),
    as.numeric(original$mu_intercept))
  expect_error(JAGS_extend(view), class = "BayesTools_draws_view_unavailable")
})

test_that("actual fixed formula retention excludes unrelated random sources", {

  skip_if_missing_fits("fit_label_random_slope")
  fit <- readRDS(file.path(temp_fits_dir, "fit_label_random_slope.RDS"))
  for(original in c(FALSE, TRUE)){
    mixed <- as_mixed_posteriors(fit, names(attr(fit, "prior_list", exact = TRUE)), transform_scaled = original)
    state <- .bt_formula_state_get(mixed)
    expect_false(any(grepl("__xREx__|__xRE_ALLOCx|__xRE_SUMMARY__", state$models[[1L]]$required)))
    expect_false(any(grepl("__xREx__|__xRE_ALLOCx|__xRE_SUMMARY__", colnames(state$values))))
  }
})

test_that("actual unallocated and missing-coefficient models retain declared masses", {

  names <- c("fit_formula_multiplier_state", "fit_formula_multiplier_zero", "fit_formula_multiplier_missing")
  fits <- lapply(names, function(name) readRDS(file.path(temp_fits_dir, paste0(name, ".RDS"))))
  probabilities <- c(.95, .025, .025)
  models <- lapply(seq_along(fits), function(i){
    list(fit = fits[[i]], marglik = bridgesampling_object(0), prior_weights = probabilities[[i]])
  })
  mixed <- mix_posteriors(models, c("mu_intercept", "mu_x"),
    list(c(FALSE, FALSE, FALSE), c(FALSE, FALSE, TRUE)), seed = 74, n_samples = 2)
  state <- .bt_formula_state_get(mixed)
  expect_identical(state$model, c(1L, 1L))
  expect_equal(state$posterior_model_probabilities, probabilities, tolerance = 1e-15)
  row <- marginal_posterior(mixed, "mu_intercept", ~ x, list(x = 1), prior_samples = TRUE)$intercept
  source <- as.matrix(.fit_to_posterior(fits[[1L]]))
  expected_mass <- .95 * mean(source[, "sigma_indicator"] == 1) + .05
  expect_equal(.posterior_atoms_get(row)$mass, expected_mass, tolerance = 1e-15)
  law <- posterior_metadata(row, "prior_density")
  expect_equal(law$points$p[law$points$x == 5], .95 * .25 + .05, tolerance = 1e-15)
})

test_that("actual fitted-scale requests need no original-scale map", {

  # issue #148: `~ g:x` with a scaled `x` has no original-scale coefficients
  skip_if_missing_fits("fit_fitted_scale_no_map")
  fit <- readRDS(file.path(temp_fits_dir, "fit_fitted_scale_no_map.RDS"))
  source <- as.matrix(.fit_to_posterior(fit))
  slopes <- paste0("mu_g__xXx__x[", 1:3, "]")
  mixed <- as_mixed_posteriors(fit, parameters = "mu_intercept", transform_scaled = FALSE)
  expect_identical(as.numeric(mixed$mu_intercept), unname(source[, "mu_intercept"]))
  levels <- as_mixed_posteriors(fit, c("mu_intercept", "mu_g__xXx__x"))$mu_g__xXx__x
  attributes(levels) <- attributes(levels)["dim"]
  expect_identical(levels, unname(source[, slopes]))
  # the region Bayes factor: posterior odds of the fitted draws over the prior odds of a centered normal
  positive <- mean(source[, "mu_intercept"] > 0)
  test <- hypothesis_BF_model(fit, "intercept > 0", namespace = "mu", transform_scaled = FALSE, seed = 1)
  expect_equal(as.numeric(test$BF), positive / (1 - positive), tolerance = 1e-12)
  quantities <- hypothesis_quantities(fit, transform_scaled = FALSE)
  expect_setequal(quantities$parameter, c("mu_intercept", "mu_g__xXx__x"))
  expect_true(all(quantities$point_test))
  for(request in list(
    function() as_mixed_posteriors(fit, parameters = "mu_intercept", transform_scaled = TRUE),
    function() hypothesis_BF_model(fit, "intercept > 0", namespace = "mu", transform_scaled = TRUE, seed = 1),
    function() hypothesis_quantities(fit, transform_scaled = TRUE),
    function() ensemble_estimates_table(mixed, "mu_intercept", transform_scaled = TRUE,
      formula_scale = attr(fit, "formula_scale"))
  )){
    refusal <- expect_error(request(), class = "BayesTools_formula_transform_unavailable")
    expect_identical(refusal$reason, "original_scale_not_representable")
  }
})

test_that("actual fitted-scale intercept marginals keep the gates of the original-scale state", {

  # the intercept's original-scale value reads the gated scaled slope: the
  # partition of its component-wise posterior density is model x slope gate on
  # either scale (two intercept supports, and a null intercept model)
  names <- paste0("fit_fitted_scale_support_", c("low", "high", "null"))
  skip_if_missing_fits(names)
  fits <- lapply(names, function(name) readRDS(file.path(temp_fits_dir, paste0(name, ".RDS"))))
  sources <- lapply(fits, function(fit) as.matrix(.fit_to_posterior(fit)))
  bounds <- list(c(-2, 1), c(0, 2))
  expect_identical(.bt_formula_state_get(as_mixed_posteriors(fits[[1L]], "mu_intercept")),
    .bt_formula_state_get(as_mixed_posteriors(fits[[1L]], "mu_intercept", transform_scaled = TRUE)))
  for(case in list(list(2L, FALSE), list(2L, TRUE), list(3L, TRUE))){
    used <- seq_len(case[[1L]])
    models <- models_inference(lapply(fits[used], function(fit){
      list(fit = fit, marglik = bridgesampling_object(0), prior_weights = 1)
    }))
    nulls <- list(mu_intercept = c(FALSE, FALSE, TRUE)[used])
    mixed <- mix_posteriors(models, "mu_intercept", nulls, seed = 28, n_samples = 600L, conditional = case[[2L]])
    state <- .bt_formula_state_get(mixed)
    expect_true(all(state$model %in% 1:2))
    gate <- mapply(function(model, row) sources[[model]][row, "mu_x_indicator"], state$model, state$draw_index)
    cells <- paste(state$model, gate)
    expect_length(unique(cells), 4L)
    marginal <- marginal_posterior(mixed, "mu_intercept", ~ 1, prior_samples = TRUE, n_samples = 256L)
    draws <- as.numeric(marginal[[1L]])
    expect_identical(draws, as.numeric(mixed$mu_intercept))
    index <- .posterior_components_get(marginal[[1L]])$index
    expect_identical(nrow(unique(data.frame(index, cells))), 4L)
    expect_length(unique(index), 4L)
    # the Savage-Dickey ordinate of the model x gate components
    cell_ids <- sort(unique(cells))
    plan <- list(ids = seq_along(cell_ids), counts = as.vector(table(factor(cells, cell_ids))),
      draws = unname(split(draws, factor(cells, cell_ids))),
      bounds = lapply(cell_ids, function(id) bounds[[as.integer(sub(" .*", "", id))]]))
    height <- .Savage_Dickey_BF.component_height(plan, .25, draws)
    prior <- exp(prior_density_ordinate(posterior_metadata(marginal[[1L]], "prior_density"), .25)$log_density)
    BF <- Savage_Dickey_BF(marginal, null_hypothesis = .25, silent = TRUE)
    expect_identical(sort(attr(BF[[1L]], "posterior_density_components")$n), sort(plan$counts))
    expect_equal(as.numeric(unlist(BF)), prior / as.numeric(height), tolerance = 1e-12)
    expect_equal(as.numeric(hypothesis_BF(posterior = marginal, hypothesis = "mu_intercept = 0.25", seed = 28)$BF),
      as.numeric(unlist(BF)), tolerance = 1e-12)
  }
})

test_that("actual fitted-scale requests replay an ordered term only where an original-scale target reads it", {

  skip_if_missing_fits("fit_fitted_scale_ordered")
  fit <- readRDS(file.path(temp_fits_dir, "fit_fitted_scale_ordered.RDS"))
  gamma <- .bt_ordered_spec("mu_f", attr(fit, "prior_list")$mu_f)$allocations[[1L]]$gamma_coordinates
  expect_true(all(gamma %in% colnames(coda::as.mcmc.list(fit)[[1L]])))
  chains <- coda::as.mcmc.list(fit)
  chains[[1L]][1L, gamma] <- 0
  corrupt <- JAGS_with_draws(fit, chains)
  # a request that does not involve the term, on either scale and later
  for(original in c(FALSE, TRUE)){
    expect_identical(as.numeric(as_mixed_posteriors(corrupt, "mu_intercept", transform_scaled = original)$mu_intercept),
      as.numeric(as_mixed_posteriors(fit, "mu_intercept", transform_scaled = original)$mu_intercept))
  }
  later <- ensemble_estimates_table(as_mixed_posteriors(corrupt, "mu_intercept"), "mu_intercept",
    transform_scaled = TRUE, formula_scale = attr(fit, "formula_scale"))
  expect_identical(later, ensemble_estimates_table(as_mixed_posteriors(fit, "mu_intercept"), "mu_intercept",
    transform_scaled = TRUE, formula_scale = attr(fit, "formula_scale")))
  # the requests that read the term report its invalid allocation
  expect_error(as_mixed_posteriors(corrupt, "mu_f", transform_scaled = TRUE), class = "BayesTools_ordered_invalid_state")
  expect_error(as_mixed_posteriors(corrupt, "mu_f"), class = "BayesTools_ordered_invalid_state")
})
