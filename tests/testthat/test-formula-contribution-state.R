skip_if_not_test_profile("unit")

test_that("a single-model transformed prior keeps its deferred grid", {
  compiled <- JAGS_formula(~ 0 + x, "mu", data.frame(x = c(1, 2, 3)),
    list(pool = prior_regularized("horseshoe", scale = .3, slab_scale = 1)), formula_scale = TRUE)
  draws <- .generate_prior_sample_matrix(compiled$prior_list, 12L, seed = 34)
  fit <- .parameter_catalog_test_fit(coda::mcmc.list(coda::mcmc(draws)), compiled$prior_list,
    list(mu = compiled$formula_design), list(mu = compiled$formula_scale))
  testthat::local_mocked_bindings(
    .prior_linear_combination_grid = function(...) stop("Unexpected display-grid allocation."),
    .package = "BayesTools")
  mixed <- as_mixed_posteriors(fit, "mu_x", transform_scaled = TRUE, n_prior_samples = 30L)
  density <- posterior_metadata(mixed, "prior_densities")[["mu_x"]]
  expect_true(.prior_linear_density_is_deferred(density))
  expect_identical(prior_density_ordinate(density, 0)$behavior, "infinite")
})

test_that("a singleton conditional shrinkage law keeps its event and defers its grid", {
  pool <- prior_regularized("ridge", prior("uniform", list(.2, .4)))
  slab <- JAGS_formula(~ 0 + x, "mu", data.frame(x = 1:3), list(pool = pool))$prior_list$mu_x
  gate <- prior_mixture(list(prior("point", list(0), prior_weights = 3), slab), is_null = c(TRUE, FALSE))
  context <- .prior_density_conditional_context(list(mu_x = gate), "mu_x", "mu_x", n_grid = 32L)
  weights <- c(mu_x = 1)
  eager <- .prior_density_from_context(context, weights, output_transformation = "lin",
    output_transformation_arguments = list(a = 0, b = 1), .defer = FALSE)
  deferred <- local({
    testthat::local_mocked_bindings(
      .prior_linear_combination_grid = function(...) stop("Unexpected conditional grid allocation."),
      .package = "BayesTools")
    density <- .prior_density_from_context(context, weights, output_transformation = "lin",
      output_transformation_arguments = list(a = 0, b = 1))
    expect_true(.prior_linear_density_is_deferred(density))
    expect_identical(attr(density, "adaptive_evaluation")$arguments$context, context)
    expect_equal(prior_density_ordinate(density, 0)$point_mass, 0)
    region <- list(intervals = matrix(c(0, Inf), 1L), indicator = function(x) x > 0)
    expect_equal(as.numeric(.prior_linear_density_region_probability(density, region)),
                 as.numeric(.prior_linear_density_region_probability(eager, region)))
    density
  })
  built <- .prior_linear_density_materialize(deferred)
  expect_identical(built$density, eager$density)
  expect_identical(built$points, eager$points)
})

test_that("dependency-only expression points retain the existing fresh-sampling refusal", {
  info <- JAGS_formula(~x, "mu", data.frame(x = c(10, 20, 30)),
    list(intercept = prior("normal", list(0, 1)), x = prior("point", list(location = expression(2 * mu_intercept)))), formula_scale = TRUE)
  fit <- test_fit_from_chains(coda::mcmc(cbind(mu_intercept = c(1, 2), mu_x = c(2, 4))))
  attr(fit, "prior_list") <- info$prior_list
  attr(fit, "formula_design") <- list(mu = info$formula_design)
  attr(fit, "formula_scale") <- list(mu = info$formula_scale)
  fit <- attach_test_parameter_map(fit)
  condition <- expect_error(.generate_transformed_prior_samples(attr(fit, "prior_list"), "mu_intercept", 4L, seed = 17,
    formula_scale = attr(fit, "formula_scale"), formula_design = attr(fit, "formula_design")), class = "BayesTools_formula_transform_unavailable")
  expect_identical(conditionMessage(condition), "Fresh expression-point replay is unavailable without a certified persisted recipe.")
  expect_identical(condition$missing, "mu_x")
  expect_null(conditionCall(condition))
})

test_that("irrelevant expression points do not block numeric subset generation", {
  normal <- prior("normal", list(0, 1))
  point <- prior("point", list(location = expression(2 * x)))
  priors <- list(x = normal, expr_pt = point, after = prior("normal", list(2, .5)))
  original <- priors
  set.seed(817)
  expected <- cbind(x = stats::rnorm(10), after = stats::rnorm(10, 2, .5))
  for(retain in c(FALSE, TRUE)){
    out <- .generate_transformed_prior_samples(priors, column_names = c("x", "after"),
      n_samples = 10L, seed = 817, formula_scale = NULL, retain_state = retain)
    expect_identical(out, expected)
    expect_false("expr_pt" %in% colnames(out))
  }
  expect_identical(priors, original)
  for(action in list(function() .generate_transformed_prior_samples(priors, c("x", "expr_pt"), 10L),
    function() .generate_prior_sample_matrix(priors, 10L))){
    condition <- expect_error(action(), class = "BayesTools_formula_transform_unavailable")
    expect_identical(conditionMessage(condition), "Fresh expression-point replay is unavailable without a certified persisted recipe.")
    expect_null(conditionCall(condition))
  }
  numeric <- list(x = normal, scalar = prior("point", list(2)), vector = prior("mpoint", list(location = 3, K = 2)),
    factor = prior_factor_levels(prior_factor("point", list(4), contrast = "treatment"), c("a", "b", "c")))
  out <- .generate_transformed_prior_samples(numeric,
    c("x", "scalar", "vector", "vector[1]", "vector[2]", "factor[1]", "factor[2]"), 10L, seed = 817)
  expect_identical(out[, "x"], expected[, "x"])
  expect_true(all(out[, "scalar"] == 2))
  expect_true(all(out[, "vector"] == 3))
  expect_identical(unname(out[, c("vector[1]", "vector[2]")]), matrix(3, 10L, 2L))
  expect_identical(unname(rng(numeric$vector, 10L)), matrix(3, 10L, 2L))
  expect_true(all(out[, c("factor[1]", "factor[2]")] == 4))
})

test_that("ordinary spike localization retains declared factor and interaction dimensions", {
  data <- data.frame(f = factor(rep(c("a", "b", "c"), 2L)), x = 1:6)
  p <- prior_spike_and_slab(prior_factor("mnormal", list(0, .25), contrast = "meandif"))
  info <- JAGS_formula(~x*f, "mu", data, list(intercept = prior("normal", list(0, 1)),
    x = prior("normal", list(0, 1)), f = p, "x:f" = p))
  for(name in c("mu_f", "mu_x__xXx__f")){
    bound <- info$prior_list[[name]]
    null <- which(attr(bound, "components") == "null")
    selected <- .posterior_atoms_component_prior(bound, null, model_mixture = FALSE)
    expect_identical(selected, bound[[null]])
    expect_identical(.prior_linear_prior_columns(name, selected), paste0(name, "[", 1:2, "]"))
    weights <- setNames(c(1, -1), paste0(name, "[", 1:2, "]"))
    dist <- .prior_linear_combination_density(setNames(list(selected), name), weights)
    expect_equal(dist$points$x, 0, tolerance = 0)
    expect_equal(dist$points$p, 1, tolerance = 0)
    slab <- .posterior_atoms_component_prior(bound, which(attr(bound, "components") == "alternative"), model_mixture = FALSE)
    expect_identical(slab, .get_spike_and_slab_variable(bound))
  }
  scalar <- prior_spike_and_slab(prior("normal", list(0, 1)))
  index <- which(attr(scalar, "components") == "null")
  expect_identical(.posterior_atoms_component_prior(scalar, index, FALSE), scalar[[index]])
})

test_that("complete declarations certify absent terms with a valid empty source state", {
  compiled <- JAGS_formula(~ 1, "mu", data.frame(x = c(1, 2, 3)),
    list(intercept = prior("normal", list(0, 1))))
  fit <- .parameter_catalog_test_fit(coda::mcmc.list(coda::mcmc(cbind(mu_intercept = c(1, 2, 3)))),
    compiled$prior_list, list(mu = compiled$formula_design))
  state <- .bt_formula_state_new(fit, as.matrix(coda::as.mcmc.list(fit)), "mu_g")
  expect_identical(dim(state$values), c(3L, 0L))
  expect_identical(names(state$models[[1L]]$declaration_priors), "mu_intercept")
  expect_null(.bt_formula_state_validate(state))
  malformed <- state
  malformed$models[[1L]]$required <- "missing"
  expect_identical(.bt_formula_state_validate(malformed), "required own-model formula states must be finite and present")
  broken <- fit
  design <- attr(broken, "formula_design")
  design$mu$prior_list <- list()
  attr(broken, "formula_design") <- design
  expect_error(.bt_formula_state_new(broken, as.matrix(coda::as.mcmc.list(broken)), "mu_g"), class = "BayesTools_formula_transform_unavailable")
})

.formula_state_test_fit <- function(multiplier = "sigma", mean = 20, sd = 10,
                                    intercept = prior("point", list(5)),
                                    slope = prior("point", list(2)),
                                    extra_priors = list(sigma = prior("normal", list(0, 1))),
                                    values = cbind(mu_intercept = c(5, 5), mu_x = c(2, 2), sigma = c(2, 4)),
                                    log_intercept = FALSE){

  attr(slope, "multiply_by") <- multiplier
  formula <- ~ 1 + x
  attr(formula, "log(intercept)") <- log_intercept
  compiled <- JAGS_formula(formula, "mu", data.frame(x = mean + c(-sd, 0, sd)),
    list(intercept = intercept, x = slope), formula_scale = TRUE)
  .parameter_catalog_test_fit(coda::mcmc.list(coda::mcmc(values)),
    c(compiled$prior_list, extra_priors), list(mu = compiled$formula_design),
    list(mu = compiled$formula_scale))
}

test_that("retained ordered interactions use their continuous components in both views", {
  data <- data.frame(f = ordered(rep(c("lo", "mid", "hi"), 3L), levels = c("lo", "mid", "hi")), x = rep(c(10, 20, 30), each = 3L))
  compiled <- JAGS_formula(~f+x+f:x, "mu", data, list(intercept = prior("point", list(0)), x = prior("point", list(0)),
    f = prior_ordered(prior("point", list(0)), allocation = c(.25, .75)),
    `f:x` = prior_ordered(prior("point", list(4)), allocation = c(.25, .75))), formula_scale = list(x = TRUE))
  draws <- .generate_prior_sample_matrix(compiled$prior_list, 8L, seed = 17)
  fit <- .parameter_catalog_test_fit(coda::mcmc.list(coda::mcmc(draws)), compiled$prior_list,
    formula_design = list(mu = compiled$formula_design), formula_scale = list(mu = compiled$formula_scale))
  scale <- attr(fit, "formula_scale")$mu[[1L]]
  for(original in c(FALSE, TRUE)){
    samples <- as_mixed_posteriors(fit, names(compiled$prior_list), transform_scaled = original)
    for(fitted_x in c(0, 2)){
      physical_x <- scale$mean + fitted_x * scale$sd
      actual <- marginal_posterior(samples, "mu_f", formula = ~f+x+f:x,
        at = list(x = if(original) physical_x else fitted_x), prior_samples = FALSE)
      expect_equal(as.numeric(actual[[1L]]), rep(0, 8L), tolerance = 0)
      expect_equal(as.numeric(actual[[2L]]), rep(fitted_x, 8L), tolerance = 1e-14)
      expect_equal(as.numeric(actual[[3L]]), rep(4 * fitted_x, 8L), tolerance = 1e-14)
      prediction <- JAGS_predict_formula(fit, "mu", data = data.frame(f = ordered(c("lo", "mid", "hi"), levels = c("lo", "mid", "hi")), x = physical_x), formula_target = "fixed")
      expect_equal(unname(prediction$value[3L, ]), rep(4 * fitted_x, 8L), tolerance = 1e-14)
    }
  }
})

test_that("no-intercept row evaluation keeps the bound ordinary contrast basis", {
  data <- data.frame(g = factor(rep(c("a", "b", "c"), 2L)), x = c(1, 2, 3, 1, 2, 3))
  for(contrast in c("treatment", "meandif", "orthonormal")){
    family <- if(contrast == "treatment") "normal" else "mnormal"
    compiled <- JAGS_formula(~g*x, "mu", data, list(intercept = prior("point", list(7)), x = prior("point", list(2)),
      g = prior_factor(family, list(0, 1), contrast = contrast),
      `g:x` = prior_factor(family, list(0, 1), contrast = contrast)))
    draws <- .generate_prior_sample_matrix(compiled$prior_list, 8L, seed = 17)
    fit <- .parameter_catalog_test_fit(coda::mcmc.list(coda::mcmc(draws)), compiled$prior_list,
      formula_design = list(mu = compiled$formula_design), formula_scale = list(mu = compiled$formula_scale))
    samples <- as_mixed_posteriors(fit, names(compiled$prior_list))
    state <- .bt_formula_state_get(samples)
    omitted <- .bt_formula_fitted_rows(~g*x-1, data, state$models[[1L]], "mu")
    included <- .bt_formula_fitted_rows(~g*x, data, state$models[[1L]], "mu")
    expect_identical(omitted[, "mu_intercept"], rep(0, nrow(data)))
    included[, "mu_intercept"] <- 0
    expect_equal(omitted, included, tolerance = 0)
    marginal <- marginal_posterior(samples, "mu_g", formula = ~g*x-1, at = list(x = 2), prior_samples = FALSE)
    basis <- attr(compiled$prior_list$mu_g, "factor_design")
    ordinary <- draws[, .prior_linear_prior_columns("mu_g", compiled$prior_list$mu_g), drop = FALSE] %*% t(basis)
    interaction_owner <- names(compiled$prior_list)[grepl("__xXx__", names(compiled$prior_list), fixed = TRUE)]
    interactions <- draws[, .prior_linear_prior_columns(interaction_owner, compiled$prior_list[[interaction_owner]]), drop = FALSE] %*% t(attr(compiled$prior_list[[interaction_owner]], "factor_design"))
    for(i in seq_len(3L)) expect_equal(as.numeric(marginal[[i]]), ordinary[, i] + 2 * interactions[, i] + 4, tolerance = 1e-12)
  }
})

test_that("selected-term rows keep the fitted coding of dropped lower-order terms", {
  data <- data.frame(g = factor(rep(c("a", "b", "c"), 2L)), x = c(1, 2, 3, 1, 2, 3))
  priors <- list(intercept = prior("point", list(0)), x = prior("point", list(0)),
    g = prior_factor("normal", list(0, 1), contrast = "treatment"),
    `g:x` = prior_factor("normal", list(0, 1), contrast = "treatment"))
  compiled <- JAGS_formula(~ g * x, "mu", data, priors)
  draws <- cbind(mu_intercept = c(0, 0), "mu_g[1]" = c(0, 0), "mu_g[2]" = c(0, 0),
    mu_x = c(0, 0), "mu_g__xXx__x[1]" = c(1, 1), "mu_g__xXx__x[2]" = c(3, 3))
  fit <- .parameter_catalog_test_fit(coda::mcmc.list(coda::mcmc(draws)), compiled$prior_list,
    formula_design = list(mu = compiled$formula_design), formula_scale = list(mu = compiled$formula_scale))
  samples <- as_mixed_posteriors(fit, names(compiled$prior_list))
  record <- .bt_formula_state_get(samples)$models[[1L]]
  at <- data.frame(g = factor(c("a", "b", "c"), levels = c("a", "b", "c")), x = 1)

  # The interaction columns keep the treatment coding of the fitted g * x:
  # level a is the reference, b and c have their own indicator columns.
  interaction <- c("mu_g__xXx__x[1]", "mu_g__xXx__x[2]")
  expected <- matrix(0, 3L, ncol(.bt_formula_fitted_rows(~ g * x, at, record, "mu")),
    dimnames = list(NULL, colnames(.bt_formula_fitted_rows(~ g * x, at, record, "mu"))))
  expected[, interaction] <- cbind(c(0, 1, 0), c(0, 0, 1))
  for(selection in list(~ 0 + g:x, ~ 0 + x:g)){
    expect_equal(.bt_formula_fitted_rows(selection, at, record, "mu"), expected, tolerance = 0)
  }
  with_intercept <- expected
  with_intercept[, "mu_intercept"] <- 1
  expect_equal(.bt_formula_fitted_rows(~ g:x, at, record, "mu"), with_intercept, tolerance = 0)

  # The public evaluator and the marginal posterior agree: 0, 1 and 3 per draw.
  carrier <- JAGS_formula_draws(draws, ~ g * x, "mu", data, priors)
  expect_equal(unname(JAGS_evaluate_formula(carrier, ~ 0 + g:x, "mu", data = at)),
    matrix(c(0, 1, 3), 3L, 2L))
  marginal <- marginal_posterior(samples, "mu_g", formula = ~ 0 + g:x, at = list(x = 1),
    prior_samples = FALSE)
  expect_length(marginal, 3L)
  for(i in 1:3) expect_equal(as.numeric(marginal[[i]]), rep(c(0, 1, 3)[i], 2L), tolerance = 0)
})

test_that("original continuous labels report their unchanged original-unit grid", {
  fit <- .formula_state_test_fit(multiplier = 1)
  fitted <- as_mixed_posteriors(fit, c("mu_intercept", "mu_x"))
  original <- as_mixed_posteriors(fit, c("mu_intercept", "mu_x"), transform_scaled = TRUE)
  fitted_levels <- marginal_posterior(fitted, "mu_x", formula = ~x, prior_samples = FALSE)
  original_levels <- marginal_posterior(original, "mu_x", formula = ~x, prior_samples = FALSE)
  expect_identical(names(fitted_levels), c("-1SD", "0SD", "1SD"))
  expect_identical(names(original_levels), c("-1", "0", "1"))
  expect_identical(attr(original_levels, "level_names"), names(original_levels))
  expected <- .bt_formula_predictor_state(.bt_formula_state_get(original), ~x,
    data.frame(x = c(-1, 0, 1)), "mu", FALSE, original = TRUE)
  for(i in seq_along(original_levels)) expect_equal(as.numeric(original_levels[[i]]), expected[i, ], tolerance = 0)
})

test_that("expression ordered totals retain snapshots and per-level unavailable laws", {
  data <- data.frame(f = ordered(rep(c("lo", "mid", "hi"), 2L), levels = c("lo", "mid", "hi")))
  compiled <- JAGS_formula(~f, "mu", data, list(intercept = prior("point", list(0)),
    f = prior_ordered(prior("point", list(expression(sigma))), allocation = c(.25, .75))))
  compiled$prior_list$sigma <- prior("gamma", list(2, 2))
  spec <- .bt_ordered_spec("mu_f", compiled$prior_list$mu_f)
  sigma <- rep(c(2, 4), 4L)
  coefficients <- cbind(.25 * sigma, .75 * sigma)
  colnames(coefficients) <- spec$coefficient_names
  draws <- cbind(mu_intercept = rep(0, 8L), sigma = sigma, coefficients,
    stats::setNames(data.frame(sigma), spec$total_names))
  fit <- .parameter_catalog_test_fit(coda::mcmc.list(coda::mcmc(as.matrix(draws))), compiled$prior_list,
    formula_design = list(mu = compiled$formula_design), formula_scale = list(mu = compiled$formula_scale))
  mixed <- as_mixed_posteriors(fit, names(compiled$prior_list))
  for(formula_view in c(FALSE, TRUE)) for(prior_samples in c(FALSE, TRUE)){
    levels <- if(formula_view) marginal_posterior(mixed, "mu_f", formula = ~f, prior_samples = prior_samples) else
      marginal_posterior(mixed, "mu_f", use_formula = FALSE, prior_samples = prior_samples)
    expect_identical(as.numeric(levels[[1L]]), rep(0, 8L))
    expect_identical(as.numeric(levels[[2L]]), .25 * sigma)
    expect_identical(as.numeric(levels[[3L]]), sigma)
    expect_equal(.posterior_atoms_get(levels[[1L]])$mass, 1, tolerance = 0)
    expect_equal(posterior_metadata(levels[[1L]], "support")$bounds, c(0, 0), tolerance = 0)
    for(i in 2:3){
      unavailable <- posterior_metadata(levels[[i]], "measure_unavailable")
      expect_setequal(unavailable$measure, c("atoms", "support", "prior_density"))
      expect_true(all(unavailable$cause == "unsupported_contribution_measure" | is.na(unavailable$cause)))
      for(field in c("atoms", "support", "prior_density", "posterior_ordinate")) expect_null(posterior_metadata(levels[[i]], field))
      scalar <- levels[[i]]
      class(scalar) <- unique(c(class(scalar), "marginal_posterior"))
      expect_error(Savage_Dickey_BF(scalar, silent = TRUE), class = "BayesTools_formula_measure_unavailable")
    }
    if(prior_samples) expect_equal(prior_density_ordinate(posterior_metadata(levels[[1L]], "prior_density"), 0)$point_mass, 1, tolerance = 0)
  }
})

test_that("original coefficients read immutable fitted multiplier states", {

  fit <- .formula_state_test_fit()
  descriptor <- JAGS_formula_coefficient_transform(fit, "mu")
  expect_identical(descriptor$schema_version, 4L)
  expect_true(all(is.na(descriptor$matrix["mu_intercept", ])))
  expect_identical(descriptor$matrix["mu_x", ], c(mu_intercept = 0, mu_x = .1))
  expect_identical(descriptor$basis_matrix["mu_intercept", ], c(mu_intercept = 1, mu_x = -2))
  expect_identical(descriptor$prior_recipes$mu_intercept$type, "contribution_affine")
  expect_identical(descriptor$prior_recipes$mu_x$type, "raw_affine")
  corrected <- transform_scale_samples(fit)
  expect_identical(unname(corrected[, "mu_intercept"]), c(-3, -11))
  expect_identical(unname(corrected[, "mu_x"]), rep(.2, 2))
  x <- c(0, 20, 37)
  fitted <- outer(c(2, 4) * 2, (x - 20) / 10) + 5
  original <- outer(corrected[, "mu_x"] * c(2, 4), x) + corrected[, "mu_intercept"]
  expect_equal(original, fitted, tolerance = 1e-14)
  expect_identical(JAGS_formula_coefficient_transform_schema()$field, names(descriptor))
})

test_that("same multiplier cancellation at zero and selected scope are exact", {

  fit <- .formula_state_test_fit(values = cbind(mu_intercept = 5, mu_x = 2, sigma = c(0, 2)))
  corrected <- transform_scale_samples(fit)
  expect_identical(unname(corrected[, "mu_x"]), rep(.2, 2))
  expect_identical(unname(corrected[, "mu_intercept"]), c(5, -3))
  descriptor <- JAGS_formula_coefficient_transform(fit, "mu")
  supplied <- cbind(mu_x = c(2, 2))
  selected <- .bt_apply_formula_coefficient_transform(supplied, descriptor, "mu_x")
  expect_identical(unname(selected[, "mu_x"]), rep(.2, 2))
  expect_error(.bt_apply_formula_coefficient_transform(supplied, descriptor, "mu_intercept"),
    class = "BayesTools_formula_transform_unavailable")
})

test_that("fitted and original formula values and measures use fitted rows", {

  for(geometry in list(c(20, 10), c(10, 3), c(3, 7), c(0, 10))){
    fit <- .formula_state_test_fit(mean = geometry[[1L]], sd = geometry[[2L]])
    raw <- as_mixed_posteriors(fit, c("mu_intercept", "mu_x"))
    original <- as_mixed_posteriors(fit, c("mu_intercept", "mu_x"), transform_scaled = TRUE)
    for(original_scale in c(FALSE, TRUE)){
      view <- if(original_scale) original else raw
      row <- marginal_posterior(view, "mu_intercept", formula = ~ 1 + x,
        at = list(x = if(original_scale) geometry[[1L]] else 0), prior_samples = TRUE)$intercept
      expect_identical(as.numeric(row), c(5, 5))
      expect_identical(.posterior_atoms_get(row)$mass, 1)
      expect_identical(unname(.posterior_atoms_get(row)$locations), matrix(5))
      expect_identical(posterior_metadata(row, "linear_weight_space"), "formula_contribution")
      expect_identical(posterior_metadata(row, "linear_weights")[1L, ], c(mu_intercept = 1, mu_x = 0))
    }
  }
  fit <- .formula_state_test_fit(mean = 0)
  children <- as_mixed_posteriors(fit, c("mu_intercept", "mu_x"), transform_scaled = TRUE)
  children <- children[c("mu_intercept", "mu_x")]
  expect_false("sigma" %in% names(children))
  rm(fit)
  row <- marginal_posterior(children, "mu_intercept", formula = ~ 1 + x,
    at = list(x = 1))$intercept
  expect_equal(as.numeric(row), c(5.4, 5.8), tolerance = 1e-14)
})

test_that("public at values preserve fitted SD and original data units", {

  fit <- .formula_state_test_fit(multiplier = NULL, extra_priors = list(),
    values = cbind(mu_intercept = c(5, 5), mu_x = c(2, 2)))
  fitted <- as_mixed_posteriors(fit, c("mu_intercept", "mu_x"))
  original <- as_mixed_posteriors(fit, c("mu_intercept", "mu_x"), transform_scaled = TRUE)
  for(at in c(0, 1, 20, 30)){
    row <- marginal_posterior(fitted, "mu_intercept", ~ x, list(x = at))$intercept
    expect_identical(as.numeric(row), rep(5 + 2 * at, 2L))
  }
  for(at in c(0, 1)){
    fitted_row <- marginal_posterior(fitted, "mu_intercept", ~ x, list(x = at), prior_samples = TRUE)$intercept
    original_row <- marginal_posterior(original, "mu_intercept", ~ x,
      list(x = 20 + 10 * at), prior_samples = TRUE)$intercept
    expect_identical(as.numeric(fitted_row), as.numeric(original_row))
    expect_identical(posterior_metadata(fitted_row, "linear_weights"), posterior_metadata(original_row, "linear_weights"))
    expect_identical(.posterior_support_get(fitted_row), .posterior_support_get(original_row))
    expect_identical(.posterior_atoms_get(fitted_row), .posterior_atoms_get(original_row))
  }
})

test_that("logged intercepts and numeric overrides retain fitted declarations", {

  fit <- .formula_state_test_fit(intercept = prior("point", list(exp(5))), log_intercept = TRUE,
    values = cbind(mu_intercept = c(exp(5), exp(5)), mu_x = c(2, 2), sigma = c(2, 4)))
  transformed <- transform_scale_samples(fit)
  expect_equal(unname(transformed[, "mu_intercept"]), exp(c(-3, -11)), tolerance = 1e-14)
  mixed <- as_mixed_posteriors(fit, c("mu_intercept", "mu_x"), transform_scaled = TRUE)
  row <- marginal_posterior(mixed, "mu_intercept", ~ x, list(x = 20))$intercept
  expect_equal(as.numeric(row), rep(5, 2), tolerance = 1e-14)
  override <- list(mu = list(mu_x = list(mean = 0, sd = 2)))
  altered <- transform_scale_samples(.formula_state_test_fit(), formula_scale = override)
  expect_identical(unname(altered[, "mu_intercept"]), c(5, 5))
  expect_identical(unname(altered[, "mu_x"]), c(1, 1))
  missing <- .formula_state_test_fit(values = cbind(mu_intercept = c(5, 5), mu_x = c(2, 2)))
  expect_error(transform_scale_samples(missing), class = "BayesTools_formula_transform_unavailable")
  descriptor <- JAGS_formula_coefficient_transform(.formula_state_test_fit(), "mu")
  for(value in c(NA_real_, Inf)){
    bad <- cbind(mu_intercept = c(5, 5), mu_x = c(2, 2), sigma = c(2, value))
    expect_error(.bt_apply_formula_coefficient_transform(bad, descriptor, "mu_intercept"),
      class = "BayesTools_formula_transform_unavailable")
  }
})

test_that("compiled signs and products determine contribution support", {

  fit <- .formula_state_test_fit(multiplier = -3,
    slope = prior("uniform", list(0, 1)), values = cbind(mu_intercept = c(5, 5), mu_x = c(.2, .7)),
    extra_priors = list())
  for(original in c(FALSE, TRUE)){
    mixed <- as_mixed_posteriors(fit, c("mu_intercept", "mu_x"), transform_scaled = original)
    row <- marginal_posterior(mixed, "mu_intercept", formula = ~ x,
      at = list(x = if(original) 30 else 1), prior_samples = TRUE)$intercept
    expect_identical(.posterior_support_get(row)$bounds, c(2, 5))
    expect_equal(as.numeric(row), c(4.4, 2.9), tolerance = 1e-14)
  }
  fit <- .formula_state_test_fit(slope = prior("beta", list(2, 3)),
    extra_priors = list(sigma = prior("normal", list(0, 1), truncation = list(lower = 0))),
    values = cbind(mu_intercept = c(5, 5), mu_x = c(.2, .7), sigma = c(2, 4)))
  mixed <- as_mixed_posteriors(fit, c("mu_intercept", "mu_x"), transform_scaled = TRUE, apply_modifiers = FALSE)
  expect_identical(.posterior_support_get(mixed$mu_intercept)$bounds, c(-Inf, 5))
  expect_identical(.posterior_support_get(mixed$mu_x)$bounds, c(0, .1))
})

test_that("posterior atoms use actual joint gate frequencies", {

  sigma <- prior_mixture(list(prior("point", list(0)),
    prior("normal", list(0, 1), truncation = list(lower = 0), prior_weights = 3)))
  fit <- .formula_state_test_fit(extra_priors = list(sigma = sigma),
    values = cbind(mu_intercept = rep(5, 4), mu_x = rep(2, 4),
      sigma = c(0, 0, 0, 2), sigma_indicator = c(1, 1, 1, 2)))
  mixed <- as_mixed_posteriors(fit, c("mu_intercept", "mu_x"), apply_modifiers = FALSE)
  row <- marginal_posterior(mixed, "mu_intercept", formula = ~ x,
    at = list(x = 1), prior_samples = TRUE)$intercept
  expect_identical(as.numeric(row), c(5, 5, 5, 9))
  expect_identical(.posterior_atoms_get(row)$mass, .75)
  expect_identical(unname(.posterior_atoms_get(row)$locations), matrix(5))
  law <- posterior_metadata(row, "prior_density")
  expect_equal(law$points$p[law$points$x == 5], .25, tolerance = 1e-15)
  components <- .posterior_components_get(row)
  expect_identical(components$index, c(1L, 1L, 1L, 2L))
  expect_identical(components$supports[[1L]]$bounds, c(5, 5))
  expect_identical(components$supports[[2L]]$bounds, c(5, Inf))
})

test_that("catalog ordinary mixture components preserve estimator parity", {

  for(prior in list(prior_mixture(list(prior("uniform", list(0, 1)),
    prior("uniform", list(10, 11))), is_null = c(FALSE, FALSE)),
    prior_spike_and_slab(prior("uniform", list(0, 1)), prior("point", list(.5))))){
    spike <- is.prior.spike_and_slab(prior)
    values <- if(spike) c(rep(0, 500), seq(.0005, .9995, length.out = 500)) else
      c(seq(.0005, .9995, length.out = 500), seq(10.0005, 10.9995, length.out = 500))
    indicator <- if(spike) rep(0:1, each = 500) else rep(1:2, each = 500)
    fit <- .parameter_catalog_test_fit(coda::mcmc.list(coda::mcmc(cbind(theta = values,
      theta_indicator = indicator))), list(theta = prior))
    selection <- parameter_catalog_resolve(parameter_catalog(fit), "theta")
    semantic <- parameter_mixed_posterior(fit, selection)
    ordinary <- marginal_posterior(as_mixed_posteriors(fit, "theta"), "theta",
      prior_samples = TRUE, use_formula = FALSE)
    expect_identical(as.numeric(semantic), as.numeric(ordinary))
    expect_identical(.posterior_components_get(semantic), .posterior_components_get(ordinary))
    expect_equal(.posterior_atoms_get(semantic)$mass, .posterior_atoms_get(ordinary)$mass, tolerance = 0)
    expect_identical(.bt_meta_condition(semantic, "averaged"), .bt_meta_condition(ordinary, "averaged"))
    expect_equal(as.numeric(Savage_Dickey_BF(semantic, 1, silent = TRUE)),
      as.numeric(Savage_Dickey_BF(ordinary, 1, silent = TRUE)), tolerance = 1e-14)
    expect_identical(colnames(as.matrix(parameter_draws(fit, selection))), "theta")
    expect_identical(.bt_meta_get(semantic, "draw_index"), seq_along(values))
  }
})

test_that("distinct zero denominators refuse only requested numeric targets", {

  priors <- list(intercept = prior("point", list(5)), x = prior("point", list(2)),
    z = prior("point", list(3)), `x:z` = prior("point", list(4)))
  attr(priors$x, "multiply_by") <- "u"
  attr(priors$z, "multiply_by") <- attr(priors$`x:z`, "multiply_by") <- "v"
  compiled <- JAGS_formula(~ x * z, "mu", data.frame(x = c(10, 20, 30), z = c(8, 10, 12)),
    priors, formula_scale = TRUE)
  ordinary <- list(u = prior_spike_and_slab(prior("normal", list(0, 1))),
    v = prior("normal", list(0, 1)))
  sources <- cbind(mu_intercept = c(5, 5), mu_x = c(2, 2), mu_z = c(3, 3),
    mu_x__xXx__z = c(4, 4), u = c(0, 2), v = c(1, 1), u_indicator = c(0, 1))
  fit <- .parameter_catalog_test_fit(coda::mcmc.list(coda::mcmc(sources)),
    c(compiled$prior_list, ordinary), list(mu = compiled$formula_design), list(mu = compiled$formula_scale))
  descriptor <- JAGS_formula_coefficient_transform(fit, "mu")
  condition <- tryCatch(.bt_apply_formula_coefficient_transform(sources, descriptor, "mu_x"), error = identity)
  expect_s3_class(condition, "BayesTools_formula_transform_unavailable")
  expect_false(inherits(condition, "BayesTools_formula_measure_unavailable"))
  expect_identical(condition$reason, "zero_multiplier_denominator")
  sibling <- as_mixed_posteriors(fit, "mu_z", transform_scaled = TRUE, apply_modifiers = FALSE)$mu_z
  expect_identical(as.numeric(sibling), c(-2.5, -2.5))
  expect_identical(.posterior_atoms_get(sibling)$mass, 1)
  sources[, "u"] <- c(2, 4)
  sources[, "u_indicator"] <- 1
  expect_equal(as.numeric(.bt_apply_formula_coefficient_transform(sources, descriptor, "mu_x")[, "mu_x"]),
    c(-.8, -.3), tolerance = 1e-14)
  fit <- .parameter_catalog_test_fit(coda::mcmc.list(coda::mcmc(sources)),
    c(compiled$prior_list, ordinary), list(mu = compiled$formula_design), list(mu = compiled$formula_scale))
  selected <- as_mixed_posteriors(fit, c("mu_x", "mu_z"), transform_scaled = TRUE, apply_modifiers = FALSE)
  expect_equal(as.numeric(selected$mu_x), c(-.8, -.3), tolerance = 1e-14)
  expect_identical(posterior_metadata(selected$mu_x, "measure_unavailable")$measure,
    c("prior_density", "atoms", "support"))
  expect_error(JAGS_formula_prior_density(fit, "mu", "mu_x"), class = "BayesTools_formula_prior_density_unavailable")
  expect_error(Savage_Dickey_BF(marginal_posterior(selected, "mu_x", use_formula = FALSE), 0, silent = TRUE),
    class = "BayesTools_formula_measure_unavailable")
  expect_equal(as.numeric(marginal_posterior(selected, "mu_x", use_formula = FALSE)), c(-.8, -.3), tolerance = 1e-14)
  expect_identical(JAGS_formula_prior_density(fit, "mu", "mu_z")$points$x, -2.5)
})

test_that("authoritative scalar coefficient measures follow requested transformations", {

  fit <- .formula_state_test_fit()
  mixed <- as_mixed_posteriors(fit, "mu_x", transform_scaled = TRUE, apply_modifiers = FALSE)
  result <- marginal_posterior(mixed, "mu_x", use_formula = FALSE, prior_samples = TRUE,
    transformation = "lin", transformation_arguments = list(a = 1, b = -2))
  expect_equal(as.numeric(result), c(.6, .6), tolerance = 1e-14)
  expect_equal(as.numeric(.posterior_atoms_get(result)$locations), .6, tolerance = 1e-14)
  expect_identical(.posterior_atoms_get(result)$mass, 1)
  expect_equal(posterior_metadata(result, "prior_density")$points$x, .6, tolerance = 1e-14)
})

test_that("declared zero contributions do not require irrelevant states", {

  fit <- .formula_state_test_fit(slope = prior("point", list(0)),
    values = cbind(mu_intercept = c(5, 5), mu_x = c(0, 0)))
  original <- as_mixed_posteriors(fit, c("mu_intercept", "mu_x"), transform_scaled = TRUE, apply_modifiers = FALSE)
  expect_identical(as.numeric(original$mu_intercept), c(5, 5))
  expect_identical(as.numeric(original$mu_x), c(0, 0))
  row <- marginal_posterior(original, "mu_intercept", ~ x, list(x = 1), prior_samples = TRUE)$intercept
  expect_identical(as.numeric(row), c(5, 5))
  expect_identical(.posterior_atoms_get(row)$mass, 1)
  fit <- .formula_state_test_fit(multiplier = 0, slope = prior("normal", list(0, 1)),
    values = cbind(mu_intercept = c(5, 5), mu_x = c(2, 3)), extra_priors = list())
  transformed <- transform_scale_samples(fit)
  expect_equal(unname(transformed[, "mu_x"]), c(.2, .3), tolerance = 1e-14)
  expect_identical(unname(transformed[, "mu_intercept"]), c(5, 5))
})

test_that("current draws-only data constants finalize both carriers", {

  slope <- prior("point", list(2))
  attr(slope, "multiply_by") <- "sigma"
  draws <- JAGS_formula_draws(cbind(mu_intercept = c(5, 5), mu_x = c(2, 2)), ~ x, "mu",
    data.frame(x = c(10, 20, 30)), list(intercept = prior("point", list(5)), x = slope),
    formula_scale = TRUE, model_data = list(sigma = 3))
  design <- attr(draws, "formula_design")$mu
  scale <- attr(draws, "formula_scale")$mu
  expect_identical(attr(scale, "unscale_design"), attr(design$formula_scale, "unscale_design"))
  expect_identical(attr(scale, "unscale_design")$state_constants, c(sigma = 3))
  expect_identical(attr(scale, "unscale_design")$owner_scope, "fit")
  expect_true(attr(scale, "unscale_design")$complete)
  descriptor <- .bt_formula_coefficient_transform(c("mu_intercept", "mu_x"), scale, "mu")
  expect_identical(unname(.bt_apply_formula_coefficient_transform(as.matrix(draws), descriptor)[, "mu_intercept"]), c(-7, -7))
})

test_that("fresh multiplier primitives are retained without changing RNG", {

  fit <- .formula_state_test_fit()
  seed <- .caller_rng_state()
  first <- transform_prior_samples(fit, n_samples = 2000, seed = 711)
  expect_identical(.caller_rng_state(), seed)
  attr(fit, "original_fit") <- list(posterior = matrix(1e100, 2, 2))
  second <- transform_prior_samples(fit, n_samples = 2000, seed = 711)
  expect_identical(first, second)
  expect_equal(first[, "mu_intercept"], 5 - 4 * first[, "sigma"], tolerance = 1e-14)
  expect_identical(first[, "mu_x"], rep(.2, 2000))
  plain <- list(theta = prior("normal", list(0, 1)), sigma = prior("gamma", list(2, 1)))
  expected <- .generate_prior_sample_matrix(plain, 20, c("theta", "sigma"), seed = 71)
  actual <- .generate_transformed_prior_samples(plain, c("theta", "sigma"), 20, seed = 71)
  expect_identical(actual, expected)
})

test_that("multiple prefixes use one original fitted snapshot", {

  slope <- prior("point", list(2))
  attr(slope, "multiply_by") <- "nu_z"
  mu <- JAGS_formula(~ x, "mu", data.frame(x = c(10, 20, 30)),
    list(intercept = prior("point", list(5)), x = slope), formula_scale = TRUE)
  nu <- JAGS_formula(~ z, "nu", data.frame(z = c(0, 2, 4)),
    list(intercept = prior("normal", list(0, 1)), z = prior("normal", list(0, 1))), formula_scale = TRUE)
  source <- cbind(mu_intercept = c(5, 5), mu_x = c(2, 2), nu_intercept = c(7, 7), nu_z = c(2, 4))
  fit <- .parameter_catalog_test_fit(coda::mcmc.list(coda::mcmc(source)),
    c(mu$prior_list, nu$prior_list), list(mu = mu$formula_design, nu = nu$formula_design),
    list(mu = mu$formula_scale, nu = nu$formula_scale))
  scales <- attr(fit, "formula_scale")
  first <- .apply_unscale_transform(source, scales)
  second <- .apply_unscale_transform(source, scales[c("nu", "mu")])
  expect_identical(first, second)
  expect_identical(unname(first[, "mu_intercept"]), c(-3, -11))
  expect_identical(unname(first[, "nu_z"]), c(1, 2))
  expect_identical(source[, "nu_z"], c(2, 4))
})

test_that("formula model ownership retains unrepresentable prior probabilities", {
  fit1 <- .formula_state_test_fit()
  fit2 <- .formula_state_test_fit(extra_priors = list(sigma = prior("point", list(0))),
    values = cbind(mu_intercept = c(5, 5), mu_x = c(2, 2), sigma = c(0, 0)))
  models <- list(list(fit = fit1, marglik = bridgesampling_object(1000), prior_weights = 1e-300),
    list(fit = fit2, marglik = bridgesampling_object(0), prior_weights = 1e100))
  mixed <- mix_posteriors(models, c("mu_intercept", "mu_x"),
    list(c(FALSE, FALSE), c(FALSE, FALSE)), seed = 73, n_samples = 20)
  state <- .bt_meta_get(mixed, "formula_state")
  expect_identical(state$schema_version, 2L)
  expect_true(is.finite(state$models[[1L]]$prior_log_probability))
  expect_true(all(is.finite(state$posterior_log_model_probabilities)))
  expect_null(.bt_formula_state_validate(state))
  rows <- marginal_posterior(mixed, "mu_intercept", ~ x, list(x = 1), prior_samples = FALSE)
  row <- rows$intercept
  expect_true(all(is.finite(row)))
  condition <- tryCatch(.bt_formula_measure_check(row, "prior_density"), error = identity)
  expect_s3_class(condition, "BayesTools_formula_measure_unavailable")
  expect_identical(condition$reason, "numerical_model_probability_unavailable")
  expect_identical(condition$diagnostics$model_indices, 1:2)
  expect_equal(condition$diagnostics$log_prior_probabilities, c(-400 * log(10), 0), tolerance = 1e-12)
  old <- state
  old$schema_version <- 1L
  expect_match(.bt_formula_state_validate(old), "versioned formula state")
  malformed <- state
  malformed$models[[1L]]$prior_log_probability <- -10
  expect_error(.bt_formula_state_validate(malformed), "ownership")
})

test_that("equal compiled point contribution laws do not require representable model weights", {
  fit <- .formula_state_test_fit(multiplier = NULL, extra_priors = list(),
    values = cbind(mu_intercept = c(5, 5), mu_x = c(2, 2)))
  models <- list(list(fit = fit, marglik = bridgesampling_object(0), prior_weights = 1e-300),
    list(fit = fit, marglik = bridgesampling_object(0), prior_weights = 1e100))
  mixed <- mix_posteriors(models, c("mu_intercept", "mu_x"), list(c(FALSE, FALSE), c(FALSE, FALSE)), seed = 47, n_samples = 20)
  row <- marginal_posterior(mixed, "mu_intercept", ~ x, list(x = 1), prior_samples = TRUE)$intercept
  expect_true(all(as.numeric(row) == 7))
  expect_identical(prior_density_ordinate(posterior_metadata(row, "prior_density"), 7)$behavior, "point_mass")
  expect_identical(posterior_metadata(row, "atoms")$mass, 1)
})

test_that("positive posterior models without selected rows keep their atoms", {

  fit1 <- .formula_state_test_fit()
  fit2 <- .formula_state_test_fit(extra_priors = list(sigma = prior("point", list(0))),
    values = cbind(mu_intercept = c(5, 5), mu_x = c(2, 2), sigma = c(0, 0)))
  model_list <- list(list(fit = fit1, marglik = bridgesampling_object(0), prior_weights = .95),
    list(fit = fit2, marglik = bridgesampling_object(0), prior_weights = .05))
  mixed <- mix_posteriors(model_list, c("mu_intercept", "mu_x"),
    list(mu_intercept = c(FALSE, FALSE), mu_x = c(FALSE, FALSE)), seed = 73, n_samples = 2)
  state <- .bt_meta_get(mixed, "formula_state")
  expect_equal(state$posterior_model_probabilities, c(.95, .05), tolerance = 1e-15)
  expect_identical(state$model, c(1L, 1L))
  row <- marginal_posterior(mixed, "mu_intercept", ~ x, list(x = 1), prior_samples = TRUE)$intercept
  expect_identical(unname(.posterior_atoms_get(row)$locations[1L, 1L]), 5)
  expect_equal(.posterior_atoms_get(row)$mass, .05, tolerance = 1e-15)
  expect_length(.posterior_components_get(row)$supports, 2L)
})

test_that("heterogeneous model contributions retain foreign NA holes and leaf laws", {

  fit1 <- .formula_state_test_fit()
  fit2 <- .formula_state_test_fit(multiplier = -3, extra_priors = list(),
    values = cbind(mu_intercept = c(5, 5), mu_x = c(2, 2)))
  mixed <- mix_posteriors(list(list(fit = fit1, marglik = bridgesampling_object(0), prior_weights = .6),
    list(fit = fit2, marglik = bridgesampling_object(0), prior_weights = .4)),
    c("mu_intercept", "mu_x"), list(c(FALSE, FALSE), c(FALSE, FALSE)), seed = 74, n_samples = 10)
  state <- .bt_meta_get(mixed, "formula_state")
  expect_true(all(is.na(state$values[state$model == 2L, "sigma"])))
  row <- marginal_posterior(mixed, "mu_intercept", ~ x, list(x = 1), prior_samples = TRUE)$intercept
  expect_true(all(as.numeric(row)[state$model == 2L] == -1))
  expect_equal(.posterior_atoms_get(row)$mass, .4, tolerance = 1e-15)
  law <- posterior_metadata(row, "prior_density")
  region <- list(intervals = cbind(-Inf, 7), indicator = function(x) x <= 7)
  probability <- .prior_linear_density_region_probability(law, region)
  expect_equal(as.numeric(probability), .6 * stats::pnorm(1) + .4, tolerance = 1e-12)
})

test_that("conditioned gate evidence uses original eligible rows", {

  sigma <- prior_mixture(list(prior("point", list(0)),
    prior("point", list(2)), prior("normal", list(0, 1), truncation = list(lower = 0))),
    is_null = c(TRUE, FALSE, FALSE))
  fit <- .formula_state_test_fit(extra_priors = list(sigma = sigma),
    values = cbind(mu_intercept = rep(5, 6), mu_x = rep(2, 6),
      sigma = c(0, 0, 2, 2, 2, 4), sigma_indicator = c(1, 1, 2, 2, 2, 3)))
  mixed <- as_mixed_posteriors(fit, c("mu_intercept", "mu_x", "sigma"), conditional = "sigma", apply_modifiers = FALSE)
  selected <- mixed[c("mu_intercept", "mu_x")]
  state <- .bt_meta_get(selected, "formula_state")
  expect_identical(state$draw_index, 3:6)
  expect_identical(state$models[[1L]]$eligible_n, 4L)
  row <- marginal_posterior(selected, "mu_intercept", ~ x, list(x = 1), prior_samples = TRUE)$intercept
  expect_identical(unname(.posterior_atoms_get(row)$locations[1L, 1L]), 9)
  expect_identical(.posterior_atoms_get(row)$mass, .75)
  expect_identical(posterior_metadata(row, "prior_density")$points$p, .5)
})

test_that("old contexts and incomplete fitted owners require refitting", {

  fit <- .formula_state_test_fit()
  context <- .prior_density_context(attr(fit, "prior_list"), c("mu_intercept", "mu_x"), attr(fit, "formula_scale"))
  old <- context
  old$schema_version <- NULL
  expect_error(.prior_density_from_context(old, c(mu_x = 1)), class = "BayesTools_refit_required")
  old <- context
  old$transforms$mu$descriptor$schema_version <- 2L
  expect_error(.prior_density_from_context(old, c(mu_x = 1)), class = "BayesTools_refit_required")
  design <- attr(fit, "formula_design")
  attr(design$mu$formula_scale, "unscale_design")$complete <- FALSE
  attr(fit, "formula_design") <- design
  expect_error(JAGS_formula_coefficient_transform(fit, "mu"), class = "BayesTools_refit_required")
})

test_that("declared point siblings reduce mixed recipes without pseudo priors", {

  fit <- .formula_state_test_fit()
  law <- JAGS_formula_prior_density(fit, "mu", weights = c(mu_intercept = 1, mu_x = 20))
  expect_equal(prior_density_ordinate(law, 9)$log_density, stats::dnorm(9, 9, 4, log = TRUE), tolerance = 1e-12)
  context <- .prior_density_context(attr(fit, "prior_list"), c("mu_intercept", "mu_x"), attr(fit, "formula_scale"))
  shared <- .prior_density_from_context(context, c(mu_intercept = 1, mu_x = 20))
  expect_equal(prior_density_ordinate(shared, 9)$log_density, stats::dnorm(9, 9, 4, log = TRUE), tolerance = 1e-12)
})

test_that("ordered projections distinguish raw and compiled contribution spaces", {

  data <- expand.grid(f = ordered(c("early", "middle", "late"),
    levels = c("early", "middle", "late")), x = c(10, 20, 30))
  ordered <- prior_ordered(prior("point", list(1)))
  attr(ordered, "multiply_by") <- 2
  slope <- prior("point", list(2))
  attr(slope, "multiply_by") <- "sigma"
  compiled <- JAGS_formula(~ f + x, "mu", data,
    list(intercept = prior("point", list(5)), f = ordered, x = slope), formula_scale = TRUE)
  prior <- compiled$prior_list$mu_f
  set.seed(177)
  draws <- .prior_ordered_draws(prior, 2L)
  coefficients <- draws$coefficients
  colnames(coefficients) <- .JAGS_prior_factor_names("mu_f", prior)
  sources <- .prior_ordered_total_samples(draws, "mu_f")
  spec <- .bt_ordered_spec("mu_f", prior)
  for(record in .prior_ordered_dirichlet_records(prior)){
    gamma <- draws$allocation_samples[[record$key]] * seq_len(2L)
    colnames(gamma) <- spec$allocations[[record$key]]$gamma_coordinates
    sources <- cbind(sources, gamma)
  }
  values <- cbind(mu_intercept = c(5, 5), mu_x = c(2, 2), sigma = c(3, 3), coefficients, sources)
  fit <- .parameter_catalog_test_fit(coda::mcmc.list(coda::mcmc(values)),
    c(compiled$prior_list, list(sigma = prior("point", list(3)))), list(mu = compiled$formula_design),
    list(mu = compiled$formula_scale))
  raw <- as_mixed_posteriors(fit, c("mu_intercept", "mu_f", "mu_x", "sigma"), apply_modifiers = FALSE)
  weights <- c(mu_intercept = 0, `mu_f[1]` = 1, `mu_f[2]` = 1, mu_x = 0)
  coefficient <- .bt_ordered_formula_projections(raw, matrix(weights, 1L,
    dimnames = list(NULL, names(weights))), weight_space = "coefficient")
  expect_equal(coefficient[[1L]]$values, c(1, 1), tolerance = 1e-14)
  weights <- c(mu_intercept = 1, `mu_f[1]` = 1, `mu_f[2]` = 1, mu_x = 1)
  contribution <- .bt_ordered_formula_projections(raw, matrix(weights, 1L,
    dimnames = list(NULL, names(weights))), weight_space = "formula_contribution")
  expect_equal(contribution[[1L]]$values, c(13, 13), tolerance = 1e-14)
  at_x <- compiled$formula_scale$mu_x$mean + compiled$formula_scale$mu_x$sd
  for(original in c(FALSE, TRUE)){
    mixed <- as_mixed_posteriors(fit, c("mu_intercept", "mu_f", "mu_x"), transform_scaled = original)
    row <- marginal_posterior(mixed, "mu_intercept", ~ f + x,
      list(f = "late", x = if(original) at_x else 1), prior_samples = TRUE)$intercept
    expect_equal(as.numeric(row), c(13, 13), tolerance = 1e-14)
  }
})
test_that("ordered contribution replay declines lost finite multiplier folds", {

  data <- expand.grid(f = ordered(c("early", "middle", "late"), levels = c("early", "middle", "late")), x = c(10, 20, 30))
  for(multiplier in list(1e-200, "sigma", 0)){
    ordered <- prior_ordered(prior("point", list(1e200)))
    attr(ordered, "multiply_by") <- multiplier
    compiled <- JAGS_formula(~ f + x, "mu", data,
      list(intercept = prior("point", list(0)), f = ordered, x = prior("point", list(0))), formula_scale = TRUE)
    prior <- compiled$prior_list$mu_f
    set.seed(177)
    draws <- .prior_ordered_draws(prior, 2L)
    coefficients <- draws$coefficients
    colnames(coefficients) <- .JAGS_prior_factor_names("mu_f", prior)
    sources <- .prior_ordered_total_samples(draws, "mu_f")
    spec <- .bt_ordered_spec("mu_f", prior)
    for(record in .prior_ordered_dirichlet_records(prior)){
      gamma <- draws$allocation_samples[[record$key]] * seq_len(2L)
      colnames(gamma) <- spec$allocations[[record$key]]$gamma_coordinates
      sources <- cbind(sources, gamma)
    }
    values <- cbind(mu_intercept = c(0, 0), mu_x = c(0, 0), sigma = rep(1e-200, 2L), coefficients, sources)
    fit <- .parameter_catalog_test_fit(coda::mcmc.list(coda::mcmc(values)),
      c(compiled$prior_list, list(sigma = prior("point", list(1e-200)))), list(mu = compiled$formula_design), list(mu = compiled$formula_scale))
    mixed <- as_mixed_posteriors(fit, c("mu_intercept", "mu_f", "mu_x", "sigma"), apply_modifiers = FALSE)
    weights <- c(mu_intercept = 0, `mu_f[1]` = 1e-200, `mu_f[2]` = 1e-200, mu_x = 0)
    actual <- sum(coefficients[1L, ] * if(identical(multiplier, 0)) 0 else 1e-200) * 1e-200
    if(identical(multiplier, 0)) expect_identical(actual, 0) else expect_equal(actual / 1e-200, 1, tolerance = 1e-14)
    replay <- .bt_ordered_formula_projections(mixed, matrix(weights, 1L, dimnames = list(NULL, names(weights))), weight_space = "formula_contribution")
    if(identical(multiplier, 0)){
      expect_identical(replay[[1L]]$values, c(0, 0))
    }else{
      expect_null(replay)
    }
  }
})

test_that("logged formula levels retain scalar Gaussian laws and conservative joint refusal", {

  fit <- .formula_state_test_fit(multiplier = NULL, mean = 0, sd = 1,
    intercept = prior("lognormal", list(.3, .5)), slope = prior("normal", list(0, .4)),
    extra_priors = list(), log_intercept = TRUE,
    values = cbind(mu_intercept = exp(c(.2, .4)), mu_x = c(-.1, .2)))
  for(original in c(FALSE, TRUE)){
    mixed <- as_mixed_posteriors(fit, c("mu_intercept", "mu_x"), transform_scaled = original)
    levels <- marginal_posterior(mixed, "mu_x", ~ 1 + x, prior_samples = TRUE)
    expect_length(levels, 3L)
    for(i in seq_along(levels)){
      expect_identical(.bt_meta_get(levels[[i]], "joint_prior_transformation"), "log_intercept")
      expect_equal(as.numeric(levels[[i]]), c(.2, .4) + c(-1, 0, 1)[i] * c(-.1, .2), tolerance = 1e-14)
      expect_equal(prior_density_ordinate(posterior_metadata(levels[[i]], "prior_density"), .3)$log_density,
        stats::dnorm(.3, .3, sqrt(.5^2 + (c(-1, 0, 1)[i] * .4)^2), log = TRUE), tolerance = 1e-12)
    }
    expect_equal(as.numeric(levels[[1L]]) + as.numeric(levels[[3L]]), 2 * c(.2, .4), tolerance = 1e-14)
    expect_error(.hypothesis_level_linear_weights(levels[[1L]]), "Joint prior information is unavailable", fixed = TRUE)
    expect_error(.hypothesis_level_linear_weights(levels[[3L]]), "Joint prior information is unavailable", fixed = TRUE)
  }
})

# Fitted-scale requests on fits whose original-scale map is unavailable
# (`~ g:x` with a scaled `x` has no original-scale coefficients; the block of
# `diag(1 + g:h + g:x | id)` has no identified original-scale SDs): they build
# no original-scale map, and give what the same model fitted to the
# hand-standardized predictor without `formula_scale` gives. Original-scale
# requests still refuse.
.fitted_scale_data <- function(){

  data.frame(x = seq(2, 9, length.out = 16L), g = factor(rep(c("a", "b", "c", "d"), 4L)),
    h = factor(rep(c("u", "v"), each = 8L)), id = factor(rep(1:4, each = 4L)))
}

# A prior-draw fit of 'formula' with `x` standardized by 'formula_scale', and
# its twin compiled on the hand-standardized predictor without it, sharing the
# draws.
.fitted_scale_twins <- function(formula, priors, prior_random = NULL, draws = NULL){

  data <- .fitted_scale_data()
  standardized <- data
  standardized$x <- (data$x - mean(data$x)) / stats::sd(data$x)
  compile <- function(data, formula_scale) suppressMessages(JAGS_formula(formula, "mu", data, priors,
    formula_scale = formula_scale, prior_random = prior_random), classes = "BayesTools_formula_reference_zero")
  scaled <- compile(data, list(x = TRUE))
  unscaled <- compile(standardized, NULL)
  if(is.null(draws)) draws <- .generate_prior_sample_matrix(scaled$prior_list, 40L, seed = 148)
  fit_of <- function(compiled, formula_scale) .parameter_catalog_test_fit(coda::mcmc.list(coda::mcmc(draws)),
    compiled$prior_list, list(mu = compiled$formula_design), formula_scale)
  list(fit = fit_of(scaled, list(mu = scaled$formula_scale)), twin = fit_of(unscaled, NULL), draws = draws,
    data = data)
}

.fitted_scale_values <- function(x){

  attributes(x) <- attributes(x)[intersect(names(attributes(x)), c("names", "dim", "row.names"))]
  x
}

.fitted_scale_mix <- function(fit, parameters){

  models <- models_inference(list(
    list(fit = fit, marglik = bridgesampling_object(0), prior_weights = 1),
    list(fit = fit, marglik = bridgesampling_object(-1), prior_weights = 1)))
  mix_posteriors(models, parameters, stats::setNames(rep(list(c(FALSE, FALSE)), length(parameters)), parameters),
    seed = 148, n_samples = 60L)
}

test_that("fitted-scale requests need no original-scale map of the formula", {

  setup <- .fitted_scale_twins(~ g:x, list(intercept = prior("normal", list(0, 1)),
    "g:x" = prior_factor("normal", list(0, 1), contrast = "treatment")))
  fit <- setup$fit
  twin <- setup$twin
  B <- setup$draws
  parameters <- c("mu_intercept", "mu_g__xXx__x")
  refusal <- expect_error(transform_scale_samples(fit), class = "BayesTools_formula_transform_unavailable")
  expect_identical(refusal$reason, "original_scale_not_representable")

  # the draws are the fitted coefficients
  mixed <- as_mixed_posteriors(fit, parameters)
  expect_identical(as.numeric(mixed$mu_intercept), unname(B[, "mu_intercept"]))
  expect_identical(unname(.fitted_scale_values(mixed$mu_g__xXx__x)),
    unname(B[, grep("^mu_g__xXx__x", colnames(B)), drop = FALSE]))
  twin_mixed <- as_mixed_posteriors(twin, parameters)
  expect_identical(.fitted_scale_values(ensemble_estimates_table(mixed, parameters)),
    .fitted_scale_values(ensemble_estimates_table(twin_mixed, parameters)))
  levels <- marginal_posterior(mixed, "mu_g__xXx__x", ~ g:x, prior_samples = TRUE)
  twin_levels <- marginal_posterior(twin_mixed, "mu_g__xXx__x", ~ g:x, prior_samples = TRUE)
  expect_gt(length(levels), 0L)
  for(level in names(levels)){
    expect_identical(as.numeric(levels[[level]]), as.numeric(twin_levels[[level]]))
    expect_identical(prior_density_ordinate(posterior_metadata(levels[[level]], "prior_density"), .5),
      prior_density_ordinate(posterior_metadata(twin_levels[[level]], "prior_density"), .5))
  }
  # the hypothesis engine on the fit
  for(hypothesis in c("intercept > 0", "intercept = 0")){
    expect_identical(.fitted_scale_values(hypothesis_BF_model(fit, hypothesis, namespace = "mu", seed = 1)),
      .fitted_scale_values(hypothesis_BF_model(twin, hypothesis, namespace = "mu", seed = 1)))
    expect_identical(.fitted_scale_values(hypothesis_BF(fit, hypothesis, namespace = "mu", seed = 1)),
      .fitted_scale_values(hypothesis_BF(twin, hypothesis, namespace = "mu", seed = 1)))
  }
  expect_identical(.fitted_scale_values(hypothesis_quantities(fit)),
    .fitted_scale_values(hypothesis_quantities(twin)))
  # model-averaged draws of several fits
  mix <- .fitted_scale_mix(fit, parameters)
  expect_identical(.fitted_scale_values(ensemble_estimates_table(mix, parameters)),
    .fitted_scale_values(ensemble_estimates_table(.fitted_scale_mix(twin, parameters), parameters)))

  # original-scale requests, also on the fitted-scale draws, refuse
  for(request in list(
    function() as_mixed_posteriors(fit, parameters, transform_scaled = TRUE),
    function() hypothesis_BF_model(fit, "intercept > 0", namespace = "mu", transform_scaled = TRUE, seed = 1),
    function() hypothesis_quantities(fit, transform_scaled = TRUE),
    function() ensemble_estimates_table(mixed, parameters, transform_scaled = TRUE,
      formula_scale = attr(fit, "formula_scale")),
    function() ensemble_estimates_table(mix, parameters, transform_scaled = TRUE,
      formula_scale = attr(fit, "formula_scale"))
  )){
    refusal <- expect_error(request(), class = "BayesTools_formula_transform_unavailable")
    expect_identical(refusal$reason, "original_scale_not_representable")
  }
})

test_that("fitted-scale requests need no original-scale map of a random-effect block", {

  formula <- R_coded(~ x + diag(1 + g:h + g:x | id))
  priors <- list(intercept = prior("normal", list(0, 1)), x = prior("normal", list(0, 1)))
  block <- prior_random(id = random_block(sd = prior("normal", list(0, 1), list(0, Inf))))
  sd_names <- unique(JAGS_formula(formula, "mu", .fitted_scale_data(), priors, formula_scale = list(x = TRUE),
    prior_random = block)$formula_design$random_effects[[1L]]$sd_parameter_names)
  set.seed(148)
  draws <- cbind(mu_intercept = stats::rnorm(40L), mu_x = stats::rnorm(40L),
    matrix(abs(stats::rnorm(40L * length(sd_names))), 40L, dimnames = list(NULL, sd_names)))
  setup <- .fitted_scale_twins(formula, priors, prior_random = block, draws = draws)
  fit <- setup$fit
  twin <- setup$twin
  refusal <- expect_error(transform_scale_samples(fit), class = "BayesTools_formula_transform_unavailable")
  expect_identical(refusal$reason, "original_scale_not_identified")

  parameters <- names(attr(fit, "prior_list"))
  mixed <- as_mixed_posteriors(fit, parameters)
  # (the rows of the scaled fit name the grouping factor of the block)
  expect_identical(unname(as.matrix(ensemble_estimates_table(mixed, parameters))),
    unname(as.matrix(ensemble_estimates_table(as_mixed_posteriors(twin, parameters), parameters))))
  expect_identical(.fitted_scale_values(hypothesis_BF_model(fit, "intercept > 0", namespace = "mu", seed = 1)),
    .fitted_scale_values(hypothesis_BF_model(twin, "intercept > 0", namespace = "mu", seed = 1)))
  expect_identical(.fitted_scale_values(hypothesis_quantities(fit)),
    .fitted_scale_values(hypothesis_quantities(twin)))
  refusal <- expect_error(hypothesis_quantities(fit, transform_scaled = TRUE),
    class = "BayesTools_formula_transform_unavailable")
  expect_identical(refusal$reason, "original_scale_not_identified")
})

test_that("the fitted-scale formula state is the original-scale state without the map", {

  setup <- .fitted_scale_twins(~ x + g, list(intercept = prior("normal", list(0, 1)),
    x = prior_spike_and_slab(prior("normal", list(0, 1)), prior_inclusion = prior("beta", list(1, 1))),
    g = prior_factor("normal", list(0, 1), contrast = "treatment")))
  fit <- setup$fit
  B <- setup$draws
  m <- mean(setup$data$x)
  s <- stats::sd(setup$data$x)
  parameters <- names(attr(fit, "prior_list"))
  # a fitted-scale request builds no original-scale map
  local({
    testthat::local_mocked_bindings(
      .bt_formula_coefficient_transform = function(...) stop("An original-scale map was built."),
      .build_unscale_matrix = function(...) stop("An original-scale map was built."),
      .package = "BayesTools")
    expect_no_error(as_mixed_posteriors(fit, parameters))
    expect_no_error(as_mixed_posteriors(fit, "mu_intercept"))
    expect_no_error(.fitted_scale_mix(fit, c("mu_intercept", "mu_g")))
  })
  # the intercept alone requires the gated slope its original-scale value
  # reads, with its gate, as on the original scale
  fitted <- as_mixed_posteriors(fit, "mu_intercept")
  state <- .bt_formula_state_get(fitted)
  expect_identical(state, .bt_formula_state_get(as_mixed_posteriors(fit, "mu_intercept", transform_scaled = TRUE)))
  expect_identical(state$models[[1L]]$required, c("mu_intercept", "mu_x", "mu_x_indicator"))
  expect_identical(names(state$models[[1L]]$prior_list), c("mu_intercept", "mu_x"))
  expect_identical(colnames(state$values), state$models[[1L]]$required)
  original <- ensemble_estimates_table(fitted, "mu_intercept", transform_scaled = TRUE,
    formula_scale = attr(fit, "formula_scale"))
  expect_identical(.fitted_scale_values(original), .fitted_scale_values(ensemble_estimates_table(
    as_mixed_posteriors(fit, "mu_intercept", transform_scaled = TRUE), "mu_intercept")))
  expect_equal(original[1L, "Mean"], mean(B[, "mu_intercept"] - B[, "mu_x"] * m / s), tolerance = 1e-12)
})

test_that("a formula without an original-scale map defers the replay of an unrequested ordered term", {

  data <- .fitted_scale_data()
  data$f <- ordered(rep(c("lo", "mid", "hi"), length.out = nrow(data)), levels = c("lo", "mid", "hi"))
  priors <- list(intercept = prior("normal", list(0, 1)), f = prior_ordered(prior("normal", list(0, 1))),
    "g:x" = prior_factor("normal", list(0, 1), contrast = "treatment"))
  compiled <- suppressMessages(JAGS_formula(~ f + g:x, "mu", data, priors, formula_scale = list(x = TRUE)),
    classes = "BayesTools_formula_reference_zero")
  draws <- .generate_prior_sample_matrix(compiled$prior_list, 20L, seed = 148)
  allocation <- .bt_ordered_spec("mu_f", compiled$prior_list$mu_f)$allocations[[1L]]$coordinates
  draws[1L, allocation] <- c(2, -1)
  fit <- .parameter_catalog_test_fit(coda::mcmc.list(coda::mcmc(draws)), compiled$prior_list,
    list(mu = compiled$formula_design), list(mu = compiled$formula_scale))
  expect_error(transform_scale_samples(fit), class = "BayesTools_formula_transform_unavailable")

  # the intercept does not involve the term: the term's primitives are kept unreplayed
  mixed <- as_mixed_posteriors(fit, "mu_intercept")
  expect_identical(as.numeric(mixed$mu_intercept), unname(draws[, "mu_intercept"]))
  state <- .bt_formula_state_get(mixed)
  record <- state$models[[1L]]
  expect_identical(record$required, "mu_intercept")
  expect_identical(record$deferred_ordered, list(mu = "mu_f"))
  expect_identical(as.vector(state$values[, allocation]), as.vector(draws[, allocation]))
  # a later original-scale request replays and validates the term where its map reads it
  scale <- record$formula_scale
  scale$mu$mu_x$mean <- 0
  expect_identical(.bt_formula_state_replay_deferred(state$values, record, scale, "mu_intercept"), state$values)
  expect_error(.bt_formula_state_replay_deferred(state$values, record, scale, "mu_f[1]"),
    class = "BayesTools_ordered_invalid_state")
  # an empty scale entry keeps the formula on the fitted scale, and a request
  # without a coefficient of the formula reads none of its terms: neither
  # builds the formula's map (unavailable here), so a table of another formula
  # is not stopped by it
  unscaled <- attr(fit, "formula_scale")
  unscaled$mu <- list()
  expect_identical(.bt_formula_state_replay_deferred(state$values, record, unscaled, "mu_intercept"), state$values)
  expect_identical(.bt_formula_state_replay_deferred(state$values, record, attr(fit, "formula_scale"), "nu_intercept"),
    state$values)
  # on the fitted scale, the map itself is unavailable
  refusal <- expect_error(ensemble_estimates_table(mixed, "mu_intercept", transform_scaled = TRUE,
    formula_scale = attr(fit, "formula_scale")), class = "BayesTools_formula_transform_unavailable")
  expect_identical(refusal$reason, "original_scale_not_representable")
})
