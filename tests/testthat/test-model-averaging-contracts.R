skip_if_not_test_profile("unit")

# ============================================================================ #
# TEST FILE: Model-averaging contracts
# ============================================================================ #
#
# PURPOSE:
#   Model probabilities and their ownership under extreme weights, event conditioning,
#   carrier integration, and compatibility guards of model averaging.
# ============================================================================ #

test_that("bias posterior masks use their declared event family", {
  priors <- list(bias = prior_PET("normal", list(0, 1)))
  draws <- matrix(c(1, 2), 2L, dimnames = list(NULL, "bias_indicator"))
  expect_identical(.condition_event_label_posterior_mask(priors, draws, "bias"), c(TRUE, TRUE))
  expect_identical(.condition_event_label_posterior_mask(list(bias = prior_none()), draws, "bias"), c(FALSE, FALSE))
  p <- prior_mixture(list(prior_none(), priors$bias), is_null = c(TRUE, FALSE))
  for(rule in c("AND", "OR")){
    event <- .condition_event(list(bias = p), c("bias", "PET"), rule)
    expect_identical(.condition_event_posterior_mask(event, list(bias = p), draws), c(FALSE, TRUE))
  }
  expect_identical(.condition_event_label_posterior_mask(priors, draws, "PET"), c(TRUE, TRUE))
  expect_identical(.condition_event_label_posterior_mask(priors, draws, "PEESE"), c(FALSE, FALSE))
  expect_warning(
    mask <- .condition_event_label_posterior_mask(list(bias = prior("normal", list(0, 1))), draws, "bias"),
    paste0("The parameter 'bias' is not a conditional parameter. ",
           "All samples are assumed to come from the conditional posterior distribution."),
    fixed = TRUE
  )
  expect_identical(mask, c(TRUE, TRUE))
})

test_that("within-fit branch event logs preserve extreme finite raw weights", {
  cases <- list(maximum = rep(.Machine$double.xmax, 2L), tiny = c(1e200, 1e-200), ordinary = c(1, 1))
  for(w in cases){
    p <- prior_mixture(list(prior("point", list(0), prior_weights = w[1L]),
      prior("normal", list(0, 1), prior_weights = w[2L])), is_null = c(TRUE, FALSE))
    original <- p
    event <- .condition_event(list(theta = p), "theta", "AND")
    result <- .condition_event_model_options(list(theta = p), event)
    reference <- log(w[2L]) - max(log(w)) - log(sum(exp(log(w) - max(log(w)))))
    expect_equal(result$log_event_probability, reference, tolerance = 1e-12)
    expect_equal(result$event_probability, exp(reference), tolerance = 1e-15)
    expect_length(result$prior_lists, 1L)
    expect_identical(unname(result$weights), 1)
    expect_identical(unname(result$log_weights), 0)
    .model_probability_validate(result$weights, result$log_weights, result$model_probability_declaration, normalized = TRUE)
    context <- .prior_density_conditional_context(list(theta = p), "theta", "theta")
    expect_identical(context$model_weights, 1)
    expect_identical(p, original)
    options <- .prior_density_condition_component(p)
    expect_true(is.finite(options[[2L]]$log_probability))
    bias <- prior_mixture(list(prior_PET("normal", list(0, 1), prior_weights = w[1L]),
      prior_PEESE("normal", list(0, 1), prior_weights = w[2L])))
    bias_result <- .condition_event_model_options(list(bias = bias), .condition_event(list(bias = bias), "PEESE", "AND"))
    expect_equal(bias_result$log_event_probability, reference, tolerance = 1e-12)
    expect_identical(bias_result$weights, 1)
  }
  rare <- prior_spike_and_slab(prior("normal", list(0, 1)), prior("point", list(1e-200)))
  result <- .condition_event_model_options(list(a = rare, b = rare), .condition_event(list(a = rare, b = rare), c("a", "b"), "AND"))
  expect_equal(result$log_event_probability, 2 * log(1e-200), tolerance = 1e-12)
  expect_identical(result$weights, 1)
  expect_identical(result$event_probability, 0)
  zero <- prior_spike_and_slab(prior("normal", list(0, 1)), prior("point", list(0)))
  result <- .condition_event_model_options(list(theta = zero), .condition_event(list(theta = zero), "theta", "AND"))
  expect_identical(result$log_event_probability, -Inf)
  expect_length(result$prior_lists, 0L)
})

test_that("declared positive option products survive event underflow", {
  priors <- list(a = prior_spike_and_slab(prior("normal", list(0, 1)), prior("point", list(1e-200))),
    b = prior_spike_and_slab(prior("normal", list(0, 1)), prior("point", list(1e-200))))
  event <- .condition_event(priors, c("a", "b"), "AND")
  options <- .condition_event_model_options(priors, event)
  expect_length(options$prior_lists, 1L)
  expect_identical(options$weights, 1)
  expect_identical(options$event_probability, 0)
  expect_equal(options$log_event_probability, 2 * log(1e-200), tolerance = 1e-12)
  expect_identical(options$log_weights, 0)
  context <- .prior_density_conditional_context(priors, c("a", "b"), c("a", "b"))
  expect_identical(context$model_weights, 1)
  expect_identical(context$model_log_weights, 0)
})

test_that("exact zero supplied event options stay impossible", {
  priors <- list(a = prior_spike_and_slab(prior("normal", list(0, 1)), prior("point", list(0))),
    b = prior_spike_and_slab(prior("normal", list(0, 1)), prior("point", list(1e-200))))
  options <- .condition_event_model_options(priors, .condition_event(priors, c("a", "b"), "AND"))
  expect_length(options$prior_lists, 0L)
  expect_identical(options$weights, numeric())
  expect_identical(options$event_probability, 0)
  expect_identical(options$log_event_probability, -Inf)
})

test_that("model-averaging compatibility guards report metadata mismatches", {

  fake_fit <- structure(list(), class = "null_model")

  simple_a <- prior("normal", list(0, 1))
  simple_b <- prior("normal", list(0, 1))
  attr(simple_b, "interaction") <- TRUE
  attr(simple_b, "interaction_terms") <- c("x", "y")

  expect_error(
    .mix_posteriors.simple(
      fits = list(fake_fit, fake_fit),
      priors = list(simple_a, simple_b),
      parameter = "theta",
      post_probs = c(0.5, 0.5),
      seed = 1,
      n_samples = 10
    ),
    "non-matching prior factor type specifications",
    fixed = TRUE
  )

  factor_a <- prior_factor(
    "normal",
    list(0, 1),
    contrast = "treatment"
  )
  factor_b <- prior_factor(
    "normal",
    list(0, 1),
    contrast = "treatment"
  )
  attr(factor_a, "levels") <- 3
  attr(factor_b, "levels") <- 3
  attr(factor_a, "level_names") <- c("A", "B", "C")
  attr(factor_b, "level_names") <- c("X", "Y", "Z")

  expect_error(
    .mix_posteriors.factor(
      fits = list(fake_fit, fake_fit),
      priors = list(factor_a, factor_b),
      parameter = "fac",
      post_probs = c(0.5, 0.5),
      seed = 1,
      n_samples = 10
    ),
    "non-matching prior factor type specifications",
    fixed = TRUE
  )
})

test_that("bias condition labels treat an expanded prior list as one branch each", {

  prior_list <- list(
    prior_none(),
    prior_PET("normal", list(0, 1)),
    prior_PEESE("normal", list(0, 1))
  )

  values <- BayesTools:::.condition_event_bias_label_values(
    prior_list,
    c("PET", "PEESE")
  )

  expect_equal(nrow(values), 3L)
  expect_equal(as.logical(values[, "PET"]), c(FALSE, TRUE, FALSE))
  expect_equal(as.logical(values[, "PEESE"]), c(FALSE, FALSE, TRUE))

  event <- list(
    conditional = "PET",
    families = list(bias = list(name = "bias", type = "bias", labels = "PET")),
    conditional_rule = "AND"
  )
  conditioned <- BayesTools:::.bias_prior_list_for_condition(prior_list, event)
  expect_equal(
    vapply(conditioned, BayesTools:::.prior_model_weight, numeric(1)),
    c(0, 1, 0)
  )
})

test_that("plot_models overall diamond uses the requested factor column", {

  skip_if_not_installed("ggplot2")

  make_summary <- function(parameter, mean, lo, hi) {
    out <- data.frame(
      Mean = mean,
      "0.025" = lo,
      "0.975" = hi,
      check.names = FALSE
    )
    class(out) <- c("BayesTools_table", "BayesTools_runjags_summary", "data.frame")
    attr(out, "parameters") <- parameter
    out
  }

  samples <- structure(
    cbind(
      `fac[A]` = c(0, 1, 2, 3),
      `fac[B]` = c(10, 20, 30, 40)
    ),
    class = c("mixed_posteriors.factor", "mixed_posteriors"),
    levels = 2,
    orthonormal = FALSE,
    meandif = FALSE,
    prior_list = list(
      prior_factor("normal", list(0, 1), contrast = "treatment")
    )
  )
  colnames(samples) <- c("fac[A]", "fac[B]")

  model <- list(
    fit = structure(list(), prior_list = list(fac = attr(samples, "prior_list")[[1]])),
    fit_summary = rbind(
      make_summary("fac[A]", 1.5, 0, 3),
      make_summary("fac[B]", 25, 10, 40)
    ),
    inference = list(prior_prob = 1, post_prob = 1, inclusion_BF = 1)
  )
  attr(model$fit_summary, "parameters") <- c("fac[A]", "fac[B]")

  plot_a <- BayesTools:::.plot_models.simple(
    models_summary = list(model$fit_summary),
    models_inference = list(model$inference),
    total_inference = structure(list(), is_null = FALSE),
    total_samples = samples,
    prior_list = attr(samples, "prior_list"),
    parameter = "fac[A]",
    par_name = "fac[A]",
    plot_type = "ggplot",
    prior = FALSE,
    conditional = FALSE,
    order = NULL,
    transformation = NULL,
    transformation_arguments = NULL,
    transformation_settings = FALSE
  )
  plot_b <- BayesTools:::.plot_models.simple(
    models_summary = list(model$fit_summary),
    models_inference = list(model$inference),
    total_inference = structure(list(), is_null = FALSE),
    total_samples = samples,
    prior_list = attr(samples, "prior_list"),
    parameter = "fac[B]",
    par_name = "fac[B]",
    plot_type = "ggplot",
    prior = FALSE,
    conditional = FALSE,
    order = NULL,
    transformation = NULL,
    transformation_arguments = NULL,
    transformation_settings = FALSE
  )

  built_a <- ggplot2::ggplot_build(plot_a)
  built_b <- ggplot2::ggplot_build(plot_b)
  overall_a <- built_a$data[[length(built_a$data) - 1L]]
  overall_b <- built_b$data[[length(built_b$data) - 1L]]

  expect_equal(
    sort(unique(overall_a$x)),
    sort(unique(c(
      unname(stats::quantile(samples[, "fac[A]"], .025)),
      mean(samples[, "fac[A]"]),
      unname(stats::quantile(samples[, "fac[A]"], .975))
    ))),
    tolerance = 1e-12
  )
  expect_equal(
    sort(unique(overall_b$x)),
    sort(unique(c(
      unname(stats::quantile(samples[, "fac[B]"], .025)),
      mean(samples[, "fac[B]"]),
      unname(stats::quantile(samples[, "fac[B]"], .975))
    ))),
    tolerance = 1e-12
  )
  expect_false(isTRUE(all.equal(sort(unique(overall_a$x)), sort(unique(overall_b$x)))))
})

test_that("public formatting retains a live carrier's canonical source logs", {
  producer <- hypothesis_BF(c(1, 2, 3), prior("normal", list(0, 1)),
    "a = 356 vs a != 356", parameter = "a", density_method = "normal")
  expect_equal(as.numeric(format_BF(producer$BF, logBF = TRUE)), 710, tolerance = 1e-12)
  inverse <- as.numeric(format_BF(producer$BF, BF01 = TRUE))
  expect_gt(inverse, 0)
  expect_equal(inverse / exp(-710), 1, tolerance = 1e-12)
  logs <- c(overflow = 800, tiny = -800, ordinary = -2, missing = NA_real_)
  diagnostics <- list(list(marker = 1), list(marker = 2), NULL, NULL)
  source_bounds <- c(">", "<", NA_character_, NA_character_)
  for(start_log in c(FALSE, TRUE)) for(start_inverse in c(FALSE, TRUE)){
    carrier <- .format_BF_from_log(logs, start_log, start_inverse,
      bound_operator = source_bounds, diagnostics = diagnostics)
    for(want_log in c(FALSE, TRUE)) for(want_inverse in c(FALSE, TRUE)){
      actual <- format_BF(carrier, want_log, want_inverse)
      expected <- .format_BF_from_log(logs, want_log, want_inverse,
        bound_operator = source_bounds, diagnostics = diagnostics)
      expect_identical(actual, expected)
      expect_identical(names(actual), names(logs))
      expect_identical(.BF_carrier_log(actual), unname(logs))
      expect_identical(attr(actual, "numerical_diagnostics"), diagnostics)
    }
    selected <- carrier[c(3L, 1L, 1L, 4L)]
    actual <- format_BF(selected, logBF = TRUE)
    expect_identical(as.numeric(actual), unname(logs[c(3L, 1L, 1L, 4L)]))
    expect_identical(attr(actual, "numerical_diagnostics"), diagnostics[c(3L, 1L, 1L, 4L)])
  }
  for(value in list(c(0, Inf, NA, 2), unclass(producer$BF))){
    plain <- as.numeric(value)
    expect_identical(as.numeric(format_BF(plain, logBF = TRUE)), log(plain))
  }
  for(invalidated in list(producer$BF + 0, exp(producer$BF), {x <- producer$BF; x[1L] <- 2; x})){
    expect_null(.BF_carrier_log(invalidated))
    expect_identical(as.numeric(format_BF(invalidated, logBF = TRUE)), log(as.numeric(invalidated)))
  }
})

test_that("removing a public linear recipe clears its companion space", {
  x <- c(1, 2, 3)
  posterior_metadata(x, "linear_weights") <- c(a = 1)
  expect_identical(posterior_metadata(x, "linear_weight_space"), "coefficient")
  posterior_metadata(x, "linear_weights") <- NULL
  expect_null(posterior_metadata(x, "linear_weights"))
  expect_null(posterior_metadata(x, "linear_weight_space"))
})

test_that("public linear recipes reject nonfinite weights without mutation", {
  x <- c(1, 2, 3)
  for(value in c(NA_real_, NaN, Inf, -Inf)){
    for(weights in list(c(a = value), matrix(value, 1L, 1L, dimnames = list("target", "a")))){
      original <- serialize(x, NULL)
      condition <- tryCatch({posterior_metadata(x, "linear_weights") <- weights; NULL}, error = identity)
      expect_s3_class(condition, "error")
      if(inherits(condition, "condition")){
        expect_match(conditionMessage(condition), "finite numeric vector or matrix", fixed = TRUE)
        expect_null(conditionCall(condition))
      }
      expect_identical(serialize(x, NULL), original)
    }
  }
  finite <- matrix(c(1, 0, -2, 3), 2L, dimnames = list(c("A", "B"), c("a", "b")))
  posterior_metadata(x, "linear_weights") <- finite
  expect_identical(posterior_metadata(x, "linear_weights"), finite)
})

test_that("list measure refusals emit exactly once at the actual level", {
  good <- structure(seq(-1, 1, length.out = 100L), class = c("marginal_posterior.simple", "marginal_posterior"))
  attr(good, "parameter") <- "theta"
  posterior_metadata(good, "atoms") <- posterior_atom_attribute()
  posterior_metadata(good, "prior_density") <- prior("normal", list(0, 1))
  bad <- good
  posterior_metadata(bad, "measure_unavailable") <- data.frame(column = "theta", measure = "atoms",
    reason = "Declared contribution measure is unavailable", cause = "unsupported_contribution_measure")
  parent <- structure(list(bad = bad, good = good), class = c("marginal_posterior.factor", "marginal_posterior", "list"), parameter = "theta")
  messages <- character()
  actual <- withCallingHandlers(Savage_Dickey_BF(parent, silent = FALSE), warning = function(w){messages <<- c(messages, conditionMessage(w)); invokeRestart("muffleWarning")})
  expect_length(messages, 1L)
  expect_match(messages, "theta[bad]:", fixed = TRUE)
  expect_true(is.na(actual$bad))
  expect_true(is.finite(actual$good))
  expect_s3_class(attr(actual$bad, "numerical_diagnostics"), "BayesTools_formula_measure_unavailable")
  expect_silent(Savage_Dickey_BF(parent, silent = TRUE))
  expect_error(Savage_Dickey_BF(bad, silent = TRUE), class = "BayesTools_formula_measure_unavailable")
})

test_that("validated exact support exclusion precedes a stored grid's span guard", {
  x <- structure(seq(0, 1, length.out = 301L), class = c("marginal_posterior.simple", "marginal_posterior"))
  attr(x, "parameter") <- "theta"
  posterior_metadata(x, "atoms") <- posterior_atom_attribute()
  posterior_metadata(x, "prior_density") <- prior("normal", list(0, 1))
  posterior_metadata(x, "posterior_density") <- posterior_density_attribute(seq(0, 1, length.out = 101L), rep(.5, 101L),
    method = "support-guard", density_method = "qCMDE", support = posterior_support_attribute(c(0, 1)))
  result <- Savage_Dickey_BF(x, -.5, silent = TRUE, density_method = "precomputed")
  expect_identical(as.numeric(result), Inf)
  expect_identical(attr(result, "posterior_density_source"), "exact_support_exclusion")
  expect_true(attr(result, "posterior_density_fallback"))
  expect_match(attr(result, "posterior_density_fallback_warnings"), "Ignoring the precomputed posterior density", fixed = TRUE)
  expect_false(any(grepl("extrapolation", attr(result, "warnings"))))
  posterior_metadata(x, "posterior_density") <- posterior_density_attribute(seq(0, 1, length.out = 101L), rep(.5, 101L),
    method = "unmatched-support", density_method = "qCMDE", support = posterior_support_attribute(c(-1, 1)))
  expect_error(Savage_Dickey_BF(x, -.5, silent = TRUE, density_method = "precomputed"), "does not span", fixed = TRUE)
})

test_that("printing a Bayes factor shows its values and warnings, not its carrier attributes", {

  x <- format_BF_from_log(c(a = 2, b = -1))
  attr(x, "warnings") <- c("first warning", "second warning")
  attr(x, "log_BF") <- c(2, -1)
  attr(x, "orientation") <- "prior/posterior"

  # as the plain vector with a "warnings" attribute that 0.3.0 printed
  released <- c(a = exp(2), b = exp(-1))
  attr(released, "warnings") <- c("first warning", "second warning")
  printed <- utils::capture.output(returned <- print(x))
  expect_identical(printed, utils::capture.output(print(released)))
  expect_identical(returned, x)
  expect_false(any(grepl("canonical_log_BF|producer_values|carrier_|log_BF|orientation|numerical_diagnostics|class", printed)))

  # without warnings only the values are printed
  expect_identical(
    utils::capture.output(print(format_BF_from_log(c(a = 2, b = -1)))),
    utils::capture.output(print(c(a = exp(2), b = exp(-1))))
  )

  # bound operators are part of the value and stay visible
  bounded <- format_BF_from_log(c(a = 2, b = 3), bound_operator = c(">", NA))
  printed_bounded <- utils::capture.output(print(bounded))
  expect_identical(printed_bounded[-(1:2)], c('attr(,"bound_operator")', '[1] ">" NA '))
  expect_identical(utils::capture.output(print(bounded[2])), utils::capture.output(print(c(b = exp(3)))))
})

test_that("printing a bounded Bayes factor keeps its public scale and direction attributes", {

  # as the unbounded result, which 0.3.0 printed with its name, scale and direction;
  # only the value of the bound operator differs
  for(flags in list(list(logBF = TRUE, BF01 = TRUE), list(logBF = FALSE, BF01 = TRUE), list(logBF = TRUE, BF01 = FALSE))){
    unbounded <- do.call(format_BF, c(list(20, inclusion = TRUE), flags))
    bounded   <- do.call(format_BF, c(list(structure(20, bound_operator = ">"), inclusion = TRUE), flags))
    printed_unbounded <- utils::capture.output(print(unbounded))
    printed_bounded   <- utils::capture.output(print(bounded))

    expect_true(all(c('attr(,"name")', 'attr(,"logBF")', 'attr(,"BF01")') %in% printed_bounded))
    expect_identical(printed_bounded[-length(printed_bounded)], printed_unbounded[-length(printed_unbounded)])
    expect_identical(printed_unbounded[length(printed_unbounded)], "[1] NA")
    expect_true(printed_bounded[length(printed_bounded)] %in% c('[1] "<"', '[1] ">"'))
    expect_false(any(grepl("canonical_log_BF|producer_values|carrier_|orientation|numerical_diagnostics|class", printed_bounded)))
  }

  # the printed name identifies the logarithmic exclusion Bayes factor
  printed <- utils::capture.output(print(format_BF(structure(20, bound_operator = ">"), logBF = TRUE, BF01 = TRUE, inclusion = TRUE)))
  expect_true('[1] "log(Exclusion BF)"' %in% printed)
})

test_that("owned structural zero splits agree without subtracting infinities", {
  owned <- function(value, log_value){
    pair <- .model_probability_pair(value, log_value, "prior", "raw")
    .set_prior_model_probability(prior("normal", list(0, 1)), pair$probabilities, pair$logs, pair$declaration)
  }
  result <- .model_probability_split_prior(owned(0, -Inf), owned(0, -Inf), .5)
  expect_identical(.prior_model_weight(result), 0)
  expect_identical(.prior_model_log_weight(result), -Inf)
  expect_identical(attr(result, "model_probability_declaration")$stage, "component")
  finite <- .model_probability_split_prior(owned(1, 0), owned(.5, log(.5)), .5)
  expect_identical(.prior_model_weight(finite), .5)
  expect_identical(.prior_model_log_weight(finite), log(.5))
  for(child in list(owned(1, 0), owned(.25, log(.25)))){
    expect_error(.model_probability_split_prior(owned(0, -Inf), child, .5), "contradicts the requested parent split", fixed = TRUE)
  }
  expect_identical(.prior_model_weight(.model_probability_split_prior(prior("normal", list(0, 1)), prior("normal", list(0, 1)), .5)), .5)
  expect_identical(.prior_model_weight(.model_probability_split_prior(owned(0, -Inf), prior("normal", list(0, 1)), .5)), 0)
  tiny <- prior_spike_and_slab(prior("normal", list(0, 1)), prior("point", list(1e-200)), prior_weights = 1e-200)
  condition <- expect_error(.plot_prior_spike_and_slab_components(tiny), class = "BayesTools_numerical_range_limit")
  expect_s3_class(condition, "BayesTools_numerical_condition")
  expect_identical(condition$operation, "probability split")
  expect_identical(condition$requested_scale, "natural")
  expect_null(conditionCall(condition))
  pair <- .model_probability_pair(1e-200, log(1e-200), "prior", "raw")
  parent <- .set_prior_model_probability(prior("normal", list(0, 1)), pair$probabilities, pair$logs, pair$declaration)
  retained <- .model_probability_split_prior(parent, prior("normal", list(0, 1)), 1e-200)
  expect_identical(.prior_model_weight(retained), 0)
  expect_equal(.prior_model_log_weight(retained), 2 * log(1e-200), tolerance = 1e-12)
})

test_that("plain identical scalar point targets exclude only unrelated zero weights", {
  weights <- c(1e-300, 1e100)
  a <- lapply(weights, function(w) prior("point", list(2), prior_weights = w))
  b <- lapply(weights, function(w) prior("normal", list(0, 1), prior_weights = w))
  context <- .prior_density_model_mixture_context(list(a = a, b = b), c("a", "b"))
  density <- .prior_density_from_context(context, c(a = 1, b = 0))
  expect_identical(density$points, data.frame(x = 2, p = 1))
  expect_null(density$density)
  expect_error(.prior_density_from_context(context, c(a = 1, b = 1)), class = "BayesTools_formula_measure_unavailable")
  unequal <- context; unequal$prior_list$a[[2L]] <- prior("point", list(3), prior_weights = weights[2L])
  expect_error(.prior_density_from_context(unequal, c(a = 1, b = 0)), class = "BayesTools_formula_measure_unavailable")
  multiplier <- context
  for(i in seq_along(a)) attr(multiplier$prior_list$a[[i]], "multiply_by") <- "b"
  expect_error(.prior_density_from_context(multiplier, c(a = 1, b = 0)), class = "BayesTools_formula_measure_unavailable")
  expect_identical(.prior_density_from_context(context, c(a = 0, b = 0))$points, data.frame(x = 0, p = 1))
  compiled <- JAGS_formula(~x, "mu", data.frame(x = c(10, 20, 30)),
    list(intercept = prior("point", list(2)), x = prior("normal", list(0, 1))), formula_scale = TRUE)
  primitive <- .prior_density_context(compiled$prior_list, c("mu_intercept", "mu_x"), list(mu = compiled$formula_scale))
  transformed <- .prior_density_model_mixture_context(list(mu_intercept = a, mu_x = b), c("mu_intercept", "mu_x"))
  transformed$transforms <- primitive$transforms
  expect_error(.prior_density_from_context(transformed, c(mu_intercept = 1, mu_x = 0)), class = "BayesTools_formula_measure_unavailable")
})
source(testthat::test_path("common-functions.R"))

test_that("model probability refit requirements retain exact typed diagnostics", {
  priors <- list(prior("normal", list(0, 1)), prior("point", list(0)))
  context <- .prior_density_model_mixture_context(list(theta = priors), "theta")
  legacy <- context; legacy$schema_version <- 1L
  malformed <- context; malformed$n_grid <- 0
  pair <- .prior_model_probability_pair(priors)
  partially_owned <- priors
  partially_owned[[1L]] <- .set_prior_model_probability(priors[[1L]], pair$probabilities[[1L]],
    pair$logs[[1L]], within(pair$declaration, model_indices <- model_indices[1L]))
  cases <- list(
    list(read = function() .model_probability_validate(.5, log(.5), NULL),
      message = "Model probability ownership is missing or malformed. Recompute or refit with the current BayesTools version."),
    list(read = function() .model_probability_context_validate(malformed),
      message = "The model prior context is incomplete or malformed. Recompute or refit with the current BayesTools version."),
    list(read = function() .model_probability_context_validate(legacy),
      message = "Model prior contexts require current probability ownership. Recompute or refit with the current BayesTools version."),
    list(read = function() .prior_model_probability_pair(partially_owned),
      message = "The model prior distributions have incomplete probability ownership. Recompute or refit with the current BayesTools version.")
  )
  for(case in cases){
    condition <- expect_error(case$read(), case$message, fixed = TRUE, class = "BayesTools_refit_required")
    expect_identical(conditionMessage(condition), case$message)
    expect_null(conditionCall(condition))
  }
})

.model_probability_test_model <- function(prior_object, evidence, weight = 1) {
  values <- if(is.prior.point(prior_object)) rep(prior_object$parameters$location, 20) else seq(-1, 1, length.out = 20)
  values <- cbind(theta = values)
  fit <- structure(list(mcmc = coda::mcmc.list(coda::mcmc(values)), sample = 20,
    monitor = "theta"), class = "BayesTools_fit")
  attr(fit, "prior_list") <- list(theta = prior_object)
  list(fit = attach_test_parameter_map(fit), marglik = bridgesampling_object(evidence), prior_weights = weight)
}

.model_probability_weightfunction_model <- function(prior_object, evidence = 0, weight = 1) {
  omega <- if(prior_object$weights$type == "fixed") prior_object$weights$omega else c(1, .5)
  values <- matrix(rep(omega, each = 20), 20)
  colnames(values) <- paste0("omega[", seq_along(omega), "]")
  if(prior_object$weights$type != "fixed") values[, 2] <- seq(.1, .9, length.out = 20)
  fit <- structure(list(mcmc = coda::mcmc.list(coda::mcmc(values)), sample = 20,
    monitor = colnames(values)), class = "BayesTools_fit")
  attr(fit, "prior_list") <- list(bias = prior_object)
  list(fit = attach_test_parameter_map(fit), marglik = bridgesampling_object(evidence), prior_weights = weight)
}

test_that("joint numerical refusal retains independently declared omega scalars", {
  first <- prior_weightfunction("one-sided", .05, wf_fixed(c(1, .5)))
  second <- prior_weightfunction("one-sided", .1, wf_fixed(c(1, .25)))
  mixed <- mix_posteriors(list(.model_probability_weightfunction_model(first),
    .model_probability_weightfunction_model(second, -1000)), "bias", list(c(FALSE, FALSE)), seed = 47, n_samples = 20)
  atoms <- posterior_metadata(mixed$bias, "atoms")
  expect_s3_class(atoms, "BayesTools_posterior_atoms")
  expect_error(posterior_atoms_free(mixed$bias), class = "BayesTools_formula_measure_unavailable")
  unavailable <- posterior_metadata(mixed$bias, "measure_unavailable")
  reference <- colnames(mixed$bias)[[1L]]
  expect_false(any(unavailable$measure == "atoms" & unavailable$column == reference))
  expect_silent(.bt_formula_measure_check(mixed$bias, "atoms", reference))
  for(i in 1:2){
    reference_plot <- plot_posterior(mixed, "omega", individual = TRUE,
      show_figures = 1L, plot_type = "ggplot")
    expect_type(reference_plot, "list")
    expect_identical(names(reference_plot), reference)
    expect_s3_class(reference_plot[[1L]], "ggplot")
  }
  expect_error(plot_posterior(mixed, "omega", individual = TRUE,
    show_figures = 2L, plot_type = "ggplot"), class = "BayesTools_formula_measure_unavailable")
  expect_error(.bt_formula_measure_check(mixed$bias, "atoms", colnames(mixed$bias)[[2L]]),
    class = "BayesTools_formula_measure_unavailable")
  plot <- tryCatch(.plot_data_samples.weightparameter(list(omega = mixed$bias), 1L, 128L), error = identity)
  expect_false(inherits(plot, "condition"))
  if(!inherits(plot, "condition")){
    expect_equal(plot$points1$x, 1, tolerance = 0)
    expect_equal(plot$points1$y, 1, tolerance = 0)
    expect_null(plot$density)
  }
  unknown <- tryCatch(.plot_data_samples.weightparameter(list(omega = mixed$bias), 2L, 128L), error = identity)
  expect_s3_class(unknown, "BayesTools_formula_measure_unavailable")
  if(!is.null(atoms)){
    expect_false(atoms$joint_declared)
    expect_s3_class(atoms$joint_unavailable, "BayesTools_formula_measure_unavailable")
    expect_identical(atoms$joint_unavailable$diagnostics$log_posterior_probabilities, c(0, -1000))
    expect_null(conditionCall(atoms$joint_unavailable))
    expect_identical(dim(atoms$locations), c(0L, 3L))
    expect_equal(as.numeric(.posterior_atoms_for_column(atoms, 1L)$locations[, 1L]), 1, tolerance = 0)
    expect_equal(.posterior_atoms_for_column(atoms, 1L)$mass, 1, tolerance = 0)
    expect_null(.posterior_atoms_for_column(atoms, 2L))
    expect_error(.posterior_atoms_get(mixed$bias), class = "BayesTools_formula_measure_unavailable")
    expect_identical(.posterior_atoms_get(mixed$bias, allow_partial = TRUE), atoms)
    expect_no_warning(transformed <- posterior_transform(mixed$bias, "lin", list(a = 2, b = 3)))
    expect_identical(dim(transformed), dim(mixed$bias))
    expect_equal(as.numeric(transformed), 2 + 3 * as.numeric(mixed$bias), tolerance = 0)
    transformed_atoms <- posterior_metadata(transformed, "atoms")
    expect_false(transformed_atoms$joint_declared)
    expect_identical(transformed_atoms$joint_unavailable, atoms$joint_unavailable)
    expect_silent(.bt_formula_measure_check(transformed, "atoms", reference))
    expect_error(.bt_formula_measure_check(transformed, "atoms", colnames(transformed)[[2L]]),
      class = "BayesTools_formula_measure_unavailable")
    expect_equal(as.numeric(.posterior_atoms_for_column(transformed_atoms, 1L)$locations[, 1L]), 5, tolerance = 0)
    expect_error(.posterior_atoms_get(transformed), class = "BayesTools_formula_measure_unavailable")
    design <- matrix(c(2, 0, 0), 1L, dimnames = list("selected", colnames(mixed$bias)))
    scalar <- .posterior_atoms_linear_transform(atoms, design)
    expect_true(scalar$joint_declared)
    expect_equal(as.numeric(scalar$locations[, 1L]), 2, tolerance = 0)
    design[1L, 2L] <- 1
    expect_s3_class(.posterior_atoms_linear_transform(atoms, design), "BayesTools_formula_measure_unavailable")
    simplified <- .simplify_as_mixed_posterior_bias(mixed, "omega")
    expect_false(posterior_metadata(simplified$omega, "atoms")$joint_declared)
    numeric_copy <- as.numeric(mixed$bias[, 1L])
    posterior_metadata(numeric_copy, "atoms") <- atoms
    expect_error(.posterior_atoms_get(numeric_copy), class = "BayesTools_formula_measure_unavailable")
    malformed <- atoms; malformed$joint_declared <- c(FALSE, FALSE)
    expect_error(.posterior_atoms_from_attribute(malformed))
    malformed <- atoms; malformed$marginals <- rep(list(NULL), 3L); names(malformed$marginals) <- colnames(atoms$locations)
    expect_error(.posterior_atoms_from_attribute(malformed), "certified scalar marginals", fixed = TRUE)
  }
  equal <- mix_posteriors(list(.model_probability_weightfunction_model(first),
    .model_probability_weightfunction_model(first, -1000)), "bias", list(c(FALSE, FALSE)), seed = 47, n_samples = 20)
  expect_true(.posterior_atoms_get(equal$bias)$joint_declared)
  expect_equal(.posterior_atoms_get(equal$bias)$mass, 1, tolerance = 0)
})

test_that("posterior support uses declared posterior logs and fixed inclusion boundaries", {
  narrow <- .model_probability_test_model(prior("uniform", list(1, 2)), 0)
  broad <- .model_probability_test_model(prior("uniform", list(-20, 20)), -Inf)
  narrow$fit$mcmc <- coda::mcmc.list(coda::mcmc(cbind(theta = seq(1.1, 1.9, length.out = 20))))
  # Reattach the unchanged declared geometry after replacing this synthetic fixture's draws.
  narrow$fit <- attach_test_parameter_map(narrow$fit)
  for(evidence in c(-Inf, -1000)){
    broad$marglik <- bridgesampling_object(evidence)
    mixed <- mix_posteriors(list(narrow, broad), "theta", list(c(FALSE, FALSE)), seed = 3, n_samples = 20)
    expected <- if(is.infinite(evidence)) c(1, 2) else c(-20, 20)
    expect_identical(posterior_metadata(mixed$theta, "support")$bounds, expected)
    expect_length(attr(mixed$theta, "prior_list"), 2L)
  }
  for(probability in c(0, 1, .5, 1 - 1e-9)){
    p <- prior_spike_and_slab(prior("uniform", list(1, 2)), prior("point", list(probability)))
    support <- .posterior_support_from_prior(p)
    expected <- if(probability == 0) c(0, 0) else if(probability == 1) c(1, 2) else c(0, 2)
    expect_identical(support$bounds, expected)
  }
  first <- narrow; first$prior_weights <- 1e-300
  second <- broad; second$prior_weights <- 1e100; second$marglik <- bridgesampling_object(0)
  mixed <- mix_posteriors(list(first, second), "theta", list(c(FALSE, FALSE)), seed = 3, n_samples = 20)
  context <- .prior_density_model_mixture_context(list(theta = attr(mixed$theta, "prior_list")), "theta")
  expect_identical(context$model_weights[1L], 0)
  expect_true(is.finite(context$model_log_weights[1L]))
  supports <- .posterior_components_supports(context, data.frame(.model = 1:2), c(theta = 1))
  expect_identical(supports[[1L]]$bounds, c(1, 2))
  expect_identical(supports[[2L]]$bounds, c(-20, 20))
})

test_that("a Bernoulli inclusion of probability 0 or 1 gives the support of the one state it allows", {

  slab <- prior("uniform", list(1, 2))
  for(probability in c(0, 1, 0.5)){
    bernoulli <- prior_spike_and_slab(slab, prior("bernoulli", list(probability)))
    point     <- prior_spike_and_slab(slab, prior("point", list(probability)))
    support <- .posterior_support_from_prior(bernoulli)
    linear  <- .posterior_support_group_linear(list(prior = bernoulli, weights = 1))
    expected <- if(probability == 0) c(0, 0) else if(probability == 1) c(1, 2) else c(0, 2)
    expect_identical(support$bounds, expected)
    expect_identical(linear$bounds, expected)
    # an atom at zero only where the spike can occur
    expect_identical(length(support$points) > 0L, probability < 1)
    expect_identical(length(linear$points) > 0L, probability < 1)
    expect_identical(support, .posterior_support_from_prior(point))
    expect_identical(linear, .posterior_support_group_linear(list(prior = point, weights = 1)))
  }
})

test_that("weightfunction null locations are exactly one", {
  wf <- prior_weightfunction("one-sided", .05, wf_fixed(c(1, .5)))
  expect_error(weightfunctions_mapping(list(wf, prior("point", list(1 - 1e-9)))))
  expect_silent(weightfunctions_mapping(list(wf, prior("point", list(1)))))
  expect_silent(weightfunctions_mapping(list(wf, prior_none())))
  expect_false(.is_prior_weightfunction_null(prior("point", list(1 - 1e-9))))
  expect_true(.is_prior_weightfunction_null(prior("point", list(1))))
})

test_that("compiled factor point mixtures retain the declared factor shape", {
  make <- function(location, contrast, levels = c("a", "b", "c")){
    data <- data.frame(f = factor(rep(levels, 2L), levels = levels))
    compiled <- JAGS_formula(~f, "mu", data, list(intercept = prior("point", list(0)),
      f = prior_factor("point", list(location), contrast = contrast)))
    draws <- .generate_prior_sample_matrix(compiled$prior_list, 8L, seed = 17)
    fit <- structure(list(mcmc = coda::mcmc.list(coda::mcmc(draws)), sample = 8L,
      monitor = colnames(draws)), class = "BayesTools_fit")
    attr(fit, "prior_list") <- compiled$prior_list
    attr(fit, "formula_design") <- list(mu = compiled$formula_design)
    list(fit = attach_test_parameter_map(fit), marglik = bridgesampling_object(0), prior_weights = 1)
  }
  for(contrast in c("treatment", "independent")){
    models <- list(make(0, contrast), make(2, contrast))
    mixed <- mix_posteriors(models, "mu_f", list(c(FALSE, FALSE)), seed = 1, n_samples = 20L)
    expect_true(all(mixed$mu_f %in% c(0, 2)))
    expect_identical(attr(mixed$mu_f, "factor_design"), attr(attr(models[[1L]]$fit, "prior_list")$mu_f, "factor_design"))
    atoms <- .posterior_atoms_get(mixed$mu_f)
    expect_true(atoms$joint_declared)
    expect_equal(sort(atoms$mass), c(.5, .5), tolerance = 0)
    levels <- marginal_posterior(mixed, "mu_f", use_formula = FALSE, prior_samples = FALSE)
    expect_identical(names(levels), c("a", "b", "c"))
    if(contrast == "treatment"){
      expect_identical(as.numeric(levels[[1L]]), rep(0, 20L))
      expect_equal(.posterior_atoms_get(levels[[1L]])$mass, 1, tolerance = 0)
    }
    incompatible <- list(models[[1L]], make(2, contrast, c("u", "v", "w")))
    expect_error(mix_posteriors(incompatible, "mu_f", list(c(FALSE, FALSE)), seed = 1, n_samples = 20L))
  }
})

test_that("empty allocated absent sources retain the complete ordered declaration", {
  ordered <- ordered_plot_test_fixture(prior("point", list(4)), allocation = c(.25, .75), levels = c("a", "b", "c"))$fit
  compiled <- JAGS_formula(~1, "mu", data.frame(f = factor(c("a", "b", "c"))), list(intercept = prior("point", list(0))))
  draws <- .generate_prior_sample_matrix(compiled$prior_list, 8L, seed = 17)
  absent <- structure(list(mcmc = coda::mcmc.list(coda::mcmc(draws)), sample = 8L,
    monitor = colnames(draws)), class = "BayesTools_fit")
  attr(absent, "prior_list") <- compiled$prior_list
  attr(absent, "formula_design") <- list(mu = compiled$formula_design)
  absent <- attach_test_parameter_map(absent)
  for(evidence in c(-Inf, -1000)){
    models <- list(list(fit = ordered, marglik = bridgesampling_object(evidence), prior_weights = 1),
      list(fit = absent, marglik = bridgesampling_object(0), prior_weights = 1))
    mixed <- mix_posteriors(models, "mu_f", list(c(FALSE, TRUE)), seed = 1, n_samples = 20L)
    source <- posterior_metadata(mixed$mu_f, "ordered_source")
    expect_identical(dim(source$primitives), c(20L, 0L))
    expect_null(.bt_ordered_source_validate(source))
    expect_identical(source$model, rep(2L, 20L))
    expect_length(source$models, 2L)
    expect_true(is.prior.ordered(source$models[[1L]]$prior))
    expect_identical(source$model_log_probabilities[1L], evidence)
    expect_true(all(as.numeric(mixed$mu_f) == 0))
    if(is.finite(evidence)) expect_error(posterior_atoms_free(mixed$mu_f), class = "BayesTools_formula_measure_unavailable") else
      expect_equal(sum(.posterior_atoms_get(mixed$mu_f)$mass), 1, tolerance = 0)
    if(is.finite(evidence)){
      levels <- marginal_posterior(mixed, "mu_f", use_formula = FALSE, prior_samples = FALSE)
      extracted <- .plot_data_marginal_level_samples(list(reference = levels[[1L]]), "reference")[[1L]]
      expect_false(posterior_atoms_free(extracted))
      density <- .plot_data_marginal_samples.den(extracted, 64L, NULL, NULL, NULL)
      expect_equal(density$points1$x, 0, tolerance = 0)
      expect_equal(density$points1$y, 1, tolerance = 0)
      expect_error(posterior_atoms_free(mixed$mu_f), class = "BayesTools_formula_measure_unavailable")
    }
  }
  source <- posterior_metadata(as_mixed_posteriors(ordered, "mu_f")$mu_f, "ordered_source")
  invalid <- source; invalid$primitives <- invalid$primitives[, 0L, drop = FALSE]
  expect_match(.bt_ordered_source_validate(invalid), "allocated ordered primitive", fixed = TRUE)
  invalid <- source; invalid$primitives <- invalid$primitives[, setdiff(colnames(invalid$primitives), invalid$models[[1L]]$total_names), drop = FALSE]
  expect_false(is.null(.bt_ordered_source_validate(invalid)))
})

# This oracle centers evidence before combining it with the original raw logs.
.model_probability_reference <- function(weights, evidence) {
  raw <- log(weights)
  raw <- raw - max(raw)
  prior <- raw - log(sum(exp(raw)))
  evidence <- evidence - max(evidence[is.finite(evidence)])
  score <- prior + evidence
  score <- score - max(score)
  list(prior = prior, posterior = score - log(sum(exp(score))))
}

test_that("raw model odds survive four hundred decades", {
  weights <- c(1e-300, 1e100)
  evidence <- c(1000, 0)
  reference <- .model_probability_reference(weights, evidence)
  inference <- compute_inference(weights, evidence, is_null = c(FALSE, TRUE))
  expect_equal(attr(inference, "log_BF"), 1000, tolerance = 1e-12)
  expect_equal(inference$post_probs, exp(reference$posterior), tolerance = 1e-12)
  expect_true(all(inference$post_probs > 0))
  expect_equal(log(inference$post_probs[[1L]]) - log(inference$post_probs[[2L]]),
    1000 - 400 * log(10), tolerance = 1e-12)
  expect_equal(attr(inference, "log_prior_probs"), reference$prior, tolerance = 1e-12)
  expect_equal(attr(inference, "log_post_probs"), reference$posterior, tolerance = 1e-12)
})

test_that("prior model probabilities keep the names of the prior weights on every route", {
  routes <- c("ordinary", "stabilized", "stabilized")
  weights <- list(c(null = 1, alt = 1), c(null = 1e-300, alt = 1e100), c(null = 1, alt = 1e-320))
  for(i in seq_along(weights)){
    inference <- compute_inference(weights[[i]], c(0, 0), c(TRUE, FALSE))
    expect_identical(attr(inference, "model_probability_declaration")$prior$route, routes[[i]])
    expect_identical(names(inference$prior_probs), c("null", "alt"))
    expect_null(names(inference$post_probs))
  }
  expect_null(names(compute_inference(c(1e-300, 1e100), c(0, 0))$prior_probs))
})

test_that("mix_posteriors validates n_samples and models_inference refuses an empty model list", {

  models <- list(.model_probability_test_model(prior("normal", list(0, 1)), 0),
    .model_probability_test_model(prior("normal", list(0, 2)), -1))
  for(bad in list(0, -3, 2.5, NA_real_, c(10, 20))){
    expect_error(mix_posteriors(models, "theta", list(c(FALSE, FALSE)), seed = 1, n_samples = bad),
                 "'n_samples'", fixed = TRUE)
  }
  expect_true(all(is.finite(mix_posteriors(models, "theta", list(c(FALSE, FALSE)), seed = 1, n_samples = 5)$theta)))
  expect_error(models_inference(list()), "The 'model_list' argument cannot be NULL.", fixed = TRUE)
  expect_error(models_inference(NULL), "The 'model_list' argument cannot be NULL.", fixed = TRUE)
  expect_length(models_inference(models[1L]), 1L)
})

test_that("common huge evidence preserves ordinary model odds", {
  inference <- compute_inference(c(9, 1), rep(1e300, 2), c(FALSE, TRUE))
  expected_prior <- c(1, 1 / 9) / sum(c(1, 1 / 9))
  expect_identical(inference$prior_probs, expected_prior)
  expect_equal(inference$post_probs, expected_prior, tolerance = 1e-14)
  expect_equal(attr(inference, "log_BF"), 0, tolerance = 1e-12)
})

test_that("subnormal derived odds use the original raw declaration", {
  weights <- c(1e-200, 1e120)
  reference <- .model_probability_reference(weights, c(740, 0))
  inference <- compute_inference(weights, c(740, 0), c(FALSE, TRUE))
  expect_equal(inference$post_probs, exp(reference$posterior), tolerance = 1e-12)
  expect_equal(attr(inference, "log_BF"), 740, tolerance = 1e-12)
  raw_subnormal <- compute_inference(c(1e-320, 1), c(740, 0), c(FALSE, TRUE))
  expect_equal(raw_subnormal$post_probs,
    exp(.model_probability_reference(c(1e-320, 1), c(740, 0))$posterior), tolerance = 1e-12)
})

test_that("tiny positive models retain failure policy and conditional meaning", {
  expect_error(compute_inference(c(1e-300, 1e100), c(NA, 0)), class = "BayesTools_marglik_failure")
  expect_error(compute_inference(c(1e-300, 1e100), c(Inf, 0)), "Infinite positive")
  expect_warning(dropped <- compute_inference(c(1e-300, 1e100), c(NA, 0), on_failure = "drop"), "Dropped model")
  expect_identical(dropped$prior_probs, c(0, 1))
  expect_equal(attr(dropped, "marglik_failure")$original_log_prior_prob, -400 * log(10), tolerance = 1e-12)
  expect_warning(zero <- compute_inference(c(1e-300, 1e100), c(NA, 0), on_failure = "zero"), "Assigned zero evidence")
  expect_true(is.finite(attr(zero, "log_prior_probs")[[1L]]))
  conditional <- compute_inference(c(1e-300, 1e100), c(0, 0), c(FALSE, TRUE), conditional = TRUE)
  expect_identical(conditional$prior_probs, c(1, 0))
  expect_identical(conditional$post_probs, c(1, 0))
  expect_identical(attr(conditional, "log_prior_probs"), c(0, -Inf))
})

test_that("finite evidence range loss is a typed refusal", {
  expect_error(compute_inference(c(1, 1), c(1e308, -1e308)), class = "BayesTools_numerical_condition")
})

test_that("public natural probability zero retains its original meaning", {
  expect_true(is.na(inclusion_BF(c(0, 1), margliks = c(1000, 0), is_null = c(FALSE, TRUE))))
  inference <- compute_inference(c(0, 1), c(NA, 0))
  expect_identical(inference$prior_probs, c(0, 1))
  expect_identical(inference$post_probs, c(0, 1))
  expect_null(attr(inference, "marglik_failure"))
})

test_that("tiny posterior model laws do not become structural zero", {
  models <- list(.model_probability_test_model(prior("point", list(0)), 0),
    .model_probability_test_model(prior("normal", list(0, 1)), -1000))
  mixed <- mix_posteriors(models, "theta", list(c(FALSE, FALSE)), seed = 47, n_samples = 20)
  expect_true(all(is.finite(mixed$theta)))
  expect_error(posterior_atoms_free(mixed$theta), class = "BayesTools_formula_measure_unavailable")
  descriptive <- marginal_posterior(mixed, "theta", use_formula = FALSE, prior_samples = FALSE)
  expect_true(all(is.finite(descriptive)))
  expect_error(posterior_atoms_free(descriptive), class = "BayesTools_formula_measure_unavailable")
  original <- tryCatch(posterior_atoms_free(descriptive), error = identity)
  plotting <- tryCatch(plot_marginal(list(theta = descriptive), "theta",
    prior = FALSE, plot_type = "ggplot"), error = identity)
  expect_identical(class(plotting), class(original))
  expect_identical(conditionMessage(plotting), conditionMessage(original))
  expect_identical(plotting$reason, original$reason)
  expect_identical(plotting$detail, original$detail)
  expect_identical(plotting$diagnostics, original$diagnostics)
  expect_null(conditionCall(plotting))
})

test_that("unrepresentable prior model laws retain usable mixed draws", {
  models <- list(.model_probability_test_model(prior("normal", list(0, 1)), 1000, 1e-300),
    .model_probability_test_model(prior("normal", list(0, 2)), 0, 1e100))
  mixed <- mix_posteriors(models, "theta", list(c(FALSE, FALSE)), seed = 47, n_samples = 20)
  expect_true(all(is.finite(mixed$theta)))
  expect_error(marginal_posterior(mixed, "theta", use_formula = FALSE, prior_samples = TRUE),
    class = "BayesTools_formula_measure_unavailable")
  expect_true(posterior_atoms_free(mixed$theta))
})

test_that("ordinary visible probabilities and seeded allocations are preserved", {
  weights <- c(2, 3, 5)
  evidence <- log(c(.25, 1.5, .5))
  prior <- (weights / max(weights)) / sum(weights / max(weights))
  scores <- log(prior) + evidence
  post <- exp(scores - max(scores)) / sum(exp(scores - max(scores)))
  inference <- compute_inference(weights, evidence)
  expect_identical(inference$prior_probs, prior)
  expect_identical(inference$post_probs, post)
  expect_identical(attr(inference, "model_probability_declaration")$prior$route, "ordinary")
  expect_identical(attr(inference, "model_probability_declaration")$posterior$route, "ordinary")
  models <- lapply(seq_along(weights), function(i){
    .model_probability_test_model(prior("normal", list(0, i)), evidence[[i]], weights[[i]])
  })
  set.seed(47)
  counts <- as.integer(stats::rmultinom(1L, 40L, post)[, 1L])
  indices <- unlist(lapply(counts[counts > 0], function(count) sample(20, count, replace = TRUE)), use.names = FALSE)
  components <- rep(seq_along(counts), counts)
  values <- seq(-1, 1, length.out = 20)[indices]
  caller <- .Random.seed
  mixed <- mix_posteriors(models, "theta", list(rep(FALSE, 3)), seed = 47, n_samples = 40)
  expect_identical(as.numeric(mixed$theta), values)
  expect_identical(.bt_meta_get(mixed$theta, "draw_index"), indices)
  expect_identical(.bt_meta_get(mixed$theta, "component"), components)
  expect_identical(.Random.seed, caller)
})

test_that("paired probability owners reject inconsistent zero and metadata", {
  pair <- .model_probability_pair(c(0, 1), c(-800, 0), "prior")
  expect_silent(.model_probability_validate(pair$probabilities, pair$logs, pair$declaration))
  expect_error(.model_probability_pair(c(0, 1), c(-10, 0), "prior"), "ownership")
  expect_error(.model_probability_pair(c(1e-20, 1), c(-Inf, 0), "prior"), "ownership")
  declaration <- pair$declaration
  declaration$eta <- Inf
  expect_error(.model_probability_validate(pair$probabilities, pair$logs, declaration), "ownership")
  declaration <- pair$declaration
  declaration$route <- "guessed"
  expect_error(.model_probability_validate(pair$probabilities, pair$logs, declaration), "ownership")
  inference <- compute_inference(c(1e-300, 1e100), c(1000, 0))
  attr(inference, "log_prior_probs") <- c(-10, 0)
  expect_error(.model_probability_inference_get(inference, "prior"), "ownership")
  inference <- compute_inference(c(1, 1), c(0, 0))
  owner <- attr(inference, "model_probability_declaration")
  owner$prior$stage <- "posterior"
  attr(inference, "model_probability_declaration") <- owner
  expect_error(.model_probability_inference_get(inference, "prior"), "stage")
})

test_that("final subnormal displays certify their designated exponential rounding", {
  minimum <- .Machine$double.xmin * .Machine$double.eps
  logs <- c(log(minimum), log(2 * minimum), log(1e-320), log(.Machine$double.xmin) - .1)
  visible <- exp(logs)
  expect_true(all(visible > 0 & visible < .Machine$double.xmin))
  pair <- .model_probability_pair(visible, logs, "prior", "stabilized")
  expect_silent(.model_probability_validate(visible, logs, pair$declaration))
  changed <- visible
  changed[[1L]] <- 2 * minimum
  expect_error(.model_probability_validate(changed, logs, pair$declaration), "ownership")
  changed_logs <- logs
  changed_logs[[1L]] <- logs[[1L]] + 1
  expect_error(.model_probability_validate(visible, changed_logs, pair$declaration), "ownership")
  changed <- visible
  changed[[1L]] <- 0
  expect_error(.model_probability_validate(changed, logs, pair$declaration), "ownership")
  changed_owner <- pair$declaration
  changed_owner$route <- "ordinary"
  expect_error(.model_probability_validate(visible, logs, changed_owner), "ownership")
  expect_silent(.model_probability_pair(0, log(minimum) - 1, "posterior", "stabilized"))
  raw <- .Machine$double.xmin * (1 - (1:32) * .Machine$double.eps)
  expect_true(any(raw != exp(log(raw))))
  expect_silent(.model_probability_pair(raw, log(raw), "prior", "raw"))
  expect_error(.model_probability_pair(raw, log(raw), "prior", "stabilized"), "ownership")
})

test_that("prior reset copy merge and split retain their correct owner", {
  inference <- compute_inference(c(1e-300, 1e100), c(1000, 0))
  pair <- .model_probability_inference_get(inference, "prior")
  priors <- lapply(seq_len(2), function(i){
    declaration <- pair$declaration
    declaration$model_indices <- as.integer(i)
    .set_prior_model_probability(prior("normal", list(0, 1)), pair$probabilities[[i]], pair$logs[[i]], declaration)
  })
  reset <- .set_prior_model_weight(priors[[1L]], .5)
  expect_null(attr(reset, "model_log_prior_weights", exact = TRUE))
  expect_null(attr(reset, "model_probability_declaration", exact = TRUE))
  expect_identical(.prior_model_log_weight(reset), log(.5))
  copied <- .prior_density_copy_parent_attributes(prior("point", list(0)), priors[[1L]])
  expect_identical(.prior_model_log_weight(copied), pair$logs[[1L]])
  independent <- .prior_density_copy_parent_attributes(priors[[2L]], priors[[1L]])
  expect_identical(.prior_model_log_weight(independent), pair$logs[[2L]])
  zero <- .marginal_posterior_zero_vector_prior(priors[[1L]], 2)
  expect_identical(.prior_model_log_weight(zero), pair$logs[[1L]])
  merged <- .simplify_prior_list(priors)
  expect_length(merged, 1L)
  expect_equal(.prior_model_log_weight(merged[[1L]]), 0, tolerance = 1e-12)
  split <- .model_probability_split_prior(priors[[1L]], prior("normal", list(0, 1)), .25)
  expect_identical(.prior_model_weight(split), 0)
  expect_equal(.prior_model_log_weight(split), pair$logs[[1L]] + log(.25), tolerance = 1e-12)
  context <- .prior_density_model_mixture_context(list(theta = priors), "theta")
  expect_identical(context$schema_version, 2L)
  expect_true(is.finite(context$model_log_weights[[1L]]))
  expect_error(.prior_density_from_context(context, c(theta = 1)), class = "BayesTools_formula_measure_unavailable")
  context$model_log_weights[[1L]] <- -10
  expect_error(.model_probability_context_validate(context), "ownership")
  context$schema_version <- 1L
  expect_error(.model_probability_context_validate(context), "Recompute or refit")
})

test_that("posterior atom extremes preserve exact continuous and point controls", {
  for(evidence in list(c(0, -1000), c(-1000, 0))){
    models <- list(.model_probability_test_model(prior("normal", list(0, 1)), evidence[[1L]]),
      .model_probability_test_model(prior("normal", list(0, 2)), evidence[[2L]]))
    mixed <- mix_posteriors(models, "theta", list(c(FALSE, FALSE)), seed = 47, n_samples = 20)
    expect_true(posterior_atoms_free(mixed$theta))
  }
  models <- list(.model_probability_test_model(prior("point", list(2)), 0),
    .model_probability_test_model(prior("point", list(2)), -1000))
  mixed <- mix_posteriors(models, "theta", list(c(FALSE, FALSE)), seed = 47, n_samples = 20)
  atoms <- posterior_metadata(mixed$theta, "atoms")
  expect_identical(atoms$mass, 1)
  expect_identical(as.numeric(atoms$locations), 2)
  models[[2L]] <- .model_probability_test_model(prior("point", list(3)), -1000)
  mixed <- mix_posteriors(models, "theta", list(c(FALSE, FALSE)), seed = 47, n_samples = 20)
  condition <- tryCatch(posterior_atoms_free(mixed$theta), error = identity)
  expect_s3_class(condition, "BayesTools_formula_measure_unavailable")
  expect_identical(condition$reason, "numerical_model_probability_unavailable")
  expect_identical(condition$diagnostics$model_indices, 1:2)
  expect_equal(condition$diagnostics$log_posterior_probabilities, c(0, -1000), tolerance = 1e-12)
  models[[2L]]$prior_weights <- 0
  mixed <- mix_posteriors(models, "theta", list(c(FALSE, FALSE)), seed = 47, n_samples = 20)
  expect_identical(posterior_metadata(mixed$theta, "atoms")$mass, 1)
})

test_that("structured refusal diagnostics survive row and output transforms", {
  models <- list(.model_probability_test_model(prior("point", list(0)), 0),
    .model_probability_test_model(prior("normal", list(0, 1)), -1000))
  mixed <- mix_posteriors(models, "theta", list(c(FALSE, FALSE)), seed = 47, n_samples = 20)
  payload <- posterior_metadata(mixed$theta, "measure_unavailable")$diagnostics[[1L]]
  subset <- .bt_draws_subset_rows(mixed$theta, c(1, 4, 7))
  expect_identical(posterior_metadata(subset, "measure_unavailable")$diagnostics[[1L]], payload)
  transformed <- posterior_transform(subset, transformation = "lin", transformation_arguments = list(a = 1, b = 2))
  expect_identical(posterior_metadata(transformed, "measure_unavailable")$diagnostics[[1L]], payload)
  malformed <- posterior_metadata(subset, "measure_unavailable")
  malformed$diagnostics[[1L]]$model_indices <- c(1L, 1L)
  expect_error(posterior_metadata(subset, "measure_unavailable") <- malformed, "invalid")
  malformed <- posterior_metadata(subset, "measure_unavailable")
  malformed$diagnostics[[1L]]$log_posterior_probabilities <- c(0, NA_real_)
  expect_error(posterior_metadata(subset, "measure_unavailable") <- malformed, "invalid")
})

test_that("actual model table consumers keep logs hidden and validate their owners", {
  models <- list(.model_probability_test_model(prior("normal", list(0, 1)), 1000, 1e-300),
    .model_probability_test_model(prior("normal", list(0, 2)), 0, 1e100))
  inference <- ensemble_inference(models, "theta", list(c(FALSE, TRUE)))
  table <- ensemble_inference_table(inference, "theta", logBF = TRUE)
  expect_equal(as.numeric(table$inclusion_BF), 1000, tolerance = 1e-12)
  expect_false(any(c("log_prior_probs", "log_post_probs", "model_probability_declaration") %in% names(as.data.frame(table))))
  model_inference <- models_inference(models)
  expect_equal(attr(model_inference[[1L]]$inference, "log_prior_prob"), -400 * log(10), tolerance = 1e-12)
  expect_equal(attr(model_inference[[1L]]$inference, "inclusion_log_BF"), 1000, tolerance = 1e-12)
  broken <- model_inference[[1L]]
  attr(broken$inference, "log_prior_prob") <- -10
  expect_error(model_summary_table(broken), "ownership")
  broken <- inference
  attr(broken$theta, "log_prior_probs") <- NULL
  expect_error(ensemble_inference_table(broken, "theta"), "ownership")
})

test_that("equal declared point laws remain available under extreme model odds", {
  models <- list(.model_probability_test_model(prior("point", list(2)), 0, 1e-300),
    .model_probability_test_model(prior("point", list(2)), 0, 1e100))
  mixed <- mix_posteriors(models, "theta", list(c(FALSE, FALSE)), seed = 47, n_samples = 20)
  expect_silent(marginal <- marginal_posterior(mixed, "theta", use_formula = FALSE, prior_samples = TRUE))
  expect_identical(posterior_metadata(marginal, "atoms")$mass, 1)
  expect_identical(prior_density_ordinate(posterior_metadata(marginal, "prior_density"), 2)$behavior, "point_mass")
  priors <- attr(mixed$theta, "prior_list", exact = TRUE)
  expect_silent(.plot_data_prior_list.simple(priors, NULL, c(1, 3), NULL, 64, 100, FALSE, FALSE, NULL, NULL, FALSE))
  context <- .prior_density_model_mixture_context(list(theta = priors), "theta")
  context$n_grid <- 0
  condition <- tryCatch(.prior_density_from_context(context, c(theta = 1)), error = identity)
  expect_s3_class(condition, "error")
  expect_false(inherits(condition, "BayesTools_formula_measure_unavailable"))
})

test_that("ordinary context normalization retains its original direct route", {
  priors <- list(prior("normal", list(0, 1), prior_weights = 9),
    prior("normal", list(0, 2), prior_weights = 1))
  context <- .prior_density_model_mixture_context(list(theta = priors), "theta")
  expect_identical(context$model_weights, c(9, 1) / sum(c(9, 1)))
})

test_that("raw huge prior plot weights are normalized before omission", {
  priors <- list(prior("normal", list(0, 1), prior_weights = .Machine$double.xmax),
    prior("normal", list(1, 1), prior_weights = .Machine$double.xmax))
  data <- .plot_data_prior_list.simple(priors, seq(-5, 6, length.out = 128), c(-5, 6), NULL,
    128, 1000, FALSE, FALSE, NULL, NULL, FALSE)
  expect_true(length(data$density$x) > 0L)
  expect_equal(data$density$y, .5 * stats::dnorm(data$density$x) + .5 * stats::dnorm(data$density$x, 1), tolerance = 1e-12)
})

test_that("fixed weightfunction declarations provide complete joint points", {
  first <- prior_weightfunction("one-sided", .05, wf_fixed(c(1, .5)))
  second <- prior_weightfunction("one-sided", .1, wf_fixed(c(1, .25)))
  models <- list(.model_probability_weightfunction_model(first), .model_probability_weightfunction_model(second))
  mixed <- mix_posteriors(models, "bias", list(c(FALSE, FALSE)), seed = 47, n_samples = 20)
  atoms <- posterior_metadata(mixed$bias, "atoms")
  expect_identical(unname(atoms$locations), rbind(c(1, .5, .5), c(1, 1, .25)))
  expect_identical(colnames(atoms$locations), colnames(mixed$bias))
  expect_equal(atoms$mass, c(.5, .5), tolerance = 1e-12)
  models[[2L]]$marglik <- bridgesampling_object(-1000)
  mixed <- mix_posteriors(models, "bias", list(c(FALSE, FALSE)), seed = 47, n_samples = 20)
  expect_error(posterior_atoms_free(mixed$bias), class = "BayesTools_formula_measure_unavailable")
  models[[2L]] <- .model_probability_weightfunction_model(first, -1000)
  mixed <- mix_posteriors(models, "bias", list(c(FALSE, FALSE)), seed = 47, n_samples = 20)
  expect_identical(posterior_metadata(mixed$bias, "atoms")$mass, 1)
  for(prior_object in list(prior_weightfunction("one-sided", .05, wf_cumulative(c(1, 1))),
      prior_weightfunction("one-sided", .05, wf_independent(prior("gamma", list(2, 1)))))){
    models <- list(.model_probability_weightfunction_model(prior_object),
      .model_probability_weightfunction_model(prior_object, -1000))
    mixed <- mix_posteriors(models, "bias", list(c(FALSE, FALSE)), seed = 47, n_samples = 20)
    expect_length(posterior_metadata(mixed$bias, "atoms")$mass, 0L)
  }
})

test_that("fixed weightfunction invalid declarations and old model owners are strict", {
  prior_object <- prior_weightfunction("one-sided", .05, wf_fixed(c(1, .5)))
  model <- .model_probability_weightfunction_model(prior_object)
  invalid <- model
  priors <- attr(invalid$fit, "prior_list", exact = TRUE)
  priors$bias$weights$omega[[1L]] <- .999
  attr(invalid$fit, "prior_list") <- priors
  condition <- tryCatch(mix_posteriors(list(invalid), "bias", list(FALSE), seed = 47, n_samples = 20), error = identity)
  expect_s3_class(condition, "error")
  expect_false(inherits(condition, "BayesTools_formula_measure_unavailable"))
  models <- list(.model_probability_test_model(prior("normal", list(0, 1)), 0),
    .model_probability_test_model(prior("normal", list(0, 2)), 0))
  mixed <- mix_posteriors(models, "theta", list(c(FALSE, FALSE)), seed = 47, n_samples = 20)
  old <- mixed$theta
  metadata <- attr(old, "bayestools_meta", exact = TRUE)
  metadata$model_probabilities <- NULL
  attr(old, "bayestools_meta") <- metadata
  expect_error(posterior_atoms_free(old), class = "BayesTools_refit_required")
})

test_that("weightfunction and PET plot consumers stabilize unsafe raw normalization", {
  priors <- list(prior_weightfunction("one-sided", .05, wf_fixed(c(1, .5)), prior_weights = .Machine$double.xmax),
    prior_weightfunction("one-sided", .05, wf_fixed(c(1, .25)), prior_weights = .Machine$double.xmax))
  context <- .weightfunction_prior_list_context(priors)
  expect_equal(context$model_weights, c(.5, .5), tolerance = 1e-12)
  bias <- list(prior_PET("point", list(0), prior_weights = .Machine$double.xmax),
    prior_PET("point", list(2), prior_weights = .Machine$double.xmax))
  mu <- list(prior("point", list(0)), prior("point", list(0)))
  deterministic <- .plot_data_prior_list.PETPEESE_deterministic(bias, c(0, 1), 2, NULL, NULL, mu)
  expect_true(all(is.finite(deterministic$y)))
  expect_equal(deterministic$y_lCI, c(0, 0), tolerance = 1e-12)
  expect_equal(deterministic$y_uCI, c(0, 2), tolerance = 1e-12)
  sampled <- .plot_data_prior_list.PETPEESE_sampled(bias, c(0, 1), 2, 1000, NULL, NULL, mu)
  expect_true(all(is.finite(sampled$y)))
})

test_that("PET plot guards certify the joint mapped point target", {
  weights <- c(1e-300, 1e100)
  bias <- list(prior_PET("point", list(2), prior_weights = weights[[1L]]),
    prior_PEESE("point", list(2), prior_weights = weights[[2L]]))
  mu <- list(prior("point", list(0)), prior("point", list(0)))
  expect_error(.plot_data_prior_list.PETPEESE_deterministic(bias, .5, 1, NULL, NULL, mu),
    class = "BayesTools_formula_measure_unavailable")
  expect_error(.plot_data_prior_list.PETPEESE_sampled(bias, .5, 1, 20, NULL, NULL, mu),
    class = "BayesTools_formula_measure_unavailable")
  bias <- list(prior_PET("point", list(0), prior_weights = weights[[1L]]),
    prior_PET("point", list(0), prior_weights = weights[[2L]]))
  mu <- list(prior("point", list(2)), prior("point", list(0)))
  expect_error(.plot_data_prior_list.PETPEESE_deterministic(bias, .5, 1, NULL, NULL, mu),
    class = "BayesTools_formula_measure_unavailable")
  expect_error(.plot_data_prior_list.PETPEESE_sampled(bias, .5, 1, 20, NULL, NULL, mu),
    class = "BayesTools_formula_measure_unavailable")
  same <- list(prior_PET("point", list(2), prior_weights = weights[[1L]]),
    prior_PET("point", list(2), prior_weights = weights[[2L]]))
  mu <- list(prior("point", list(0)), prior("point", list(0)))
  result <- .plot_data_prior_list.PETPEESE_deterministic(same, .5, 1, NULL, NULL, mu)
  expect_equal(result$y, 1, tolerance = 1e-12)
  zero <- list(prior_PET("point", list(0), prior_weights = weights[[1L]]),
    prior_PEESE("point", list(0), prior_weights = weights[[2L]]))
  mu <- list(prior("point", list(7)), prior("point", list(7)))
  result <- .plot_data_prior_list.PETPEESE_deterministic(zero, c(0, .5, 1), 3, NULL, NULL, mu)
  expect_equal(result$y, rep(7, 3), tolerance = 1e-12)
  none <- list(.set_prior_model_weight(prior_none(), weights[[1L]]), zero[[1L]], zero[[2L]])
  mu <- rep(list(prior("point", list(7))), 3)
  result <- .plot_data_prior_list.PETPEESE_deterministic(none, c(0, .5, 1), 3,
    NULL, NULL, mu, effect_direction = "negative")
  expect_equal(result$y, rep(7, 3), tolerance = 1e-12)
  pair <- .prior_model_probability_pair(same)
  owned_mu <- lapply(seq_len(2), function(i){
    declaration <- pair$declaration
    declaration$model_indices <- as.integer(i)
    .set_prior_model_probability(prior("point", list(0)), pair$probabilities[[i]], pair$logs[[i]], declaration)
  })
  expect_silent(.model_probability_petpeese_plot_check(same, owned_mu))
  missing <- owned_mu
  attr(missing[[1L]], "model_log_prior_weights") <- NULL
  expect_error(.model_probability_petpeese_plot_check(same, missing), "ownership")
  old <- owned_mu
  attr(old[[1L]], "model_probability_declaration")$schema_version <- 0L
  expect_error(.model_probability_petpeese_plot_check(same, old), "ownership")
  contradictory <- lapply(seq_len(2), function(i){
    declaration <- .model_probability_pair(.5, log(.5), "prior", "raw")$declaration
    declaration$model_indices <- as.integer(i)
    .set_prior_model_probability(prior("point", list(0)), .5, log(.5), declaration)
  })
  expect_error(.model_probability_petpeese_plot_check(same, contradictory), "not aligned")
  continuous <- lapply(seq_len(2), function(i) prior_PET("normal", list(0, 1), prior_weights = weights[[i]]))
  expect_error(.plot_data_prior_list.PETPEESE_deterministic(continuous, 0, 1, NULL, NULL,
    rep(list(prior("point", list(7))), 2)), class = "BayesTools_formula_measure_unavailable")
})


test_that("single fixed weightfunctions declare one complete joint point", {

  fixed <- prior_weightfunction("one-sided", .05, wf_fixed(c(1, .5)))
  fit <- .model_probability_weightfunction_model(fixed)$fit
  samples <- as_mixed_posteriors(fit, "bias")$bias
  atoms <- posterior_metadata(samples, "atoms")
  expect_true(atoms$joint_declared)
  expect_identical(unname(atoms$locations), matrix(c(1, .5), 1L))
  expect_identical(atoms$mass, 1)
  expect_identical(vapply(atoms$marginals, function(x) x$locations[1L, 1L], numeric(1)),
    stats::setNames(c(1, .5), colnames(samples)))
  continuous <- prior_weightfunction("one-sided", .05, wf_independent(prior("beta", list(2, 2))))
  sibling <- as_mixed_posteriors(.model_probability_weightfunction_model(continuous)$fit, "bias")$bias
  expect_identical(nrow(posterior_metadata(sibling, "atoms")$locations), 0L)
  expect_identical(posterior_metadata(sibling, "atoms")$marginals[[1L]]$mass, 1)
})


test_that("bias-mixture scalar declarations use the retained compiler omega map", {

  for(type in c("two-sided", "one-sided")){
    prior <- prior_mixture(list(prior_none(),
      prior_weightfunction(type, .05, wf_fixed(c(1, .5)))))
    draws <- .generate_prior_sample_matrix(list(bias = prior), 20L, seed = 17)
    fit <- .parameter_catalog_test_fit(coda::mcmc.list(coda::mcmc(draws)), list(bias = prior))
    # Materialize the registered deterministic monitors from the declared
    # fixed weight branches; the generic raw-prior collector omits them.
    draws <- cbind(draws, JAGS_evaluate_deterministic(fit, draws, nodes = "omega"))
    fit <- .parameter_catalog_test_fit(coda::mcmc.list(coda::mcmc(draws)), list(bias = prior))
    samples <- as_mixed_posteriors(fit, "bias", conditional = "omega")$bias
    context <- attr(samples, "omega_context", exact = TRUE)
    atoms <- posterior_metadata(samples, "atoms")
    expect_identical(ncol(samples), length(context$names))
    expect_gt(ncol(samples), 0L)
    expect_identical(names(atoms$marginals), colnames(samples))
    expect_true(all(vapply(atoms$marginals, Negate(is.null), logical(1))))
    reference <- which(context$mapping[[1L]] == 1L)
    expect_true(length(reference) > 0L)
    expect_true(all(vapply(atoms$marginals[reference], function(x)
      identical(as.numeric(x$locations), 1) && identical(x$mass, 1), logical(1))))
    for(i in 1:2){
      plot <- plot_posterior(list(bias = samples), "omega", individual = TRUE,
        prior = FALSE, show_figures = reference[[1L]], plot_type = "ggplot")
      expect_type(plot, "list")
      expect_identical(names(plot), colnames(samples)[reference[[1L]]])
      expect_s3_class(plot[[1L]], "ggplot")
    }
  }
})

test_that("scalar and multi-target refusal replacements preserve unrelated exact tuples", {

  models <- list(.model_probability_weightfunction_model(prior_weightfunction("one-sided", .05, wf_fixed(c(1, .5)))),
    .model_probability_weightfunction_model(prior_weightfunction("one-sided", .1, wf_fixed(c(1, .25))), -1000))
  sample <- mix_posteriors(models, "bias", list(c(FALSE, FALSE)), seed = 47, n_samples = 20)$bias
  diagnostics <- posterior_metadata(sample, "atoms")$joint_unavailable$diagnostics
  x <- matrix(1:6, 2L, dimnames = list(NULL, c("a", "b", "c")))
  x <- .bt_formula_measure_mark(x, c("a", "b"), "atoms", "Declared atoms unavailable.",
    cause = "structural_target_law_unavailable", diagnostics = diagnostics)
  x <- .bt_formula_measure_mark(x, "c", "support", "Declared support unavailable.",
    cause = "unsupported_contribution_measure")
  original <- posterior_metadata(x, "measure_unavailable")
  x <- .bt_formula_measure_mark(x, c("a", "c"), "prior_density", "First prior law unavailable.",
    cause = "unsupported_contribution_measure")
  expect_no_warning(x <- .bt_formula_measure_mark(x, c("a", "b", "c"), "prior_density",
    "Replacement prior law unavailable.", cause = "numerical_scale_unavailable"))
  metadata <- posterior_metadata(x, "measure_unavailable")
  expect_identical(as.list(metadata[seq_len(nrow(original)), , drop = FALSE]), as.list(original))
  expect_identical(metadata$column[metadata$measure == "prior_density"], c("a", "b", "c"))
  expect_true(all(metadata$reason[metadata$measure == "prior_density"] == "Replacement prior law unavailable."))
  expect_no_warning(x <- .bt_formula_measure_mark(x, "b", "prior_density", "Scalar replacement unavailable.",
    cause = "unsupported_contribution_measure"))
  metadata <- posterior_metadata(x, "measure_unavailable")
  expect_identical(as.list(metadata[seq_len(nrow(original)), , drop = FALSE]), as.list(original))
  expect_identical(metadata$reason[metadata$column == "b" & metadata$measure == "prior_density"],
    "Scalar replacement unavailable.")
  expect_identical(nrow(metadata), 6L)
})

test_that("combined PETPEESE names clearly refuse individual densities", {

  bias <- prior_mixture(list(prior_none(), prior_weightfunction("two-sided", .05, wf_fixed(c(1, .4)))))
  draws <- matrix(c(1, 1, 1, 1, 2, 1, .4, 1), 2L, byrow = TRUE,
    dimnames = list(NULL, c("bias_indicator", "omega[1]", "omega[2]", "omega[3]")))
  fit <- .parameter_catalog_test_fit(coda::mcmc.list(coda::mcmc(draws)), list(bias = bias))
  samples <- as_mixed_posteriors(fit, "bias", conditional = "omega")
  message <- "'parameter = \"PETPEESE\"' is unavailable with 'individual = TRUE'. Use 'parameter = \"PET\"' or 'parameter = \"PEESE\"' for individual densities, or 'individual = FALSE' for the combined curve."
  for(parameter in c("PETPEESE", "petpeese", "Pet-Peese", "pet_peese", "pet.peese")){
    condition <- expect_error(plot_posterior(samples, parameter, individual = TRUE, prior = FALSE),
      message, fixed = TRUE)
    expect_null(conditionCall(condition))
  }
  priors <- list(mu = prior("normal", list(0, 1)), PET = prior_PET("normal", list(0, 1)),
    PEESE = prior_PEESE("normal", list(0, 1)))
  draws <- .generate_prior_sample_matrix(priors, 60L, seed = 17)
  fit <- .parameter_catalog_test_fit(coda::mcmc.list(coda::mcmc(draws)), priors)
  samples <- as_mixed_posteriors(fit, names(priors))
  for(parameter in c("PET", "PEESE")) expect_s3_class(
    plot_posterior(samples, parameter, individual = TRUE, prior = FALSE, plot_type = "ggplot"), "ggplot")
  expect_s3_class(plot_posterior(samples, "PETPEESE", individual = FALSE,
    prior = FALSE, plot_type = "ggplot"), "ggplot")
})

test_that("atom masses that rounding leaves beside one leave no continuous part", {

  eps <- .Machine$double.eps
  declared_draws <- function(mass){
    draws <- structure(rep(0, 20), class = c("marginal_posterior.simple", "marginal_posterior"))
    posterior_metadata(draws, "atoms") <- posterior_atom_attribute(list(x = 0, mass = mass))
    draws
  }
  # the constructor accepts masses within eps * max(8, n) of one on either side
  for(mass in c(1, 1 + eps, 1 - eps / 2, 1 - 4 * eps)){
    draws <- declared_draws(mass)
    continuous <- .Savage_Dickey_BF.continuous_posterior(draws, .posterior_atoms_get(draws))
    expect_identical(continuous$continuous_mass, 0)
    expect_length(continuous$samples, 0L)
  }

  # larger deviations keep their remainder and their refusals
  draws <- declared_draws(1 - 1e-6)
  continuous <- .Savage_Dickey_BF.continuous_posterior(draws, .posterior_atoms_get(draws))
  expect_equal(continuous$continuous_mass, 1e-6, tolerance = 1e-8)
  draws <- declared_draws(.4)
  continuous <- .Savage_Dickey_BF.continuous_posterior(draws, .posterior_atoms_get(draws))
  expect_equal(continuous$continuous_mass, .6, tolerance = 1e-12)
})

test_that("the continuous remainder of a column follows its atoms and its declared support", {

  eps <- .Machine$double.eps
  atoms <- .posterior_atoms_new(matrix(c(0, 1), ncol = 1L), c(.3, .6))
  points <- posterior_support_attribute(c(0, 1), points = c(0, 1), type = "points")
  interval <- posterior_support_attribute(c(0, 1))

  # rounding to one, an interval support, a purely atomic support
  expect_equal(.posterior_atoms_continuous_mass(atoms, interval), .1, tolerance = 1e-12)
  expect_identical(.posterior_atoms_continuous_mass(atoms, points), 0)
  expect_identical(.posterior_atoms_continuous_mass(atoms), .posterior_atoms_continuous_mass(atoms, NULL))
  full <- .posterior_atoms_new(matrix(c(0, 1), ncol = 1L), c(.5, .5 + 4 * eps))
  expect_identical(.posterior_atoms_continuous_mass(full, interval), 0)

  # a discrete column without declared atoms (a Bernoulli parameter) keeps its
  # remainder: its atoms are not declared
  empty <- .posterior_atoms_new()
  expect_identical(.posterior_atoms_continuous_mass(empty, points), 1)
  expect_identical(.posterior_atoms_continuous_mass(empty, interval), 1)

  # deviations beyond the constructor's tolerance keep their refusal
  expect_error(.posterior_atoms_continuous_mass(list(mass = 1 + 1e-9)),
    "Posterior atom masses must form a finite probability in [0, 1].", fixed = TRUE)
})

test_that("an all-spike ensemble whose merged atom mass rounds below one plots its atom", {

  evidence <- c(-0.41, -1.09, -2.96)
  models <- lapply(evidence, function(e) .model_probability_test_model(prior("point", list(0)), e))
  mixed <- mix_posteriors(models, "theta", list(c(TRUE, TRUE, TRUE)), seed = 1, n_samples = 50)
  atoms <- .posterior_atoms_for_column(posterior_metadata(mixed$theta, "atoms"), 1L)
  expect_true(abs(sum(atoms$mass) - 1) <= .Machine$double.eps * 8)
  continuous <- .Savage_Dickey_BF.continuous_posterior(mixed$theta, atoms)
  expect_identical(continuous$continuous_mass, 0)
  plot <- plot_posterior(mixed, "theta", plot_type = "ggplot", n_points = 32)
  expect_s3_class(plot, "ggplot")
})

test_that("a cumulative weightfunction ensemble plots the rounded reference atom", {

  wf <- prior_weightfunction("one-sided", .05, wf_cumulative(c(1, 1)))
  evidence <- c(-0.41, -1.09, -2.96)
  mixed <- mix_posteriors(lapply(evidence, function(e) .model_probability_weightfunction_model(wf, e)),
    "bias", list(c(FALSE, FALSE, FALSE)), seed = 47, n_samples = 50)
  reference <- .posterior_atoms_for_column(posterior_metadata(mixed$bias, "atoms"), 1L)
  expect_true(abs(sum(reference$mass) - 1) <= .Machine$double.eps * 8)
  plots <- plot_posterior(mixed, "omega", individual = TRUE, show_figures = 1L, plot_type = "ggplot")
  expect_s3_class(plots[[1L]], "ggplot")
})

test_that("a model without prior probability asks nothing of the formula state of a mixture", {

  skip_if_not_installed("rjags")
  # a formula fit (with and without a slope scaled by sigma), a fit of a model
  # without the formula, and a second formula fit
  set.seed(3)
  frame <- data.frame(x = stats::rnorm(40))
  data  <- list(y = 0.4 + 0.3 * frame$x + stats::rnorm(40, 0, 0.7), N = 40L)
  unit  <- prior("normal", list(0, 1))
  scaled_unit <- unit
  attr(scaled_unit, "multiply_by") <- "sigma"
  sigma <- prior("lognormal", list(0, 1))
  formula_fit <- function(slope, seed){
    JAGS_fit("model{ for(i in 1:N){ y[i] ~ dnorm(mu[i], pow(sigma, -2)) } }", data = data,
             prior_list = list(sigma = sigma), formula_list = list(mu = ~ x), formula_data_list = list(mu = frame),
             formula_prior_list = list(mu = list(intercept = unit, x = slope)),
             formula_scale_list = list(mu = list(x = TRUE)),
             chains = 1, adapt = 100, burnin = 100, sample = 200, seed = seed, silent = TRUE)
  }
  plain <- JAGS_fit("model{ for(i in 1:N){ y[i] ~ dnorm(0, pow(sigma, -2)) } }", data = data,
                    prior_list = list(sigma = sigma), chains = 1, adapt = 100, burnin = 100, sample = 200,
                    seed = 1, silent = TRUE)
  entry <- function(fit, logml, weight) list(fit = fit, marglik = bridgesampling_object(logml), prior_weights = weight)
  parameters <- c("mu_intercept", "mu_x", "sigma")
  null <- list(mu_intercept = c(FALSE, TRUE), mu_x = c(FALSE, TRUE), sigma = c(FALSE, FALSE))
  mix <- function(models, policy){
    suppressWarnings(mix_posteriors(models, parameters, null, seed = 1, n_samples = 100, on_failure = policy))
  }
  # the numbers of an output, without the priors of its models
  numbers <- function(x){
    if(is.data.frame(x)) return(lapply(x[vapply(x, is.numeric, logical(1))], as.numeric))
    if(is.numeric(x)) return(as.numeric(x))
    if(is.list(x)) return(lapply(unclass(x)[!vapply(x, is.null, logical(1))], numbers))
    NULL
  }
  downstream <- function(models, policy, mixed, formula_scale, is_null = null){
    plot_data <- function(parameter){
      plot <- plot_posterior(mixed, parameter, plot_type = "ggplot", prior = TRUE, n_samples = 500)
      lapply(seq_along(plot$layers), function(i) ggplot2::layer_data(plot, i))
    }
    set.seed(5)
    marginal_draws <- marginal_posterior(mixed, "mu_x", ~ x, n_samples = 100, prior_samples = TRUE)
    expect_s3_class(posterior_metadata(marginal_draws[[1L]], "prior_density"), "prior_density")
    list(
      inference = suppressWarnings(ensemble_inference(models, parameters, is_null, on_failure = policy)),
      table     = as.data.frame(ensemble_estimates_table(mixed, parameters)),
      original  = as.data.frame(ensemble_estimates_table(mixed, parameters, transform_scaled = TRUE,
                                                         formula_scale = formula_scale)),
      plot_x    = plot_data("mu_x"),
      plot_intercept = plot_data("mu_intercept"),
      # (the draws at each level and the numbers of their marginal prior law)
      marginal_draws = lapply(marginal_draws, function(x) list(as.numeric(x), posterior_metadata(x, "prior_density"))),
      marginal  = if(policy == "error") marginal_inference(models, "mu_x", c("mu_intercept", "mu_x"),
        is_null[c("mu_intercept", "mu_x")], ~ x, n_samples = 100, seed = 1, silent = TRUE)
    )
  }

  for(scaled in c(FALSE, TRUE)){
    first  <- formula_fit(if(scaled) scaled_unit else unit, 1)
    second <- formula_fit(if(scaled) scaled_unit else unit, 2)
    third  <- formula_fit(if(scaled) scaled_unit else unit, 3)
    first_draws <- as.matrix(first$mcmc)
    if(scaled){
      # Sigma supplies the multiplier in one model, and keeps its own
      # units in both. Read the selected rows from the fitted chains.
      other <- formula_fit(unit, 4)
      active <- list(entry(first, -50, 1), entry(other, -50, 1))
      both <- mix_posteriors(active, parameters, rep(list(c(FALSE, FALSE)), 3),
                             seed = 12, n_samples = 100)
      model <- .bt_draws_model_component(both$mu_x)
      draws <- .bt_meta_get(both$mu_x, "draw_index")
      expect_setequal(unique(model), c(1, 2))
      raw <- function(name) ifelse(model == 1, first_draws[draws, name], as.matrix(other$mcmc)[draws, name])
      sigma_draws <- raw("sigma")
      multiplier <- ifelse(model == 1, sigma_draws, 1)
      scale <- attr(first, "formula_scale")
      for(original in c(FALSE, TRUE)){
        slope <- raw("mu_x") / if(original) scale$mu$mu_x$sd else 1
        intercept <- raw("mu_intercept")
        if(original) intercept <- intercept - scale$mu$mu_x$mean * slope * multiplier
        for(applied in c(FALSE, TRUE)){
          tab <- ensemble_estimates_table(both, parameters, transform_scaled = original,
            formula_scale = scale, apply_modifiers = applied)
          expect_equal(tab["sigma", "Mean"], mean(sigma_draws))
          expect_equal(tab["(mu) intercept", "Mean"], mean(intercept))
          expect_equal(tab["(mu) x", "Mean"], mean(if(applied) slope * multiplier else slope))
        }
      }
      missing <- both
      attr(missing$sigma, "prior_list") <- NULL
      expect_error(ensemble_estimates_table(missing, parameters, apply_modifiers = TRUE),
                   class = "BayesTools_apply_modifiers_unsupported")
    }
    # weight zero (marginal likelihood finite or missing) under every policy,
    # and a failed model that 'drop' removes
    cases <- list(list(logml = -50, weight = 0, policies = c("error", "drop", "zero")),
                  list(logml = NA_real_, weight = 0, policies = c("error", "drop", "zero")),
                  list(logml = NA_real_, weight = 1, policies = "drop"))
    for(case in cases){
      for(policy in case$policies){
        info <- paste("scaled:", scaled, "logml:", case$logml, "weight:", case$weight, "policy:", policy)
        models <- list(entry(first, -50, 1), entry(plain, case$logml, case$weight))
        reference_models <- list(entry(first, -50, 1), entry(second, case$logml, case$weight))
        mixed <- mix(models, policy)
        reference <- mix(reference_models, policy)
        for(parameter in c("mu_intercept", "mu_x")){
          expect_true(all(as.numeric(mixed[[parameter]]) %in% first_draws[, parameter]), info = info)
        }
        state <- .bt_formula_state_get(mixed)
        expect_null(.bt_formula_state_validate(state))
        expect_true(isTRUE(state$models[[2L]]$inactive), info = info)
        expect_identical(state$model, rep(1L, 100L))
        expect_identical(numbers(mixed), numbers(reference), info = info)
        if(case$weight == 0 && is.finite(case$logml) || policy == "drop" && case$weight == 1){
          # (one case read back from a saved file first)
          if(scaled && policy == "error"){
            file <- tempfile(fileext = ".rds")
            saveRDS(mixed, file)
            mixed <- readRDS(file)
            unlink(file)
          }
          expect_identical(numbers(downstream(models, policy, mixed, attr(first, "formula_scale"))),
                           numbers(downstream(reference_models, policy, reference, attr(first, "formula_scale"))),
                           info = info)
        }
      }
    }
    # the inactive model first of three, before two formula fits with
    # different evidence, compared with an inactive formula fit there
    null3 <- list(mu_intercept = c(TRUE, FALSE, FALSE), mu_x = c(TRUE, FALSE, FALSE), sigma = c(FALSE, FALSE, FALSE))
    for(case in list(list(logml = -50, weight = 0, policy = "error"), list(logml = NA_real_, weight = 1, policy = "drop"))){
      info <- paste("first of three, scaled:", scaled, "policy:", case$policy)
      models <- list(entry(plain, case$logml, case$weight), entry(first, -50, 1), entry(second, -51, 1))
      reference_models <- list(entry(third, case$logml, case$weight), entry(first, -50, 1), entry(second, -51, 1))
      mixed <- suppressWarnings(mix_posteriors(models, parameters, null3, seed = 1, n_samples = 200, on_failure = case$policy))
      reference <- suppressWarnings(mix_posteriors(reference_models, parameters, null3, seed = 1, n_samples = 200,
                                                   on_failure = case$policy))
      state <- .bt_formula_state_get(mixed)
      expect_null(.bt_formula_state_validate(state))
      expect_identical(vapply(state$models, function(record) isTRUE(record$inactive), logical(1)), c(TRUE, FALSE, FALSE))
      expect_identical(tabulate(state$model, 3L)[[1L]], 0L)
      expect_identical(numbers(mixed), numbers(reference), info = info)
      expect_identical(numbers(downstream(models, case$policy, mixed, attr(first, "formula_scale"), is_null = null3)),
                       numbers(downstream(reference_models, case$policy, reference, attr(first, "formula_scale"), is_null = null3)),
                       info = info)
    }
    # a model without the formula that keeps prior probability (fine, or
    # failed under 'zero') is still refused
    for(case in list(list(logml = -50, policies = c("error", "drop", "zero")), list(logml = NA_real_, policies = "zero"))){
      for(policy in case$policies){
        condition <- tryCatch(mix(list(entry(first, -50, 1), entry(plain, case$logml, 1)), policy), error = identity)
        expect_s3_class(condition, "BayesTools_formula_transform_unavailable")
        expect_identical(condition$reason, "missing_multiplier_state")
      }
    }
  }

  # conditional = TRUE: a model is inactive only without prior probability for
  # every formula owner. The model without the formula is null for the
  # intercept and not for the slope, so it keeps prior probability for the
  # slope (failed under 'zero'), or has none for either (weight zero).
  first <- formula_fit(unit, 1)
  conditional_null <- list(mu_intercept = c(FALSE, TRUE), mu_x = c(FALSE, FALSE))
  for(owners in list(c("mu_intercept", "mu_x"), c("mu_x", "mu_intercept"))){
    info <- paste("conditional, owners:", paste(owners, collapse = ", "))
    condition <- tryCatch(suppressWarnings(mix_posteriors(list(entry(first, -50, 1), entry(plain, NA_real_, 1)), owners,
      conditional_null[owners], conditional = TRUE, seed = 1, n_samples = 100, on_failure = "zero")), error = identity)
    expect_s3_class(condition, "BayesTools_formula_transform_unavailable")
    expect_identical(condition$reason, "missing_multiplier_state", info = info)
    mixed <- mix_posteriors(list(entry(first, -50, 1), entry(plain, -50, 0)), owners, conditional_null[owners],
                            conditional = TRUE, seed = 1, n_samples = 100)
    state <- .bt_formula_state_get(mixed)
    expect_null(.bt_formula_state_validate(state))
    expect_identical(vapply(state$models, function(record) isTRUE(record$inactive), logical(1)), c(FALSE, TRUE), info = info)
  }

  # an inactive record has no prior or posterior probability and no rows
  state <- .bt_formula_state_get(mix(list(entry(first, -50, 1), entry(plain, -50, 0)), "error"))
  malformed <- state
  malformed$model[[1L]] <- 2L
  expect_match(.bt_formula_state_validate(malformed), "inactive formula model")
  # (a positive posterior probability that underflows to zero)
  posterior <- .model_probability_posterior(c(0, -1000), .model_probability_prior(c(1, 1)))
  malformed <- state
  declaration <- attr(state, "model_probability_declaration", exact = TRUE)
  declaration$posterior <- posterior$declaration
  attr(malformed, "model_probability_declaration") <- declaration
  malformed$posterior_model_probabilities <- posterior$probabilities
  malformed$posterior_log_model_probabilities <- posterior$logs
  expect_identical(malformed$posterior_model_probabilities[[2L]], 0)
  expect_match(.bt_formula_state_validate(malformed), "inactive formula model")
  expect_error(.bt_formula_fitted_rows(~ x, frame, state$models[[2L]], "mu"), "has no rows", fixed = TRUE)
})
