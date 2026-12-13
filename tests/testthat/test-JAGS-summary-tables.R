skip_if_not_test_profile("fixture")

# ============================================================================ #
# TEST FILE: JAGS Summary Tables Functions
# ============================================================================ #
#
# PURPOSE:
#   Tests for runjags_estimates_table, runjags_inference_table, and related
#   summary table generation functions.
#
# DEPENDENCIES:
#   - rjags, bridgesampling: For tests using pre-fitted models
#   - common-functions.R: temp_fits_dir, skip_if_no_fits, test_reference_table
#
# SKIP CONDITIONS:
#   - First section (empty tables): Can run on CRAN (pure R)
#   - Second section (advanced features): skip_if_no_fits()
#
# MODELS/FIXTURES:
#   - fit_formula_interaction_cont, fit_factor_treatment, fit_spike_slab_factor
#   - fit_factor_orthonormal
#
# TAGS: @evaluation, @JAGS, @summary-tables
# ============================================================================ #

REFERENCE_DIR <<- testthat::test_path("..", "results", "JAGS-summary-tables")
source(testthat::test_path("common-functions.R"))

make_adversarial_indicator_fit <- function(indicator = c(rep(1, 9900), rep(0, 100))){

  samples <- coda::mcmc(
    cbind(theta = indicator, theta_indicator = indicator),
    start = 1,
    end   = length(indicator),
    thin  = 1
  )
  fit <- structure(
    list(mcmc = coda::mcmc.list(samples), sample = length(indicator)),
    class = "BayesTools_fit"
  )
  attr(fit, "prior_list") <- list(
    theta = prior_spike_and_slab(
      prior("normal", list(0, 1)),
      prior_inclusion = prior("point", list(0.5))
    )
  )

  attach_test_parameter_map(fit)
}

make_point_vector_fit <- function(){

  samples <- coda::mcmc(
    matrix(seq_len(20L) / 10, ncol = 1L, dimnames = list(NULL, "sigma")),
    start = 1,
    end   = 20L,
    thin  = 1
  )
  fit <- structure(
    list(mcmc = coda::mcmc.list(samples), sample = 20L),
    class = "BayesTools_fit"
  )
  attr(fit, "prior_list") <- list(
    theta = prior("mpoint", list(location = 2, K = 2)),
    sigma = prior("gamma", list(2, 2))
  )

  attach_test_parameter_map(fit)
}

make_random_summary_fit <- function(formula, data, prior_random_list,
                                    extra_raw_columns = character()){

  formula_result <- JAGS_formula(
    formula = formula,
    parameter = "mu",
    data = data,
    prior_list = list(intercept = prior("normal", list(0, 1))),
    prior_random = prior_random_list
  )
  prior_list <- c(
    formula_result$prior_list,
    list(sigma = prior("gamma", list(2, 2)))
  )
  column_names <- unique(c(
    "sigma",
    names(formula_result$prior_list),
    extra_raw_columns
  ))
  samples <- matrix(
    seq_len(20L * length(column_names)) / 100,
    nrow = 20L,
    ncol = length(column_names)
  )
  colnames(samples) <- column_names
  fit <- structure(
    list(mcmc = coda::mcmc.list(coda::mcmc(samples)), sample = nrow(samples)),
    class = "BayesTools_fit"
  )
  attr(fit, "prior_list") <- prior_list
  attr(fit, "formula_design") <- list(mu = formula_result$formula_design)

  attach_test_parameter_map(fit)
}

make_raw_random_summary_fit <- function(){

  data <- data.frame(
    x = c(-1, 0, 1, 2),
    id = factor(c("a", "a", "b", "b"), levels = c("a", "b"))
  )
  formula <- ~ 1 + us(1 + x | id)
  prior_random_list <- prior_random(
    id = random_block(
      sd = prior("gamma", list(2, 2)),
      cor = prior_lkj(eta = 1),
      monitor = random_monitor(
        latent = TRUE,
        coefficients = TRUE,
        correlation = TRUE,
        lkj_primitives = TRUE
      )
    )
  )
  design <- JAGS_formula(
    formula = formula,
    parameter = "mu",
    data = data,
    prior_list = list(intercept = prior("normal", list(0, 1))),
    prior_random = prior_random_list
  )$formula_design
  random_term <- design$random_effects[[1]]
  raw_columns <- c(
    as.vector(BayesTools:::.bt_random_effect_latent_names(
      random_term,
      n_groups = random_term$n_groups,
      n_columns = random_term$n_columns
    )),
    as.vector(BayesTools:::.bt_random_effect_coefficient_names(
      random_term,
      n_groups = random_term$n_groups,
      n_columns = random_term$n_columns
    )),
    paste0(random_term$parameter_stem, "_xRE_CORx_R[1,2]"),
    paste0(random_term$parameter_stem, "_xRE_CORx_L[2,1]")
  )

  make_random_summary_fit(
    formula = formula,
    data = data,
    prior_random_list = prior_random_list,
    extra_raw_columns = raw_columns
  )
}

make_lkj_coordinate_summary_fit <- function(){

  data <- data.frame(
    group = factor(
      c("sensitivity", "specificity", "sensitivity", "specificity"),
      levels = c("sensitivity", "specificity")
    ),
    study = factor(c("a", "a", "b", "b"))
  )
  formula <- ~ 1 + us(0 + group | study)
  prior_random_list <- prior_random(
    study = random_block(
      sd = prior("gamma", list(2, 2)),
      covariance = random_covariance(cor = prior_lkj(eta = 1)),
      monitor = random_monitor(
        correlation = TRUE,
        lkj_primitives = TRUE
      ),
      contrasts = c(group = "independent")
    )
  )
  design <- JAGS_formula(
    formula = formula,
    parameter = "mu",
    data = data,
    prior_list = list(intercept = prior("normal", list(0, 1))),
    prior_random = prior_random_list
  )$formula_design
  random_term <- design$random_effects[[1L]]
  stem <- random_term$parameter_stem
  R_names <- paste0(
    stem,
    "_xRE_CORx_R[",
    c("1,1", "1,2", "2,1", "2,2"),
    "]"
  )
  L_names <- paste0(
    stem,
    "_xRE_CORx_L[",
    c("1,1", "1,2", "2,1", "2,2"),
    "]"
  )
  coordinate_names <- c(
    random_term$correlation$primitive_names,
    random_term$correlation$cpc_names
  )
  fit <- make_random_summary_fit(
    formula = formula,
    data = data,
    prior_random_list = prior_random_list,
    extra_raw_columns = c(
      random_term$sd_parameter_names,
      R_names,
      L_names,
      coordinate_names
    )
  )

  samples <- as.matrix(coda::as.mcmc.list(fit)[[1L]])
  rho <- seq(-0.8, -0.4, length.out = nrow(samples))
  samples[, R_names] <- cbind(1, rho, rho, 1)
  samples[, L_names] <- cbind(1, 0, rho, sqrt(1 - rho^2))
  samples[, random_term$correlation$primitive_names] <- (rho + 1) / 2
  samples[, random_term$correlation$cpc_names] <- rho
  replace_test_projection_draws(fit, coda::mcmc.list(coda::mcmc(samples)))
}

make_two_block_random_summary_fit <- function(){

  data <- data.frame(
    id = factor(c("a", "a", "b", "b"), levels = c("a", "b")),
    site = factor(c("s1", "s2", "s1", "s2"), levels = c("s1", "s2"))
  )
  make_random_summary_fit(
    formula = ~ 1 +
      random(1 | id, name = "id", covariance = "diag") +
      random(1 | site, name = "site", covariance = "diag"),
    data = data,
    prior_random_list = prior_random(
      id = random_block(sd = prior("gamma", list(2, 2))),
      site = random_block(sd = prior("gamma", list(2, 2)))
    )
  )
}

make_row_indexed_external_random_summary_fit <- function(){

  data <- data.frame(
    study = factor(c("s1", "s1", "s2", "s2")),
    drug = factor(c("a", "b", "a", "b"))
  )
  formula_result <- JAGS_formula(
    formula = ~ 1 +
      random(1 | study, name = "study", covariance = "diag") +
      random(1 | drug, name = "drug", covariance = "diag"),
    parameter = "mu",
    data = data,
    prior_list = list(intercept = prior("normal", list(0, 1))),
    prior_random = prior_random(
      allocation = random_variance_allocation(name = "allocation",
        sd_source = random_sd_source("tau", shape = "row"),
        weights = prior("dirichlet", list(alpha = c(2, 3)))
      )
    )
  )

  random_terms <- formula_result$formula_design$random_effects
  latent_columns <- unlist(lapply(random_terms, function(random_term){
    as.vector(BayesTools:::.bt_random_effect_latent_names(
      random_term,
      n_groups = random_term$n_groups,
      n_columns = random_term$n_columns
    ))
  }), use.names = FALSE)
  allocation <- formula_result$formula_design$random_allocations[[1]]
  allocation_columns <- paste0(
    allocation$weight_name,
    "[",
    seq_along(allocation$terms),
    "]"
  )

  column_names <- unique(c(
    "sigma",
    "mu_intercept",
    allocation_columns,
    paste0("tau[", seq_len(nrow(data)), "]"),
    latent_columns
  ))
  samples <- matrix(
    seq_len(20L * length(column_names)) / 100,
    nrow = 20L,
    ncol = length(column_names)
  )
  colnames(samples) <- column_names
  samples[, allocation_columns[1]] <- 0.25
  samples[, allocation_columns[2]] <- 0.75

  fit <- structure(
    list(mcmc = coda::mcmc.list(coda::mcmc(samples)), sample = nrow(samples)),
    class = "BayesTools_fit"
  )
  attr(fit, "prior_list") <- c(
    formula_result$prior_list,
    list(sigma = prior("gamma", list(2, 2)))
  )
  attr(fit, "formula_design") <- list(mu = formula_result$formula_design)

  attach_test_parameter_map(fit)
}

expect_summary_row_order <- function(table, rows) {
  expect_equal(rownames(table), rows)
}

expect_summary_matches_samples <- function(table, samples,
                                           probs = c(0.025, 0.5, 0.975),
                                           tolerance = 1e-12) {

  samples <- as.matrix(samples)
  estimate_columns <- c("Mean", "SD", as.character(probs))

  expect_equal(rownames(table), colnames(samples))
  expect_true(all(estimate_columns %in% colnames(table)))

  quantiles <- if(length(probs) > 0L){
    values <- lapply(probs, function(prob) {
      apply(samples, 2, stats::quantile, probs = prob, na.rm = TRUE, names = FALSE)
    })
    values <- do.call(cbind, values)
    colnames(values) <- as.character(probs)
    values
  }else{
    matrix(numeric(), nrow = ncol(samples), ncol = 0L)
  }

  expected <- cbind(
    "Mean" = apply(samples, 2, mean, na.rm = TRUE),
    "SD" = apply(samples, 2, stats::sd, na.rm = TRUE),
    quantiles
  )
  rownames(expected) <- colnames(samples)

  inclusion_rows <- grepl(" (inclusion", rownames(expected), fixed = TRUE)
  quantities <- attr(table, "quantities", exact = TRUE)
  if(!is.null(quantities)){
    expect_identical(quantities$row, rownames(expected))
    declared_inclusion <- vapply(quantities$label_parts, function(parts){
      is.list(parts) && (
        (!is.null(parts$inclusion) && !is.na(parts$inclusion)) ||
          identical(parts$random$quantity, "inclusion")
      )
    }, logical(1))
    inclusion_rows <- inclusion_rows | declared_inclusion
  }
  expected[inclusion_rows, setdiff(estimate_columns, "Mean")] <- NA_real_

  actual <- as.matrix(table[, estimate_columns, drop = FALSE])
  storage.mode(actual) <- "numeric"

  expect_equal(actual, expected, tolerance = tolerance)
}

test_that("numeric summary oracles reject finite value mutations", {

  samples <- matrix(c(0.75, 1.25, 1.75), ncol = 1L,
                    dimnames = list(NULL, "theta"))
  table <- data.frame(Mean = 1.25, SD = 0.5, row.names = "theta")
  expect_summary_matches_samples(table, samples, probs = numeric())
  mutated <- table
  mutated$Mean <- 125
  expect_identical(
    stochastic_reference_signature(capture.output(print(table))),
    stochastic_reference_signature(capture.output(print(mutated)))
  )
  expect_stochastic_table_invariants(mutated)
  mutation_problems <- expectation_problems(
    expect_summary_matches_samples(mutated, samples, probs = numeric())
  )
  expect_length(mutation_problems, 1L)

  inclusion_label <- "(mu) allocation: inclusion(study)"
  inclusion_samples <- matrix(c(0, 1, 0), ncol = 1L,
                              dimnames = list(NULL, inclusion_label))
  inclusion_table <- data.frame(Mean = 1 / 3, SD = NA_real_,
                                row.names = inclusion_label)
  inclusion_parts <- .bt_label_parts(
    "allocation", formula_parameter = "mu",
    random = list(owner = "allocation", quantity = "inclusion",
                  arguments = "study", display_arguments = "study")
  )
  attr(inclusion_table, "quantities") <- .bt_table_quantities(
    inclusion_label, list(inclusion_parts)
  )
  expect_summary_matches_samples(inclusion_table, inclusion_samples,
                                 probs = numeric())

  declared_probabilities <- c(prior_prob = 1, post_prob = 1)
  inference <- models_inference(list(list(
    fit = NULL, marglik = bridgesampling_object(-1), prior_weights = 1
  )))[[1L]][["inference"]]
  expect_identical(unlist(inference[names(declared_probabilities)]),
                   declared_probabilities)
  probability_table <- as.data.frame(as.list(declared_probabilities))
  altered_probability_table <- probability_table
  altered_probability_table$prior_prob <- 0.75
  expect_identical(
    stochastic_reference_signature(capture.output(print(probability_table))),
    stochastic_reference_signature(capture.output(print(altered_probability_table)))
  )
  expect_stochastic_table_invariants(altered_probability_table)
  expect_failure(expect_equal(
    unlist(altered_probability_table[names(declared_probabilities)]),
    unlist(inference[names(declared_probabilities)]),
    tolerance = 0
  ))
})

# ============================================================================ #
# SECTION 1: Test Empty Tables
# ============================================================================ #
test_that("Empty summary tables work correctly", {

  runjags_summary_empty <- runjags_estimates_empty_table()

  expect_equal(nrow(runjags_summary_empty), 0, ignore_attr = TRUE)

  # Test that empty tables have correct structure
  expect_s3_class(runjags_summary_empty, "BayesTools_table")

  test_reference_table(runjags_summary_empty, "empty_runjags_estimates.txt", "Empty runjags_estimates table mismatch")
})


test_that("runjags_inference_table reports known BF error percent in adversarial near-boundary case", {

  fit <- make_adversarial_indicator_fit()

  known_post_prob <- 0.99
  known_mcse      <- 0.0025
  expected_BF     <- (known_post_prob / (1 - known_post_prob)) / (0.5 / (1 - 0.5))
  expected_error  <- 100 * known_mcse / (known_post_prob * (1 - known_post_prob))

  testthat::local_mocked_bindings(
    .indicator_MCMC_summary = function(indicator_list){
      list(
        post_prob     = known_post_prob,
        MCMC_error    = known_mcse,
        MCMC_SD_error = NA_real_,
        ESS           = 1600,
        visits        = sum(unlist(indicator_list)),
        n_samples     = length(unlist(indicator_list))
      )
    },
    .package = "BayesTools"
  )

  inference <- runjags_inference_table(fit, BF_diagnostics = TRUE)

  expect_equal(as.numeric(inference["theta", "prior_prob"]), 0.5)
  expect_equal(as.numeric(inference["theta", "post_prob"]), known_post_prob)
  expect_equal(as.numeric(inference["theta", "inclusion_BF"]), expected_BF)
  expect_equal(as.numeric(inference["theta", "MCMC_error"]), known_mcse)
  expect_equal(as.numeric(inference["theta", "BF_error_percent"]), expected_error)
  expect_gt(as.numeric(inference["theta", "BF_error_percent"]), 25)

  inference_BF01 <- runjags_inference_table(fit, BF_diagnostics = TRUE, BF01 = TRUE)
  expect_equal(as.numeric(inference_BF01["theta", "inclusion_BF"]), 1 / expected_BF)
  expect_equal(as.numeric(inference_BF01["theta", "BF_error_percent"]), expected_error)
  expect_equal(attr(inference_BF01[["BF_error_percent"]], "name"), "error%(Exclusion BF)")

  test_reference_table(inference, "runjags_inference_adversarial_diagnostics.txt", "Adversarial BF diagnostics table mismatch")
  test_reference_table(inference_BF01, "runjags_inference_adversarial_diagnostics_BF01.txt", "Adversarial BF01 diagnostics table mismatch")
})


test_that("runjags_inference_table supports selected BF diagnostics from arguments and options", {

  fit <- make_adversarial_indicator_fit()

  inference_ess <- runjags_inference_table(fit, BF_diagnostic_columns = "ESS")
  expect_equal(colnames(inference_ess), c("prior_prob", "post_prob", "inclusion_BF", "ESS"))
  expect_equal(attr(inference_ess, "type"), c("prior_prob", "post_prob", "inclusion_BF", "ESS"))
  expect_null(attr(inference_ess, "footnotes"))
  expect_true(is.finite(as.numeric(inference_ess["theta", "ESS"])))

  inference_none <- runjags_inference_table(fit, BF_diagnostic_columns = FALSE)
  expect_equal(colnames(inference_none), c("prior_prob", "post_prob", "inclusion_BF"))
  expect_equal(attr(inference_none, "type"), c("prior_prob", "post_prob", "inclusion_BF"))

  old_options <- options(BayesTools.JAGS_BF_diagnostic_columns = c("MCMC_error", "BF_error_percent"))
  on.exit(options(old_options), add = TRUE)

  inference_option <- runjags_inference_table(fit)
  expect_equal(colnames(inference_option), c("prior_prob", "post_prob", "inclusion_BF", "MCMC_error", "BF_error_percent"))
  expect_equal(attr(inference_option, "type"), c("prior_prob", "post_prob", "inclusion_BF", "MCMC_error", "BF_error"))
  expect_equal(attr(inference_option[["MCMC_error"]], "name"), "error(Post. prob.)")
  expect_equal(attr(inference_option[["BF_error_percent"]], "name"), "error%(Inclusion BF)")
  expect_null(attr(inference_option, "footnotes"))
})

test_that("raw random-effect table filtering honors semantic aliases", {


  fit <- make_raw_random_summary_fit()
  raw_samples <- JAGS_estimates_table(
    fit,
    random_effects_summary = "raw",
    return_samples = TRUE
  )
  expect_true(any(grepl("z\\(", colnames(raw_samples))))
  expect_true(any(grepl("coef\\(", colnames(raw_samples))))
  expect_true(any(grepl("cor\\(", colnames(raw_samples))))

  removed_random <- JAGS_estimates_table(
    fit,
    random_effects_summary = "raw",
    remove_parameters = "random",
    return_samples = TRUE
  )
  expect_false(any(grepl("z\\(", colnames(removed_random))))
  expect_false(any(grepl("coef\\(", colnames(removed_random))))
  expect_false(any(grepl("cor\\(", colnames(removed_random))))
  expect_true(any(grepl("intercept", colnames(removed_random), fixed = TRUE)))
  expect_true("sigma" %in% colnames(removed_random))
})

test_that("standard random summaries replace LKJ coordinates with semantic rows", {


  fit <- make_lkj_coordinate_summary_fit()
  raw <- JAGS_estimates_table(
    fit,
    keep_parameters = "random",
    random_effects_summary = "raw",
    return_samples = TRUE
  )
  # raw rows of the LKJ primitives are labelled by their component pair
  expect_true("(mu) lkj_u(group[sensitivity],group[specificity] | study)" %in% colnames(raw))
  expect_true("(mu) lkj_cpc(group[sensitivity],group[specificity] | study)" %in% colnames(raw))

  location <- JAGS_estimates_table(
    fit,
    keep_formulas = "mu",
    random_effects_summary = "none",
    formula_prefix = FALSE,
    return_samples = TRUE
  )
  expect_identical(colnames(location), "intercept")

  expected_standard <- c(
    "sd(group[sensitivity])",
    "sd(group[specificity])",
    "cor(group[sensitivity],group[specificity])"
  )
  expected_full <- c(
    "sd(group[sensitivity])",
    "var(group[sensitivity])",
    "sd(group[specificity])",
    "var(group[specificity])",
    "cor(group[sensitivity],group[specificity])"
  )
  standard <- JAGS_estimates_table(
    fit,
    keep_parameters = "random",
    random_effects_summary = "standard",
    formula_prefix = FALSE,
    return_samples = TRUE
  )
  full <- JAGS_estimates_table(
    fit,
    keep_parameters = "random",
    random_effects_summary = "full",
    formula_prefix = FALSE,
    return_samples = TRUE
  )
  expect_identical(colnames(standard), expected_standard)
  expect_identical(colnames(full), expected_full)
})

test_that("keep_random_effects preserves selected random rows with keep_parameters", {


  fit <- make_two_block_random_summary_fit()
  kept <- JAGS_estimates_table(
    fit,
    keep_parameters = "sigma",
    keep_random_effects = "id",
    return_samples = TRUE
  )

  expect_true("sigma" %in% colnames(kept))
  expect_true("(mu) id: sd(intercept)" %in% colnames(kept))
  expect_false("(mu) site: sd(intercept)" %in% colnames(kept))
})

test_that("random summaries use the canonical owner-and-quantity labels", {


  fit <- make_two_block_random_summary_fit()
  summary <- JAGS_estimates_table(
    fit,
    keep_parameters = "random",
    return_samples = TRUE
  )

  expect_identical(
    colnames(summary),
    c("(mu) id: sd(intercept)", "(mu) site: sd(intercept)")
  )
})


test_that("row-indexed external random SD summaries survive the public estimates wrapper", {


  fit <- make_row_indexed_external_random_summary_fit()
  allocation_rows <- c(
    "(mu) allocation: var_prop(study)",
    "(mu) allocation: var_prop(drug)"
  )
  scalar_sd_pattern <- "^\\(mu\\) [^:]+: sd\\("

  for(summary_mode in c("standard", "full")){
    summary_table <- JAGS_estimates_table(
      fit,
      random_effects_summary = summary_mode
    )

    expect_true(all(allocation_rows %in% rownames(summary_table)))
    expect_false(any(grepl(scalar_sd_pattern, rownames(summary_table))))
  }

  raw_samples <- JAGS_estimates_table(
    fit,
    random_effects_summary = "raw",
    return_samples = TRUE
  )
  expect_true(any(grepl("^\\(mu\\) z\\(", colnames(raw_samples))))
  expect_false(any(grepl("allocation: var_prop\\(", colnames(raw_samples))))
  expect_false(any(grepl(scalar_sd_pattern, colnames(raw_samples))))

  none_samples <- JAGS_estimates_table(
    fit,
    random_effects_summary = "none",
    return_samples = TRUE
  )
  expect_false(any(grepl("^\\(mu\\) z\\(", colnames(none_samples))))
  expect_false(any(grepl("allocation: var_prop\\(", colnames(none_samples))))
  expect_false(any(grepl(scalar_sd_pattern, colnames(none_samples))))

  kept_random <- JAGS_estimates_table(
    fit,
    keep_parameters = "random",
    return_samples = TRUE
  )
  expect_true(all(allocation_rows %in% colnames(kept_random)))
  expect_false("sigma" %in% colnames(kept_random))
  expect_false(any(grepl("intercept", colnames(kept_random), fixed = TRUE)))
  expect_false(any(grepl(scalar_sd_pattern, colnames(kept_random))))
})

test_that("runjags_inference_table propagates real indicator MCSE to BF error percent", {

  fit       <- make_adversarial_indicator_fit()
  inference <- runjags_inference_table(fit, BF_diagnostics = TRUE)

  post_prob      <- as.numeric(inference["theta", "post_prob"])
  prior_prob     <- as.numeric(inference["theta", "prior_prob"])
  expected_BF    <- (post_prob / (1 - post_prob)) / (prior_prob / (1 - prior_prob))
  expected_error <- 100 * as.numeric(inference["theta", "MCMC_error"]) / (post_prob * (1 - post_prob))

  expect_equal(post_prob, 0.99)
  expect_equal(prior_prob, 0.5)
  expect_equal(as.numeric(inference["theta", "inclusion_BF"]), expected_BF)
  expect_true(is.finite(as.numeric(inference["theta", "MCMC_error"])))
  expect_equal(as.numeric(inference["theta", "BF_error_percent"]), expected_error, tolerance = 1e-12)
})


# ============================================================================ #
# SECTION 2: Test Advanced Features (Transformations, Formula Handling, etc.)
# ============================================================================ #
test_that("Summary table advanced features work correctly", {

  skip_if_not_installed("rjags")
  skip_if_not_installed("bridgesampling")
  skip_if_no_fits()

  # Use fit_formula_interaction_cont for testing advanced features
  # This model has continuous interactions and formulas
  fit_complex <- readRDS(file.path(temp_fits_dir, "fit_formula_interaction_cont.RDS"))

  # Test 1: Parameter transformations
  runjags_summary_transform <- runjags_estimates_table(
    fit_complex,
    transformations = list("mu_intercept" = list(fun = exp))
  )

  # Test 2: Formula handling with prefix
  runjags_summary_prefix_true <- runjags_estimates_table(fit_complex, formula_prefix = TRUE)
  runjags_summary_prefix_false <- runjags_estimates_table(fit_complex, formula_prefix = FALSE)

  # Test 3: Conditional vs unconditional
  runjags_summary_conditional <- runjags_estimates_table(fit_complex, conditional = TRUE)
  runjags_summary_unconditional <- runjags_estimates_table(fit_complex, conditional = FALSE)

  # Test 4: Factor transformations (use fit_factor_treatment for this)
  fit_factor <- readRDS(file.path(temp_fits_dir, "fit_factor_treatment.RDS"))

  runjags_summary_factor <- runjags_estimates_table(fit_factor)

  # Test 5: Use fit with spike and slab
  fit_spike <- readRDS(file.path(temp_fits_dir, "fit_spike_slab_factor.RDS"))

  runjags_summary_spike <- runjags_estimates_table(fit_spike)
  runjags_inference_spike <- runjags_inference_table(fit_spike)
  runjags_inference_spike_diagnostics <- runjags_inference_table(fit_spike, BF_diagnostics = TRUE)
  inclusion_rows <- grepl("(inclusion)", rownames(runjags_summary_spike), fixed = TRUE)
  expect_true(any(inclusion_rows))
  expect_true(any(is.finite(runjags_summary_spike[inclusion_rows, "MCMC_error"])))
  expect_true(any(is.finite(runjags_summary_spike[inclusion_rows, "ESS"])))
  expect_equal(colnames(runjags_inference_spike_diagnostics), c("prior_prob", "post_prob", "inclusion_BF", "ESS", "MCMC_error", "BF_error_percent"))
  expect_equal(attr(runjags_inference_spike_diagnostics[["BF_error_percent"]], "name"), "error%(Inclusion BF)")
  expect_null(attr(runjags_inference_spike_diagnostics, "footnotes"))

  runjags_inference_spike_log_BF01 <- runjags_inference_table(fit_spike, BF_diagnostics = TRUE, logBF = TRUE, BF01 = TRUE)
  expect_equal(as.numeric(runjags_inference_spike_log_BF01[["inclusion_BF"]]), log(1 / as.numeric(runjags_inference_spike_diagnostics[["inclusion_BF"]])), tolerance = 1e-10)
  expect_equal(as.numeric(runjags_inference_spike_log_BF01[["BF_error_percent"]]), as.numeric(runjags_inference_spike_diagnostics[["BF_error_percent"]]), tolerance = 1e-10)
  expect_equal(attr(runjags_inference_spike_log_BF01[["BF_error_percent"]], "name"), "error%(Exclusion BF)")

  # Test 6: Orthonormal contrast transformations to differences from the mean
  fit_orthonormal <- readRDS(file.path(temp_fits_dir, "fit_factor_orthonormal.RDS"))

  runjags_summary_orthonormal  <- suppressMessages(runjags_estimates_table(fit_orthonormal, transform_factors = TRUE))
  runjags_summary_orthonormal2 <- suppressMessages(runjags_estimates_table(fit_orthonormal, transform_factors = TRUE,
                                                                          transformations = list("p1" = list(fun = exp))))

  # Test 7: Custom transformations with transform_factors = FALSE
  # Use a model with factor parameters for transformation testing
  runjags_summary_custom_transform <- suppressMessages(runjags_estimates_table(
    fit_factor,
    transform_factors = FALSE,
    transformations = list("mu_x_fac3t[2]" = list(fun = exp))
  ))

  # Test 8: Conditional with remove_inclusion
  runjags_summary_remove_inclusion <- suppressMessages(runjags_estimates_table(
    fit_spike,
    transform_factors = TRUE,
    conditional = TRUE,
    remove_inclusion = TRUE
  ))

  # Test 9: Conditional estimates with mixture priors
  complex_optional_fit_files <- file.path(
    temp_fits_dir,
    c("fit_complex_bias.RDS", "fit_complex_mixed.RDS")
  )
  has_complex_optional_fits <- all(file.exists(complex_optional_fit_files))
  if (has_complex_optional_fits) {
    fit_complex_bias  <- readRDS(complex_optional_fit_files[[1]])
    fit_complex_mixed <- readRDS(complex_optional_fit_files[[2]])
    runjags_summary_complex2 <- runjags_estimates_table(fit_complex_bias, conditional = TRUE)
    runjags_summary_complex3 <- runjags_estimates_table(fit_complex_mixed, conditional = TRUE, apply_modifiers = FALSE)
  }

  # Recompute the estimate columns from the same current posterior draws. The
  # fixture cache is stochastic, so these algebraic checks replace cached
  # point estimates while retaining exact schema checks below.
  runjags_samples_transform <- runjags_estimates_table(
    fit_complex,
    transformations = list("mu_intercept" = list(fun = exp)),
    return_samples = TRUE
  )
  runjags_samples_prefix_true <- runjags_estimates_table(
    fit_complex,
    formula_prefix = TRUE,
    return_samples = TRUE
  )
  runjags_samples_prefix_false <- runjags_estimates_table(
    fit_complex,
    formula_prefix = FALSE,
    return_samples = TRUE
  )
  runjags_samples_conditional <- runjags_estimates_table(
    fit_complex,
    conditional = TRUE,
    return_samples = TRUE
  )
  runjags_samples_unconditional <- runjags_estimates_table(
    fit_complex,
    conditional = FALSE,
    return_samples = TRUE
  )
  runjags_samples_factor <- runjags_estimates_table(
    fit_factor,
    return_samples = TRUE
  )
  runjags_samples_spike <- runjags_estimates_table(
    fit_spike,
    return_samples = TRUE
  )
  runjags_samples_orthonormal <- suppressMessages(runjags_estimates_table(
    fit_orthonormal,
    transform_factors = TRUE,
    return_samples = TRUE
  ))
  runjags_samples_orthonormal2 <- suppressMessages(runjags_estimates_table(
    fit_orthonormal,
    transform_factors = TRUE,
    transformations = list("p1" = list(fun = exp)),
    return_samples = TRUE
  ))
  runjags_samples_custom_transform <- suppressMessages(runjags_estimates_table(
    fit_factor,
    transform_factors = FALSE,
    transformations = list("mu_x_fac3t[2]" = list(fun = exp)),
    return_samples = TRUE
  ))
  runjags_samples_remove_inclusion <- suppressMessages(runjags_estimates_table(
    fit_spike,
    transform_factors = TRUE,
    conditional = TRUE,
    remove_inclusion = TRUE,
    return_samples = TRUE
  ))
  if (has_complex_optional_fits) {
    runjags_samples_complex2 <- runjags_estimates_table(
      fit_complex_bias,
      conditional = TRUE,
      return_samples = TRUE
    )
    runjags_samples_complex3 <- runjags_estimates_table(
      fit_complex_mixed,
      conditional = TRUE,
      apply_modifiers = FALSE,
      return_samples = TRUE
    )
  }

  # Test basic properties
  expect_s3_class(runjags_summary_transform, "BayesTools_table")
  expect_s3_class(runjags_summary_prefix_true, "BayesTools_table")
  expect_s3_class(runjags_summary_prefix_false, "BayesTools_table")
  expect_s3_class(runjags_summary_conditional, "BayesTools_table")
  expect_s3_class(runjags_summary_unconditional, "BayesTools_table")
  expect_s3_class(runjags_summary_factor, "BayesTools_table")
  expect_s3_class(runjags_summary_spike, "BayesTools_table")
  expect_s3_class(runjags_inference_spike, "BayesTools_table")
  expect_s3_class(runjags_summary_orthonormal, "BayesTools_table")
  expect_s3_class(runjags_summary_orthonormal2, "BayesTools_table")
  expect_s3_class(runjags_summary_custom_transform, "BayesTools_table")
  expect_s3_class(runjags_summary_remove_inclusion, "BayesTools_table")
  if (has_complex_optional_fits) {
    expect_s3_class(runjags_summary_complex2, "BayesTools_table")
    expect_s3_class(runjags_summary_complex3, "BayesTools_table")
  }

  # Test that row names differ with different formula_prefix settings
  expect_false(identical(rownames(runjags_summary_prefix_true),
                        rownames(runjags_summary_prefix_false)))

  # Test that remove_inclusion reduces the number of rows
  expect_true(nrow(runjags_summary_remove_inclusion) <= nrow(runjags_summary_spike))

  # Semantic companions for the presentation snapshots below.
  expected_formula_rows_prefixed <- c(
    "(mu) intercept",
    "(mu) x_cont1",
    "(mu) x_cont2",
    "(mu) x_cont1:x_cont2",
    "sigma"
  )
  expected_formula_rows_unprefixed <- c(
    "intercept",
    "x_cont1",
    "x_cont2",
    "x_cont1:x_cont2",
    "sigma"
  )

  expect_summary_row_order(runjags_summary_prefix_true, expected_formula_rows_prefixed)
  expect_summary_row_order(runjags_summary_prefix_false, expected_formula_rows_unprefixed)
  expect_summary_row_order(runjags_summary_transform, expected_formula_rows_prefixed)
  expect_summary_matches_samples(runjags_summary_prefix_true, runjags_samples_prefix_true)
  expect_summary_matches_samples(runjags_summary_prefix_false, runjags_samples_prefix_false)
  expect_summary_matches_samples(runjags_summary_transform, runjags_samples_transform)
  expect_equal(attr(runjags_summary_prefix_true, "parameters"),
               c("mu_intercept", "mu_x_cont1", "mu_x_cont2", "mu_x_cont1__xXx__x_cont2", "sigma"))

  expect_equal(colnames(runjags_summary_conditional), c("Mean", "SD", "0.025", "0.5", "0.975"))
  expect_equal(attr(runjags_summary_conditional, "type"), rep("estimate", 5))
  expect_summary_matches_samples(runjags_summary_conditional, runjags_samples_conditional)
  expect_true(all(c("MCMC_error", "MCMC_SD_error", "ESS", "R_hat") %in% colnames(runjags_summary_unconditional)))
  expect_equal(attr(runjags_summary_unconditional, "type"),
               c(rep("estimate", 5), "MCMC_error", "MCMC_SD_error", "ESS", "R_hat"))
  expect_summary_matches_samples(runjags_summary_unconditional, runjags_samples_unconditional)

  expect_summary_row_order(runjags_summary_factor, "p1[2]")
  expect_summary_matches_samples(runjags_summary_factor, runjags_samples_factor)

  expect_summary_row_order(runjags_summary_spike, c("beta (inclusion)", "beta{1}", "beta{2}"))
  expect_summary_matches_samples(runjags_summary_spike, runjags_samples_spike)
  expect_equal(rownames(runjags_inference_spike), "beta")
  spike_prior_prob <- as.numeric(runjags_inference_spike["beta", "prior_prob"])
  spike_post_prob <- as.numeric(runjags_inference_spike["beta", "post_prob"])
  expected_spike_BF <- (spike_post_prob / (1 - spike_post_prob)) /
    (spike_prior_prob / (1 - spike_prior_prob))
  expect_equal(spike_prior_prob, 0.5)
  expect_true(spike_post_prob >= 0 && spike_post_prob <= 1)
  expect_equal(
    spike_post_prob,
    as.numeric(runjags_summary_spike["beta (inclusion)", "Mean"]),
    tolerance = 1e-12
  )
  expect_equal(
    as.numeric(runjags_inference_spike["beta", "inclusion_BF"]),
    expected_spike_BF,
    tolerance = 1e-12
  )

  expect_summary_row_order(runjags_summary_orthonormal, c("p1[dif: 1]", "p1[dif: 2]", "p1[dif: 3]"))
  expect_summary_matches_samples(runjags_summary_orthonormal, runjags_samples_orthonormal)
  expect_summary_matches_samples(runjags_summary_orthonormal2, runjags_samples_orthonormal2)
  expect_equal(sum(as.numeric(runjags_summary_orthonormal[,"Mean"])), 0, tolerance = 1e-12)

  expect_summary_row_order(runjags_summary_remove_inclusion, c("beta[dif: 1]", "beta[dif: 2]", "beta[dif: 3]"))
  expect_false(any(grepl("inclusion", rownames(runjags_summary_remove_inclusion), fixed = TRUE)))
  expect_equal(colnames(runjags_summary_remove_inclusion), c("Mean", "SD", "0.025", "0.5", "0.975"))
  expect_summary_matches_samples(runjags_summary_custom_transform, runjags_samples_custom_transform)
  expect_summary_matches_samples(runjags_summary_remove_inclusion, runjags_samples_remove_inclusion)

  test_reference_table_stochastic(runjags_summary_transform, "advanced_transform.txt", "Transform table mismatch")
  test_reference_table_stochastic(runjags_summary_prefix_true, "advanced_formula_prefix_true.txt", "Formula prefix true table mismatch")
  test_reference_table_stochastic(runjags_summary_prefix_false, "advanced_formula_prefix_false.txt", "Formula prefix false table mismatch")
  test_reference_table_stochastic(runjags_summary_conditional, "advanced_conditional.txt", "Conditional table mismatch")
  test_reference_table_stochastic(runjags_summary_unconditional, "advanced_unconditional.txt", "Unconditional table mismatch")
  test_reference_table_stochastic(runjags_summary_factor, "advanced_factor_treatment.txt", "Factor treatment table mismatch")
  test_reference_table_stochastic(runjags_summary_spike, "advanced_spike_slab_estimates.txt", "Spike slab estimates table mismatch")
  test_reference_table_stochastic(runjags_inference_spike, "advanced_spike_slab_inference.txt", "Spike slab inference table mismatch")
  test_reference_table_stochastic(runjags_summary_orthonormal, "advanced_orthonormal_transform.txt", "Orthonormal transform table mismatch")
  test_reference_table_stochastic(runjags_summary_orthonormal2, "advanced_orthonormal_transform2.txt", "Orthonormal transform2 table mismatch")
  test_reference_table_stochastic(runjags_summary_custom_transform, "advanced_custom_transform.txt", "Custom transform table mismatch")
  test_reference_table_stochastic(runjags_summary_remove_inclusion, "advanced_remove_inclusion.txt", "Remove inclusion table mismatch")
  if (has_complex_optional_fits) {
    expect_summary_row_order(
      runjags_summary_complex2,
      c("mu", "bias (inclusion)", "omega[0,0.025]", "omega[0.025,0.05]",
        "omega[0.05,0.975]", "omega[0.975,1]", "PET", "PEESE")
    )
    expect_summary_matches_samples(runjags_summary_complex2, runjags_samples_complex2)

    pet_sample_count <- sum(!is.na(runjags_samples_complex2[, "PET"]))
    conditional_warnings <- attr(runjags_summary_complex2, "warnings")
    if (is.null(conditional_warnings)) {
      conditional_warnings <- character()
    }
    if (pet_sample_count == 0) {
      expected_pet_warning <- paste0(
        "Conditional summary for PET parameter could not be computed ",
        "due to no posterior samples."
      )
      expect_true(expected_pet_warning %in% conditional_warnings)
    } else if (pet_sample_count <= 500) {
      expected_pet_warning <- sprintf(
        "Conditional summary for PET is based on %i samples.",
        pet_sample_count
      )
      expect_true(expected_pet_warning %in% conditional_warnings)
    } else {
      expect_false(any(startsWith(conditional_warnings, "Conditional summary for PET")))
    }

    expect_summary_row_order(
      runjags_summary_complex3,
      c("(mu) intercept (inclusion)", "(mu) intercept",
        "(mu) x_cont1 (inclusion)", "(mu) x_cont1",
        "(mu) x_fac2t (inclusion)", "(mu) x_fac2t{1}",
        "(mu) x_fac3t (inclusion)", "(mu) x_fac3t{1}", "(mu) x_fac3t{2}",
        "sigma (inclusion: normal)", "sigma (inclusion: lognormal)",
        "sigma[normal]", "sigma[lognormal]", "bias (inclusion)",
        "omega[0,0.025]", "omega[0.025,0.05]", "omega[0.05,0.975]",
        "omega[0.975,1]", "PET")
    )
    expect_summary_matches_samples(runjags_summary_complex3, runjags_samples_complex3)
    expect_equal(
      sum(as.numeric(runjags_summary_complex3[c("sigma (inclusion: normal)", "sigma (inclusion: lognormal)"), "Mean"])),
      1,
      tolerance = 1e-12
    )

    test_reference_table_stochastic(runjags_summary_complex2, "runjags_summary_complex2.txt", "Custom probs table mismatch")
    test_reference_table_stochastic(runjags_summary_complex3, "runjags_summary_complex3.txt", "Custom probs table mismatch")
  }

  # Removal of formula and parameter names
  fit_dual_param  <- readRDS(file.path(temp_fits_dir, "fit_dual_param_regression.RDS"))

  runjags_summary_removal_01 <- JAGS_estimates_table(fit_dual_param)
  runjags_summary_removal_02 <- JAGS_estimates_table(fit_dual_param, remove_formulas = "mu")
  runjags_summary_removal_03 <- JAGS_estimates_table(fit_dual_param, keep_formulas = "log_sigma")
  runjags_samples_removal_01 <- JAGS_estimates_table(fit_dual_param, return_samples = TRUE)
  runjags_samples_removal_02 <- JAGS_estimates_table(
    fit_dual_param,
    remove_formulas = "mu",
    return_samples = TRUE
  )
  runjags_samples_removal_03 <- JAGS_estimates_table(
    fit_dual_param,
    keep_formulas = "log_sigma",
    return_samples = TRUE
  )

  expected_dual_rows <- c("(mu) intercept", "(mu) x_mu", "(log_sigma) intercept", "(log_sigma) x_sigma")
  expected_log_sigma_rows <- c("(log_sigma) intercept", "(log_sigma) x_sigma")
  expect_summary_row_order(runjags_summary_removal_01, expected_dual_rows)
  expect_summary_row_order(runjags_summary_removal_02, expected_log_sigma_rows)
  expect_summary_row_order(runjags_summary_removal_03, expected_log_sigma_rows)
  expect_summary_matches_samples(runjags_summary_removal_01, runjags_samples_removal_01)
  expect_summary_matches_samples(runjags_summary_removal_02, runjags_samples_removal_02)
  expect_summary_matches_samples(runjags_summary_removal_03, runjags_samples_removal_03)
  expect_equal(runjags_summary_removal_02, runjags_summary_removal_03, ignore_attr = TRUE)

  test_reference_table_stochastic(runjags_summary_removal_01, "summary_parameter_or_formula_removal01.txt", "Parameter/formula removal")
  test_reference_table_stochastic(runjags_summary_removal_02, "summary_parameter_or_formula_removal02.txt", "Parameter/formula removal")
  test_reference_table_stochastic(runjags_summary_removal_03, "summary_parameter_or_formula_removal03.txt", "Parameter/formula removal")
  if (has_complex_optional_fits) {
    runjags_summary_removal_04 <- JAGS_estimates_table(fit_complex_mixed, apply_modifiers = FALSE)
    runjags_summary_removal_05 <- JAGS_estimates_table(fit_complex_mixed, remove_parameters = TRUE, apply_modifiers = FALSE)
    runjags_summary_removal_06 <- JAGS_estimates_table(fit_complex_mixed, remove_parameters = TRUE, remove_inclusion = TRUE,
                                                     apply_modifiers = FALSE)
    runjags_summary_removal_07 <- JAGS_estimates_table(fit_complex_mixed, remove_parameters = "bias", apply_modifiers = FALSE)
    runjags_summary_removal_08 <- JAGS_estimates_table(fit_complex_mixed, remove_parameters = "sigma", apply_modifiers = FALSE)
    runjags_summary_removal_09 <- JAGS_estimates_table(fit_complex_mixed, remove_formulas = "mu", apply_modifiers = FALSE)

    expect_true(any(grepl("inclusion", rownames(runjags_summary_removal_04), fixed = TRUE)))
    expect_false(any(grepl("inclusion", rownames(runjags_summary_removal_06), fixed = TRUE)))
    expect_false(any(grepl("^bias", rownames(runjags_summary_removal_07))))
    expect_false(any(grepl("^sigma", rownames(runjags_summary_removal_08))))
    expect_false(any(grepl("^\\(mu\\)", rownames(runjags_summary_removal_09))))

    test_reference_table_stochastic(runjags_summary_removal_04, "summary_parameter_or_formula_removal04.txt", "Parameter/formula removal")
    test_reference_table_stochastic(runjags_summary_removal_05, "summary_parameter_or_formula_removal05.txt", "Parameter/formula removal")
    test_reference_table_stochastic(runjags_summary_removal_06, "summary_parameter_or_formula_removal06.txt", "Parameter/formula removal")
    test_reference_table_stochastic(runjags_summary_removal_07, "summary_parameter_or_formula_removal07.txt", "Parameter/formula removal")
    test_reference_table_stochastic(runjags_summary_removal_08, "summary_parameter_or_formula_removal08.txt", "Parameter/formula removal")
    test_reference_table_stochastic(runjags_summary_removal_09, "summary_parameter_or_formula_removal09.txt", "Parameter/formula removal")
  }

  # Custom probs
  runjags_summary_probs_01 <- JAGS_estimates_table(fit_dual_param)
  runjags_summary_probs_02 <- JAGS_estimates_table(fit_dual_param, probs = c(0.5))
  runjags_summary_probs_03 <- JAGS_estimates_table(fit_dual_param, probs = c(0.25, 0.20, 0.99))

  expect_summary_row_order(runjags_summary_probs_01, expected_dual_rows)
  expect_summary_row_order(runjags_summary_probs_02, expected_dual_rows)
  expect_summary_row_order(runjags_summary_probs_03, expected_dual_rows)
  expect_equal(colnames(runjags_summary_probs_02),
               c("Mean", "SD", "0.5", "MCMC_error", "MCMC_SD_error", "ESS", "R_hat"))
  expect_equal(colnames(runjags_summary_probs_03),
               c("Mean", "SD", "0.25", "0.2", "0.99", "MCMC_error", "MCMC_SD_error", "ESS", "R_hat"))
  expect_summary_matches_samples(runjags_summary_probs_01, runjags_samples_removal_01)
  expect_summary_matches_samples(
    runjags_summary_probs_02,
    runjags_samples_removal_01,
    probs = 0.5
  )
  expect_summary_matches_samples(
    runjags_summary_probs_03,
    runjags_samples_removal_01,
    probs = c(0.25, 0.20, 0.99)
  )

  test_reference_table_stochastic(runjags_summary_probs_01, "summary_parameter_probs1.txt", "Parameter/formula removal")
  test_reference_table_stochastic(runjags_summary_probs_02, "summary_parameter_probs2.txt", "Parameter/formula removal")
  test_reference_table_stochastic(runjags_summary_probs_03, "summary_parameter_probs3.txt", "Parameter/formula removal")

  # Remove diagnostics
  runjags_remove_diagnostics <- JAGS_estimates_table(fit_dual_param, remove_diagnostics = TRUE)
  expect_summary_row_order(runjags_remove_diagnostics, expected_dual_rows)
  expect_equal(colnames(runjags_remove_diagnostics), c("Mean", "SD", "0.025", "0.5", "0.975"))
  expect_summary_matches_samples(runjags_remove_diagnostics, runjags_samples_removal_01)
  test_reference_table_stochastic(runjags_remove_diagnostics, "runjags_remove_diagnostics.txt", "Diagnostics removal")

  # Selected diagnostics
  runjags_selected_diagnostics <- JAGS_estimates_table(fit_dual_param, diagnostic_columns = c("ESS", "R_hat"))
  expect_summary_row_order(runjags_selected_diagnostics, expected_dual_rows)
  expect_equal(colnames(runjags_selected_diagnostics), c("Mean", "SD", "0.025", "0.5", "0.975", "ESS", "R_hat"))
  expect_equal(attr(runjags_selected_diagnostics, "type"), c(rep("estimate", 5), "ESS", "R_hat"))
  expect_summary_matches_samples(runjags_selected_diagnostics, runjags_samples_removal_01)

  old_options <- options(BayesTools.JAGS_estimates_diagnostic_columns = "ESS")
  on.exit(options(old_options), add = TRUE)

  runjags_option_diagnostics <- JAGS_estimates_table(fit_dual_param)
  expect_equal(colnames(runjags_option_diagnostics), c("Mean", "SD", "0.025", "0.5", "0.975", "ESS"))
  expect_equal(attr(runjags_option_diagnostics, "type"), c(rep("estimate", 5), "ESS"))
  expect_summary_matches_samples(runjags_option_diagnostics, runjags_samples_removal_01)
})

test_that("runjags_estimates_table materializes vector point priors with indexed names", {

  skip_if_not_installed("rjags")

  point_vector_fit <- make_point_vector_fit()
  point_vector_table <- runjags_estimates_table(
    point_vector_fit,
    remove_spike_0 = FALSE,
    remove_diagnostics = TRUE
  )

  expect_true(all(c("theta[1]", "theta[2]") %in% rownames(point_vector_table)))
  expect_equal(
    as.numeric(point_vector_table[c("theta[1]", "theta[2]"), "Mean"]),
    c(2, 2)
  )
  expect_equal(
    as.numeric(point_vector_table[c("theta[1]", "theta[2]"), "SD"]),
    c(0, 0)
  )
})

test_that("runjags_estimates_table preserves point-factor and random-SD inclusion rows", {

  skip_if_not_installed("rjags")
  skip_if_not_installed("bridgesampling")
  skip_if_no_fits()

  fit_spike_factors <- readRDS(file.path(temp_fits_dir, "fit_spike_factors.RDS"))
  spike_table <- runjags_estimates_table(fit_spike_factors)
  point_rows <- c(
    "(mu) x_fac2i[A]",
    "(mu) x_fac2i[B]",
    "(mu) x_fac3t[B]",
    "(mu) x_fac3t[C]"
  )
  expect_true(all(point_rows %in% rownames(spike_table)))
  expect_equal(as.numeric(spike_table[point_rows, "Mean"]), c(1, 1, 2, 2))
  expect_false(any(grepl("x_fac3o|x_fac3md|mu_intercept", rownames(spike_table))))

  fit_random_factor <- readRDS(file.path(temp_fits_dir, "fit_random_factor_slope3.RDS"))
  random_table <- runjags_estimates_table(fit_random_factor)
  raw_random_table <- runjags_estimates_table(
    fit_random_factor,
    random_effects_summary = "raw"
  )
  random_inclusion <- "(mu) inclusion(sd(x_fac3))"
  raw_inclusion <- "(mu) id: sd(x_fac3) (inclusion)"
  expect_true(random_inclusion %in% rownames(random_table))
  expect_true(raw_inclusion %in% rownames(raw_random_table))
  expect_true(all(
    c(
      "(mu) sd(x_fac3[B])",
      "(mu) sd(x_fac3[C])"
    ) %in% rownames(random_table)
  ))
  expect_false(any(grepl(
    "_(?:indicator|inclusion|variable)",
    rownames(random_table),
    perl = TRUE
  )))
  expect_equal(
    as.numeric(random_table[random_inclusion, "Mean"]),
    as.numeric(raw_random_table[raw_inclusion, "Mean"])
  )
  inclusion_selection <- parameter_catalog_resolve(
    parameter_catalog(fit_random_factor),
    alias = random_inclusion
  )
  inclusion_draws <- as.numeric(as.matrix(parameter_draws(
    fit_random_factor,
    inclusion_selection
  ))[, 1L])
  # inclusion rows report the inclusion probability and MCMC diagnostics only,
  # in the default and the raw random-effect summaries alike
  expect_equal(
    as.numeric(random_table[random_inclusion, "Mean"]),
    mean(inclusion_draws)
  )
  expect_true(all(is.na(as.matrix(
    random_table[random_inclusion, c("SD", "0.025", "0.5", "0.975")]
  ))))
  expect_true(all(is.na(as.matrix(
    raw_random_table[raw_inclusion, c("SD", "0.025", "0.5", "0.975")]
  ))))
  expect_equal(
    as.numeric(random_table[random_inclusion, c("MCMC_error", "MCMC_SD_error", "ESS", "R_hat")]),
    as.numeric(raw_random_table[raw_inclusion, c("MCMC_error", "MCMC_SD_error", "ESS", "R_hat")])
  )
  expect_true(all(is.finite(as.numeric(
    random_table[random_inclusion, c("MCMC_error", "MCMC_SD_error", "ESS", "R_hat")]
  ))))

  no_inclusion_table <- runjags_estimates_table(
    fit_random_factor,
    remove_inclusion = TRUE
  )
  expect_false(random_inclusion %in% rownames(no_inclusion_table))
  expect_false(any(grepl(" (inclusion", rownames(no_inclusion_table), fixed = TRUE)))

  no_random_table <- runjags_estimates_table(
    fit_random_factor,
    random_effects_summary = "none"
  )
  expect_false(any(grepl(
    "sd\\(|inclusion|_xREx__",
    rownames(no_random_table)
  )))
})

# ============================================================================ #
# SECTION 3: Test Summary Tables for All Saved Models
# ============================================================================ #
test_that("Summary tables for all saved models", {

  skip_if_not_installed("rjags")
  skip_if_not_installed("bridgesampling")
  skip_if_no_fits()


  # Load model registry to get list of all fitted models
  registry_file <- file.path(test_files_dir, "model_registry.RDS")

  model_registry <- readRDS(registry_file)
  # Assertion-only fits carry structural assertions of fixture tests and have
  # no reviewed summary-table baselines.
  model_names <- model_registry$model_name[!model_registry$assertion_only]

  print_dir <- testthat::test_path("..", "results", "print")

  for (model_name in model_names) {
    fit_file <- file.path(temp_fits_dir, paste0(model_name, ".RDS"))
    marglik_file <- file.path(temp_marglik_dir, paste0(model_name, ".RDS"))

    fit <- readRDS(fit_file)
    has_marglik <- file.exists(marglik_file)

    if (has_marglik) {
      marglik <- readRDS(marglik_file)
    }

    # Process model summary table
    if (has_marglik) {
      model_list <- list(
        list(fit = fit, marglik = marglik, prior_weights = 1,
             fit_summary = runjags_estimates_table(fit))
      )
      model_list <- models_inference(model_list)
      model_summary_model <- model_list[[1]]
      model_summary_model[["inference"]][["marglik"]] <- -1
      model_summary <- model_summary_table(model_summary_model)
      declared_probabilities <- c(prior_prob = 1, post_prob = 1)
      inference_probabilities <- unlist(
        model_summary_model[["inference"]][names(declared_probabilities)]
      )
      expect_identical(inference_probabilities, declared_probabilities)
      probability_rows <- match(c("Prior prob.", "Post. prob."),
                                trimws(model_summary[[1L]]))
      expect_false(anyNA(probability_rows))
      expect_equal(as.numeric(model_summary[[2L]][probability_rows]),
                   unname(inference_probabilities), tolerance = 0)
      test_reference_table_stochastic(
        model_summary,
        paste0(model_name, "_model_summary.txt"),
        paste0("Model summary mismatch for ", model_name)
      )
    }

    # Process runjags estimates table
    # The reviewed references summarize the declared coefficients.
    runjags_summary <- runjags_estimates_table(fit, apply_modifiers = FALSE)
    runjags_samples <- runjags_estimates_table(fit, return_samples = TRUE, apply_modifiers = FALSE)
    expect_summary_matches_samples(runjags_summary, runjags_samples,
                                   probs = numeric())
    # In the reference draws of fit_marginal_ss, every draw includes x_cont1,
    # so its inclusion error/SD and R-hat are missing. JAGS draws differ
    # across OSes (Apple silicon draws exclude the term a few times), so this
    # table is compared on Windows only; its invariants hold everywhere.
    if (model_name != "fit_marginal_ss" || identical(.Platform$OS.type, "windows")) {
      test_reference_table_stochastic(
        runjags_summary,
        paste0(model_name, "_runjags_estimates.txt"),
        info_msg = paste0("Runjags estimates mismatch for ", model_name)
      )
    } else {
      expect_stochastic_table_invariants(
        runjags_summary,
        info_msg = paste0("Runjags estimates invariants for ", model_name)
      )
    }

  }
})


# ============================================================================ #
# SECTION 4: Test runjags_estimates_table with conditional=TRUE on various priors
# ============================================================================ #
test_that("runjags_estimates_table with conditional=TRUE on various prior types", {

  skip_if_not_installed("rjags")
  skip_if_not_installed("bridgesampling")
  skip_on_cran()
  skip_if_no_fits()

  # Test with publication bias priors
  fit_pub_bias <- readRDS(file.path(temp_fits_dir, "fit_simple_pub_bias.RDS"))
  runjags_pub_bias_conditional <- runjags_estimates_table(fit_pub_bias, conditional = TRUE)
  runjags_pub_bias_samples <- runjags_estimates_table(fit_pub_bias, conditional = TRUE,
                                                    return_samples = TRUE)
  expect_summary_matches_samples(runjags_pub_bias_conditional, runjags_pub_bias_samples,
                                 probs = numeric())
  test_reference_table_stochastic(runjags_pub_bias_conditional, "runjags_pub_bias_conditional.txt")

  # Test with factor priors
  fit_factor <- readRDS(file.path(temp_fits_dir, "fit_factor_orthonormal.RDS"))
  runjags_factor_conditional <- runjags_estimates_table(fit_factor, conditional = TRUE)
  runjags_factor_samples <- runjags_estimates_table(fit_factor, conditional = TRUE,
                                                  return_samples = TRUE)
  expect_summary_matches_samples(runjags_factor_conditional, runjags_factor_samples,
                                 probs = numeric())
  test_reference_table_stochastic(runjags_factor_conditional, "runjags_factor_conditional.txt")

  runjags_factor_conditional_transformed <- runjags_estimates_table(fit_factor, conditional = TRUE, transform_factors = TRUE)
  runjags_factor_transformed_samples <- runjags_estimates_table(
    fit_factor, conditional = TRUE, transform_factors = TRUE, return_samples = TRUE
  )
  expect_summary_matches_samples(runjags_factor_conditional_transformed,
                                 runjags_factor_transformed_samples, probs = numeric())
  test_reference_table_stochastic(runjags_factor_conditional_transformed, "runjags_factor_conditional_transformed.txt")

  # Test with mixture priors
  fit_mixture <- readRDS(file.path(temp_fits_dir, "fit_mixture_simple.RDS"))
  runjags_mixture_conditional <- runjags_estimates_table(fit_mixture, conditional = TRUE)
  runjags_mixture_samples <- runjags_estimates_table(fit_mixture, conditional = TRUE,
                                                   return_samples = TRUE)
  expect_summary_matches_samples(runjags_mixture_conditional, runjags_mixture_samples,
                                 probs = numeric())
  test_reference_table_stochastic(runjags_mixture_conditional, "runjags_mixture_conditional.txt")

  # Test with spike and slab priors
  fit_spike_slab <- readRDS(file.path(temp_fits_dir, "fit_spike_slab_simple.RDS"))
  runjags_spike_slab_conditional <- runjags_estimates_table(fit_spike_slab, conditional = TRUE)
  runjags_spike_slab_samples <- runjags_estimates_table(fit_spike_slab, conditional = TRUE,
                                                      return_samples = TRUE)
  expect_summary_matches_samples(runjags_spike_slab_conditional, runjags_spike_slab_samples,
                                 probs = numeric())
  test_reference_table_stochastic(runjags_spike_slab_conditional, "runjags_spike_slab_conditional.txt")

})


# ============================================================================ #
# SECTION 5: Test runjags_inference_table with mixture and formula priors
# ============================================================================ #
test_that("runjags_inference_table with mixture priors", {

  skip_if_not_installed("rjags")
  skip_if_not_installed("bridgesampling")
  skip_on_cran()
  skip_if_no_fits()

  # Test with mixture priors
  fit_mixture <- readRDS(file.path(temp_fits_dir, "fit_mixture_simple.RDS"))
  runjags_mixture_inference <- runjags_inference_table(fit_mixture)
  test_reference_table_stochastic(runjags_mixture_inference, "runjags_mixture_inference.txt")

  runjags_mixture_inference_diagnostics <- runjags_inference_table(fit_mixture, BF_diagnostics = TRUE)
  expect_equal(attr(runjags_mixture_inference_diagnostics, "type"), c("prior_prob", "post_prob", "inclusion_BF", "ESS", "MCMC_error", "BF_error"))
  expect_equal(colnames(runjags_mixture_inference_diagnostics), c("prior_prob", "post_prob", "inclusion_BF", "ESS", "MCMC_error", "BF_error_percent"))
  expect_equal(attr(runjags_mixture_inference_diagnostics[["MCMC_error"]], "name"), "error(Post. prob.)")
  expect_null(attr(runjags_mixture_inference_diagnostics, "footnotes"))
  expect_true(all(c("ESS", "MCMC_error", "BF_error_percent") %in% colnames(runjags_mixture_inference_diagnostics)))

  runjags_mixture_inference_log <- runjags_inference_table(fit_mixture, BF_diagnostics = TRUE, logBF = TRUE)
  expect_equal(as.numeric(runjags_mixture_inference_log[["inclusion_BF"]]), log(as.numeric(runjags_mixture_inference_diagnostics[["inclusion_BF"]])), tolerance = 1e-10)
  expect_equal(as.numeric(runjags_mixture_inference_log[["BF_error_percent"]]), as.numeric(runjags_mixture_inference_diagnostics[["BF_error_percent"]]), tolerance = 1e-10)

  runjags_mixture_inference_BF01 <- runjags_inference_table(fit_mixture, BF_diagnostics = TRUE, BF01 = TRUE)
  expect_equal(as.numeric(runjags_mixture_inference_BF01[["inclusion_BF"]]), 1 / as.numeric(runjags_mixture_inference_diagnostics[["inclusion_BF"]]), tolerance = 1e-10)
  expect_equal(as.numeric(runjags_mixture_inference_BF01[["BF_error_percent"]]), as.numeric(runjags_mixture_inference_diagnostics[["BF_error_percent"]]), tolerance = 1e-10)
  expect_equal(attr(runjags_mixture_inference_BF01[["BF_error_percent"]], "name"), "error%(Exclusion BF)")

  runjags_mixture_inference_log_BF01 <- runjags_inference_table(fit_mixture, BF_diagnostics = TRUE, logBF = TRUE, BF01 = TRUE)
  expect_equal(as.numeric(runjags_mixture_inference_log_BF01[["inclusion_BF"]]), log(1 / as.numeric(runjags_mixture_inference_diagnostics[["inclusion_BF"]])), tolerance = 1e-10)
  expect_equal(as.numeric(runjags_mixture_inference_log_BF01[["BF_error_percent"]]), as.numeric(runjags_mixture_inference_diagnostics[["BF_error_percent"]]), tolerance = 1e-10)
  expect_equal(attr(runjags_mixture_inference_log_BF01[["BF_error_percent"]], "name"), "error%(Exclusion BF)")

  # Test with mixture containing spike
  fit_mixture_spike <- readRDS(file.path(temp_fits_dir, "fit_mixture_spike.RDS"))
  runjags_mixture_spike_inference <- runjags_inference_table(fit_mixture_spike)
  test_reference_table_stochastic(runjags_mixture_spike_inference, "runjags_mixture_spike_inference.txt")

  # Test component-specific product-space diagnostics
  fit_components <- readRDS(file.path(temp_fits_dir, "fit_mixture_components.RDS"))
  runjags_components_inference <- runjags_inference_table(fit_components, BF_diagnostics = TRUE)
  components <- attr(attr(fit_components, "prior_list")[["beta"]], "components")
  samples    <- suppressWarnings(coda::as.mcmc(fit_components))
  expected_post <- sapply(unique(components), function(component){
    mean(samples[,"beta_indicator"] %in% which(components == component))
  })
  # component rows are named after the term in brackets, as in 0.3.0
  names(expected_post) <- paste0("beta [", names(expected_post), "]")
  expect_equal(as.numeric(runjags_components_inference[names(expected_post), "post_prob"]), as.numeric(expected_post), tolerance = 1e-10)
  expect_true(all(is.finite(runjags_components_inference[,"MCMC_error"])))
  expect_true(all(is.finite(runjags_components_inference[,"BF_error_percent"])))

})


test_that("runjags_inference_table with formula priors", {

  skip_if_not_installed("rjags")
  skip_if_not_installed("bridgesampling")
  skip_on_cran()
  skip_if_no_fits()

  # Test with formula + mixture priors (mixture on factor predictor)
  fit_formula_mixture <- readRDS(file.path(temp_fits_dir, "fit_formula_factor_mixture.RDS"))
  runjags_formula_mixture_inference <- runjags_inference_table(fit_formula_mixture)
  test_reference_table_stochastic(runjags_formula_mixture_inference, "runjags_formula_mixture_inference.txt")

  # Test with joint complex model (formula + mixture + spike-and-slab)
  fit_joint <- readRDS(file.path(temp_fits_dir, "fit_joint_complex.RDS"))
  runjags_joint_inference <- runjags_inference_table(fit_joint)
  test_reference_table_stochastic(runjags_joint_inference, "runjags_joint_complex_inference.txt")

})


# ============================================================================ #
# SECTION 6: Test empty tables
# ============================================================================ #
test_that("model_summary_empty_table works correctly", {

  empty_table <- model_summary_empty_table()
  expect_s3_class(empty_table, "BayesTools_table")
  expect_true(nrow(empty_table) > 0)
  expect_true(ncol(empty_table) > 0)
  test_reference_table(empty_table, "model_summary_empty.txt")

})


test_that("runjags_inference_empty_table works correctly", {

  empty_table <- runjags_inference_empty_table()
  expect_s3_class(empty_table, "BayesTools_table")
  expect_equal(nrow(empty_table), 0)
  expect_true(ncol(empty_table) > 0)
  test_reference_table(empty_table, "runjags_inference_empty.txt")

  empty_diagnostics <- runjags_inference_empty_table(BF_diagnostics = TRUE, logBF = TRUE, BF01 = TRUE)
  expect_s3_class(empty_diagnostics, "BayesTools_table")
  expect_equal(colnames(empty_diagnostics), c("prior_prob", "post_prob", "inclusion_BF", "ESS", "MCMC_error", "BF_error_percent"))
  expect_equal(attr(empty_diagnostics[["inclusion_BF"]], "name"), "log(Exclusion BF)")
  expect_equal(attr(empty_diagnostics[["BF_error_percent"]], "name"), "error%(Exclusion BF)")
  expect_null(attr(empty_diagnostics, "footnotes"))

})


# ============================================================================ #
# SECTION 7: Test stan_estimates_table with stored RDS file
# ============================================================================ #
test_that("stan_estimates_table works with stored fit", {

  skip_if_not_installed("rstan")

  # RoBTT's version check warns while its namespace loads against development
  # BayesTools versions. Suppress only that optional-dependency probe so
  # readRDS warnings remain visible.
  suppressWarnings(skip_if_not_installed("RoBTT"))

  # Load stored stan fit from tests/results/fits
  stan_fit_file <- testthat::test_path("..", "results", "fits", "fit_RoBTT.RDS")

  fit_stan <- readRDS(stan_fit_file)
  stan_samples <- BayesTools:::.extract_stan(fit_stan, drop = FALSE)

  # Test basic stan_estimates_table
  stan_summary <- stan_estimates_table(fit_stan)
  test_reference_table_stochastic(stan_summary, "stan_estimates_basic.txt")
  stan_samples <- stan_samples[
    , attr(stan_summary, "parameters"),
    drop = FALSE
  ]
  expect_summary_matches_samples(stan_summary, stan_samples)

  stan_summary2 <- stan_estimates_table(fit_stan, transformations = list("mu" = list(fun = exp)))
  test_reference_table_stochastic(stan_summary2, "stan_estimates_basic2.txt")
  transformed_stan_samples <- stan_samples
  transformed_stan_samples[, "mu"] <- exp(transformed_stan_samples[, "mu"])
  expect_summary_matches_samples(stan_summary2, transformed_stan_samples)

})

test_that("estimates tables show an expression-point coefficient like any point prior with a nonzero location", {

  skip_if_not_installed("rjags")
  skip_if_missing_fits("fit_dnode_point_expression")

  fit <- readRDS(file.path(temp_fits_dir, "fit_dnode_point_expression.RDS"))
  posterior <- as.matrix(.fit_to_posterior(fit))
  for(transform_scaled in c(FALSE, TRUE)){
    estimates <- JAGS_estimates_table(fit, transform_scaled = transform_scaled)
    expect_true(all(c("(mu) x", "theta", "delta") %in% rownames(estimates)))
    # the numeric point at 0.25 and the expression point are both reported
    expect_equal(estimates["delta", "Mean"], 0.25)
    expect_equal(estimates["(mu) x", "Mean"], mean(posterior[, "mu_x"]), tolerance = 1e-8)
    expect_equal(estimates["(mu) x", "Mean"], mean(2 * posterior[, "theta"] + 0.25), tolerance = 1e-8)
  }
  # the spike at zero of the intercept is still omitted from the fitted table
  expect_false("(mu) intercept" %in% rownames(JAGS_estimates_table(fit)))
})

test_that("requested transformations apply to the levels of factor mixtures and to vector priors", {

  skip_if_not_installed("rjags")
  skip_if_missing_fits(c("fit_formula_factor_mixture", "fit_vector_mnormal"))

  cases <- list(
    list(fit = "fit_formula_factor_mixture", parameter = "mu_x_fac3t", pattern = "x_fac3t\\["),
    list(fit = "fit_vector_mnormal",         parameter = "p1",         pattern = "^p1\\[")
  )
  for(case in cases){
    fit   <- readRDS(file.path(temp_fits_dir, paste0(case$fit, ".RDS")))
    plain <- unclass(runjags_estimates_table(fit, return_samples = TRUE))
    transformed <- unclass(runjags_estimates_table(fit,
      transformations = stats::setNames(list(list(fun = exp)), case$parameter), return_samples = TRUE))
    levels <- grep(case$pattern, colnames(plain), value = TRUE)
    expect_gte(length(levels), 2L)
    expect_equal(transformed[, levels], exp(plain[, levels]), tolerance = 1e-12)
    others <- setdiff(colnames(plain), levels)
    expect_identical(transformed[, others], plain[, others])

    # the table summarizes the transformed draws
    table <- runjags_estimates_table(fit, transformations = stats::setNames(list(list(fun = exp)), case$parameter))
    expect_equal(unname(as.numeric(table[levels, "Mean"])), unname(colMeans(exp(plain[, levels]))), tolerance = 1e-8)
    expect_false(isTRUE(all.equal(unname(as.numeric(table[levels, "Mean"])), unname(colMeans(plain[, levels])))))
  }
})

test_that("parameter_mixed_posterior() refuses missing draws of an always-defined quantity", {

  skip_if_not_installed("rjags")
  skip_if_missing_fits("fit_simple_normal")

  fit   <- readRDS(file.path(temp_fits_dir, "fit_simple_normal.RDS"))
  draws <- coda::as.mcmc.list(fit)
  n_draws <- sum(vapply(draws, nrow, integer(1)))
  draws[[1L]][1:5, "m"] <- NA

  # a derived-draw view whose draws of the always-defined mean have five missing values
  view <- JAGS_with_draws(fit, draws)
  catalog <- parameter_catalog(view)
  expect_identical(catalog$quantities$definedness[catalog$quantities$canonical_name == "m"], "always")
  selection <- parameter_catalog_resolve(catalog, "m")
  message <- paste0(
    "The posterior draws of 'm' contain missing values. Missing draws are accepted only for ",
    "quantities declared as possibly undefined, and 'm' is defined at every draw: 5 of ", n_draws,
    " draws are missing (the first is draw 1). Supply complete draws of 'm' (see the 'draws' ",
    "argument of 'JAGS_with_draws()')."
  )
  condition <- expect_error(parameter_mixed_posterior(view, selection), message, fixed = TRUE)
  expect_null(conditionCall(condition))
  expect_error(parameter_mixed_posterior(view, selection, conditional = FALSE), message, fixed = TRUE)

  # the ensemble table of the mixed posteriors of the same view refuses them
  # with the same first sentences
  expect_error(ensemble_estimates_table(as_mixed_posteriors(view, parameters = "m"), "m"),
    "The posterior draws of 'm' contain missing values. Missing draws are accepted only for quantities declared as possibly undefined",
    fixed = TRUE)

  # complete draws keep every draw and declare no undefined draws
  complete <- parameter_mixed_posterior(JAGS_with_draws(fit, coda::as.mcmc.list(fit)), selection)
  expect_length(complete, n_draws)
  expect_false(anyNA(complete))
  expect_null(posterior_metadata(complete, "undefined_draws"))
})
