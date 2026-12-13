skip_if_not_test_profile("unit")

# ============================================================================ #
# TEST FILE: Hypothesis Bayes factor inference on synthetic inputs
# ============================================================================ #
#
# PURPOSE:
#   Unavailable factor levels in hypothesis and marginal tables, and the precision of
#   hypothesis inference: carriers, log bounds, affine regions and component supports.
# ============================================================================ #

.unavailable_factor_posterior <- function(){

  formula <- JAGS_formula(~ fac, "mu", data.frame(fac = factor(c("A", "B", "C"))),
    prior_list = list(intercept = prior("normal", list(0, 1)),
                      fac = prior_factor("normal", list(0, 1), contrast = "treatment")))
  fit <- coda::mcmc(cbind(mu_intercept = seq(-1, 1, length.out = 201),
    "mu_fac[1]" = seq(-1, 2, length.out = 201),
    "mu_fac[2]" = seq(-2, 1, length.out = 201)))
  fit <- test_fit_from_chains(fit)
  attr(fit, "prior_list") <- formula$prior_list
  fit <- attach_test_parameter_map(fit)
  marginal_posterior(as_mixed_posteriors(fit, "mu_fac"), "mu_fac",
                    use_formula = FALSE, prior_samples = TRUE)
}

test_that("point methods identify the source of the ordinate used at each null", {

  posterior <- .hypothesis_marginal_child(.unavailable_factor_posterior()[["B"]])
  posterior <- .bt_meta_set(posterior, "posterior_density",
    posterior_density_attribute(c(-2, 0, 2), c(.05, .4, .05),
                                method = "grid algorithm", density_method = "IWMDE"))
  posterior <- .bt_meta_set(posterior, "posterior_ordinate",
    posterior_ordinate_attribute(0, .5, method = "ordinate algorithm", density_method = "qCMDE"))
  point_test <- function(posterior, statement, density_method = "precomputed"){
    hypothesis_BF(posterior, hypothesis = statement, parameter = "mu_fac",
                  density_method = density_method, include_method = TRUE)$method
  }
  expect_identical(point_test(posterior, c("mu_fac = 0", "mu_fac = .25",
    "mu_fac > 0 vs mu_fac = 0", "mu_fac = 0 vs unconstrained", "mu_fac > 0",
    "-.1 <= mu_fac <= .1 vs unconstrained", "unconstrained vs -.1 <= mu_fac <= .1")),
    c("Savage-Dickey (qCMDE)", "Savage-Dickey (IWMDE)", "transitive Savage-Dickey (qCMDE)",
      "Savage-Dickey (qCMDE)", "prior-posterior odds", "encompassing prior", "encompassing prior"))
  for(method in c("normal", "KDE")){
    expect_identical(point_test(posterior, "mu_fac = 0", method), paste0("Savage-Dickey (", method, ")"))
  }
  for(estimator in c("qCMDE", "precomputed")){
    posterior <- .bt_meta_set(posterior, "posterior_ordinate",
      posterior_ordinate_attribute(0, .5, method = estimator, density_method = "precomputed"))
    expect_identical(point_test(posterior, "mu_fac = 0"), paste0("Savage-Dickey (", estimator, ")"))
  }
  posterior <- .bt_meta_set(posterior, "posterior_ordinate",
    posterior_ordinate_attribute(3, .5, method = "obsolete", density_method = "qCMDE"))
  posterior <- .bt_meta_set(posterior, "posterior_density",
    posterior_density_attribute(c(-1, 0, 2), c(.05, .4, .05), method = "grid",
                                density_method = "IWMDE", support = posterior_support_attribute(c(-1, 2))))
  expect_warning(method <- point_test(posterior, "mu_fac = 3"), "Ignoring the precomputed posterior ordinate")
  expect_identical(method, "Savage-Dickey (exact support exclusion)")
})

test_that("whole-factor unavailable rows retain labels and valid siblings", {

  posterior <- .unavailable_factor_posterior()
  for(statement in c("mu_fac = 0", "mu_fac > 0", "mu_fac = 0 vs mu_fac > 0")){
    result <- tryCatch(hypothesis_BF(posterior, hypothesis = statement,
      parameter = "mu_fac", include_densities = TRUE, include_probabilities = TRUE, include_method = TRUE, seed = 8), error = identity)
    expect_s3_class(result, "BayesTools_hypothesis_BF")
    if(inherits(result, "error")) next
    expect_identical(result$method[1L], "unavailable")
    expect_true(all(is.na(result[1L, setdiff(names(result), c("Alternative", "Null", "method"))])))
    expect_true(nzchar(attr(result, "warnings")[[rownames(result)[1L]]]))
    expect_identical(rownames(result), paste0("mu_fac[", c("A", "B", "C"), "]"))
    for(level in c("B", "C")){
      scalar <- hypothesis_BF(.hypothesis_marginal_child(posterior[[level]]),
                              hypothesis = statement, parameter = "mu_fac", seed = 8)
      expect_equal(as.numeric(result[level == c("A", "B", "C"), "BF"]), as.numeric(scalar$BF), tolerance = 1e-14)
    }
    expect_identical(result$Alternative, rep(if(statement == "mu_fac = 0") "mu_fac != 0" else sub(" vs.*", "", statement), 3))
  }
  expect_error(hypothesis_BF(posterior, hypothesis = "mu_fac[A] = 0"),
               class = "BayesTools_hypothesis_ordinate")
  expect_error(hypothesis_BF(posterior, hypothesis = "mu_fac[A] > 0"),
               class = "BayesTools_hypothesis_region")
  expect_error(hypothesis_BF(posterior, hypothesis = "mu_fac[missing] = 0"),
               class = "BayesTools_parameter_not_found")
})

test_that("opted-in routes catch errors while warnings and generic errors propagate", {

  posterior <- .unavailable_factor_posterior()
  check_ordinate <- .hypothesis_check_prior_ordinate
  testthat::local_mocked_bindings(.package = "BayesTools", .hypothesis_check_prior_ordinate = function(...){
    warning(structure(list(message = "Known ordinate warning.", call = NULL),
      class = c("BayesTools_inexact_ordinate", "BayesTools_hypothesis_ordinate", "warning", "condition")))
    check_ordinate(...)
  })
  continuous <- posterior
  continuous$A <- NULL
  warnings <- list()
  result <- withCallingHandlers(hypothesis_BF(continuous, hypothesis = "mu_fac = 0", parameter = "mu_fac"),
    warning = function(w){ warnings[[length(warnings) + 1L]] <<- w; invokeRestart("muffleWarning") })
  expect_true(length(warnings) > 0L)
  expect_true(all(vapply(warnings, inherits, logical(1), "BayesTools_hypothesis_ordinate")))
  expect_true(all(is.finite(as.numeric(result$BF))))
  testthat::local_mocked_bindings(.package = "BayesTools", .hypothesis_check_prior_ordinate = function(...) stop("Metadata is malformed.", call. = FALSE))
  expect_error(hypothesis_BF(posterior, hypothesis = "mu_fac = 0", parameter = "mu_fac"),
               "Metadata is malformed.", fixed = TRUE)
})

test_that("known region diagnostic refusals form complete unavailable tables", {

  posterior <- .unavailable_factor_posterior()
  testthat::local_mocked_bindings(.package = "BayesTools",
    .prior_region_from_adaptive = function(...) list(available = TRUE,
      converged = FALSE, probability = .5, messages = "known integration failure",
      absolute_error = .001))
  result <- hypothesis_BF(posterior, hypothesis = "mu_fac > 0", parameter = "mu_fac", include_method = TRUE)
  expect_true(all(is.na(as.numeric(result$BF))))
  expect_identical(result$method, rep("unavailable", 3L))
  expect_match(attr(result, "warnings")[["mu_fac[B]"]],
               "Prior probability was rejected by diagnostics:", fixed = TRUE)
  exported <- as.data.frame(result)
  expect_true(all(nzchar(exported$warning)))
  expect_true(any(grepl("known integration failure", capture.output(print(result)), fixed = TRUE)))
  condition <- tryCatch(hypothesis_BF(.hypothesis_marginal_child(posterior$B),
    hypothesis = "mu_fac > 0", parameter = "mu_fac"), error = identity)
  expect_s3_class(condition, "BayesTools_prior_region_probability_rejected")
  expect_identical(condition$diagnostics$absolute_error, .001)
  expect_error(.prior_linear_density_stop_refinement(NULL, quantity = "probability"),
    "Adaptive prior-probability evaluation did not converge within the documented grid-refinement error criterion.",
    class = "BayesTools_prior_region_probability_rejected", fixed = TRUE)
})

test_that("region missing provenance and invalid probability metadata remain strict", {

  posterior <- .unavailable_factor_posterior()
  density <- .bt_meta_get(posterior$B, "prior_density")
  attr(density, "adaptive_evaluation") <- NULL
  posterior$B <- .bt_meta_set(posterior$B, "prior_density", density)
  expect_error(hypothesis_BF(posterior, hypothesis = "mu_fac > 0", parameter = "mu_fac"),
               "provenance", fixed = TRUE)
  testthat::local_mocked_bindings(.package = "BayesTools",
    .prior_linear_density_region_probability = function(...){
      probability <- 2
      attr(probability, "numerical_diagnostics") <- list(absolute_error = .001)
      probability
    })
  condition <- tryCatch(hypothesis_BF(.hypothesis_marginal_child(posterior$C),
    hypothesis = "mu_fac > 0", parameter = "mu_fac"), error = identity)
  expect_s3_class(condition, "BayesTools_prior_region_probability_rejected")
  expect_identical(conditionMessage(condition), "Computed prior probability lies materially outside [0, 1].")
  expect_identical(condition$probability, 2)
  expect_identical(condition$absolute_error, .001)
})

test_that("marginal table known prior refusals preserve reasons and scalar strictness", {

  fit <- coda::mcmc(cbind(beta = seq(.1, 2, length.out = 20),
                          beta_indicator = rep(1L, 20)))
  fit <- test_fit_from_chains(fit)
  attr(fit, "prior_list") <- list(beta = prior_spike_and_slab(
    prior("normal", list(0, 1)), prior_inclusion = prior("point", list(.5))))
  fit <- attach_test_parameter_map(fit)
  scalar <- marginal_posterior(as_mixed_posteriors(fit, "beta"), "beta",
                               NULL, prior_samples = TRUE)
  expect_error(Savage_Dickey_BF(scalar, silent = TRUE), class = "BayesTools_point_mass_at_null")
  result <- tryCatch(.Savage_Dickey_BF.checked(scalar, null_hypothesis = 0,
    normal_approximation = FALSE, density_method = "KDE", silent = TRUE,
    null_mass_NA = TRUE), error = identity)
  expect_false(inherits(result, "error"))
  if(inherits(result, "error")) return()
  expect_true(is.na(result))
  expect_identical(attr(result, "posterior_density_source"), "point_mass_prior_ordinate")
  expect_match(attr(result, "warnings"), "point mass", fixed = TRUE)
})

test_that("named BF slices use the visible vector positions for every carrier", {

  values <- .format_BF_from_log(c(a = 710, b = 2, a = 750),
    bound_operator = c(">", NA, ">"), diagnostics = list(list(id = 1), list(id = 2), list(id = 3)))
  attr(values, "log_prior_height") <- c(10, 20, 30)
  attr(values, "log_posterior_height") <- c(720, 22, 780)
  for(index in list(c("b", "a", "a", "unknown"), c(3L, 1L, 1L, NA_integer_),
                   c(TRUE, FALSE, TRUE), -2L)){
    positions <- stats::setNames(seq_along(values), names(values))[index]
    selected <- values[index]
    expect_identical(as.numeric(selected), as.numeric(values)[positions])
    expect_identical(.BF_carrier_log(selected), .BF_carrier_log(values)[positions])
    expect_identical(attr(selected, "bound_operator"), attr(values, "bound_operator")[positions])
    expect_identical(attr(selected, "numerical_diagnostics"), attr(values, "numerical_diagnostics")[positions])
    expect_identical(attr(selected, "log_prior_height"), c(10, 20, 30)[positions])
    expect_identical(attr(selected, "log_posterior_height"), c(720, 22, 780)[positions])
  }
  selected <- values[c("b", "a", "a", "unknown")]
  table <- data.frame(parameter = seq_along(selected), BF = as.numeric(selected))
  table$BF <- selected
  class(table) <- c("BayesTools_table", "data.frame")
  attr(table, "type") <- c("string", "BF")
  expect_identical(as.numeric(update(table, logBF = TRUE)$BF), c(2, 710, 710, NA_real_))
  expect_identical(as.numeric(update(table, BF01 = TRUE)$BF), exp(-c(2, 710, 710, NA_real_)))
  expect_identical(.BF_carrier_log(values[]), .BF_carrier_log(values))
})

test_that("double bracket BF replacements unconditionally drop producer ownership", {

  for(log_value in c(710, -750, 2)){
    value <- .format_BF_from_log(log_value)
    visible <- as.numeric(value)
    value[[1L]] <- visible
    expect_identical(as.numeric(value), visible)
    expect_null(.BF_carrier_log(value))
    expect_null(attr(value, "numerical_diagnostics"))
    table <- data.frame(parameter = "a", BF = visible)
    table$BF <- .format_BF_from_log(log_value)
    class(table) <- c("BayesTools_table", "data.frame")
    attr(table, "type") <- c("string", "BF")
    table$BF[[1L]] <- visible
    expect_null(.BF_carrier_log(table$BF))
    expect_identical(as.numeric(update(table, logBF = TRUE)$BF), log(visible))
    expect_identical(as.numeric(update(table, BF01 = TRUE)$BF), 1 / visible)
  }
  finite <- .format_BF_from_log(2)
  finite[[1L]] <- 3
  expect_null(.BF_carrier_log(finite))
  expect_identical(as.numeric(finite), 3)
})

test_that("live positive log bounds retain a positive printed underflow endpoint", {

  for(log_value in c(750, -750)){
    value <- .format_BF_from_log(log_value, bound_operator = ">")
    for(inverse in c(FALSE, TRUE)){
      oriented <- .format_BF_from_log(log_value, BF01 = inverse, bound_operator = ">")
      printed <- .format_BF_column(oriented)
      endpoint <- if(inverse) -log_value else log_value
      if(as.numeric(oriented) == 0) expect_identical(printed, paste0(if(inverse) "<" else ">", "exp(", endpoint, ")"))
      expect_identical(.BF_carrier_log(oriented), log_value)
    }
  }
  ordinary <- format_BF(0)
  attr(ordinary, "bound_operator") <- "<"
  expect_identical(.format_BF_column(ordinary), "<0.000")
  replaced <- .format_BF_from_log(750, BF01 = TRUE, bound_operator = ">")
  replaced[[1L]] <- 0
  expect_identical(.format_BF_column(replaced), "<0.000")
  small <- .format_BF_from_log(710, BF01 = TRUE, bound_operator = ">")
  expect_identical(.format_BF_column(small), "<exp(-710)")
})

test_that("point inference retains finite log ordinates and orientation", {

  arguments <- list(posterior = c(1, 2, 3), prior = prior("normal", list(0, 1)),
                    parameter = "theta", density_method = "normal",
                    logBF = TRUE)
  implicit <- do.call(hypothesis_BF, c(arguments, list(hypothesis = "theta = 40")))
  explicit <- do.call(hypothesis_BF, c(arguments, list(hypothesis = "theta = 40 vs theta != 40")))
  reverse <- do.call(hypothesis_BF, c(arguments, list(hypothesis = "theta != 40 vs theta = 40")))
  expect_equal(c(implicit$BF, explicit$BF, reverse$BF), c(-78, 78, -78), tolerance = 1e-12)
  expect_equal(attr(explicit, "raw_log_BF"), 78, tolerance = 1e-12)
  expect_error(do.call(hypothesis_BF, c(arguments, list(hypothesis = "theta = 1e100"))),
               class = "BayesTools_hypothesis_numerical_unavailable")
})

test_that("nonfinite Normal arithmetic refuses on raw and declared point readers", {

  expect_error(hypothesis_BF(c(1, 2, 3), prior("normal", list(0, 1e200)),
    "theta = 1e200", parameter = "theta", density_method = "normal"),
    class = "BayesTools_hypothesis_numerical_unavailable")
  expect_error(hypothesis_BF(c(-1e300, 0, 1e300), prior("normal", list(0, 1)),
    "theta = 0", parameter = "theta", density_method = "normal"),
    class = "BayesTools_hypothesis_numerical_unavailable")
  law <- .prior_linear_combination_density(list(theta = prior("normal", list(0, 1))), c(theta = 1), n_grid = 128)
  make_posterior <- function(values){
    class(values) <- c("marginal_posterior.simple", "marginal_posterior", "numeric")
    .bt_meta_assign(values, list(prior_density = law, atoms = posterior_atom_attribute()))
  }
  levels <- list(unavailable = make_posterior(c(-1e300, 0, 1e300)), valid = make_posterior(c(-1, 0, 1)))
  class(levels) <- c("marginal_posterior.factor", "marginal_posterior", "list")
  result <- Savage_Dickey_BF(levels, normal_approximation = TRUE, silent = TRUE)
  expect_true(is.na(result$unavailable))
  expect_equal(as.numeric(result$valid), 1, tolerance = 1e-14)
  expect_s3_class(attr(result$unavailable, "numerical_diagnostics"), "BayesTools_hypothesis_numerical_unavailable")
})

test_that("affine point coordinates avoid collapsed translations", {

  arguments <- list(posterior = c(1, 2, 3), prior = prior("normal", list(0, 1)),
                    parameter = "theta", density_method = "normal",
                    logBF = TRUE)
  baseline <- do.call(hypothesis_BF, c(arguments, list(hypothesis = "theta = 0")))
  shifted <- do.call(hypothesis_BF, c(arguments, list(hypothesis = "theta + 1e100 = 1e100")))
  expect_equal(as.numeric(shifted$BF), as.numeric(baseline$BF), tolerance = 1e-12)
  shifted_diagnostics <- attr(shifted, "numerical_diagnostics")[[1L]]
  expect_equal(shifted_diagnostics$evaluation_value, 0)
  expect_equal(shifted_diagnostics$requested_value, 1e100)
  scaled <- do.call(hypothesis_BF, c(arguments, list(hypothesis = "2 * theta = 100")))
  direct <- do.call(hypothesis_BF, c(arguments, list(hypothesis = "theta = 50")))
  expect_equal(as.numeric(scaled$BF), as.numeric(direct$BF), tolerance = 1e-12)
  scaled_diagnostics <- attr(scaled, "numerical_diagnostics")[[1L]]
  direct_diagnostics <- attr(direct, "numerical_diagnostics")[[1L]]
  expect_equal(scaled_diagnostics$log_prior_height,
    direct_diagnostics$log_prior_height - log(2), tolerance = 1e-12)
  expect_equal(scaled_diagnostics$log_posterior_height,
    direct_diagnostics$log_posterior_height - log(2), tolerance = 1e-12)
  divided <- do.call(hypothesis_BF, c(arguments, list(hypothesis = "theta / 49 = 1")))
  diagnostics <- attr(divided, "numerical_diagnostics")[[1L]]
  expect_equal(diagnostics$log_prior_height, stats::dnorm(49, log = TRUE) + log(49), tolerance = 1e-12)
  expect_equal(diagnostics$log_posterior_height, stats::dnorm(49, 2, 1, log = TRUE) + log(49), tolerance = 1e-12)
  expect_equal(diagnostics$evaluation_value, 49)
  expect_error(do.call(hypothesis_BF, c(arguments, list(hypothesis = "theta - theta = 0"))),
               class = "BayesTools_point_mass_at_null")
  expect_error(do.call(hypothesis_BF, c(arguments, list(hypothesis = "theta * 1e-200 * 1e-200 = 0"))),
               class = "BayesTools_hypothesis_numerical_unavailable")
  for(expression in c("theta * (1e-200 * 1e-200) = 0", "theta * exp(-1000) = 0")){
    expect_error(do.call(hypothesis_BF, c(arguments, list(hypothesis = expression))),
      class = "BayesTools_hypothesis_numerical_unavailable")
  }
  constant_function <- do.call(hypothesis_BF, c(arguments, list(hypothesis = "sqrt(4) * theta = 100")))
  expect_equal(as.numeric(constant_function$BF), as.numeric(direct$BF), tolerance = 1e-12)
})

test_that("affine Boolean regions use exact declared probabilities", {

  result <- hypothesis_BF(posterior = c(-2, -1, 1, 2),
    prior = prior("normal", list(0, 1)), parameter = "theta",
    hypothesis = "(theta + 1e100 > 1e100) & (theta / 49 <= 1)",
    seed = 337, include_probabilities = TRUE)
  expect_equal(result$prior_prob_alt, stats::pnorm(49) - .5, tolerance = 1e-14)
  expect_true(length(attr(result, "prior_numerical_diagnostics")) == 1L)
  expect_false(any(grepl("prior_numerical_diagnostics", utils::capture.output(print(result)), fixed = TRUE)))
  expect_error(hypothesis_BF(c(-2, -1, 1, 2), prior("normal", list(0, 1)),
    "theta * 1e-200 * 1e-200 > 0", parameter = "theta"),
    class = "BayesTools_hypothesis_region_numerical_unavailable")
})

test_that("constant divisors preserve strict and inclusive atom boundaries", {

  draws <- data.frame(theta = c(48, 49, 50))
  forms <- c("theta / 49 >= 1", "theta / 49 > 1", "theta / -49 >= -1", "theta / -49 > -1")
  expected <- list(c(FALSE, TRUE, TRUE), c(FALSE, FALSE, TRUE),
                   c(TRUE, TRUE, FALSE), c(TRUE, FALSE, FALSE))
  observed <- lapply(forms, function(text){
    side <- hypothesis_parse(text)$statements[[1L]]$left
    .hypothesis_draw_region_indicator(side, draws)
  })
  expect_identical(observed, expected)
  expect_error(.hypothesis_linear_coefficients(parse(text = "theta * 1e-200 * 1e-200")[[1L]],
    "theta", draws), class = "BayesTools_hypothesis_numerical_unavailable")
})

test_that("live BF carriers preserve direction and invalidate changed values", {

  values <- .format_BF_from_log(c(710, 750, 800), BF = rep(Inf, 3))
  inverse <- .format_BF_from_log(c(710, 750, 800), BF01 = TRUE, BF = rep(Inf, 3))
  expect_equal(as.numeric(inverse)[1L] / exp(-710), 1, tolerance = 1e-14)
  expect_equal(attr(values[c(3, 1, 1)], "canonical_log_BF"), c(800, 710, 710))
  expect_null(attr(values * 2, "canonical_log_BF"))
  expect_null(attr(abs(values), "canonical_log_BF"))
  changed <- values
  changed[] <- rep(Inf, 3)
  expect_null(attr(changed, "canonical_log_BF"))
})

test_that("declared atoms share the normalized region and Boolean event", {

  law <- .prior_linear_combination_density(list(theta = prior_mixture(list(
    prior("point", list(49)), prior("normal", list(49, 1))), is_null = c(TRUE, FALSE))),
    c(theta = 1), n_grid = 1024)
  forms <- c("theta / 49 >= 1", "theta / 49 > 1", "theta / -49 >= -1", "theta / -49 > -1",
             "!(theta / 49 < 1)", "(theta / 49 >= 1) | (theta / 49 > 1)")
  forms <- c(forms, "theta * (1 / 49) >= 1", "theta * (1 / 49) > 1")
  masses <- vapply(forms, function(text){
    .hypothesis_prior_density_prob(law, hypothesis_parse(text)$statements[[1L]]$left, "theta")
  }, numeric(1))
  expect_equal(unname(masses), c(.75, .25, .75, .25, .75, .75, .75, .25), tolerance = 1e-14)
})

test_that("supported deterministic masses and sampled fallback retain their variance", {

  law <- .prior_linear_combination_density(list(theta = prior("normal", list(0, 1))), c(theta = 1), n_grid = 128)
  quantity <- .hypothesis_quantity_from_draws(data.frame(theta = c(-2, -1, 1, 2)),
    data.frame(theta = c(-3, -2, -1, 1)), "theta", parameter = "theta", prior_density = law)
  scalar <- hypothesis_parse("theta > 0")$statements[[1L]]$left
  boolean <- hypothesis_parse("theta > -1 & theta < 1")$statements[[1L]]$left
  sampled <- hypothesis_parse("abs(theta) < 2")$statements[[1L]]$left
  masses <- lapply(list(scalar, boolean, sampled), function(side) .hypothesis_region_mass(quantity, side, TRUE))
  expect_equal(as.numeric(masses[[1L]]), .5, tolerance = 1e-14)
  expect_equal(as.numeric(masses[[2L]]), stats::pnorm(1) - stats::pnorm(-1), tolerance = 1e-14)
  expect_identical(attr(masses[[3L]], "route"), "sampled")
  scalar_arguments <- list(quantity, scalar, TRUE)
  sampled_arguments <- list(quantity, sampled, TRUE)
  if("mass" %in% names(formals(.hypothesis_region_log_mass_mc_var))){
    scalar_arguments$mass <- masses[[1L]]
    sampled_arguments$mass <- masses[[3L]]
  }
  expect_identical(do.call(.hypothesis_region_log_mass_mc_var, scalar_arguments), 0)
  expect_equal(do.call(.hypothesis_region_log_mass_mc_var, sampled_arguments),
    stats::var(c(0, 0, 1, 1)) / (4 * .5^2), tolerance = 1e-14)
})

test_that("log-bound tables bind row identity and never revive replaced carriers", {

  result <- hypothesis_BF(c(1, 2, 3), prior("normal", list(0, 1)),
    c("theta = 40", "theta = 41"), parameter = "theta", density_method = "normal")
  selected <- result[c(2, 1, 1), , drop = FALSE]
  expect_equal(as.numeric(update(selected, logBF = TRUE)$BF), c(-80, -78, -78), tolerance = 1e-12)
  expect_equal(attr(selected, "raw_log_BF"), c(-80, -78, -78), tolerance = 1e-12)
  replaced <- result
  replaced$BF <- c(Inf, Inf)
  expect_true(all(is.infinite(as.numeric(update(replaced, logBF = TRUE)$BF))))
  replaced <- result
  replaced$BF[] <- c(0, 0)
  expect_null(attr(replaced$BF, "canonical_log_BF"))
  expect_true(all(is.infinite(as.numeric(update(replaced, logBF = TRUE)$BF))))
  for(exported in list(as.data.frame(selected), data.frame(selected))){
    expect_null(attr(exported$BF10, "canonical_log_BF"))
    expect_identical(class(exported), "data.frame")
  }
  expect_null(attr(result[, "Null", drop = FALSE], "raw_log_BF"))
})

test_that("huge finite prior logs retain eligibility with a genuine log ordinate", {

  gaussian <- prior("normal", list(0, 1))
  attr(gaussian, "multiply_by") <- "sigma"
  law <- .prior_linear_combination_density(list(theta = gaussian, sigma = prior("lognormal", list(0, 40))),
    c(theta = 1), n_grid = 128)
  log_height <- prior_density_ordinate(law, 0)$log_density
  expect_equal(log_height, 799.0810614667953, tolerance = 2e-13)
  posterior <- c(-1, 0, 1)
  class(posterior) <- c("marginal_posterior.simple", "marginal_posterior")
  posterior <- .bt_meta_assign(posterior, list(prior_density = law, atoms = posterior_atom_attribute()))
  expect_equal(attr(Savage_Dickey_BF(posterior, normal_approximation = TRUE, silent = TRUE), "log_BF"),
    800, tolerance = 2e-13)
  unit <- .posterior_log_ordinate_attribute(0, log_height, "unit point part", "precomputed")
  expect_equal(.posterior_ordinate_from_attribute(unit, 0)$log_y, log_height)
  expect_error(.hypothesis_log_ratio(-5e199, -5e199, normal = TRUE),
    class = "BayesTools_hypothesis_numerical_unavailable")
  expect_equal(.hypothesis_log_ratio(799.0811, 799.0811, normal = TRUE)$log_BF, 0)
})

test_that("formula measure classes cover declared laws and propagate missing metadata", {

  for(reason in c("state_dependent_map", "nonlinear_map", "incompatible_prior_recipes",
                 "missing_multiplier_law", "numerical_scale_unavailable")){
    expect_error(.bt_formula_density_stop("Unavailable.", reason = reason),
      class = "BayesTools_formula_measure_unavailable")
  }
  for(reason in c("unknown_target", "missing_source_coordinates", "missing_prior_list", "arbitrary_program_error")){
    condition <- tryCatch(.bt_formula_density_stop("Missing.", reason = reason), error = identity)
    expect_false(inherits(condition, "BayesTools_formula_measure_unavailable"))
  }
})

.inference_component_fixture <- function(multiplier_gate = FALSE, return_fit = FALSE){

  mixture <- prior_mixture(list(prior("uniform", list(if(multiplier_gate) 1 else 0, if(multiplier_gate) 2 else 1)),
    prior("uniform", list(10, 11))), is_null = c(FALSE, FALSE))
  slope <- if(multiplier_gate) prior("point", list(2)) else mixture
  attr(slope, "multiply_by") <- if(multiplier_gate) "sigma" else -3
  formula <- JAGS_formula(~ x, "mu", data.frame(x = c(10, 20, 30)),
    list(intercept = prior("point", list(5)), x = slope), formula_scale = TRUE)
  values <- cbind(mu_intercept = rep(5, 4), mu_x = if(multiplier_gate) rep(2, 4) else c(.2, .8, 10.2, 10.8))
  extra <- list()
  if(multiplier_gate){
    extra <- list(sigma = mixture)
    values <- cbind(values, sigma = c(1.2, 1.8, 10.2, 10.8), sigma_indicator = c(1, 1, 2, 2))
  }else values <- cbind(values, mu_x_indicator = c(1, 1, 2, 2))
  fit <- .parameter_catalog_test_fit(coda::mcmc.list(coda::mcmc(values)),
    c(formula$prior_list, extra), list(mu = formula$formula_design), list(mu = formula$formula_scale))
  if(return_fit) return(fit)
  # The formula applies its own multiplier to the fitted coefficients.
  samples <- as_mixed_posteriors(fit, c("mu_intercept", "mu_x"), apply_modifiers = FALSE)
  producer <- marginal_posterior(samples, "mu_intercept", formula = ~ x, at = list(x = 1),
                                 prior_samples = TRUE)$intercept
  list(samples = samples, producer = producer)
}

test_that("direct and compiled combinations retain canonical component supports", {

  for(gate in c(FALSE, TRUE)){
    fixture <- .inference_component_fixture(gate)
    producer <- fixture$producer
    expected <- if(gate) list(c(7, 9), c(25, 27)) else list(c(2, 5), c(-28, -25))
    components <- .posterior_components_get(producer)
    expect_identical(lapply(components$supports, `[[`, "bounds"), expected)
    parameter <- "mu_intercept"
    quantity <- .as_hypothesis_quantities(producer, NULL,
      hypothesis_parse("mu_intercept + 0 = 2")$statements, parameter)[[1L]]
    direct <- .hypothesis_linear_point_marginal(quantity,
      hypothesis_parse("mu_intercept + 0 = 2")$statements[[1L]]$left)
    expect_identical(.posterior_components_get(direct$posterior)$index, components$index)
    expect_identical(lapply(.posterior_components_get(direct$posterior)$supports, `[[`, "bounds"), expected)
    fixed <- rep(0, length(producer))
    class(fixed) <- c("marginal_posterior.simple", "marginal_posterior", "numeric")
    fixed <- .bt_meta_assign(fixed, list(linear_weights = .bt_meta_get(producer, "linear_weights") * 0,
      atoms = .posterior_atoms_new(locations = matrix(0), mass = 1, column_names = "value"),
      prior_context = .bt_meta_get(producer, "prior_context"),
      condition = .bt_meta_get(producer, "condition")))
    levels <- list(A = fixed, B = producer)
    class(levels) <- c("marginal_posterior.factor", "marginal_posterior", "list")
    attr(levels, "parameter") <- parameter
    # The zero reference is deterministic on the same rows as the producer.
    # A loose list cannot establish this pairing.
    expect_error(hypothesis_linear_target(levels, "mu_intercept[B] - mu_intercept[A] = 2", parameter),
                 class = "BayesTools_incompatible_population")
    levels <- .bt_bind_marginals(levels, fixture$samples)
    compiled <- hypothesis_linear_target(levels, "mu_intercept[B] - mu_intercept[A] = 2", parameter)
    expect_equal(as.numeric(compiled$posterior), as.numeric(producer), tolerance = 1e-14)
    expect_identical(lapply(.posterior_components_get(compiled$posterior)$supports, `[[`, "bounds"), expected)
    expect_identical(.bt_meta_get(compiled$posterior, "linear_weight_space"), "formula_contribution")
    boundary <- if(gate) 7 else 2
    baseline <- hypothesis_BF(producer, hypothesis = paste("mu_intercept =", boundary), parameter = parameter)
    direct_result <- hypothesis_BF(producer, hypothesis = paste("mu_intercept + 0 =", boundary), parameter = parameter)
    target <- hypothesis_linear_target(levels, paste("mu_intercept[B] - mu_intercept[A] =", boundary), parameter)
    compiled_result <- hypothesis_BF(target$posterior, hypothesis = target$hypothesis, parameter = target$parameter)
    expect_equal(as.numeric(direct_result$BF), as.numeric(baseline$BF), tolerance = 1e-13)
    expect_equal(as.numeric(compiled_result$BF), as.numeric(baseline$BF), tolerance = 1e-13)
  }
})

test_that("public missing formula targets and priors propagate outside the measure family", {

  fit <- .inference_component_fixture(return_fit = TRUE)
  missing_target <- tryCatch(JAGS_formula_prior_density(fit, "mu", "missing"), error = identity)
  expect_true(inherits(missing_target, "BayesTools_formula_prior_density_unavailable"))
  expect_false(inherits(missing_target, "BayesTools_formula_measure_unavailable"))
  expect_identical(missing_target$reason, "unknown_target")
  attr(fit, "prior_list") <- NULL
  missing_priors <- tryCatch(JAGS_formula_prior_density(fit, "mu", "mu_x"), error = identity)
  expect_true(inherits(missing_priors, "condition"))
  expect_false(inherits(missing_priors, "BayesTools_formula_measure_unavailable"))
})

test_that("nonlocal constructor diagnoses loss of derived tau", {

  for(distribution in c("moment", "invmoment")){
    parameters <- list(mode = 1e-200)
    if(distribution == "invmoment") parameters$df <- 1
    expect_error(prior(distribution, parameters),
      "The supplied 'mode' yields a derived 'tau' outside representable positive range.", fixed = TRUE)
  }
})

test_that("marginal estimate exports remove hidden logs and preserve numeric values", {

  posterior <- c(1, 2, 3)
  class(posterior) <- c("marginal_posterior.simple", "marginal_posterior", "numeric")
  law <- .prior_linear_combination_density(list(theta = prior("normal", list(0, 1))), c(theta = 1), n_grid = 128)
  posterior <- .bt_meta_assign(posterior, list(prior_density = law, atoms = posterior_atom_attribute()))
  BF <- Savage_Dickey_BF(posterior, null_hypothesis = 40, normal_approximation = TRUE, silent = TRUE)
  result <- marginal_estimates_table(list(theta = posterior), list(theta = BF), "theta", logBF = TRUE)
  expect_equal(as.numeric(result$inclusion_BF), -78, tolerance = 1e-12)
  for(exported in list(as.data.frame(result), data.frame(result))){
    expect_null(attr(exported$inclusion_BF, "canonical_log_BF"))
    expect_null(attr(exported, "raw_log_BF"))
    expect_equal(as.numeric(exported$inclusion_BF), -78, tolerance = 1e-12)
  }
})

test_that("repeated component gates and declared weight spaces require alignment", {

  fixture <- .inference_component_fixture()
  producer <- fixture$producer
  context <- .bt_meta_get(producer, "prior_context")
  weights <- .bt_meta_get(producer, "linear_weights")[1L, ]
  components <- .posterior_components_get(producer)
  second <- .posterior_components_set(producer, .posterior_components_new(
    rev(components$index), components$supports, components$keys))
  expect_error(.hypothesis_linear_components(list(producer, second), context,
    weights, list(a = 0, b = 1), length(producer)), class = "BayesTools_linear_target_unavailable")
  second <- .bt_meta_set(producer, "linear_weight_space", "coefficient")
  levels <- list(A = producer, B = second)
  class(levels) <- c("marginal_posterior.factor", "marginal_posterior", "list")
  # Keep the pairing valid so the incompatible weight spaces are tested.
  attr(levels, "parameter") <- "mu_intercept"
  levels <- .bt_bind_marginals(levels, fixture$samples)
  failure <- expect_error(
    hypothesis_linear_target(levels, "mu_intercept[A] + mu_intercept[B] = 2", "mu_intercept"),
    class = "BayesTools_linear_target_unavailable"
  )
  expect_identical(failure$reason, "weight_space")
})
