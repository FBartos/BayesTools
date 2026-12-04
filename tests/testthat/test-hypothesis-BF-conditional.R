skip_if_not_test_profile("unit")

# ============================================================================ #
# TEST FILE: Conditioning of fit-level hypothesis Bayes factors
# ============================================================================ #
#
# hypothesis_BF() of a fitted model tests each quantity within its inclusion
# event by default, on coefficients and on marginal means alike. The fits are
# synthetic: a compiled formula with an intercept and a three-level factor
# (mean-difference contrasts) with spike-and-slab priors, and draws with known
# inclusion indicators.
#
# ============================================================================ #

test_that("a coefficient with a null component is tested within its inclusion by default", {

  fit   <- .hypothesis_conditional_test_fit()
  draws <- .hypothesis_conditional_draws(fit)
  share <- mean(draws[, "mu_f_indicator"] == 1)

  # the conditional draws declare the share of the posterior draws in the event
  samples <- as_mixed_posteriors(fit, "mu_f", conditional = "mu_f")
  expect_identical(posterior_metadata(samples$mu_f, "condition")$probability, share)
  expect_null(posterior_metadata(as_mixed_posteriors(fit, "mu_f")$mu_f, "condition")$probability)

  # point, region, and point-against-region statements need no argument
  default <- expect_no_warning(hypothesis_BF(
    fit, c("f[A] = f[B]", "f[A] > f[B]", "f[A] > f[B] vs f[A] = f[B]"), seed = 1
  ))
  explicit <- hypothesis_BF(
    fit, c("f[A] = f[B]", "f[A] > f[B]", "f[A] > f[B] vs f[A] = f[B]"),
    conditional = TRUE, seed = 1
  )
  expect_identical(attr(default, "raw_log_BF"), attr(explicit, "raw_log_BF"))
  expect_true(all(is.finite(attr(default, "raw_log_BF"))))
  expect_identical(attr(default, "footnotes"), paste0(
    "f: conditional on its inclusion (posterior probability ",
    format(round(share, 3), nsmall = 3), ")."
  ))

  # the model-averaged statement is opt-in: no event line, no warning, and a
  # point at the prior point mass is refused
  averaged <- expect_no_warning(hypothesis_BF(fit, "f[A] > f[B]", conditional = FALSE, seed = 1))
  expect_null(attr(averaged, "footnotes"))
  expect_false(identical(attr(averaged, "raw_log_BF"), attr(default, "raw_log_BF")[[2L]]))
  expect_error(hypothesis_BF(fit, "f[A] = 0", conditional = FALSE),
               class = "BayesTools_point_mass_at_null")
})


test_that("the event line names the quantity as the statement writes it", {

  fit   <- .hypothesis_conditional_test_fit()
  draws <- .hypothesis_conditional_draws(fit)
  share <- function(indicator) {
    paste0(" (posterior probability ", format(round(mean(draws[, indicator] == 1), 3), nsmall = 3), ").")
  }
  printed <- function(result) {
    lines <- utils::capture.output(print(result))
    lines[grepl("conditional on", lines, fixed = TRUE)]
  }

  # a spike-and-slab factor is named by the root of its levels, a coefficient
  # by its reference; the prefixed and the canonical names as written
  result <- hypothesis_BF(fit, c("f[A] > 0", "intercept > 0.2", "(mu) intercept > 0.1"), seed = 1)
  expect_identical(printed(result), c(
    paste0("f: conditional on its inclusion", share("mu_f_indicator")),
    paste0("intercept: conditional on its inclusion", share("mu_intercept_indicator")),
    paste0("(mu) intercept: conditional on its inclusion", share("mu_intercept_indicator"))
  ))
  expect_identical(printed(hypothesis_BF(fit, c("mu_f[A] > mu_f[B]", "f[A] > f[B]"), seed = 1)), c(
    paste0("mu_f: conditional on its inclusion", share("mu_f_indicator")),
    paste0("f: conditional on its inclusion", share("mu_f_indicator"))
  ))
  # statements that write the quantity alike share one line
  expect_identical(printed(hypothesis_BF(fit, c("f[A] > 0", "f[B] < f[C]"), seed = 1)),
                   paste0("f: conditional on its inclusion", share("mu_f_indicator")))
})


test_that("conditioning does not change the test of a quantity without a null component", {

  fit <- .hypothesis_conditional_test_fit(intercept_null = FALSE)
  statements <- c("intercept > 0.2", "intercept = 0.2", "intercept > 0.2 vs intercept = 0.2")
  default  <- expect_no_warning(hypothesis_BF(fit, statements, seed = 1))
  averaged <- hypothesis_BF(fit, statements, conditional = FALSE, seed = 1)
  expect_identical(attr(default, "raw_log_BF"), attr(averaged, "raw_log_BF"))
  expect_null(attr(default, "footnotes"))

  # a random-effect quantity without an inclusion gate is always included
  expect_error(
    BayesTools:::.bt_parameter_mixed_posterior(
      fit, parameter_catalog_resolve(parameter_catalog(fit), "sigma"), conditional = TRUE
    ),
    class = "BayesTools_no_inclusion_event"
  )
})


test_that("an inclusion event without posterior draws is refused with its remedy", {

  fit <- .hypothesis_conditional_test_fit(p_factor = 0)
  error <- expect_error(hypothesis_BF(fit, "f[A] = f[B]"), class = "BayesTools_hypothesis_target")
  expect_s3_class(error, "BayesTools_hypothesis_unavailable")
  expect_match(conditionMessage(error), "No posterior draw includes 'f'", fixed = TRUE)
  expect_match(conditionMessage(error), "Fit the model without the null component of 'f'.",
               fixed = TRUE)
  expect_no_match(conditionMessage(error), "conditional = FALSE", fixed = TRUE)
})


test_that("a contributing parameter without a null component makes an OR event hold in every draw", {

  expect_true(BayesTools:::.condition_prior_always_included(prior("normal", list(0, 1))))
  expect_true(BayesTools:::.condition_prior_always_included(
    prior_factor("mnormal", list(0, 1), contrast = "meandif")
  ))
  expect_false(BayesTools:::.condition_prior_always_included(prior("spike", list(0))))
  expect_false(BayesTools:::.condition_prior_always_included(
    prior_spike_and_slab(prior("normal", list(0, 1)))
  ))
  expect_false(BayesTools:::.condition_prior_always_included(NULL))
  # a mixture is always included when all its components are alternatives
  expect_true(BayesTools:::.condition_prior_always_included(prior_mixture(
    list(prior("normal", list(0, 1)), prior("normal", list(0, 2))), is_null = c(FALSE, FALSE)
  )))
  expect_false(BayesTools:::.condition_prior_always_included(prior_mixture(
    list(prior("spike", list(0)), prior("normal", list(0, 1))), is_null = c(TRUE, FALSE)
  )))

  # the intercept is always included: every level is conditioned on nothing
  fit <- .hypothesis_conditional_test_fit(intercept_null = FALSE)
  emm <- .hypothesis_conditional_marginal_model(fit, "bt_hypothesis_conditional_always",
                                                intercept_null = FALSE)
  for(level in c("A", "B", "C")){
    condition <- posterior_metadata(emm$inference$conditional$mu_f[[level]], "condition")
    expect_true(condition$averaged)
    expect_identical(
      as.numeric(emm$inference$conditional$mu_f[[level]]),
      as.numeric(emm$inference$averaged$mu_f[[level]])
    )
  }
  # so both settings test a level on the same posterior, without an event line
  statements <- c("f[A] > 0", "f[A] = 0", "f[A] > 0 vs f[A] = 0")
  conditional <- hypothesis_BF_model(emm$model, statements, seed = 1)
  averaged    <- hypothesis_BF_model(emm$model, statements, conditional = FALSE, seed = 1)
  expect_identical(attr(conditional, "raw_log_BF"), attr(averaged, "raw_log_BF"))
  expect_null(attr(conditional, "footnotes"))

  # with the rule AND an always-included parameter does not change the event
  prior_list <- attr(fit, "prior_list", exact = TRUE)
  weights <- c(mu_intercept = 1, "mu_f[1]" = 0.5, "mu_f[2]" = 0.5)
  expect_identical(
    BayesTools:::.condition_event_active_labels(prior_list, weights, "mu_f", "AND"), "mu_f"
  )
  expect_identical(
    BayesTools:::.condition_event_active_labels(prior_list, weights, "mu_f", "OR"), character()
  )
})


test_that("marginal means are tested on one posterior that 'conditional' selects", {

  fit   <- .hypothesis_conditional_test_fit()
  draws <- .hypothesis_conditional_draws(fit)
  emm   <- .hypothesis_conditional_marginal_model(fit, "bt_hypothesis_conditional_emm")
  either <- mean(draws[, "mu_intercept_indicator"] == 1 | draws[, "mu_f_indicator"] == 1)

  # a level is conditioned on the inclusion of at least one contributing term
  condition <- posterior_metadata(emm$inference$conditional$mu_f$A, "condition")
  expect_setequal(condition$effective_conditional, c("mu_intercept", "mu_f"))
  expect_identical(condition$probability, either)

  # point, region, and point-against-region statements use the conditional level
  statements <- c("f[A] = 0", "f[A] > 0", "f[A] > 0 vs f[A] = 0")
  conditional <- expect_no_warning(hypothesis_BF_model(emm$model, statements, seed = 1))
  stored <- hypothesis_BF.default(
    emm$inference$conditional$mu_f, parameter = "mu_f", seed = 1,
    hypothesis = gsub("f[", "mu_f[", statements, fixed = TRUE)
  )
  expect_identical(attr(conditional, "raw_log_BF"), attr(stored, "raw_log_BF"))
  expect_identical(attr(conditional, "footnotes"), paste0(
    "f[A]: conditional on the inclusion of at least one of intercept, f ",
    "(posterior probability ", format(round(either, 3), nsmall = 3), ")."
  ))

  # the averaged marginal mean has a point mass where both terms are excluded
  region <- hypothesis_BF_model(emm$model, "f[A] > 0", conditional = FALSE, seed = 1)
  direct <- hypothesis_BF.default(emm$inference$averaged$mu_f, hypothesis = "mu_f[A] > 0",
                                  parameter = "mu_f", seed = 1)
  expect_identical(attr(region, "raw_log_BF"), attr(direct, "raw_log_BF"))
  expect_null(attr(region, "footnotes"))
  expect_error(hypothesis_BF_model(emm$model, "f[A] = 0", conditional = FALSE),
               class = "BayesTools_point_mass_at_null")

  # point and region statements, and points on several levels, share a call
  mixed <- hypothesis_BF_model(emm$model, c("f[A] = 0", "f[B] > 0", "f[C] = 0"), seed = 1)
  expect_identical(nrow(mixed), 3L)
  expect_identical(attr(mixed, "raw_log_BF")[[1L]], attr(conditional, "raw_log_BF")[[1L]])
})


test_that("the event line of marginal means names the tested term by its parameter", {

  fit   <- .hypothesis_conditional_test_fit()
  draws <- .hypothesis_conditional_draws(fit)
  emm   <- .hypothesis_conditional_marginal_model(fit, "bt_hypothesis_conditional_terms")
  share <- format(round(mean(draws[, "mu_intercept_indicator"] == 1 | draws[, "mu_f_indicator"] == 1), 3), nsmall = 3)
  # providers whose terms are displayed by other labels than their names
  relabelled <- function(class, labels){
    provider <- hypothesis_provider(emm$model)
    provider$metadata <- function(){
      list(term_map = data.frame(parameter = c("mu_intercept", "mu_f"), term = c("intercept", "f"),
                                 label = labels, stringsAsFactors = FALSE))
    }
    registerS3method("hypothesis_provider", class, function(object, ...) provider,
                     envir = asNamespace("BayesTools"))
    structure(list(), class = class)
  }
  line <- function(model){
    attr(hypothesis_BF_model(model, "mu_f[A] > 0", seed = 1), "footnotes")
  }

  # the tested term is named as the statement writes it, the other term by
  # its label, also when the labels differ from the term names or coincide
  expect_identical(line(relabelled("bt_hypothesis_conditional_distinct", c("intercept display", "factor display"))),
    paste0("mu_f[A]: conditional on the inclusion of at least one of intercept display, mu_f ",
           "(posterior probability ", share, ")."))
  expect_identical(line(relabelled("bt_hypothesis_conditional_same", c("f", "f"))),
    paste0("mu_f[A]: conditional on the inclusion of at least one of f, mu_f ",
           "(posterior probability ", share, ")."))
})


test_that("a combination of marginal means is conditioned on the terms that contribute to it", {

  fit   <- .hypothesis_conditional_test_fit()
  draws <- .hypothesis_conditional_draws(fit)
  emm   <- .hypothesis_conditional_marginal_model(fit, "bt_hypothesis_conditional_contrast")
  share <- mean(draws[, "mu_f_indicator"] == 1)

  # the intercept cancels in a difference of two levels: the event is the
  # inclusion of the factor, and the test is that of the fitted coefficients
  statements <- c("f[A] = f[B]", "f[A] > f[B]", "f[A] > f[B] vs f[A] = f[B]")
  marginal    <- expect_no_warning(hypothesis_BF_model(emm$model, statements, seed = 1))
  coefficient <- hypothesis_BF(fit, statements, seed = 1)
  expect_lt(max(abs(attr(marginal, "raw_log_BF") - attr(coefficient, "raw_log_BF"))), 1e-8)
  expect_identical(attr(marginal, "footnotes"), paste0(
    "f: conditional on its inclusion (posterior probability ",
    format(round(share, 3), nsmall = 3), ")."
  ))

  # an average of levels keeps the intercept: it has the event of its levels
  average <- hypothesis_BF_model(emm$model, "(f[A] + f[B]) / 2 = 0", seed = 1)
  expect_match(attr(average, "footnotes"), "at least one of intercept, f", fixed = TRUE)

  # the averaged difference has a point mass where the factor is excluded
  expect_error(hypothesis_BF_model(emm$model, "f[A] = f[B]", conditional = FALSE),
               class = "BayesTools_linear_target_unavailable")

  # without the fitted model the difference keeps the event of its levels,
  # under which the factor can still be excluded
  stored <- .hypothesis_conditional_marginal_model(
    fit, "bt_hypothesis_conditional_stored", inference_model = NULL
  )
  expect_error(hypothesis_BF_model(stored$model, "f[A] = f[B]"),
               class = "BayesTools_linear_target_unavailable")

  # levels conditioned on different events are not combined in one statement,
  # and without the fitted model their combination has no event of its own
  mixed <- .hypothesis_conditional_marginal_model(
    fit, "bt_hypothesis_conditional_mixed", inference_model = NULL,
    modify = function(inference){
      event <- BayesTools:::.condition_event(attr(fit, "prior_list", exact = TRUE), "mu_f", "OR")
      inference$conditional$mu_f$B <- BayesTools:::.condition_event_set_attributes(
        inference$conditional$mu_f$B, event, effective = TRUE
      )
      inference
    }
  )
  expect_error(hypothesis_BF_model(mixed$model, "f[A] = f[B]"),
               "conditioned on different events", class = "BayesTools_hypothesis_target")
  expect_error(hypothesis_BF_model(mixed$model, "f[A] > 0 & f[B] > 0"),
               "conditioned on different events", class = "BayesTools_hypothesis_statement")
  expect_identical(nrow(hypothesis_BF_model(mixed$model, c("f[A] > 0", "f[B] > 0"), seed = 1)), 2L)
  expect_s3_class(hypothesis_BF_model(mixed$model, "f[A] > 0 & f[B] > 0", conditional = FALSE, seed = 1),
                  "BayesTools_hypothesis_BF")

  # an event without posterior draws is refused with its remedy
  excluded <- .hypothesis_conditional_test_fit(p_factor = 0)
  empty <- .hypothesis_conditional_marginal_model(excluded, "bt_hypothesis_conditional_empty")
  error <- expect_error(hypothesis_BF_model(empty$model, "f[A] = f[B]"),
                        class = "BayesTools_hypothesis_target")
  expect_match(conditionMessage(error), "Fit the model without the null component of 'f'.",
               fixed = TRUE)
})
