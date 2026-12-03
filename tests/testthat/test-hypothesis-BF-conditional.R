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

.hypothesis_conditional_test_fit <- function(intercept_null = TRUE, seed = 7L,
                                             n = 4000L, p_intercept = 0.8,
                                             p_factor = 0.4){

  set.seed(seed)
  data <- data.frame(f = factor(rep(c("A", "B", "C"), 2)))
  priors <- list(
    intercept = if(intercept_null){
      prior_spike_and_slab(prior("normal", list(0, 1)))
    }else{
      prior("normal", list(0, 1))
    },
    f = prior_spike_and_slab(prior_factor("mnormal", list(0, 0.5), contrast = "meandif"))
  )
  compiled <- JAGS_formula(~ 1 + f, "mu", data, priors)

  included_f <- stats::rbinom(n, 1, p_factor)
  slab_f     <- cbind(stats::rnorm(n, -0.15, 0.12), stats::rnorm(n, -0.10, 0.12))
  slab_i     <- stats::rnorm(n, 0.25, 0.10)
  draws <- cbind(
    mu_f_indicator = included_f, mu_f_inclusion = 0.5,
    "mu_f[1]" = slab_f[, 1] * included_f, "mu_f[2]" = slab_f[, 2] * included_f,
    "mu_f_variable[1]" = slab_f[, 1], "mu_f_variable[2]" = slab_f[, 2],
    sigma = abs(stats::rnorm(n, 1, 0.1))
  )
  if(intercept_null){
    included_i <- stats::rbinom(n, 1, p_intercept)
    draws <- cbind(
      mu_intercept_indicator = included_i, mu_intercept_inclusion = 0.5,
      mu_intercept = slab_i * included_i, mu_intercept_variable = slab_i, draws
    )
  }else{
    draws <- cbind(mu_intercept = slab_i, draws)
  }
  all_priors <- c(compiled$prior_list,
                  list(sigma = prior("normal", list(0, 1), list(0, Inf))))

  .parameter_catalog_test_fit(
    coda::mcmc.list(coda::mcmc(draws)), all_priors,
    list(mu = compiled$formula_design), list(mu = compiled$formula_scale)
  )
}

# The marginal means of the factor of the fit, as a provider of a model class.
.hypothesis_conditional_marginal_model <- function(fit, class, intercept_null = TRUE,
                                                   inference_model = fit){

  inference <- suppressWarnings(as_marginal_inference(
    model               = fit,
    parameters          = c("sigma", "mu_intercept", "mu_f"),
    marginal_parameters = "mu_f",
    conditional_list    = list(mu_f = c(if(intercept_null) "mu_intercept", "mu_f")),
    conditional_rule    = "OR",
    formula             = ~ f,
    silent              = TRUE,
    compute_BF          = FALSE
  ))
  registerS3method("hypothesis_provider", class, function(object, ...){
    provider <- list(
      kind = "marginal_means", object = object, build = "BayesTools",
      refit_class = NULL, caller = "toy()", ordinate_label = "toy ordinates",
      density_methods = "KDE",
      inference = inference, inference_model = inference_model,
      model_averaged = TRUE, capability_object = "source",
      select = function(hypothesis, parameter){
        list(parameter = "mu_f", aliases = list(f = "mu_f"))
      },
      density_method_default = function() "KDE",
      density_control_default = function(density_method) NULL,
      metadata = function(){
        list(term_map = data.frame(
          parameter = c("mu_intercept", "mu_f"), term = c("intercept", "f"),
          label = c("intercept", "f"), stringsAsFactors = FALSE
        ))
      }
    )
    class(provider) <- c("BayesTools_hypothesis_provider", "list")
    provider
  }, envir = asNamespace("BayesTools"))

  list(model = structure(list(tag = class), class = class), inference = inference)
}

.hypothesis_conditional_draws <- function(fit){

  as.matrix(BayesTools:::.fit_to_posterior(fit))
}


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
  expect_match(conditionMessage(error), "Refit the model without the null component of 'f'.",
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

  # an event without posterior draws is refused with its remedy
  excluded <- .hypothesis_conditional_test_fit(p_factor = 0)
  empty <- .hypothesis_conditional_marginal_model(excluded, "bt_hypothesis_conditional_empty")
  error <- expect_error(hypothesis_BF_model(empty$model, "f[A] = f[B]"),
                        class = "BayesTools_hypothesis_target")
  expect_match(conditionMessage(error), "Refit the model without the null component of 'f'.",
               fixed = TRUE)
})
