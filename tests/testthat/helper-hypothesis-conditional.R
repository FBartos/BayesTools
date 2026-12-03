# Synthetic model-averaged fits for the tests of conditional hypotheses: a
# compiled formula with an intercept and a three-level factor (mean-difference
# contrasts) with spike-and-slab priors, and draws with known inclusion
# indicators.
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
                                                   inference_model = fit, modify = NULL){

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
  if(is.function(modify)){
    inference <- modify(inference)
  }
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
