#' @title Model-average marginal posterior distributions and
#' marginal Bayes factors
#'
#' @description Creates marginal model-averaged and conditional
#' posterior distributions based on a list of models, vector of parameters,
#' formula, and a list of indicators of the null or alternative hypothesis models
#' for each parameter. Computes inclusion Bayes factors for each
#' marginal estimate via a Savage-Dickey density approximation.
#'
#' @param marginal_parameters parameters for which the the marginal summary
#' should be created
#' @param parameters all parameters included in the model_list that are
#' relevant for the formula (all of which need to have specification of
#' \code{is_null_list})
#' Parameter keys must be unique, nonmissing and nonempty. Unnamed
#' \code{is_null_list} entries bind positionally; complete unique names bind by
#' key. Null masks are normalized before conditional model filtering.
#' @param seed seed for random number generation. The caller's random-number
#' state (\code{.Random.seed} and \code{RNGkind()}) is restored afterwards.
#' With \code{NULL}, each model-averaging step draws its sampling seed from the
#' caller's random-number stream.
#' @param density_method posterior density method used for Savage-Dickey Bayes
#' factors. Currently only \code{"KDE"} is supported by
#' \code{marginal_inference()} and \code{as_marginal_inference()} because
#' generic model-averaged marginal posteriors do not have a well-defined
#' precomputed density source.
#' @inheritParams ensemble_inference
#' @inheritParams marginal_posterior
#' @inheritParams Savage_Dickey_BF
#'
#' @details A parameter or level whose conditional marginal posterior has a
#' declared point mass at the null hypothesis (e.g., the reference level of a
#' treatment-coded factor, fixed at zero) gets an \code{NA} inclusion Bayes
#' factor with the reason in its \code{"warnings"} attribute, which summary
#' tables report; the other parameters and levels are computed. A parameter
#' (scalar marginal) or level whose posterior ordinate is numerically
#' unavailable (for example, a kernel estimate from identical draws) gets an
#' \code{NA} inclusion Bayes factor with the reason in the same way.
#'
#' @return \code{marginal_inference} returns an object of class 'marginal_inference'.
#'
#' @seealso [ensemble_inference] [mix_posteriors] [BayesTools_ensemble_tables]
#'
#' @export
marginal_inference <- function(model_list, marginal_parameters, parameters, is_null_list, formula,
                               null_hypothesis = 0, normal_approximation = FALSE,
                               n_samples = 10000, seed = NULL, silent = FALSE,
                               density_method = "KDE"){

  # A seeded call leaves the caller's random-number state as it found it.
  if(!is.null(seed)){
    rng_state <- .bt_rng_state()
    on.exit(.bt_rng_restore(rng_state), add = TRUE)
  }

  # check input (majority of the checks performed within mix_posteriors)
  .Savage_Dickey_BF.check_settings(null_hypothesis, normal_approximation, silent)
  check_int(n_samples, "n_samples")
  check_list(model_list, "model_list")
  check_char(parameters, "parameters", check_length = FALSE)
  check_char(marginal_parameters, "marginal_parameters", check_length = FALSE)
  check_list(is_null_list, "is_null_list", check_length = length(parameters))
  is_null_list <- .model_averaging_bind_parameter_list(
    is_null_list, parameters, "is_null_list", "parameters"
  )
  is_null_list <- lapply(is_null_list, .model_averaging_is_null,
                         n_models = length(model_list))
  if(!all(unlist(sapply(model_list, function(m) sapply(attr(m[["fit"]], "prior_list"), function(p) is.prior(p))))))
    stop("model_list:priors must contain 'BayesTools' priors")
  density_method <- .marginal_inference_density_method(density_method)


  # create one full model-averaged ensemble
  averaged_posterior <- mix_posteriors(
    model_list   = model_list,
    parameters   = parameters,
    is_null_list = is_null_list,
    seed         = seed,
    n_samples    = n_samples,
    conditional  = FALSE
  )

  # prepare output object
  out <- list(
    conditional = list(),
    averaged    = list(),
    inference   = list()
  )

  for(i in seq_along(marginal_parameters)){

    if(!marginal_parameters[i] %in% parameters){
      warning("Marginal inference for parameter '", marginal_parameters[i],
              "' is unavailable because it is not included in 'parameters'.",
              immediate. = TRUE, call. = FALSE)
      next
    }
    if(all(is_null_list[[marginal_parameters[i]]])){
      warning(paste0("parameter '", marginal_parameters[i], "' does not contain any alternative hypothesis models."), immediate. = TRUE, call. = FALSE)
      next
    }

    # obtain model-averaged posterior conditional on including the parameter of interest
    # (different from individual conditionals)
    temp_conditional_posterior <- mix_posteriors(
      model_list   = model_list[!is_null_list[[marginal_parameters[i]]]],
      parameters   = parameters,
      is_null_list = lapply(is_null_list, function(l) l[!is_null_list[[marginal_parameters[i]]]]),
      seed         = seed,
      n_samples    = n_samples,
      conditional  = FALSE
    )

    # compute the marginals
    out[["averaged"]][[marginal_parameters[i]]] <- marginal_posterior(
      samples           = averaged_posterior,
      parameter         = marginal_parameters[i],
      formula           = formula,
      prior_samples     = TRUE,
      n_samples         = n_samples
    )
    out[["conditional"]][[marginal_parameters[i]]] <- marginal_posterior(
      samples           = temp_conditional_posterior,
      parameter         = marginal_parameters[i],
      formula           = formula,
      prior_samples     = TRUE,
      n_samples         = n_samples
    )

    # and inclusion Bayes factor
    out[["inference"]][[marginal_parameters[i]]] <- .Savage_Dickey_BF.checked(
      posterior            = out[["conditional"]][[marginal_parameters[i]]],
      null_hypothesis      = null_hypothesis,
      normal_approximation = normal_approximation,
      silent               = silent,
      density_method       = density_method,
      null_mass_NA         = TRUE
    )
  }

  attr(out, "null_hypothesis")      <- null_hypothesis
  attr(out, "normal_approximation") <- normal_approximation
  attr(out, "density_method")        <- density_method
  class(out) <- c(class(out), "marginal_inference")
  return(out)
}


#' @title Model-average marginal posterior distributions and
#' marginal Bayes factors based on BayesTools JAGS model via \code{marginal_inference}
#'
#' @description Creates marginal model-averaged and conditional
#' posterior distributions based on a BayesTools JAGS model, vector of parameters,
#' formula, and a list of conditional specifications for each parameter.
#' Computes inclusion Bayes factors for each marginal estimate via a Savage-Dickey
#' density approximation.
#'
#' @param marginal_parameters parameters for which the the marginal summary
#' should be created
#' @param conditional_list list of conditional parameters for each marginal parameter
#' Unnamed entries bind to \code{marginal_parameters} in supplied order;
#' uniquely named complete lists bind by key. Partial or mismatched names and
#' duplicate, missing or empty marginal keys are refused.
#' @param parameters all parameters included in the model_list that are
#' relevant for the formula (all of which need to have specification of
#' \code{is_null_list})
#' @param compute_BF whether to compute inclusion Bayes factors. When
#' \code{FALSE}, the averaged and conditional marginal posteriors are returned
#' and the \code{inference} list is empty.
#' @inheritParams as_mixed_posteriors
#' @inheritParams marginal_inference
#' @inheritParams Savage_Dickey_BF
#'
#' @details For \code{as_marginal_inference()}, \code{conditional_list} is
#' applied separately to each output marginal or level. A requested conditional
#' parameter is active only for levels whose linear combination has a nonzero
#' weight for that parameter. Requested conditionals with zero weight are ignored
#' for that level; if no requested conditionals are active, the level uses the
#' fully averaged posterior and prior context. Under the rule \code{"OR"} the
#' event of a level is that at least one of the parameters contributing to it
#' is included. A contributing parameter whose prior has no null component
#' (and is no point) is included in every model, so the event of such a level
#' holds in every draw and the level uses the fully averaged posterior as
#' well. Level comparisons require the
#' compared levels to use the same effective conditional subset and rule.
#' As in \code{marginal_inference()}, a parameter or level whose conditional
#' posterior has a declared point mass at the null hypothesis gets an
#' \code{NA} inclusion Bayes factor with the reason in its \code{"warnings"}
#' attribute.
#' Known prior-ordinate refusals and a numerically unavailable posterior
#' ordinate also produce \code{NA} plus the original reason, including scalar
#' marginal table results; direct scalar \code{Savage_Dickey_BF()} remains
#' strict.
#' A level whose effective conditional subset is non-empty and leaves no
#' draws is unavailable: it gets the warning \code{"No samples left after
#' conditioning."} (once per distinct conditioning event) and is absent from the
#' \code{conditional} and \code{inference} entries of its parameter, while the
#' other levels and the \code{averaged} marginals are kept. A parameter without
#' an available level has no \code{conditional} or \code{inference} entry.
#'
#' @return \code{as_marginal_inference} returns an object of class 'marginal_inference'.
#'
#' @seealso [marginal_inference] [as_mixed_posteriors]
#'
#' @export
as_marginal_inference <- function(model, marginal_parameters, parameters, conditional_list, conditional_rule, formula,
                                  null_hypothesis = 0, normal_approximation = FALSE,
                                  n_samples = 10000, silent = FALSE, force_plots = FALSE,
                                  density_method = "KDE", compute_BF = TRUE){

  # check input (majority of the checks performed within mix_posteriors)
  if(!inherits(model, "BayesTools_fit"))
    stop("'model' must be a 'BayesTools_fit'")
  .Savage_Dickey_BF.check_settings(null_hypothesis, normal_approximation, silent)
  check_int(n_samples, "n_samples")
  check_char(parameters, "parameters", check_length = FALSE)
  check_char(marginal_parameters, "marginal_parameters", check_length = FALSE)
  check_list(conditional_list, "conditional_list", check_length = length(marginal_parameters))
  conditional_list <- .model_averaging_bind_parameter_list(
    conditional_list, marginal_parameters, "conditional_list", "marginal_parameters"
  )
  check_char(conditional_rule, "conditional_rule")
  check_bool(compute_BF, "compute_BF")
  density_method <- .marginal_inference_density_method(density_method)

  # create one full model-averaged ensemble
  averaged_posterior <- as_mixed_posteriors(
    apply_modifiers = FALSE,
    model        = model,
    parameters   = parameters
  )

  # prepare output object
  out <- list(
    conditional = list(),
    averaged    = list(),
    inference   = list()
  )

  for(i in seq_along(marginal_parameters)){

    check_char(
      conditional_list[[marginal_parameters[i]]],
      sprintf("conditional_list[[%1$s]]", marginal_parameters[i]),
      check_length = FALSE,
      allow_values = c(parameters, .condition_special_labels()),
      allow_NULL = TRUE
    )

    # compute the marginals
    out[["averaged"]][[marginal_parameters[i]]] <- marginal_posterior(
      samples           = averaged_posterior,
      parameter         = marginal_parameters[i],
      formula           = formula,
      prior_samples     = TRUE,
      n_samples         = n_samples
    )

    out[["conditional"]][[marginal_parameters[i]]] <- .marginal_inference_conditional_posterior(
      model              = model,
      parameters         = parameters,
      marginal_parameter = marginal_parameters[i],
      formula            = formula,
      averaged_marginal  = out[["averaged"]][[marginal_parameters[i]]],
      prior_list         = attr(averaged_posterior, "prior_list"),
      conditional        = conditional_list[[marginal_parameters[i]]],
      conditional_rule   = conditional_rule,
      n_samples          = n_samples,
      force_plots        = force_plots
    )

    # a parameter without an available level keeps its averaged marginal and
    # has no conditional or inference entry
    if(length(out[["conditional"]][[marginal_parameters[i]]]) == 0){
      out[["conditional"]][[marginal_parameters[i]]] <- NULL
      next
    }

    if(compute_BF){
      # and inclusion Bayes factor
      out[["inference"]][[marginal_parameters[i]]] <- .Savage_Dickey_BF.checked(
        posterior            = out[["conditional"]][[marginal_parameters[i]]],
        null_hypothesis      = null_hypothesis,
        normal_approximation = normal_approximation,
        silent               = silent,
        density_method       = density_method,
        null_mass_NA         = TRUE
      )
    }
  }

  attr(out, "null_hypothesis")      <- null_hypothesis
  attr(out, "normal_approximation") <- normal_approximation
  attr(out, "density_method")        <- density_method
  # what the conditional marginals were built from, apart from the model: a
  # combination of levels is conditioned on its own event from these
  # (.hypothesis_model_marginal_event_levels())
  attr(out, "specification") <- list(
    parameters       = parameters,
    conditional_list = conditional_list,
    conditional_rule = conditional_rule,
    formula          = formula,
    n_samples        = n_samples,
    force_plots      = force_plots
  )
  class(out) <- c(class(out), "marginal_inference")
  return(out)
}

.marginal_inference_density_method <- function(density_method){

  density_method <- .posterior_density_method(density_method)
  if(identical(density_method, "precomputed")){
    stop(
      "'density_method = \"precomputed\"' is not supported by ",
      "'marginal_inference()' or 'as_marginal_inference()'. ",
      "Precomputed densities must be computed for the marginal posterior ",
      "itself and passed directly to 'Savage_Dickey_BF()'.",
      call. = FALSE
    )
  }

  return(density_method)
}

.marginal_inference_level_conditionals <- function(marginal, prior_list,
                                                   conditional,
                                                   conditional_rule = "AND"){

  scalar_marginal <- !is.list(marginal)
  levels <- if(scalar_marginal) ".scalar" else names(marginal)
  conditionals <- lapply(levels, function(level){
    level_marginal <- if(scalar_marginal) marginal else marginal[[level]]
    weights <- .bt_meta_get(level_marginal, "linear_weights")
    if(is.null(weights)){
      return(conditional)
    }
    if(!is.null(dim(weights))){
      row_conditionals <- lapply(seq_len(nrow(weights)), function(row_i){
        .condition_event_active_labels(
          prior_list       = prior_list,
          weights          = weights[row_i, ],
          conditional      = conditional,
          conditional_rule = conditional_rule
        )
      })
      row_keys <- vapply(row_conditionals, .condition_labels_key, character(1))
      if(length(unique(row_keys)) > 1L){
        stop(
          "Row-varying active conditional sets are not supported for marginal inference.",
          call. = FALSE
        )
      }
      return(row_conditionals[[1]])
    }
    .condition_event_active_labels(
      prior_list       = prior_list,
      weights          = weights,
      conditional      = conditional,
      conditional_rule = conditional_rule
    )
  })
  names(conditionals) <- levels

  conditionals
}

# The marginal posterior of 'marginal_parameter' within the event of the
# labels 'conditional' (every level from the same conditional draws), or an
# empty list when no posterior draw lies in the event. Its attribute
# "event_probability" is the share of the posterior draws in the event.
.marginal_inference_event_posterior <- function(model, parameters, marginal_parameter,
                                                formula, conditional, conditional_rule,
                                                n_samples, force_plots){

  conditional_posterior <- as_mixed_posteriors(
    apply_modifiers = FALSE,
    model            = model,
    parameters       = parameters,
    conditional      = if(length(conditional) == 0) NULL else conditional,
    conditional_rule = conditional_rule,
    force_plots      = force_plots
  )
  if(length(conditional_posterior) == 0){
    return(list())
  }
  out <- marginal_posterior(
    samples       = conditional_posterior,
    parameter     = marginal_parameter,
    formula       = formula,
    prior_samples = TRUE,
    n_samples     = n_samples
  )
  if(length(out) > 0){
    attr(out, "event_probability") <-
      .bt_meta_get(conditional_posterior, "condition")[["probability"]]
  }

  out
}

.marginal_inference_conditional_posterior <- function(model, parameters, marginal_parameter,
                                                      formula, averaged_marginal, prior_list,
                                                      conditional, conditional_rule, n_samples,
                                                      force_plots){

  scalar_marginal <- !is.list(averaged_marginal)
  if(scalar_marginal && length(conditional) == 0L){
    return(averaged_marginal)
  }

  level_conditionals <- .marginal_inference_level_conditionals(
    marginal         = averaged_marginal,
    prior_list       = prior_list,
    conditional      = conditional,
    conditional_rule = conditional_rule
  )

  conditional_marginal <- averaged_marginal
  marginal_cache <- list()
  empty_keys <- character()
  unavailable_levels <- character()

  for(level in names(level_conditionals)){
    level_conditional <- level_conditionals[[level]]
    level_event <- .condition_event(
      prior_list        = prior_list,
      conditional       = level_conditional,
      conditional_rule  = conditional_rule
    )
    key <- level_event[["condition_key"]]

    if(scalar_marginal && length(level_conditional) == 0L){
      conditional_marginal <- .condition_event_set_attributes(
        averaged_marginal,
        level_event,
        effective = TRUE
      )
      next
    }

    # an empty event is evaluated (and warned about) once per condition key
    if(is.null(marginal_cache[[key]]) && !key %in% empty_keys){
      conditional_marginal_key <- .marginal_inference_event_posterior(
        model              = model,
        parameters         = parameters,
        marginal_parameter = marginal_parameter,
        formula            = formula,
        conditional        = level_conditional,
        conditional_rule   = conditional_rule,
        n_samples          = n_samples,
        force_plots        = force_plots
      )
      if(length(conditional_marginal_key) == 0){
        empty_keys <- c(empty_keys, key)
      }else{
        marginal_cache[[key]] <- conditional_marginal_key
      }
    }

    # an empty event affects only the levels that condition on it: the level is
    # unavailable (no conditional draws are invented) and the other levels keep
    # their documented result
    if(key %in% empty_keys){
      if(scalar_marginal){
        return(list())
      }
      unavailable_levels <- c(unavailable_levels, level)
      next
    }

    probability <- attr(marginal_cache[[key]], "event_probability", exact = TRUE)
    if(scalar_marginal){
      conditional_marginal <- .condition_event_set_attributes(
        marginal_cache[[key]],
        level_event,
        effective   = TRUE,
        probability = probability
      )
      attr(conditional_marginal, "event_probability") <- NULL
    }else{
      conditional_marginal[[level]] <- marginal_cache[[key]][[level]]
      conditional_marginal[[level]] <- .condition_event_set_attributes(
        conditional_marginal[[level]],
        level_event,
        effective   = TRUE,
        probability = probability
      )
    }
  }

  if(length(unavailable_levels) > 0L){
    conditional_marginal <- .marginal_inference_drop_levels(
      conditional_marginal, unavailable_levels
    )
    if(length(conditional_marginal) == 0L){
      return(list())
    }
  }

  conditional_marginal
}

# The levels of a marginal posterior without the dropped (unavailable) ones; the
# level metadata of the list follow the retained levels.
.marginal_inference_drop_levels <- function(marginal, levels){

  all_levels <- names(marginal)
  for(level in levels){
    marginal[[level]] <- NULL
  }
  kept <- !all_levels %in% levels
  level_names <- attr(marginal, "level_names", exact = TRUE)
  if(length(level_names) == length(all_levels)){
    attr(marginal, "level_names") <- level_names[kept]
  }
  level_at <- attr(marginal, "level_at", exact = TRUE)
  if(is.data.frame(level_at) && nrow(level_at) == length(all_levels)){
    attr(marginal, "level_at") <- level_at[kept, , drop = FALSE]
  }

  marginal
}
