#' @title Compute posterior probabilities and inclusion Bayes factors
#'
#' @description Computes prior probabilities, posterior probabilities,
#' and inclusion Bayes factors based either on (1) a list of models,
#' vector of parameters, and a list of indicators the models represent the
#' null or alternative hypothesis for each parameter, (2) on prior
#' model odds, marginal likelihoods, and indicator whether
#' the models represent the null or alternative hypothesis, or (3) list of
#' models for each model.
#'
#' @param model_list list of models, each of which contains marginal
#' likelihood estimated with bridge sampling \code{marglik} and prior model
#' odds \code{prior_weights}
#' @param parameters vector of parameters names for which inference should
#' be drawn
#' @param is_null_list list with entries for each parameter carrying either
#' logical vector of indicators specifying whether the model corresponds
#' to the null or alternative hypothesis (or an integer vector indexing models
#' corresponding to the null hypothesis; use \code{0} or \code{integer(0)}
#' when no models are null)
#' Exact matching unique list names bind by parameter name; other ensemble
#' lists retain positional order. Marginal inference requires unnamed lists or
#' unique complete names matching its requested parameters.
#' @param prior_weights vector of prior model odds
#' @details Dropping every positive-prior-probability model stops because no
#' finite marginal likelihood is available; it does not renormalize an empty
#' model space.
#' Original positive model odds retain their logarithmic declaration even when
#' the visible probability rounds to zero. Evidence is centered before model
#' probabilities and inclusion Bayes factors are evaluated. Finite evidence
#' differences outside the logarithmic range stop with
#' \code{BayesTools_numerical_condition}. The returned numeric fields remain
#' ordinary probabilities; passing a visible zero to [inclusion_BF()] retains
#' that function's exact supplied-zero meaning.
#'
#' Marginal likelihoods under improper priors ([prior_jeffreys()]) are defined
#' only up to the constant the improper priors share.
#' \code{ensemble_inference()} and \code{models_inference()} compare the
#' \code{improper_priors} fields of the models' marginal-likelihood objects
#' and refuse a set whose improper priors differ (other parameters or other
#' types; a model without improper priors against a model with some) with a
#' condition of class \code{BayesTools_improper_prior_mismatch} (fields
#' \code{models} and \code{signatures}). A failed computation (\code{NA}) is
#' left to \code{on_failure}, and a model with prior weight zero is not
#' compared. \code{compute_inference()} takes bare numbers,
#' so the caller must ensure that the supplied marginal likelihoods share the
#' same improper priors.
#' @param margliks vector of natural-log marginal likelihoods
#' @param is_null logical vector of indicators specifying whether the model corresponds
#' to the null or alternative hypothesis (or an integer vector indexing models
#' corresponding to the null hypothesis; use \code{0} or \code{integer(0)}
#' when no models are null)
#' @param conditional whether prior and posterior model probabilities should
#' be returned only for the non-null models. Defaults to \code{FALSE}.
#' Inclusion Bayes factors stay the unconditional inclusion odds; after
#' conditioning, posterior inclusion is 1, so recomputing the Bayes factor
#' from the renormalized probabilities would be \code{Inf}.
#' @param on_failure policy for missing (\code{NA}) marginal likelihoods in
#' models with positive prior probability. \code{"error"} aborts (the default),
#' \code{"drop"} removes failed models from the prior model space and
#' renormalizes, and \code{"zero"} explicitly assigns the failed models zero
#' evidence. Non-default policies emit a warning and return audit metadata.
#' Only \code{NA} is treated as a computation failure under this policy.
#' In model lists, store a failed computation as
#' \code{\link{bridgesampling_object}(NA)}, a result flagged as failed whose
#' marginal likelihood is read as \code{NA}.
#' A finite failure must be reported as \code{NA}; by contrast,
#' \code{-Inf} is an intentional zero-evidence shortcut (for example via
#' \code{\link{bridgesampling_object}()}) and quietly receives posterior
#' model probability zero without consulting \code{on_failure}.
#'
#' @return \code{compute_inference} returns a named list of prior probabilities,
#' posterior probabilities, and Bayes factors. \code{ensemble_inference} gives a list of named lists of
#' inferences for each parameter, and \code{models_inference} returns a list of
#' models, each expanded by the inference list.
#'
#' @seealso [mix_posteriors] [BayesTools_ensemble_tables]
#'
#' @name ensemble_inference
#' @export compute_inference
#' @export ensemble_inference
#' @export models_inference
NULL

#' @rdname ensemble_inference
compute_inference <- function(prior_weights, margliks, is_null = NULL,
                              conditional = FALSE,
                              on_failure = c("error", "drop", "zero")){

  .compute_inference(prior_weights, margliks, is_null, conditional,
                     on_failure = match.arg(on_failure))
}

# 'warn' = FALSE leaves the warning of a non-default failure policy to the
# caller, which resolves the policy once for several inferences
# (.ensemble_inference() for mix_posteriors()).
.compute_inference <- function(prior_weights, margliks, is_null = NULL,
                               conditional = FALSE,
                               on_failure = c("error", "drop", "zero"),
                               warn = TRUE){

  check_real(prior_weights, "prior_weights", lower = 0, check_length = 0)
  check_real(margliks,   "margliks", check_length = length(prior_weights))
  check_bool(conditional, "conditional", allow_NA = FALSE)
  on_failure <- match.arg(on_failure)
  is_null <- .model_averaging_is_null(is_null, length(prior_weights))

  prior <- .model_probability_prior(prior_weights)
  prepared    <- .model_averaging_prepare_margliks(
    margliks,
    prior$probabilities,
    log_prior_probs = prior$logs,
    prior_declaration = prior$declaration,
    on_failure = on_failure,
    warn = warn
  )
  margliks    <- prepared$margliks
  prior <- prepared$prior
  posterior <- .model_probability_posterior(margliks, prior)
  log_BF      <- .inclusion_log_BF.margliks(
    prior_probs = prior$probabilities,
    log_prior_probs = prior$logs,
    margliks     = margliks,
    prior_declaration = prior$declaration,
    is_null      = is_null,
    on_failure  = "error"
  )
  BF          <- exp(log_BF)

  # Renormalize probabilities among non-null models. Keep the unconditional
  # inclusion BF; a BF recomputed after conditioning would be Inf.

  if(conditional){
    if(all(is_null))
      stop("Conditional inference requires at least one non-null model.", call. = FALSE)
    prior <- .model_probability_condition(prior, ifelse(is_null, -Inf, 0), "conditional_prior")
    posterior <- .model_probability_posterior(margliks, prior)
    posterior$declaration$stage <- "conditional_posterior"
  }

  output <- list(
    prior_probs = prior$probabilities,
    post_probs  = posterior$probabilities,
    BF          = BF
  )

  attr(output, "is_null")     <- is_null
  attr(output, "conditional") <- conditional
  attr(output, "marglik_failure") <- prepared$audit
  # natural-log inclusion BF computed in log space for log-scale outputs
  attr(output, "log_BF")      <- log_BF
  class(output) <- c(class(output), "inference")
  output <- .model_probability_inference_set(output, prior, posterior)

  return(output)
}

# The probabilities and the inclusion Bayes factor of ensemble_inference() as
# 0.3.0 printed them: the logarithmic probabilities, the natural-log Bayes
# factor and the model-probability declarations of the object are not printed.
#' @export
print.inference <- function(x, ...){

  shown <- x
  for(attribute in c("log_BF", "log_prior_probs", "log_post_probs", "model_probability_declaration")){
    attr(shown, attribute) <- NULL
  }
  print.default(shown, ...)

  invisible(x)
}

.model_averaging_prior_probs <- function(prior_weights){

  if(any(!is.finite(prior_weights))){
    stop("'prior_weights' must be finite.", call. = FALSE)
  }
  if(!any(prior_weights > 0)){
    stop("At least one prior model weight must be positive.", call. = FALSE)
  }

  .model_probability_prior(prior_weights)$probabilities
}

# The warning of a non-default failure policy for the failed models.
.model_averaging_failure_message <- function(failed_models, on_failure){

  models <- paste(failed_models, collapse = ", ")
  if(identical(on_failure, "drop")){
    paste0(
      "Dropped model(s) ", models,
      " after marginal-likelihood failure and renormalized the prior model space."
    )
  }else{
    paste0(
      "Assigned zero evidence to model(s) ", models,
      " after marginal-likelihood failure by explicit request."
    )
  }
}

.model_averaging_prepare_margliks <- function(
    margliks, prior_probs, on_failure = c("error", "drop", "zero"),
    log_prior_probs = log(prior_probs), prior_declaration = NULL, warn = TRUE){

  on_failure <- match.arg(on_failure)

  if(is.null(prior_declaration)) prior_declaration <- .model_probability_pair(
    prior_probs, log_prior_probs, "prior", "raw")$declaration
  .model_probability_validate(prior_probs, log_prior_probs, prior_declaration)
  if(any(is.infinite(margliks) & margliks > 0 & is.finite(log_prior_probs), na.rm = TRUE)){
    stop("Infinite positive marginal likelihoods are not supported.", call. = FALSE)
  }

  failed <- is.na(margliks) & is.finite(log_prior_probs)
  audit <- NULL
  if(any(failed)){
    failed_models <- which(failed)
    audit <- data.frame(
      model = failed_models,
      original_prior_prob = prior_probs[failed_models],
      original_log_prior_prob = log_prior_probs[failed_models],
      policy = rep(on_failure, length(failed_models)),
      stringsAsFactors = FALSE
    )

    if(identical(on_failure, "error")){
      condition <- errorCondition(
        message = paste0(
          "Marginal-likelihood computation failed for positive-prior-probability ",
          "model(s): ",
          paste(failed_models, collapse = ", "),
          ". Set 'on_failure' explicitly only when dropping models or assigning ",
          "zero evidence is scientifically intended."
        ),
        call = NULL,
        class = "BayesTools_marglik_failure",
        models = failed_models,
        prior_probs = prior_probs[failed_models],
        log_prior_probs = log_prior_probs[failed_models]
      )
      stop(condition)
    }

    if(identical(on_failure, "drop")){
      if(!any(is.finite(log_prior_probs[!failed]))){
        stop("No finite marginal likelihoods are available for models with positive prior probability.", call. = FALSE)
      }
      pair <- .model_probability_condition(list(probabilities = prior_probs, logs = log_prior_probs,
        declaration = prior_declaration), ifelse(failed, -Inf, 0), "prior")
      prior_probs <- pair$probabilities
      log_prior_probs <- pair$logs
      prior_declaration <- pair$declaration
    }
    if(warn){
      warning(.model_averaging_failure_message(failed_models, on_failure),
              call. = FALSE, immediate. = TRUE)
    }
  }

  # Missing values from zero-prior-probability models cannot affect inference.
  # Convert them only after the positive-probability failure policy is resolved.
  margliks[is.na(margliks)] <- -Inf

  if(!any(is.finite(margliks) & is.finite(log_prior_probs))){
    stop("No finite marginal likelihoods are available for models with positive prior probability.", call. = FALSE)
  }

  list(
    margliks = margliks,
    prior_probs = prior_probs,
    prior = list(probabilities = prior_probs, logs = log_prior_probs, declaration = prior_declaration),
    audit = audit
  )
}

.model_averaging_post_probs <- function(margliks, prior_probs, log_prior_probs = log(prior_probs)){

  .model_probability_posterior(margliks,
    .model_probability_pair(prior_probs, log_prior_probs, "prior", "raw"))$probabilities
}

.model_averaging_marglik_values <- function(model_list){

  values <- vapply(seq_along(model_list), function(i){
    .bt_marglik_value(
      model_list[[i]][["marglik"]],
      paste0("model_list[[", i, "]]$marglik")
    )
  }, numeric(1))
  # marginal likelihoods under improper priors are comparable only between
  # models with the same improper priors and positive prior weight (a failed
  # computation has no value and is left to the 'on_failure' policy)
  prior_weights <- vapply(model_list, function(model) as.numeric(model[["prior_weights"]])[1L], numeric(1))
  .bt_check_improper_marglik_set(
    lapply(model_list, function(model) model[["marglik"]]),
    used = !is.na(values) & !(prior_weights %in% 0)
  )
  values
}

.posterior_mixture_sample_counts <- function(post_probs, n_samples){

  .mixture_sample_counts(post_probs, n_samples)
}

.mixture_sample_counts <- function(probs, n_samples){

  probs <- as.numeric(probs)
  if(length(probs) == 0L){
    return(integer())
  }

  if(length(n_samples) != 1L || !is.finite(n_samples) || n_samples < 0 || !.is.wholenumber(n_samples)){
    stop("'n_samples' must be a non-negative integer.", call. = FALSE)
  }
  n_samples <- as.integer(n_samples)

  if(any(!is.finite(probs)) || any(probs < 0)){
    stop("'probs' must contain non-negative finite values.", call. = FALSE)
  }
  if(sum(probs) <= 0){
    stop("At least one mixture probability must be positive.", call. = FALSE)
  }

  if(n_samples == 0L){
    return(integer(length(probs)))
  }

  as.integer(stats::rmultinom(
    n = 1L,
    size = n_samples,
    prob = probs
  )[, 1L])
}

#' @rdname ensemble_inference
ensemble_inference <- function(model_list, parameters, is_null_list,
                               conditional = FALSE,
                               on_failure = c("error", "drop", "zero")){

  .ensemble_inference(model_list, parameters, is_null_list, conditional,
                      on_failure = match.arg(on_failure))
}

# 'warn' = FALSE leaves the warning of a non-default failure policy to the
# caller (mix_posteriors() warns once for all of its parameters).
.ensemble_inference <- function(model_list, parameters, is_null_list,
                                conditional = FALSE,
                                on_failure = c("error", "drop", "zero"),
                                warn = TRUE){

  # check input
  check_list(model_list, "model_list")
  check_char(parameters, "parameters", check_length = FALSE)
  check_list(is_null_list, "is_null_list", check_length = length(parameters))
  is_null_list <- .model_averaging_bind_parameter_list(
    is_null_list, parameters, "is_null_list", "parameters", strict_names = FALSE
  )
  on_failure <- match.arg(on_failure)
  sapply(model_list, function(m)check_list(m, "model_list:model", check_names = c("marglik", "prior_weights"), all_objects = TRUE, allow_other = TRUE))
  sapply(model_list, function(m)check_real(m[["prior_weights"]], "model_list:prior_weights", lower = 0))


  # extract the object
  margliks      <- .model_averaging_marglik_values(model_list)
  prior_weights <- sapply(model_list, function(m) m[["prior_weights"]])

  out <- list()

  for(p in seq_along(parameters)){

    # prepare parameter specific values
    out[[parameters[p]]] <- .compute_inference(
      prior_weights = prior_weights,
      margliks       = margliks,
      is_null        = is_null_list[[p]],
      conditional    = conditional,
      on_failure     = on_failure,
      warn           = warn
    )

    # add parameter names (formula terms rendered from their prior)
    parameter_name    <- parameters[p]
    parameter_priors  <- lapply(model_list, function(m) attr(m[["fit"]], "prior_list")[[parameters[p]]])
    parameter_priors  <- parameter_priors[!vapply(parameter_priors, is.null, logical(1))]
    formula_parameter <- unique(unlist(lapply(parameter_priors, attr, which = "parameter", exact = TRUE)))

    if(!is.null(unlist(formula_parameter))){
      parameter_name <- .bt_label(
        .bt_label_parts_inclusion_term(parameters[p], parameter_priors[[1L]]),
        style = "table"
      )
      class(out[[parameters[p]]]) <- c(class(out[[parameters[p]]]), "inference.formula")
      attr(out[[parameters[p]]], "formula_parameter")  <- formula_parameter
    }
    attr(out[[parameters[p]]], "parameter_name")  <- parameter_name

  }

  attr(out, "conditional") <- conditional
  return(out)
}

.model_averaging_bind_parameter_list <- function(x, keys, name, key_name,
                                                 strict_names = TRUE){

  check_list(x, name, check_length = length(keys))
  valid_keys <- !anyNA(keys) && all(nzchar(keys)) && !anyDuplicated(keys)
  list_names <- names(x)
  matching_names <- valid_keys && !is.null(list_names) &&
    !anyNA(list_names) && all(nzchar(list_names)) &&
    !anyDuplicated(list_names) && setequal(list_names, keys)
  if(!isTRUE(strict_names)){
    return(if(matching_names) x[keys] else x)
  }
  if(!valid_keys){
    stop("'", key_name, "' must contain unique, nonmissing, nonempty parameter names.", call. = FALSE)
  }
  if(is.null(list_names)){
    names(x) <- keys
  }else if(matching_names){
    x <- x[keys]
  }else{
    stop("The '", name, "' list must be unnamed or uniquely named for every requested parameter.", call. = FALSE)
  }
  x
}

#' @rdname ensemble_inference
models_inference <- function(model_list,
                             on_failure = c("error", "drop", "zero")){

  on_failure <- match.arg(on_failure)
  check_list(model_list, "model_list")
  sapply(model_list, function(m)check_list(m, "model_list:model", check_names = c("marglik", "prior_weights"), all_objects = TRUE, allow_other = TRUE))
  sapply(model_list, function(m)check_real(m[["prior_weights"]], "model_list:prior_weights", lower = 0))

  margliks    <- .model_averaging_marglik_values(model_list)
  prior_weights  <- sapply(model_list, function(model)model[["prior_weights"]])
  prior <- .model_probability_prior(prior_weights)
  prepared    <- .model_averaging_prepare_margliks(
    margliks,
    prior$probabilities,
    log_prior_probs = prior$logs,
    prior_declaration = prior$declaration,
    on_failure = on_failure
  )
  margliks    <- prepared$margliks
  prior <- prepared$prior
  posterior <- .model_probability_posterior(margliks, prior)
  prior_probs <- prior$probabilities
  post_probs <- posterior$probabilities
  incl_log_BF <- vapply(seq_along(model_list), function(i){
    is_null <- rep(TRUE, length(model_list))
    is_null[i] <- FALSE
    .inclusion_log_BF.margliks(prior_probs = prior_probs, log_prior_probs = prior$logs,
      prior_declaration = prior$declaration, margliks = margliks, is_null = is_null)
  }, numeric(1))
  incl_BF     <- exp(incl_log_BF)

  for(i in seq_along(model_list)){
    model_list[[i]][["inference"]] <- list(
      "m_number"     = i,
      "marglik"      = margliks[i],
      "prior_prob"   = prior_probs[i],
      "post_prob"    = post_probs[i],
      "inclusion_BF" = incl_BF[i]
    )
    # natural-log inclusion BF computed in log space for log-scale outputs
    attr(model_list[[i]][["inference"]], "inclusion_log_BF") <- incl_log_BF[i]
    attr(model_list[[i]][["inference"]], "log_prior_prob") <- prior$logs[i]
    attr(model_list[[i]][["inference"]], "log_post_prob") <- posterior$logs[i]
    attr(model_list[[i]][["inference"]], "model_probability_declaration") <- list(
      prior = within(prior$declaration, model_indices <- as.integer(i)),
      posterior = within(posterior$declaration, model_indices <- as.integer(i)))
  }

  attr(model_list, "marglik_failure") <- prepared$audit
  return(model_list)
}
