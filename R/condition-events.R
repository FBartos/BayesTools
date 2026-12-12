.condition_special_labels <- function(){

  c("PET", "PEESE", "PETPEESE", "omega", "phacking", "alpha", "pi_null")
}

.condition_normalize_labels <- function(conditional){

  conditional <- unlist(conditional, use.names = FALSE)
  conditional <- as.character(conditional)
  conditional <- conditional[!is.na(conditional) & nzchar(conditional)]

  unique(conditional)
}

# A label-only key is the sorted unique labels of the request: two requests
# share a key only when they name the same labels. The aliases of the bias
# family (alpha and pi_null are the p-hacking component 'phacking' only when
# the model has a bias prior) are resolved by .condition_event(), which has the
# prior list; a comparison without one (a stored density without a key against
# raw requested labels) can miss such an alias but never merges two parameters.
.condition_labels_key <- function(conditional){

  conditional <- sort(unique(.condition_normalize_labels(conditional)))
  paste0(c(length(conditional), conditional), collapse = "\r")
}

# Whether draws conditioned on 'conditional' are the unconditional
# (model-averaged) posterior: no conditioning labels. Producers store it as
# the 'averaged' element of the 'condition' draw metadata, which consumers
# read instead of comparing condition keys.
.condition_is_averaged <- function(conditional){

  length(.condition_normalize_labels(conditional)) == 0L
}

.condition_event_key <- function(conditional, conditional_rule = "AND"){

  if(is.null(conditional_rule)){
    conditional_rule <- "AND"
  }
  conditional <- sort(unique(.condition_normalize_labels(conditional)))
  if(length(conditional) == 0L){
    return("<averaged>")
  }

  paste0(c(conditional_rule, length(conditional), conditional), collapse = "\r")
}

# The labels of the condition key of an event: 'alpha' and 'pi_null' denote
# the p-hacking component 'phacking' only when their family is the bias family
# (the model has a bias prior); in a model without one they are ordinary
# parameters and keep their own keys.
.condition_event_key_labels <- function(conditional, families){

  vapply(conditional, function(label){
    in_bias_family <- any(vapply(families, function(family){
      identical(family[["type"]], "bias") && label %in% family[["labels"]]
    }, logical(1)))
    if(label %in% c("alpha", "pi_null") && in_bias_family){
      return("phacking")
    }
    label
  }, character(1), USE.NAMES = FALSE)
}

.condition_event <- function(prior_list, conditional = NULL,
                             conditional_rule = "AND"){

  conditional <- .condition_normalize_labels(conditional)
  families    <- .condition_event_families(prior_list, conditional)

  out <- list(
    conditional      = conditional,
    conditional_rule = conditional_rule,
    families         = families,
    condition_key    = .condition_event_key(
      .condition_event_key_labels(conditional, families),
      conditional_rule
    )
  )
  class(out) <- "BayesTools_condition_event"

  return(out)
}

.condition_event_rule_function <- function(conditional_rule){

  if(identical(conditional_rule, "AND")){
    return(all)
  }
  if(identical(conditional_rule, "OR")){
    return(any)
  }

  stop("'conditional_rule' must be either 'AND' or 'OR'.", call. = FALSE)
}

# 'probability' is the share of the posterior draws of the fit that lie in the
# event (NULL when the draws are not conditioned or the share is not known).
.condition_event_set_attributes <- function(x, condition_event, effective = FALSE,
                                            probability = NULL){

  condition <- list(
    conditional              = condition_event[["conditional"]],
    conditional_rule         = condition_event[["conditional_rule"]],
    condition_key            = condition_event[["condition_key"]],
    condition_event          = condition_event,
    resolved_condition_event = condition_event,
    averaged                 = .condition_is_averaged(condition_event[["conditional"]]),
    probability              = probability
  )
  if(effective){
    condition[["effective_conditional"]]      <- condition_event[["conditional"]]
    condition[["effective_conditional_rule"]] <- condition_event[["conditional_rule"]]
  }

  .bt_meta_set(x, "condition", condition[!vapply(condition, is.null, logical(1))])
}

.condition_event_families <- function(prior_list, conditional){

  families <- list()
  for(label in conditional){
    family <- .condition_event_label_family(prior_list, label)
    if(is.null(families[[family[["name"]]]])){
      families[[family[["name"]]]] <- family
    }
    families[[family[["name"]]]][["labels"]] <- c(
      families[[family[["name"]]]][["labels"]],
      label
    )
  }

  families
}

.condition_event_label_family <- function(prior_list, label){

  if(label %in% .condition_special_labels()){
    if(.condition_event_has_bias_prior(prior_list)){
      return(list(name = "bias", type = "bias", labels = character()))
    }
    if(.condition_event_special_is_tautology(prior_list, label)){
      return(list(name = paste0("<tautology>:", label), type = "tautology", labels = character()))
    }
  }

  if(label %in% names(prior_list)){
    if(label == "bias" && .condition_event_has_bias_prior(prior_list)){
      return(list(name = "bias", type = "bias", labels = character()))
    }
    return(list(name = label, type = "parameter", labels = character()))
  }

  list(name = paste0("<unknown>:", label), type = "unknown", labels = character())
}

.condition_event_has_bias_prior <- function(prior_list){

  !is.null(prior_list[["bias"]]) &&
    (is.prior.mixture(prior_list[["bias"]]) ||
       is.prior.PET(prior_list[["bias"]]) ||
       is.prior.PEESE(prior_list[["bias"]]) ||
       is.prior.weightfunction(prior_list[["bias"]]) ||
       is_prior_phacking(prior_list[["bias"]]) ||
       is_prior_bias(prior_list[["bias"]]) ||
       is.prior.none(prior_list[["bias"]]))
}

.condition_event_special_is_tautology <- function(prior_list, label){

  if(label == "omega"){
    return(any(vapply(prior_list, function(x){
      is.prior.weightfunction(x) || (is_prior_bias(x) && !is.null(x$selection))
    }, logical(1))))
  }

  if(label %in% c("phacking", "alpha", "pi_null")){
    return(any(vapply(prior_list, function(x){
      is_prior_phacking(x) || (is_prior_bias(x) && !is.null(x$phacking))
    }, logical(1))))
  }

  FALSE
}

.condition_event_label_posterior_mask <- function(prior_list, model_samples,
                                                  label){

  if((label == "bias" || label %in% .condition_special_labels()) &&
     .condition_event_has_bias_prior(prior_list)){
    prior <- prior_list[["bias"]]
    values <- .condition_event_bias_label_values(prior, label)
    if(is.prior.mixture(prior)){
      return(model_samples[, "bias_indicator"] %in% which(values))
    }
    return(rep(isTRUE(values[[1]]), nrow(model_samples)))
  }

  if(.condition_event_special_is_tautology(prior_list, label)){
    return(rep(TRUE, nrow(model_samples)))
  }

  if(!label %in% names(prior_list)){
    stop(
      sprintf(
        "The parameter '%s' is not a conditional parameter.",
        label
      ),
      call. = FALSE
    )
  }

  prior <- prior_list[[label]]
  # a term of a gated R-squared budget that can close: the draws where it is
  # open (a term that is always open, also with a core, is not a conditional
  # parameter and takes the warning below); the total of a gated budget: the
  # draws where the budget is on (none in the empty configuration of a
  # budget, which is never on)
  if(is.prior.R2(prior) && .bt_R2_term_closable(prior)){
    return(.bt_R2_term_open_draws(prior, model_samples) == 1)
  }
  if(is.prior.R2_budget(prior)){
    if(.bt_R2_core_empty(prior)){
      return(rep(FALSE, nrow(model_samples)))
    }
    indicator <- .bt_R2_core_event_node(prior)
    return(if(is.null(indicator)) rep(TRUE, nrow(model_samples)) else model_samples[, indicator] == 1)
  }
  if(is.prior.ordered(prior)){
    total <- prior$total
    if(is.prior.mixture(total)){
      components <- attr(total,"components",exact=TRUE)
      if(!all(components %in% c("null","alternative"))){
        stop("Conditional ordered totals require declared 'null' and 'alternative' components.",call.=FALSE)
      }
      spec <- .bt_ordered_spec(label,prior)
      states <- .bt_ordered_total_components(spec,model_samples)
      return(states$component %in% which(components=="alternative"))
    }
  }
  if(is.prior.spike_and_slab(prior)){
    return(model_samples[, paste0(label, "_indicator")] == 1)
  }

  if(is.prior.mixture(prior)){
    components <- attr(prior, "components")
    if(!all(components %in% c("null", "alternative"))){
      stop(
        "conditional mixture posterior distributions are available only for 'null' and 'alternative' components",
        call. = FALSE
      )
    }
    return(model_samples[, paste0(label, "_indicator")] %in%
             which(components == "alternative"))
  }

  # a declared parameter without an inclusion indicator (as at 0.3.0): all
  # draws are taken as conditional; an undeclared label stops above
  warning(
    sprintf(
      paste0(
        "The parameter '%s' is not a conditional parameter. ",
        "All samples are assumed to come from the conditional posterior distribution."
      ),
      label
    ),
    call. = FALSE, immediate. = TRUE
  )
  rep(TRUE, nrow(model_samples))
}

.condition_event_posterior_mask <- function(event, prior_list, model_samples){

  conditional <- event[["conditional"]]
  if(length(conditional) == 0L){
    return(rep(TRUE, nrow(model_samples)))
  }

  conditioning_samples <- do.call(cbind, lapply(conditional, function(label){
    .condition_event_label_posterior_mask(prior_list, model_samples, label)
  }))
  rule_fun <- .condition_event_rule_function(event[["conditional_rule"]])

  apply(conditioning_samples, 1, rule_fun)
}

.condition_event_bias_label_values <- function(prior, labels){

  labels <- .condition_normalize_labels(labels)
  if(is.prior.mixture(prior)){
    branches <- prior
  }else if(is.prior(prior)){
    branches <- list(prior)
  }else if(is.list(prior) && length(prior) > 0L &&
           all(vapply(prior, is.prior, logical(1)))){
    branches <- prior
  }else{
    stop(
      "Bias condition labels require a prior, a prior mixture, or a list of priors.",
      call. = FALSE
    )
  }
  branch_info <- lapply(branches, .selection_branch_info)

  is_PET        <- vapply(branches, is.prior.PET, logical(1))
  is_PEESE      <- vapply(branches, is.prior.PEESE, logical(1))
  has_selection <- vapply(branch_info, function(x) !is.null(x$selection), logical(1))
  has_phacking  <- vapply(branch_info, function(x) !is.null(x$phacking), logical(1))

  values <- matrix(FALSE, nrow = length(branches), ncol = length(labels))
  colnames(values) <- labels

  for(label in labels){
    values[, label] <- switch(
      label,
      "bias" = .condition_event_bias_alternative(prior, branches),
      "PET" = is_PET,
      "PEESE" = is_PEESE,
      "PETPEESE" = is_PET | is_PEESE,
      "omega" = has_selection,
      "phacking" = has_phacking,
      "alpha" = has_phacking,
      "pi_null" = has_phacking,
      rep(TRUE, length(branches))
    )
  }

  if(length(labels) == 1L){
    return(values[, 1])
  }

  values
}

.condition_event_bias_alternative <- function(prior, branches){

  if(is.prior.mixture(prior)){
    components <- attr(prior, "components")
    if(!is.null(components) && length(components) == length(branches)){
      if(!all(components %in% c("null", "alternative"))){
        stop(
          "conditional mixture posterior distributions are available only for 'null' and 'alternative' components",
          call. = FALSE
        )
      }
      return(components == "alternative")
    }
  }

  !vapply(branches, is.prior.none, logical(1))
}

.condition_event_family_options <- function(prior_list, family){

  labels <- unique(family[["labels"]])

  if(family[["type"]] == "unknown"){
    stop(
      sprintf(
        "The parameter '%s' is not a conditional parameter.",
        labels[[1L]]
      ),
      call. = FALSE
    )
  }

  if(family[["type"]] == "tautology"){
    values <- rep(TRUE, length(labels))
    names(values) <- labels
    return(list(list(
      family      = family[["name"]],
      prior       = NULL,
      probability = 1,
      log_probability = 0,
      values      = values,
      replace     = FALSE
    )))
  }

  if(family[["type"]] == "bias"){
    return(.condition_event_bias_options(prior_list[["bias"]], labels))
  }

  prior <- prior_list[[family[["name"]]]]
  options <- if(is.prior.ordered(prior)){
    lapply(.prior_density_condition_component(prior$total),function(option){
      total <- option$prior
      option$prior <- .bt_ordered_localize_total(prior,total)
      option
    })
  }else .prior_density_condition_component(prior)
  lapply(options, function(option){
    values <- rep(option[["alternative"]], length(labels))
    names(values) <- labels
    list(
      family      = family[["name"]],
      prior       = option[["prior"]],
      probability = option[["probability"]],
      log_probability = option[["log_probability"]],
      values      = values,
      replace     = TRUE
    )
  })
}

.condition_event_bias_options <- function(prior, labels){

  branches <- if(is.prior.mixture(prior)) prior else list(prior)
  pair <- if(is.prior.mixture(prior)){
    prior_weights <- attr(prior, "prior_weights")
    .model_probability_prior(prior_weights, stage = "component",
      ordinary = prior_weights / sum(prior_weights))
  }else{
    .model_probability_pair(1, 0, "component", "ordinary")
  }
  values <- .condition_event_bias_label_values(prior, labels)
  if(is.null(dim(values))){
    values <- matrix(values, ncol = 1, dimnames = list(NULL, labels))
  }

  lapply(seq_along(branches), function(i){
    list(
      family      = "bias",
      prior       = branches[[i]],
      probability = pair$probabilities[i],
      log_probability = pair$logs[i],
      values      = values[i, ],
      replace     = TRUE
    )
  })
}

.condition_event_model_options <- function(prior_list, event){

  if(length(event[["conditional"]]) == 0L){
    return(NULL)
  }

  families <- event[["families"]]
  if(length(families) == 0L){
    return(NULL)
  }
  # Resolve the formula-wide law before the remaining independent groups.
  formula <- .bt_fi_options(prior_list, families, event[["conditional_rule"]])
  families <- families[!names(families) %in% formula$members]
  R2_joint <- .bt_R2_condition_joint_options(prior_list, families, event[["conditional_rule"]])
  g_joint <- .bt_g_condition_options(prior_list, families, event[["conditional_rule"]])
  plain <- families[!names(families) %in% c(R2_joint$members, g_joint$members)]
  options <- lapply(plain, function(family){
    .condition_event_family_options(prior_list, family)
  })
  names(options) <- names(plain)
  options <- c(options, R2_joint$options, g_joint$options, formula$options)

  option_grid <- expand.grid(lapply(options, seq_along))
  keep <- logical(nrow(option_grid))
  model_weights <- numeric(nrow(option_grid))
  model_log_weights <- rep(-Inf, nrow(option_grid))
  rule_fun <- .condition_event_rule_function(event[["conditional_rule"]])

  for(i in seq_len(nrow(option_grid))){
    values <- logical(length(event[["conditional"]]))
    names(values) <- event[["conditional"]]
    probabilities <- numeric(length(options))
    log_probabilities <- numeric(length(options))

    for(j in seq_along(options)){
      option <- options[[j]][[option_grid[i, j]]]
      values[names(option[["values"]])] <- option[["values"]]
      probabilities[j] <- option[["probability"]]
      log_probabilities[j] <- option[["log_probability"]]
    }

    keep[i] <- rule_fun(values)
    model_weights[i] <- prod(probabilities)
    model_log_weights[i] <- sum(log_probabilities)
    if(all(is.finite(log_probabilities)) && !is.finite(model_log_weights[i])) .model_probability_range_stop(i)
  }

  event_probability <- sum(model_weights[keep & model_weights > 0])
  log_event_probability <- .model_probability_log_sum(model_log_weights[keep])

  selected <- keep & is.finite(model_log_weights)
  option_grid <- option_grid[selected, , drop = FALSE]
  model_weights <- model_weights[selected]
  model_log_weights <- model_log_weights[selected]

  if(nrow(option_grid) == 0L){
    return(list(
      prior_lists       = list(),
      weights           = numeric(),
      log_weights       = numeric(),
      event_probability = 0,
      log_event_probability = -Inf
    ))
  }

  prior_lists <- lapply(seq_len(nrow(option_grid)), function(i){
    model_prior_list <- prior_list
    for(j in seq_along(options)){
      option <- options[[j]][[option_grid[i, j]]]
      if(!is.null(option[["replacements"]])){
        for(member in names(option[["replacements"]])){
          model_prior_list[[member]] <- .prior_density_copy_parent_attributes(
            component = option[["replacements"]][[member]],
            parent    = prior_list[[member]]
          )
        }
      }else if(isTRUE(option[["replace"]])){
        family_name <- option[["family"]]
        model_prior_list[[family_name]] <- .prior_density_copy_parent_attributes(
          component = option[["prior"]],
          parent    = prior_list[[family_name]]
        )
      }
    }
    model_prior_list
  })

  ordinary <- if(all(model_weights >= .Machine$double.xmin)) model_weights / sum(model_weights) else rep(NA_real_, length(model_weights))
  pair <- .model_probability_prior(model_weights, model_log_weights, "event", ordinary = ordinary)
  if(!.model_probability_safe(model_weights, model_log_weights,
      .model_probability_eta(model_log_weights, model_log_weights))) event_probability <- exp(log_event_probability)
  list(
    prior_lists       = prior_lists,
    weights           = pair$probabilities,
    log_weights       = pair$logs,
    model_probability_declaration = pair$declaration,
    event_probability = event_probability,
    log_event_probability = log_event_probability
  )
}

# Whether conditioning on the label of a parameter is an event of the draws
# (.condition_event_label_posterior_mask() reads an indicator or gate for
# it): an R-squared term that can close or a gated budget, a spike-and-slab
# prior, or a mixture (also as the total of an ordered prior) with a null
# component. A parameter without one is included in every model; conditioning
# on it takes every draw with the warning that it is no conditional parameter
# (also an always open term of a budget with a core).
.condition_label_has_event <- function(prior_list, label){

  if(!label %in% names(prior_list)){
    return(FALSE)
  }
  prior <- prior_list[[label]]
  if(is.prior.R2(prior) && .bt_R2_term_has_core(prior)){
    return(.bt_R2_term_closable(prior))
  }
  if(is.prior.R2_budget(prior)){
    # (the empty configuration has an event of probability zero)
    return(.bt_R2_core_empty(prior) || !is.null(.bt_R2_core_event_node(prior)))
  }
  if(is.prior.ordered(prior)){
    prior <- prior[["total"]]
  }
  if(is.prior.spike_and_slab(prior)){
    return(TRUE)
  }

  is.prior.mixture(prior) && any(attr(prior, "components", exact = TRUE) == "null")
}


# Whether a parameter with this prior is included in every model: a prior
# that is not a point and has no null component, gate, or selection branch
# that could exclude it. A mixture whose declared components are all
# alternatives is always included; other priors with such structure are not
# counted.
.condition_prior_always_included <- function(prior){

  if(!is.prior(prior) || is.prior.none(prior) || is.prior.point(prior)){
    return(FALSE)
  }
  if(is.prior.ordered(prior)){
    return(.condition_prior_always_included(prior[["total"]]))
  }
  if(is.prior.spike_and_slab(prior)){
    return(FALSE)
  }
  if(is.prior.mixture(prior)){
    components <- attr(prior, "components", exact = TRUE)
    return(length(components) > 0L && all(components == "alternative"))
  }

  !(is.prior.R2(prior) || is.prior.R2_budget(prior) ||
      is.prior.weightfunction(prior) || is.prior.PET(prior) ||
      is.prior.PEESE(prior))
}


# The requested conditioning labels that are active for a linear combination
# with the coefficient 'weights': those whose parameter has a nonzero weight.
# Under the rule "OR" the event is that at least one contributing term is
# included, which holds in every draw when a contributing parameter has no
# null component: the combination then has no conditioning labels (its
# conditional posterior is the averaged one).
.condition_event_active_labels <- function(prior_list, weights, conditional,
                                           conditional_rule = "AND"){

  conditional <- .condition_normalize_labels(conditional)
  if(length(conditional) == 0L){
    return(character())
  }

  entries <- .prior_linear_active_entries(prior_list, weights)
  active  <- names(entries)
  if(length(active) == 0L){
    return(character())
  }
  if(identical(conditional_rule, "OR") &&
     any(vapply(entries, function(entry){
       .condition_prior_always_included(entry[["prior"]])
     }, logical(1)))){
    return(character())
  }

  keep <- vapply(conditional, function(label){
    if(label %in% .condition_special_labels()){
      return("bias" %in% active || label %in% active)
    }
    label %in% active
  }, logical(1))

  conditional[keep]
}
