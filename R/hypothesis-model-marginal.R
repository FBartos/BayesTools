# ============================================================================ #
# hypothesis-model-marginal.R
# ============================================================================ #
#
# Plans of statements on the stored marginal means of a model (a provider of
# kind "marginal_means"), and the helpers of their evaluation.
#
# ============================================================================ #

# ---------------------------------------------------------------------------- #
# Marginal means
# ---------------------------------------------------------------------------- #

# The plan of one statement on a marginal-means provider. The whole statement
# is evaluated on one posterior: with 'conditional' on the conditional
# marginal means of a model-averaged provider, otherwise on the averaged ones
# (the only ones of a single model). A level is conditioned on the event the
# stored conditional marginal means declare (at least one term contributing to
# the level is included); a linear combination of levels on its own event,
# from the terms that contribute to the combination
# (.hypothesis_model_marginal_event_levels()). A level's prior density is the
# one BayesTools attached to the marginal mean; linear combinations of levels
# are the scalar linear targets of hypothesis_linear_target(). Ordinate
# backends compute their ordinates from the stored source model (the
# capability object of the provider).
.hypothesis_model_plan_marginal_means <- function(provider, statement,
                                            parameter = NULL, conditional = TRUE,
                                            cache = NULL) {

  .hypothesis_model_plan_cached(
    cache,
    paste("marginal_means", rlang::hash(list(statement, parameter, conditional)), sep = "\r"),
    function() {
      .hypothesis_model_plan_marginal_means_build(
        provider, statement, parameter, conditional, cache
      )
    }
  )
}


.hypothesis_model_plan_marginal_means_build <- function(provider, statement,
                                                  parameter = NULL,
                                                  conditional = TRUE,
                                                  cache = NULL) {

  if (!inherits(statement, "BayesTools_hypothesis_ast")) {
    statement <- hypothesis_parse(statement)
  }
  selected <- provider[["select"]](statement, parameter)
  parameter <- selected[["parameter"]]
  plan <- .hypothesis_model_plan_new(
    statement  = statement,
    hypothesis = .hypothesis_model_rewrite(
      hypothesis = statement,
      aliases    = selected[["aliases"]],
      parameter  = parameter
    ),
    parameter  = parameter,
    label      = .hypothesis_model_alias_label(selected[["aliases"]], parameter),
    component  = "marginal_means",
    selected   = selected
  )
  plan[["written"]]           <- .hypothesis_model_written_root(plan, parameter)
  plan[["written_levels"]]    <- .hypothesis_model_written_levels(plan, parameter)
  plan[["kind"]]              <- "marginal_mean"
  plan[["route"]]             <- "levels"
  plan[["group"]]             <- .hypothesis_model_plan_levels_group(plan, parameter)
  plan[["conditional"]]    <- isTRUE(conditional) && isTRUE(provider[["model_averaged"]])
  plan[["inference_type"]] <- if (plan[["conditional"]]) "conditional" else "averaged"
  posterior <- provider[["inference"]][[plan[["inference_type"]]]][[parameter]]
  if (is.null(posterior)) {
    plan[["refusal"]] <- .hypothesis_model_refusal(
      paste0(
        "'marginal_means' object does not contain ",
        plan[["inference_type"]], " marginal means."
      ),
      "target"
    )
    return(.hypothesis_model_plan_finish(plan))
  }
  plan[["draws"]] <- list(posterior = posterior)

  plan[["method_refusals"]] <- list(normal = .hypothesis_model_refusal(
    "'normal' density_method is not supported for marginal-means hypotheses.",
    "method"
  ))
  # Without its fitted source model, the ordinate backends are refused before
  # that model's capability is checked.
  if (is.null(provider[["capability_object"]])) {
    plan[["source_refusals"]] <- .hypothesis_model_plan_precomputed_refusals(
      provider[["source_missing_reason"]], "target"
    )
  }

  # A point expression of the levels is one linear combination of them. A
  # conditional statement that compares several levels in one linear
  # combination (e.g. "g[a] > g[b]") is evaluated on that combination as well,
  # so that it is conditioned on the terms that contribute to it.
  refs <- plan[["refs"]]
  combination <- (nrow(refs) > 0L && any(!refs[["direct"]])) ||
    (plan[["conditional"]] && length(unique(
      .hypothesis_model_marginal_ast_levels(plan[["hypothesis"]], parameter)
    )) > 1L && !is.null(.hypothesis_model_marginal_target_weights(
      posterior, plan[["hypothesis"]], parameter
    )))
  plan <- if (combination) {
    .hypothesis_model_plan_marginal_combination(plan, provider, cache)
  } else {
    .hypothesis_model_plan_marginal_levels(plan, provider)
  }
  # statements that write their quantity differently are evaluated apart, so
  # that the lines under the table name it as each statement does
  plan[["group"]] <- paste(plan[["group"]], .hypothesis_model_written_label(plan), sep = "\r")

  .hypothesis_model_plan_finish(plan)
}


# The coefficient weights of the linear combination of levels that the
# statement states ('weights') and the levels it combines ('levels'); NULL for
# a statement that is no single linear combination of levels with fixed
# weights.
.hypothesis_model_marginal_target_weights <- function(posterior, hypothesis,
                                                      parameter) {

  tryCatch({
    sides <- unlist(lapply(hypothesis[["statements"]], function(statement) {
      list(statement[["left"]], statement[["right"]])
    }), recursive = FALSE)
    sides <- Filter(function(side) side[["type"]] != "unconstrained", sides)
    forms <- lapply(sides, .hypothesis_linear_target_side, parameter = parameter)
    coefficients <- forms[[1L]][["coefficients"]]
    same <- vapply(forms, function(form) {
      identical(form[["coefficients"]], coefficients)
    }, logical(1))
    if (!all(same) || length(coefficients) == 0L) {
      return(NULL)
    }
    levels <- .hypothesis_match_level_names(
      names(coefficients), names(posterior), parameter
    )
    names(coefficients) <- levels
    level_weights <- lapply(levels, function(level) {
      weights <- .hypothesis_prepare_level_weights(
        .hypothesis_level_linear_weights(posterior[[level]])
      )
      if (nrow(weights) != 1L) {
        stop("Row-varying level weights.", call. = FALSE)
      }
      weights[1L, ]
    })
    names(level_weights) <- levels

    list(
      weights = .hypothesis_linear_target_combine_weights(level_weights, coefficients),
      levels  = levels
    )
  }, error = function(e) NULL)
}


# The reason a quantity cannot be tested within its inclusion event when no
# posterior draw lies in the event. The event of one term is the posterior of
# a model without the term's null component; an event of several terms (at
# least one included) is no such model. The remedy is another model, not a
# stale fit, so it is not a BayesTools_refit_required condition.
.hypothesis_model_no_event_draws_reason <- function(label, terms) {

  paste0(
    "No posterior draw includes ",
    if (length(terms) > 1L) {
      paste0("any of ", paste0("'", terms, "'", collapse = ", "))
    } else {
      paste0("'", terms, "'")
    },
    ", so '", label, "' cannot be tested within its inclusion event. ",
    if (length(terms) > 1L) {
      "Draw more posterior samples."
    } else {
      paste0("Fit the model without the null component of '", terms, "'.")
    }
  )
}


# The displayed names of the terms of a conditioning event of marginal means:
# the labels of the provider's term map for the terms it lists.
.hypothesis_model_marginal_terms <- function(provider, labels) {

  term_map <- tryCatch(provider[["metadata"]]()[["term_map"]], error = function(e) NULL)
  if (is.null(term_map) || is.null(term_map[["parameter"]])) {
    return(labels)
  }
  shown <- if (is.null(term_map[["label"]])) term_map[["term"]] else term_map[["label"]]
  rows  <- match(labels, term_map[["parameter"]])
  labels[!is.na(rows)] <- shown[rows[!is.na(rows)]]

  labels
}


# The levels of the marginal means of the plan's parameter on which a
# conditional linear combination of them is evaluated: conditioned on the
# event that at least one term contributing to the combination is included.
# The terms follow from the combined coefficient weights, so a term that
# cancels (the intercept in a difference of two levels) is no part of the
# event. The stored conditional levels are used when they were conditioned on
# this event, the averaged ones when the event holds in every draw, and
# otherwise the levels are built from the stored model within the event (all
# levels from the same draws). Without what that needs (the specification of
# the marginal inference and the fitted model of the provider), the stored
# conditional levels are used. Returns 'levels', or the 'refusal' of an event
# without posterior draws.
.hypothesis_model_marginal_event_levels <- function(plan, provider, cache) {

  parameter     <- plan[["parameter"]]
  stored        <- plan[["draws"]][["posterior"]]
  target        <- .hypothesis_model_marginal_target_weights(
    stored, plan[["hypothesis"]], parameter
  )
  specification <- attr(provider[["inference"]], "specification", exact = TRUE)
  model         <- provider[["inference_model"]]
  if (is.null(target) || is.null(specification) ||
      !inherits(model, "BayesTools_fit")) {
    # (the stored levels serve when they share one event)
    keys <- if (is.null(target)) character() else vapply(target[["levels"]], function(level) {
      tryCatch(.hypothesis_level_condition_key(stored[[level]]), error = function(e) "")
    }, character(1))
    if (length(unique(keys)) > 1L) {
      return(list(refusal = .hypothesis_model_refusal(
        paste0(
          "The marginal means of '", plan[["label"]], "' are conditioned on ",
          "different events, and the marginal-means object does not hold ",
          "what is needed to condition their combination on its own event. ",
          "Compute the marginal means again, or use 'conditional = FALSE'."
        ),
        "target"
      )))
    }
    return(list(levels = stored))
  }

  prior_list <- attr(model, "prior_list", exact = TRUE)
  rule       <- specification[["conditional_rule"]]
  labels     <- .condition_event_active_labels(
    prior_list       = prior_list,
    weights          = target[["weights"]],
    conditional      = specification[["conditional_list"]][[parameter]],
    conditional_rule = rule
  )
  if (length(labels) == 0L) {
    return(list(levels = provider[["inference"]][["averaged"]][[parameter]]))
  }
  event <- .condition_event(prior_list, labels, rule)
  key   <- event[["condition_key"]]
  stored_keys <- vapply(target[["levels"]], function(level) {
    .hypothesis_level_condition_key(stored[[level]])
  }, character(1))
  if (all(stored_keys == key)) {
    return(list(levels = stored))
  }

  levels <- .hypothesis_model_plan_cached(
    cache,
    paste("marginal_event", parameter, key, sep = "\r"),
    function() {
      # (an event without draws is refused below, not warned about)
      out <- suppressWarnings(.marginal_inference_event_posterior(
        model              = model,
        parameters         = specification[["parameters"]],
        marginal_parameter = parameter,
        formula            = specification[["formula"]],
        conditional        = labels,
        conditional_rule   = rule,
        n_samples          = specification[["n_samples"]],
        force_plots        = isTRUE(specification[["force_plots"]])
      ))
      if (length(out) == 0L) {
        return(list())
      }
      probability <- attr(out, "event_probability", exact = TRUE)
      attr(out, "event_probability") <- NULL
      for (level in names(out)) {
        out[[level]] <- .condition_event_set_attributes(
          out[[level]], event, effective = TRUE, probability = probability
        )
      }
      out
    }
  )
  if (length(levels) == 0L) {
    return(list(refusal = .hypothesis_model_refusal(
      .hypothesis_model_no_event_draws_reason(
        plan[["label"]], .hypothesis_model_marginal_terms(provider, labels)
      ),
      "target"
    )))
  }

  list(levels = levels)
}


.hypothesis_model_plan_levels_group <- function(plan, parameter) {

  occurrences <- hypothesis_symbols(plan[["hypothesis"]], occurrences = TRUE)
  levels <- occurrences[["level"]][occurrences[["parameter"]] == parameter]
  mode <- if (anyNA(levels)) "whole" else "explicit"
  paste("levels", parameter, mode, sep = "\r")
}


# A marginal mean the fitted model fixes: its declared atoms carry the whole
# posterior mass.
.hypothesis_model_plan_draws_fixed <- function(sample) {

  atoms <- posterior_metadata(sample, "atoms")
  mass  <- atoms[["mass"]]
  locations <- atoms[["locations"]]
  isTRUE(atoms[["declared"]]) && !isFALSE(atoms[["joint_declared"]]) && length(mass) > 0L &&
    is.matrix(locations) && ncol(locations) == 1L && length(unique(as.numeric(locations))) == 1L &&
    abs(sum(mass) - 1) <= sqrt(.Machine[["double.eps"]])
}


.hypothesis_model_plan_marginal_label <- function(plan, level) {

  paste0(plan[["label"]], "[", level, "]")
}


.hypothesis_model_plan_marginal_levels <- function(plan, provider) {

  posterior <- plan[["draws"]][["posterior"]]
  parameter <- plan[["parameter"]]
  levels    <- names(posterior)
  occurrences <- hypothesis_symbols(
    plan[["hypothesis"]],
    occurrences = TRUE
  )
  referenced <- unique(occurrences[["level"]][occurrences[["parameter"]] == parameter])
  whole_term <- any(is.na(referenced))
  referenced <- referenced[!is.na(referenced)]
  unknown <- setdiff(referenced, levels)
  if (length(unknown) > 0L) {
    plan[["refusal"]] <- .hypothesis_model_unknown_level_refusal(
      level     = unknown[[1L]],
      parameter = parameter
    )
    return(plan)
  }
  sample_of <- function(level) {
    posterior[[level]]
  }
  level_fixed <- function(level) {
    .hypothesis_model_plan_draws_fixed(sample_of(level))
  }
  # One statement is evaluated on one posterior: conditional levels that are
  # conditioned on different events cannot be combined in a statement that is
  # no linear combination of them (which has an event of its own).
  if (isTRUE(plan[["conditional"]]) && length(referenced) > 0L) {
    keys <- vapply(referenced, function(level) {
      tryCatch(.hypothesis_level_condition_key(sample_of(level)), error = function(e) "")
    }, character(1))
    # (statements of one request on levels with different events are
    # evaluated in separate groups, each on the draws of its event)
    plan[["group"]] <- paste(plan[["group"]], keys[[1L]], sep = "\r")
    if (length(unique(keys)) > 1L) {
      plan[["refusal"]] <- .hypothesis_model_refusal(
        paste0(
          "The marginal means ",
          paste0("'", .hypothesis_model_plan_marginal_label(plan, referenced), "'", collapse = " and "),
          " are conditioned on different events, so one statement cannot ",
          "combine them. State a linear combination of the levels (for ",
          "example a difference), test the levels in separate statements, or ",
          "use 'conditional = FALSE'."
        ),
        "statement"
      )
      return(plan)
    }
  }
  # As for the levels of a fitted factor (.hypothesis_model_plan_linear): a
  # statement tests a fixed level when it states a point on it directly,
  # references the whole term (an event on every level jointly), or
  # references no other level; comparisons of a fixed level with other levels
  # remain defined. Only direct references reach this route, so the level of
  # every point target below is among the tested ones: a fixed marginal mean
  # is refused here, before any target is built.
  refs   <- plan[["refs"]]
  tested <- unique(c(
    refs[["level"]][refs[["direct"]] & !is.na(refs[["level"]])],
    if (whole_term || length(referenced) == 0L) levels,
    if (length(referenced) > 0L && all(vapply(referenced, level_fixed, logical(1)))) referenced
  ))
  fixed  <- tested[vapply(tested, level_fixed, logical(1))]
  if (length(fixed) > 0L) {
    plan[["refusal"]] <- .hypothesis_model_plan_fixed_refusal(
      .hypothesis_model_plan_marginal_label(plan, fixed[[1L]])
    )
    return(plan)
  }

  # A factor marginal mean with one level resolves statements without a
  # level to that level.
  if (length(posterior) == 1L) {
    refs[["level"]][is.na(refs[["level"]])] <- levels
  }
  if (any(is.na(refs[["level"]]))) {
    plan[["method_refusals"]] <- c(
      plan[["method_refusals"]],
      .hypothesis_model_plan_precomputed_refusals(paste0(
        provider[["ordinate_label"]], " point hypotheses for marginal-means factor parameters ",
        "must specify a level, e.g. '", plan[["label"]], "[level] = ",
        refs[["value"]][is.na(refs[["level"]])][[1L]], "'."
      ))
    )
  }
  method_refusals <- plan[["method_refusals"]]
  plan[["targets"]] <- unlist(lapply(seq_len(nrow(refs)), function(i) {
    ref_levels <- if (is.na(refs[["level"]][[i]])) {
      levels
    } else {
      refs[["level"]][[i]]
    }
    label <- .hypothesis_model_plan_side_label(plan, refs[["side"]][[i]])
    lapply(ref_levels, function(level) {
      sample  <- sample_of(level)
      density <- posterior_metadata(sample, "prior_density")
      if(plan[["point"]]){
        weights <- .hypothesis_model_linear_weights(posterior_metadata(sample, "linear_weights"))
        if(length(weights)){
          available <- tryCatch(.hypothesis_model_fitted_linear_weights(provider, sample, weights),
            BayesTools_fitted_linear_weights_unavailable = function(condition) condition,
            BayesTools_formula_measure_unavailable = function(condition) condition)
          if(inherits(available, "condition")){
            # a stochastic multiplier is the method refusal for its cause (the
            # backend adds its classes); a declared measure refusal keeps its
            # classes and fields after those of the method refusal
            refusal <- if(inherits(available, "BayesTools_fitted_linear_weights_unavailable")){
              .hypothesis_model_weights_refusal(available)
            }else{
              refusal <- .hypothesis_model_refusal_from_condition(available)
              refusal[["class"]] <- unique(c(.hypothesis_model_refusal(conditionMessage(available), "method")[["class"]], refusal[["class"]]))
              refusal
            }
            if(is.null(method_refusals[["ordinate"]])) method_refusals[["ordinate"]] <<- refusal
          }
        }
      }
      .hypothesis_model_plan_target(
        value         = refs[["value"]][[i]],
        label         = label,
        level         = level,
        prior_density = density,
        atoms         = posterior_metadata(sample, "atoms"),
        refusal       = if (is.null(density)) {
          .hypothesis_model_refusal(
            paste0(
              "The prior density of marginal mean '",
              .hypothesis_model_plan_marginal_label(plan, level),
              "' is unavailable, so point hypotheses on it have no ",
              "Savage-Dickey Bayes factor. Use a region or directional ",
              "hypothesis."
            ),
            "target"
          )
        }
      )
    })
  }), recursive = FALSE)
  if (length(plan[["targets"]]) > 0L) {
    plan[["method_refusals"]] <- method_refusals
    plan[["support"]] <- .hypothesis_model_plan_support_bounds(
      sample_of(plan[["targets"]][[1L]][["level"]])
    )
  }

  plan
}


# The condition with which hypothesis_linear_target() refuses a
# statement, matched by its classes: a refit request of BayesTools
# ("BayesTools_refit_required") is no refusal of the statement and stops
# unconverted; BayesTools' refusals of the statement's references (its
# resolution errors, "BayesTools_parameter_resolution_error": an unknown
# level, "BayesTools_parameter_not_found", a statement without parameter
# symbols, "BayesTools_hypothesis_no_parameters", or a level of another
# component, "BayesTools_hypothesis_component_mismatch") are statement errors
# with BayesTools' classes and fields, as at the other entry points
# (.hypothesis_model_not_found_class()); other classed BayesTools conditions
# (linear targets BayesTools cannot certify,
# "BayesTools_linear_target_unavailable", or stale draw metadata) keep their
# classes. Declared measure refusals are handled narrowly; metadata and
# program errors propagate. Its unclassed grammar errors refuse a statement (e.g. a
# nonlinear expression of the levels), which is restated
# ("BayesTools_hypothesis_statement").
.hypothesis_model_linear_target_condition <- function(condition) {

  if (inherits(condition, "BayesTools_refit_required")) {
    stop(condition)
  }
  if (inherits(condition, "BayesTools_parameter_resolution_error")) {
    class(condition) <- unique(c("BayesTools_hypothesis_statement", class(condition)))
    return(condition)
  }
  if (inherits(condition, "BayesTools_formula_measure_unavailable") ||
      inherits(condition, "BayesTools_linear_target_unavailable")) {
    return(condition)
  }
  if (any(startsWith(class(condition), "BayesTools_"))) stop(condition)

  structure(
    class = c("BayesTools_hypothesis_statement", "error", "condition"),
    list(message = conditionMessage(condition), call = NULL)
  )
}


.hypothesis_model_plan_marginal_combination <- function(plan, provider, cache = NULL) {

  tryCatch(.hypothesis_model_plan_marginal_combination_available(plan, provider, cache),
    BayesTools_formula_measure_unavailable = function(condition){
      plan$route <- "combination"
      plan$group <- paste("combination", plan$parameter, sep = "\r")
      plan$refusal <- .hypothesis_model_refusal_from_condition(condition)
      plan
    })
}

.hypothesis_model_plan_marginal_combination_available <- function(plan, provider,
                                                                  cache = NULL) {

  plan[["route"]] <- "combination"
  plan[["group"]] <- paste("combination", plan[["parameter"]], sep = "\r")
  if (plan[["conditional"]]) {
    event <- .hypothesis_model_marginal_event_levels(plan, provider, cache)
    if (!is.null(event[["refusal"]])) {
      plan[["refusal"]] <- event[["refusal"]]
      return(plan)
    }
    plan[["draws"]] <- list(posterior = event[["levels"]])
  }
  target <- tryCatch(
    hypothesis_linear_target(
      posterior  = plan[["draws"]][["posterior"]],
      hypothesis = plan[["hypothesis"]],
      parameter  = plan[["parameter"]]
    ),
    error = .hypothesis_model_linear_target_condition
  )
  if (inherits(target, "condition")) {
    plan[["refusal"]] <- .hypothesis_model_refusal_from_condition(target)
    return(plan)
  }
  weights <- .hypothesis_model_linear_weights(target[["weights"]])
  density <- posterior_metadata(target[["posterior"]], "prior_density")
  fitted <- tryCatch(.hypothesis_model_fitted_linear_weights(provider, target$posterior, weights),
    BayesTools_fitted_linear_weights_unavailable = function(condition) condition)
  spec <- if(inherits(fitted, "condition")) list(type = "unsupported_formula_transform",
    weights = numeric(), prior_density = density, reason = conditionMessage(fitted)) else
    list(type = "linear", weights = fitted, prior_density = density)
  plan[["linear_target"]] <- target
  plan[["group"]] <- .hypothesis_model_plan_combination_group(plan)
  refs <- hypothesis_parse_point_reference(
    hypothesis     = target[["hypothesis"]],
    allow_compound = TRUE
  )
  plan[["targets"]] <- lapply(seq_len(nrow(refs)), function(i) {
    .hypothesis_model_plan_target(
      value         = refs[["value"]][[i]],
      label         = .hypothesis_model_plan_side_label(plan, refs[["side"]][[i]]),
      prior_density = density,
      atoms         = posterior_metadata(target[["posterior"]], "atoms"),
      spec          = spec
    )
  })

  plan
}
.hypothesis_model_marginal_ast_levels <- function(hypothesis, parameter) {

  find_levels <- function(node) {

    if (!is.list(node)) {
      return(character())
    }
    if (identical(node[["type"]], "level_reference") &&
        identical(node[["parameter"]], parameter)) {
      return(as.character(node[["level"]]))
    }

    return(unlist(lapply(node, find_levels), use.names = FALSE))
  }

  return(find_levels(hypothesis[["statements"]]))
}

.hypothesis_model_marginal_resolve_singleton_levels <- function(
    samples, point_refs) {

  missing_level <- is.na(point_refs[["level"]])
  if (length(samples) != 1L || !any(missing_level)) {
    return(point_refs)
  }
  level <- names(samples)
  if (length(level) != 1L || is.na(level) || !nzchar(level)) {
    return(point_refs)
  }
  point_refs[["level"]][missing_level] <- level

  return(point_refs)
}
