# ============================================================================ #
# hypothesis-model-R2.R
# ============================================================================ #
#
# Statements on several levels of a factor term that an R-squared budget owns.
# The levels of such a term are separate catalog quantities (each with the law
# of its linear combination of the term's coefficients); a statement on
# several of them is a statement on one factor, as for a prior_factor() term:
#
# - a statement on one linear combination of the levels ('f[b] > f[c]',
#   'f[b] = f[c]', 'f[b] - f[c] > 0.2 vs f[b] - f[c] < 0') is a statement on
#   that combination, a quantity with the exact law of the budget term
#   restricted to it, tested as one level is (the route of R-squared budget
#   quantities, .hypothesis_model_plan_random());
# - other region statements ('f[b] > 0 & f[c] > 0') are evaluated on the
#   joint draws of the levels, with the prior probability from draws of the
#   budget term's prior;
# - a point side of a statement on several combinations is refused, as for a
#   prior_factor() term.
#
# Within the inclusion event of the factor's term (conditional = TRUE) for a
# gated budget, and on the model-averaged distribution otherwise.
#
# ============================================================================ #


# The catalog quantities that are levels of a factor term of an R-squared
# budget (not its contrast coefficients 'f{1}').
.hypothesis_model_R2_level_rows <- function(quantities) {

  quantities[["provider"]] == "BayesTools" &
    quantities[["owner_type"]] == "r2_budget" &
    quantities[["quantity"]] == "coefficient" &
    !quantities[["internal"]] &
    !.hypothesis_model_contrast_coefficient(quantities) &
    vapply(quantities[["extraction_key"]], function(key) {
      is.list(key) && identical(key[["type"]], "factor_level")
    }, logical(1))
}


# The provider entry of a statement on several levels of one factor term of
# an R-squared budget: one entry for the term (role "R2_factor_levels",
# source "BayesTools::r2_budget") whose members are all its levels, including
# the levels its contrast fixes. NULL unless 'quantity_ids' are at least two
# levels of one such term whose tested levels are entries of the provider.
.hypothesis_model_R2_level_group <- function(metadata, quantity_ids) {

  if (length(quantity_ids) < 2L) {
    return(NULL)
  }
  quantities <- metadata[["catalog"]][["quantities"]]
  rows <- quantities[match(quantity_ids, quantities[["quantity_id"]]), , drop = FALSE]
  if (anyNA(rows[["quantity_id"]]) || !all(.hypothesis_model_R2_level_rows(rows))) {
    return(NULL)
  }
  owner <- unique(rows[, c("formula_parameter", "owner_name", "term"), drop = FALSE])
  if (nrow(owner) != 1L) {
    return(NULL)
  }
  members <- quantities[
    .hypothesis_model_R2_level_rows(quantities) &
      quantities[["formula_parameter"]] == owner[["formula_parameter"]] &
      quantities[["owner_name"]] == owner[["owner_name"]] &
      quantities[["term"]] == owner[["term"]], , drop = FALSE
  ]
  entries <- metadata[["entries"]]
  free    <- members[["status"]] != "structural"
  if (!any(free) || !all(members[["quantity_id"]][free] %in% entries[["quantity_id"]])) {
    return(NULL)
  }
  parameter <- unique(sub("\\[[^][]*\\]$", "", members[["canonical_name"]]))
  if (length(parameter) != 1L) {
    return(NULL)
  }
  formula_parameter <- owner[["formula_parameter"]]
  term <- owner[["term"]]

  entry <- data.frame(
    quantity_id       = paste0("BayesToolsHypothesis::R2_factor_", formula_parameter, "_", parameter),
    parameter         = parameter,
    component         = formula_parameter,
    term              = parameter,
    source            = "BayesTools::r2_budget",
    formula_parameter = formula_parameter,
    role              = "R2_factor_levels",
    quantity          = "levels",
    status            = "derived",
    fixed_value       = NA_real_,
    stringsAsFactors  = FALSE
  )
  entry[["aliases"]] <- I(list(c(term, paste0("(", formula_parameter, ") ", term))))
  entry[["member_quantity_ids"]] <- I(list(members[["quantity_id"]]))

  entry
}


# The plan of a statement on several levels of a factor term of an R-squared
# budget ('plan' is written against the levels of 'plan$parameter').
.hypothesis_model_plan_R2_levels <- function(plan, provider, metadata, cache) {

  entry     <- plan[["selected"]][["entry"]]
  parameter <- plan[["parameter"]]
  levels    <- .hypothesis_model_plan_term_levels(metadata, entry)
  plan[["hypothesis"]] <- .hypothesis_model_catalog_levels(plan[["hypothesis"]], parameter, levels[["level"]])
  plan[["refs"]] <- hypothesis_parse_point_reference(hypothesis = plan[["hypothesis"]], allow_compound = TRUE)
  # the written reference of each level (the labels of a combination)
  plan[["written_levels"]] <- .hypothesis_model_written_levels(plan, parameter)
  occurrences <- hypothesis_symbols(plan[["hypothesis"]], occurrences = TRUE)
  referenced  <- unique(occurrences[["level"]][occurrences[["parameter"]] == parameter])
  unknown     <- setdiff(referenced, levels[["level"]])
  if (length(unknown) > 0L || anyNA(referenced)) {
    plan[["kind"]]  <- "R2_levels"
    plan[["route"]] <- "R2_levels"
    plan[["group"]] <- paste("R2_levels", parameter, sep = "\r")
    plan[["refusal"]] <- .hypothesis_model_unknown_level_refusal(
      level     = if (length(unknown) > 0L) unknown[[1L]] else plan[["label"]],
      parameter = plan[["label"]]
    )
    return(plan)
  }

  # every point side and every comparison of a region side on its canonical
  # combination of the levels that are not fixed: equivalent writings of one
  # combination (multiples, reversed comparisons, intervals, complements) are
  # one statement on its law
  forms <- tryCatch(
    .hypothesis_model_R2_statement_forms(plan[["hypothesis"]][["statements"]][[1L]], parameter),
    BayesTools_hypothesis_numerical_unavailable = function(condition) stop(condition),
    error = function(condition) NULL
  )
  if (!is.null(forms)) {
    quantities  <- parameter_catalog(provider[["fit"]], transform_scaled = plan[["transform_scaled"]])[["quantities"]]
    fixed_value <- stats::setNames(
      quantities[["fixed_value"]][match(levels[["quantity_id"]], quantities[["quantity_id"]])],
      levels[["level"]]
    )
    written <- forms[[1L]][["coefficients"]]
    forms   <- lapply(forms, .hypothesis_model_R2_canonical_form, levels = levels, fixed_value = fixed_value)
  }
  combination <- !is.null(forms) && all(vapply(forms, function(form) {
    .hypothesis_model_R2_same_combination(form[["coefficients"]], forms[[1L]][["coefficients"]])
  }, logical(1)))
  if (combination) {
    return(.hypothesis_model_plan_R2_combination(plan, provider, metadata, cache, levels, forms, written))
  }
  if (plan[["point"]]) {
    # as for the levels of a prior_factor() term
    plan[["kind"]]  <- "R2_levels"
    plan[["route"]] <- "R2_levels"
    plan[["group"]] <- paste("R2_levels", parameter, sep = "\r")
    plan[["refusal"]] <- .hypothesis_model_refusal(
      "Hypothesis statements must all use the same linear combination of levels.",
      "statement"
    )
    return(plan)
  }

  .hypothesis_model_plan_R2_joint(plan, provider, cache, levels, referenced)
}


# The linear forms (.hypothesis_linear_target_side()) of a statement on the
# levels of 'parameter': one per point side and one per comparison of a
# region side built from comparisons with '&', '|', '!', and parentheses, in
# the order of .hypothesis_model_R2_rewrite() (the complement of a statement
# without 'vs' is not read). Stops for other statements.
.hypothesis_model_R2_statement_forms <- function(statement, parameter) {

  comparisons <- function(node) {
    if (node[["type"]] %in% c("parentheses", "negation")) {
      return(comparisons(node[["expression"]]))
    }
    if (identical(node[["type"]], "boolean")) {
      return(c(comparisons(node[["left"]]), comparisons(node[["right"]])))
    }
    list(.hypothesis_linear_target_side(list(type = "region", expression = node), parameter))
  }
  sides <- if (isTRUE(statement[["explicit"]])) statement[c("left", "right")] else statement["left"]
  sides <- Filter(function(side) !identical(side[["type"]], "unconstrained"), sides)

  unlist(lapply(sides, function(side) {
    if (side[["type"]] %in% c("point", "not_point")) {
      return(list(.hypothesis_linear_target_side(side, parameter)))
    }
    comparisons(side[["expression"]])
  }), recursive = FALSE)
}


# A statement on the levels with the point sides and comparisons of its
# 'forms' (.hypothesis_model_R2_statement_forms(), on one canonical
# combination) written on the quantity 'target' ("`target` > value"), with
# the labels of its sides.
.hypothesis_model_R2_rewrite <- function(hypothesis, forms, target) {

  form_i <- 0L
  next_text <- function() {
    form_i <<- form_i + 1L
    form <- forms[[form_i]]
    paste0("`", target, "` ", form[["operator"]], " ", .hypothesis_number_label(form[["value"]]))
  }
  render <- function(node) {
    switch(node[["type"]],
      parentheses = paste0("(", render(node[["expression"]]), ")"),
      negation    = paste0("!", render(node[["expression"]])),
      boolean     = paste(render(node[["left"]]), node[["operator"]], render(node[["right"]])),
      next_text()
    )
  }
  statement  <- hypothesis[["statements"]][[1L]]
  side_names <- if (isTRUE(statement[["explicit"]])) c("left", "right") else "left"
  texts <- vapply(side_names, function(side_name) {
    side <- statement[[side_name]]
    if (identical(side[["type"]], "unconstrained")) {
      return("unconstrained")
    }
    if (side[["type"]] %in% c("point", "not_point")) {
      return(next_text())
    }
    render(side[["expression"]])
  }, character(1))
  out <- hypothesis_parse(paste(texts, collapse = " vs "))
  out[["statements"]][[1L]][["left"]][["label"]]  <- statement[["left"]][["label"]]
  out[["statements"]][[1L]][["right"]][["label"]] <- statement[["right"]][["label"]]
  .bt_validate_hypothesis_ast(out)

  out
}


# One side of a statement on the levels ('.hypothesis_linear_target_side()')
# on its canonical combination: the fixed levels moved to the compared value
# ('fixed_value', named by level), and the coefficients of the other levels
# divided by the coefficient of the first of them in the order of the term's
# 'levels', a negative divisor turning the inequality. Every nonzero multiple
# of a combination has the same canonical combination; a side on fixed levels
# alone keeps no coefficients.
.hypothesis_model_R2_canonical_form <- function(form, levels, fixed_value) {

  coefficients <- form[["coefficients"]]
  fixed  <- names(coefficients) %in% levels[["level"]][levels[["fixed"]]]
  offset <- sum(coefficients[fixed] * fixed_value[names(coefficients)[fixed]])
  if (!is.finite(offset)) {
    stop("Internal error: a fixed level of an R-squared budget factor has no finite value.", call. = FALSE)
  }
  coefficients <- coefficients[!fixed]
  coefficients <- coefficients[order(match(names(coefficients), levels[["level"]]))]
  form[["value"]] <- form[["value"]] - offset
  if (length(coefficients) == 0L) {
    form[["coefficients"]] <- coefficients
    return(form)
  }

  divisor <- coefficients[[1L]]
  form[["coefficients"]] <- coefficients / divisor
  # (adding 0 turns a negative zero into zero)
  form[["value"]] <- .hypothesis_linear_target_divide(form[["value"]], divisor) + 0
  if (divisor < 0) {
    form[["operator"]] <- switch(form[["operator"]], ">" = "<", ">=" = "<=", "<" = ">", "<=" = ">=",
                                 form[["operator"]])
  }

  form
}


# Whether two canonical combinations ('.hypothesis_model_R2_canonical_form()')
# are one: the same levels, with coefficients equal up to the rounding of
# their division by the first coefficient.
.hypothesis_model_R2_same_combination <- function(x, y) {

  identical(names(x), names(y)) &&
    all(abs(x - y) <= 8 * .Machine$double.eps * pmax(abs(x), abs(y)))
}


# A statement on one linear combination of the levels, its sides on the
# canonical combination ('forms', .hypothesis_model_R2_canonical_form();
# 'written' are the coefficients of its first side as written): the
# combination is a quantity of the budget term (its catalog key combines the
# keys of the levels), tested on the route of the R-squared budget
# quantities. A combination that is one level (a contrast with a level fixed
# at zero) is that level, tested as a statement on it alone.
.hypothesis_model_plan_R2_combination <- function(plan, provider, metadata, cache,
                                                  levels, forms, written) {

  fit          <- provider[["fit"]]
  coefficients <- forms[[1L]][["coefficients"]]
  rows         <- match(names(coefficients), levels[["level"]])
  quantities   <- parameter_catalog(fit, transform_scaled = plan[["transform_scaled"]])[["quantities"]]
  level_rows   <- quantities[match(levels[["quantity_id"]][rows], quantities[["quantity_id"]]), , drop = FALSE]

  label <- .hypothesis_model_R2_combination_label(written, plan)
  fixed <- function(plan) {
    plan[["kind"]]  <- "random"
    plan[["route"]] <- "random"
    plan[["group"]] <- paste("random", plan[["parameter"]], "fixed", sep = "\r")
    plan[["refusal"]] <- .hypothesis_model_plan_fixed_refusal(label)
    plan
  }
  if (length(coefficients) == 0L) {
    return(fixed(plan))
  }
  if (length(coefficients) == 1L) {
    entries <- metadata[["entries"]]
    target  <- entries[["parameter"]][[match(levels[["quantity_id"]][rows], entries[["quantity_id"]])]]
    plan[["parameter"]]  <- target
    plan[["hypothesis"]] <- .hypothesis_model_R2_rewrite(plan[["hypothesis"]], forms, target)
    plan[["refs"]]       <- hypothesis_parse_point_reference(hypothesis = plan[["hypothesis"]], allow_compound = TRUE)
    return(.hypothesis_model_plan_random(plan, provider, cache))
  }

  level_weights <- lapply(seq_along(rows), function(i) {
    key <- level_rows[["extraction_key"]][[i]]
    stats::setNames(as.numeric(key[["weights"]]), key[["dependencies"]])
  })
  names(level_weights) <- names(coefficients)
  weights <- .hypothesis_linear_target_combine_weights(level_weights, coefficients)
  weights <- weights[weights != 0]
  if (length(weights) == 0L) {
    # (the levels of a sum-to-zero coding sum to zero)
    return(fixed(plan))
  }

  # the combination as a catalog quantity of the budget term, named by a
  # parser-safe root of its weights
  target <- paste0(
    plan[["parameter"]], "_combination_",
    substr(rlang::hash(list(names(weights), sprintf("%a", weights))), 1L, 16L)
  )
  quantity <- level_rows[1L, , drop = FALSE]
  quantity[["quantity_id"]]    <- paste0("BayesToolsHypothesis::R2_combination_", target)
  quantity[["canonical_name"]] <- target
  quantity[["component"]]      <- ""
  quantity[["display_label"]]  <- label
  quantity[["status"]]         <- "derived"
  quantity[["fixed_value"]]    <- NA_real_
  quantity[["extraction_key"]] <- I(list(list(
    type = "factor_level", dependencies = names(weights), weights = unname(weights)
  )))
  quantity[["label_parts"]] <- I(list(.bt_label_parts(
    components        = label,
    formula_parameter = quantity[["formula_parameter"]],
    selector          = target
  )))
  selection <- .bt_parameter_selection_new(
    parameter_catalog(fit, transform_scaled = plan[["transform_scaled"]]),
    quantity
  )
  selected <- list(
    entry = list(
      parameter    = target,
      quantity_id  = quantity[["quantity_id"]],
      selection    = selection,
      fitted_scale = !plan[["transform_scaled"]]
    ),
    spec  = list(label = label, status = "derived", quantity = "coefficient")
  )
  support <- quantity[["support"]][[1L]]
  random  <- list(
    support         = function(selected) {
      if (is.null(support) || !isTRUE(support[["exact"]])) c(-Inf, Inf) else as.numeric(support[["bounds"]])
    },
    mixed_posterior = function(parameter, transform_scaled, conditional, selected) {
      .hypothesis_model_R2_combination_samples(fit, selection, parameter, conditional, transform_scaled)
    },
    zero_boundary   = function(selected) NULL,
    sd_pair         = function(selected) NULL
  )

  plan[["parameter"]]  <- target
  plan[["hypothesis"]] <- .hypothesis_model_R2_rewrite(plan[["hypothesis"]], forms, target)
  plan[["refs"]]       <- hypothesis_parse_point_reference(hypothesis = plan[["hypothesis"]], allow_compound = TRUE)

  .hypothesis_model_plan_random(plan, provider, cache, selected = selected, random = random)
}


# The label of a linear combination of levels, written with the references of
# the statement of the plan: "f[b] - f[c]", "2*f[b] - f[c]".
.hypothesis_model_R2_combination_label <- function(coefficients, plan) {

  terms <- vapply(seq_along(coefficients), function(i) {
    coefficient <- coefficients[[i]]
    reference   <- .hypothesis_model_written_label(plan, names(coefficients)[[i]])
    term <- if (abs(coefficient) == 1) {
      reference
    } else {
      paste0(format(abs(coefficient), digits = 15L), "*", reference)
    }
    if (i == 1L) {
      paste0(if (coefficient < 0) "-", term)
    } else {
      paste0(if (coefficient < 0) " - " else " + ", term)
    }
  }, character(1))

  paste(terms, collapse = "")
}


# The mixed posterior of a linear combination of the levels of an R-squared
# budget factor ('selection': the combination as a quantity of the catalog of
# the requested scale), as parameter_plot_samples() extracts one level: the
# draws, the term's law of the combination, its support, atoms and inclusion
# event.
.hypothesis_model_R2_combination_samples <- function(fit, selection, parameter,
                                                     conditional, transform_scaled) {

  quantity <- selection[["quantities"]]
  values   <- .bt_parameter_mixed_posterior(
    fit         = if (transform_scaled) fit else .bt_parameter_fitted_fit(fit),
    selection   = selection,
    conditional = conditional
  )
  out <- stats::setNames(list(values), parameter)
  if (transform_scaled) {
    key    <- quantity[["extraction_key"]][[1L]]
    factor <- .bt_R2_original_scale_factor(fit, quantity[["formula_parameter"]], key[["dependencies"]])
    if (is.null(factor)) {
      .bt_R2_unavailable(paste0("The original-scale coefficient '", quantity[["display_label"]],
        "' combines several fitted coefficients of an R-squared budget; its prior law is unavailable."),
        class = "BayesTools_R2_density_unavailable")
    }
    if (factor != 1) {
      out[[1L]] <- .bt_R2_original_scale_mixed_posterior(values, factor)
      out <- .bt_meta_assign(out, list(transform_scaled = TRUE, prior_densities = stats::setNames(
        list(.bt_meta_get(out[[1L]], "prior_density")), parameter)))
    }
  }
  attr(out[[1L]], "parameter") <- parameter
  attr(out, "prior_list") <- stats::setNames(list(prior_none()), parameter)
  attr(out, "random_parameter_label") <- parameter
  class(out) <- c("as_mixed_posteriors", "mixed_posteriors", "list")

  out
}


# A region statement on several linear combinations of the levels: the joint
# posterior draws of the referenced levels (within the inclusion event of the
# term) and, at the evaluation, draws of the prior of the budget term (its
# continuous part within the event), from which the prior probability of the
# region is taken, as for the levels of a prior_factor() term.
.hypothesis_model_plan_R2_joint <- function(plan, provider, cache, levels, referenced) {

  parameter <- plan[["parameter"]]
  fit       <- provider[["fit"]]
  plan[["kind"]]  <- "R2_levels"
  plan[["route"]] <- "R2_levels"
  plan[["group"]] <- paste("R2_levels", parameter, sep = "\r")
  quantities <- parameter_catalog(fit)[["quantities"]]
  rows       <- match(referenced, levels[["level"]])
  level_rows <- quantities[match(levels[["quantity_id"]][rows], quantities[["quantity_id"]]), , drop = FALSE]
  free       <- !levels[["fixed"]][rows]
  prior_list <- attr(fit, "prior_list", exact = TRUE)
  keys       <- level_rows[["extraction_key"]]
  owner      <- .bt_R2_term_owner(prior_list, unique(unlist(lapply(keys[free], `[[`, "dependencies"))))
  if (!any(free) || is.null(owner)) {
    plan[["refusal"]] <- .hypothesis_model_plan_fixed_refusal(plan[["label"]])
    return(plan)
  }
  # an original-scale level is its fitted level multiplied by the constant
  # that the scale of the predictors applies to its coefficients (1 for the
  # levels of a factor, 1 / sd(x) for those of an interaction with a scaled
  # predictor 'x'); a level that combines several fitted coefficients has no
  # joint law here
  scale <- rep(1, length(referenced))
  if (plan[["transform_scaled"]]) {
    factors <- lapply(keys[free], function(key) {
      .bt_R2_original_scale_factor(fit, level_rows[["formula_parameter"]][[1L]], key[["dependencies"]])
    })
    if (any(vapply(factors, is.null, logical(1)))) {
      plan[["refusal"]] <- .hypothesis_model_refusal(
        paste0(
          "The original-scale levels of '", plan[["label"]], "' combine several fitted coefficients of an ",
          "R-squared budget, which are dependent: their prior law is unavailable. Test them with ",
          "'transform_scaled = FALSE'."
        ),
        "target"
      )
      return(plan)
    }
    scale[free] <- unlist(factors)
  }

  # the joint draws of the levels, within the inclusion event of the term
  catalog    <- parameter_catalog(fit)
  selections <- lapply(level_rows[["quantity_id"]], function(quantity_id) {
    .bt_parameter_selection_new(catalog, quantities[quantities[["quantity_id"]] == quantity_id, , drop = FALSE])
  })
  draws <- .hypothesis_model_plan_cached(
    cache,
    paste("R2_level_draws", parameter, sep = "\r"),
    function() {
      lapply(levels[["quantity_id"]], function(quantity_id) {
        row <- quantities[quantities[["quantity_id"]] == quantity_id, , drop = FALSE]
        as.numeric(as.matrix(parameter_draws(fit, .bt_parameter_selection_new(catalog, row))))
      })
    }
  )
  posterior <- as.data.frame(stats::setNames(Map(`*`, draws[rows], scale), referenced), check.names = FALSE)
  gate_plan <- .bt_parameter_gate_plan(fit, level_rows[which(free)[[1L]], , drop = FALSE])
  condition <- NULL
  if (plan[["conditional"]] && !is.null(gate_plan) && length(gate_plan[["event_gates"]]) > 0L) {
    states <- parameter_gate_states(fit, selections[[which(free)[[1L]]]])
    event  <- states[["event"]]
    if (!is.logical(event) || length(event) != nrow(posterior) || anyNA(event)) {
      stop("Internal error: the inclusion event of an R-squared budget factor is unavailable.", call. = FALSE)
    }
    if (!any(event)) {
      plan[["refusal"]] <- .hypothesis_model_refusal(
        .hypothesis_model_no_event_draws_reason(plan[["label"]], plan[["label"]]),
        "target"
      )
      return(plan)
    }
    posterior <- posterior[event, , drop = FALSE]
    condition <- .bt_parameter_mixed_posterior_condition(gate_plan, TRUE, probability = mean(event))
  } else {
    plan[["conditional"]] <- FALSE
  }

  plan[["condition"]] <- condition
  plan[["R2_levels"]] <- list(
    posterior  = posterior,
    owner      = owner,
    gated      = .bt_R2_term_is_gated(prior_list[[owner]]),
    levels     = referenced,
    keys       = keys,
    scale      = scale,
    fixed      = !free,
    fixed_value = level_rows[["fixed_value"]]
  )

  plan
}


# Draws of the prior of the levels 'spec$levels' of the budget term
# 'spec$owner': draws of its coefficients (in the units of the residual SD,
# without the 'multiply_by' multiplier; given that the term is open for a
# statement within its inclusion event) combined by the levels' weights, and
# multiplied by the levels' original-scale constants 'spec$scale'.
.hypothesis_model_R2_level_prior_draws <- function(fit, spec, conditional, n_samples) {

  prior <- .bt_prior_without_multiply_by(attr(fit, "prior_list", exact = TRUE)[[spec[["owner"]]]])
  if (conditional && spec[["gated"]]) {
    prior[["gated_slab"]] <- TRUE
  }
  coefficients <- matrix(.bt_R2_rng(prior, n_samples, transform_factor_samples = FALSE), nrow = n_samples)
  colnames(coefficients) <- .bt_R2_coefficient_names(prior, spec[["owner"]])
  out <- lapply(seq_along(spec[["levels"]]), function(i) {
    if (spec[["fixed"]][[i]]) {
      return(rep(spec[["fixed_value"]][[i]], n_samples))
    }
    key <- spec[["keys"]][[i]]
    as.vector(coefficients[, key[["dependencies"]], drop = FALSE] %*% as.numeric(key[["weights"]])) *
      spec[["scale"]][[i]]
  })

  as.data.frame(stats::setNames(out, spec[["levels"]]), check.names = FALSE)
}


# The level references of 'parameter' in a hypothesis replaced by plain
# symbols ('symbols', named by level), so that the statements can be
# evaluated on data frames of draws.
.hypothesis_model_R2_level_symbols <- function(hypothesis, parameter, symbols) {

  replace_node <- function(node) {
    if (identical(node[["type"]], "level_reference")) {
      if (identical(node[["parameter"]], parameter) && node[["level"]] %in% names(symbols)) {
        node <- list(type = "symbol", source = node[["source"]],
                     name = symbols[[node[["level"]]]])
      }
    } else if (node[["type"]] %in% c("parentheses", "negation")) {
      node[["expression"]] <- replace_node(node[["expression"]])
    } else if (node[["type"]] %in% c("boolean", "comparison")) {
      node[["left"]]  <- replace_node(node[["left"]])
      node[["right"]] <- replace_node(node[["right"]])
    } else if (node[["type"]] %in% c("arithmetic", "function")) {
      node[["arguments"]] <- lapply(node[["arguments"]], replace_node)
    }
    node[["source"]] <- .bt_hypothesis_render_node(node)

    node
  }

  hypothesis[["statements"]] <- lapply(hypothesis[["statements"]], function(statement) {
    for (side_name in c("left", "right")) {
      statement[[side_name]][["expression"]] <- replace_node(statement[[side_name]][["expression"]])
      statement[[side_name]] <- .bt_hypothesis_refresh_side(statement[[side_name]])
    }
    statement[["source"]] <- .bt_hypothesis_render_statement(statement)
    statement
  })
  .bt_validate_hypothesis_ast(hypothesis)

  hypothesis
}


# Evaluates the region statements on several levels of one budget factor: the
# joint posterior draws of the levels the statements reference, and one
# sample of the term's prior (drawn with 'seed').
.hypothesis_model_plan_execute_R2_levels <- function(plans, hypothesis, provider,
                                                     backend, logBF, BF01, seed,
                                                     density_control, columns) {

  plan      <- plans[[1L]]
  posterior <- list()
  for (other in plans) {
    spec <- other[["R2_levels"]]
    posterior[spec[["levels"]]] <- as.list(spec[["posterior"]])
    if (!identical(other[["conditional"]], plan[["conditional"]]) ||
        length(unique(lengths(posterior))) != 1L) {
      stop("Internal error: the statements on an R-squared budget factor have different draws.", call. = FALSE)
    }
  }
  spec <- plan[["R2_levels"]]
  spec[["levels"]] <- names(posterior)
  keys  <- unlist(lapply(plans, function(other) {
    stats::setNames(other[["R2_levels"]][["keys"]], other[["R2_levels"]][["levels"]])
  }), recursive = FALSE)
  fixed <- unlist(lapply(plans, function(other) {
    stats::setNames(other[["R2_levels"]][["fixed"]], other[["R2_levels"]][["levels"]])
  }))
  values <- unlist(lapply(plans, function(other) {
    stats::setNames(other[["R2_levels"]][["fixed_value"]], other[["R2_levels"]][["levels"]])
  }))
  scale <- unlist(lapply(plans, function(other) {
    stats::setNames(other[["R2_levels"]][["scale"]], other[["R2_levels"]][["levels"]])
  }))
  spec[["keys"]]        <- unname(keys[spec[["levels"]]])
  spec[["scale"]]       <- unname(scale[spec[["levels"]]])
  spec[["fixed"]]       <- unname(fixed[spec[["levels"]]])
  spec[["fixed_value"]] <- unname(values[spec[["levels"]]])

  seed_state <- .bt_formula_prediction_seed(seed)
  prior <- tryCatch(
    .hypothesis_model_R2_level_prior_draws(provider[["fit"]], spec, plan[["conditional"]], plan[["n_samples"]]),
    finally = .bt_formula_prediction_restore_seed(seed_state)
  )
  symbols <- stats::setNames(paste0("R2_level_", seq_along(spec[["levels"]])), spec[["levels"]])
  names(posterior) <- symbols[names(posterior)]
  names(prior)     <- symbols[names(prior)]

  .hypothesis_BF_draws(
    posterior      = as.data.frame(posterior, check.names = FALSE),
    prior          = prior,
    hypothesis     = .hypothesis_model_R2_level_symbols(hypothesis, plan[["parameter"]], symbols),
    parameter      = NULL,
    logBF          = logBF,
    BF01           = BF01,
    seed           = seed,
    columns        = columns,
    density_method = "KDE"
  )
}
