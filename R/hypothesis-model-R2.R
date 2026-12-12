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

  # every point side and every comparison of a region side as a linear
  # combination of the levels (NULL for one without a linear form,
  # 'abs(f[c]) > 0.05'), with the identities of the term's coding substituted
  # (.hypothesis_model_R2_substitute()) in each comparison that has one before
  # the route is chosen
  forms  <- .hypothesis_model_R2_statement_forms(plan[["hypothesis"]][["statements"]][[1L]], parameter)
  linear <- !vapply(forms, is.null, logical(1))
  if (any(linear)) {
    coding <- .hypothesis_model_R2_coding(provider[["fit"]], metadata, parameter, levels)
    if (is.null(coding)) {
      plan[["kind"]]  <- "R2_levels"
      plan[["route"]] <- "R2_levels"
      plan[["group"]] <- paste("R2_levels", parameter, sep = "\r")
      plan[["refusal"]] <- .hypothesis_model_refusal(paste0(
        "The contrast metadata of the term '", plan[["label"]], "' do not state which combinations of ",
        "its levels are fixed; statements on several of its levels are unavailable."
      ), "target")
      return(plan)
    }
    quantities  <- parameter_catalog(provider[["fit"]], transform_scaled = plan[["transform_scaled"]], apply_modifiers = FALSE)[["quantities"]]
    fixed_value <- stats::setNames(
      quantities[["fixed_value"]][match(levels[["quantity_id"]], quantities[["quantity_id"]])],
      levels[["level"]]
    )
    written <- lapply(forms[linear], `[[`, "coefficients")
    forms[linear] <- lapply(forms[linear], .hypothesis_model_R2_substitute, levels = levels,
                            fixed_value = fixed_value, coding = coding)
    # a comparison that the identities cancel is a constant, also in a region
    # and beside comparisons without a linear form
    constant <- which(lengths(lapply(forms[linear], `[[`, "coefficients")) == 0L)
    if (length(constant) > 0L) {
      label <- .hypothesis_model_R2_combination_label(written[[constant[[1L]]]], plan)
      plan[["kind"]]  <- "random"
      plan[["route"]] <- "random"
      plan[["group"]] <- paste("random", plan[["parameter"]], "fixed", sep = "\r")
      plan[["refusal"]] <- .hypothesis_model_plan_fixed_refusal(if (nzchar(label)) label else plan[["label"]])
      return(plan)
    }
    # equivalent writings of one combination (multiples, reversed comparisons,
    # intervals, complements) have identical canonical coefficients and are
    # one statement on its law; a comparison that does not divide into a
    # representable canonical form keeps its own coefficients
    if (all(linear)) {
      canonical <- lapply(forms, .hypothesis_model_R2_canonical_form)
      combined  <- if (!any(vapply(canonical, is.null, logical(1))) && .hypothesis_model_R2_one_combination(canonical)) {
        canonical
      } else if (.hypothesis_model_R2_one_combination(forms)) {
        forms
      }
      if (!is.null(combined)) {
        return(.hypothesis_model_plan_R2_combination(plan, provider, metadata, cache, levels, combined, written[[1L]]))
      }
    }
    # the joint region on the substituted combinations (the comparisons
    # without a linear form as written)
    if (!plan[["point"]] && any(vapply(forms[linear], `[[`, logical(1), "substituted"))) {
      plan[["hypothesis"]] <- .hypothesis_model_R2_rewrite(plan[["hypothesis"]], forms, function(form) {
        .hypothesis_model_R2_combination_text(form[["coefficients"]], parameter)
      })
      occurrences <- hypothesis_symbols(plan[["hypothesis"]], occurrences = TRUE)
      referenced  <- unique(occurrences[["level"]][occurrences[["parameter"]] == parameter])
      plan[["refs"]] <- hypothesis_parse_point_reference(hypothesis = plan[["hypothesis"]], allow_compound = TRUE)
    }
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
# without 'vs' is not read), NULL for a side or comparison that has no linear
# form in the levels ('abs(f[c]) > 0.05'). A linear form whose numbers are not
# representable stops (BayesTools_hypothesis_numerical_unavailable).
.hypothesis_model_R2_statement_forms <- function(statement, parameter) {

  form <- function(side) {
    tryCatch(
      .hypothesis_linear_target_side(side, parameter),
      BayesTools_hypothesis_numerical_unavailable = function(condition) stop(condition),
      error = function(condition) NULL
    )
  }
  comparisons <- function(node) {
    if (node[["type"]] %in% c("parentheses", "negation")) {
      return(comparisons(node[["expression"]]))
    }
    if (identical(node[["type"]], "boolean")) {
      return(c(comparisons(node[["left"]]), comparisons(node[["right"]])))
    }
    list(form(list(type = "region", expression = node)))
  }
  sides <- if (isTRUE(statement[["explicit"]])) statement[c("left", "right")] else statement["left"]
  sides <- Filter(function(side) !identical(side[["type"]], "unconstrained"), sides)

  unlist(lapply(sides, function(side) {
    if (side[["type"]] %in% c("point", "not_point")) {
      return(list(form(side)))
    }
    comparisons(side[["expression"]])
  }), recursive = FALSE)
}


# A statement on the levels with the point sides and comparisons of its
# 'forms' (.hypothesis_model_R2_statement_forms(), in that order) written as
# "<quantity> <operator> <value>", the quantity of each form rendered by
# 'quantity' (the name of its combination, or the combination of the levels),
# with the labels of its sides. A comparison without a form (NULL) is kept as
# written.
.hypothesis_model_R2_rewrite <- function(hypothesis, forms, quantity) {

  form_i <- 0L
  next_text <- function(node = NULL) {
    form_i <<- form_i + 1L
    form <- forms[[form_i]]
    if (is.null(form)) {
      return(.bt_hypothesis_render_node(node))
    }
    paste(quantity(form), form[["operator"]], .hypothesis_number_label(form[["value"]]))
  }
  render <- function(node) {
    switch(node[["type"]],
      parentheses = paste0("(", render(node[["expression"]]), ")"),
      negation    = paste0("!", render(node[["expression"]])),
      boolean     = paste(render(node[["left"]]), node[["operator"]], render(node[["right"]])),
      next_text(node)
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


# The identities that the declared coding of a factor term of an R-squared
# budget fixes among its 'levels' (.hypothesis_model_plan_term_levels()),
# from the contrast metadata of its prior 'parameter' (never from the numbers
# of its design or from draws): a treatment reference level is zero (a fixed
# level of the catalog), the levels of an orthonormal or mean-difference
# factor sum to zero, in an interaction along each such factor, and an
# independent factor has no identity. A list with
# the factors that sum to zero ('sum_to_zero'), their levels ('levels'), and
# the level of each factor in each cell ('cells', one row per level); NULL
# when the metadata do not state the identities.
.hypothesis_model_R2_coding <- function(fit, metadata, parameter, levels) {

  prior     <- attr(fit, "prior_list", exact = TRUE)[[parameter]]
  contrasts <- attr(prior, "factor_contrasts", exact = TRUE)
  factor_levels <- if (!is.null(prior)) tryCatch(.factor_level_list(prior), error = function(condition) NULL)
  if (is.null(contrasts) || is.null(factor_levels) || is.null(names(contrasts)) ||
      !setequal(names(contrasts), names(factor_levels)) ||
      !all(contrasts %in% c("contr.treatment", "contr.independent", "contr.meandif", "contr.orthonormal"))) {
    return(NULL)
  }
  factors    <- names(factor_levels)
  quantities <- metadata[["catalog"]][["quantities"]]
  parts      <- quantities[["label_parts"]][match(levels[["quantity_id"]], quantities[["quantity_id"]])]
  cells <- lapply(parts, function(part) part[["levels"]])
  if (nrow(levels) != prod(lengths(factor_levels)) || !all(vapply(cells, function(cell) {
    identical(sort(names(cell)), sort(factors)) &&
      all(vapply(factors, function(factor) cell[[factor]] %in% factor_levels[[factor]], logical(1)))
  }, logical(1)))) {
    return(NULL)
  }
  cells <- do.call(rbind, lapply(cells, function(cell) unlist(cell)[factors]))
  if (anyDuplicated(cells)) {
    return(NULL)
  }

  list(
    sum_to_zero = factors[contrasts[factors] %in% c("contr.meandif", "contr.orthonormal")],
    levels      = factor_levels,
    cells       = matrix(cells, nrow = nrow(levels), dimnames = list(levels[["level"]], factors))
  )
}


# One side or comparison of a statement on the levels
# ('.hypothesis_linear_target_side()') with the identities of the coding
# ('coding', .hypothesis_model_R2_coding()) substituted, so that it is written
# on levels that are free of each other: the fixed levels move to the compared
# value ('fixed_value', named by level), and for every factor whose levels sum
# to zero the coefficient of each cell at its last level is subtracted from
# the cells at its other levels (the other factors at the same levels). The
# coefficients are in the order of the term's 'levels', without zeros (none
# for a constant); 'substituted' tells whether an identity changed the form.
.hypothesis_model_R2_substitute <- function(form, levels, fixed_value, coding) {

  coefficients <- form[["coefficients"]]
  fixed  <- names(coefficients) %in% levels[["level"]][levels[["fixed"]]]
  offset <- sum(coefficients[fixed] * fixed_value[names(coefficients)[fixed]])
  if (!is.finite(offset)) {
    stop("Internal error: a fixed level of an R-squared budget factor has no finite value.", call. = FALSE)
  }
  form[["value"]] <- form[["value"]] - offset

  full <- stats::setNames(numeric(nrow(levels)), levels[["level"]])
  full[names(coefficients)[!fixed]] <- coefficients[!fixed]
  substituted <- any(fixed)
  cells <- coding[["cells"]]
  for (factor in coding[["sum_to_zero"]]) {
    last  <- utils::tail(coding[["levels"]][[factor]], 1L)
    rest  <- setdiff(colnames(cells), factor)
    along <- if (length(rest) > 0L) {
      apply(cells[, rest, drop = FALSE], 1L, paste, collapse = "\r")
    } else {
      rep("", nrow(cells))
    }
    for (cell in which(cells[, factor] == last & full != 0)) {
      others <- which(along == along[[cell]] & cells[, factor] != last)
      full[others] <- full[others] - full[[cell]]
      full[[cell]] <- 0
      substituted  <- TRUE
    }
  }
  form[["coefficients"]] <- full[full != 0]
  form[["substituted"]]  <- substituted

  form
}


# A substituted comparison (.hypothesis_model_R2_substitute()) on its
# canonical combination: the coefficients divided by the first of the largest
# in magnitude (so that none exceeds one and the combination's law stays
# representable), a negative divisor turning the inequality, so that every
# nonzero multiple of a combination has the same canonical coefficients. NULL
# when a quotient is not finite, underflows to zero or is subnormal: the
# comparison then keeps its own coefficients.
.hypothesis_model_R2_canonical_form <- function(form) {

  coefficients <- form[["coefficients"]]
  divisor <- coefficients[[which.max(abs(coefficients))]]
  scaled  <- coefficients / divisor
  value   <- form[["value"]] / divisor
  representable <- function(quotient, numerator) {
    is.finite(quotient) & (numerator == 0 | abs(quotient) >= .Machine$double.xmin)
  }
  if (!all(representable(scaled, coefficients)) || !representable(value, form[["value"]])) {
    return(NULL)
  }
  form[["coefficients"]] <- scaled
  # (adding 0 turns a negative zero into zero)
  form[["value"]] <- value + 0
  if (divisor < 0) {
    form[["operator"]] <- switch(form[["operator"]], ">" = "<", ">=" = "<=", "<" = ">", "<=" = ">=",
                                 form[["operator"]])
  }

  form
}


# Whether comparisons are on one combination: identical coefficients (the
# same doubles, no tolerance).
.hypothesis_model_R2_one_combination <- function(forms) {

  all(vapply(forms, function(form) identical(form[["coefficients"]], forms[[1L]][["coefficients"]]), logical(1)))
}


# A linear combination of the levels of 'parameter' ('coefficients', named by
# level) as statement text: "`f[a]` + 2 * `f[b]`".
.hypothesis_model_R2_combination_text <- function(coefficients, parameter) {

  terms <- vapply(seq_along(coefficients), function(i) {
    coefficient <- coefficients[[i]]
    reference   <- .bt_hypothesis_render_node(list(
      type = "level_reference", source = "", parameter = parameter, level = names(coefficients)[[i]]
    ))
    term <- if (abs(coefficient) == 1) reference else paste(.hypothesis_number_label(abs(coefficient)), "*", reference)
    sign <- if (coefficient < 0) "-" else if (i > 1L) "+"
    paste(c(sign, term), collapse = " ")
  }, character(1))

  paste(terms, collapse = " ")
}


# A statement on one linear combination of the levels, its sides on that
# combination ('forms', .hypothesis_model_R2_canonical_form(), or the
# substituted forms when they have no canonical form; 'written' are the
# coefficients of its first side as written): the
# combination is a quantity of the budget term (its catalog key combines the
# keys of the levels), tested on the route of the R-squared budget
# quantities. A combination that is one level with coefficient one (a
# contrast with a level fixed at zero) is that level, tested as a statement on
# it alone.
.hypothesis_model_plan_R2_combination <- function(plan, provider, metadata, cache,
                                                  levels, forms, written) {

  fit          <- provider[["fit"]]
  coefficients <- forms[[1L]][["coefficients"]]
  rows         <- match(names(coefficients), levels[["level"]])
  quantities   <- parameter_catalog(fit, transform_scaled = plan[["transform_scaled"]], apply_modifiers = FALSE)[["quantities"]]
  level_rows   <- quantities[match(levels[["quantity_id"]][rows], quantities[["quantity_id"]]), , drop = FALSE]

  label <- .hypothesis_model_R2_combination_label(written, plan)
  fixed <- function(plan) {
    plan[["kind"]]  <- "random"
    plan[["route"]] <- "random"
    plan[["group"]] <- paste("random", plan[["parameter"]], "fixed", sep = "\r")
    plan[["refusal"]] <- .hypothesis_model_plan_fixed_refusal(label)
    plan
  }
  if (length(coefficients) == 1L && coefficients[[1L]] == 1) {
    entries <- metadata[["entries"]]
    target  <- entries[["parameter"]][[match(levels[["quantity_id"]][rows], entries[["quantity_id"]])]]
    plan[["parameter"]]  <- target
    plan[["hypothesis"]] <- .hypothesis_model_R2_rewrite(plan[["hypothesis"]], forms, function(form) paste0("`", target, "`"))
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
    # (weights that cancel to rounding residues)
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
    parameter_catalog(fit, transform_scaled = plan[["transform_scaled"]], apply_modifiers = FALSE),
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
  plan[["hypothesis"]] <- .hypothesis_model_R2_rewrite(plan[["hypothesis"]], forms, function(form) paste0("`", target, "`"))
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
  quantities <- parameter_catalog(fit, apply_modifiers = FALSE)[["quantities"]]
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
  catalog    <- parameter_catalog(fit, apply_modifiers = FALSE)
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
    gated      = .bt_R2_term_has_core(prior_list[[owner]]),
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
