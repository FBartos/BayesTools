# Coding of the fixed-effect terms of a formula.
#
# A formula has a coding mode, read from attr(formula, "coding"):
# "declared" (the default) or "R". The design of the fixed-effect terms is
# built by stats::model.matrix() from a terms object whose "factors" attribute
# holds the coding of each variable in each term (1 = by the factor's
# contrast, 2 = by level indicators); the formula design stores these codes
# ('factor_codes') and the mode ('coding'), and every route that builds a
# fixed-effect design (fitting, the term cell grid, prediction, marginal means,
# selected-term replay, bridge sampling, unscaling) goes through
# .bt_fixed_model_matrix() with the stored codes.
#
# - declared: a term's columns depend only on the term and the coding of its
#   factors: a factor is coded by its shared contrast, or by level indicators
#   when the term's own prior declares contrast = "independent" (code 2).
#   Omitted lower-order terms and an omitted intercept are structural zeros.
# - R: the codes of stats::model.matrix() for the written formula, including
#   level indicators for a factor whose lower-order term is missing and for
#   the first coded variable of a no-intercept formula.
# - legacy (internal; only the rebuild of a stored design uses it, see
#   .bt_formula_rebuild_state()): the coding of designs saved by BayesTools
#   0.5.0 or earlier, R's codes of the formula after the intercept is added
#   back. The design it gives stores no mode or codes, as the saved one.

.bt_formula_coding_modes <- c("declared", "R")

# The coding attribute of a formula or of a random_effects_formula() object
# (whose formula can carry it as well; the two must agree).
.bt_formula_coding_attribute <- function(formula){

  coding <- attr(formula, "coding", exact = TRUE)
  if(inherits(formula, "BayesTools_random_effects")){
    nested <- attr(formula$formula, "coding", exact = TRUE)
    if(is.null(coding)){
      coding <- nested
    }else if(!is.null(nested) && !identical(coding, nested)){
      stop(
        "The 'coding' attribute of the random_effects_formula() object differs ",
        "from that of its formula; set one coding.",
        call. = FALSE
      )
    }
  }

  coding
}

# Sets the coding attribute of a formula or of a random_effects_formula()
# object (and of its formula).
.bt_formula_set_coding <- function(formula, coding){

  if(inherits(formula, "BayesTools_random_effects")){
    attr(formula[["formula"]], "coding") <- coding
  }
  attr(formula, "coding") <- coding

  formula
}

# The coding mode of a formula (or of a random_effects_formula() object).
.bt_formula_coding_mode <- function(formula){

  coding <- .bt_formula_coding_attribute(formula)
  if(is.null(coding)){
    return("declared")
  }
  if(is.object(coding) || !is.character(coding) || length(coding) != 1L || is.na(coding) ||
     !coding %in% .bt_formula_coding_modes){
    stop(
      "The 'coding' attribute of the formula must be \"declared\" or \"R\".",
      call. = FALSE
    )
  }

  coding
}

# Variables that stats::model.matrix() codes like factors: factor predictors
# and logical predictors that 'formula_scale' does not standardize.
.bt_formula_coded_variables <- function(variables, predictors_type, data,
                                        formula_scale = NULL){

  variables[vapply(variables, function(variable){
    identical(unname(predictors_type[variable]), "factor") ||
      (is.logical(data[[variable]]) &&
         !.bt_should_scale_predictor(formula_scale, variable))
  }, logical(1))]
}

# The codes stats::model.matrix() uses for the written formula: the terms
# "factors" attribute and, without an intercept, level indicators for the
# first coded variable of the first term that contains one.
.bt_formula_R_codes <- function(written_terms, coded_variables){

  codes <- attr(written_terms, "factors")
  if(!is.matrix(codes) || length(codes) == 0L){
    return(codes)
  }
  storage.mode(codes) <- "integer"
  if(attr(written_terms, "intercept") == 0L){
    for(term_i in seq_len(ncol(codes))){
      coded <- which(codes[, term_i] > 0L & rownames(codes) %in% coded_variables)
      if(length(coded) > 0L){
        codes[coded[[1L]], term_i] <- 2L
        break
      }
    }
  }

  codes
}

# The declared codes: every variable of a term is coded by its contrast,
# except the factors of a term whose own prior declares independent coding
# ('independent', a logical matrix shaped like the codes). A factor whose
# shared contrast is independent has the same columns with either code; it
# keeps the code of 'codes' ('keep', its rows), so that its column names are
# those stats::model.matrix() gives (and BayesTools 0.5.0 stored).
.bt_formula_declared_codes <- function(codes, independent = NULL, keep = NULL){

  if(!is.matrix(codes) || length(codes) == 0L){
    return(codes)
  }
  storage.mode(codes) <- "integer"
  declared <- codes
  declared[declared > 0L] <- 1L
  if(length(keep) > 0L){
    keep <- intersect(keep, rownames(codes))
    declared[keep, ] <- codes[keep, , drop = FALSE]
  }
  if(!is.null(independent)){
    declared[independent & codes > 0L] <- 2L
  }

  declared
}

# Whether a variable is coded by level indicators in a term, from the codes.
.bt_formula_codes_indicator <- function(codes, variable, term){

  is.matrix(codes) && variable %in% rownames(codes) &&
    term %in% colnames(codes) && isTRUE(codes[variable, term] == 2L)
}

# The one builder of fixed-effect design matrices: stats::model.matrix() of
# the model frame's terms with the stored codes (and, for a stored design, the
# contrasts it recorded for its logical predictors; see .bt_model_matrix()).
.bt_fixed_model_matrix <- function(model_frame, codes, data = model_frame,
                                   logical_contrasts = NULL){

  formula_terms <- attr(model_frame, "terms")
  if(!is.null(codes)){
    factors <- attr(formula_terms, "factors")
    if(length(factors) == 0L && length(codes) == 0L){
      codes <- factors
    }else if(!is.matrix(codes) || !identical(dimnames(codes), dimnames(factors)) ||
             !identical(codes > 0L, factors > 0L)){
      .bt_stop_refit_required(
        "The stored coding of the fixed-effect terms does not match the formula. ",
        "Refit the model with this version of BayesTools."
      )
    }
    attr(formula_terms, "factors") <- codes
    attr(model_frame, "terms") <- formula_terms
  }

  .bt_model_matrix(model_frame, formula = formula_terms, data = data,
                   logical_contrasts = logical_contrasts)
}

# The stored codes of a formula design (or of the unscaling specification of
# one). Designs saved by BayesTools 0.5.0 or earlier have none: their fixed
# design was built with R's codes of the terms with the intercept added.
.bt_formula_design_factor_codes <- function(design){

  codes <- design$factor_codes
  if(is.null(codes)){
    formula_terms <- design$terms
    if(is.null(formula_terms) && inherits(design$formula, "formula")){
      formula_terms <- stats::terms(design$formula)
    }
    codes <- attr(formula_terms, "factors")
    if(is.matrix(codes)){
      storage.mode(codes) <- "integer"
    }
  }

  codes
}

# The coding mode of a formula design: "declared", "R", or "legacy" for a
# design saved by BayesTools 0.5.0 or earlier (or rebuilt for one), which
# stores no mode: R's codes of its formula with the intercept added back.
.bt_formula_design_coding <- function(design){

  coding <- design$coding
  if(is.null(coding)){
    return("legacy")
  }

  coding
}

# The stored codes of the variables that a design codes like factors (factor
# and unstandardized logical predictors); the codes of numeric variables do
# not affect the design (R's codes, which designs saved by BayesTools 0.5.0 or
# earlier store, may mark them 2). 'design' is a formula design or the
# unscaling specification of one.
.bt_formula_design_coded_codes <- function(design){

  codes <- .bt_formula_design_factor_codes(design)
  if(!is.matrix(codes) || length(codes) == 0L){
    return(matrix(integer(), 0L, 0L))
  }
  coded <- if(!is.null(design$predictor_types)){
    rownames(codes)[vapply(rownames(codes), function(variable){
      identical(unname(design$predictor_types[variable]), "factor") ||
        is.logical(design$model_frame[[variable]])
    }, logical(1))]
  }else{
    c(names(design$factor_levels),
      names(design$continuous_logical)[design$continuous_logical])
  }

  codes[intersect(rownames(codes), coded), , drop = FALSE]
}

# The state of a formula recompiled for a stored design ('design': the
# formula design of an existing fit, or of draws that carry one). The
# internal compiler .bt_JAGS_formula_compile() takes it as 'rebuild'; users
# cannot set it.
# - coding: the fitted coding mode, or "legacy" for a design saved by
#   BayesTools 0.5.0 or earlier, which records none.
# - supplied: the mode of an explicit coding attribute of the recompiled
#   formula, which must give the fitted coding: the fitted mode itself, or,
#   for a legacy design, the stored codes (checked by the compiler, whose
#   refusal names 'context' and 'parameter').
# - logical_contrasts, random_logical_contrasts: the contrasts the stored
#   fixed design and each stored random block (named by block) recorded for
#   their logical predictors, with which they are rebuilt.
.bt_formula_rebuild_state <- function(formula, design, context){

  fitted_coding <- .bt_formula_design_coding(design)
  supplied <- if(!is.null(.bt_formula_coding_attribute(formula))) .bt_formula_coding_mode(formula)
  if(!identical(fitted_coding, "legacy") && !is.null(supplied) &&
     !identical(supplied, fitted_coding)){
    .bt_formula_coding_mismatch_stop(
      paste0(
        context, ": the formula has attr(formula, \"coding\") = \"", supplied,
        "\", but the fitted formula for '", design$parameter, "' uses the \"",
        fitted_coding, "\" coding."
      ),
      parameter = design$parameter
    )
  }
  random_effects <- .bt_formula_design_random_effects(design)
  random_logical_contrasts <- lapply(random_effects, function(random_term) random_term$contrasts)
  names(random_logical_contrasts) <- vapply(random_effects, function(random_term){
    block_name <- random_term$block_name
    if(is.character(block_name) && length(block_name) == 1L) block_name else ""
  }, character(1))

  list(
    coding                   = fitted_coding,
    supplied                 = supplied,
    context                  = context,
    parameter                = design$parameter,
    logical_contrasts        = design$contrasts,
    random_logical_contrasts = random_logical_contrasts
  )
}

# Routes that replace a stored design with one rebuilt from supplied inputs
# (JAGS_formula_draws() on draws that carry a design) keep the coefficients of
# the draws only when the rebuilt design has the stored columns, up to the
# order of the terms (the coefficients of the fixed terms are identified by
# name): every fixed column keeps its name, its coefficient (term and position
# in the term), and the coding of its variables (the effective codes of the
# coded variables, the contrasts the model matrix recorded, also for logical
# predictors, and the concrete contrast matrices and levels of the factors),
# and every random-effect block (matched by name) keeps its columns, in order,
# and their coding. Otherwise they refuse, so the coefficients are never
# reinterpreted. Only the designs are compared: the standardization of the
# predictors and the levels of the grouping factors come from the supplied
# inputs, which must be those the draws were fitted with.
.bt_formula_rebuilt_design_check <- function(stored, rebuilt, context){

  by_name <- function(x){
    if(is.null(names(x))) x else x[order(names(x), method = "radix")]
  }
  # the coefficient of each fixed column (its term and position in the term),
  # named by the column
  column_coefficients <- function(design){
    assign <- as.integer(design$assign)
    term <- as.character(design$model_terms)[assign + if(any(assign == 0L)) 1L else 0L]
    position <- stats::ave(seq_along(assign), assign, FUN = seq_along)
    by_name(stats::setNames(paste0(term, "[", position, "]"), design$raw_column_names))
  }
  coded_codes <- function(design){
    codes <- .bt_formula_design_coded_codes(design)
    codes[order(as.character(rownames(codes)), method = "radix"),
          order(as.character(colnames(codes)), method = "radix"), drop = FALSE]
  }
  blocks <- function(design){
    random_effects <- .bt_formula_design_random_effects(design)
    block_names <- vapply(random_effects, function(random_term){
      block_name <- random_term$block_name
      if(is.character(block_name) && length(block_name) == 1L) block_name else ""
    }, character(1))
    random_effects[order(block_names, method = "radix")]
  }
  same_block <- function(x, y){
    identical(x$block_name, y$block_name) &&
      identical(x$raw_column_names, y$raw_column_names) &&
      identical(by_name(x$contrasts), by_name(y$contrasts)) &&
      identical(by_name(x$contrast_matrices), by_name(y$contrast_matrices))
  }
  stored_random <- blocks(stored)
  rebuilt_random <- blocks(rebuilt)
  same <- identical(column_coefficients(stored), column_coefficients(rebuilt)) &&
    identical(coded_codes(stored), coded_codes(rebuilt)) &&
    identical(by_name(stored$contrasts), by_name(rebuilt$contrasts)) &&
    identical(by_name(stored$contrast_matrices), by_name(rebuilt$contrast_matrices)) &&
    identical(by_name(stored$xlevels), by_name(rebuilt$xlevels)) &&
    length(stored_random) == length(rebuilt_random) &&
    all(vapply(seq_along(stored_random), function(i){
      same_block(stored_random[[i]], rebuilt_random[[i]])
    }, logical(1)))
  if(!same){
    .bt_stop_refit_required(
      context, ": the formula inputs give the design of '", stored$parameter,
      "' other columns or another coding than the design the draws carry, so ",
      "the coefficients of the draws would be reinterpreted. Supply the formula, ",
      "data, and priors the draws were fitted with, or draws that carry no ",
      "design of '", stored$parameter, "'."
    )
  }

  invisible(TRUE)
}

.bt_formula_coding_mismatch_stop <- function(message, parameter){

  .bt_formula_transform_stop(
    paste0(message, " Remove the attribute to rebuild the fitted coding."),
    reason = "coding_mismatch", parameter = parameter
  )
}

# The declared codes of a formula: every variable by its contrast, except the
# factors of a term whose prior declares independent coding (factors whose
# shared contrast in 'data' is independent keep R's codes 'structural_codes',
# which give the same columns with R's names).
.bt_formula_declared_factor_codes <- function(structural_codes, data,
                                              predictors_type, model_terms,
                                              model_terms_type, prior_list){

  if(!is.matrix(structural_codes) || length(structural_codes) == 0L){
    return(structural_codes)
  }
  independent_factors <- names(predictors_type)[vapply(names(predictors_type), function(predictor){
    contrast <- attr(data[[predictor]], "contrasts", exact = TRUE)
    predictors_type[[predictor]] == "factor" &&
      is.character(contrast) && identical(contrast[[1L]], "contr.independent")
  }, logical(1))]

  .bt_formula_declared_codes(
    structural_codes,
    keep        = independent_factors,
    independent = .bt_declared_independent_cells(
      codes            = structural_codes,
      data             = data,
      predictors_type  = predictors_type,
      model_terms      = model_terms,
      model_terms_type = model_terms_type,
      prior_list       = prior_list
    )
  )
}

# Whether a prior is a point mass at zero in every component.
.bt_formula_prior_is_zero <- function(prior){

  if(is.prior.mixture(prior)){
    all(vapply(prior, .posterior_atoms_is_zero_point, logical(1)))
  }else{
    .posterior_atoms_is_zero_point(prior)
  }
}

# The notice of declared coding: a term that codes a factor by treatment
# contrasts while the formula has no term for it without that factor (the
# intercept, for the main effect) fixes the reference level's coefficient of
# that term at zero. 'has_intercept' is FALSE when the formula suppresses the
# intercept and the intercept prior is the structural zero.
.bt_formula_reference_zero_notice <- function(parameter, model_terms,
                                              model_terms_type, written_terms,
                                              has_intercept, prior_list, codes,
                                              data, factor_predictors){

  written_labels <- attr(written_terms, "term.labels")
  written_sets <- lapply(written_labels, function(label){
    sort(strsplit(label, ":", fixed = TRUE)[[1L]])
  })
  has_term <- function(components){
    if(length(components) == 0L){
      return(isTRUE(has_intercept))
    }
    target <- sort(components)
    any(vapply(written_sets, identical, logical(1), target))
  }

  cases <- list()
  for(model_term in model_terms[model_terms_type[model_terms] == "factor"]){
    prior <- prior_list[[model_term]]
    if(is.null(prior) || .bt_formula_prior_is_zero(prior)){
      next
    }
    components <- strsplit(model_term, ":", fixed = TRUE)[[1L]]
    for(factor_name in intersect(components, factor_predictors)){
      contrast <- attr(data[[factor_name]], "contrasts", exact = TRUE)
      treatment <- is.null(contrast) ||
        (is.character(contrast) && identical(contrast[[1L]], "contr.treatment"))
      if(!treatment || .bt_formula_codes_indicator(codes, factor_name, model_term)){
        next
      }
      remaining <- setdiff(components, factor_name)
      if(has_term(remaining)){
        next
      }
      cases[[length(cases) + 1L]] <- list(
        term = model_term,
        factor = factor_name,
        remaining = remaining,
        reference = levels(data[[factor_name]])[[1L]],
        remaining_factor = any(remaining %in% factor_predictors)
      )
    }
  }
  if(length(cases) == 0L){
    return(NULL)
  }

  sentences <- vapply(cases, function(case){
    if(length(case$remaining) == 0L){
      paste0(
        "'", case$term, "' is coded by treatment contrasts and the formula ",
        "has no intercept, so the reference level '", case$reference,
        "' is fixed at zero"
      )
    }else{
      remaining <- paste0(case$remaining, collapse = ":")
      paste0(
        "'", case$term, "' codes '", case$factor, "' by treatment contrasts ",
        "and the formula has no term '", remaining, "', so the '", remaining,
        "' coefficient", if(case$remaining_factor) "s", " of the reference level '",
        case$reference, "' ", if(case$remaining_factor) "are" else "is",
        " fixed at zero"
      )
    }
  }, character(1))
  terms <- unique(vapply(cases, `[[`, character(1), "term"))
  message <- paste0(
    "Formula for '", parameter, "': ", paste0(sentences, collapse = "; "),
    ". Use prior_factor(contrast = \"independent\") for ",
    paste0("'", terms, "'", collapse = " and "),
    " to obtain one coefficient per level, or R's coding via ",
    "attr(formula, \"coding\") <- \"R\"."
  )

  structure(
    class = c("BayesTools_formula_reference_zero", "BayesTools_formula_message",
              "message", "condition"),
    list(
      message = paste0(message, "\n"),
      call = NULL,
      parameter = parameter,
      terms = terms,
      predictors = unique(vapply(cases, `[[`, character(1), "factor"))
    )
  )
}

# Runs 'expr' without the declared-coding notice: BayesTools recompiles
# formulas of existing fits internally, and the user saw the notice when the
# formula was first compiled.
.bt_without_formula_notice <- function(expr){

  withCallingHandlers(
    expr,
    BayesTools_formula_reference_zero = function(condition){
      invokeRestart("muffleMessage")
    }
  )
}
