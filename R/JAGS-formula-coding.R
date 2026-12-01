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
#
# A random-coefficient block (id(), diag(), us()) takes the coding mode of the
# formula it is written in and codes each factor by its block contrast in all
# its terms (no per-term exception; one coefficient per level comes from an
# independent block contrast). Its stored codes ('factor_codes' of the random
# term) are applied by .bt_random_effect_design_matrix(), the one builder of
# block designs (fitting, memory preflight, the term cell grid, prediction and
# marginal covariance, unscaling, bridge sampling). The index of a structured
# block (cs(), hcs(), ar1(), har(), car()) is owned by its structure and has
# no codes.

.bt_formula_coding_modes <- c("declared", "R")

# The coding mode of a formula (or of a random_effects_formula() object).
.bt_formula_coding_mode <- function(formula){

  coding <- attr(formula, "coding", exact = TRUE)
  if(is.null(coding) && inherits(formula, "BayesTools_random_effects")){
    coding <- attr(formula$formula, "coding", exact = TRUE)
  }
  if(is.null(coding)){
    return("declared")
  }
  if(!is.character(coding) || length(coding) != 1L || is.na(coding) ||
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
# the model frame's terms with the stored codes. Random-coefficient block
# designs are built with it too (.bt_random_effect_design_matrix(); 'label'
# names their terms in the refusal).
.bt_fixed_model_matrix <- function(model_frame, codes, data = model_frame,
                                   label = "the fixed-effect terms"){

  formula_terms <- attr(model_frame, "terms")
  if(!is.null(codes)){
    factors <- attr(formula_terms, "factors")
    if(length(factors) == 0L && length(codes) == 0L){
      codes <- factors
    }else if(!.bt_formula_codes_match_terms(codes, factors)){
      .bt_stop_refit_required(
        "The stored coding of ", label, " does not match the formula. ",
        "Refit the model with this version of BayesTools."
      )
    }
    attr(formula_terms, "factors") <- codes
    attr(model_frame, "terms") <- formula_terms
  }

  .bt_model_matrix(model_frame, formula = formula_terms, data = data)
}

# Whether codes have the shape of the terms "factors" attribute 'factors': the
# same variables and terms, nonzero exactly where 'factors' is.
.bt_formula_codes_match_terms <- function(codes, factors){

  if(length(factors) == 0L || !is.matrix(factors)){
    return(length(codes) == 0L)
  }
  is.matrix(codes) && identical(dimnames(codes), dimnames(factors)) &&
    identical(codes > 0L, factors > 0L)
}

# The codes of the terms of a random-coefficient block ('block_terms', the
# terms of its written formula; 'data' carries the resolved block contrasts).
# R coding: the codes stats::model.matrix() uses for the written block formula.
# Declared coding: every variable by its contrast; a factor whose block
# contrast is independent keeps the codes of the formula with its intercept,
# which give the same columns with R's names (those BayesTools 0.5.0 stored).
# 'fitted' are the stored codes of the block when BayesTools recompiles a
# formula for an existing fit: they are used when they match the block terms
# (designs saved by BayesTools 0.5.0 are reproduced this way).
.bt_random_block_codes <- function(block_terms, data, predictors_type, coding,
                                   fitted = NULL){

  structural <- attr(block_terms, "factors")
  if(is.matrix(structural)){
    storage.mode(structural) <- "integer"
  }
  if(!is.null(fitted) && .bt_formula_codes_match_terms(fitted, structural)){
    return(if(length(structural) == 0L) structural else fitted)
  }
  if(!is.matrix(structural) || length(structural) == 0L){
    return(structural)
  }
  coded_variables <- .bt_formula_coded_variables(rownames(structural), predictors_type, data)
  if(identical(coding, "R")){
    return(.bt_formula_R_codes(block_terms, coded_variables))
  }
  independent <- coded_variables[vapply(coded_variables, function(variable){
    contrast <- attr(data[[variable]], "contrasts", exact = TRUE)
    is.character(contrast) && identical(contrast[[1L]], "contr.independent")
  }, logical(1))]

  .bt_formula_declared_codes(structural, keep = independent)
}

# The stored codes of a compiled random-coefficient block. A block compiled by
# BayesTools 0.5.0 (or before random blocks took the coding mode) has none: its
# design was built with R's codes of the block formula with its intercept added
# back, so it is read that way.
.bt_random_term_factor_codes <- function(random_term){

  codes <- random_term$factor_codes
  if(is.null(codes) && inherits(random_term$term_formula, "formula")){
    codes <- attr(stats::terms(formula_add_intercept(random_term$term_formula)), "factors")
    if(is.matrix(codes)){
      storage.mode(codes) <- "integer"
    }
  }

  codes
}

# The stored codes of the random-coefficient blocks of a formula design, by
# block name (structured blocks own their index and have none).
.bt_formula_design_random_codes <- function(design){

  codes <- list()
  for(random_term in .bt_formula_design_random_effects(design)){
    structure <- tryCatch(.bt_random_effect_structure(random_term), error = function(error) NULL)
    if(is.null(structure) || structure %in% c("cs", "hcs", "ar1", "car", "har") ||
       !is.character(random_term$block_name) || length(random_term$block_name) != 1L){
      next
    }
    codes[random_term$block_name] <- list(.bt_random_term_factor_codes(random_term))
  }

  codes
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

# The coding mode of a formula design. A design saved by BayesTools 0.5.0 or
# earlier has no mode: it was built with R's rule for lower-order terms and
# the declared rule for the intercept. Without a factor coded by level
# indicators it is a declared design; otherwise it reproduces R's coding of a
# formula with an intercept. (Such a design does not record whether the
# written formula had no intercept; its stored codes reproduce it either way.)
.bt_formula_design_coding <- function(design){

  coding <- design$coding
  if(!is.null(coding)){
    return(coding)
  }
  if(any(.bt_formula_design_coded_codes(design) == 2L)){
    "R"
  }else{
    "declared"
  }
}

# The stored codes of the variables that a design codes like factors (factor
# and unstandardized logical predictors); the codes of numeric variables do
# not affect the design (R's codes, which designs saved by BayesTools 0.5.0 or
# earlier store, may mark them 2).
.bt_formula_design_coded_codes <- function(design){

  codes <- .bt_formula_design_factor_codes(design)
  if(!is.matrix(codes) || length(codes) == 0L){
    return(matrix(integer(), 0L, 0L))
  }
  predictor_types <- design$predictor_types
  coded <- rownames(codes)[vapply(rownames(codes), function(variable){
    identical(unname(predictor_types[variable]), "factor") ||
      is.logical(design$model_frame[[variable]])
  }, logical(1))]

  codes[coded, , drop = FALSE]
}

# A formula recompiled for an existing fit takes the fitted coding mode; an
# explicit attribute that disagrees with it is refused. Its random-coefficient
# blocks take their fitted codes (the internal attribute
# "random_factor_codes", read by JAGS_formula()), which reproduce the designs
# of blocks saved without codes.
.bt_formula_with_fitted_coding <- function(formula, design, context){

  fitted_coding <- .bt_formula_design_coding(design)
  supplied <- attr(formula, "coding", exact = TRUE)
  if(!is.null(supplied) && !identical(.bt_formula_coding_mode(formula), fitted_coding)){
    .bt_formula_transform_stop(
      paste0(
        context, ": the formula has attr(formula, \"coding\") = \"", supplied,
        "\", but the fitted formula for '", design$parameter, "' uses the \"",
        fitted_coding, "\" coding."
      ),
      reason = "coding_mismatch", parameter = design$parameter
    )
  }
  attr(formula, "coding") <- fitted_coding
  random_codes <- .bt_formula_design_random_codes(design)
  if(length(random_codes) > 0L){
    attr(formula, "random_factor_codes") <- random_codes
  }

  formula
}

# Whether a prior is a point mass at zero in every component.
.bt_formula_prior_is_zero <- function(prior){

  if(is.prior.mixture(prior)){
    all(vapply(prior, .posterior_atoms_is_zero_point, logical(1)))
  }else{
    .posterior_atoms_is_zero_point(prior)
  }
}

# The cases of the notice of declared coding: a term that codes a factor by
# treatment contrasts while the formula (or the random-coefficient block
# 'block') has no term for it without that factor (the intercept, for the main
# effect) fixes the reference level's coefficient of that term at zero (has no
# random effect in that direction). 'has_intercept' is FALSE when the formula
# suppresses the intercept and the intercept prior is the structural zero, or
# when the block has no intercept. 'is_zero' tells whether the prior of a term
# (its SD prior, in a block) is a point mass at zero, which has no such case.
.bt_formula_reference_zero_cases <- function(model_terms, model_terms_type,
                                             written_terms, has_intercept,
                                             is_zero, codes, data,
                                             factor_predictors, block = NULL){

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
    if(isTRUE(is_zero(model_term))){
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
        remaining_factor = any(remaining %in% factor_predictors),
        block = block
      )
    }
  }

  cases
}

# The notice of declared coding: one message per formula listing the cases of
# its fixed-effect terms and of its random-coefficient blocks
# (.bt_formula_reference_zero_cases()); NULL without a case.
.bt_formula_reference_zero_notice <- function(parameter, cases){

  if(length(cases) == 0L){
    return(NULL)
  }

  sentences <- vapply(cases, function(case){
    random <- !is.null(case$block)
    holder <- if(random) "the block" else "the formula"
    zero <- if(random) "has no random effect" else "is fixed at zero"
    sentence <- if(length(case$remaining) == 0L){
      paste0(
        "'", case$term, "' is coded by treatment contrasts and ", holder,
        " has no intercept, so the reference level '", case$reference,
        "' ", zero
      )
    }else{
      remaining <- paste0(case$remaining, collapse = ":")
      paste0(
        "'", case$term, "' codes '", case$factor, "' by treatment contrasts ",
        "and ", holder, " has no term '", remaining, "', so the '", remaining,
        "' coefficient", if(case$remaining_factor) "s", " of the reference level '",
        case$reference, "' ",
        if(random){
          if(case$remaining_factor) "have no random effect" else zero
        }else{
          paste0(if(case$remaining_factor) "are" else "is", " fixed at zero")
        }
      )
    }
    if(random) paste0("in random-effect block '", case$block, "', ", sentence) else sentence
  }, character(1))

  fixed_cases <- cases[vapply(cases, function(case) is.null(case$block), logical(1))]
  random_cases <- cases[vapply(cases, function(case) !is.null(case$block), logical(1))]
  terms <- unique(vapply(fixed_cases, `[[`, character(1), "term"))
  blocks <- unique(vapply(random_cases, `[[`, character(1), "block"))
  remedies <- character()
  if(length(terms) > 0L){
    remedies <- c(remedies, paste0(
      "prior_factor(contrast = \"independent\") for ",
      paste0("'", terms, "'", collapse = " and "),
      " to obtain one coefficient per level"
    ))
  }
  if(length(blocks) > 0L){
    remedies <- c(remedies, paste0(
      paste0(vapply(blocks, function(block){
        block_factors <- unique(vapply(random_cases[vapply(random_cases, function(case){
          identical(case$block, block)
        }, logical(1))], `[[`, character(1), "factor"))
        paste0(
          "random_block(contrasts = c(",
          paste0(block_factors, " = \"independent\"", collapse = ", "),
          ")) for block '", block, "'"
        )
      }, character(1)), collapse = " and "),
      " to obtain one random coefficient per level"
    ))
  }
  message <- paste0(
    "Formula for '", parameter, "': ", paste0(sentences, collapse = "; "),
    ". Use ", paste0(remedies, collapse = ", "), ", or R's coding via ",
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
      predictors = unique(vapply(cases, `[[`, character(1), "factor")),
      blocks = blocks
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
