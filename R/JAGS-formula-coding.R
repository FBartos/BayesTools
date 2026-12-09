# Coding of the fixed-effect terms and random-coefficient blocks of a formula.
#
# A formula has a coding mode, read from attr(formula, "coding"):
# "declared" (the default) or "R". The design of the fixed-effect terms and of
# each random-coefficient block is built by stats::model.matrix() from a terms
# object whose "factors" attribute holds the coding of each variable in each
# term (1 = by the factor's contrast, 2 = by level indicators); the formula
# design stores these codes ('factor_codes', and those of each block) and the
# mode ('coding'), and every route that builds a design (fitting, the term cell
# grid, prediction, marginal means, selected-term replay, bridge sampling,
# unscaling) goes through .bt_coded_model_matrix() with the stored codes.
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

# The one builder of coded design matrices, of the fixed-effect terms and (via
# .bt_random_effect_design_matrix()) of random-coefficient blocks:
# stats::model.matrix() of the model frame's terms with the stored codes (and,
# for a stored design, the contrasts it recorded for its logical predictors;
# see .bt_model_matrix()). 'label' names the terms in the refusal.
.bt_coded_model_matrix <- function(model_frame, codes, data = model_frame,
                                   logical_contrasts = NULL,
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

  .bt_model_matrix(model_frame, formula = formula_terms, data = data,
                   logical_contrasts = logical_contrasts)
}

# A model matrix without its intercept column, keeping the "assign" and
# "contrasts" attributes. A random-coefficient block without an intercept
# (.bt_random_effect_design_matrix()) and the own columns of a fixed formula
# without one (.bt_formula_unscale_own_spec()) are built with the intercept
# and then without its column, so that stats::model.matrix() does not recode
# the first factor of a formula without an intercept by level indicators.
.bt_model_matrix_without_intercept <- function(model_matrix){

  intercept_column <- which(colnames(model_matrix) == "(Intercept)")
  if(length(intercept_column) != 1L){
    return(model_matrix)
  }
  assign    <- attr(model_matrix, "assign")
  contrasts <- attr(model_matrix, "contrasts", exact = TRUE)
  model_matrix <- model_matrix[, -intercept_column, drop = FALSE]
  attr(model_matrix, "assign") <- assign[-intercept_column]
  attr(model_matrix, "contrasts") <- contrasts

  model_matrix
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
# Only factors follow the coding mode:
# - R coding: the codes stats::model.matrix() uses for the written block
#   formula.
# - Declared coding: every factor by its contrast; a factor whose block
#   contrast is independent keeps the codes of the formula with its intercept,
#   which give the same columns with R's names (those BayesTools 0.5.0 stored).
# - Legacy coding (the rebuild of a design saved by BayesTools 0.5.0): R's
#   codes of the block formula with its intercept added back.
# An unstandardized logical predictor keeps those codes of BayesTools 0.5.0 in
# every mode (`(flag:x | id)` has the columns `flagFALSE:x` and `flagTRUE:x`).
# 'fitted' are the stored codes of the block when BayesTools recompiles a
# formula for an existing fit (the rebuild state, .bt_formula_rebuild_state()):
# they are used when they match the block terms (designs saved by BayesTools
# 0.5.0 are reproduced this way).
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
  if(identical(coding, "legacy")){
    return(structural)
  }
  coded_variables <- .bt_formula_coded_variables(rownames(structural), predictors_type, data)
  logicals <- coded_variables[vapply(coded_variables, function(variable){
    is.logical(data[[variable]])
  }, logical(1))]
  if(identical(coding, "R")){
    codes <- .bt_formula_R_codes(block_terms, coded_variables)
    codes[logicals, ] <- structural[logicals, , drop = FALSE]
    return(codes)
  }
  independent <- coded_variables[vapply(coded_variables, function(variable){
    contrast <- attr(data[[variable]], "contrasts", exact = TRUE)
    is.character(contrast) && identical(contrast[[1L]], "contr.independent")
  }, logical(1))]

  .bt_formula_declared_codes(structural, keep = c(independent, logicals))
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
# - random_factor_codes: the codes of each stored random-coefficient block
#   (named by block; .bt_formula_design_random_codes()), with which its design
#   is rebuilt, also for a block saved without codes.
# - random_sd_multipliers: whether the stored random-effect blocks apply the
#   'multiply_by' multipliers of their SD priors
#   (.bt_formula_design_random_sd_multipliers()); a design saved without them
#   (BayesTools 0.5.0, which ignored them) is rebuilt without them.
# - no_intercept: whether the stored design records a formula without an
#   intercept (see .JAGS_formula_design_object()); a design saved without the
#   record is rebuilt without it.
# - random_default_parameterizations: the sampled parameterization (resolution
#   and reason) that the top-level mean-centering default of prior_random()
#   gave each stored block (named by block;
#   .bt_random_effect_default_resolution()), which the rebuild replays for a
#   block that the supplied prior_random() also leaves to that default
#   (.JAGS_random_effect_formula()).
# - random_compile_modes: the compile mode ("sampled" or "marginalized") of
#   each stored block (named by block), which the rebuild must keep
#   (.bt_formula_rebuild_compile_modes_check()).
# - random_latent_layouts: the latent layout (dense or group-local, with its
#   cells) of each stored sampled structured block (named by block;
#   .bt_random_effect_stored_latent_layout()), which the rebuild keeps or
#   refuses (.bt_random_effect_rebuild_group_local()): the stored latents mean
#   their effects only under it.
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
  random_default_parameterizations <- lapply(random_effects, .bt_random_effect_default_resolution)
  names(random_default_parameterizations) <- names(random_logical_contrasts)
  random_default_parameterizations <- Filter(Negate(is.null), random_default_parameterizations)
  random_latent_layouts <- lapply(random_effects, .bt_random_effect_stored_latent_layout)
  names(random_latent_layouts) <- names(random_logical_contrasts)
  random_latent_layouts <- Filter(Negate(is.null), random_latent_layouts)

  list(
    coding                   = fitted_coding,
    supplied                 = supplied,
    context                  = context,
    parameter                = design$parameter,
    logical_contrasts        = design$contrasts,
    random_logical_contrasts = random_logical_contrasts,
    random_factor_codes      = .bt_formula_design_random_codes(design),
    random_sd_multipliers    = .bt_formula_design_random_sd_multipliers(design),
    no_intercept             = isTRUE(design$no_intercept),
    random_default_parameterizations = random_default_parameterizations,
    random_compile_modes     = .bt_random_effects_compile_modes_from_terms(random_effects),
    R2_dilution_multipliers  = .bt_R2_dilution_recorded_multipliers(design$prior_list),
    random_latent_layouts    = random_latent_layouts
  )
}

# Refuses a rebuild against a stored design (the rebuild state 'rebuild')
# whose supplied compilation ('modes': the resolved compile mode of each
# block, named by block) samples a block that the stored design marginalized,
# or the reverse, before any block is compiled, with the refusal the bridge
# gives a difference in compile metadata
# (.bt_JAGS_bridge_validate_formula_random_design()); other differences of
# the blocks are left to the routes' comparisons of the rebuilt design. A
# state without stored modes (such as the internal 0.5.0 compilation) has
# none to keep.
.bt_formula_rebuild_compile_modes_check <- function(rebuild, modes){

  stored <- rebuild$random_compile_modes
  shared <- intersect(names(stored), names(modes))
  if(any(stored[shared] != modes[shared])){
    .bt_JAGS_bridge_random_design_mismatch(rebuild$parameter, "random-effect compile metadata differ",
                                           context = rebuild$context)
  }

  invisible(TRUE)
}

# Whether the random-effect blocks of a stored formula design apply the
# 'multiply_by' multipliers of their SD priors: every block compiled by this
# version records its per-column multipliers ('sd_multiply_by', also when it
# has none); a block saved without the record (BayesTools 0.5.0, and the fits
# #131 rebuilt) ignored them. A design without random-effect blocks has no
# such fit to reproduce.
.bt_formula_design_random_sd_multipliers <- function(design){

  random_effects <- .bt_formula_design_random_effects(design)
  all(vapply(random_effects, function(random_term){
    "sd_multiply_by" %in% names(random_term)
  }, logical(1)))
}

# Whether a formula compiled with the rebuild state 'rebuild' (NULL for a new
# compilation) applies, and therefore checks, the multipliers of its
# random-effect SD priors (a state without the record rebuilds a design saved
# without them).
.bt_formula_rebuild_applies_random_multipliers <- function(rebuild){

  is.null(rebuild) || isTRUE(rebuild$random_sd_multipliers)
}

# Routes that replace a stored design with one rebuilt from supplied inputs
# (JAGS_formula_draws() on draws that carry a design) keep the coefficients of
# the draws only when the rebuilt design has the stored columns, up to the
# order of the terms (the coefficients of the fixed terms are identified by
# name): every fixed column keeps its name, its coefficient (term and position
# in the term), and the coding of its variables (the effective codes of the
# coded variables, the contrasts the model matrix recorded, also for logical
# predictors, and the concrete contrast matrices and levels of the factors),
# and every random-effect block (matched by name) keeps its
# columns, in order, their coding, its group levels in their order, and its
# covariance structure
# (the compiler keeps its latent layout, .bt_random_effect_rebuild_group_local());
# otherwise they refuse with BayesTools_refit_required. The expression() terms
# of the supplied 'formula'
# must be the stored ones by the rule of bridge sampling
# (.bt_formula_expression_terms_match(): the same text or tokens with the same
# constants as JAGS reads them, or for a design saved before the record of the rendering, the
# deparse() text the fit used); other terms are a supplied formula that is not
# the fitted one, refused as bridge sampling refuses it
# (.bt_stop_formula_input_mismatch()).
# The caller compares the standardization of the predictors, the budgets
# (.bt_formula_rebuilt_R2_budget_check()) and the multipliers, scalars and
# fixed values as resolved (.bt_formula_rebuilt_scalar_check()).
.bt_formula_rebuilt_design_check <- function(stored, rebuilt, context, formula = NULL){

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
      identical(.bt_random_effect_comparable_column_names(x, x$raw_column_names),
                .bt_random_effect_comparable_column_names(y, y$raw_column_names)) &&
      identical(by_name(x$contrasts), by_name(y$contrasts)) &&
      identical(by_name(.bt_random_effect_comparable_contrast_matrices(x)),
                by_name(.bt_random_effect_comparable_contrast_matrices(y)))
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
  # (designless draws are evaluated under the supplied inputs unchecked, so
  # the refusals name only the inputs the draws were fitted with)
  if(!same){
    .bt_stop_refit_required(
      context, ": the formula inputs give the design of '", stored$parameter,
      "' other columns or another coding than the design the draws carry, so ",
      "the coefficients of the draws would be reinterpreted. Supply the formula, ",
      "data, and priors the draws were fitted with."
    )
  }
  structure <- function(random_term){
    tryCatch(.bt_random_effect_structure(random_term), error = function(error) NULL)
  }
  # the data rows, by the values of the variables both data sets hold (as
  # text: a grouping factor read back as integers holds the same values), and
  # by the row names of 'y' when they are those of 'x' in another order (rows
  # that agree in every shared column are told apart only by them; other row
  # names, also automatic ones, carry no information)
  same_rows <- function(x, y){
    values <- function(data) lapply(data[intersect(names(x), names(y))], function(column){
      as.character(if(is.numeric(column) || is.logical(column)) as.double(column) else column)
    })
    reordered <- .row_names_info(y) > 0L && !identical(row.names(x), row.names(y)) &&
      setequal(row.names(x), row.names(y))
    nrow(x) == nrow(y) && identical(values(x), values(y)) && !reordered
  }
  properties <- c(grouping = "another grouping variable", group_levels = "other group levels or another order of them",
                  sd_source = "other SD sources",
                  correlation = "other correlation settings (such as a fixed correlation)",
                  group_kernel = "another known covariance of its groups")
  for(i in seq_along(stored_random)){
    # the structure decides what the latents of a structured block mean (an
    # AR(1) and a CS block of the same index have the same columns and SD and
    # correlation parameters); the structures of other blocks are told apart
    # by their columns, SDs, and correlations (a one-column diag(), us(), or
    # id() block is one block)
    structures <- c(structure(stored_random[[i]]), structure(rebuilt_random[[i]]))
    if(any(structures %in% c("cs", "hcs", "ar1", "har", "car")) &&
       !identical(structure(stored_random[[i]]), structure(rebuilt_random[[i]]))){
      .bt_stop_refit_required(
        context, ": the formula inputs give random-effect block '", stored_random[[i]]$block_name,
        "' of '", stored$parameter, "' the covariance structure '", structure(rebuilt_random[[i]]),
        "', but the draws were sampled with '", structure(stored_random[[i]]), "', so its random ",
        "effects would be read as other effects. Supply the formula the draws were fitted with."
      )
    }
    # the comparisons of bridge sampling, on what the draws mean
    # (.bt_random_effect_rebuilt_block_differs())
    for(property in names(properties)){
      if(.bt_random_effect_rebuilt_block_differs(stored_random[[i]], rebuilt_random[[i]], property,
                                                 rebuild = TRUE)){
        .bt_stop_refit_required(
          context, ": the formula inputs give random-effect block '", stored_random[[i]]$block_name,
          "' of '", stored$parameter, "' ", properties[[property]], " than the design the draws ",
          "carry, so its random effects would be read as other effects. Supply the formula ",
          "inputs the draws were fitted with."
        )
      }
    }
    # a block that reads the SD of each fitted row from the draws (a
    # row-shaped source without values, 'source[i]') needs the fitted rows in
    # their order
    block <- rebuilt_random[[i]]
    if(.bt_random_effect_has_row_indexed_external_sd(block) &&
       !.bt_parameter_source_has_values(.bt_random_effect_row_indexed_source(block)$source) &&
       is.data.frame(stored$source_data) && !same_rows(stored$source_data, rebuilt$source_data)){
      .bt_stop_refit_required(
        context, ": random-effect block '", block$block_name, "' of '", stored$parameter,
        "' reads the SD of each fitted row from the draws (row source '",
        .bt_random_effect_external_sd_source_label(block), "'), but the supplied data are not ",
        "the fitted rows in their order, so its rows would read the SDs of other rows. Supply ",
        "the data the draws were fitted with; to evaluate other rows (reordered, or a subset), ",
        "pass them as 'data' with their 'fitted_rows' to JAGS_evaluate_formula() or ",
        "JAGS_predict_formula() with the draws and their formula design."
      )
    }
  }
  if(!.bt_formula_expression_terms_match(stored, rebuilt$transformed_terms, formula)){
    .bt_stop_formula_input_mismatch(
      paste0("literal expression() terms differ for parameter '", stored$parameter, "'"),
      context = context
    )
  }

  invisible(TRUE)
}

# The same routes keep the draws of a design with prior_R2() budgets only when
# the rebuilt budgets bind the coordinates of the draws as the fitted ones and
# took the same constants from the data rows (per budget: owned terms by
# .bt_R2_term_key() with their units, owned blocks, the positional order of
# units, children and gates, a spike, the source, a point fixed share, and
# the metric, second moments and log_D at 1e-8; the contract,
# jags-formula.md, lists the rules); otherwise they refuse with
# BayesTools_refit_required. The rest of a budget is not compared: the
# rebuilt design carries the fitted records
# (.bt_formula_rebuild_fitted_budgets()), and its 'sigma' is compared with
# the other multipliers (.bt_formula_rebuilt_scalar_check()).
.bt_formula_rebuilt_R2_budget_check <- function(stored, rebuilt, context){

  key <- function(labels) if(length(labels)) .bt_R2_term_key(labels) else character()
  sorted <- function(x) if(is.null(names(x))) x else x[order(names(x), method = "radix")]
  budgets <- function(design){
    priors <- design$prior_list
    owned <- Filter(function(random_term) !is.null(random_term$sd_binding$R2),
                    .bt_formula_design_random_effects(design))
    records <- .bt_R2_budget_records(priors)
    names(records) <- vapply(records, `[[`, character(1), "name")
    lapply(records, function(record){
      blocks <- Filter(function(random_term) identical(random_term$sd_binding$R2$budget, record$name), owned)
      units <- if(!is.null(record$core$unit_term)) key(record$core$unit_term) else{
        positions <- character(record$n_units)
        for(unit in c(record$terms, record$random_units)) positions[unit$units] <- key(unit$key)
        positions
      }
      children <- Filter(function(unit) length(unit$children) > 1L, record$random$records)
      shares <- Filter(function(prior){
        attribute <- attr(prior, "R2_budget", exact = TRUE)
        identical(attribute$name, record$name) && identical(attribute$role, "fixed_share")
      }, priors)
      list(
        terms    = sorted(stats::setNames(lengths(lapply(record$terms, `[[`, "units")),
                                          key(vapply(record$terms, `[[`, character(1), "key")))),
        blocks   = sort(vapply(blocks, `[[`, character(1), "block_name"), method = "radix"),
        units    = if(isTRUE(record$n_units > 1L)) units,
        children = stats::setNames(lapply(children, function(unit) vapply(unit$children, function(child) paste(child$block, child$key), "")),
                                   key(vapply(children, `[[`, character(1), "key"))),
        gates    = if(!is.null(record$core$gates)) list(key(record$core$gates$gated), !is.null(record$core$gates$spike)),
        source   = c(record$source$kind, if(identical(record$source$kind, "parameter")) record$source$name),
        shares   = sorted(stats::setNames(lapply(shares, function(prior){
          if(is.prior.point(prior)) as.double(prior$parameters[["location"]]) else NA_real_
        }), key(vapply(shares, function(prior) attr(prior, "R2_budget", exact = TRUE)$term, character(1))))),
        metric   = stats::setNames(lapply(record$terms, function(term) priors[[term$parameter]]$metric),
                                   key(vapply(record$terms, `[[`, character(1), "key"))),
        moments  = stats::setNames(lapply(blocks, function(random_term) sorted(random_term$sd_binding$R2$second_moments)),
                                   vapply(blocks, `[[`, character(1), "block_name")),
        log_D    = record$core$gates$dilution$log_D
      )
    })
  }
  # (numbers within 1e-8 of 'scale', by default relatively; the nonfinite ones
  # exactly)
  same <- function(x, y, scale = pmax(abs(x), abs(y))){
    x <- as.double(x)
    y <- as.double(y)
    finite <- is.finite(x) & is.finite(y)
    length(x) == length(y) && identical(x[!finite], y[!finite]) &&
      all(abs(x - y)[finite] <= 1e-8 * rep_len(scale, length(x))[finite])
  }
  same_metric <- function(x, y){
    scales_x <- sqrt(diag(as.matrix(x)))
    scales_y <- sqrt(diag(as.matrix(y)))
    identical(dim(x), dim(y)) && same(scales_x, scales_y) &&
      same(x / outer(scales_x, scales_x), y / outer(scales_y, scales_y), 1)
  }
  fitted <- budgets(stored)
  supplied <- budgets(rebuilt)
  for(name in union(names(fitted), names(supplied))){
    x <- fitted[[name]]
    y <- supplied[[name]]
    what <- if(is.null(x) || is.null(y) || !identical(x[c("terms", "blocks", "units", "children")],
                                                       y[c("terms", "blocks", "units", "children")])){
      "its terms or their order"
    }else if(!identical(x$gates, y$gates)){
      "its gates"
    }else if(!identical(x$source, y$source)){
      "its total"
    }else if(!identical(names(x$shares), names(y$shares)) ||
             !all(mapply(function(a, b) (is.na(a) && is.na(b)) || same(a, b), x$shares, y$shares))){
      "its fixed share"
    }else if(!all(mapply(same_metric, x$metric, y$metric[names(x$metric)])) ||
             !all(mapply(function(a, b) identical(names(a), names(b)) && same(a, b), x$moments, y$moments[names(x$moments)])) ||
             (length(x$log_D) && length(y$log_D) && !same(x$log_D, y$log_D, 1))){
      "the constants from the data rows and their weights"
    }
    if(!is.null(what)){
      .bt_formula_rebuilt_R2_stop(context, name, stored$parameter, what)
    }
  }

  invisible(TRUE)
}

.bt_formula_rebuilt_R2_stop <- function(context, budget, parameter, what){

  .bt_stop_refit_required(
    context, ": the supplied formula, data, weights, or priors change the R-squared budget '", budget,
    "' of '", parameter, "' that the draws were fitted with (", what, "), so the draws would be ",
    "reinterpreted. Supply the formula, data, weights and priors the draws were fitted with."
  )
}

# The same routes keep the draws only when the rebuilt design gives each
# multiplier and fixed value of the fitted design its fitted value as
# resolved (the closed list of the contract, jags-formula.md); otherwise they
# refuse with BayesTools_refit_required. A multiplier resolves to 1, a
# number, the text of an expression or indexed node, a scalar (fitted:
# 'constants' or a point of 'model_priors'; supplied: 'model_data', a point
# of 'prior_list', else the fitted one) or a parameter name; a fitted name
# that is neither is compared as written. A point value (of a coefficient
# outside the budgets, or of an SD) is a number, an expression of numbers and
# model-data scalars, or "sampled"; a point of other parameters is the
# caller's.
.bt_formula_rebuilt_scalar_check <- function(stored, rebuilt, constants, model_data, prior_list,
                                             model_priors, draw_names, context){

  parameter <- stored$parameter
  point <- .bt_formula_numeric_point
  fitted_value <- function(name){
    prior <- model_priors[[name]]
    if(name %in% names(constants)) constants[[name]] else if(!is.null(point(prior))) point(prior) else
      if(name %in% draw_names || (is.prior(prior) && !is.prior.point(prior))) name
  }
  supplied_value <- function(name){
    data <- model_data[[name]]
    if(is.numeric(data) && length(data) == 1L && is.null(dim(data)) && is.finite(data)) as.double(data) else
      if(!is.null(point(prior_list[[name]]))) point(prior_list[[name]]) else
        if(name %in% names(constants)) constants[[name]] else name
  }
  # (an expression by its parsed form, so "2*k" is "2 * k")
  effective <- function(multiply_by, resolve){
    value <- .bt_formula_multiplier_value(multiply_by)
    if(is.null(value)) 1 else if(is.numeric(value)) as.double(unname(value)) else
      if(.bt_formula_multiplier_is_expression(value)) c(expression = tryCatch(
        paste(deparse(str2lang(value)), collapse = " "), error = function(error) value)) else
        if(grepl("[", value, fixed = TRUE)) c(node = value) else resolve(value)
  }
  # (an expression of numbers and of the scalars of 'data': the fitted
  # owner's replay data, or the supplied model_data)
  fixed_value <- function(prior, data){
    if(!is.prior.point(prior)) return("sampled")
    location <- prior$parameters[["location"]]
    if(is.expression(location) && length(location) == 1L){
      symbols <- .bt_formula_expression_symbols(location[[1L]])
      scalars <- Filter(function(value) (is.numeric(value) || is.logical(value)) && length(value) == 1L && is.finite(value),
                        data[intersect(symbols, names(data))])
      location <- if(all(symbols %in% names(scalars))) tryCatch(eval(location[[1L]], scalars, baseenv()),
                                                               error = function(error) NULL)
    }
    if(is.numeric(location) && all(is.finite(location))) as.double(location)
  }
  differs <- function(x, y) !is.null(x) && !is.null(y) && !(if(is.numeric(x) && is.numeric(y))
    length(x) == length(y) && all(abs(x - y) <= 1e-8 * pmax(abs(x), abs(y))) else identical(x, y))
  text <- function(value) if(is.numeric(value)) deparse(value) else
    paste0(if(is.null(names(value))) "parameter" else names(value), " '", value, "'")
  refuse <- function(...) .bt_stop_refit_required(context, ": the supplied ", ...)
  # the slots: the coefficient priors (outside the budget entries) and the
  # SDs of the blocks, by the name of the block and their position
  slots <- function(design){
    priors <- design$prior_list[!grepl("__xREx__", names(design$prior_list), fixed = TRUE)]
    priors <- Filter(function(prior) is.prior.R2(prior) || is.null(attr(prior, "R2_budget", exact = TRUE)), priors)
    out <- lapply(priors, function(prior) list(multiply_by = attr(prior, "multiply_by", exact = TRUE), prior = prior))
    for(block in .bt_formula_design_random_effects(design)) for(column in seq_along(block$sd_parameter_names)){
      out[[paste0(block$block_name, "[", column, "]")]] <- list(block = block, sd = block$sd_parameter_names[[column]],
        multiply_by = if(column <= length(block$sd_multiply_by)) block$sd_multiply_by[[column]])
    }
    out
  }
  fitted_slots <- slots(stored)
  supplied_slots <- slots(rebuilt)
  for(name in intersect(names(fitted_slots), names(supplied_slots))){
    slot <- fitted_slots[[name]]
    block <- slot$block
    fitted <- effective(slot$multiply_by, fitted_value)
    supplied <- effective(supplied_slots[[name]]$multiply_by, supplied_value)
    if(is.null(fitted)){
      fitted <- .bt_formula_multiplier_value(slot$multiply_by)
      supplied <- .bt_formula_multiplier_value(supplied_slots[[name]]$multiply_by)
      if(is.null(supplied)) supplied <- 1
    }
    if(differs(fitted, supplied)){
      scalar <- .bt_formula_multiplier_value(slot$multiply_by)
      if(is.numeric(fitted) && is.numeric(supplied) && is.character(scalar) &&
         identical(scalar, .bt_formula_multiplier_value(supplied_slots[[name]]$multiply_by))){
        refuse("model_data or priors give the scalar '", scalar, "' that multiplies ",
               if(is.null(block)) "terms" else "the random-effect SDs", " of '", parameter, "' the value ",
               deparse(supplied), " instead of the fitted ", deparse(fitted), ", so the draws would be rescaled. ",
               "Supply the model_data and priors the draws were fitted with.")
      }
      budget <- if(is.null(block)){
        if(is.prior.R2(slot$prior)) slot$prior$budget$name
      }else block$sd_binding$R2$budget
      if(!is.null(budget)) .bt_formula_rebuilt_R2_stop(context, budget, parameter, "its residual scale 'sigma'")
      from_data <- .bt_formula_multiplier_value(supplied_slots[[name]]$multiply_by)
      from_data <- is.character(from_data) && from_data %in% names(model_data)
      if(is.null(block)) refuse(
        if(from_data) "model_data give '" else "priors give '", name, "' of '", parameter, "' the 'multiply_by' ",
        text(supplied), " instead of the fitted ", text(fitted), ", so its coefficients would be rescaled. Supply the ",
        if(from_data) "model_data and ", "priors the draws were fitted with.")
      refuse(
        "prior_random() gives random-effect block '", block$block_name, "' of '", parameter, "' other 'multiply_by' ",
        "multipliers of its SDs than the design the draws carry (",
        .bt_random_sd_multiplier_change(block, supplied_slots[[name]]$block), "), so its random effects would be ",
        "rescaled. Supply the prior_random() the draws were fitted with.")
    }
    if(is.null(block)){
      if(is.prior.R2(slot$prior)) next
      fitted <- fixed_value(slot$prior, stored$point_expression_owner$data)
      supplied <- fixed_value(supplied_slots[[name]]$prior, model_data)
    }else if(is.null(block$sd_binding$R2) && !.bt_random_effect_has_row_indexed_external_sd(block)){
      fitted <- fitted_value(slot$sd)
      if(is.character(fitted)) fitted <- "sampled"
      supplied <- point(prior_list[[supplied_slots[[name]]$sd]])
      if(is.null(supplied)) supplied <- "sampled"
    }else next
    if(differs(fitted, supplied)){
      value <- function(x) if(is.numeric(x)) deparse(x) else "none (a sampled prior)"
      refuse("priors give ", if(is.null(block)) paste0("'", name, "'") else paste0("the SD '", slot$sd,
             "' of random-effect block '", block$block_name, "'"), " of '", parameter, "' the point value ",
             value(supplied), " instead of the fitted ", value(fitted), ", so its ",
             if(is.null(block)) "coefficients" else "random effects", " would be reinterpreted. Supply the ",
             "priors the draws were fitted with.")
    }
  }

  invisible(TRUE)
}

# The design 'rebuilt' from supplied inputs with the R-squared budgets of the
# fitted design 'stored' (whose draws were sampled under them): every budget
# entry of its prior list (the bound term priors and the total, allocation,
# core, fixed-share and children entries) and, of each block a budget owns
# (matched by name), its 'sd_binding$R2' and SD multipliers.
.bt_formula_rebuild_fitted_budgets <- function(stored, rebuilt){

  budget_entry <- function(prior){
    is.prior.R2(prior) || is.prior.R2_budget(prior) || !is.null(attr(prior, "R2_budget", exact = TRUE))
  }
  fitted <- Filter(budget_entry, stored$prior_list)
  rebuilt$prior_list <- rebuilt$prior_list[!vapply(rebuilt$prior_list, budget_entry, logical(1)) |
                                             names(rebuilt$prior_list) %in% names(fitted)]
  rebuilt$prior_list[names(fitted)] <- fitted
  stored_blocks <- .bt_formula_design_random_effects(stored)
  for(i in seq_along(rebuilt$random_effects)){
    fitted_block <- Find(function(random_term) identical(random_term$block_name, rebuilt$random_effects[[i]]$block_name),
                         stored_blocks)
    if(!is.null(fitted_block$sd_binding$R2)){
      rebuilt$random_effects[[i]]$sd_binding$R2 <- fitted_block$sd_binding$R2
      rebuilt$random_effects[[i]]["sd_multiply_by"] <- list(fitted_block$sd_multiply_by)
    }
  }

  rebuilt
}

# A rebuild for existing draws evaluates them with the fitted SD callbacks: a
# parameter_source(values = ) source of a rebuilt block or variance allocation
# takes the callback of the source with its name, shape, and declared inputs
# in the matched block or allocation of the carried design ('stored'), the
# sources of one such key paired by their order. The blocks are matched as
# .bt_formula_rebuilt_design_check() matches them (by position in the order
# of their names), the allocations by their label. The supplied callback is
# neither compared nor used (comparing functions cannot tell a callback built
# again, or written otherwise, from one that computes other SDs); a source
# without a fitted partner keeps it.
.bt_formula_rebuild_fitted_source_values <- function(stored, rebuilt){

  key <- function(source) list(source$name, source$shape, source[["inputs"]])
  # 'x' with the callbacks of the fitted record 'fitted'
  substitute <- function(fitted, x){
    sources <- list()
    collect <- function(x){
      if(inherits(x, "parameter_source")){
        if(is.function(x$values)) sources[[length(sources) + 1L]] <<- x
      }else if(is.list(x) && !is.data.frame(x)){
        for(element in x) collect(element)
      }
    }
    collect(fitted)
    taken <- logical(length(sources))
    replace <- function(x){
      if(inherits(x, "parameter_source")){
        partner <- match(TRUE, !taken & vapply(sources, function(source) identical(key(source), key(x)), logical(1)))
        if(is.function(x$values) && !is.na(partner)){
          taken[[partner]] <<- TRUE
          x$values <- sources[[partner]]$values
        }
      }else if(is.list(x) && !is.data.frame(x)){
        for(i in seq_along(x)) if(!is.null(x[[i]])) x[[i]] <- replace(x[[i]])
      }
      x
    }
    replace(x)
  }
  block_order <- function(design){
    order(vapply(design$random_effects, function(random_term){
      block_name <- random_term$block_name
      if(is.character(block_name) && length(block_name) == 1L) block_name else ""
    }, character(1)), method = "radix")
  }
  stored_order <- block_order(stored)
  rebuilt_order <- block_order(rebuilt)
  for(k in seq_len(min(length(stored_order), length(rebuilt_order)))){
    i <- rebuilt_order[[k]]
    rebuilt$random_effects[[i]] <- substitute(stored$random_effects[[stored_order[[k]]]],
                                              rebuilt$random_effects[[i]])
  }
  for(i in seq_along(rebuilt$random_allocations)){
    label <- rebuilt$random_allocations[[i]]$label
    fitted <- Find(function(allocation) identical(allocation$label, label), stored$random_allocations)
    if(!is.null(fitted)){
      rebuilt$random_allocations[[i]] <- substitute(fitted, rebuilt$random_allocations[[i]])
    }
  }
  rebuilt
}

# The SD multipliers of a random-effect block that differ between its fitted
# design 'fitted' and the design 'rebuilt' from supplied inputs, per SD
# parameter: "<sd>: fitted <m>, supplied <m>" ("none" for no multiplier, also
# for a design that records none).
.bt_random_sd_multiplier_change <- function(fitted, rebuilt){

  label <- function(multiply_by){
    if(is.null(multiply_by)) "none" else if(is.numeric(multiply_by)) .JAGS_prior_number(multiply_by) else paste0("'", multiply_by, "'")
  }
  column_multiplier <- function(record, column){
    if(is.list(record) && column <= length(record)) record[[column]]
  }
  sd_names <- fitted$sd_parameter_names
  changes <- character()
  for(column in seq_along(sd_names)){
    before <- column_multiplier(fitted$sd_multiply_by, column)
    after <- column_multiplier(rebuilt$sd_multiply_by, column)
    if(!identical(before, after)){
      changes <- c(changes, paste0(sd_names[[column]], ": fitted ", label(before), ", supplied ", label(after)))
    }
  }
  if(length(changes) == 0L){
    return("their record differs")
  }

  paste(unique(changes), collapse = "; ")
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
# (.bt_formula_reference_zero_cases()); NULL without a case. The field 'cases'
# holds one row per case, in the order of the message: the term, the
# treatment-coded factor, its reference level, the block (NA for a
# fixed-effect term), the omitted lower-order term ("1" for the intercept of a
# main effect, which no predictor can be named), and whether that term holds a
# factor (the reference level then has several coefficients), so a caller can
# restate the notice from the records alone.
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
  case_records <- data.frame(
    term      = vapply(cases, `[[`, character(1), "term"),
    factor    = vapply(cases, `[[`, character(1), "factor"),
    reference = vapply(cases, `[[`, character(1), "reference"),
    block     = vapply(cases, function(case){
      if(is.null(case$block)) NA_character_ else case$block
    }, character(1)),
    omitted   = vapply(cases, function(case){
      if(length(case$remaining) == 0L) "1" else paste0(case$remaining, collapse = ":")
    }, character(1)),
    omitted_factor = vapply(cases, function(case) isTRUE(case$remaining_factor), logical(1)),
    stringsAsFactors = FALSE
  )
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
      blocks = blocks,
      cases = case_records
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
