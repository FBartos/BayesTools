.materialize_formula_scale_point_terms <- function(posterior, formula_scale,
                                                   prefix){

  point_terms <- attr(formula_scale, "point_terms", exact = TRUE)
  if(is.null(point_terms) || length(point_terms) == 0L){
    return(posterior)
  }

  point_terms <- point_terms[startsWith(names(point_terms), paste0(prefix, "_"))]
  point_terms <- point_terms[!names(point_terms) %in% colnames(posterior)]
  # Fits created before factor point terms were stored per coefficient carry
  # one unindexed name for a factor term; its indexed coefficients are present.
  indexed_present <- vapply(names(point_terms), function(name){
    !grepl("\\]$", name) &&
      any(startsWith(colnames(posterior), paste0(name, "[")))
  }, logical(1))
  point_terms <- point_terms[!indexed_present]
  if(length(point_terms) == 0L){
    return(posterior)
  }

  point_matrix <- matrix(
    rep(unname(point_terms), each = nrow(posterior)),
    nrow = nrow(posterior),
    dimnames = list(NULL, names(point_terms))
  )

  cbind(posterior, point_matrix)
}

# Original-scale random-effect SDs (and correlations) of the scaled blocks.
#
# @param formula_design the fitted formula design of the parameter (or NULL):
#   when it holds the block that owns an SD group, the block's own design
#   defines the map from its fitted-scale to its original-scale coefficients
#   (see .random_sd_unscale_matrix()); without it, hand-built SD-leaf
#   metadata are transformed by pairing coefficient names.
# @param shared_leaf what an SD leaf shared by design columns that are not
#   certified to have one SD (a correlated block needs its columns rescaled by
#   one common factor; a diagonal block needs equal variance weights) does: "stop" refuses the block
#   (original_scale_not_representable);
#   "na" (the tables of random-effect summaries) sets that leaf's draws to NA and
#   lists it in the "unavailable_sd_leaves" attribute of the result, so that the
#   quantities that are identified keep their values.
#   The quantities that 'multiply_by' multipliers leave without an
#   original-scale value (reason random_sd_multiplier: an SD whose column
#   combines columns of different multipliers, and the correlations of such a
#   column when a named multiplier has no draws) are refused by "stop" and set
#   to NA by "na"; "select" (the extraction of one selected quantity) refuses
#   the shared leaf as "stop" but sets them to NA and records them in the
#   attributes "random_sd_multiplier_leaves" and
#   "random_sd_multiplier_columns" (by block, the columns whose correlations
#   are unavailable), so that only a selection of one of them is refused
#   (.random_sd_multiplier_check_selection()).
# @param multiplier_state the fitted-scale draws named multipliers are read
#   from (the posterior before any fixed coefficient is unscaled), and the
#   relative SDs of a block with an external SD source
#   (.random_sd_external_relative_sd()).
# @param prior_list the prior list of the fit, for the fixed allocation
#   coordinates of a block with an external SD source.
# @param apply_modifiers TRUE gives the SDs of the effective covariance (the
#   SDs of the columns times the 'multiply_by' multipliers of their SD
#   priors, read from 'multiplier_state'): the applied original-scale SDs,
#   which no multiplier leaves without a value; a leaf shared by columns of
#   different multipliers has no single applied SD and is treated as a
#   shared leaf that is not certified. The correlations are those of the
#   signed effective covariance (FALSE: of the declared covariance where
#   every column that a row combines has the multiplier of the row).
# @param targets the columns the caller reads (NULL: all): a block with an
#   external SD source whose correlation coordinates are not among them is
#   neither converted nor refused
#   (.random_sd_external_block_requested()).
.apply_random_sd_unscale <- function(posterior, random_sd_cols, formula_scale,
                                     prefix,
                                     correlation_required_groups = NULL,
                                     formula_design = NULL,
                                     shared_leaf = c("stop", "na", "select"),
                                     multiplier_state = posterior,
                                     prior_list = NULL,
                                     targets = NULL,
                                     apply_modifiers){

  shared_leaf <- match.arg(shared_leaf)
  check_bool(apply_modifiers, "apply_modifiers", allow_NA = FALSE)

  if(length(random_sd_cols) == 0){
    return(posterior)
  }

  # a block with an external SD source of a fit saved before its correlations
  # were converted (.bt_random_effect_external_sd_refit_check())
  for(random_term in .bt_formula_design_random_effects(formula_design)){
    if(.random_sd_external_block_requested(random_term$block_name, prefix, random_sd_cols,
                                           targets)){
      .bt_random_effect_external_sd_refit_check(random_term, formula_scale, prefix)
    }
  }

  column_groups <- .random_sd_column_unscale_groups(
    random_sd_cols = random_sd_cols,
    formula_scale = formula_scale,
    prefix = prefix
  )
  if(!is.null(column_groups)){
    return(.apply_random_sd_column_unscale(
      posterior = posterior,
      column_groups = column_groups,
      formula_scale = formula_scale,
      prefix = prefix,
      correlation_required_groups = correlation_required_groups,
      formula_design = formula_design,
      shared_leaf = shared_leaf,
      multiplier_state = multiplier_state,
      prior_list = prior_list,
      targets = targets,
      apply_modifiers = apply_modifiers
    ))
  }

  # Without the SD-leaf structure that the fitted formula scale carries there is
  # no random-effect SD to unscale: the name-based term map needs the same
  # structure, so it has no further route.
  posterior
}

# Whether the correlation coordinates of block 'block' are part of an
# original-scale request: present among the random-effect columns, and, for a
# caller with 'targets' (the mixed posteriors of other parameters, the
# coordinates an estimates table keeps), among the columns it reads.
.random_sd_external_block_requested <- function(block, prefix, random_sd_cols,
                                                targets = NULL){

  stem <- paste0(prefix, "__xREx__", block, "_xRE_CORx_")
  if(!any(startsWith(random_sd_cols, stem))){
    return(FALSE)
  }
  if(!is.null(targets)){
    return(any(startsWith(targets, stem)))
  }

  TRUE
}

.apply_random_sd_column_unscale <- function(posterior, column_groups,
                                            formula_scale, prefix,
                                            correlation_required_groups = NULL,
                                            formula_design = NULL,
                                            shared_leaf = "stop",
                                            multiplier_state = posterior,
                                            prior_list = NULL,
                                            targets = NULL,
                                            apply_modifiers){

  if(length(column_groups) == 0L){
    return(posterior)
  }
  unavailable_leaves <- character()
  multiplier_leaves <- character()
  multiplier_columns <- list()
  unrepresented_columns <- list()

  required_groups <- .random_sd_correlation_required_groups(
    formula_scale = formula_scale,
    prefix = prefix,
    correlation_required_groups = correlation_required_groups
  )

  for(group in column_groups){
    group_key <- group$group_key
    # a block whose SDs come from an external SD source has no SD draws: only
    # its correlations are reported, and they are converted with the relative
    # SDs of its columns (.random_sd_external_relative_sd())
    external <- isTRUE(group$external_sd)
    if(external && !.random_sd_external_block_requested(group_key, prefix, colnames(posterior),
                                                        targets)){
      next
    }
    random_term <- .random_sd_design_block(formula_design, group_key,
                                           if(!external) group$leaf_names)
    if(external){
      lkj_layout <- .random_sd_lkj_layout(random_term, length(group$column_terms))
      external_cor <- .random_sd_correlation_draws(
        posterior = posterior,
        prefix = prefix,
        group_key = group_key,
        n_terms = length(group$column_terms),
        lkj_layout = lkj_layout,
        terms = group$column_terms
      )
      if(is.null(external_cor)){
        next
      }
      if(!.bt_random_effect_external_sd_block(random_term)){
        .random_sd_block_stop(
          paste0(
            "The original-scale correlations of random-effect block '", group_key,
            "' of formula parameter '", prefix, "' are unavailable: its SDs come from ",
            "an external SD source, and the samples carry no fitted design of the block ",
            "that relates the SDs of its columns. Use the fitted scale ",
            "('transform_scaled = FALSE'), or the samples of a fit that carries its formula design."
          ),
          prefix = prefix, reason = "random_effect_design_unavailable",
          block = group_key, terms = group$column_terms
        )
      }
    }
    M <- .random_sd_unscale_matrix(
      column_terms = group$column_terms,
      formula_scale = formula_scale,
      prefix = prefix,
      random_term = random_term,
      source_data = formula_design$source_data
    )
    if(!external){
      lkj_layout <- .random_sd_lkj_layout(random_term, length(group$column_terms))
    }
    # The columns of a block with an external SD source whose original-scale
    # meaning the name-paired fallback map cannot carry (the table's check,
    # .random_sd_block_unrepresented_columns(): the level-specific intercepts
    # that centering induces in `us(1 + g:x | id)`): their correlations are
    # refused ("stop"), or missing and recorded in the attribute
    # "random_sd_unrepresented_columns" (by block) so that only a selection
    # of one of them is refused (.random_sd_unrepresented_check_selection()).
    # The correlations among the other columns stay.
    unrepresented <- if(external){
      .random_sd_block_unrepresented_columns(formula_scale, prefix, random_term,
                                            formula_design$source_data)
    }else{
      integer()
    }
    if(length(unrepresented) > 0L && identical(shared_leaf, "stop")){
      .random_sd_unrepresented_stop(prefix, group_key, group$column_terms[unrepresented])
    }
    # The multipliers scale the columns of the fitted covariance (the
    # effective covariance has the SDs m_j * sd_j). An original-scale column
    # that combines columns of one multiplier m has the declared SD (its
    # effective SD over m), and its correlations with such columns are those
    # of the declared covariance; the correlations of a column that combines
    # columns of different multipliers are read from the effective covariance,
    # with the draws of the multipliers.
    # Applied modifiers: the SDs of the effective covariance, whose columns
    # have the SDs m_j * sd_j (a leaf of columns of different multipliers
    # has no single applied SD; below). The columns that combine a column
    # whose multiplier the draws lack are unavailable (NA); the applied
    # quantity refuses the multipliers it needs before
    # (.bt_parameter_draw_quantity()).
    multiplier_rows <- .random_sd_multiplier_rows_certified(M, group$sd_multiply_by)
    multiplier_draws <- NULL
    missing_multipliers <- character()
    effective_multipliers <- NULL
    effective_unavailable <- integer()
    if(apply_modifiers && !external){
      sd_multiply_by <- if(is.list(group$sd_multiply_by)) group$sd_multiply_by else vector("list", ncol(M))
      effective_multipliers <- .random_sd_multiplier_draws(sd_multiply_by, multiplier_state, formula_scale)
      absent <- vapply(sd_multiply_by, function(m){
        is.character(m) && m %in% attr(effective_multipliers, "missing", exact = TRUE)
      }, logical(1))
      effective_unavailable <- which(rowSums(M[, absent, drop = FALSE] != 0) > 0L)
      multiplier_rows <- rep(TRUE, length(multiplier_rows))
    }else if(!all(multiplier_rows)){
      multiplier_draws <- .random_sd_multiplier_draws(group$sd_multiply_by, multiplier_state, formula_scale)
      missing_multipliers <- attr(multiplier_draws, "missing", exact = TRUE)
      if(length(missing_multipliers) > 0L){
        multiplier_draws <- NULL
      }
    }

    if(external){
      source_sd <- .random_sd_external_relative_sd(random_term, multiplier_state, prior_list,
                                                   prefix = prefix, terms = group$column_terms)
      source_cor <- external_cor
    }else{
      source_sd <- posterior[, group$leaf_names_by_column, drop = FALSE]
      if(!is.null(effective_multipliers)){
        source_sd <- .bt_apply_modifiers_product(source_sd, effective_multipliers, group_key)
      }
      source_cor <- .random_sd_correlation_draws(
        posterior = posterior,
        prefix = prefix,
        group_key = group_key,
        n_terms = length(group$column_terms),
        required = group_key %in% required_groups,
        lkj_layout = lkj_layout,
        terms = group$column_terms
      )
    }
    transformed_sd_by_column <- matrix(
      NA_real_,
      nrow = nrow(source_sd),
      ncol = ncol(source_sd),
      dimnames = list(NULL, group$leaf_names_by_column)
    )

    if(is.null(source_cor)){
      for(target_i in seq_along(group$column_terms)){
        transformed_var <- rowSums(t(t(source_sd^2) * (M[target_i, ]^2)))
        transformed_sd_by_column[, target_i] <- sqrt(transformed_var)
      }
      .random_sd_check_range(abs(source_sd), M, transformed_sd_by_column, group_key,
                             prefix = prefix, terms = group$column_terms)
    }else{
      transformed_cor <- array(NA_real_, dim = dim(source_cor))
      for(draw_i in seq_len(nrow(source_sd))){
        source_cov <- diag(source_sd[draw_i, ], nrow = ncol(source_sd)) %*%
          source_cor[draw_i, , ] %*%
          diag(source_sd[draw_i, ], nrow = ncol(source_sd))
        transformed_cov <- M %*% source_cov %*% t(M)
        transformed_sd_by_column[draw_i, ] <- sqrt(diag(transformed_cov))
        correlation_cov <- transformed_cov
        if(!is.null(multiplier_draws)){
          effective_sd <- diag(source_sd[draw_i, ] * multiplier_draws[draw_i, ], nrow = ncol(source_sd))
          correlation_cov <- M %*% effective_sd %*% source_cor[draw_i, , ] %*% effective_sd %*% t(M)
        }
        transformed_cor[draw_i, , ] <- .random_sd_transformed_correlation(
          covariance = correlation_cov,
          sd = sqrt(diag(correlation_cov)),
          group_key = group_key
        )
      }
      .random_sd_check_range(abs(source_sd), M, transformed_sd_by_column, group_key,
                             check_zero = FALSE, prefix = prefix, terms = group$column_terms)
      if(length(missing_multipliers) > 0L){
        # the correlations of the columns that combine columns of different
        # multipliers need the draws of a named multiplier the draws lack
        unavailable_columns <- which(!multiplier_rows)
        if(identical(shared_leaf, "stop")){
          .random_sd_multiplier_correlation_stop(prefix, group_key, missing_multipliers,
                                                 group$leaf_names_by_column[unavailable_columns],
                                                 terms = group$column_terms[unavailable_columns])
        }
        transformed_cor[, unavailable_columns, ] <- NA_real_
        transformed_cor[, , unavailable_columns] <- NA_real_
        multiplier_columns[[group_key]] <- unavailable_columns
        attr(multiplier_columns[[group_key]], "missing") <- missing_multipliers
      }
      if(length(unrepresented) + length(effective_unavailable) > 0L){
        transformed_cor[, c(unrepresented, effective_unavailable), ] <- NA_real_
        transformed_cor[, , c(unrepresented, effective_unavailable)] <- NA_real_
      }
      if(length(unrepresented) > 0L){
        unrepresented_columns[[group_key]] <- unrepresented
      }
      posterior <- .random_sd_assign_transformed_correlation(
        posterior = posterior,
        prefix = prefix,
        group_key = group_key,
        correlation = transformed_cor,
        nonzero_source_sd = .random_sd_nonzero_source_sd(source_sd),
        lkj_layout = lkj_layout
      )
    }
    transformed_sd_by_column[, effective_unavailable] <- NA_real_

    # the SD leaves of a block with an external SD source are not draws
    for(sd_col in if(!external) group$leaf_names){
      column_index <- which(group$leaf_names_by_column == sd_col)
      # (a column that combines one whose multiplier the draws lack is
      # unavailable, not missing: a quantity that needs it is refused by name)
      if(any(column_index %in% effective_unavailable)){
        posterior[, sd_col] <- NA_real_
        unavailable_leaves <- c(unavailable_leaves, sd_col)
        next
      }
      if(!all(multiplier_rows[column_index])){
        if(identical(shared_leaf, "stop")){
          .random_sd_multiplier_sd_stop(prefix, sd_col, block = group_key,
                                        terms = group$column_terms[column_index])
        }
        posterior[, sd_col] <- NA_real_
        unavailable_leaves <- c(unavailable_leaves, sd_col)
        multiplier_leaves <- c(multiplier_leaves, sd_col)
        next
      }
      if(length(column_index) == 1L){
        posterior[, sd_col] <- transformed_sd_by_column[, column_index]
        next
      }
      if(!.random_sd_shared_leaf_is_invariant(
        M = M,
        leaf_names_by_column = group$leaf_names_by_column,
        target_columns = column_index,
        correlated = !is.null(source_cor)
      )){
        if(identical(shared_leaf, "na")){
          posterior[, sd_col] <- NA_real_
          unavailable_leaves <- c(unavailable_leaves, sd_col)
          next
        }
        .random_sd_block_stop(
          paste0(
            "Random-effect SD column '", sd_col,
            "' cannot be unscaled because its shared design columns cannot be certified to have a single SD on the original scale."
          ),
          prefix = prefix,
          reason = "original_scale_not_representable",
          block = group_key,
          terms = group$column_terms[column_index],
          coordinates = sd_col
        )
      }
      posterior[, sd_col] <- transformed_sd_by_column[, column_index[1L]]
    }
  }

  if(length(unavailable_leaves) > 0L){
    attr(posterior, "unavailable_sd_leaves") <- unavailable_leaves
  }
  if(length(multiplier_leaves) > 0L){
    attr(posterior, "random_sd_multiplier_leaves") <- multiplier_leaves
  }
  if(length(multiplier_columns) > 0L){
    attr(posterior, "random_sd_multiplier_columns") <- multiplier_columns
  }
  if(length(unrepresented_columns) > 0L){
    attr(posterior, "random_sd_unrepresented_columns") <- unrepresented_columns
  }

  posterior
}

# Whether each original-scale column (row of the map 'M' from the fitted-scale
# to the original-scale coefficients of a block) has an SD on the declared
# scale of the column's prior: the effective SDs are the declared ones times
# the multipliers 'sd_multiply_by' (one per column; an omitted multiplier,
# a NULL entry, is 1), so the declared original-scale SD of row t is the
# effective one over the multiplier of column t only when every column the
# row combines has that multiplier (equal numbers, or the same parameter).
# Rows of a block without the record are certified.
.random_sd_multiplier_rows_certified <- function(M, sd_multiply_by){

  n_columns <- ncol(M)
  if(!is.list(sd_multiply_by)){
    return(rep(TRUE, n_columns))
  }
  if(length(sd_multiply_by) != n_columns){
    return(rep(FALSE, n_columns))
  }
  multipliers <- lapply(sd_multiply_by, function(multiply_by) if(is.null(multiply_by)) 1 else multiply_by)
  vapply(seq_len(n_columns), function(target){
    combined <- which(M[target, ] != 0)
    all(vapply(multipliers[combined], identical, logical(1), y = multipliers[[target]]))
  }, logical(1))
}

# The multipliers of a block's columns per draw (draws by columns; 1 for a
# column without one): a number, or a named parameter read from the
# fitted-scale draws 'state' or the retained scalar constants of the formula
# scale (.bt_formula_state_constants()). The names found in neither are the
# "missing" attribute.
.random_sd_multiplier_draws <- function(sd_multiply_by, state, formula_scale){

  constants <- .bt_formula_state_constants(formula_scale)
  out <- matrix(1, nrow = nrow(state), ncol = length(sd_multiply_by))
  missing <- character()
  for(column in seq_along(sd_multiply_by)){
    multiply_by <- sd_multiply_by[[column]]
    if(is.null(multiply_by)){
      next
    }
    if(is.numeric(multiply_by)){
      out[, column] <- multiply_by
    }else if(multiply_by %in% colnames(state)){
      out[, column] <- state[, multiply_by]
    }else if(multiply_by %in% names(constants)){
      out[, column] <- constants[[multiply_by]]
    }else{
      missing <- union(missing, multiply_by)
    }
  }
  attr(out, "missing") <- missing

  out
}

.random_sd_multiplier_sd_stop <- function(prefix, sd_col, block, terms){

  .random_sd_block_stop(
    paste0(
      "Random-effect SD column '", sd_col,
      "' cannot be unscaled because its original-scale coefficient combines ",
      "columns whose SD priors have different 'multiply_by' multipliers, so it ",
      "has no SD on the declared scale of its prior."
    ),
    prefix = prefix,
    reason = "random_sd_multiplier",
    block = block,
    terms = terms,
    coordinates = sd_col
  )
}

.random_sd_multiplier_correlation_stop <- function(prefix, group_key, missing, sd_cols, terms){

  .random_sd_block_stop(
    paste0(
      "Original-scale random-effect correlations of block '", group_key,
      "' are unavailable: they combine columns whose SD priors have different ",
      "'multiply_by' multipliers, and the draws lack the multiplier",
      if(length(missing) > 1L) "s" else "", " ",
      paste0("'", missing, "'", collapse = ", "), "."
    ),
    prefix = prefix,
    reason = "random_sd_multiplier",
    block = group_key,
    terms = terms,
    coordinates = unique(sd_cols)
  )
}

# The column terms of a fitted random-effect block (its SD-leaf structure), by
# column; for the 'terms' of a refusal that names the block.
.random_sd_block_column_terms <- function(random_term){

  as.character(random_term$sd_leaves$leaf_terms_by_column)
}

# The extraction of one selected SD or correlation of a block unscaled with
# shared_leaf = "select" (.apply_random_sd_unscale()) refuses the quantity
# when the multipliers leave it without an original-scale value: the SD
# 'sd_name', or the correlation row 'correlation_row'
# (.bt_random_effect_correlation_rows()) whose columns have no correlations
# or, for the level cells of a unit, whose unit has no declared SD. 'leaves'
# and 'columns' are the "random_sd_multiplier_leaves" and
# "random_sd_multiplier_columns" attributes of the unscaled draws.
.random_sd_multiplier_check_selection <- function(leaves, columns, prefix, random_term,
                                                  sd_name = NULL,
                                                  correlation_row = NULL){

  block <- random_term$block_name
  column_terms <- .random_sd_block_column_terms(random_term)
  if(!is.null(sd_name) && sd_name %in% leaves){
    .random_sd_multiplier_sd_stop(prefix, sd_name, block,
                                  column_terms[random_term$sd_parameter_names %in% sd_name])
  }
  if(is.null(correlation_row)){
    return(invisible(TRUE))
  }
  columns <- columns[[block]]
  involved <- intersect(correlation_row$columns, columns)
  if(length(involved) > 0L){
    .random_sd_multiplier_correlation_stop(prefix, block,
                                           attr(columns, "missing", exact = TRUE),
                                           random_term$sd_parameter_names[involved],
                                           terms = column_terms[involved])
  }
  if(identical(correlation_row$type, "level")){
    unit_leaves <- random_term$sd_parameter_names[
      .bt_random_effect_correlation_row_unit_columns(correlation_row)]
    flagged <- intersect(unit_leaves, leaves)
    if(length(flagged) > 0L){
      .random_sd_multiplier_sd_stop(prefix, flagged[[1L]], block,
                                    column_terms[random_term$sd_parameter_names %in% flagged[[1L]]])
    }
  }

  invisible(TRUE)
}

# The refusal of the original-scale correlations of the columns of a block
# with an external SD source that the block cannot represent on the original
# scale (.random_sd_block_unrepresented_columns()): centering a scaled slope
# induces level-specific lower-order effects that are not columns of the
# block, so the correlations of the shifted columns are not the
# original-scale ones.
.random_sd_unrepresented_stop <- function(prefix, block, terms){

  .random_sd_block_stop(
    paste0(
      "The original-scale correlations of the terms ", paste0("'", unique(terms), "'", collapse = ", "),
      " of random-effect block '", block, "' of formula parameter '", prefix, "' are ",
      "unavailable: centering its standardized predictors induces level-specific ",
      "lower-order effects that are not columns of the block. Use the fitted scale ",
      "('transform_scaled = FALSE'), or include the needed lower-order terms in the block."
    ),
    prefix = prefix, reason = "original_scale_not_representable",
    block = block, terms = terms
  )
}

# The extraction of one selected correlation (shared_leaf = "select") refuses
# a correlation row whose columns include a column the block cannot represent
# on the original scale; 'columns' is the "random_sd_unrepresented_columns"
# attribute of the unscaled draws (.apply_random_sd_column_unscale()).
.random_sd_unrepresented_check_selection <- function(columns, prefix, random_term,
                                                     correlation_row){

  involved <- intersect(correlation_row$columns, columns[[random_term$block_name]])
  if(length(involved) > 0L){
    .random_sd_unrepresented_stop(prefix, random_term$block_name,
                                  .random_sd_block_column_terms(random_term)[involved])
  }

  invisible(TRUE)
}

# The fitted random-effect block of 'formula_design' that owns the SD group:
# the block named by the group's key (the block name the SD coordinates are
# keyed by) whose SD coordinates include the group's leaves. NULL when there is
# no fitted design or it holds no such block (hand-built SD-leaf metadata).
.random_sd_design_block <- function(formula_design, group_key, leaf_names){

  blocks <- .bt_formula_design_random_effects(formula_design)
  if(length(blocks) == 0L || length(group_key) != 1L || is.na(group_key)){
    return(NULL)
  }

  owner <- vapply(blocks, function(block){
    identical(block$block_name, group_key) &&
      all(leaf_names %in% block$sd_parameter_names)
  }, logical(1))
  if(sum(owner) != 1L){
    return(NULL)
  }

  blocks[[which(owner)]]
}

# The refusal of the original-scale quantities of a random-effect block:
# BayesTools_formula_transform_unavailable with the fields 'blocks' (the
# block names) and 'terms' (the terms of the block whose original-scale
# quantities are unavailable) next to 'parameter' and 'reason'.
.random_sd_block_stop <- function(message, prefix, reason, block, terms, ...){

  .bt_formula_transform_stop(
    message,
    parameter = prefix,
    reason    = reason,
    blocks    = as.character(block),
    terms     = unique(as.character(terms)),
    ...
  )
}

# Whether the SDs of a random-effect block come from an external SD source
# (random_sd_source()) without SD parameters of the block: a source bound to
# the block itself, whose SD is the source, or a row-indexed source (such as
# the scale formula of a meta-analysis), whose SDs differ by row and which
# defines no SD nodes. A scalar source allocated over the block defines the
# SD nodes of its columns and is not such a block.
.bt_random_effect_external_sd_block <- function(random_term){

  binding <- if(is.list(random_term)) random_term$sd_binding
  !is.null(binding) && .bt_random_sd_binding_has_external_source(binding) &&
    (!isTRUE(binding$true_allocation) || .bt_random_sd_binding_has_row_external_source(binding))
}

# The SD-leaf structure of a block in the formula scale (the SD leaves of its
# columns; .bt_formula_scale_attach_structure()): a block with an external SD
# source keeps its leaves marked 'external_sd', since they are not SD draws
# (.random_sd_column_unscale_group()).
.bt_random_effect_scale_sd_leaves <- function(random_term){

  leaves <- random_term$sd_leaves
  if(!is.null(leaves) && .bt_random_effect_external_sd_block(random_term)){
    leaves$external_sd <- TRUE
  }
  leaves
}

# A fit saved before the formula-scale structure marked the blocks with an
# external SD source stores no 'external_sd' marker for such a block (its
# scale structure has no SD leaves of the block, or unmarked ones), so its
# stored scale converts nothing and its stored catalog maps the correlations
# one to one: an original-scale request would return the fitted-scale
# correlations. Such a block is recognised from the persisted design (an
# external SD source, .bt_random_effect_external_sd_block(), and a column of a
# scaled predictor of 'parameter_scale') and the stored structure (no marker).
# Every original-scale consumer of the block's quantities calls this one
# check: the transform (.apply_random_sd_unscale()), the catalog and table
# summaries (.bt_random_effect_summary_complete_scaled_samples()) and the
# prior laws (.bt_parameter_prior_density_random_unscale_matrix()). The
# fitted scale has no 'parameter_scale' and is not affected.
.bt_random_effect_external_sd_unmarked <- function(random_term, parameter_scale, prefix){

  if(is.null(parameter_scale) || length(parameter_scale) == 0L ||
     !.bt_random_effect_external_sd_block(random_term)){
    return(FALSE)
  }
  scaled_vars <- .formula_scale_strip_prefix(names(parameter_scale), prefix)
  column_terms <- as.character(random_term$sd_leaves$leaf_terms_by_column)
  if(!any(vapply(column_terms, .random_sd_term_uses_scaled_var, logical(1),
                 scaled_vars = scaled_vars))){
    return(FALSE)
  }
  leaves <- attr(parameter_scale, "random_effect_sd_leaves", exact = TRUE)
  !isTRUE(leaves[[paste0("__xREx__", random_term$block_name)]]$external_sd)
}

.bt_random_effect_external_sd_refit_check <- function(random_term, parameter_scale, prefix){

  if(.bt_random_effect_external_sd_unmarked(random_term, parameter_scale, prefix)){
    .bt_stop_refit_required(
      "The original-scale quantities of random-effect block '", random_term$block_name,
      "' of formula parameter '", prefix, "' are unavailable in this fit: its SDs come ",
      "from an external SD source, and the fit was saved by a version of BayesTools ",
      "that reported the fitted-scale correlations of such a block on the original ",
      "scale. Refit the model with this version of BayesTools, or use the fitted ",
      "scale ('transform_scaled = FALSE').",
      fields = list(
        parameter = prefix,
        blocks    = as.character(random_term$block_name),
        terms     = unique(as.character(random_term$sd_leaves$leaf_terms_by_column))
      )
    )
  }

  invisible(TRUE)
}

# The names that select the SD-leaf group of a block
# (.random_sd_column_unscale_groups()): its SD parameters, or for a block with
# an external SD source the leaves of its columns.
.bt_random_effect_unscale_leaf_names <- function(random_term){

  sd_names <- unique(random_term$sd_parameter_names)
  sd_names <- sd_names[!is.na(sd_names)]
  if(.bt_random_effect_external_sd_block(random_term)){
    sd_names <- unique(as.character(random_term$sd_leaves$leaf_names))
  }
  sd_names
}

# The SDs of the columns of a block with an external SD source, up to a
# factor common to all its columns, per draw: the SD draws of a source bound
# to the block (the scalar source, or its point), and for a row-indexed
# source, whose SDs are the source row times the allocation factors of each
# column, those factors (the source set to 1;
# .bt_random_effect_row_indexed_column_allocation_draws()), or their common
# factor for a block-level binding. The original-scale correlations of the
# block, those of M diag(s) R diag(s) M', depend on the SDs only through
# their ratios, so a common (row-specific) factor cancels; a column whose
# relative SD is zero has no original-scale correlation.
#
# The common factor cancels only where it is positive. A source declared
# strictly positive (.random_sd_external_source_positive()) is set to 1 and
# needs no draws; its draws, where the samples carry them, must honour the
# declaration, as for the variance shares (.bt_check_positive_share_draws()).
# Otherwise the draws of the source decide per draw: a scalar source is read
# from its draws (or its point prior), so a draw at zero has zero SDs (no
# correlation), and samples without them are refused; a row source needs the
# draws of every fitted row: positive in every row, the relative SDs; zero in
# every row, no correlation (relative SDs 0); zero in some rows only, or
# without the draws of some row, no single correlation for all rows, and the
# block is refused.
.random_sd_external_relative_sd <- function(random_term, posterior, prior_list = NULL,
                                            prefix, terms){

  n_columns <- random_term$n_columns
  binding <- random_term$sd_binding
  source <- binding$source
  block <- random_term$block_name
  source_label <- .bt_random_effect_external_sd_source_label(random_term)
  refuse <- function(detail, reason = "random_effect_sd_unavailable"){
    .random_sd_block_stop(
      paste0(
        "The original-scale correlations of random-effect block '", block,
        "' of formula parameter '", prefix, "' are unavailable: ", detail
      ),
      prefix = prefix, reason = reason, block = block, terms = terms
    )
  }
  positive <- .random_sd_external_source_positive(source, prior_list)
  if(positive){
    .bt_check_positive_share_draws(source, posterior)
  }

  if(!.bt_random_sd_binding_has_row_external_source(binding)){
    if(positive){
      posterior <- cbind(posterior[, colnames(posterior) != source$name, drop = FALSE],
                         matrix(1, nrow(posterior), 1L, dimnames = list(NULL, source$name)))
    }
    sd <- .bt_random_effect_sd_draws(random_term, n_columns, posterior, prior_list, effective = FALSE)
    if(is.null(sd) || !identical(dim(sd), c(nrow(posterior), as.integer(n_columns)))){
      refuse(paste0(
        "the samples lack the draws of its external SD source '", source_label,
        "' that relate the SDs of its columns. Include them, or use the fitted scale ",
        "('transform_scaled = FALSE')."
      ))
    }
    return(sd)
  }

  sd <- if(length(binding$factors_by_column) > 0L){
    .bt_random_effect_row_indexed_column_allocation_draws(random_term, posterior, prior_list, n_columns)
  }else{
    matrix(.bt_random_effect_row_indexed_allocation_draws(random_term, posterior, prior_list),
           nrow = nrow(posterior), ncol = n_columns)
  }
  if(is.null(sd) || !identical(dim(sd), c(nrow(posterior), as.integer(n_columns)))){
    refuse(paste0(
      "the samples lack the allocation draws of its external SD source '", source_label,
      "' that relate the SDs of its columns. Include them, or use the fitted scale ",
      "('transform_scaled = FALSE')."
    ))
  }

  if(positive){
    return(sd)
  }
  n_rows <- .bt_random_effect_fitted_n_rows(random_term)
  rows <- if(!is.null(n_rows)) .bt_parameter_source_row_names(source$source, n_rows)
  if(is.null(rows) || !all(rows %in% colnames(posterior))){
    refuse(paste0(
      "its row-indexed external SD source '", source_label, "' is not declared ",
      "strictly positive at every row ('random_sd_source(positive = TRUE)') and the ",
      "samples lack the draws of ",
      if(is.null(rows)) "its fitted rows" else paste0(sum(!rows %in% colnames(posterior)), " of its ",
                                                       length(rows), " fitted rows"),
      ", so no single correlation for all rows can be established. Monitor every row ",
      "of the source or declare its positivity, or use the fitted scale ",
      "('transform_scaled = FALSE')."
    ))
  }
  values <- posterior[, rows, drop = FALSE]
  if(any(!is.finite(values) | values < 0)){
    .bt_random_effect_allocation_out_of_support(
      "Draws of SD source '", source$name, "' contradict its support."
    )
  }
  zero_rows <- rowSums(values == 0)
  row_dependent <- zero_rows > 0L & zero_rows < ncol(values)
  if(any(row_dependent)){
    refuse(paste0(
      "its row-indexed external SD source '", source_label, "' is zero in some rows ",
      "and positive in others in ", sum(row_dependent), " draw",
      if(sum(row_dependent) > 1L) "s" else "", ", where the correlations are ",
      "undefined in the rows with a zero source, so no single correlation for all ",
      "rows exists. Use the fitted scale ('transform_scaled = FALSE')."
    ), reason = "random_effect_correlation_row_dependent")
  }
  # a draw whose source is zero in every row has no correlation
  sd[zero_rows == ncol(values), ] <- 0

  sd
}

# Whether an external SD source is declared strictly positive: by
# random_sd_source(positive = TRUE), or, for a scalar source, by the declared
# prior that owns its node in the model's prior list (.bt_prior_node_owner(),
# .bt_prior_node_support()) when that support excludes zero.
.random_sd_external_source_positive <- function(source, prior_list = NULL){

  isTRUE(source$positive) ||
    (identical(source$shape, "scalar") &&
       .posterior_support_excludes_value(.bt_prior_node_support(.bt_prior_node_owner(source$name, prior_list)), 0))
}

# The declared support of a node from the prior that owns it ('owner', of
# .bt_prior_node_owner()): the support of that prior (an element stands for
# the marginal of its vector or factor prior), of the coordinate of an ordered
# prior (.posterior_support_ordered_coordinates(), all coordinates for the
# whole node), the states of an indicator, or the support that the emitter
# gives a generated node (kind "law"); NULL for no owner or when it cannot be
# established (a generated node without such a law, a point at an
# expression).
.bt_prior_node_support <- function(owner){

  if(is.null(owner)){
    return(NULL)
  }
  switch(
    owner$kind,
    prior = if(is.prior.ordered(owner$prior)){
      .posterior_support_ordered_coordinates(owner$prior, owner$coordinate)
    }else{
      .posterior_support_from_prior(owner$prior)
    },
    spike_indicator = .posterior_support_new(c(0, 1), points = c(0, 1), type = "points"),
    mixture_indicator = .posterior_support_new(c(1, length(owner$prior)), points = seq_along(owner$prior),
                                               type = "points"),
    positive = .posterior_support_new(c(0, Inf)),
    law = owner$law$support,
    NULL
  )
}

# Refuses, before sampling (JAGS_fit()), an external SD source
# (random_sd_source() of a block, or the 'sd_source' of a variance allocation)
# whose node a declared prior owns and whose support under that prior is not
# established to lie in [0, Inf). The owner is the prior in the combined prior
# list of the fit (a parameter of 'prior_list', or a coefficient of a formula)
# whose parameter, element or generated node the source names
# (.bt_prior_node_owner(): the slab "<name>_variable" of a spike-and-slab
# prior, the component "<name>_component_<k>" of a mixture, the total
# "<name>_ordered_total" or a coordinate of an ordered prior), and the support
# is that of the component the node has (.bt_prior_node_support(), from the
# declared prior and never from draws, over every component it reaches). A
# support that admits negative values is refused as such, and one that cannot
# be established (a point at an expression, a generated node without a
# declared law) as unestablished. A node that no declared prior owns (a node
# of the caller's model text, the output of a formula) is not decided here:
# random_sd_source(positive = ) declares whether it can be zero, and its draws
# are checked against [0, Inf) where its SDs are summarized
# (.random_sd_external_source_positive()). A source with a nonnegative prior
# compiles as before.
.bt_check_random_sd_source_support <- function(formula_design, prior_list){

  if(length(formula_design) == 0L || length(prior_list) == 0L){
    return(invisible(TRUE))
  }
  sources <- unique(trimws(unlist(lapply(formula_design, function(design){
    .bt_random_external_sd_source_names(list(design[["random_effects"]], design[["random_allocations"]]))
  }), use.names = FALSE)))
  for(source in sources){
    owner <- .bt_prior_node_owner(source, prior_list)
    if(is.null(owner)){
      next
    }
    support <- .bt_prior_node_support(owner)
    if(!is.null(support) && isTRUE(support$bounds[[1L]] >= 0)){
      next
    }
    law <- if(identical(owner$kind, "prior")) owner$prior else prior_list[[owner$owner]]
    # (the text of a mixture spans several lines)
    prior_text <- trimws(gsub("\\s*\n\\s*", " ", paste(print(law, silent = TRUE), collapse = "\n")))
    stop(errorCondition(
      paste0(
        "The random-effect SD source '", source, "'",
        if(!identical(owner$owner, source)) paste0(", a node of the prior of '", owner$owner, "',"),
        " has the prior ", prior_text, ", ",
        if(is.null(support)){
          paste0("whose support cannot be established as nonnegative. Give '", owner$owner,
                 "' a prior whose every component has a numeric support in [0, Inf).")
        }else{
          paste0("which admits negative values, so the random effects would be fitted with negative SDs. ",
                 "Give '", owner$owner, "' a prior whose every component has support in [0, Inf), such as the ",
                 "same prior truncated at zero ('truncation = list(0, Inf)').")
        }
      ),
      class = c("BayesTools_random_sd_source_support", "BayesTools_random_effects_error"),
      source = source,
      owner = owner$owner,
      prior = prior_text,
      call = NULL
    ))
  }

  invisible(TRUE)
}

# The number of fitted rows of a block: those of its design matrix, which the
# design view of a block with an external SD source records
# (.bt_formula_design_random_unscale_view()); NULL when neither is known.
.bt_random_effect_fitted_n_rows <- function(random_term){

  if(!is.null(random_term$model_matrix)) nrow(random_term$model_matrix) else random_term$n_rows
}

# The part of a fitted formula design that the original-scale random-effect SDs
# need (.random_sd_design_block(), .bt_random_effect_unscale_design_spec()):
# per block its name, SD coordinates and the design to rebuild (formula without
# its environment, factor levels, contrasts, column layout), and the zero-row
# typed fitted data that identify logical predictors. Formula states keep it
# with the samples instead of the full design (design matrices, group maps).
# NULL when the design has no random-effect block.
.bt_formula_design_random_unscale_view <- function(design){

  blocks <- .bt_formula_design_random_effects(design)
  if(length(blocks) == 0L){
    return(NULL)
  }

  fields <- c("block_name", "sd_parameter_names", "sd_multiply_by", "term_formula", "xlevels",
              "contrasts", "contrast_matrices", "model_terms", "assign",
              "raw_column_names", "factor_codes")
  blocks <- lapply(blocks, function(block){
    view <- block[intersect(fields, names(block))]
    if(inherits(view$term_formula, "formula")){
      environment(view$term_formula) <- emptyenv()
    }
    # the LKJ unit layout that reads the correlation draws
    if(is.list(block$correlation)){
      view$correlation <- block$correlation[
        intersect(c("type", "unit_columns"), names(block$correlation))
      ]
    }
    # the SD binding that relates the SDs of the columns of a block with an
    # external SD source, and the fitted rows of a row-indexed source
    # (.random_sd_external_relative_sd())
    if(.bt_random_effect_external_sd_block(block)){
      view[c("n_columns", "sd_leaves", "sd_binding")] <- block[c("n_columns", "sd_leaves", "sd_binding")]
      view$n_rows <- .bt_random_effect_fitted_n_rows(block)
    }
    view
  })
  source_data <- design$source_data
  if(is.data.frame(source_data)){
    variables <- unique(unlist(lapply(blocks, function(block){
      if(inherits(block$term_formula, "formula")) all.vars(block$term_formula)
    }), use.names = FALSE))
    source_data <- source_data[0L, intersect(variables, colnames(source_data)), drop = FALSE]
  }else{
    source_data <- NULL
  }

  structure(list(random_effects = blocks, source_data = source_data), class = class(design))
}

# The views of the formula designs of a fit, by formula parameter, for those
# with a random-effect block; NULL when none has one.
.bt_formula_designs_random_unscale_view <- function(designs){

  views <- lapply(designs, .bt_formula_design_random_unscale_view)
  views <- views[!vapply(views, is.null, logical(1))]
  if(length(views) == 0L){
    return(NULL)
  }

  views
}

# Whether pairing coefficient names gives the exact original-scale map of a
# block that is known by its column terms only (no fitted design): every column
# with scaled components needs, for each subset of them whose means do not
# multiply to zero, a column with the same unscaled part and that subset (the
# intercept for the empty subset). Without such a partner, as for an
# interaction `f:x` of a factor with a scaled slope whose margin `x` is not in
# the block, centering induces terms the pairing drops (a fixed-effect map is
# derived from the fitted design instead). Two scaled columns that share one term
# name (the indicator columns of a logical predictor's interaction with a
# scaled slope) have different partners that one name cannot tell apart, so
# such a block is not exact either.
.random_sd_name_map_is_exact <- function(column_terms, formula_scale, prefix){

  scaled_vars <- .formula_scale_strip_prefix(names(formula_scale), prefix)
  structure <- lapply(
    paste0(prefix, "_", column_terms),
    .parse_unscale_term_structure,
    prefix = prefix,
    scaled_vars = scaled_vars
  )
  term_scaled <- lapply(structure, `[[`, "scaled")
  term_unscaled <- vapply(structure, `[[`, character(1), "unscaled_id")

  if(anyDuplicated(column_terms[lengths(term_scaled) > 0L]) > 0L){
    return(FALSE)
  }

  for(source_i in seq_along(structure)){
    source_scaled <- unique(term_scaled[[source_i]])
    for(subset_size in seq_len(length(source_scaled)) - 1L){
      target_sets <- if(subset_size == 0L){
        list(character())
      }else{
        utils::combn(source_scaled, subset_size, simplify = FALSE)
      }
      for(target_scaled in target_sets){
        extra_scaled <- setdiff(source_scaled, target_scaled)
        mean_product <- prod(vapply(paste0(prefix, "_", extra_scaled), function(parameter){
          formula_scale[[parameter]][["mean"]]
        }, numeric(1)))
        if(mean_product == 0){
          next
        }
        target_exists <- any(vapply(seq_along(structure), function(target_i){
          .unscale_ids_match(term_unscaled[[target_i]], term_unscaled[[source_i]]) &&
            length(term_scaled[[target_i]]) == length(target_scaled) &&
            all(term_scaled[[target_i]] %in% target_scaled)
        }, logical(1)))
        if(!target_exists){
          return(FALSE)
        }
      }
    }
  }

  TRUE
}

# The map A from the fitted-scale coefficients of a scaled random-effect block
# to its original-scale coefficients (rows and columns in block column order);
# the covariance of the block transforms as A Sigma A'. With the fitted block
# it is derived from the block's design exactly as the fixed-effect map is
# (.bt_formula_unscale_design_transform()), so a factor that a scaled slope
# interacts with is carried by the design and not by coefficient names. A
# block whose scaled design has no original-scale representation in its own
# columns (a term that would have to be induced, e.g. the implied intercept of
# `(0 + x | g)`) keeps the documented name-paired map, which drops the induced
# terms only when each retained contribution has identical categorical coding
# and no representable contribution is omitted; otherwise it refuses with
# `original_scale_not_representable`. Any other failure propagates. A block whose design is linearly
# dependent has no unique original-scale map (`original_scale_not_identified`):
# a request for original-scale values stops with that condition
# (unidentified = "stop"), while a caller that classifies the block without
# transforming draws (the parameter map) asks for NULL (unidentified =
# "unavailable"). Without the fitted block the map pairs coefficient names. The
# returned matrix is the one map of the block: the draws, the prior law of an SD
# and the catalog read the same retained entries.
.random_sd_unscale_matrix <- function(column_terms, formula_scale, prefix,
                                      random_term = NULL, source_data = NULL,
                                      unidentified = c("stop", "unavailable")){

  unidentified <- match.arg(unidentified)
  spec <- NULL

  if(!is.null(random_term)){
    spec <- .bt_random_effect_unscale_design_spec(random_term, source_data)
    if(!is.null(spec)){
      transform <- tryCatch(
        .bt_formula_unscale_design_transform(spec, formula_scale, prefix),
        BayesTools_formula_transform_unavailable = function(condition){
          if(identical(condition$reason, "original_scale_not_identified") &&
             identical(unidentified, "unavailable")){
            return("unidentified")
          }
          if(!identical(condition$reason, "original_scale_not_representable")){
            stop(condition)
          }
          NULL
        }
      )
      if(identical(transform, "unidentified")){
        return(NULL)
      }
      if(!is.null(transform)){
        if(nrow(transform$matrix) != length(column_terms)){
          .bt_stop_refit_required(
            "Random-effect design metadata for block '", random_term$block_name,
            "' disagree with its SD columns. Refit the model with this version of BayesTools."
          )
        }
        return(unname(transform$matrix))
      }
    }
  }

  M <- .build_unscale_matrix_by_names(
    paste0(prefix, "_", column_terms),
    formula_scale,
    prefix
  )
  if(!is.null(spec) && !.random_sd_fallback_is_certified(M, spec, formula_scale, prefix)){
    .random_sd_block_stop(
      paste0(
        "The original-scale random-effect quantities of block '", random_term$block_name,
        "' of formula parameter '", prefix, "' are unavailable: the missing-term ",
        "fallback mixes categorical coding or omits a representable contribution. ",
        "Use the fitted scale ('transform_scaled = FALSE'), ",
        "or include the needed lower-order terms in the block."
      ),
      prefix = prefix, reason = "original_scale_not_representable",
      block = random_term$block_name,
      terms = .bt_formula_unscale_term_labels(spec, seq_along(spec$assign))
    )
  }
  M
}

# Certify the existing name-paired fallback, never construct a partial map.
# Every structurally nonzero numeric-drop component must be retained once with
# identical categorical coding, or have no representation in its target group.
.random_sd_fallback_is_certified <- function(M, spec, formula_scale, prefix){

  context <- .bt_formula_unscale_design_context(spec, formula_scale, prefix)
  if(!is.matrix(M) || !identical(dim(M), rep(length(spec$assign), 2L)) ||
     ncol(context$C) != nrow(M)){
    .bt_stop_refit_required(
      "Random-effect design metadata disagree with its SD columns. ",
      "Refit the model with this version of BayesTools."
    )
  }
  for(j in seq_along(context$components)){
    for(component in context$components[[j]]){
      columns <- context$groups[[component$target]]
      retained <- columns[M[columns, j] != 0]
      if(length(retained)){
        if(length(retained) != 1L || !identical(context$C[, retained], context$C[, j])){
          return(FALSE)
        }
      }else if(length(columns)){
        represented <- tryCatch(
          {
            .bt_formula_unscale_categorical_coefficients(
              context$C, columns, j, context$categorical_sets, context$data,
              context$categorical_names, spec, prefix, context$coefficient_names
            )
            TRUE
          },
          BayesTools_formula_transform_unavailable = function(condition){
            if(!identical(condition$reason, "original_scale_not_representable")){
              stop(condition)
            }
            FALSE
          }
        )
        if(represented) return(FALSE)
      }
    }
  }
  TRUE
}

# Whether a scaled block keeps the documented name-paired map that drops the
# lower-order terms of the scaled slope (see .random_sd_unscale_matrix()): its
# design is refused as `original_scale_not_representable` and its fallback is
# certified, e.g. the level
# intercepts that `x` induces in `diag(1 + f:x | g)`, which no column of the
# block carries.
.random_sd_block_drops_induced_terms <- function(formula_scale, prefix,
                                                 random_term, source_data = NULL){

  spec <- .bt_random_effect_unscale_design_spec(random_term, source_data)
  if(is.null(spec)){
    return(FALSE)
  }

  missing_terms <- tryCatch(
    {
      .bt_formula_unscale_design_transform(spec, formula_scale, prefix)
      FALSE
    },
    BayesTools_formula_transform_unavailable = function(condition){
      identical(condition$reason, "original_scale_not_representable")
    }
  )
  if(!missing_terms) return(FALSE)
  groups <- .random_sd_column_unscale_groups(
    .bt_random_effect_unscale_leaf_names(random_term), formula_scale, prefix
  )
  if(length(groups) != 1L) return(FALSE)
  tryCatch(
    {
      .random_sd_unscale_matrix(groups[[1L]]$column_terms, formula_scale, prefix,
        random_term, source_data)
      TRUE
    },
    BayesTools_formula_transform_unavailable = function(condition){
      if(!identical(condition$reason, "original_scale_not_representable")) stop(condition)
      FALSE
    }
  )
}

# The columns of a block whose original-scale meaning the name-paired fallback
# map (.random_sd_unscale_matrix()) cannot carry. Centering a scaled slope of a
# column adds its contribution to the numeric group that drops the slope (the
# intercept group for `f:x`, the `z` group for `f:x:z`); when the fallback map
# has no entry for the column in that group, no column of the group represents
# the contribution, and the columns of the group coded on a subset of the
# categorical variables of the source column would have to absorb it. Their
# SDs, variances, correlations and raw coordinates are not the original-scale
# quantities. Exact maps and blocks without a dropped contribution have none.
# Returns the column indices (integer(0) when every column is represented).
.random_sd_block_unrepresented_columns <- function(formula_scale, prefix,
                                                   random_term, source_data = NULL){

  if(!.random_sd_block_drops_induced_terms(formula_scale, prefix, random_term, source_data)){
    return(integer())
  }
  spec <- .bt_random_effect_unscale_design_spec(random_term, source_data)
  context <- .bt_formula_unscale_design_context(spec, formula_scale, prefix)
  group <- .random_sd_column_unscale_groups(
    .bt_random_effect_unscale_leaf_names(random_term), formula_scale, prefix
  )[[1L]]
  map <- .random_sd_unscale_matrix(group$column_terms, formula_scale, prefix,
    random_term, source_data)

  affected <- integer()
  for(j in seq_along(context$components)){
    for(component in context$components[[j]]){
      if(length(component$dropped) == 0L) next
      columns <- context$groups[[component$target]]
      if(length(columns) == 0L || any(map[columns, j] != 0)) next
      columns <- columns[vapply(columns, function(k){
        all(context$categorical_sets[[k]] %in% context$categorical_sets[[j]])
      }, logical(1))]
      affected <- c(affected, columns)
    }
  }

  sort(unique(unname(affected)))
}

# The unscale-design specification of a fitted random-effect block, in the
# format of .bt_formula_unscale_design_spec(): the block's formula (with its
# own intercept control), factor levels and concrete contrasts, the codes of
# its terms (.bt_random_term_factor_codes()) and the contrasts the block
# recorded for its logical predictors when they are not the treatment coding
# (.bt_formula_recorded_logical_contrasts()), with which the block builder
# rebuilds its design, and its fitted column layout. The variables of the
# block that are not factors are the
# continuous ones; those named in 'formula_scale' are the scaled ones, and
# logical predictors are those that are logical in the fitted source data.
# NULL for a block record without a design to rebuild.
.bt_random_effect_unscale_design_spec <- function(random_term, source_data = NULL){

  if(!inherits(random_term$term_formula, "formula") ||
     is.null(random_term$model_terms) || is.null(random_term$assign) ||
     is.null(random_term$raw_column_names)){
    return(NULL)
  }

  variables <- all.vars(random_term$term_formula)
  factors <- intersect(names(random_term$xlevels), variables)
  factor_levels <- lapply(factors, function(factor_name){
    as.character(random_term$xlevels[[factor_name]])
  })
  names(factor_levels) <- factors
  factor_ordered <- vapply(factors, function(factor_name) FALSE, logical(1))
  names(factor_ordered) <- factors
  contrast_matrices <- random_term$contrast_matrices[factors]
  names(contrast_matrices) <- factors
  continuous <- setdiff(variables, factors)
  continuous_logical <- vapply(continuous, function(predictor){
    is.data.frame(source_data) && is.logical(source_data[[predictor]])
  }, logical(1))
  names(continuous_logical) <- continuous
  formula <- random_term$term_formula
  environment(formula) <- emptyenv()

  spec <- list(
    schema_version     = .bt_formula_unscale_design_spec_version,
    formula            = formula,
    continuous         = continuous,
    continuous_logical = continuous_logical,
    factor_levels      = factor_levels,
    factor_ordered     = factor_ordered,
    contrast_matrices  = contrast_matrices,
    model_terms        = as.character(random_term$model_terms),
    assign             = as.integer(random_term$assign),
    raw_column_names   = as.character(random_term$raw_column_names),
    multipliers        = stats::setNames(list(), character()),
    state_constants    = stats::setNames(numeric(), character()),
    owner_scope        = "compiler",
    complete           = FALSE,
    random_block       = TRUE,
    block_name         = as.character(random_term$block_name),
    factor_codes       = .bt_random_term_factor_codes(random_term)
  )
  spec$logical_contrasts <- .bt_formula_recorded_logical_contrasts(random_term$contrasts, continuous)

  spec
}

# The one zero rule of the original-scale map of a random-effect block (the
# unscale matrix): an entry is zero exactly when the matrix that the draws use
# (.random_sd_unscale_matrix()) holds an exact zero there, so the draws and
# every classification of the map read the same zeros. Every retained nonzero
# entry, however small beside the largest of its row, enters the draws and so
# counts here. The rows of the matrix decide
# which fitted SDs an original-scale SD reads (the catalog support and its
# exactness, the prior law of a correlation) and whether it is a pure rescaling
# (.random_sd_original_scale_laws()). Returns a logical vector, all FALSE for an
# all-zero row.
.random_sd_unscale_row_nonzero <- function(row){

  row != 0
}

# The relation of the original-scale random-effect SDs of the scaled blocks of
# one formula parameter to their fitted SDs, for the prior law of an SD (see
# .prior_density_context_random_sd_scale()). The original-scale SD of a design
# column is a pure rescaling of its fitted SD when its row of the block's
# original-scale map (.random_sd_unscale_matrix(), the matrix the draws use)
# has exactly one nonzero entry, on its own coordinate; that entry c is the
# scale, and the original-scale law is the fitted SD's law rescaled by |c|.
# An entry counts as zero by the one rule of .random_sd_unscale_row_nonzero():
# exactly the zeros of the matrix the draws use. A retained nonzero entry of
# any size makes a composite, including one induced by a numerically nonzero
# mean after centering by subtraction. Small predictor units alone can make
# such an entry consequential, so no additional magnitude threshold is safe. A
# shared leaf is a pure rescaling only when every column of the leaf is, with
# the same |c|. Any other SD (e.g. an intercept SD combined with the SD of a
# non-centered scaled slope) is a composite of several fitted SDs.
#
# Returns the SD coordinates of the blocks with a scaled column: 'scale', the
# |c| of the pure ones (a named numeric), 'refused', the cause of the others (a
# named character): "random_effect_design_unavailable" for a block without a
# fitted design in 'design' (the part of the formula design of the parameter
# that .bt_formula_design_random_unscale_view() keeps), and
# "random_sd_prior_law_unavailable" for a composite, and
# "original_scale_not_identified" for a block whose linearly dependent design
# has no unique original-scale map, "original_scale_not_representable" for an
# uncertified missing-term fallback, and 'blocks', the block
# name of every one of these coordinates. The SDs of blocks without a scaled
# column, and of structured blocks, are in none of them: their fitted law is
# the original-scale law.
.random_sd_original_scale_laws <- function(parameter_scale, prefix, design = NULL){

  # every SD of a block asks for the laws of its block: the session memo keeps
  # the laws of the inputs it recognises as identical()
  .bt_content_memo(
    "random_sd_original_scale_laws",
    list(parameter_scale, prefix, design),
    function() .random_sd_original_scale_laws_build(parameter_scale, prefix, design)
  )
}

.random_sd_original_scale_laws_build <- function(parameter_scale, prefix, design){

  scale <- stats::setNames(numeric(), character())
  refused <- blocks <- stats::setNames(character(), character())
  leaves <- attr(parameter_scale, "random_effect_sd_leaves", exact = TRUE)
  if(is.null(leaves) || length(leaves) == 0L){
    return(list(scale = scale, refused = refused, blocks = blocks))
  }

  leaf_names <- unique(unlist(lapply(leaves, function(block){
    as.character(block$leaf_names)
  }), use.names = FALSE))
  groups <- .random_sd_column_unscale_groups(leaf_names, parameter_scale, prefix)
  for(group in groups){
    if(isTRUE(group$external_sd)){
      # a block with an external SD source has no SD parameters of its own
      next
    }
    blocks[group$leaf_names] <- group$group_key
    block <- .random_sd_design_block(design, group$group_key, group$leaf_names)
    if(is.null(block) ||
       is.null(.bt_random_effect_unscale_design_spec(block, design$source_data))){
      refused[group$leaf_names] <- "random_effect_design_unavailable"
      next
    }

    A <- tryCatch(.random_sd_unscale_matrix(
      column_terms = group$column_terms,
      formula_scale = parameter_scale,
      prefix = prefix,
      random_term = block,
      source_data = design$source_data,
      unidentified = "unavailable"
    ), BayesTools_formula_transform_unavailable = function(condition){
      if(!identical(condition$reason, "original_scale_not_representable")) stop(condition)
      condition
    })
    if(inherits(A, "BayesTools_formula_transform_unavailable")){
      refused[group$leaf_names] <- A$reason
      next
    }
    if(is.null(A)){
      # a linearly dependent block design: the SDs are composites without an
      # original-scale law, refused when original-scale values are requested
      refused[group$leaf_names] <- "original_scale_not_identified"
      next
    }
    column_scale <- vapply(seq_len(nrow(A)), function(row){
      if(identical(unname(which(.random_sd_unscale_row_nonzero(A[row, ]))), row)){
        abs(A[row, row])
      }else{
        NA_real_
      }
    }, numeric(1))
    for(leaf in unique(group$leaf_names_by_column)){
      leaf_scale <- column_scale[group$leaf_names_by_column == leaf]
      if(anyNA(leaf_scale) || !isTRUE(all.equal(
        leaf_scale, rep(leaf_scale[1L], length(leaf_scale)),
        tolerance = 1e-12, scale = max(leaf_scale)
      ))){
        refused[leaf] <- "random_sd_prior_law_unavailable"
      }else{
        scale[leaf] <- leaf_scale[1L]
      }
    }
  }

  list(scale = scale, refused = refused, blocks = blocks)
}

.random_sd_shared_leaf_is_invariant <- function(
    M, leaf_names_by_column, target_columns, correlated){

  if(isTRUE(correlated)){
    # In a correlated block, the columns of the leaf keep one SD (and an
    # exchangeable unit its identity correlation block) when each is its own
    # fitted column rescaled by one common factor.
    factors <- vapply(target_columns, function(column){
      nonzero <- unname(which(.random_sd_unscale_row_nonzero(M[column, ])))
      if(identical(nonzero, column)) M[column, column] else NA_real_
    }, numeric(1))
    return(!anyNA(factors) && isTRUE(all.equal(
      factors, rep(factors[[1L]], length(factors)),
      tolerance = 1e-12, scale = max(abs(factors))
    )))
  }
  leaf_names <- unique(leaf_names_by_column)
  variance_weights <- vapply(leaf_names, function(leaf_name){
    rowSums(M[, leaf_names_by_column == leaf_name, drop = FALSE]^2)
  }, numeric(nrow(M)))
  variance_weights <- matrix(
    variance_weights,
    nrow = nrow(M),
    dimnames = list(NULL, leaf_names)
  )
  # For an uncorrelated source-coefficient block, a target variance sums each
  # source SD leaf's weight times its squared SD. Compare each leaf on its own
  # scale: a small unequal weight on one leaf
  # cannot be hidden by a larger weight on a different leaf. Numerical
  # categorical recoding can round equal nonzero weights by a few ulps.
  target_weights <- variance_weights[target_columns, , drop = FALSE]
  first_weights <- unname(target_weights[1L, , drop = TRUE])
  all(vapply(seq_len(nrow(target_weights)), function(i){
    weights <- unname(target_weights[i, , drop = TRUE])
    all(vapply(seq_along(weights), function(j){
      if(isTRUE((weights[j] == 0) != (first_weights[j] == 0))) return(FALSE)
      if(isTRUE(weights[j] == 0 && first_weights[j] == 0)) return(TRUE)
      isTRUE(all.equal(weights[j], first_weights[j], tolerance = 1e-12,
        scale = max(abs(c(weights[j], first_weights[j])))))
    }, logical(1)))
  }, logical(1)))
}

# Original-scale correlation matrix of one draw from its transformed
# covariance. A correlation is defined whenever both SDs are positive,
# including a singular covariance (perfect correlation); entries of a
# coefficient with a zero SD are missing. Rounding can push a perfect
# correlation just beyond +-1, which is set to +-1; a larger excess signals an
# inconsistent covariance.
.random_sd_transformed_correlation <- function(covariance, sd, group_key,
                                               tolerance = 1e-8){

  n_terms <- length(sd)
  correlation <- matrix(NA_real_, nrow = n_terms, ncol = n_terms)
  positive <- !is.na(sd) & is.finite(sd) & sd > 0
  if(!any(positive)){
    return(correlation)
  }

  correlation[positive, positive] <- covariance[positive, positive, drop = FALSE] /
    tcrossprod(sd[positive])
  diag(correlation)[positive] <- 1
  excess <- abs(correlation) - 1
  if(any(excess > tolerance, na.rm = TRUE)){
    stop(
      "Internal error: an original-scale random-effect correlation of block '",
      group_key, "' exceeds 1 in absolute value by ",
      signif(max(excess, na.rm = TRUE), 3), ".",
      call. = FALSE
    )
  }
  rounded <- !is.na(excess) & excess > 0
  correlation[rounded] <- sign(correlation[rounded])

  correlation
}

# Double-precision range edge. The original-scale SDs are formed from the
# squares of the fitted-scale SDs, so finite positive SDs beyond about 1e154
# overflow to Inf and SDs below about 1e-154 underflow to an exact zero. Such a
# draw is refused instead of returning an infinite or zero SD; no rescaling is
# attempted. A zero cannot be told from an exact cancellation under a
# correlation, so only the uncorrelated transform checks for it
# (`check_zero`). `quantity` names the checked transformed quantity in the
# refusal ("variance" when `transformed_sd` holds the squared SDs).
.random_sd_check_range <- function(source_sd, M, transformed_sd, group_key,
                                   check_zero = TRUE, quantity = "SD",
                                   prefix = NULL, terms = character()){

  finite_source <- rowSums(!is.finite(source_sd)) == 0L
  lost <- rowSums(!is.finite(transformed_sd)) > 0L
  if(isTRUE(check_zero)){
    declared <- (source_sd > 0) %*% t(M != 0) > 0
    declared[is.na(declared)] <- FALSE
    lost <- lost | rowSums(declared & !is.na(transformed_sd) &
                             transformed_sd == 0) > 0L
  }
  lost <- finite_source & lost
  if(any(lost)){
    .random_sd_block_stop(
      paste0(
        "Original-scale random-effect ", quantity, "s of block '", group_key,
        "' are unavailable: the transformed ", quantity, " of ", sum(lost), " draw",
        if(sum(lost) > 1L) "s" else "",
        " is not representable in double precision although the fitted-scale ",
        "SDs are finite. Rescale the response or predictors so that the ",
        "random-effect SDs are well within 1e-150 to 1e150."
      ),
      prefix = prefix, reason = "nonfinite_transform", block = group_key,
      terms = terms, draws = which(lost)
    )
  }

  invisible(TRUE)
}

# A zero source SD makes the original-scale covariance M S M' singular. The
# transformed correlation cannot decide this reliably: a perfect correlation
# can round to just inside +-1, where chol() succeeds.
.random_sd_nonzero_source_sd <- function(source_sd){

  rowSums(!is.finite(source_sd) | source_sd == 0) == 0L
}

.random_sd_assign_transformed_correlation <- function(posterior, prefix,
                                                      group_key,
                                                      correlation,
                                                      nonzero_source_sd,
                                                      lkj_layout = NULL){

  n_terms <- dim(correlation)[2L]
  if(is.null(lkj_layout)){
    lkj_layout <- .bt_lkj_layout(n_terms)
  }

  R_names <- .random_sd_correlation_matrix_names(
    prefix = prefix,
    group_key = group_key,
    suffix = "_xRE_CORx_R",
    n_terms = n_terms
  )
  L_names <- .random_sd_correlation_matrix_names(
    prefix = prefix,
    group_key = group_key,
    suffix = "_xRE_CORx_L",
    n_terms = n_terms
  )

  u_names <- .random_sd_lkj_primitive_names(
    prefix = prefix,
    group_key = group_key,
    n_terms = n_terms,
    lkj_layout = lkj_layout
  )
  cpc_names <- sub("_lkj_u[", "_lkj_cpc[", u_names, fixed = TRUE)

  has_R <- all(as.vector(R_names) %in% colnames(posterior))
  has_L <- all(as.vector(L_names) %in% colnames(posterior))
  # Monitored LKJ primitives define the Cholesky factor preferred by the
  # reconstruction evaluators; they (and their monitored canonical partial
  # correlations, cpc = 2u - 1) are rewritten from the transformed factor.
  has_u <- length(u_names) > 0L && all(u_names %in% colnames(posterior))
  has_cpc <- length(cpc_names) > 0L && all(cpc_names %in% colnames(posterior))
  if(!has_R && !has_L && !has_u && !has_cpc){
    return(posterior)
  }

  # Correlation entries are defined whenever both SDs are positive, singular
  # draws included.
  if(has_R){
    for(row in seq_len(n_terms)){
      for(column in seq_len(n_terms)){
        posterior[, R_names[row, column]] <- correlation[, row, column]
      }
    }
  }
  if(!has_L && !has_u && !has_cpc){
    return(posterior)
  }

  # The Cholesky factor and the LKJ primitives parameterize positive-definite
  # correlation matrices. Draws with a zero SD, or with a singular (perfect)
  # correlation from a zero source SD, leave them missing.
  if(has_L){
    posterior[, as.vector(L_names)] <- NA_real_
  }
  if(has_u){
    posterior[, u_names] <- NA_real_
  }
  if(has_cpc){
    posterior[, cpc_names] <- NA_real_
  }
  valid_draw <- rep(FALSE, dim(correlation)[1L])
  L <- array(NA_real_, dim = dim(correlation))
  for(draw_i in seq_len(dim(correlation)[1L])){
    if(!nonzero_source_sd[draw_i] ||
       !all(is.finite(correlation[draw_i, , ]))){
      next
    }
    this_L <- try(t(chol(correlation[draw_i, , ])), silent = TRUE)
    if(inherits(this_L, "try-error")){
      next
    }
    L[draw_i, , ] <- this_L
    valid_draw[draw_i] <- TRUE
  }
  if(!any(valid_draw)){
    return(posterior)
  }

  if(has_L){
    for(row in seq_len(n_terms)){
      for(column in seq_len(n_terms)){
        posterior[valid_draw, L_names[row, column]] <-
          L[valid_draw, row, column]
      }
    }
  }
  if(has_u || has_cpc){
    u <- .bt_lkj_layout_L_to_u(
      L[valid_draw, , , drop = FALSE],
      lkj_layout
    )
    if(has_u){
      posterior[valid_draw, u_names] <- u
    }
    if(has_cpc){
      posterior[valid_draw, cpc_names] <- .bt_dnode_lkj_cpc(u)
    }
  }

  posterior
}

# The free LKJ primitives of a block (lkj_layout: its .bt_lkj_layout(), the
# identity layout by default).
.random_sd_lkj_primitive_names <- function(prefix, group_key, n_terms,
                                           lkj_layout = NULL){

  if(n_terms * (n_terms - 1L) / 2L < 1L){
    return(character())
  }
  if(is.null(lkj_layout)){
    lkj_layout <- .bt_lkj_layout(n_terms)
  }

  paste0(prefix, "__xREx__", group_key, "_xRE_CORx_lkj_u[", lkj_layout$free_pairs, "]")
}

# The LKJ unit layout of the fitted block that owns an SD group (NULL without
# a fitted design, or for a block without LKJ correlation: the identity layout).
.random_sd_lkj_layout <- function(random_term, n_terms){

  if(n_terms < 2L){
    return(NULL)
  }
  correlation <- if(is.list(random_term)) random_term$correlation
  if(!is.list(correlation) || !identical(correlation$type, "lkj")){
    return(NULL)
  }

  .bt_random_effect_lkj_layout(
    random_term,
    n_terms,
    context = "Random-effect SD unscaling metadata"
  )
}

.random_sd_correlation_matrix_names <- function(prefix, group_key, suffix,
                                                n_terms){

  stem <- paste0(prefix, "__xREx__", group_key, suffix)
  outer(
    seq_len(n_terms),
    seq_len(n_terms),
    Vectorize(function(row, column){
      paste0(stem, "[", row, ",", column, "]")
    })
  )
}

.random_sd_column_unscale_groups <- function(random_sd_cols, formula_scale,
                                             prefix){

  sd_leaves <- attr(formula_scale, "random_effect_sd_leaves", exact = TRUE)
  if(is.null(sd_leaves)){
    return(NULL)
  }

  scaled_vars <- .formula_scale_strip_prefix(names(formula_scale), prefix)
  groups <- list()
  leaf_keys <- names(sd_leaves)
  if(is.null(leaf_keys)){
    leaf_keys <- rep("", length(sd_leaves))
  }
  for(i in seq_along(sd_leaves)){
    group <- .random_sd_column_unscale_group(
      leaves = sd_leaves[[i]],
      leaf_key = leaf_keys[[i]],
      random_sd_cols = random_sd_cols,
      scaled_vars = scaled_vars,
      prefix = prefix
    )
    if(is.null(group)){
      next
    }
    groups[[length(groups) + 1L]] <- group
  }

  groups
}

.random_sd_column_unscale_group <- function(leaves, leaf_key, random_sd_cols,
                                            scaled_vars, prefix){

  if(.random_sd_structured_leaves(leaves)){
    return(NULL)
  }

  if(is.null(leaves$leaf_names_by_column) ||
     is.null(leaves$leaf_terms_by_column) ||
     is.null(leaves$leaf_names)){
    return(NULL)
  }

  leaf_names_by_column <- as.character(leaves$leaf_names_by_column)
  column_terms <- as.character(leaves$leaf_terms_by_column)
  leaf_names <- as.character(leaves$leaf_names)

  if(length(leaf_names_by_column) == 0L ||
     length(column_terms) != length(leaf_names_by_column)){
    return(NULL)
  }

  # The leaves of a block with an external SD source are not SD draws
  # (.bt_random_effect_scale_sd_leaves()): the block is requested by its
  # leaves or by its correlation coordinates, and has no SD to complete.
  external <- isTRUE(leaves$external_sd)
  available_leaf_names <- if(external) leaf_names else leaf_names[leaf_names %in% random_sd_cols]
  if(length(available_leaf_names) == 0L){
    return(NULL)
  }

  homogeneous <- !is.null(leaves$leaf_terms) &&
    identical(unique(unname(as.character(leaves$leaf_terms))), "sd")
  if(.random_sd_homogeneous_scaled_block(leaves, scaled_vars)){
    .random_sd_homogeneous_scaled_stop(available_leaf_names, parameter = prefix)
  }
  if(isTRUE(homogeneous) && !is.null(leaves$column_names)){
    column_terms <- vapply(
      leaves$column_names,
      .random_sd_term_from_column_name,
      character(1)
    )
  }
  scaled_columns <- vapply(
    column_terms,
    .random_sd_term_uses_scaled_var,
    logical(1),
    scaled_vars = scaled_vars
  )

  if(!any(scaled_columns)){
    return(NULL)
  }

  group_key <- .random_sd_group_key_from_leaf_key(
    leaf_key = leaf_key,
    leaf_names = leaf_names,
    column_terms = column_terms,
    prefix = prefix
  )
  if(external && !any(leaf_names %in% random_sd_cols) &&
     !any(startsWith(random_sd_cols, paste0(prefix, "__xREx__", group_key, "_xRE_CORx_")))){
    return(NULL)
  }
  missing_leaf_names <- if(!external) setdiff(leaf_names, random_sd_cols)
  if(length(missing_leaf_names) > 0L){
    .random_sd_block_stop(
      paste0(
        "Random-effect SD unscaling for block '", group_key,
        "' requires all SD columns from the block. Missing: ",
        paste0("'", missing_leaf_names, "'", collapse = ", "),
        "."
      ),
      prefix      = prefix,
      reason      = "random_effect_block_incomplete",
      block       = group_key,
      terms       = column_terms[leaf_names_by_column %in% missing_leaf_names],
      coordinates = missing_leaf_names
    )
  }

  group <- list(
    group_key = group_key,
    leaf_names = leaf_names,
    leaf_names_by_column = leaf_names_by_column,
    column_terms = column_terms,
    # the 'multiply_by' multiplier of each column's SD, recorded by a block
    # that has one (.random_sd_multiplier_rows_certified())
    sd_multiply_by = leaves$sd_multiply_by
  )
  if(external){
    group$external_sd <- TRUE
  }

  group
}

.random_sd_structured_leaves <- function(leaves){

  random_structure <- leaves$random_structure
  !is.null(random_structure) &&
    length(random_structure) == 1L &&
    random_structure %in% c("cs", "hcs", "ar1", "car", "har")
}

.random_sd_group_key_from_leaf_key <- function(leaf_key, leaf_names,
                                               column_terms, prefix){

  if(!is.null(leaf_key) && length(leaf_key) == 1L &&
     !is.na(leaf_key) && nzchar(leaf_key)){
    return(sub("^__xREx__", "", leaf_key))
  }

  term_map <- stats::setNames(column_terms[seq_along(leaf_names)], leaf_names)
  .random_sd_group_key(
    col = leaf_names[[1L]],
    term_map = term_map,
    prefix = prefix
  )
}

# A homogeneous block shares one SD leaf among all its columns. With a column
# of a scaled predictor the columns transform to different original-scale SDs,
# which the shared leaf cannot carry, so the block has no original-scale SD.
# Structured blocks (which use unscaled data) and blocks whose SD is an
# external or row source (their leaves are not the homogeneous 'sd' leaf) are
# not covered; neither is a single-column block.
.random_sd_homogeneous_scaled_block <- function(leaves, scaled_vars){

  if(.random_sd_structured_leaves(leaves) || is.null(leaves$leaf_terms) ||
     !identical(unique(unname(as.character(leaves$leaf_terms))), "sd")){
    return(FALSE)
  }
  column_terms <- if(!is.null(leaves$column_names)){
    vapply(leaves$column_names, .random_sd_term_from_column_name, character(1))
  }else{
    as.character(leaves$leaf_terms_by_column)
  }
  length(column_terms) > 1L && any(vapply(
    column_terms,
    .random_sd_term_uses_scaled_var,
    logical(1),
    scaled_vars = scaled_vars
  ))
}

# The refusal of JAGS_formula() and of the unscaling of hand-built metadata:
# BayesTools_formula_transform_unavailable, reason "homogeneous_scaled_block",
# coordinates the shared SD leaves. The remedy holds in both: a structure with
# one SD per column, or a slope that is not standardized.
.random_sd_homogeneous_scaled_stop <- function(leaf_names, parameter){

  leaf_names <- unique(leaf_names)
  .bt_formula_transform_stop(
    paste0(
      "Cannot unscale homogeneous random-effect SD '",
      paste(leaf_names, collapse = "', '"),
      "' because its block contains scaled random-slope columns, which one ",
      "shared SD cannot represent. Use a heterogeneous random-effect SD ",
      "structure (for example diag() or us()), or do not standardize the slope ",
      "with 'formula_scale'."
    ),
    parameter   = parameter,
    reason      = "homogeneous_scaled_block",
    coordinates = leaf_names
  )
}

.random_sd_term_from_column_name <- function(column_name){

  if(identical(column_name, "(Intercept)")){
    return("intercept")
  }

  column_name
}

.random_sd_term_uses_scaled_var <- function(term, scaled_vars){

  if(length(scaled_vars) == 0L || identical(term, "intercept")){
    return(FALSE)
  }

  term <- sub("(\\[[^]]+\\]|\\{[^}]+\\})$", "", term)
  components <- .bt_random_effect_term_components(term)
  any(components %in% scaled_vars)
}

.random_sd_group_key <- function(col, term_map, prefix){

  base_col <- sub("\\[[^]]+\\]$", "", col)
  rest <- .formula_scale_strip_prefix(base_col, prefix, "__xREx__")
  term <- unname(term_map[[col]])
  term_core <- gsub("\\[[^]]+\\]|\\{[^}]+\\}", "", term)
  .random_sd_strip_term_suffix(rest, term_core)
}

.random_sd_strip_term_suffix <- function(x, term){

  suffix <- paste0("_", term)
  if(endsWith(x, suffix)){
    return(substr(x, 1L, nchar(x) - nchar(suffix)))
  }

  x
}

.random_sd_correlation_required_groups <- function(formula_scale, prefix,
                                                   correlation_required_groups = NULL){

  required <- character()
  metadata <- attr(formula_scale, "random_effect_correlation_required")
  if(!is.null(metadata)){
    if(is.logical(metadata)){
      if(!is.null(names(metadata))){
        metadata <- names(metadata)[metadata]
      }else{
        metadata <- character()
      }
    }
    required <- c(required, as.character(metadata))
  }
  if(!is.null(correlation_required_groups)){
    required <- c(required, as.character(correlation_required_groups))
  }
  required <- required[!is.na(required) & nzchar(required)]
  if(length(required) == 0L){
    return(character())
  }

  required <- .formula_scale_strip_prefix(required, prefix, "__xREx__")
  required <- sub("^__xREx__", "", required)
  unique(required)
}

.random_sd_correlation_draws <- function(posterior, prefix, group_key, n_terms,
                                         required = FALSE, lkj_layout = NULL,
                                         terms = character()){

  if(n_terms < 2L){
    return(NULL)
  }
  if(is.null(lkj_layout)){
    lkj_layout <- .bt_lkj_layout(n_terms)
  }

  stem <- paste0(prefix, "__xREx__", group_key)
  R_names <- outer(
    seq_len(n_terms),
    seq_len(n_terms),
    Vectorize(function(row, column){
      paste0(stem, "_xRE_CORx_R[", row, ",", column, "]")
    })
  )
  R_present <- as.vector(R_names) %in% colnames(posterior)

  L_names <- outer(
    seq_len(n_terms),
    seq_len(n_terms),
    Vectorize(function(row, column){
      paste0(stem, "_xRE_CORx_L[", row, ",", column, "]")
    })
  )
  L_present <- as.vector(L_names) %in% colnames(posterior)

  # an incomplete matrix is refused as an incomplete block
  # (.random_sd_column_unscale_group())
  if(any(R_present) && !all(R_present)){
    .random_sd_block_stop(
      paste0(
        "Random-effect correlation samples are incomplete for block '",
        group_key,
        "'. Expected a complete random-effect correlation matrix."
      ),
      prefix = prefix, reason = "random_effect_block_incomplete",
      block = group_key, terms = terms,
      coordinates = as.vector(R_names)[!R_present]
    )
  }
  if(any(L_present) && !all(L_present)){
    .random_sd_block_stop(
      paste0(
        "Random-effect Cholesky samples are incomplete for block '",
        group_key,
        "'. Expected a complete random-effect Cholesky matrix."
      ),
      prefix = prefix, reason = "random_effect_block_incomplete",
      block = group_key, terms = terms,
      coordinates = as.vector(L_names)[!L_present]
    )
  }

  if(all(R_present)){
    out <- array(NA_real_, dim = c(nrow(posterior), n_terms, n_terms))
    for(row in seq_len(n_terms)){
      for(column in seq_len(n_terms)){
        out[, row, column] <- posterior[, R_names[row, column]]
      }
    }
    return(out)
  }

  u_names <- .random_sd_lkj_primitive_names(
    prefix = prefix,
    group_key = group_key,
    n_terms = n_terms,
    lkj_layout = lkj_layout
  )
  u_present <- u_names %in% colnames(posterior)
  if(all(u_present) && (!any(L_present) || !.bt_lkj_layout_identity_order(lkj_layout))){
    # Only the LKJ primitives are available (e.g., prior draws or fits without
    # monitored correlation matrices), or the vine of an exchangeable unit is
    # reordered: the correlation of the 'lkj' node, which keeps the exact
    # identity block of the unit (L L' of the design-order factor holds it only
    # up to rounding).
    return(.bt_dnode_lkj_correlation(
      posterior[, u_names, drop = FALSE],
      K = n_terms,
      layout = lkj_layout
    ))
  }

  if(!all(L_present)){
    if(isTRUE(required)){
      .random_sd_block_stop(
        paste0(
          "Random-effect SD unscaling requires random-effect correlation samples for block '",
          group_key,
          "'. Expected monitored correlation or Cholesky coordinates."
        ),
        prefix = prefix, reason = "random_effect_block_incomplete",
        block = group_key, terms = terms
      )
    }
    return(NULL)
  }

  L <- array(NA_real_, dim = c(nrow(posterior), n_terms, n_terms))
  for(row in seq_len(n_terms)){
    for(column in seq_len(n_terms)){
      L[, row, column] <- posterior[, L_names[row, column]]
    }
  }

  .bt_lkj_cholesky_L_to_R(L)
}
