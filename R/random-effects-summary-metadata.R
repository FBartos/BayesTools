.bt_random_effect_summary_rho_samples <- function(random_term, model_samples){

  structure <- .bt_random_effect_summary_term_structure(random_term)
  correlation <- .bt_random_effect_correlation_metadata(
    random_term,
    structure = structure,
    context = "Random-effect summary metadata"
  )
  if(is.null(correlation) || !identical(correlation$type, "rho")){
    return(NULL)
  }

  .bt_random_effect_rho_draws(
    random_term = random_term,
    posterior = model_samples,
    missing = "error",
    out_of_support = "error",
    context = "Random-effect summary metadata"
  )
}

.bt_random_effect_summary_missing_correlation_stop <- function(random_term){

  stop(
    "Random-effect summary samples are missing or invalid canonical correlation coordinates for block '",
    random_term$block_name,
    "'. Expected monitored Cholesky, LKJ primitive, or scalar correlation coordinates.",
    call. = FALSE
  )
}

.bt_random_effect_summary_sd_components <- function(random_term, sd_names){

  leaves <- random_term$sd_leaves
  if(!inherits(leaves, "BayesTools_random_effect_sd_leaves") ||
     is.null(leaves$leaf_terms)){
    stop(
      "Random-effect summary metadata for block '",
      random_term$block_name,
      "' are missing canonical 'random_term$sd_leaves'.",
      call. = FALSE
    )
  }
  out <- unname(leaves$leaf_terms[sd_names])
  if(anyNA(out)){
    stop(
      "Random-effect summary metadata for block '",
      random_term$block_name,
      "' do not map every SD coordinate to a semantic component.",
      call. = FALSE
    )
  }
  structure <- .bt_random_effect_summary_term_structure(random_term)
  shared <- structure %in% c("id", "cs", "ar1", "car") ||
    (identical(structure, "diag") && isTRUE(random_term$homogeneous_sd))
  if(shared && length(out) == 1L){
    out <- "shared"
  }
  .bt_random_effect_summary_display_components(random_term, out)
}

.bt_random_effect_summary_normalize_components <- function(components){

  components <- gsub("__xXx__", ":", components, fixed = TRUE)
  components[components == "(Intercept)"] <- "intercept"
  components
}

.bt_random_effect_semantic_name <- function(parameter, owner, quantity,
                                            arguments = character(),
                                            formula_prefix = TRUE){

  quantity_label <- .bt_random_effect_semantic_quantity_name(
    quantity,
    arguments
  )
  prefix <- .bt_random_effect_summary_formula_prefix(
    parameter,
    formula_prefix
  )
  owner_prefix <- if(nzchar(owner)) paste0(owner, ": ") else ""
  paste0(prefix, owner_prefix, quantity_label)
}

.bt_random_effect_allocation_public_name <- function(allocation){

  display_name <- allocation$display_name
  if(is.character(display_name) && length(display_name) == 1L &&
     !is.na(display_name)){
    return(display_name)
  }

  allocation$label
}

.bt_random_effect_semantic_quantity_name <- function(quantity,
                                                     arguments = character()){

  arguments <- as.character(arguments)
  arguments <- arguments[!is.na(arguments) & nzchar(arguments)]
  if(length(arguments) == 0L){
    return(quantity)
  }

  paste0(quantity, "(", paste(arguments, collapse = ","), ")")
}

.bt_random_effect_semantic_sd_arguments <- function(component){

  if(identical(component, "shared")) character() else component
}

.bt_random_effect_semantic_sd_display_arguments <- function(random_term,
                                                            component){

  arguments <- .bt_random_effect_semantic_sd_arguments(component)
  sd_names <- unique(random_term$sd_parameter_names)
  sd_names <- sd_names[!is.na(sd_names)]
  if(length(sd_names) == 1L && identical(arguments, "intercept")){
    return(character())
  }

  arguments
}

.bt_random_effect_summary_display_components <- function(random_term, components){

  components <- .bt_random_effect_summary_normalize_components(components)

  index <- random_term$structured_index
  if(is.null(index) || is.null(index$name) || is.null(index$label) ||
     identical(index$name, index$label)){
    return(components)
  }

  index_name <- as.character(index$name)
  index_label <- as.character(index$label)
  replace <- components == index_name | startsWith(components, paste0(index_name, "["))
  components[replace] <- paste0(
    index_label,
    substr(components[replace], nchar(index_name) + 1L, nchar(components[replace]))
  )
  components
}

.bt_random_effect_summary_unscale_sd_fallback <- function(values, sd_names,
                                                          parameter,
                                                          formula_scale,
                                                          formula_design = NULL,
                                                          shared_leaf = "stop",
                                                          multiplier_state = NULL,
                                                          apply_modifiers){

  if(is.null(parameter) || is.null(formula_scale) || length(formula_scale) == 0L ||
     is.null(formula_scale[[parameter]]) || length(formula_scale[[parameter]]) == 0L){
    return(values)
  }

  # (the SDs derived from one allocation share its multiplier, so the
  # multipliers leave none of them without a value; a selection refuses one
  # that lacks it as a whole-block transformation does)
  transformed <- .apply_random_sd_unscale(
    posterior = values,
    random_sd_cols = sd_names,
    formula_scale = formula_scale[[parameter]],
    prefix = parameter,
    formula_design = formula_design,
    shared_leaf = if(identical(shared_leaf, "select")) "stop" else shared_leaf,
    multiplier_state = if(is.null(multiplier_state)) values else multiplier_state,
    apply_modifiers = apply_modifiers
  )
  transformed[, sd_names, drop = FALSE]
}

# The correlation quantities of an LKJ block, in catalog order (the `index` of
# their catalog rows). The block's elements are its ordinary columns and its
# exchangeable units (.bt_random_effect_factor_units()), whose coordinates in an
# arbitrary basis are not reported. Two ordinary columns give a "pair" row
# cor(a, b). A unit and another element give a "level" row per level cell of
# the unit (and of the other element if it is a unit): the correlation of the
# cell deviations, cor(o, f[a]), which does not depend on the basis (the cells
# of a unit sum to zero). When the leading element is one column (an ordinary
# column leads; of two units the one with fewer columns), they also give a
# "total" row cor_total(o, f): the multiple correlation of that column with the
# unit, sqrt(r' R_ff^-1 r) for its correlations r with the unit's columns.
# A row holds the block `columns` it involves, its `quantity` ("cor" or
# "cor_total"), its display `parts` and `label` "<first>,<second>", and per
# element (`elements`) the block columns and the cell `weights` that map them
# to the reported deviations; a "total" row gives the unit's dimension `k`.
.bt_random_effect_correlation_rows <- function(random_term){

  K <- random_term$n_columns
  if(!is.numeric(K) || length(K) != 1L || is.na(K) || K < 2L){
    return(list())
  }
  components <- .bt_random_effect_summary_column_components(random_term)
  units <- random_term$sd_leaves$units
  unit_of_column <- rep(NA_integer_, K)
  for(unit in seq_along(units)){
    unit_of_column[units[[unit]]$columns] <- unit
  }

  # the elements in column order: an ordinary column, or a unit at its first column
  elements <- list()
  for(column in seq_len(K)){
    unit <- unit_of_column[column]
    if(is.na(unit)){
      elements[[length(elements) + 1L]] <- list(
        columns = column,
        cells   = components[column],
        weights = matrix(1, nrow = 1L, ncol = 1L),
        term    = components[column],
        unit    = FALSE
      )
    }else if(column == min(units[[unit]]$columns)){
      elements[[length(elements) + 1L]] <- list(
        columns = units[[unit]]$columns,
        cells   = .bt_random_effect_summary_display_components(random_term, units[[unit]]$cells),
        weights = units[[unit]]$weights,
        term    = .bt_random_effect_summary_display_components(random_term, units[[unit]]$term),
        unit    = TRUE
      )
    }
  }

  rows <- list()
  add_row <- function(type, quantity, lead, other, parts, lead_cell = 1L, other_cell = 1L){
    rows[[length(rows) + 1L]] <<- list(
      type     = type,
      quantity = quantity,
      columns  = c(lead$columns, other$columns),
      parts    = parts,
      label    = paste0(parts[1L], ",", parts[2L]),
      elements = list(
        list(columns = lead$columns, weights = lead$weights[lead_cell, ]),
        list(columns = other$columns, weights = other$weights[other_cell, ])
      ),
      k        = length(other$columns)
    )
  }
  for(a in seq_along(elements)){
    for(b in seq_along(elements)[seq_along(elements) > a]){
      lead <- elements[[a]]
      other <- elements[[b]]
      if(!lead$unit && !other$unit){
        add_row("pair", "cor", lead, other, parts = c(lead$cells, other$cells))
        next
      }
      if(lead$unit && (!other$unit || length(other$columns) < length(lead$columns))){
        lead <- elements[[b]]
        other <- elements[[a]]
      }
      for(lead_cell in seq_along(lead$cells)){
        for(other_cell in seq_along(other$cells)){
          add_row(
            "level", "cor", lead, other,
            parts = c(lead$cells[lead_cell], other$cells[other_cell]),
            lead_cell = lead_cell, other_cell = other_cell
          )
        }
      }
      if(length(lead$columns) == 1L){
        add_row("total", "cor_total", lead, other, parts = c(lead$term, other$term))
      }
    }
  }

  rows
}

# The block columns of the exchangeable units that a correlation row combines
# by their cell weights (the elements of more than one column).
.bt_random_effect_correlation_row_unit_columns <- function(row){

  unlist(lapply(row$elements, function(element){
    if(length(element$columns) > 1L) element$columns
  }), use.names = FALSE)
}

# The draws of the correlation quantities `rows` (.bt_random_effect_correlation_rows())
# from draws x K x K correlation matrices R.
.bt_random_effect_correlation_row_values <- function(rows, R){

  values <- matrix(NA_real_, nrow = dim(R)[1L], ncol = length(rows))
  quadratic <- function(first, second){
    out <- 0
    for(i in seq_along(first$columns)){
      for(j in seq_along(second$columns)){
        out <- out + first$weights[[i]] * second$weights[[j]] *
          R[, first$columns[[i]], second$columns[[j]]]
      }
    }
    out
  }
  for(i in seq_along(rows)){
    row <- rows[[i]]
    lead <- row$elements[[1L]]
    other <- row$elements[[2L]]
    if(identical(row$type, "total")){
      # sqrt(r' R_ff^-1 r) for the correlations r of the leading column. A
      # draw whose unit correlation matrix is singular at working precision
      # (an original-scale unit of lower rank, e.g. at a zero SD) has no
      # inverse: it is undefined. An ill-conditioned nonsingular matrix keeps
      # its value unless rounding puts it above one beyond the support
      # tolerance of posterior summaries (sqrt(eps)): such a draw is not
      # determinable at working precision and is undefined too. (A fitted-scale
      # unit block is the identity, as are the original-scale unit blocks of
      # the models that can be fitted.)
      r <- R[, other$columns, lead$columns, drop = FALSE]
      dim(r) <- c(dim(R)[1L], length(other$columns))
      R_ff <- R[, other$columns, other$columns, drop = FALSE]
      values[, i] <- vapply(seq_len(dim(R)[1L]), function(draw){
        r_draw <- r[draw, ]
        R_draw <- matrix(R_ff[draw, , ], length(other$columns))
        if(anyNA(r_draw) || anyNA(R_draw)){
          return(NA_real_)
        }
        eigenvalues <- eigen(R_draw, symmetric = TRUE, only.values = TRUE)$values
        if(min(eigenvalues) <= length(eigenvalues) * .Machine$double.eps * max(eigenvalues)){
          return(NA_real_)
        }
        squared <- sum(backsolve(chol(R_draw), r_draw, transpose = TRUE)^2)
        if(squared > 1 + sqrt(.Machine$double.eps)){
          return(NA_real_)
        }
        sqrt(squared)
      }, numeric(1))
    }else{
      values[, i] <- quadratic(lead, other) /
        sqrt(quadratic(lead, lead) * quadratic(other, other))
    }
  }

  values
}

.bt_random_effect_summary_correlation_samples <- function(random_term,
                                                          model_samples){

  out <- list(
    labels = character(),
    parts = list(),
    values = matrix(nrow = nrow(model_samples), ncol = 0L)
  )
  if(random_term$n_columns < 2L){
    return(out)
  }

  structure <- .bt_random_effect_summary_term_structure(random_term)
  correlation <- .bt_random_effect_correlation_metadata(
    random_term,
    structure = structure,
    context = "Random-effect summary metadata"
  )
  if(is.null(correlation) || !identical(correlation$type, "lkj")){
    return(out)
  }

  # Original-scale (unscaled) samples carry their correlations in the
  # correlation matrix columns: they are defined whenever both SDs are
  # positive, also in singular draws without a Cholesky factor.
  R_names <- outer(
    seq_len(random_term$n_columns),
    seq_len(random_term$n_columns),
    Vectorize(function(row, column){
      paste0(random_term$parameter_stem, "_xRE_CORx_R[", row, ",", column, "]")
    })
  )
  original_scale <- isTRUE(attr(model_samples, "original_scale_correlation", exact = TRUE)) &&
    all(as.vector(R_names) %in% colnames(model_samples))
  cholesky <- if(original_scale){
    NULL
  }else{
    .bt_random_effect_cholesky_draws(
      random_term = random_term,
      n_columns = random_term$n_columns,
      posterior = model_samples
    )
  }
  if(!original_scale && is.null(cholesky)){
    .bt_random_effect_summary_missing_correlation_stop(random_term)
  }

  rows <- .bt_random_effect_correlation_rows(random_term)
  values <- matrix(NA_real_, nrow = nrow(model_samples), ncol = length(rows))
  pair <- vapply(rows, function(row) identical(row$type, "pair"), logical(1))
  for(i in which(pair)){
    first <- rows[[i]]$columns[[1L]]
    second <- rows[[i]]$columns[[2L]]
    if(original_scale){
      values[, i] <- model_samples[, R_names[second, first]]
    }else{
      first_values <- cholesky[, first, , drop = FALSE]
      second_values <- cholesky[, second, , drop = FALSE]
      dim(first_values) <- c(dim(cholesky)[1L], dim(cholesky)[3L])
      dim(second_values) <- c(dim(cholesky)[1L], dim(cholesky)[3L])
      values[, i] <- rowSums(first_values * second_values)
    }
  }
  if(!all(pair)){
    # the quantities of exchangeable units, from the correlation matrices
    R <- if(original_scale){
      K <- random_term$n_columns
      out <- array(NA_real_, dim = c(nrow(model_samples), K, K))
      for(row in seq_len(K)){
        for(column in seq_len(K)){
          out[, row, column] <- model_samples[, R_names[row, column]]
        }
      }
      out
    }else{
      .bt_lkj_cholesky_L_to_R(cholesky)
    }
    values[, !pair] <- .bt_random_effect_correlation_row_values(rows[!pair], R)
  }
  if(original_scale){
    # A level-cell correlation weights the columns of a unit by their SDs; it
    # is the correlation-weighted value only when they share one SD, which an
    # original-scale unit has only where its shared SD is certified (the
    # multiple correlation is invariant to rescaling its columns).
    unavailable <- attr(model_samples, "unavailable_sd_leaves", exact = TRUE)
    for(i in which(vapply(rows, function(row) identical(row$type, "level"), logical(1)))){
      leaves <- random_term$sd_parameter_names[.bt_random_effect_correlation_row_unit_columns(rows[[i]])]
      if(any(leaves %in% unavailable)){
        values[, i] <- NA_real_
      }
    }
  }

  list(
    labels = vapply(rows, `[[`, character(1), "label"),
    parts  = lapply(rows, `[[`, "parts"),
    values = values
  )
}

# A correlation of an LKJ block is defined where the SDs of all its columns are
# positive (the covariance over the product of the SDs is 0 / 0 at a zero
# SD). The fitted-scale correlation draws of 'index' (the position of the
# quantity in .bt_random_effect_correlation_rows()) are missing on the other
# draws, as in .random_sd_transformed_correlation() for the original-scale
# correlations of a scaled block. 'effective' TRUE (applied modifiers): the
# SDs of the effective covariance, also missing where a multiplier of the
# pair is zero.
.bt_random_effect_summary_mask_undefined_correlation <- function(
    random_term, values, index, model_samples, prior_list, effective = FALSE){

  pair <- .bt_random_effect_correlation_rows(random_term)[[index]]$columns
  sd_draws <- .bt_random_effect_sd_draws(
    random_term = random_term,
    n_columns = random_term$n_columns,
    posterior = model_samples,
    prior_list = prior_list,
    effective = FALSE
  )
  if(is.null(sd_draws)){
    if(!.bt_random_sd_binding_has_external_source(random_term$sd_binding)){
      .bt_random_effect_summary_missing_sd_stop(random_term)
    }
    # An external SD source need not have SD draws of the block (a
    # row-indexed source has none, and a scalar source may be unmonitored):
    # nothing establishes where the correlation of a pair without SD draws is
    # undefined, and it keeps its fitted value. The pairs whose SDs are
    # available are masked as above.
    sd_names <- random_term$sd_parameter_names
    if(length(sd_names) != random_term$n_columns){
      return(values)
    }
    sd_draws <- matrix(NA_real_, nrow = nrow(model_samples),
                       ncol = random_term$n_columns)
    for(column in pair){
      sd_name <- sd_names[column]
      column_draws <- if(!is.na(sd_name)){
        .bt_random_effect_parameter_draws(sd_name, model_samples, prior_list)
      }
      if(is.null(column_draws)){
        return(values)
      }
      sd_draws[, column] <- column_draws
    }
  }
  for(column in if(effective) pair){
    multiply_by <- random_term$sd_multiply_by[[column]]
    if(!is.null(multiply_by)){
      sd_draws[, column] <- sd_draws[, column] * abs(.bt_random_effect_sd_multiplier_values(
        multiply_by, random_term, nrow(sd_draws), model_samples, prior_list))
    }
  }

  positive <- is.finite(sd_draws[, pair, drop = FALSE]) &
    sd_draws[, pair, drop = FALSE] > 0
  values[rowSums(positive) < length(pair)] <- NA_real_

  values
}

.bt_random_effect_summary_column_components <- function(random_term){

  index <- random_term$structured_index
  if(!is.null(index) && !is.null(index$name) && !is.null(index$label) &&
     length(index$name) == 1L && length(index$label) == 1L &&
     !is.null(random_term$xlevels[[index$name]]) &&
     length(random_term$xlevels[[index$name]]) == random_term$n_columns){
    return(paste0(
      index$label,
      "[",
      as.character(random_term$xlevels[[index$name]]),
      "]"
    ))
  }

  components <- random_term$column_names
  leaves <- random_term$sd_leaves
  if(!is.null(leaves) && !is.null(leaves$leaf_terms_by_column) &&
     length(leaves$leaf_terms_by_column) == random_term$n_columns &&
     !identical(unique(unname(leaves$leaf_terms_by_column)), "sd")){
    components <- leaves$leaf_terms_by_column
  }
  # the columns of an exchangeable unit are its coordinates `term{j}` (in an
  # arbitrary basis; only raw tables show them)
  for(unit in leaves$units){
    if(length(components) == random_term$n_columns){
      components[unit$columns] <- paste0(
        unit$term,
        .bt_parameter_catalog_factor_coefficient_component(seq_along(unit$columns))
      )
    }
  }

  components <- .bt_random_effect_summary_display_components(random_term, components)
  .bt_random_effect_summary_cell_components(random_term, components)
}

# Columns that share one SD leaf term are the indicator columns of a logical
# predictor's interaction with a continuous one (`flagFALSE:x` and
# `flagTRUE:x` of `flag:x`). Each takes the label of its level cell
# (`flag[FALSE]:x`), as the cells of a factor term do, so that the names of
# the correlations of a correlated block identify one column each. The SD
# itself is shared and keeps the label of the term. A column keeps its label
# when its coding cannot be matched to the components of its term.
.bt_random_effect_summary_cell_components <- function(random_term, components){

  shared <- duplicated(components) | duplicated(components, fromLast = TRUE)
  raw_names <- random_term$raw_column_names
  assign <- random_term$assign
  model_terms <- random_term$model_terms
  if(!any(shared) || length(raw_names) != length(components) ||
     length(assign) != length(components) || length(model_terms) == 0L){
    return(components)
  }

  offset <- if(any(assign == 0L)) 1L else 0L
  for(i in which(shared)){
    model_term <- model_terms[assign[i] + offset]
    term_parts <- .bt_random_effect_term_components(model_term)
    raw_parts <- strsplit(raw_names[i], ":", fixed = TRUE)[[1L]]
    if(is.na(model_term) || length(term_parts) != length(raw_parts) ||
       !all(startsWith(raw_parts, term_parts))){
      next
    }
    levels <- substring(raw_parts, nchar(term_parts) + 1L)
    components[i] <- paste0(
      term_parts,
      ifelse(nzchar(levels), paste0("[", levels, "]"), ""),
      collapse = ":"
    )
  }

  components
}

.bt_random_effect_summary_allocation_samples <- function(allocation,
                                                         random_term = NULL,
                                                         model_samples,
                                                         prior_list,
                                                         include_multipliers = FALSE){

  if(isTRUE(allocation$gate_only)){
    stop(
      "Gate-only random-effect allocations do not define variance weights.",
      call. = FALSE
    )
  }
  weights <- .bt_random_effect_dirichlet_draws(
    parameter_name = allocation$weight_name,
    posterior = model_samples,
    prior_list = prior_list
  )
  if(is.null(weights)){
    .bt_random_effect_summary_missing_allocation_stop(allocation)
  }

  realized <- .bt_random_effect_summary_realized_allocation(
    allocation = allocation,
    weights = weights,
    model_samples = model_samples
  )

  components <- .bt_random_effect_summary_allocation_components(
    allocation = allocation,
    K = ncol(weights),
    random_term = random_term
  )
  allocation_type <- .bt_random_effect_summary_allocation_type(allocation)
  allocation_owner <- .bt_random_effect_allocation_public_name(allocation)
  names <- labels <- types <- character()
  component_values <- character()
  component_indices <- integer()
  values <- list()

  for(i in seq_len(ncol(weights))){
    names <- c(names, .bt_random_effect_summary_name(
      parameter = .bt_random_effect_allocation_formula_parameter(allocation),
      type = allocation_type$name,
      parts = c(allocation$label, components[i], i)
    ))
    labels <- c(labels, .bt_random_effect_semantic_name(
      parameter = "",
      owner = allocation_owner,
      quantity = allocation_type$label,
      arguments = components[i],
      formula_prefix = FALSE
    ))
    types <- c(types, allocation_type$summary)
    component_values <- c(component_values, components[i])
    component_indices <- c(component_indices, i)
    values[[length(values) + 1L]] <- .bt_random_effect_summary_allocation_values(
      weights = if(identical(allocation_type$summary, "var_prop")){
        realized$proportions[, i]
      }else{
        weights[, i]
      },
      allocation = allocation,
      allocation_type = allocation_type,
      K = ncol(weights)
    )
  }

  allocation_target <- .bt_random_effect_summary_allocation_target(allocation)
  if(include_multipliers && identical(allocation_target, "sd_component")){
    allocation_scale <- .bt_random_effect_allocation_scale_metadata(
      allocation,
      context = "Random-effect summary metadata"
    )
    for(i in seq_len(ncol(weights))){
      names <- c(names, .bt_random_effect_summary_name(
        parameter = .bt_random_effect_allocation_formula_parameter(allocation),
        type = "sd_mult",
        parts = c(allocation$label, components[i], i)
      ))
      labels <- c(labels, .bt_random_effect_semantic_name(
        parameter = "",
        owner = allocation_owner,
        quantity = "sd_mult",
        arguments = components[i],
        formula_prefix = FALSE
      ))
      types <- c(types, "sd_mult")
      component_values <- c(component_values, components[i])
      component_indices <- c(component_indices, i)
      values[[length(values) + 1L]] <- .bt_dnode_allocation_multiplier(
        weights = weights[, i],
        scale = allocation_scale,
        n_targets = .bt_random_effect_summary_allocation_n_targets(
          allocation,
          K = ncol(weights)
        )
      )
    }
  }

  values <- do.call(cbind, values)
  list(
    names = names,
    labels = labels,
    types = types,
    components = component_values,
    indices = component_indices,
    values = values
  )
}

.bt_random_effect_allocation_scale_role <- function(allocation){

  scale <- .bt_random_effect_allocation_scale_metadata(
    allocation,
    context = "Random-effect allocation semantic metadata"
  )
  if(identical(scale, "total_variance")) "total" else "common"
}

.bt_random_effect_allocation_sd_quantity <- function(allocation){

  paste0("sd_", .bt_random_effect_allocation_scale_role(allocation))
}

.bt_random_effect_allocation_var_quantity <- function(allocation){

  paste0("var_", .bt_random_effect_allocation_scale_role(allocation))
}

#' Compact reporting quantity of a random variance allocation
#'
#' @param allocation A bound variance allocation record from a random term's
#'   `sd_binding$allocations`, as returned by [JAGS_formula()].
#' @param random_term The compiled random term containing the allocation.
#'   Required for a mean-variance SD-component allocation.
#' @return `"var_mult"` when a common variance supplies a distinct SD to
#'   each cell of a categorical level design. The multiplier compares the
#'   level's variance to the common variance. Returns `"var_prop"` for a
#'   between-block split or an allocation among coefficient terms.
#' @seealso [random_effects_standard_quantities()], [random_allocation_variance_shares()]
#' @export
random_allocation_standard_quantity <- function(allocation, random_term = NULL){

  type <- .bt_random_effect_summary_allocation_type(allocation)
  if(identical(type$summary, "var_prop")) return("var_prop")

  if(!inherits(random_term$term_formula, "formula") ||
     !identical(unname(allocation$terms), random_term$block_name) ||
     is.null(random_term$assign) || is.null(random_term$xlevels) ||
     is.null(random_term$contrast_matrices) || is.null(random_term$sd_leaves$leaf_index_by_column)){
    stop("Supply the compiled random term with its bound allocation and factor design.", call. = FALSE)
  }
  if(any(random_term$assign == 0L) || length(random_term$model_terms) != 1L) return("var_prop")
  # The stored codes of the block's sole term: a factor coded 2 has level
  # indicators regardless of its contrast (R coding of a term whose margin is
  # absent from the block, or of the first factor of a block without an
  # intercept).
  coding <- .bt_random_term_factor_codes(random_term)
  if(!is.matrix(coding) || ncol(coding) != 1L) return("var_prop")
  coding <- coding[coding[, 1L] != 0L, , drop = FALSE]
  features <- rownames(coding)
  if(length(features) == 0L || !all(features %in% names(random_term$xlevels))) return("var_prop")
  leaves <- random_term$sd_leaves$leaf_index_by_column
  if(length(leaves) != prod(lengths(random_term$xlevels[features])) || anyDuplicated(leaves)) return("var_prop")
  level_basis <- vapply(seq_along(features), function(i){
    if(coding[i, 1L] == 2L) return(TRUE)
    basis <- random_term$contrast_matrices[[features[[i]]]]
    is.matrix(basis) && all(basis %in% c(0, 1)) &&
      all(rowSums(basis) == 1) && all(colSums(basis) == 1)
  }, logical(1))
  if(all(level_basis)) "var_mult" else "var_prop"
}

#' Variance shares of a mean-variance SD-component allocation
#'
#' @description Evaluates the within-block fractions on fitted random-coefficient
#' units for each draw. A component with weight \eqn{w_j} contributes fraction
#' \eqn{w_j} of the sum of component variances wherever the block variance
#' is positive. Zero common SDs, closed parent gates and zero parent
#' weights yield undefined shares. The sign of each factor is evaluated before
#' multiplying SDs, so a small positive SD retains its shares.
#' `random_allocation_weights()` returns the local simplex weights directly,
#' also when a zero common scale or a closed gate makes the realized shares
#' undefined. Both functions read monitored weights or normalized Gamma
#' auxiliaries of the allocation's declared Dirichlet prior.
#'
#' @param allocation bound allocation record from a compiled random term's
#'   `sd_binding$allocations`, as returned by [JAGS_formula()].
#' @param draws numeric matrix of fitted coordinates with one row per draw.
#' @param prior_list named list of compiled priors owning these coordinates.
#' @return A numeric draw-by-component matrix in the declared weight order.
#'   `random_allocation_weights()` returns unconditional local simplex weights.
#'   `random_allocation_variance_shares()` returns realized within-block shares
#'   of a mean-variance SD-component allocation, with `NA_real_` in undefined
#'   rows. An external row-shaped source requires a strict positivity
#'   declaration for these row-independent shares (see [random_sd_source()]).
#'   Missing sources raise `BayesTools_variance_share_unavailable`.
#' @export
random_allocation_variance_shares <- function(allocation, draws, prior_list){

  .bt_check_random_sd_binding_allocation_record(allocation)
  .bt_check_random_sd_component_allocation(allocation)
  if(!identical(allocation$target, "sd_component") || !identical(allocation$scale, "mean_variance") ||
     length(allocation$inclusion)){
    stop("Supply a bound mean-variance SD-component allocation without local inclusion gates.", call. = FALSE)
  }
  .bt_check_allocation_draw_inputs(draws, prior_list)
  .bt_random_allocation_variance_shares(allocation, draws, prior_list)
}

#' @rdname random_allocation_variance_shares
#' @export
random_allocation_weights <- function(allocation, draws, prior_list){

  .bt_check_random_sd_binding_allocation_record(allocation)
  if(isTRUE(allocation$gate_only)) stop("A gate-only allocation has no simplex weights.", call. = FALSE)
  .bt_check_allocation_draw_inputs(draws, prior_list)
  .bt_random_allocation_weights(allocation, draws, prior_list)
}

.bt_check_allocation_draw_inputs <- function(draws, prior_list){

  .bt_apply_modifiers_supplied_check(draws, "draws")
  if(!is.matrix(draws) || !is.numeric(draws) || is.null(colnames(draws)) || anyDuplicated(colnames(draws))){
    stop("'draws' must be a numeric matrix with uniquely named fitted coordinates.", call. = FALSE)
  }
  check_list(prior_list, "prior_list")
}

.bt_random_allocation_weights <- function(allocation, draws, prior_list){

  weights <- .bt_random_effect_dirichlet_draws(allocation$weight_name, draws, prior_list)
  if(is.null(weights)) .bt_variance_share_unavailable(allocation, paste0("supply weights '", allocation$weight_name, "'."))
  .bt_random_effect_summary_allocation_n_targets(allocation, ncol(weights))
  weights
}

.bt_variance_share_unavailable <- function(allocation, detail){

  stop(errorCondition(paste0("Variance shares of allocation '", allocation$label, "' are unavailable: ", detail),
    class = "BayesTools_variance_share_unavailable", allocation = allocation$label, call = NULL))
}

# Strict positivity supplies definedness without a monitor. When a fit or
# supplied draw view carries the source, its actual values must honor the declaration.
.bt_check_positive_share_draws <- function(source, draws){

  columns <- if(identical(source$shape, "row")) .bt_parameter_coordinates_base(colnames(draws)) else colnames(draws)
  values <- draws[, columns == source$name, drop = FALSE]
  if(any(!is.finite(values) | values <= 0)){
    .bt_random_effect_allocation_out_of_support("Draws of SD source '", source$name, "' contradict its strict positivity declaration.")
  }
}

.bt_random_allocation_variance_shares <- function(allocation, draws, prior_list){

  source <- allocation$source
  source_name <- .bt_random_sd_binding_source_name(source)
  if(identical(source$shape, "row") && !isTRUE(source$positive)){
    .bt_variance_share_unavailable(allocation, paste0("row-shaped SD source '", source_name,
      "' has no declaration of strict positivity at every row."))
  }
  defined <- rep(TRUE, nrow(draws))
  if(isTRUE(source$positive)){
    .bt_check_positive_share_draws(source, draws)
  }else if(identical(source$shape, "scalar")){
    scale <- .bt_random_effect_parameter_draws(source_name, draws, prior_list)
    if(is.null(scale)) .bt_variance_share_unavailable(allocation, paste0("supply draws of SD source '", source_name, "'."))
    if(any(!is.finite(scale) | scale < 0)){
      .bt_random_effect_allocation_out_of_support("Draws of SD source '", source_name, "' contradict its support.")
    }
    defined <- scale > 0
  }
  for(factor in allocation$parent_factors){
    if(!is.null(factor$inclusion_name)){
      gate <- .bt_random_effect_allocation_gate_draws(factor$inclusion_name, draws)
      if(is.null(gate)) .bt_variance_share_unavailable(allocation, paste0("supply parent indicator '", factor$inclusion_name, "'."))
      defined <- defined & gate == 1
    }
    if(!is.null(factor$weight_name)){
      parent <- .bt_random_effect_dirichlet_draws(factor$weight_name, draws, prior_list)
      if(is.null(parent)) .bt_variance_share_unavailable(allocation, paste0("supply parent weights '", factor$weight_name, "'."))
      defined <- defined & parent[, factor$index] > 0
    }
  }
  weights <- .bt_random_allocation_weights(allocation, draws, prior_list)
  weights[!defined, ] <- NA_real_
  weights
}

.bt_random_effect_summary_allocation_scale_samples <- function(
    allocation, model_samples, prior_list){

  source <- allocation$source
  if(!is.list(source) || !identical(source$shape, "scalar")){
    return(NULL)
  }
  source_name <- .bt_random_sd_binding_source_name(source)
  values <- .bt_random_effect_parameter_draws(
    parameter_name = source_name,
    posterior = model_samples,
    prior_list = prior_list
  )
  if(is.null(values)){
    return(NULL)
  }
  factors <- allocation$parent_factors
  if(is.null(factors)){
    factors <- list()
  }
  values <- .bt_random_effect_apply_allocation_factors(
    base = values,
    factors = factors,
    posterior = model_samples,
    prior_list = prior_list
  )
  if(is.null(values) ||
     !identical(.bt_random_effect_allocation_scale_metadata(
       allocation,
       context = "Random-effect allocation summary metadata"
     ), "total_variance") ||
     length(.bt_random_effect_summary_allocation_gate_names(
       allocation,
       include_parents = FALSE
     )) == 0L){
    return(values)
  }

  if(isTRUE(allocation$gate_only)){
    gate_fraction <- rep(1, nrow(model_samples))
    for(record in allocation$inclusion){
      gate <- .bt_random_effect_allocation_gate_draws(
        parameter_name = record$indicator_name,
        posterior = model_samples
      )
      if(is.null(gate)){
        stop(
          "Random-effect allocation inclusion samples are missing Bernoulli indicator '",
          record$indicator_name,
          "'.",
          call. = FALSE
        )
      }
      gate_fraction <- gate_fraction * gate
    }
    return(values * sqrt(gate_fraction))
  }

  weights <- .bt_random_effect_dirichlet_draws(
    parameter_name = allocation$weight_name,
    posterior = model_samples,
    prior_list = prior_list
  )
  if(is.null(weights)){
    .bt_random_effect_summary_missing_allocation_stop(allocation)
  }
  realized <- .bt_random_effect_summary_realized_allocation(
    allocation = allocation,
    weights = weights,
    model_samples = model_samples
  )

  values * sqrt(realized$total_fraction)
}

.bt_random_effect_summary_realized_allocation <- function(
    allocation, weights, model_samples){

  if(!is.matrix(weights) || !is.numeric(weights) ||
     nrow(weights) != nrow(model_samples)){
    stop(
      "Random-effect allocation weights do not align with posterior draws.",
      call. = FALSE
    )
  }
  K <- .bt_random_effect_summary_allocation_n_targets(
    allocation,
    K = ncol(weights)
  )
  scale <- .bt_random_effect_allocation_scale_metadata(
    allocation,
    context = "Random-effect allocation summary metadata"
  )
  ungated <- list(
    active_weight = rep(1, nrow(weights)),
    total_fraction = rep(1, nrow(weights)),
    proportions = weights,
    defined = rep(TRUE, nrow(weights))
  )
  if(!identical(scale, "total_variance")){
    return(ungated)
  }
  if(length(.bt_random_effect_summary_allocation_gate_names(
    allocation
  )) == 0L){
    return(ungated)
  }

  gates <- .bt_random_effect_summary_allocation_component_gates(
    allocation    = allocation,
    K             = K,
    model_samples = model_samples
  )
  component_gates <- gates$component_gates
  parent_active   <- gates$parent_active

  # The active weight s = sum_j I_j w_j defines the realized shares I_j w_j / s
  # under either gate action. The fraction of the incoming variance that the
  # allocation retains is s when closed components remove their variance and
  # 1[s > 0] when the open components share it ('total_fraction': the
  # realized total variance over the incoming variance).
  gated_weights <- weights * component_gates
  active_weight <- rowSums(gated_weights) * as.numeric(parent_active)
  total_fraction <- if(identical(
    .bt_random_variance_allocation_gate_action(allocation), "redistribute"
  )){
    as.numeric(active_weight > 0)
  }else{
    active_weight
  }
  defined <- parent_active & active_weight > 0
  proportions <- matrix(
    NA_real_,
    nrow = nrow(weights),
    ncol = K,
    dimnames = dimnames(weights)
  )
  if(any(defined)){
    proportions[defined, ] <-
      gated_weights[defined, , drop = FALSE] / active_weight[defined]
  }

  list(
    active_weight = active_weight,
    total_fraction = total_fraction,
    proportions = proportions,
    defined = defined
  )
}

# Per-draw inclusion gates of an allocation's components (a draws x K 0/1
# matrix; components without an inclusion prior are always included) and the
# joint state of its parent-allocation gates.
.bt_random_effect_summary_allocation_component_gates <- function(
    allocation, K, model_samples){

  component_gates <- matrix(1, nrow = nrow(model_samples), ncol = K)
  inclusion <- allocation$inclusion
  if(is.null(inclusion)){
    inclusion <- list()
  }
  for(record in inclusion){
    index <- record$index
    if(!is.numeric(index) || length(index) != 1L || is.na(index) ||
       index != as.integer(index) || index < 1L || index > K){
      stop(
        "Random-effect allocation inclusion metadata reference an invalid component index.",
        call. = FALSE
      )
    }
    gate <- .bt_random_effect_allocation_gate_draws(
      parameter_name = record$indicator_name,
      posterior = model_samples
    )
    if(is.null(gate)){
      stop(
        "Random-effect allocation inclusion samples are missing Bernoulli indicator '",
        record$indicator_name,
        "'.",
        call. = FALSE
      )
    }
    component_gates[, as.integer(index)] <- gate
  }

  parent_active <- rep(TRUE, nrow(model_samples))
  parent_factors <- allocation$parent_factors
  if(is.null(parent_factors)){
    parent_factors <- list()
  }
  for(factor in parent_factors){
    if(is.null(factor$inclusion_name)){
      next
    }
    gate <- .bt_random_effect_allocation_gate_draws(
      parameter_name = factor$inclusion_name,
      posterior = model_samples
    )
    if(is.null(gate)){
      stop(
        "Random-effect allocation inclusion samples are missing Bernoulli indicator '",
        factor$inclusion_name,
        "'.",
        call. = FALSE
      )
    }
    parent_active <- parent_active & gate == 1
  }

  list(
    component_gates = component_gates,
    parent_active   = parent_active
  )
}

.bt_random_effect_summary_allocation_gate_names <- function(
    allocation, include_components = TRUE, include_parents = TRUE){

  names <- character()
  if(include_components && is.list(allocation$inclusion)){
    names <- c(names, unlist(lapply(allocation$inclusion, function(record){
      record$indicator_name
    }), use.names = FALSE))
  }
  if(include_parents && is.list(allocation$parent_factors)){
    names <- c(names, unlist(lapply(allocation$parent_factors, function(factor){
      factor$inclusion_name
    }), use.names = FALSE))
  }

  unique(names[!is.na(names) & nzchar(names)])
}

.bt_random_effect_allocation_formula_parameter <- function(allocation){

  parameter <- allocation$parameter
  if(is.character(parameter) && length(parameter) == 1L &&
     !is.na(parameter) && nzchar(parameter)){
    return(parameter)
  }
  weight_name <- allocation$weight_name
  if(is.character(weight_name) && length(weight_name) == 1L &&
     !is.na(weight_name) && nzchar(weight_name)){
    return(sub("__xRE_ALLOCx_.*$", "", weight_name))
  }

  stop(
    "Random-effect allocation metadata are missing canonical 'parameter'.",
    call. = FALSE
  )
}

.bt_random_effect_summary_allocation_type <- function(allocation){

  allocation_target <- .bt_random_effect_summary_allocation_target(allocation)
  allocation_scale <- .bt_random_effect_allocation_scale_metadata(
    allocation,
    context = "Random-effect summary metadata"
  )

  if(identical(allocation_target, "sd_component") &&
     identical(allocation_scale, "mean_variance")){
    return(list(
      name = "var_mult",
      label = "var_mult",
      summary = "var_mult",
      scale = allocation_scale
    ))
  }

  list(
    name = "var_prop",
    label = "var_prop",
    summary = "var_prop",
    scale = allocation_scale
  )
}

.bt_random_effect_summary_allocation_values <- function(weights, allocation,
                                                        allocation_type, K){

  if(identical(allocation_type$summary, "var_mult")){
    return(.bt_random_effect_allocation_variance_multiplier(
      weights = weights,
      n_targets = .bt_random_effect_summary_allocation_n_targets(
        allocation,
        K = K
      )
    ))
  }

  weights
}

.bt_random_effect_summary_allocation_n_targets <- function(allocation, K){

  n_targets <- allocation$n_targets
  if(is.numeric(n_targets) && length(n_targets) == 1L &&
     !is.na(n_targets) && n_targets == as.integer(n_targets) &&
     n_targets >= 2L && n_targets == K){
    return(as.integer(n_targets))
  }

  stop(
    "Random-effect allocation metadata are missing canonical 'allocation$n_targets'.",
    call. = FALSE
  )
}

.bt_random_effect_allocation_variance_multiplier <- function(weights, n_targets){

  if(!is.numeric(n_targets) || length(n_targets) != 1L ||
     is.na(n_targets) || n_targets < 1L){
    stop(
      "Random-effect allocation metadata are missing canonical 'allocation$n_targets'.",
      call. = FALSE
    )
  }

  n_targets * weights
}

.bt_random_effect_summary_missing_allocation_stop <- function(allocation){

  label <- allocation$label
  if(!is.character(label) || length(label) != 1L || is.na(label) || !nzchar(label)){
    label <- allocation$weight_name
  }
  if(!is.character(label) || length(label) != 1L || is.na(label) || !nzchar(label)){
    label <- "<unknown>"
  }

  stop(
    "Random-effect allocation summary samples are missing Dirichlet allocation coordinates for allocation '",
    label,
    "'. Expected monitored simplex weights or Dirichlet auxiliary coordinates.",
    call. = FALSE
  )
}

.bt_random_effect_summary_allocation_components <- function(allocation, K,
                                                           random_term = NULL){

  allocation_target <- .bt_random_effect_summary_allocation_target(allocation)
  if(identical(allocation_target, "sd_component") && !is.null(allocation$leaf_terms)){
    components <- unname(allocation$leaf_terms)
    if(!is.null(random_term)){
      components <- .bt_random_effect_summary_display_components(
        random_term,
        components
      )
    }
  }else{
    terms <- allocation$terms
    components <- names(terms)
    if(is.null(components) || !all(nzchar(components))){
      components <- unname(terms)
    }
    public_components <- allocation$component_names
    if(is.character(public_components) && length(public_components) == K &&
       !anyNA(public_components) && all(nzchar(public_components))){
      components <- unname(public_components)
    }
  }

  if(length(components) != K){
    components <- paste0("component_", seq_len(K))
  }
  components
}

# The public name of an allocation component, from its internal label. Terms
# without names are identified by their component labels (the terms
# themselves when the allocation stores none), in the order of the public
# names, as the shares of the allocation are.
.bt_random_effect_allocation_component_name <- function(allocation,
                                                        component_label){

  terms <- allocation$terms
  internal <- names(terms)
  if(!is.character(internal) || !all(nzchar(internal))){
    internal <- if(is.null(allocation$component_labels)){
      unname(terms)
    }else{
      unname(allocation$component_labels)
    }
  }
  public <- allocation$component_names
  if(is.character(internal) && is.character(public) &&
     length(internal) == length(public)){
    index <- match(component_label, internal)
    if(!is.na(index)){
      return(unname(public[index]))
    }
  }

  component_label
}

.bt_random_effect_summary_prior <- function(parameter, type, label,
                                             component_label = NULL,
                                             block = NULL, grouping = NULL,
                                            structure = NULL,
                                            effect_label = NULL,
                                            allocation = NULL,
                                            allocation_metadata = NULL,
                                            allocation_index = NULL,
                                            component = NULL){

  out <- prior_none()
  attr(out, "parameter") <- parameter
  attr(out, "random_summary") <- type
  attr(out, "random_summary_label") <- label
  if(!is.null(component_label)){
    attr(out, "random_summary_component_label") <- component_label
  }
  if(!is.null(block)){
    attr(out, "random_factor") <- block
  }
  if(!is.null(effect_label)){
    attr(out, "random_name") <- effect_label
  }else if(!is.null(block)){
    attr(out, "random_name") <- block
  }
  if(!is.null(grouping)){
    attr(out, "random_grouping_factor") <- grouping
  }
  if(!is.null(structure)){
    attr(out, "random_structure") <- structure
  }
  if(!is.null(allocation)){
    attr(out, "random_allocation") <- allocation
  }
  if(!is.null(allocation_metadata)){
    attr(out, "random_allocation_metadata") <- allocation_metadata
  }
  if(!is.null(allocation_index)){
    attr(out, "random_allocation_index") <- allocation_index
  }
  if(!is.null(component)){
    attr(out, "random_component") <- component
  }

  out
}

.bt_random_effect_summary_group_label <- function(random_term){

  group_label <- random_term$group_label
  if(!is.null(group_label) && length(group_label) == 1L && nzchar(group_label)){
    return(group_label)
  }

  random_term$block_name
}

.bt_random_effect_summary_name <- function(parameter, type, parts){

  paste0(
    parameter,
    "__xRE_SUMMARY__",
    type,
    "__",
    paste(vapply(parts, .bt_random_effect_summary_safe_label, character(1)),
          collapse = "__")
  )
}

.bt_random_effect_summary_safe_label <- function(x){

  x <- gsub("[^A-Za-z0-9_]", "_", x)
  x <- gsub("_+", "_", x)
  x <- gsub("^_|_$", "", x)
  if(!nzchar(x)){
    x <- "component"
  }
  x
}
