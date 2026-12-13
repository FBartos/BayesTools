.bt_random_effect_summary_metadata_table <- function(parameter_names,
                                                     prior_list,
                                                     coordinates = NULL,
                                                     formula_design = NULL){

  if(is.null(coordinates)){
    coordinates <- .bt_build_parameter_coordinates(
      columns = parameter_names,
      prior_list = prior_list,
      formula_design = formula_design
    )
  }

  n_parameters <- length(parameter_names)
  out <- data.frame(
    "Random name" = rep("", n_parameters),
    "Random grouping" = rep("", n_parameters),
    "Random structure" = rep("", n_parameters),
    check.names = FALSE,
    stringsAsFactors = FALSE
  )

  if(n_parameters == 0L){
    return(out)
  }

  for(i in seq_along(parameter_names)){
    metadata <- .bt_random_effect_summary_metadata_for_parameter(
      parameter_name = parameter_names[i],
      prior_list = prior_list,
      coordinates = coordinates
    )
    out[i, ] <- metadata
  }

  out
}

.bt_random_effect_summary_add_metadata_columns <- function(table,
                                                          parameter_names,
                                                          prior_list,
                                                          coordinates = NULL,
                                                          formula_design = NULL){

  metadata <- .bt_random_effect_summary_metadata_table(
    parameter_names = parameter_names,
    prior_list = prior_list,
    coordinates = coordinates,
    formula_design = formula_design
  )
  for(i in rev(seq_len(ncol(metadata)))){
    table <- add_column(
      table = table,
      column_title = colnames(metadata)[i],
      column_values = metadata[[i]],
      column_position = 1,
      column_type = "string"
    )
  }
  attr(table, "random_effects_metadata") <- TRUE

  table
}

.bt_random_effect_summary_metadata_for_parameter <- function(parameter_name,
                                                            prior_list,
                                                            coordinates = NULL,
                                                            formula_design = NULL){

  prior <- .bt_random_effect_summary_prior_for_column(parameter_name, prior_list)
  if(!is.null(prior) && isTRUE(.bt_random_effect_metadata(prior)$any)){
    effect_label <- .bt_random_effect_prior_name(prior)
    effect <- .bt_random_effect_prior_effect(prior)
    if(!nzchar(effect_label)){
      effect_label <- effect
    }
    return(c(
      "Random name" = effect_label,
      "Random grouping" = .bt_random_effect_prior_grouping(prior),
      "Random structure" = .bt_random_effect_prior_structure(prior)
    ))
  }

  raw_metadata <- .bt_random_effect_summary_raw_metadata_for_parameter(
    parameter_name = parameter_name,
    coordinates = coordinates,
    formula_design = formula_design
  )
  c(
    "Random name" = raw_metadata$name,
    "Random grouping" = raw_metadata$grouping,
    "Random structure" = raw_metadata$structure
  )
}

.bt_random_effect_summary_prior_for_column <- function(parameter_name,
                                                       prior_list){

  if(length(prior_list) == 0L){
    return(NULL)
  }
  if(parameter_name %in% names(prior_list)){
    return(prior_list[[parameter_name]])
  }

  base_name <- sub("\\[[^]]+\\]$", "", parameter_name)
  if(base_name %in% names(prior_list)){
    return(prior_list[[base_name]])
  }

  NULL
}

.bt_random_effect_summary_raw_metadata_for_parameter <- function(parameter_name,
                                                                coordinates = NULL,
                                                                formula_design = NULL){

  out <- list(name = "", grouping = "", structure = "")
  if(is.null(coordinates)){
    coordinates <- .bt_build_parameter_coordinates(
      columns = parameter_name,
      formula_design = formula_design
    )
  }
  .bt_validate_parameter_coordinates(coordinates)
  row <- match(parameter_name, coordinates$coordinate_name)
  if(is.na(row)){
    return(out)
  }
  coordinate_row <- coordinates[row, , drop = FALSE]
  if(!startsWith(coordinate_row$role, "random_") &&
     !identical(coordinate_row$role, "allocation")){
    return(out)
  }

  list(
    name = coordinate_row$random_name,
    grouping = coordinate_row$random_grouping,
    structure = coordinate_row$random_structure
  )
}

.bt_random_effect_summary_random_terms <- function(random_design){

  random_terms <- list()
  for(design in random_design){
    random_terms <- c(random_terms, design$random_effects)
  }

  random_terms
}

.bt_random_effect_summary_filter_raw_columns <- function(model_samples,
                                                         coordinates = NULL,
                                                         formula_design = NULL,
                                                         remove_random_effects = NULL,
                                                         keep_random_effects = NULL,
                                                         remove_random_structures = NULL,
                                                         keep_random_structures = NULL){

  column_names <- colnames(model_samples)
  if(length(column_names) == 0L){
    return(model_samples)
  }

  if(is.null(coordinates)){
    coordinates <- .bt_build_parameter_coordinates(
      columns = column_names,
      formula_design = formula_design
    )
  }
  .bt_validate_parameter_coordinates(coordinates)
  coordinate_rows <- match(column_names, coordinates$coordinate_name)
  registered <- !is.na(coordinate_rows)
  row_role <- rep("", length(column_names))
  row_block <- rep("", length(column_names))
  row_name <- rep("", length(column_names))
  row_grouping <- rep("", length(column_names))
  row_structure <- rep("", length(column_names))
  row_role[registered] <- coordinates$role[coordinate_rows[registered]]
  row_block[registered] <- coordinates$random_block[coordinate_rows[registered]]
  row_name[registered] <- coordinates$random_name[coordinate_rows[registered]]
  row_grouping[registered] <- coordinates$random_grouping[coordinate_rows[registered]]
  row_structure[registered] <- coordinates$random_structure[coordinate_rows[registered]]
  random_columns <- registered &
    (startsWith(row_role, "random_") | row_role == "allocation")
  remove_columns <- rep(FALSE, length(column_names))
  blocks <- unique(row_block[random_columns])
  for(block in blocks){
    term_columns <- random_columns & row_block == block
    if(!any(term_columns)){
      next
    }
    if(!is.null(remove_random_effects)){
      term_matches_remove_effect <- block %in% remove_random_effects ||
        any(row_name[term_columns] %in% remove_random_effects) ||
        any(row_grouping[term_columns] %in% remove_random_effects)
      remove_columns <- remove_columns | (term_columns & term_matches_remove_effect)
    }
    if(!is.null(remove_random_structures)){
      term_matches_remove_structure <- any(
        row_structure[term_columns] %in% remove_random_structures
      )
      remove_columns <- remove_columns | (term_columns & term_matches_remove_structure)
    }
    if(!is.null(keep_random_effects) || !is.null(keep_random_structures)){
      term_matches <- TRUE
      if(!is.null(keep_random_effects)){
        term_matches <- term_matches &&
          (any(row_block[term_columns] %in% keep_random_effects) ||
             any(row_name[term_columns] %in% keep_random_effects) ||
             any(row_grouping[term_columns] %in% keep_random_effects))
      }
      if(!is.null(keep_random_structures)){
        term_matches <- term_matches &&
          any(row_structure[term_columns] %in% keep_random_structures)
      }
      remove_columns <- remove_columns | (term_columns & !term_matches)
    }
  }

  model_samples[, !remove_columns, drop = FALSE]
}

.bt_random_effect_summary_term_structure <- function(random_term){

  .bt_random_effect_structure(
    random_term,
    context = "Random-effect summary metadata"
  )
}

.bt_random_effect_summary_remove_raw <- function(model_samples, prior_list,
                                                 coordinates){

  raw_prior_names <- names(prior_list)[vapply(
    prior_list,
    .bt_random_effect_summary_is_raw_prior,
    logical(1)
  )]

  .bt_validate_parameter_coordinates(coordinates)
  coordinate_rows <- match(
    colnames(model_samples),
    coordinates$coordinate_name
  )
  registered <- !is.na(coordinate_rows)
  roles <- rep("", ncol(model_samples))
  roles[registered] <- coordinates$role[coordinate_rows[registered]]
  raw_cols <- registered &
    (startsWith(roles, "random_") | roles == "allocation")

  if(any(raw_cols)){
    model_samples <- model_samples[, !raw_cols, drop = FALSE]
  }
  if(length(raw_prior_names) > 0L){
    prior_list <- prior_list[!names(prior_list) %in% raw_prior_names]
  }

  list(model_samples = model_samples, prior_list = prior_list)
}

.bt_random_effect_summary_is_raw_prior <- function(prior){

  .bt_is_random_effect_prior(prior, include_summary = FALSE)
}

.bt_random_effect_summary_parameter_columns <- function(column_names,
                                                        parameter_names){

  if(length(parameter_names) == 0L || length(column_names) == 0L){
    return(rep(FALSE, length(column_names)))
  }

  out <- rep(FALSE, length(column_names))
  for(parameter_name in parameter_names){
    eta_name <- .JAGS_prior_dirichlet_eta_name(parameter_name)
    out <- out |
      column_names == parameter_name |
      startsWith(column_names, paste0(parameter_name, "[")) |
      column_names == eta_name |
      startsWith(column_names, paste0(eta_name, "["))
  }

  out
}

.bt_random_effect_summary_formula_prefix <- function(parameter, formula_prefix){

  if(isTRUE(formula_prefix) && !is.null(parameter) &&
     length(parameter) == 1L && nzchar(parameter)){
    return(paste0("(", parameter, ") "))
  }

  ""
}

# Table availability is separate from the catalog's surviving-coordinate
# convention. Never display a fitted intercept as an original-unit intercept.
.bt_random_effect_table_transform_status <- function(fit, coordinates, advice = TRUE){

  formula_scale <- attr(fit, "formula_scale", exact = TRUE)
  designs <- attr(fit, "formula_design", exact = TRUE)
  unavailable <- character()
  excluded <- quantity_ids <- character()
  quantities <- parameter_catalog(fit, apply_modifiers = FALSE)$quantities
  for(parameter in names(formula_scale)){
    design <- designs[[parameter]]
    for(term in .bt_formula_design_random_effects(design)){
      groups <- .random_sd_column_unscale_groups(.bt_random_effect_unscale_leaf_names(term),
                                                 formula_scale[[parameter]], parameter)
      if(!length(groups)) next
      group <- groups[[1L]]
      # Representability is a property of the block's design. Its covariance
      # draws are needed only by the catalog rows that actually use them.
      transform <- tryCatch(
        .random_sd_unscale_matrix(group$column_terms, formula_scale[[parameter]], parameter, term, design$source_data),
        BayesTools_formula_transform_unavailable = function(condition){
          if(!condition$reason %in% c("original_scale_not_identified", "original_scale_not_representable")){
            stop(condition)
          }
          condition
        }
      )
      whole_block <- inherits(transform, "BayesTools_formula_transform_unavailable")
      # The columns whose original-scale value the block cannot carry (a
      # dropped centering contribution has no column of its numeric group) and
      # the SD leaves shared by columns that are not certified to have one SD
      # (a correlated block needs a common rescaling of its columns, a diagonal
      # block equal variance weights).
      unrepresented <- if(whole_block) integer() else
        .random_sd_block_unrepresented_columns(formula_scale[[parameter]], parameter,
                                              term, design$source_data)
      shared <- unique(group$leaf_names_by_column[duplicated(group$leaf_names_by_column)])
      if(!whole_block && length(shared)){
        shared <- shared[!vapply(shared, function(leaf){
          .random_sd_shared_leaf_is_invariant(transform, group$leaf_names_by_column,
            which(group$leaf_names_by_column == leaf), .bt_random_effect_summary_requires_correlation(term))
        }, logical(1))]
      }
      if(!whole_block && length(unrepresented) == 0L && length(shared) == 0L) next
      block_rows <- quantities$formula_parameter == parameter &
        quantities$quantity %in% c("sd", "var", "cor", "cor_total") &
        vapply(quantities$extraction_key, function(key){
          identical(key$random_block, term$block_name)
        }, logical(1))
      raw_rows <- coordinates$formula_parameter == parameter &
        coordinates$random_block == term$block_name &
        (coordinates$role == "random_sd" | startsWith(coordinates$role, "random_correlation"))
      raw <- coordinates$coordinate_name[raw_rows]
      intercept_note <- "centering induces level-specific intercepts that are not columns of the random-effect block"
      effect_note <- "centering induces level-specific lower-order effects that are not columns of the random-effect block"
      shared_note <- "its shared design columns cannot be certified to have a single SD on the original scale"
      table_note <- function(detail){
        paste0("NA: the original-scale value is unavailable because ", detail,
               ".", if (advice) " Use 'transform_scaled = FALSE' for fitted-scale values.")
      }
      if(whole_block){
        detail <- if(identical(transform$reason, "original_scale_not_identified")){
          "the random-effect design is linearly dependent"
        }else{
          "the random-effect block has no certified representation on the original predictor scale"
        }
        excluded <- c(excluded, raw)
        rows <- block_rows
        row_notes <- rep(table_note(detail), sum(rows))
        raw_notes <- rep(table_note(detail), length(raw))
      }else{
        sd_names <- unique(term$sd_parameter_names)
        sd_names <- sd_names[!is.na(sd_names)]
        leaf_of_column <- match(term$sd_parameter_names, sd_names)
        shared_leaf <- match(shared, sd_names)
        correlation_rows <- .bt_random_effect_correlation_rows(term)
        # intercepts have their own wording, other lower-order effects a common one
        columns_note <- function(columns){
          table_note(if(all(term$assign[columns] == 0L)) intercept_note else effect_note)
        }
        rows <- rep(FALSE, nrow(quantities))
        row_notes <- character()
        for(i in which(block_rows)){
          key <- quantities$extraction_key[[i]]
          note <- NULL
          if(key$evaluator %in% c("sd", "sd_variance")){
            leaf_columns <- intersect(which(leaf_of_column == key$index), unrepresented)
            if(length(leaf_columns) > 0L){
              note <- columns_note(leaf_columns)
            }else if(key$index %in% shared_leaf){
              note <- table_note(shared_note)
            }
          }else if(identical(key$evaluator, "correlation") && length(correlation_rows) > 0L){
            row <- correlation_rows[[key$index]]
            involved <- intersect(row$columns, unrepresented)
            if(length(involved) > 0L){
              note <- columns_note(involved)
            }else if(identical(row$type, "level") &&
                     any(leaf_of_column[.bt_random_effect_correlation_row_unit_columns(row)] %in% shared_leaf)){
              # the level cells of a unit without one original-scale SD
              note <- table_note(shared_note)
            }
          }
          if(!is.null(note)){
            rows[i] <- TRUE
            row_notes <- c(row_notes, note)
          }
        }
        # Raw coordinates: those of an unrepresented column (its SD, its
        # correlation matrix entries) and, because they require the complete
        # correlation matrix, the Cholesky factor and its primitives; the SD
        # coordinate of a shared leaf. Slope-only entries and the semantic
        # correlations of represented columns remain valid.
        raw_notes <- character()
        if(length(unrepresented) > 0L){
          R_names <- outer(seq_len(term$n_columns), seq_len(term$n_columns), function(i, j){
            paste0(term$parameter_stem, "_xRE_CORx_R[", i, ",", j, "]")
          })
          affected <- c(term$sd_parameter_names[unrepresented], R_names[unrepresented, ], R_names[, unrepresented],
                        as.vector(.bt_random_effect_cholesky_names(term, term$n_columns)),
                        term$correlation$primitive_names)
          affected <- intersect(raw, affected)
          raw_notes <- stats::setNames(rep(columns_note(unrepresented), length(affected)), affected)
        }
        shared_raw <- setdiff(intersect(raw, shared), names(raw_notes))
        raw_notes <- c(raw_notes, stats::setNames(rep(table_note(shared_note), length(shared_raw)), shared_raw))
        raw <- names(raw_notes)
        raw_notes <- unname(raw_notes)
      }
      unavailable <- c(unavailable, stats::setNames(
        c(row_notes, raw_notes), c(quantities$canonical_name[rows], raw)
      ))
      quantity_ids <- c(quantity_ids, quantities$quantity_id[rows])
    }
  }
  list(unavailable = unavailable, excluded = excluded, unavailable_quantity_ids = quantity_ids)
}

# 'filters' are the table's selection arguments (those of .filter_parameters()):
# a summary they exclude is not evaluated (NA), so that a table that excludes a
# block never requests its quantities; the table removes it with the same filter.
.bt_parameter_catalog_random_summary_samples <- function(
    fit, model_samples, prior_list, coordinates,
    mode = c("standard", "full", "raw", "none"),
    simplify_names = FALSE, transform_scaled = TRUE, keep_parameters = NULL,
    filters = list(), apply_modifiers = FALSE){

  mode <- match.arg(mode)
  check_bool(simplify_names, "simplify_names", allow_NA = FALSE)
  check_bool(transform_scaled, "transform_scaled", allow_NA = FALSE)
  transform_status <- if(transform_scaled && !identical(mode, "none")){
    .bt_random_effect_table_transform_status(fit, coordinates)
  }else{
    list()
  }
  if(identical(mode, "raw")){
    return(c(list(model_samples = model_samples, prior_list = prior_list), transform_status))
  }
  cleaned <- .bt_random_effect_summary_remove_raw(
    model_samples = model_samples,
    prior_list = prior_list,
    coordinates = coordinates
  )
  if(identical(mode, "none")){
    return(cleaned)
  }

  catalog <- parameter_catalog(fit, transform_scaled = transform_scaled, apply_modifiers = apply_modifiers)
  if(apply_modifiers && !transform_scaled) applied_fit <- .bt_parameter_fitted_fit(fit)
  quantities <- catalog$quantities
  keep <- startsWith(quantities$role, "random_") &
    !quantities$internal & quantities$status != "unavailable"
  if(identical(mode, "standard")){
    requested <- quantities$quantity %in% c("var_prop", "var_mult", "sd_mult") &
      (quantities$canonical_name %in% keep_parameters | quantities$role %in% keep_parameters)
    keep <- keep & (random_effects_standard_quantities(quantities) | requested)
  }
  quantities <- quantities[keep, , drop = FALSE]
  quantities <- .bt_parameter_catalog_random_summary_order(
    quantities,
    mode = mode
  )
  if(nrow(quantities) == 0L){
    return(cleaned)
  }

  summary_columns <- vector("list", nrow(quantities))
  summary_priors <- lapply(seq_len(nrow(quantities)), function(i){
    .bt_parameter_catalog_random_summary_prior(
      fit,
      quantities[i, , drop = FALSE],
      simplify_names = simplify_names
    )
  })
  names(summary_priors) <- quantities$canonical_name
  omitted <- do.call(.filter_parameters, c(
    list(prior_list = c(cleaned$prior_list, summary_priors)), filters, list(remove_spike_0 = FALSE)
  ))
  fitted_quantity_ids <- character()
  for(i in seq_len(nrow(quantities))){
    quantity <- quantities[i, , drop = FALSE]
    # Reuse the catalog's evaluator, but select the table's requested scale.
    # Fitted summaries do not need the original-scale covariance dependencies.
    values <- if(quantity$canonical_name %in% c(names(transform_status$unavailable), omitted)){
      rep(NA_real_, nrow(model_samples))
    }else if(apply_modifiers && !is.null(quantity$extraction_key[[1L]]$modifier)){
      as.numeric(as.matrix(.bt_parameter_draws_from_quantities(
        if(transform_scaled) fit else applied_fit, quantity, model_samples, apply_modifiers = TRUE
      )))
    }else{
      .bt_parameter_draw_random_summary(
        fit = fit, key = quantity$extraction_key[[1L]],
        model_samples = as.matrix(model_samples), transform_scaled = transform_scaled,
        shared_leaf = "na", apply_modifiers = FALSE
      )
    }
    if(length(values) != nrow(model_samples)){
      stop(
        "A semantic random-effect summary could not be aligned with the fitted posterior draws.",
        call. = FALSE
      )
    }
    summary_columns[[i]] <- as.numeric(values)
    key <- quantity$extraction_key[[1L]]
    if(!transform_scaled && key$evaluator %in% c("sd", "sd_variance", "correlation") &&
       !.bt_parameter_catalog_random_sd_is_direct(
         .bt_parameter_catalog_find_random_term(fit, key),
         key$formula_parameter, attr(fit, "formula_scale", exact = TRUE))){
      fitted_quantity_ids <- c(fitted_quantity_ids, quantity$quantity_id)
    }
  }
  names(summary_columns) <- quantities$canonical_name
  summary_matrix <- do.call(cbind, summary_columns)
  colnames(summary_matrix) <- quantities$canonical_name

  c(list(
    model_samples = cbind(cleaned$model_samples, summary_matrix),
    prior_list = c(cleaned$prior_list, summary_priors),
    fitted_quantity_ids = fitted_quantity_ids
  ), transform_status)
}

.bt_parameter_catalog_random_summary_order <- function(quantities, mode){

  if(nrow(quantities) < 2L || !identical(mode, "standard")){
    return(quantities)
  }
  quantity_order <- match(
    quantities$quantity,
    c(
      "sd_total", "sd_common", "sd", "sd_mult",
      "var_prop", "var_mult", "inclusion", "cor", "cor_total"
    )
  )
  quantities[order(quantity_order, na.last = TRUE), , drop = FALSE]
}

#' Select standard random-effect quantities from a parameter catalog
#'
#' @description Identifies the random-effect rows displayed by
#' [JAGS_estimates_table()] in standard mode. These include directly specified
#' block SDs, allocation aggregate SDs, correlations, and inclusion indicators.
#' Allocations across blocks and random-coefficient allocations display
#' variance shares. Mean-variance allocations across level-specific SDs
#' display variance multipliers relative to the common variance.
#'
#' @param quantities The `quantities` data frame from [parameter_catalog()]
#'   or [parameter_catalog_extend()], or a subset of its rows.
#' @return A logical vector in input order. Internal, unavailable, nonrandom
#'   and other providers' rows are `FALSE`.
#' @export
random_effects_standard_quantities <- function(quantities){

  if(!is.data.frame(quantities) ||
     !all(c("provider", "role", "internal", "status", "quantity", "owner_type", "scale_role", "extraction_key") %in% names(quantities))){
    stop("'quantities' must be the quantities data frame of a parameter catalog.", call. = FALSE)
  }
  selected <- quantities$provider == "BayesTools" & startsWith(quantities$role, "random_") &
    !quantities$internal & quantities$status != "unavailable"
  eligible <- quantities[selected, , drop = FALSE]
  allocation_derived <- vapply(eligible$extraction_key, function(key){
    isTRUE(key$allocation_derived)
  }, logical(1))
  correlation <- eligible$quantity %in% c("cor", "cor_total")
  inclusion   <- eligible$quantity == "inclusion"
  block_scale <- eligible$owner_type == "random_block" &
    eligible$quantity == "sd" &
    !allocation_derived
  allocation <- eligible$owner_type == "variance_allocation" & (
    eligible$quantity %in% c("sd_total", "sd_common") | .bt_standard_allocation_quantity(eligible))

  selected[selected] <- correlation | inclusion | block_scale | allocation
  selected
}

# The preferred relative quantity belongs to its allocation in the catalog.
# Eligibility is handled separately so that a broad posterior request can
# retain the reason a standard coefficient share was unavailable.
.bt_standard_allocation_quantity <- function(quantities){

  allocation <- quantities$provider == "BayesTools" & quantities$owner_type == "variance_allocation"
  selected <- allocation & quantities$quantity == "var_prop" & quantities$scale_role == "total"
  common <- allocation & quantities$quantity %in% c("var_prop", "var_mult") & quantities$scale_role == "common"
  preferred <- vapply(quantities$extraction_key[common], function(key){
    value <- key[["standard_quantity"]]
    if(!identical(value, "var_mult") && !identical(value, "var_prop")){
      .bt_parameter_selection_stop("The allocation has no supported standard quantity. Rebuild the catalog with 'parameter_catalog(fit)'.")
    }
    value
  }, character(1))
  selected[common] <- quantities$quantity[common] == preferred
  selected
}

.bt_parameter_catalog_random_summary_prior <- function(
    fit, quantity, simplify_names = FALSE){

  key <- quantity$extraction_key[[1L]]
  random_term <- if(nzchar(key$random_block)){
    .bt_parameter_catalog_find_random_term(fit, key)
  }else{
    NULL
  }
  allocation <- if(!is.null(key$allocation_label)){
    .bt_parameter_catalog_find_allocation(fit, key, random_term)
  }else{
    NULL
  }
  component_label <- .bt_random_effect_semantic_quantity_name(
    quantity$quantity,
    quantity$arguments[[1L]]
  )
  summary_label <- .bt_label(
    quantity$label_parts[[1L]],
    style          = "table",
    formula_prefix = FALSE,
    simplify       = simplify_names
  )
  block_quantity <- identical(quantity$owner_type, "random_block")
  .bt_random_effect_summary_prior(
    parameter = quantity$formula_parameter,
    type = quantity$quantity,
    label = summary_label,
    component_label = component_label,
    block = if(!block_quantity || is.null(random_term)) NULL else random_term$block_name,
    grouping = if(!block_quantity || is.null(random_term)) NULL else random_term$group_label,
    structure = if(!block_quantity || is.null(random_term)) NULL else
      .bt_random_effect_summary_term_structure(random_term),
    effect_label = if(!block_quantity || is.null(random_term)) NULL else quantity$owner_name,
    allocation = if(is.null(allocation)) NULL else key$allocation_label,
    allocation_metadata = allocation,
    allocation_index = if(is.null(key$index)) NULL else key$index,
    component = if(nzchar(quantity$component)) quantity$component else NULL
  )
}

.bt_random_effect_summary_raw_sd_display_names <- function(names, raw_names,
                                                           random_term,
                                                           prefix){

  if(!is.null(random_term$sd_binding) &&
     .bt_random_sd_binding_has_external_source(random_term$sd_binding) &&
     !isTRUE(random_term$sd_binding$true_allocation)){
    return(names)
  }

  sd_names <- unique(random_term$sd_parameter_names)
  sd_names <- sd_names[!is.na(sd_names)]
  if(length(sd_names) == 0L){
    return(names)
  }

  components <- .bt_random_effect_summary_sd_components(random_term, sd_names)
  labels <- paste0(prefix, vapply(
    components,
    .bt_random_effect_sd_summary_label,
    character(1),
    random_term = random_term
  ))

  # `raw_names` are coordinate names: each SD coordinate takes the label of
  # its own component, one to one. Level-renamed SD names are never matched
  # here; with index-like levels the renamed `sd[2]` (level 2) equals the
  # coordinate `sd[2]` of level 3.
  matches <- match(raw_names, sd_names)
  names[!is.na(matches)] <- labels[matches[!is.na(matches)]]

  names
}

# The quantity names of the scalar-correlation coordinates of a structured
# block on their sampling scales, keyed by the coordinate suffix.
.bt_random_effect_rho_quantities <- c(
  rho = "cor",
  rho_z = "cor (Fisher z)",
  rho_logit = "cor (logit)"
)

.bt_random_effect_summary_raw_rho_display_names <- function(names, raw_names,
                                                            random_term,
                                                            prefix){

  stem <- random_term$parameter_stem
  if(is.null(stem) || length(stem) != 1L || !nzchar(stem)){
    return(names)
  }

  owner <- .bt_random_effect_public_name(random_term)
  rho_names <- c(
    rho = paste0(stem, "_rho"),
    rho_z = paste0(stem, "_rho_z"),
    rho_logit = paste0(stem, "_rho_logit")
  )
  rho_quantities <- .bt_random_effect_rho_quantities
  for(rho_label in names(rho_names)){
    names[raw_names == rho_names[[rho_label]]] <- .bt_random_effect_semantic_name(
      parameter = "",
      owner = owner,
      quantity = rho_quantities[[rho_label]],
      formula_prefix = FALSE
    )
    names[raw_names == rho_names[[rho_label]]] <- paste0(
      prefix,
      names[raw_names == rho_names[[rho_label]]]
    )
  }

  names
}

.bt_random_effect_summary_raw_matrix_display_names <- function(names,
                                                               raw_names,
                                                               random_term,
                                                               prefix){

  stem <- random_term$parameter_stem
  if(is.null(stem) || length(stem) != 1L || !nzchar(stem)){
    return(names)
  }

  components <- .bt_random_effect_summary_column_components(random_term)
  group <- .bt_random_effect_summary_group_label(random_term)
  group_levels <- random_term$group_levels

  names <- .bt_random_effect_summary_raw_correlation_matrix_names(
    names = names,
    raw_names = raw_names,
    stem = stem,
    matrix = "_xRE_CORx_R",
    label = "cor",
    components = components,
    group = group,
    prefix = prefix
  )
  names <- .bt_random_effect_summary_raw_correlation_matrix_names(
    names = names,
    raw_names = raw_names,
    stem = stem,
    matrix = "_xRE_CORx_L",
    label = "cor_chol",
    components = components,
    group = group,
    prefix = prefix
  )
  names <- .bt_random_effect_summary_raw_effect_matrix_names(
    names = names,
    raw_names = raw_names,
    stem = stem,
    matrix = "_xRE_Zx",
    label = "z",
    components = components,
    group = group,
    group_levels = group_levels,
    prefix = prefix
  )
  names <- .bt_random_effect_summary_raw_effect_matrix_names(
    names = names,
    raw_names = raw_names,
    stem = stem,
    matrix = "_xRE_COEFx",
    label = "coef",
    components = components,
    group = group,
    group_levels = group_levels,
    prefix = prefix
  )

  names
}

# Raw labels of the LKJ primitives of a correlated block: primitive `p` (and
# its canonical partial correlation) belongs to the pair (i, j) of vine
# variables of the LKJ-Cholesky construction, labelled by their components,
# `lkj_u(<i>,<j> | <group>)` and `lkj_cpc(<i>,<j> | <group>)`. A free primitive
# keeps the index of its pair (the fixed ones of an exchangeable unit are not
# coordinates).
.bt_random_effect_summary_raw_lkj_display_names <- function(names, raw_names,
                                                            random_term,
                                                            prefix){

  correlation <- random_term$correlation
  if(!is.list(correlation) || !identical(correlation$type, "lkj")){
    return(names)
  }
  components <- .bt_random_effect_summary_column_components(random_term)
  group <- .bt_random_effect_summary_group_label(random_term)
  if(length(components) < 2L){
    return(names)
  }
  layout <- .bt_random_effect_lkj_layout(
    random_term,
    length(components),
    context = "Random-effect summary metadata"
  )
  pairs <- .bt_lkj_cholesky_cpc_pairs(K = length(components))[layout$free_pairs, , drop = FALSE]
  components <- components[layout$vine_order]
  labels <- list(
    lkj_u   = correlation$primitive_names,
    lkj_cpc = correlation$cpc_names
  )
  for(label in names(labels)){
    index <- match(raw_names, labels[[label]])
    for(i in which(!is.na(index))){
      pair <- pairs[index[[i]], , drop = FALSE]
      names[i] <- paste0(
        prefix, label, "(",
        components[pair$i], ",", components[pair$j],
        " | ", group, ")"
      )
    }
  }

  names
}

.bt_random_effect_summary_raw_correlation_matrix_names <- function(names,
                                                                   raw_names,
                                                                   stem,
                                                                   matrix,
                                                                   label,
                                                                   components,
                                                                   group,
                                                                   prefix){

  matrix_prefix <- paste0(stem, matrix)
  matches <- startsWith(raw_names, paste0(matrix_prefix, "["))
  for(i in which(matches)){
    index <- .bt_random_effect_summary_matrix_index(raw_names[i], matrix_prefix)
    if(anyNA(index) || any(index < 1L) || any(index > length(components))){
      next
    }
    names[i] <- paste0(
      prefix,
      label,
      "(",
      components[index[1L]],
      ",",
      components[index[2L]],
      " | ",
      group,
      ")"
    )
  }

  names
}

.bt_random_effect_summary_raw_effect_matrix_names <- function(names,
                                                              raw_names,
                                                              stem,
                                                              matrix,
                                                              label,
                                                              components,
                                                              group,
                                                              group_levels,
                                                              prefix){

  matrix_prefix <- paste0(stem, matrix)
  matches <- startsWith(raw_names, paste0(matrix_prefix, "["))
  for(i in which(matches)){
    index <- .bt_random_effect_summary_matrix_index(raw_names[i], matrix_prefix)
    if(anyNA(index) || index[2L] < 1L || index[2L] > length(components)){
      next
    }
    # A group row is labelled by its group level; a positional index would
    # read as the level with that label.
    if(is.null(group_levels) || index[1L] < 1L ||
       index[1L] > length(group_levels)){
      .bt_stop_refit_required(
        "Random-effect summary metadata do not identify group ", index[1L],
        " of grouping factor '", group, "'. ",
        "Refit the model with the current BayesTools version."
      )
    }
    group_level <- as.character(group_levels[index[1L]])
    names[i] <- paste0(
      prefix,
      label,
      "(",
      group,
      "[",
      group_level,
      "], ",
      components[index[2L]],
      ")"
    )
  }

  names
}

.bt_random_effect_summary_matrix_index <- function(x, prefix){

  rest <- substring(x, nchar(prefix) + 1L)
  if(!grepl("^\\[[0-9]+,[0-9]+\\]$", rest)){
    return(c(NA_integer_, NA_integer_))
  }

  as.integer(strsplit(substr(rest, 2L, nchar(rest) - 1L), ",", fixed = TRUE)[[1]])
}
