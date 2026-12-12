# Match a fitted column to its semantic quantity on the requested scale.
# The fitted row owns the coordinate even when its original-scale SD is a
# composite of several rows of a covariance matrix.
.bt_applied_mixed_quantities <- function(fit, catalog){

  fitted <- parameter_catalog(fit, transform_scaled = FALSE, apply_modifiers = FALSE)$quantities
  columns <- vapply(fitted$extraction_key, function(key){
    if(isTRUE(key$evaluator %in% c("sd", "allocation_sd")) && length(key$source_parameter)){
      return(key$source_parameter)
    }
    .bt_applied_coordinate(key)
  }, character(1))
  ids <- fitted$quantity_id[nzchar(columns)]
  stats::setNames(match(ids, catalog$quantities$quantity_id), columns[nzchar(columns)])
}

.bt_applied_mixed_finish <- function(out, fit, raw, original, n_grid, event){

  # Conditional rows are a subset of the chains, so their original MCMC
  # start/end no longer describe the matrix supplied to the catalog.
  if(length(event$conditional)) raw <- .bt_draws_plain(raw)
  catalog <- parameter_catalog(fit, transform_scaled = original, apply_modifiers = TRUE)
  columns <- .bt_applied_mixed_quantities(fit, catalog)
  context <- .bt_applied_prior_context(fit, n_grid, condition_event = event)
  source <- if(original) fit else .bt_parameter_fitted_fit(fit)
  densities <- list()
  priors <- attr(fit, "prior_list", exact = TRUE)
  for(owner in names(out)){
    x <- out[[owner]]
    coordinates <- .prior_linear_prior_columns(owner, priors[[owner]])
    rows <- columns[coordinates]
    if(anyNA(rows) || !length(rows) || length(rows) != NCOL(x)){
      if(!is.null(attr(priors[[owner]], "multiply_by", exact = TRUE))){
        .bt_apply_modifiers_unsupported("as_mixed_posteriors()", paste0("no complete applied source for '", owner, "'"))
      }
      out[[owner]] <- .bt_meta_set(x, "apply_modifiers", TRUE)
      next
    }
    quantities <- catalog$quantities[rows, , drop = FALSE]
    keys <- quantities$extraction_key
    modifiers <- lapply(keys, `[[`, "modifier")
    modified <- vapply(modifiers, function(m) !is.null(m) && !isTRUE(m$declared_law), logical(1))
    converted <- modified | (original & quantities$role == "random_sd")
    if(!any(converted)){
      out[[owner]] <- .bt_meta_set(x, "apply_modifiers", TRUE)
      next
    }
    labels <- unique(unlist(lapply(modifiers, `[[`, "label")))
    values <- as.matrix(.bt_draws_plain(x))
    laws <- list()
    failures <- list()
    for(i in which(converted)){
      quantity <- quantities[i, , drop = FALSE]
      values[, i] <- as.numeric(as.matrix(.bt_parameter_draws_from_quantities(
        source, quantity, model_samples = raw, apply_modifiers = TRUE)))
      law <- tryCatch({
        if(modified[[i]]){
          .bt_applied_prior_density(source, quantity, n_grid, context$tail_prob, context = context)
        }else{
          .bt_parameter_prior_density_quantity(source, .bt_parameter_selection_new(catalog, quantity),
                                                n_grid, context$tail_prob, owner %in% event$conditional)
        }
      }, BayesTools_formula_measure_unavailable = identity)
      if(inherits(law, "condition")){
        failures[[as.character(i)]] <- law
      }else{
        laws[[coordinates[[i]]]] <- law
      }
    }
    if(is.prior.ordered(priors[[owner]])){
      # The raw table reports the applied total, with the original shares.
      display <- .bt_ordered_raw_table_samples(x)
      totals <- .prior_ordered_total_monitor_names(priors[[owner]], owner)
      display <- .bt_draws_transform_values(display, function(old){
        for(total in intersect(totals, colnames(old))){
          row <- catalog$quantities[columns[[total]], , drop = FALSE]
          old[, total] <- as.numeric(as.matrix(.bt_parameter_draws_from_quantities(
            source, row, model_samples = raw, apply_modifiers = TRUE)))
        }
        old
      })
      attr(x, "applied_ordered") <- display
    }
    x <- .bt_draws_transform_values(x, function(old) if(is.matrix(old)) values else as.numeric(values))
    if(original){
      x <- .bt_draws_set_original_scale_quantities(x, if(is.matrix(x)) colnames(x) else owner)
    }
    x <- .bt_meta_assign(x, list(support = NULL, posterior_density = NULL, posterior_ordinate = NULL,
      prior_context = context, apply_modifiers = TRUE, transform_scaled = original,
      original_scale_quantities = NULL, ordered_source = NULL, components = NULL))
    if(any(nzchar(labels))) attr(x, "modifier_label") <- paste(labels[nzchar(labels)], collapse = ", ")
    if(!is.matrix(x)){
      law <- laws[[coordinates[[1L]]]]
      x <- .bt_meta_set(x, "prior_density", law)
      plan <- .bt_parameter_gate_plan(source, quantities)
      states <- .bt_parameter_gate_states(source, plan, nrow(raw), model_samples = raw, with_event = FALSE)
      states <- .bt_applied_atom_states(source, quantities, states, raw)
      atoms <- .bt_parameter_mixed_posterior_atoms(source, quantities, law, plan, states,
        rep(TRUE, nrow(raw)), as.numeric(values))
      x <- .bt_meta_set(x, "atoms", atoms)
      support <- quantities$support[[1L]]
      if(length(event$conditional)) support <- .bt_parameter_gate_conditioned_support(support, law)
      x <- .posterior_support_set(x, support)
      weights <- .bt_applied_prior_weights(keys[[1L]])
      if(length(weights) && identical(quantities$role, "fixed_coefficient")){
        x <- .bt_meta_set(x, "linear_weights", weights)
      }
    }else{
      if(original && identical(quantities$role[[1L]], "fixed_coefficient")){
        design <- attr(fit, "formula_design")[[quantities$formula_parameter[[1L]]]]
        attr(x, "applied_basis") <- .bt_applied_basis(design, parameter_coordinates(fit))
      }
      atoms <- .posterior_atoms_get(x, allow_partial = TRUE)
      if(any(vapply(modifiers, .bt_applied_shifted, logical(1)))){
        x <- .bt_applied_shifted_factor_atoms(x, source, quantities, raw)
      }else if(!is.null(atoms) && nrow(atoms$locations) && any(atoms$locations != 0)){
        scales <- lapply(modifiers, .bt_apply_modifiers_constant)
        if(any(vapply(scales, is.null, logical(1)))){
          .bt_apply_modifiers_unsupported("as_mixed_posteriors()", "a factor has nonzero atoms under a sampled multiplier")
        }
        x <- .posterior_atoms_set(x, .posterior_atoms_linear_transform(atoms,
          diag(unlist(scales), nrow = length(scales)), column_names = colnames(x)))
      }
    }
    for(index in names(failures)){
      failure <- failures[[index]]
      column <- if(is.matrix(x)) colnames(x)[as.integer(index)] else owner
      x <- .bt_formula_measure_mark(x, column, "prior_density", failure$detail, cause = failure$reason)
    }
    densities <- c(densities, laws)
    out[[owner]] <- x
  }
  out <- .bt_meta_assign(out, list(apply_modifiers = TRUE, prior_context = context,
    posterior_density = NULL, posterior_densities = NULL, posterior_ordinate = NULL, posterior_ordinates = NULL,
    transform_scaled = original, prior_densities = densities))
  .bt_apply_modifiers_mark_source(out, fit)
}

# The fitted factor's gate no longer suffices after centering. A joint
# atom needs every coordinate to be a point in the same draws.
.bt_applied_shifted_factor_atoms <- function(x, fit, quantities, raw){

  locations <- matrix(NA_real_, nrow(raw), ncol(x), dimnames = list(NULL, colnames(x)))
  for(i in seq_len(ncol(x))){
    q <- quantities[i, , drop = FALSE]
    plan <- .bt_parameter_gate_plan(fit, q)
    states <- .bt_parameter_gate_states(fit, plan, nrow(raw), model_samples = raw)
    states <- .bt_applied_atom_states(fit, q, states, raw)
    if(is.null(states) && .bt_parameter_point_free(fit, q)) next
    if(!isTRUE(states$known)){
      x <- .bt_meta_set(x, "atoms", NULL)
      return(.bt_formula_measure_mark(x, colnames(x)[[i]], "atoms",
        "The joint gate states of the original-scale applied factor are unavailable."))
    }
    locations[, i] <- states$atom
  }
  atoms <- function(columns, marginals = NULL){
    cells <- locations[, columns, drop = FALSE]
    point <- stats::complete.cases(cells)
    .posterior_atoms_new(cells[point, , drop = FALSE], rep(1 / nrow(raw), sum(point)),
      column_names = columns, source = "formula_structure", continuous_rows = !point,
      marginals = marginals)
  }
  marginals <- stats::setNames(lapply(colnames(x), atoms), colnames(x))
  .posterior_atoms_set(x, atoms(colnames(x), marginals))
}
