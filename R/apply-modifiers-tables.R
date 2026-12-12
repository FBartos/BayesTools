# Resolve an exact fitted coefficient column, as opposed to a contrast of
# several columns. Direct level cells and displayed contrast coordinates
# can both have a single unit weight.
.bt_applied_coordinate <- function(key){
  if(length(key$dependencies) == 1L &&
     (identical(key$type, "coordinate") ||
      (identical(key$type, "factor_level") && isTRUE(key$weights == 1)))){
    return(key$dependencies[[1L]])
  }
  ""
}

.bt_applied_table_samples <- function(fit, samples, raw, catalog, targets){

  quantities <- catalog$quantities
  columns <- vapply(quantities$extraction_key, .bt_applied_coordinate, character(1))
  selected <- which(nzchar(columns) & columns %in% colnames(samples))
  for(i in selected){
    key <- quantities$extraction_key[[i]]
    if(is.null(key$modifier) ||
       !(columns[[i]] %in% targets || key$modifier$owner %in% targets)) next
    row <- quantities[i, , drop = FALSE]
    values <- .bt_parameter_draws_from_quantities(fit, row, model_samples = raw, apply_modifiers = TRUE)
    samples[, columns[[i]]] <- as.numeric(as.matrix(values))
  }
  samples
}

.bt_applied_table_note <- function(quantities, names, labels){

  rows <- match(names, quantities$canonical_name)
  text <- vapply(quantities$extraction_key[rows], function(key){
    if(length(key$modifier$label)) key$modifier$label else ""
  }, character(1))
  changed <- nzchar(text)
  if(!any(changed)) return(NULL)
  paste0("Applied formula multipliers: ",
         paste(paste0(labels[changed], " (", text[changed], ")"), collapse = ", "), ".")
}

# The fitted draws carried by a mixed posterior retain each model's
# multiplier. Convert declared coefficients for a table only when this
# state identifies every multiplier, including for a subset of the list.
.bt_applied_ensemble <- function(samples, parameters, original){

  refuse <- function(owner) .bt_apply_modifiers_unsupported("ensemble_estimates_table()",
    paste0("recreate '", owner, "' with as_mixed_posteriors(..., apply_modifiers = TRUE)"))
  for(owner in parameters){
    x <- samples[[owner]]
    marker <- .bt_meta_get(x, "apply_modifiers")
    if(isTRUE(marker)) next
    if(is.null(marker)) refuse(owner)
    # A model mixture retains one prior per model for an ancillary
    # parameter such as sigma. It can supply another owner's multiplier
    # without itself being a formula coefficient or requiring conversion.
    if(is.null(.bt_meta_get(x, "formula_parameter")) && !is.null(.bt_draws_model_component(x))){
      priors <- attr(x, "prior_list", exact = TRUE)
      models <- .bt_meta_get(x, "model_probabilities")$posterior$logs
      if(length(models) && length(priors) == length(models) && all(vapply(priors, function(prior){
        is.prior(prior) && is.null(attr(prior, "parameter", exact = TRUE))
      }, logical(1))) && !.bt_samples_have_modifiers(x)) next
    }
    state <- .bt_formula_state_get(samples, owner)
    if(is.null(state)) refuse(owner)
    factor <- rep(1, NROW(x))
    labels <- character()
    for(index in unique(state$model)){
      record <- state$models[[index]]
      if(isTRUE(record$absent) || owner %in% record$zero_owners) next
      prior <- record$declaration_priors[[owner]]
      if(is.null(prior)) refuse(owner)
      parameter <- .bt_meta_get(x, "formula_parameter")
      scale <- record$formula_scale[[parameter]]
      constants <- .bt_formula_state_constants(scale)
      context <- .bt_R2_dilution_multiplier_context(record$prior_list, as.list(constants))
      if(original && length(scale)){
        # A lower-order row can absorb a shifted interaction even when its
        # own prior has no modifier. Check every nonzero basis contribution.
        spec <- .bt_formula_unscale_spec(scale)
        basis <- .build_unscale_matrix(names(spec$multipliers), scale, parameter)
        targets <- intersect(.prior_linear_prior_columns(owner, prior), rownames(basis))
        active <- colSums(abs(basis[targets, , drop = FALSE])) != 0
        for(declaration in spec$multipliers[colnames(basis)[active]]){
          if(identical(declaration$type, "constant")){
            if(declaration$value == 0) .bt_apply_modifiers_gated_stop(owner, "0")
          }else{
            law <- .bt_R2_dilution_multiplier_law(declaration$name, context)
            if(law$law %in% c("zero", "owner")) .bt_apply_modifiers_gated_stop(owner, declaration$name)
          }
        }
      }
      m <- .bt_formula_multiplier_value(attr(prior, "multiply_by", exact = TRUE))
      if(is.null(m)) next
      rows <- which(state$model == index)
      labels <- union(labels, as.character(m))
      if(is.numeric(m)){
        if(m == 0) .bt_apply_modifiers_gated_stop(owner, as.character(m))
        value <- m
      }else{
        law <- .bt_R2_dilution_multiplier_law(m, context)
        if(law$law %in% c("zero", "owner")) .bt_apply_modifiers_gated_stop(owner, m)
        value <- if(m %in% colnames(state$values)) state$values[rows, m] else if(m %in% names(constants)){
          constants[[m]]
        }else refuse(owner)
      }
      if(any(!is.finite(value))) refuse(owner)
      factor[rows] <- value
    }
    x <- .bt_draws_transform_values(x, function(old) .bt_apply_modifiers_product(old, factor, owner))
    if(length(labels)) attr(x, "modifier_label") <- paste(labels, collapse = ", ")
    samples[[owner]] <- x
  }
  samples
}
