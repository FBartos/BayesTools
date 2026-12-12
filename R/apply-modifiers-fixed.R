# Fixed coefficients in units of their contributions. For the original
# predictor scale the basis multiplies the contributions themselves. There
# is no division by the multiplier of the requested coefficient.
.bt_applied_basis <- function(design, coordinates){

  parameter <- design$parameter
  scale <- .bt_formula_scale_with_logical_contrasts(design$formula_scale, design)
  if(!length(scale)) return(NULL)
  sources <- .bt_formula_coefficient_sources(design, coordinates, parameter)$source
  # The catalog also serves requests unrelated to this design. Defer a
  # missing original-scale map until a row of this formula is selected.
  tryCatch(.build_unscale_matrix(sources, scale, parameter),
    BayesTools_formula_transform_unavailable = function(e) e)
}

.bt_applied_original_weights <- function(quantity, basis){

  if(is.null(basis) || !identical(quantity$role, "fixed_coefficient")) return(NULL)
  key <- quantity$extraction_key[[1L]]
  targets <- key$dependencies
  if(!length(targets)) return(NULL)
  if(inherits(basis, "condition")) return(basis)
  if(!all(targets %in% rownames(basis))) return(NULL)
  raw <- if(identical(key$type, "factor_level")) key$weights else 1
  weights <- drop(crossprod(raw, basis[targets, , drop = FALSE]))
  names(weights) <- colnames(basis)
  other <- setdiff(names(weights)[weights != 0], targets)
  if(!length(other) && all(weights[targets] == raw)) return(NULL)
  ratio <- if(!length(other)) unique(weights[targets] / raw)
  weights <- weights[weights != 0]
  if(length(ratio) == 1L) attr(weights, "scale") <- unname(ratio)
  weights
}

.bt_applied_basis_draws <- function(fit, quantities, model_samples){

  keys <- quantities$extraction_key
  needed <- unique(unlist(lapply(keys, function(key){
    c(names(key$modifier$weights), key$modifier$nodes)
  }), use.names = FALSE))
  state <- .bt_apply_modifiers_state(fit, needed, model_samples)
  n <- nrow(state)
  out <- matrix(0, n, length(keys))
  designs <- attr(fit, "formula_design", exact = TRUE)
  for(parameter in unique(quantities$formula_parameter)){
    rows <- which(quantities$formula_parameter == parameter)
    design <- designs[[parameter]]
    multipliers <- .bt_apply_modifiers_fixed_declarations(design)
    constants <- .bt_apply_modifiers_constants(fit, parameter)
    intercept <- if(isTRUE(design$log_intercept)) paste0(parameter, "_intercept")
    for(i in rows){
      quantity <- quantities[i, , drop = FALSE]
      weights <- keys[[i]]$modifier$weights
      for(source in names(weights)){
        if(!source %in% colnames(state)){
          .bt_apply_modifiers_missing_stop(paste0("quantity '", quantity$canonical_name, "' is"), source)
        }
        value <- state[, source]
        if(identical(source, intercept)) value <- log(value)
        declaration <- multipliers[[source]]
        if(!is.null(declaration)){
          factor <- .bt_apply_modifiers_multiplier_values(declaration, state, constants, n,
            quantity, declaration$owner)
          value <- .bt_apply_modifiers_product(value, factor, quantity$canonical_name)
        }
        out[, i] <- out[, i] + .bt_apply_modifiers_product(value, weights[[source]], quantity$canonical_name)
      }
      if(identical(quantity$canonical_name, intercept)) out[, i] <- exp(out[, i])
      if(any(!is.finite(out[, i])) || (identical(quantity$canonical_name, intercept) && any(out[, i] == 0))){
        .bt_formula_transform_stop(paste0("The original-scale applied quantity '", quantity$canonical_name,
          "' is not representable. Check its source draws and predictor scales."), reason = "nonfinite_transform")
      }
    }
  }
  out
}
