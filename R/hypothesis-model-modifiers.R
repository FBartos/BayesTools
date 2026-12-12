# Which common scalar relates the applied target to the declared one?
# Inspect the contributors of every selected original-scale row. In
# particular a lower-order coefficient can receive another term's shift.
.hypothesis_applied_scale <- function(fit, selected, original){

  entry <- selected[["entry"]]
  q <- parameter_catalog(fit, transform_scaled = original, apply_modifiers = TRUE)$quantities
  ids <- c(entry[["quantity_id"]], unlist(entry[["member_quantity_ids"]], use.names = FALSE))
  rows <- q[q$quantity_id %in% ids, , drop = FALSE]
  refuse <- function() .bt_apply_modifiers_unsupported("hypothesis_BF()",
    paste0("the applied target '", selected[["parameter"]], "' needs its joint multiplier law"))
  if(!nrow(rows)) refuse()
  factors <- list()
  for(i in seq_len(nrow(rows))){
    row <- rows[i, , drop = FALSE]
    key <- row$extraction_key[[1L]]
    m <- key$modifier
    if(is.null(m) || isTRUE(m$declared_law)){
      if(!identical(row$status, "structural") || !isTRUE(row$fixed_value == 0)){
        factors[[length(factors) + 1L]] <- list(scale = 1)
      }
      next
    }
    .bt_apply_modifiers_gated_check(row)
    .bt_apply_modifiers_undefined_check(row)
    if(identical(m$route, "basis") && identical(row$role, "fixed_coefficient")){
      # The intercept is already expressed in response units. The same
      # holds for an unmodified target receiving a centering shift.
      declaration <- .bt_apply_modifiers_fixed_declarations(attr(fit, "formula_design")[[row$formula_parameter]])
      target <- declaration[[key$dependencies[[1L]]]]
      if(is.null(target)){
        factors[[length(factors) + 1L]] <- list(scale = 1)
        next
      }
      if(identical(target$type, "constant")){
        factors[[length(factors) + 1L]] <- list(scale = target$value)
        next
      }
    }
    if(length(m$declarations) != 1L) refuse()
    d <- m$declarations[[1L]]
    if(identical(d$type, "state") && .bt_formula_multiplier_is_expression(d$name)) refuse()
    k <- .bt_formula_multiplier_constant(d, .bt_apply_modifiers_constants(fit, row$formula_parameter))
    if(!is.null(k)){
      scale <- if(isTRUE(m$sign)) sign(k) else if(isTRUE(m$sd)) abs(k)^m$power else k
      if(!is.finite(scale) || scale == 0) refuse()
      factors[[length(factors) + 1L]] <- list(scale = scale)
    }else{
      prior <- attr(fit, "prior_list", exact = TRUE)[[d$name]]
      jeffreys_scale <- is.prior.improper(prior) && identical(prior$type, "scale")
      if((!jeffreys_scale && !.bt_apply_modifiers_nonzero(d, m$laws)) || isTRUE(m$sign)) refuse()
      positive <- jeffreys_scale || isTRUE(m$sd) || .bt_apply_modifiers_positive(d, fit, m$laws)
      factors[[length(factors) + 1L]] <- list(name = d$name, positive = positive, power = m$power)
    }
  }
  if(!length(factors)) return(list(scale = 1))
  factors <- unique(factors)
  if(length(factors) != 1L) refuse()
  factors[[1L]]
}

.hypothesis_applied_statement <- function(plan, fit){

  multiplier <- .hypothesis_applied_scale(fit, plan$selected, plan$transform_scaled)
  k <- multiplier$scale
  if(isTRUE(k == 1)) return(plan)
  refuse <- function() .bt_apply_modifiers_unsupported("hypothesis_BF()",
    paste0("the statement depends on the multiplier of '", plan$parameter, "'"))
  homogeneous <- function(expr){
    if(!is.call(expr)) return(FALSE)
    op <- .hypothesis_call_name(expr)
    if(op %in% c("(", "!")) return(homogeneous(expr[[2L]]))
    if(op %in% c("&", "|", "&&", "||")) return(homogeneous(expr[[2L]]) && homogeneous(expr[[3L]]))
    comparison <- .hypothesis_affine_comparison(expr, .hypothesis_expression_symbols(expr))
    !is.null(comparison) && isTRUE(comparison$form$constant == 0)
  }
  # For a constant multiplier rewrite the whole comparison, including the
  # order reversal for a negative scale. Preserve the submitted labels.
  rescale <- function(expr){
    if(is.name(expr)) return(call("*", k, expr))
    if(!is.call(expr)) return(expr)
    as.call(c(list(expr[[1L]]), lapply(as.list(expr)[-1L], rescale)))
  }
  convert <- function(side){
    if(identical(side$type, "unconstrained")) return(side)
    expr <- .bt_hypothesis_node_language(side$expression)
    if(identical(side$type, "region")){
      if(is.null(k)){
        if(!isTRUE(multiplier$positive) || !homogeneous(expr)) refuse()
      }else{
        side$expression <- .bt_hypothesis_ast_node(rescale(expr))
      }
    }else{
      form <- .hypothesis_affine_read(expr, .hypothesis_expression_symbols(expr))
      if(is.null(form)) refuse()
      shift <- form$constant / form$divisor
      if(is.null(k)){
        if(side$value != shift) refuse()
      }else{
        side$value <- shift + (side$value - shift) / k
        if(!is.finite(side$value)) refuse()
      }
    }
    .bt_hypothesis_refresh_side(side)
  }
  statement <- plan$hypothesis$statements[[1L]]
  statement$left <- convert(statement$left)
  statement$right <- if(statement$explicit) convert(statement$right) else .bt_hypothesis_complement_side(statement$left)
  statement$source <- .bt_hypothesis_render_statement(statement)
  plan$hypothesis$statements[[1L]] <- statement
  plan$refs <- hypothesis_parse_point_reference(plan$hypothesis, allow_compound = TRUE)
  plan$modifier_scale <- k
  plan$nested_modifier <- is.null(k) && nrow(plan$refs) > 0L
  plan
}
