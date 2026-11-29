#' @title Diagnostic prior owner of a scalar random-effect quantity
#'
#' @description Returns the prior-list name accepted by [JAGS_diagnostics()]
#' for the component indicator of a selected random-effect SD, variance or
#' correlation with a single scalar prior source. Factor coefficients can
#' share their term's indicator. An ordered increment equal to its total
#' uses the ordered term's name, whose diagnostic reads the total's indicator.
#'
#' @param fit a `BayesTools_fit`.
#' @param selection one quantity resolved by [parameter_catalog_resolve()].
#' @return The prior-list name, or `NULL` when the selected quantity has no
#'   scalar source with an indicator for at least two components. Allocation gates
#'   belong to the allocation specification. [JAGS_diagnostics()] checks the
#'   availability of the indicator in each chain for the requested statistic.
#' @seealso [parameter_declared_prior()], [parameter_gate_states()]
#' @export
parameter_diagnostic_owner <- function(fit, selection){

  source <- .bt_random_selection_source(fit, selection)
  if(is.null(source$indicator) || length(source$prior) < 2L) return(NULL)
  source$owner
}
