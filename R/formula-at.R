#' Fixed predictor at supplied coordinates
#'
#' Evaluate an alternative batch of parameter rows against the same formula
#' design. Rows can be proposals. They are never a replacement posterior or
#' an extension state. The original scaling and factor coding apply to new data.
#'
#' @param fit A fitted model or a compiled formula design carrier.
#' @param parameter Name of the predictor to evaluate.
#' @param values Numeric matrix of fitted coordinates with one row per state.
#' @param data Optional evaluation data, in original predictor units.
#' @param formula Optional fixed part of the bound formula for a domain model.
#' @param priors Optional bound prior definitions for that part.
#' @return A numeric matrix with one row per state and one column per observation.
#' @export
bt_formula_at <- function(fit, parameter, values, data = NULL, formula = NULL, priors = NULL) {
  if (inherits(fit, "BayesTools_fit")) .bt_require_fit_contract(fit)
  if (inherits(values, "bt_samples")) {
    .bt_require_population(values, "bt_samples")
    owner <- values$plan$owner
    if (!inherits(fit, "bt_fit") || !inherits(owner, "bt_population") ||
        is.null(owner$source_owner) ||
        !identical(owner$source_owner, .bt_require_source(fit)$owner) ||
        !identical(owner$generation, bt_source_id(fit))) {
      .bt_population_error("The projection is not bound to this fitted source.")
    }
    values <- as.matrix(values)
  }
  if (!is.matrix(values) || !is.numeric(values) || !nrow(values) ||
      (ncol(values) && (is.null(colnames(values)) || anyNA(colnames(values)) ||
       anyDuplicated(colnames(values)) || any(!nzchar(colnames(values)))))) {
    .bt_request_error("Supply an aligned numeric matrix with uniquely named fitted coordinates.")
  }
  .bt_apply_modifiers_supplied_check(values, "values")
  # The numerical evaluator accepts an explicit batch. No synthetic MCMC
  # object, replacement fit or new prior defaults are needed.
  result <- .bt_JAGS_evaluate_formula(fit, parameter = parameter,
    posterior = as.matrix(values), formula_target = "fixed", data = data,
    formula = formula, prior_list = priors)
  t(result)
}
