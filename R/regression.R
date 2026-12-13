# A design has one owner. The compiler and prediction both use its exact
# columns, even when JAGS needs different internal identifiers.
bt_regression <- function(design, likelihood, data, priors, nulls = list(), derived = character()) {
  .design_check(design)
  if (!is.character(likelihood) || !length(likelihood) || anyNA(likelihood)) {
    .model_stop("Supply JAGS statements for the likelihood.")
  }
  if (!all(design$ids %in% names(priors)) || any(c("X", "N") %in% names(data))) {
    .model_stop("Provide one law for each design coordinate. X and N belong to the design.")
  }
  for (j in seq_along(design$ids)) {
    id <- design$ids[j]
    factors <- intersect(names(design$contrast), design$variables[design$columns[j, ] > 0L])
    for (law in list(priors[[id]], nulls[[id]])) {
      if (!is.null(law$contrast) && (!length(factors) || any(design$contrast[factors] != law$contrast))) {
        .model_stop(paste("The factor coding for", id, "does not agree with its fitted design."))
      }
    }
  }
  additional <- setdiff(names(priors), design$ids)
  if (any(additional %in% design$terms)) .model_stop("A model parameter would alias a predictor gate.")
  ids <- c(design$ids, additional)
  nodes <- paste0("coefficient", seq_along(design$ids))
  expression <- paste(sprintf("%s * X[i,%d]", nodes, seq_along(nodes)), collapse = " + ")
  syntax <- paste(c("model {", sprintf("for(i in 1:N){ eta[i] <- %s }", expression),
                    likelihood, "}"), collapse = "\n")
  inputs <- c(list(N = nrow(design$matrix), X = unname(design$matrix)), data)
  .compile_model(syntax, inputs, priors[ids], c(nodes, additional),
                 c(design$terms, additional), nulls, derived, design)
}

bt_formula_at <- function(fit, newdata = NULL, coefficients = NULL) {
  .require_fit(fit)
  design <- fit$model$design
  .design_check(design)
  X <- if (is.null(newdata)) design$matrix else bt_design_at(design, newdata)
  if (is.null(coefficients)) {
    coefficients <- as.matrix(bt_samples(fit$population, design$ids))
  }
  if (!is.matrix(coefficients) || !is.numeric(coefficients) || any(!is.finite(coefficients)) ||
      !nrow(coefficients) || !.valid_ids(colnames(coefficients)) ||
      !setequal(colnames(coefficients), design$ids)) {
    .model_stop("Supply one finite column per fitted design coordinate.")
  }
  coefficients[, design$ids, drop = FALSE] %*% t(X)
}
