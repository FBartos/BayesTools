# A design has one owner. The compiler and prediction both use its exact
# columns, even when JAGS needs different internal identifiers.
bt_regression <- function(design, likelihood, data, priors, nulls = list(), derived = character(),
                          scale = NULL, auxiliary = list()) {
  .design_check(design)
  priors <- bt_expand_priors(design, priors)
  if (length(nulls)) nulls <- bt_expand_priors(design, nulls)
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
      if (!inherits(law,"structured_law") && !is.null(law$contrast) && (!length(factors) || any(design$contrast[factors] != law$contrast))) {
        .model_stop(paste("The factor coding for", id, "does not agree with its fitted design."))
      }
    }
  }
  # Scale predictors multiply a positive standard deviation. The intercept
  # has its own law on the natural scale, including its normalization.
  ids <- design$ids
  nodes <- paste0("coefficient", seq_along(ids))
  groups <- design$terms
  terms <- paste(sprintf("%s * X[i,%d]", nodes, seq_along(nodes)), collapse = " + ")
  code <- sprintf("for(i in 1:N){ eta[i] <- %s }", terms)
  inputs <- list(N = nrow(design$matrix), X = unname(design$matrix))
  if (!is.null(scale)) {
    .design_check(scale)
    slopes <- which(scale$terms != "intercept")
    if (nrow(scale$matrix) != inputs$N || !"intercept" %in% scale$terms ||
        !"tau" %in% names(priors) || !all(scale$ids[slopes] %in% names(priors))) {
      .model_stop("The scale design requires aligned rows, tau and one prior per slope.")
    }
    terms <- "0"
    if (length(slopes)) {
      scale_nodes <- paste0("scaleB", seq_along(slopes))
      inputs$XS <- unname(scale$matrix[, slopes, drop = FALSE])
      ids <- c(ids, scale$ids[slopes])
      nodes <- c(nodes, scale_nodes)
      groups <- c(groups, paste0("scale:", scale$terms[slopes]))
      terms <- paste(sprintf("%s * XS[i,%d]", scale_nodes, seq_along(slopes)), collapse = " + ")
    }
    code <- c(code, sprintf("for(i in 1:N){ spread[i] <- tau * exp(%s) }", terms))
  }
  additional <- setdiff(names(priors), ids)
  if (any(additional %in% groups) || anyDuplicated(ids)) .model_stop("The parameter names overlap.")
  ids <- c(ids, additional)
  nodes <- c(nodes, additional)
  groups <- c(groups, additional)
  if (length(auxiliary)) {
    if (!.valid_ids(names(auxiliary)) || any(names(auxiliary) %in% ids)) .model_stop("Invalid auxiliary IDs.")
    aux_nodes <- paste0("auxiliary", seq_along(auxiliary))
    code <- c(code, vapply(seq_along(auxiliary), function(i) bt_law_jags(auxiliary[[i]], aux_nodes[i]), ""))
    derived <- c(derived, setNames(aux_nodes, names(auxiliary)))
  }
  syntax <- paste(c("model {", code, likelihood, "}"), collapse = "\n")
  .compile_model(syntax, c(inputs, data), priors[ids], nodes, groups, nulls,
                 derived, design, scale, auxiliary)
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
