# Resolve an event on one source and allocate occurrences before computing
# coefficients. A draw view has no right to its original chain's identity.
.bt_fitted_projection <- function(model, event, priors) {
  view <- inherits(model, "BayesTools_draws_view")
  generation <- if (view) {
    digest::digest(model[["mcmc"]], algo = "xxhash64", serializeVersion = 2L)
  } else {
    bt_source_id(model)
  }
  chains <- as.mcmc.list.BayesTools_fit(model)
  active <- length(event[["conditional"]]) > 0L
  mask <- if (active) {
    unlist(lapply(chains, function(chain) {
      .condition_event_posterior_mask(event, priors, as.matrix(chain))
    }), use.names = FALSE)
  }
  if (active && !any(mask)) return(NULL)
  owner <- bt_population(chains, generation = generation,
    events = if (active) cbind(selected = mask))
  ids <- if (ncol(chains[[1L]])) colnames(chains[[1L]]) else character()
  projection <- bt_samples(owner, ids, event = if (active) "selected")
  rows <- bt_sample_info(projection)
  list(samples = projection,
       probability = if (active) mean(mask),
       binding = list(generation = generation, view = view,
                      owner = if (!view) model[["source"]]$owner,
                      event = event[["condition_key"]], conditional = active, source = rows$source))
}

# The measure code still consumes a list of marginal values. Bind a whole
# level block at emission. Each leaf has a separate name and value check so
# moving a column cannot silently change the pairing. Mixed-event collections
# are legal but their levels cannot be combined rowwise.
.bt_bind_marginals <- function(x, samples) {
  source <- attr(samples, "bt_binding", exact = TRUE)
  if (is.null(source) || !is.list(x) || !length(x)) return(x)
  parameter <- attr(x, "parameter", exact = TRUE)
  if (!is.null(parameter) && length(parameter) == 1L) {
    source$predictor <- .bt_meta_get(samples[[parameter]], "formula_parameter")
  }
  source$levels <- names(x)
  source$grid <- attr(x, "level_at", exact = TRUE)
  for (id in names(x)) {
    values <- as.numeric(x[[id]])
    if (length(values) != length(source$source)) {
      .bt_population_error("One value per source occurrence is required for a marginal level.")
    }
    attr(x[[id]], "bt_level") <- list(source = source, id = id,
      key = digest::digest(values, algo = "xxhash64", serializeVersion = 2L))
  }
  attr(x, "bt_bound") <- TRUE
  x
}

.bt_require_joint_levels <- function(x, levels) {
  if (!length(levels)) return(invisible(NULL))
  bindings <- lapply(levels, function(id) attr(x[[id]], "bt_level", exact = TRUE))
  if (!isTRUE(attr(x, "bt_bound", exact = TRUE)) && all(vapply(bindings, is.null, logical(1)))) {
    return(invisible(NULL))
  }
  for (i in seq_along(levels)) {
    record <- bindings[[i]]
    key <- digest::digest(as.numeric(x[[levels[i]]]), algo = "xxhash64", serializeVersion = 2L)
    if (!identical(record$id, levels[[i]]) || !identical(record$key, key) ||
        !identical(record$source, bindings[[1L]]$source)) {
      .bt_population_error("These levels do not share an intact ordered projection. Resolve the contrast against the fitted model.",
                           "BayesTools_incompatible_population")
    }
  }
  invisible(NULL)
}

# Both the hypothesis and plotting providers ask for the same projection.
# A random vector outside the request has no role in the coefficient law.
#' Project fitted coefficients and their prior laws
#'
#' @param fit Fitted model.
#' @param parameters Requested parameter IDs.
#' @param conditional,conditional_rule Inclusion event and rule.
#' @param transform_scaled Report on the original predictor basis.
#' @param n_prior_samples Size of the prior evaluation grid.
#' @param force_plots Permit plots with sparse branches where supported.
#' @md
#' @return A projection in declared units with its associated laws.
#' @export
bt_coefficients <- function(fit, parameters, conditional = NULL, conditional_rule = "AND",
                            transform_scaled = FALSE, n_prior_samples = 10000, force_plots = FALSE) {
  .bt_coefficient_projection(
    model = fit, parameters = parameters, conditional = conditional,
    conditional_rule = conditional_rule, transform_scaled = transform_scaled,
    n_prior_samples = n_prior_samples, force_plots = force_plots, apply_modifiers = FALSE,
    selected_only = TRUE
  )
}

#' Read a marginal projection
#'
#' @param fit Fitted model.
#' @param levels A block of marginal values from the fitted model.
#' @md
#' @return `bt_marginal_values()` returns separate numeric values for each
#'   selected level. Different conditioning events can have different row sets.
#'   `bt_marginal_grid()` requires a single, complete unconditional population
#'   and returns predictor settings and a joint draw matrix.
#' @export
bt_marginal_values <- function(fit, levels) {
  id <- bt_source_id(fit)
  .bt_named_records(levels, "marginal levels")
  if (!length(levels)) .bt_request_error("Supply at least one marginal level.")
  out <- lapply(names(levels), function(level) {
    .bt_require_joint_levels(levels, level)
    x <- levels[[level]]
    source <- attr(x, "bt_level", exact = TRUE)$source
    if (!identical(source$generation, id) || !identical(source$view, FALSE) ||
        !identical(source$owner, fit[["source"]]$owner) || length(source$source) != length(x)) {
      .bt_population_error("Expected a complete level from this fitted model.")
    }
    as.numeric(x)
  })
  stats::setNames(out, names(levels))
}

#' @rdname bt_marginal_values
#' @export
bt_marginal_grid <- function(fit, levels) {
  values <- bt_marginal_values(fit, levels)
  .bt_require_joint_levels(levels, names(levels))
  source <- attr(levels[[1L]], "bt_level", exact = TRUE)$source
  grid <- attr(levels, "level_at", exact = TRUE)
  if (!is.data.frame(grid) || !identical(source$grid, grid) ||
      !identical(names(levels), source$levels) || nrow(grid) != length(levels) ||
      isTRUE(source$conditional) ||
      !identical(source$source, seq_len(sum(vapply(.bt_chains(fit), nrow, integer(1)))))) {
    .bt_population_error("Expected a complete unconditional grid from this fitted model.")
  }
  predictor <- source$predictor
  if (is.null(predictor)) .bt_request_error("No predictor is bound to this grid.")
  scale <- attr(fit, "formula_scale", exact = TRUE)[[predictor]]
  for (variable in names(grid)) {
    key <- JAGS_parameter_names(variable, formula_parameter = predictor)
    moments <- scale[[key]]
    if (!is.null(moments)) {
      grid[[variable]] <- moments[["mean"]] + moments[["sd"]] * grid[[variable]]
    }
  }
  draws <- do.call(cbind, values)
  list(data = grid, draws = draws)
}
