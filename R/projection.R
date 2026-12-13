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
  owner <- .bt_population_from_rows(chains, generation = generation,
    owner = if (!view) model[["source"]]$owner,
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
  source$origin <- source$columns <- NULL
  parameter <- attr(x, "parameter", exact = TRUE)
  if (!is.null(parameter) && length(parameter) == 1L) {
    source$predictor <- .bt_meta_get(samples[[parameter]], "formula_parameter")
  }
  source$original_basis <- isTRUE(.bt_meta_get(samples, "transform_scaled"))
  source$levels <- names(x)
  source$grid <- attr(x, "level_at", exact = TRUE)
  for (id in names(x)) {
    leaf <- x[[id]]
    # An explicit 'at' grid may vary nuisance predictors within a level.
    # Stored matrices have one column per draw and one row per setting.
    n <- length(source$source)
    width <- if (is.matrix(leaf) && ncol(leaf) == n) nrow(leaf) else 1L
    if (!width || length(leaf) != n * width) {
      .bt_population_error("The level must have a consistent block of settings for each occurrence.")
    }
    source$settings_per_draw <- width
    attr(x[[id]], "bt_level") <- list(source = source, id = id, key = .bt_values_key(leaf))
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
    key <- .bt_values_key(x[[levels[i]]])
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
        !identical(source$owner, fit[["source"]]$owner) || length(source$source) * source$settings_per_draw != length(x)) {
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
  if (!identical(source$settings_per_draw, 1L) || !is.data.frame(grid) ||
      !identical(source$grid, grid) ||
      !identical(names(levels), source$levels) || nrow(grid) != length(levels) ||
      isTRUE(source$conditional) ||
      !identical(source$source, seq_len(sum(vapply(.bt_chains(fit), nrow, integer(1)))))) {
    .bt_population_error("Expected a complete unconditional grid from this fitted model.")
  }
  predictor <- source$predictor
  if (is.null(predictor)) .bt_request_error("No predictor is bound to this grid.")
  scale <- if (!isTRUE(source$original_basis)) attr(fit, "formula_scale", exact = TRUE)[[predictor]]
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

# Verify at the boundary between the projection and the measure evaluator.
# A caller can subset a named request, but cannot splice new numeric blocks
# into it by editing a list of individually valid marginals.
.bt_values_key <- function(x) {
  if (is.list(x)) {
    return(digest::digest(lapply(x, .bt_values_key), algo = "xxhash64", serializeVersion = 2L))
  }
  digest::digest(list(shape = dim(x), columns = colnames(x), values = as.vector(x)),
                 algo = "xxhash64", serializeVersion = 2L)
}

.bt_bind_coefficients <- function(x, binding) {
  # Distinguish separately produced projections even if all their numeric
  # columns are equal (e.g. a closed gate). The tag is shared only inside
  # this projection, and has no reference back to a model.
  tag <- new.env(parent = emptyenv())
  lockEnvironment(tag, bindings = TRUE)
  for (id in names(x)) attr(x[[id]], "bt_origin") <- tag
  binding$origin <- tag
  binding$columns <- vapply(x, .bt_values_key, character(1))
  attr(x, "bt_binding") <- binding
  x
}

.bt_require_coefficients <- function(x) {
  binding <- attr(x, "bt_binding", exact = TRUE)
  if (is.null(binding)) return(invisible(NULL))
  valid <- vapply(x, function(child) {
    identical(attr(child, "bt_origin", exact = TRUE), binding$origin)
  }, logical(1))
  if (!all(valid) || is.null(names(x)) || anyDuplicated(names(x)) ||
      !identical(binding$columns[names(x)], vapply(x, .bt_values_key, character(1)))) {
    .bt_population_error(
      "Coefficient values or row order changed. Request the joint projection from the fitted source.",
      "BayesTools_incompatible_population"
    )
  }
  invisible(binding)
}
