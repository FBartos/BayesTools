# A predictor owns its design inputs. The JAGS emitter is the only consumer of
# the parallel compiler arguments. Domain packages deal in complete predictors.
.bt_request_error <- function(message) {
  stop(errorCondition(message, class = "BayesTools_invalid_request", call = NULL))
}

.bt_named_records <- function(x, label) {
  ids <- names(x)
  if (!is.list(x) || (length(x) && (is.null(ids) || anyNA(ids) ||
      any(!nzchar(ids)) || anyDuplicated(ids)))) {
    .bt_request_error(paste0("Supply ", label, " as a list with unique nonempty names."))
  }
}

#' @rdname bt_model
#' @export
bt_predictor <- function(formula, data, priors, scale = NULL, random = NULL, compile = NULL) {
  if (!inherits(formula, c("formula", "BayesTools_random_effects")) || !is.data.frame(data) || !(is.null(priors) || is.list(priors))) {
    .bt_request_error("Each predictor requires a formula, a data frame and a prior list.")
  }
  structure(list(formula = formula, data = data, priors = priors, scale = scale,
                 random = random, compile = compile), class = "bt_predictor")
}

#' Model declarations and sampling
#'
#' @param syntax JAGS likelihood syntax, including the model block.
#' @param data Named JAGS inputs for the model or the predictor data frame.
#' @param priors Named model priors.
#' @param predictors Named predictor declarations made with `bt_predictor()`.
#' @param monitor Additional monitored JAGS variables.
#' @param formula A formula for one predictor.
#' @param scale,random,compile Optional scaling, random prior and compilation settings.
#' @param model A declaration from `bt_model()`.
#' @param ... Sampling and runtime controls as in [JAGS_fit()].
#' @md
#' @return A predictor, a model declaration, or the fitted model with its realized design.
#' @export
bt_model <- function(syntax, data = list(), priors = list(), predictors = list(), monitor = NULL) {
  if (!is.character(syntax) || length(syntax) != 1L || is.na(syntax) || !nzchar(syntax)) {
    .bt_request_error("A model needs one nonempty JAGS model block.")
  }
  .bt_named_records(data, "data")
  .bt_named_records(priors, "priors")
  .bt_named_records(predictors, "predictors")
  for (term in predictors) {
    if (!inherits(term, "bt_predictor") ||
        !identical(names(term), names(formals(bt_predictor)))) {
      .bt_request_error("Use bt_predictor() to declare each predictor.")
    }
    do.call(bt_predictor, unclass(term), quote = TRUE)
  }
  if (!is.null(monitor) && (!is.character(monitor) || anyNA(monitor) || any(!nzchar(monitor)))) {
    .bt_request_error("Supply monitor as a character vector of variable names.")
  }
  structure(list(syntax = syntax, data = data, priors = priors,
                 predictors = predictors, monitor = monitor), class = "bt_model")
}

#' @rdname bt_model
#' @export
bt_fit <- function(model, ...) {
  if (!inherits(model, "bt_model") || !identical(names(model), names(formals(bt_model)))) {
    .bt_request_error("Supply a model declared with bt_model().")
  }
  model <- do.call(bt_model, unclass(model), quote = TRUE)
  controls <- list(...)
  .bt_named_records(controls, "sampling controls")
  allowed <- setdiff(names(formals(JAGS_fit)), c("...", "model_syntax", "data",
    "prior_list", "add_parameters", grep("^formula_", names(formals(JAGS_fit)), value = TRUE)))
  unknown <- setdiff(names(controls), c(allowed, "is_JASP", "is_JASP_prefix"))
  if (length(unknown)) {
    .bt_request_error(paste("Unknown or misplaced sampling controls:", paste(unknown, collapse = ", ")))
  }
  field <- function(key) {
    items <- lapply(model$predictors, "[[", key)
    if (key != "priors") items <- Filter(Negate(is.null), items)
    if (length(items)) items
  }
  fit <- JAGS_fit(
    model_syntax = model$syntax, data = if (length(model$data)) model$data,
    prior_list = if (length(model$priors)) model$priors,
    formula_list = field("formula"), formula_data_list = field("data"),
    formula_prior_list = field("priors"), formula_scale_list = field("scale"),
    formula_random_prior_list = field("random"),
    formula_random_effects_compile_list = field("compile"),
    add_parameters = model$monitor, ...
  )
  if (inherits(fit, "error")) stop(fit)
  fit
}

# A working JAGS session is mutable. Commit its realized data, chains and
# matching terminal states together, exactly once, after successful sampling.
.bt_execution_fields <- c("model", "data", "monitor", "mcmc", "end_state",
                          "sampler_probabilities", "backend", "thin", "sample", "burnin")

.bt_seal_source <- function(fit) {
  if (inherits(fit, "error")) return(fit)
  chains <- fit[["mcmc"]]
  if (!length(chains) || length(chains) != length(fit[["end_state"]])) {
    .bt_request_error("The sampler must return one terminal state for each chain.")
  }
  variables <- colnames(chains[[1L]])
  if (!all(vapply(chains, function(chain) {
    is.matrix(chain) && identical(colnames(chain), variables) &&
      ncol(chain) == length(variables) && nrow(chain) == fit[["sample"]]
  }, logical(1))) || anyDuplicated(variables)) {
    .bt_request_error("All chains must bind the same ordered coordinates and retained iterations.")
  }
  fields <- intersect(.bt_execution_fields, names(fit))
  state <- fit[fields]
  id <- digest::digest(state, algo = "xxhash64", serializeVersion = 2L)
  fit[fields] <- NULL
  # This token survives serialization of a fit and its views together.
  # Identical numerical draws in another fit do not establish joint ownership.
  owner <- new.env(parent = emptyenv())
  lockEnvironment(owner, bindings = TRUE)
  fit[["source"]] <- .bt_population_record("bt_source", id = id, state = state, owner = owner)
  attr(fit, "source_owner") <- owner
  class(fit) <- c("bt_fit", "BayesTools_fit")
  fit
}

.bt_require_source <- function(fit) {
  source <- fit[["source"]]
  if (!inherits(fit, "bt_fit") || !identical(class(source), "bt_source") ||
      !is.environment(source) || !environmentIsLocked(source) ||
      !identical(source$version, 1L) || !identical(source$record_type, "bt_source") ||
      !all(c("state", "id", "owner") %in% ls(source)) || !bindingIsLocked("owner", source) || !bindingIsLocked("state", source) ||
      !bindingIsLocked("id", source) || !is.environment(source$owner) ||
      !identical(source$owner, attr(fit, "source_owner", exact = TRUE)) ||
      any(.bt_execution_fields %in% names(fit))) {
    .bt_stop_refit_required("Invalid fitted source. Refit the model with the current BayesTools.")
  }
  source
}

# One private, writeable transaction for extension. R copies a modified
# component lazily. Neither a failed update nor a new fit mutates the owner.
.bt_open_execution <- function(fit) {
  state <- bt_execution(fit)
  class(fit) <- c("bt_sampling_transaction", "BayesTools_fit")
  attr(fit, "source_owner") <- NULL
  fit[["source"]] <- NULL
  fit[names(state)] <- state
  fit
}

# During sampling and for a derived view the backend owns its current block.
.bt_chains <- function(x) {
  if (inherits(x, "bt_fit")) return(.bt_require_source(x)$state$mcmc)
  if (inherits(x, "BayesTools_draws_view")) {
    JAGS_fit_contract(x)
    .bt_require_source(x[["original_fit"]])
  } else if (inherits(x, "BayesTools_fit") && !inherits(x, "bt_sampling_transaction")) {
    .bt_stop_refit_required("Unsupported draw source. Refit with the current BayesTools.")
  }
  x[["mcmc"]]
}

#' Validate a source and read its joint population
#'
#' @param fit A newly fitted model with the original retained chains.
#' @md
#' @return The source identifier, realized JAGS execution record or a joint
#'   population for [bt_samples()]. Editing the returned record leaves the
#'   fitted object unchanged.
#' @export
bt_source_id <- function(fit) {
  if (!inherits(fit, "BayesTools_fit") || inherits(fit, "BayesTools_draws_view")) {
    .bt_request_error("Supply the original fitted model to inspect a sampling source.")
  }
  JAGS_fit_contract(fit)
  .bt_require_source(fit)$id
}

#' @rdname bt_source_id
#' @export
bt_execution <- function(fit) {
  bt_source_id(fit)
  result <- fit[["source"]]$state
  result$samplers <- fit[["samplers"]]
  result$samplers_by_worker <- fit[["samplers_by_worker"]]
  result
}

#' @rdname bt_source_id
#' @export
#' @param quantities Optional coordinate IDs to materialize in the population.
bt_draws <- function(fit, quantities = NULL) {
  id <- bt_source_id(fit)
  chains <- JAGS_materialize_draws(fit, parameters = quantities)
  coordinates <- parameter_coordinates(fit)
  constants <- coordinates$coordinate_name[coordinates$monitor_status == "structural"]
  ids <- colnames(chains[[1L]])
  atom <- matrix(NA, sum(vapply(chains, nrow, integer(1L))), length(ids),
                 dimnames = list(NULL, ids))
  atom[, ids %in% constants] <- TRUE
  .bt_population_from_rows(chains, generation = id, atom = atom, owner = fit[["source"]]$owner)
}

#' Original-basis random-effect availability
#'
#' @param fit A fitted model.
#' @md
#' @return Named reasons for unavailable coordinates and semantic quantity identifiers.
#' @export
bt_random_availability <- function(fit) {
  .bt_random_effect_table_transform_status(fit, .bt_require_fit_contract(fit), advice = FALSE)
}
