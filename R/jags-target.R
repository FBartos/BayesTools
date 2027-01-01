# One disposable, private console per process. Only this bounded slot holds
# a native pointer. Neither the fitted run nor the returned function closes
# over it. A deserialized callback compiles from its numerical recipe.
.target_slot <- new.env(parent = emptyenv())

.target_error <- function(message) {
  .model_stop(message, c("bt_jags_target_error", "bt_bridge_error"))
}

# See `bt_jags_target()` for the model and derivation.
.open_target <- function(recipe) {
  entry <- .target_slot$entry
  pid <- Sys.getpid()
  if (!is.null(entry) && identical(entry$pid, pid) && identical(entry$recipe, recipe)) return(entry$handle)
  connection <- textConnection(recipe$program)
  on.exit(close(connection))
  .load_jags_packages(recipe$modules)
  initial <- c(list(.RNG.name = "base::Wichmann-Hill", .RNG.seed = 1L), recipe$initial)
  handle <- tryCatch({
    console <- withCallingHandlers(
      rjags::jags.model(connection, data = recipe$data, inits = initial, n.chains = 1L,
                        n.adapt = 0L, n.threads = 1L, quiet = TRUE),
      warning = function(w) .target_error(conditionMessage(w)))
    .Call(C_bt_target_compile, console$ptr(), recipe$nodes)
  }, error = function(e) .target_error(paste("Cannot bind this JAGS likelihood.", conditionMessage(e))))
  .target_slot$entry <- list(pid = pid, recipe = recipe, handle = handle)
  handle
}

# See `bt_jags_target()` for the model and derivation.
.target_values <- function(recipe, draws) {
  if (!is.numeric(draws) || !(is.null(dim(draws)) || is.matrix(draws))) {
    .target_error("Supply a named numeric vector or matrix of physical parameter values.")
  }
  if (is.null(dim(draws))) {
    labels <- names(draws)
    draws <- matrix(as.double(draws), nrow = 1L, dimnames = list(NULL, labels))
  }
  ids <- colnames(draws)
  if (!nrow(draws) || (ncol(draws) && (!.valid_ids(ids) || !all(ids %in% recipe$allowed))) ||
      !all(recipe$free %in% ids) || any(!is.finite(draws))) {
    .target_error("Supply one finite column per free parameter with distinct declared names.")
  }
  for (id in intersect(ids, names(recipe$fixed))) {
    if (any(draws[, id] != recipe$fixed[[id]])) .target_error(paste("Cannot change the fixed value of", id))
  }
  for (id in intersect(ids, names(recipe$aliases))) {
    owner <- recipe$aliases[[id]]
    value <- if (owner %in% names(recipe$fixed)) recipe$fixed[[owner]] else draws[, owner]
    if (any(draws[, id] != value)) .target_error(paste("An alias differs from its fitted source:", id))
  }
  if (length(recipe$free)) {
    x <- draws[, recipe$free, drop = FALSE]
    storage.mode(x) <- "double"
    if (any(t(x) < recipe$lower | t(x) > recipe$upper)) {
      .target_error("Parameter values must lie inside the declared support.")
    }
  } else {
    x <- matrix(numeric(), nrow(draws), 0L)
  }
  handle <- .open_target(recipe)
  tryCatch(.Call(C_bt_target_values, handle, x),
           error = function(e) .target_error(conditionMessage(e)))
}

# See `bt_jags_target()` for the model and derivation.
.target_function <- function(recipe) {
  force(recipe)
  function(theta) .target_values(recipe, theta)
}

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Observed log likelihood at physical parameters
#'
#' Builds a reusable score for `bt_bridge()`. The internal
#' `.jags_physical_target()` uses the observation graph of a product-space model.
#'
#' @section Model and estimand of the likelihood of the observed graph:
#' For each supplied physical parameter row \eqn{\theta}, let \eqn{O}
#' be the fully observed stochastic nodes and \eqn{p_v} the normalized
#' conditional law of node \eqn{v}. The target is
#' \deqn{\ell(\theta)=\sum_{v\in O}\log p_v(y_v\mid\mathrm{pa}_v(\theta,y)).}
#' This conditions on the supplied coordinates, including stochastic
#' auxiliaries. It includes the constants of any auxiliary observations.
#'
#' @section Derivation:
#' 1. Collect each source once. `fixed` holds point values and `free`
#'    the remaining inputs. Aliases agree with their owner. In physical
#'    replay only a point common to both branches can stay fixed for a
#'    gated input. The supplied values already select physical parameters.
#' 2. `bt_jags_target()` rejects gates and mixtures and checks declared
#'    bounds. Product-space replay imposes no branch bounds on finite
#'    free inputs. Both require fully observed likelihood nodes and
#'    a binding for every unobserved stochastic node.
#' 3. `.target_values()` orders columns by `recipe$free`. `.open_target()`
#'    binds these to `nodes` in a private graph initialized from a fitted
#'    row. For transformed priors use the replay graph with the original
#'    predictor and observations.
#' 4. For each row the native evaluator refreshes deterministic parents
#'    and adds each observed node's full log density once. This follows
#'    by factoring the joint density and removing all input factors.
#'    A multivariate observation contributes one joint term.
#'
#' @section What must not change:
#' No prior, input-node density, selector probability or coordinate
#' Jacobian enters this score. The bridge handles those separately.
#' Keep all normalization constants of the observation model.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-jags-target.R`, `tests/testthat/test-product-space-bridge.R`
#'
#' @param fit Fitted model with a replayable likelihood.
#' @return A function giving one joint log likelihood per row.
#' @name bt_jags_target
#' @noRd
NULL

#' Evaluate the observed likelihood of a fitted JAGS model
#'
#' Compile a private, single-chain copy of an ungated JAGS model. Evaluate
#' its joint log likelihood at one or more specified parameter vectors.
#'
#' @param fit A current [bt_fit()] result from a direct scalar
#'   model or regression.
#'
#' @details
#' The returned function takes a named numeric vector or numeric matrix
#' with one column per free parameter. Use fitted coordinate IDs, including
#' any direct stochastic auxiliaries. Column order is arbitrary. Fixed
#' coordinates and deterministic aliases may be omitted. When supplied,
#' they must agree with the declared point or source value. Omit additional
#' monitors.
#'
#' The target visits all observed stochastic nodes and sums their full
#' normalized log densities once per node. It refreshes deterministic
#' ancestors at each supplied row. Priors are excluded. In particular,
#' if a model encodes another likelihood through auxiliary observations,
#' the target evaluates the declared observations, including any constants
#' specific to that encoding.
#'
#' For transformed and structured priors and centered auxiliaries, the
#' compiler creates a likelihood-only graph with the original predictor and
#' observation equations. The supplied physical coefficients replace the
#' sampling coordinates. The bridge accounts for their normalized prior in
#' its own independent coordinates. The likelihood never includes the
#' density of a temporary input node. Partially observed nodes, hidden latent
#' variables and models with gates or scalar mixtures cannot use this
#' target directly. [bt_bridge()] can use a separate physical replay
#' graph for a model with gates or mixtures.
#' Supply a model-specific function to [bt_bridge()] when a
#' different representation or integration boundary is needed.
#'
#' The scoring function stores its model recipe. A process-local slot
#' retains at most one disposable console. A fresh worker reconstructs its
#' own console from the recipe and needs the matching package libraries.
#' The fitted chains, continuation state and R random-number stream are
#' unchanged.
#'
#' @returns A function returning one numeric joint log likelihood per supplied row.
#' Its `bt_batch` attribute is the same scoring interface for use by
#' the bridge sampler. Invalid declarations and inputs raise a
#' `bt_jags_target_error`.
#'
#' @examples
#' model <- bt_model("model { y ~ dnorm(mu, 1) }", list(y = .3),
#'                   list(mu = prior("normal", list(0, 1))))
#' \dontrun{
#' fit <- bt_fit(model, chains = 1, sample = 100, burnin = 100,
#'               adapt = 100, seed = 12)
#' evaluate <- bt_jags_target(fit)
#' evaluate(c(mu = 0))
#' evaluate(cbind(mu = c(-.2, 0, .2)))
#' }
bt_jags_target <- function(fit) {
  .require_fit(fit)
  model <- fit$model
  if (length(model$gates) || length(model$mixtures)) {
    .target_error("The compiled likelihood requires one ungated model with direct scalar priors.")
  }
  execution <- .engine_validate(fit$execution)
  if (!identical(execution$program, model$program) ||
      !identical(execution$data, .engine_arrays(model$data, "data"))) {
    .target_error("The fitted model and the executed graph differ. Refit the model.")
  }
  laws <- c(model$priors[setdiff(names(model$priors), names(model$aliases))], model$auxiliary)
  point <- vapply(laws, function(law) law$distribution == "point", logical(1))
  fixed <- vapply(laws[point], function(law) law$parameters$location, 0)
  free <- names(laws)[!point]
  nodes <- unname(model$bindings[free])
  if (length(nodes) && !.valid_ids(nodes)) .target_error("Invalid JAGS target coordinates.")
  source <- if (is.null(model$replay)) execution else model$replay
  # Starting from a valid fitted row avoids guessing constrained starting
  # values. These are unrelated to the live state of any sampled chain.
  initial <- if (length(nodes)) {
    values <- as.numeric(execution$chains[[1L]][1L, nodes])
    setNames(as.list(values), nodes)
  } else list()
  recipe <- list(program = source$program, data = .engine_arrays(source$data,"data"), modules = execution$modules,
                 initial = initial, nodes = nodes, free = free, fixed = fixed,
                 aliases = model$aliases, allowed = c(names(laws), names(model$aliases)),
                 lower = vapply(laws[free], function(law) law$lower, 0),
                 upper = vapply(laws[free], function(law) law$upper, 0))
  .open_target(recipe)
  score <- .target_function(recipe)
  attr(score, "bt_batch") <- .target_function(recipe)
  score
}

# Physical-coordinate JAGS likelihood target for gated or mixture models.
# Evaluates observation densities at any physical parameter vector without
# compiling prior gates or mixture selectors into the target graph.
# See `bt_jags_target()` for the model and derivation.
.jags_physical_target <- function(fit) {
  .require_fit(fit)
  model <- fit$model
  source <- model$physical_replay
  if (is.null(source)) {
    .target_error("No physical likelihood replay graph is available for this product-space model.")
  }
  execution <- .engine_validate(fit$execution)
  if (!identical(execution$program, model$program) ||
      !identical(execution$data, .engine_arrays(model$data, "data"))) {
    .target_error("The fitted model and the executed graph differ. Refit the model.")
  }
  laws <- c(model$priors[setdiff(names(model$priors), names(model$aliases))], model$auxiliary)
  same_point <- vapply(names(laws), function(id) {
    laws[[id]]$distribution == "point" &&
      (!id %in% names(model$nulls) || (model$nulls[[id]]$distribution == "point" &&
        identical(laws[[id]]$parameters$location, model$nulls[[id]]$parameters$location)))
  }, logical(1))
  fixed <- vapply(laws[same_point], function(law) law$parameters$location, 0)
  free <- names(laws)[!same_point]
  nodes <- unname(model$bindings[free])
  if (length(nodes) && !.valid_ids(nodes)) .target_error("Invalid JAGS target coordinates.")
  initial <- if (length(nodes)) {
    values <- as.numeric(execution$chains[[1L]][1L, nodes])
    setNames(as.list(values), nodes)
  } else list()
  recipe <- list(program = source$program, data = .engine_arrays(source$data, "data"),
                 modules = execution$modules, initial = initial, nodes = nodes,
                 free = free, fixed = fixed, aliases = model$aliases,
                 allowed = c(names(laws), names(model$aliases)),
                 lower = setNames(rep(-Inf, length(free)), free),
                 upper = setNames(rep(Inf, length(free)), free))
  .open_target(recipe)
  score <- .target_function(recipe)
  attr(score, "bt_batch") <- .target_function(recipe)
  score
}
