# One disposable, private console per process. Only this bounded slot holds
# a native pointer. Neither the fitted run nor the returned function closes
# over it. A deserialized callback compiles from its numerical recipe.
.target_slot <- new.env(parent = emptyenv())

.target_error <- function(message) {
  .model_stop(message, c("bt_jags_target_error", "bt_bridge_error"))
}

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

.target_function <- function(recipe) {
  force(recipe)
  function(theta) .target_values(recipe, theta)
}

bt_jags_target <- function(fit) {
  .require_fit(fit)
  model <- fit$model
  if (length(model$gates) || length(model$structured$ids)) {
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
  if (!.valid_ids(nodes) || any(!vapply(laws[free], function(law) {
    !inherits(law, "bt_correlation") && law$distribution %in%
      c("normal", "t", "laplace", "cauchy", "gamma", "beta", "uniform", "exponential", "lognormal")
  }, logical(1)))) {
    .target_error("Compound or transformed priors need an explicit likelihood callback.")
  }
  # Starting from a valid fitted row avoids guessing constrained starting
  # values. These are unrelated to the live state of any sampled chain.
  initial <- if (length(nodes)) {
    values <- as.numeric(execution$chains[[1L]][1L, nodes])
    setNames(as.list(values), nodes)
  } else list()
  recipe <- list(program = execution$program, data = execution$data, modules = execution$modules,
                 initial = initial, nodes = nodes, free = free, fixed = fixed,
                 aliases = model$aliases, allowed = c(names(laws), names(model$aliases)),
                 lower = vapply(laws[free], function(law) law$lower, 0),
                 upper = vapply(laws[free], function(law) law$upper, 0))
  .open_target(recipe)
  score <- .target_function(recipe)
  attr(score, "bt_batch") <- .target_function(recipe)
  score
}
