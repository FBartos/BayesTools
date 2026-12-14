# Bind all declared dimensions once, before the upstream sampler splits the
# chains. Domain packages can supply additional stochastic coordinates from
# the same fitted rows, for example local ratios of cumulative selection weights.
.bridge_error <- function(message) .model_stop(message, "bt_bridge_error")

.bridge_binding <- function(fit, extra, integrated_auxiliary = character()) {
  .require_fit(fit)
  model <- fit$model
  if (length(model$gates)) .bridge_error("A bridge requires one model with continuous or fixed coordinates.")
  if (!is.character(integrated_auxiliary) || !is.null(dim(integrated_auxiliary)) ||
      anyDuplicated(integrated_auxiliary) || !all(integrated_auxiliary %in% names(model$auxiliary))) {
    .bridge_error("Only declared auxiliary coordinates can be integrated in the likelihood.")
  }
  keep <- !names(model$auxiliary) %in% integrated_auxiliary
  laws <- c(model$priors[setdiff(names(model$priors),names(model$aliases))], model$auxiliary[keep])
  physical <- as.matrix(fit$population)
  if (!.valid_ids(names(laws)) || !all(names(laws) %in% colnames(physical))) {
    .bridge_error("Some prior coordinates have no unique source in the fitted population.")
  }
  block <- physical[, names(laws), drop = FALSE]
  if (!is.null(extra)) {
    if (!is.function(extra)) .bridge_error("Supply a coordinate builder for extra bridge dimensions.")
    extension <- extra(physical)
    if (!is.list(extension) || !is.list(extension$laws) || !length(extension$laws) ||
        !.valid_ids(names(extension$laws)) || !is.matrix(extension$values) ||
        !is.numeric(extension$values) || nrow(extension$values) != nrow(block) ||
        !identical(colnames(extension$values), names(extension$laws)) ||
        any(names(extension$laws) %in% c(names(laws), names(model$aliases), integrated_auxiliary))) {
      .bridge_error("Extra draws must align with the fitted rows, have matching laws and use distinct IDs.")
    }
    laws <- c(laws, extension$laws)
    block <- cbind(block, extension$values)
  }
  if (!all(vapply(laws, inherits, logical(1), "bt_law"))) .bridge_error("Supply one scalar law per coordinate.")
  mapping <- NULL
  if (length(model$structured$ids)) {
    mapped <- .structured_bridge(model$structured, laws, block, physical)
    laws <- mapped$laws
    block <- mapped$block
    mapping <- mapped$mapping
  }
  fixed <- vapply(laws, function(law) law$distribution == "point", logical(1))
  invisible(lapply(laws[fixed], .law_context))
  constants <- vapply(laws[fixed], function(law) law$parameters$location, numeric(1))
  for (id in names(constants)) {
    if (anyNA(block[, id]) || any(block[, id] != constants[id])) {
      .bridge_error(paste("The fitted coordinate differs from its fixed value:", id))
    }
  }
  laws <- laws[!fixed]
  block <- block[, !fixed, drop = FALSE]
  lower <- vapply(laws, function(law) law$lower, numeric(1))
  upper <- vapply(laws, function(law) law$upper, numeric(1))
  # Repeated laws, including auxiliary Normal effects, share one vectorized
  # prior evaluation. Names alone cannot establish law equivalence.
  groups <- list()
  for (id in names(laws)) {
    v <- block[, id]
    if (any(!is.finite(v) | v <= lower[id] | v >= upper[id])) {
      .bridge_error(paste("Draws cannot be transformed at the boundary of", id))
    }
    same <- which(vapply(groups, function(g) identical(laws[[g[1L]]], laws[[id]]), logical(1)))
    if (length(same)) groups[[same]] <- c(groups[[same]], id) else groups[[length(groups) + 1L]] <- id
  }
  list(block = block, lower = lower, upper = upper,
       constants = constants, laws = laws, groups = groups, mapping = mapping)
}

.bridge_integrand <- function(theta, data) {
  if (length(theta) && (!identical(names(theta), data$ids) || any(!is.finite(theta)))) {
    .bridge_error("A bridge proposal does not supply finite values for every fitted coordinate.")
  }
  prior <- 0
  for (block in data$blocks) {
    prior <- prior + sum(.law_log_density(block$context, theta[block$ids]))
  }
  if (prior == -Inf) return(-Inf)
  if (!is.finite(prior)) .bridge_error("The prior density cannot be represented at a bridge proposal.")
  values <- c(theta, data$constants)
  if (!is.null(data$mapping)) values <- .bridge_coefficients(values, data$mapping)
  if (length(data$aliases)) values[names(data$aliases)] <- values[data$aliases]
  ll <- data$callback(values)
  if (!is.numeric(ll) || !is.null(dim(ll)) || length(ll) != 1L || is.na(ll) || ll == Inf) {
    .bridge_error("The likelihood callback must return one natural log likelihood per proposal.")
  }
  unname(prior + ll)
}

# This closure needs only the supplied function and its explicit arguments,
# so worker serialization cannot capture the sampler's live call frame.
.bind_bridge_callback <- function(fun, arguments) {
  force(fun)
  force(arguments)
  if (!length(arguments)) return(fun)
  function(theta) do.call(fun, c(list(theta), arguments), quote = TRUE)
}

# The covariance is fitted on the first half of each chain, in the
# transformed coordinates of the upstream proposal. Test those columns
# after standardization so an arbitrary change of units does not affect rank.
.bridge_rank <- function(x, lower, upper) {
  for (j in seq_len(ncol(x))) {
    lo <- lower[j]
    hi <- upper[j]
    z <- x[, j]
    if (is.finite(lo) && is.finite(hi)) z <- stats::qnorm((z-lo) / (hi-lo))
    else if (is.finite(lo)) z <- log(z-lo)
    else if (is.finite(hi)) z <- log(hi-z)
    if (any(!is.finite(z))) .bridge_error(paste("Cannot transform the bridge coordinate", colnames(x)[j]))
    s <- stats::sd(z)
    if (!is.finite(s)) .bridge_error(paste("Cannot standardize the bridge coordinate", colnames(x)[j]))
    x[, j] <- if (s == 0) 0 else (z - mean(z)) / s
  }
  factor <- qr(x, tol = 1e-10)
  rank <- min(factor$rank, nrow(x)-1L)
  if (rank == ncol(x)) return(invisible(NULL))
  dependent <- colnames(x)[factor$pivot[seq.int(rank+1L, ncol(x))]]
  short <- nrow(x) <= ncol(x)
  advice <- if (short) "Fit more draws with a larger 'sample'." else
    paste0("Check posterior variation and dependence among ", paste(dependent[seq_len(min(length(dependent), 3L))], collapse = ", "), ".")
  stop(errorCondition(
    sprintf("The bridge proposal has rank %d of %d across %d draws. %s", rank, ncol(x), nrow(x), advice),
    class = c("BayesTools_marglik_rank_deficiency", "bt_bridge_error", "bt_error"), call = NULL,
    reason = if (short) "insufficient_draws" else "dependent_coordinates",
    rank = rank, n_coordinates = ncol(x), n_draws = nrow(x), dependent_coordinates = dependent))
}

.bridge_repetitions <- function(bridge, repetitions, maxiter) {
  if (length(bridge$logml) != repetitions) .bridge_error("The bridge did not return every requested repetition.")
  iterations <- rep(NA_real_, repetitions)
  observed <- bridge$niter
  if (length(observed) == repetitions) iterations[is.finite(observed)] <- observed[is.finite(observed)]
  details <- data.frame(repetition = seq_len(repetitions), logml = bridge$logml, niter = iterations,
                        within_maxiter = iterations <= maxiter, success = is.finite(bridge$logml))
  if (any(!details$success)) {
    bad <- details[!details$success, , drop = FALSE]
    stop(errorCondition(
      paste0("Non-finite log marginal likelihood in bridge repetition(s) ",
             paste(bad$repetition, collapse = ", "), ". Inspect posterior draws and increase 'maxiter'."),
      class = c("BayesTools_marglik_repetition_failure", "bt_bridge_repetition_failure", "bt_error"),
      repetitions = bad, call = NULL))
  }
  exceeded <- any(!details$within_maxiter)
  if (isTRUE(exceeded)) {
    warning(warningCondition(
      sprintf("Bridge sampling used up to %d iterations with 'maxiter = %d'. Increase 'maxiter' and check stability.",
              max(iterations, na.rm = TRUE), maxiter),
      class = c("BayesTools_marglik_iteration_limit", "BayesTools_marglik_diagnostic"),
      repetitions = details[which(!details$within_maxiter), , drop = FALSE], maxiter = maxiter, call = NULL))
  }
  list(success = TRUE, iteration_limit_exceeded = exceeded, repetitions = details)
}

bt_bridge <- function(fit, log_likelihood, ..., method = "normal", repetitions = 1L,
                      maxiter = 10000L, cores = 1L, silent = TRUE, seed = NULL, extra = NULL,
                      integrated_auxiliary = character()) {
  .require_fit(fit)
  if (!is.function(log_likelihood)) .bridge_error("Supply a joint log likelihood without prior factors.")
  if (!is.character(method) || length(method) != 1L || !method %in% c("normal", "warp3")) {
    .bridge_error("Use the normal or warp3 proposal.")
  }
  if (!.draw_integer(repetitions, 1L) || !.draw_integer(maxiter, 1L) || !.draw_integer(cores, 1L) ||
      !(isTRUE(silent) || isFALSE(silent)) || (!is.null(seed) && !.draw_integer(seed))) {
    .bridge_error("Invalid bridge sampling controls.")
  }
  if (!is.null(seed)) {
    before <- get0(".Random.seed", envir = globalenv(), inherits = FALSE)
    kinds <- RNGkind()
    on.exit({
      do.call(RNGkind, as.list(kinds))
      if (is.null(before)) {
        rm(".Random.seed", envir = globalenv())
      } else assign(".Random.seed", before, envir = globalenv())
    })
    set.seed(seed, kind = "Mersenne-Twister", normal.kind = "Inversion", sample.kind = "Rejection")
  }
  plan <- .bridge_binding(fit, extra, integrated_auxiliary)
  blocks <- lapply(plan$groups, function(ids) list(ids = ids, context = .law_context(plan$laws[[ids[1L]]])))
  target <- list(callback = .bind_bridge_callback(log_likelihood, list(...)),
                 ids = names(plan$laws), blocks = blocks, constants = plan$constants, mapping = plan$mapping,
                 aliases = fit$model$aliases)
  if (!ncol(plan$block)) {
    value <- .bridge_integrand(numeric(), target)
    if (!is.finite(value)) .bridge_error("The exact likelihood must have finite logarithm.")
    return(list(logml = value, bridge = NULL, method = "exact", seed = seed, source = fit$source,
                integrated_auxiliary = integrated_auxiliary, success = TRUE, iteration_limit_exceeded = FALSE))
  }
  chain <- bt_sample_info(fit$population)$chain
  chains <- split(seq_len(nrow(plan$block)), chain)
  if (length(unique(lengths(chains))) != 1L || min(lengths(chains)) < 4L) {
    .bridge_error("A bridge requires complete chains of at least four draws.")
  }
  half <- unlist(lapply(chains, function(i) i[seq_len(round(length(i) / 2))]), use.names = FALSE)
  .bridge_rank(plan$block[half, , drop = FALSE], plan$lower, plan$upper)
  samples <- coda::mcmc.list(lapply(chains, function(i) coda::mcmc(plan$block[i, , drop = FALSE])))
  bridge <- bridgesampling::bridge_sampler(
    samples = samples, log_posterior = .bridge_integrand, data = target,
    lb = plan$lower, ub = plan$upper, method = method, repetitions = as.integer(repetitions),
    maxiter = as.integer(maxiter), silent = silent, cores = as.integer(cores), packages = "BayesTools"
  )
  diagnostics <- .bridge_repetitions(bridge, repetitions, maxiter)
  c(list(logml = as.numeric(bridgesampling::logml(bridge)), bridge = bridge, method = method,
         seed = seed, source = fit$source, integrated_auxiliary = integrated_auxiliary), diagnostics)
}
