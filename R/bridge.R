# Bind the declared independent dimensions before splitting chains.
# Domain packages can supply additional stochastic coordinates from
# the same fitted rows, for example local ratios of cumulative selection weights.
.bridge_error <- function(message) .model_stop(message, "bt_bridge_error")

.bridge_binding <- function(fit, extra, integrated_auxiliary = character()) {
  .require_fit(fit)
  model <- fit$model
  if (length(model$gates) || length(model$mixtures)) .bridge_error("A bridge requires one model with continuous or fixed coordinates.")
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
  logits <- names(model$logit_nodes)
  for (id in logits) {
    node <- model$logit_nodes[[id]]
    block[,id] <- unlist(lapply(fit$execution$chains, function(x) x[,node]), use.names=FALSE)
  }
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
    if (length(extension$logits)) {
      if (!.valid_ids(extension$logits) || !all(extension$logits %in% names(extension$laws))) {
        .bridge_error("Declare logit columns by their extra coordinate IDs.")
      }
      logits <- c(logits, extension$logits)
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
    logits <- c(logits, mapped$logits)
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
  for (id in logits) {
    law <- laws[[id]]
    if (!identical(law$distribution,"beta") || law$lower!=0 || law$upper!=1) {
      .bridge_error("Logit coordinates require an untruncated beta prior.")
    }
    lower[id] <- -Inf
    upper[id] <- Inf
  }
  # Repeated laws, including auxiliary Normal effects, share one vectorized
  # prior evaluation. Names alone cannot establish law equivalence.
  groups <- list()
  for (id in names(laws)) {
    v <- block[, id]
    if (any(!is.finite(v) | v <= lower[id] | v >= upper[id])) {
      .bridge_error(paste("Draws cannot be transformed at the boundary of", id))
    }
    if (id %in% logits || inherits(laws[[id]], "budget_law")) next
    same <- which(vapply(groups, function(g) identical(laws[[g[1L]]], laws[[id]]), logical(1)))
    if (length(same)) groups[[same]] <- c(groups[[same]], id) else groups[[length(groups) + 1L]] <- id
  }
  list(block = block, lower = lower, upper = upper,
       constants = constants, laws = laws, groups = groups, mapping = mapping, logits=laws[logits],
       budget = .bridge_budget(model))
}

# The joint prior of the coordinates of a divided total in one state of the gates
.bridge_budget <- function(model, gates = NULL) {
  budget <- model$structured$budget
  if (is.null(budget)) return(NULL)
  open <- .budget_open(budget, gates)
  if (open[[budget$id]]) list(budget = budget, open = setdiff(names(open)[open], budget$id))
}

# The density of an improper prior is known up to a constant. It cancels in
# comparisons of models with the same improper priors of the same parameters.
.improper_priors <- function(model) {
  laws <- Filter(.law_improper, c(model$priors[setdiff(names(model$priors), names(model$aliases))], model$auxiliary))
  if (length(laws)) vapply(laws[order(names(laws))], `[[`, "", "distribution") else NULL
}
.mark_improper <- function(result, fit) {
  improper <- .improper_priors(fit$model)
  if (is.null(improper)) return(result)
  result$improper_priors <- improper
  if (!is.null(result$bridge)) result$bridge$improper_priors <- improper
  result
}

# This closure needs only the supplied function and its explicit arguments,
# so worker serialization cannot capture the sampler's live call frame.
.bind_bridge_callback <- function(fun, arguments) {
  force(fun)
  force(arguments)
  if (!length(arguments)) return(fun)
  function(theta) do.call(fun, c(list(theta), arguments), quote = TRUE)
}

.bridge_restore_rng <- function(before, kinds) {
  do.call(RNGkind, as.list(kinds))
  if (!is.null(before)) {
    assign(".Random.seed", before, envir = globalenv())
  } else if (exists(".Random.seed", envir = globalenv(), inherits = FALSE)) {
    rm(".Random.seed", envir = globalenv())
  }
}

.bridge_repetitions <- function(bridge, repetitions, maxiter) {
  if (length(bridge$logml) != repetitions) .bridge_error("The bridge did not return every requested repetition.")
  iterations <- rep(NA_real_, repetitions)
  observed <- bridge$niter
  if (length(observed) == repetitions) iterations[is.finite(observed)] <- observed[is.finite(observed)]
  within <- iterations <= maxiter
  if (length(bridge$converged) == repetitions) within <- within & bridge$converged
  details <- data.frame(repetition = seq_len(repetitions), logml = bridge$logml, niter = iterations,
                        within_maxiter = within, success = is.finite(bridge$logml))
  for (field in c("converged", "root_converged", "overlap_adequate", "sampling_adequate",
                  "usable_evidence", "residual", "overlap", "overlap_count", "posterior_ess",
                  "mcse_logml", "coverage_rate", "cv", "percentage")) {
    if (!is.null(bridge[[field]])) details[[field]] <- bridge[[field]]
  }
  if (any(!details$success)) {
    bad <- details[!details$success, , drop = FALSE]
    overlap <- any(bad$overlap_count < 1)
    reason <- if (overlap) "Insufficient target and proposal overlap" else "Non-finite log marginal likelihood"
    stop(errorCondition(
      paste0(reason, " in bridge repetition(s) ", paste(bad$repetition, collapse = ", "),
             ". Check posterior coverage and the proposal parameterization."),
      class = c(if (overlap) "bt_bridge_overlap_error", "BayesTools_marglik_repetition_failure",
                "bt_bridge_repetition_failure", "bt_bridge_error", "bt_error"),
      repetitions = bad, call = NULL))
  }
  exceeded <- any(!details$within_maxiter)
  if (isTRUE(exceeded)) {
    warning(warningCondition(
      sprintf("Bridge sampling reached the iteration limit (maxiter = %d). Increase 'maxiter' and check stability.",
              maxiter),
      class = c("BayesTools_marglik_iteration_limit", "BayesTools_marglik_diagnostic"),
      repetitions = details[which(!details$within_maxiter), , drop = FALSE], maxiter = maxiter, call = NULL))
  }
  inadequate <- is.logical(details$sampling_adequate) && any(!details$sampling_adequate)
  if (isTRUE(inadequate) && !isTRUE(exceeded)) {
    warning(warningCondition(
      "Bridge sampling posterior exploration is inadequate (low effective sample size or missing chain coverage). Refit with longer chains or check mixing.",
      class = c("BayesTools_marglik_sampling_inadequate", "BayesTools_marglik_diagnostic"),
      repetitions = details[which(!details$sampling_adequate), , drop = FALSE], call = NULL))
  }
  list(success = TRUE, iteration_limit_exceeded = exceeded,
       sampling_adequate = !isTRUE(inadequate),
       usable_evidence = !isTRUE(exceeded) && !isTRUE(inadequate) && all(details$converged),
       repetitions = details)
}

.bridge_split <- function(chain) {
  chains <- split(seq_along(chain), chain)
  if (length(unique(lengths(chains))) != 1L || min(lengths(chains)) < 4L) {
    .bridge_error("A bridge requires complete chains of at least four draws.")
  }
  n <- round(length(chains[[1L]]) / 2)
  training <- unlist(lapply(chains, function(i) i[seq_len(n)]), use.names = FALSE)
  held <- unlist(lapply(chains, function(i) i[-seq_len(n)]), use.names = FALSE)
  list(training = training, held = held, chain = chain[held])
}

bt_bridge <- function(fit, log_likelihood = NULL, ..., method = "normal", repetitions = 1L,
                      maxiter = 10000L, cores = 1L, silent = TRUE, seed = NULL, extra = NULL,
                      integrated_auxiliary = character(), discrete = NULL,
                      state_log_evidence = NULL) {
  .require_fit(fit)
  if (is.null(log_likelihood) && length(fit$model$improper)) {
    .bridge_error("Supply a log likelihood that includes the factor of the improper prior.")
  }
  product_space <- length(fit$model$gates) > 0L || length(fit$model$mixtures) > 0L || !is.null(discrete)
  if (product_space) {
    if (is.null(log_likelihood)) {
      if (!is.null(extra) || length(integrated_auxiliary) || !is.null(discrete)) {
        .bridge_error("An extra coordinate, discrete state, or integrated auxiliary requires an explicit log likelihood.")
      }
      log_likelihood <- .jags_physical_target(fit)
    }
    return(.mark_improper(.bridge_product_estimate(fit, log_likelihood, list(...), method, repetitions,
                                                   maxiter, cores, silent, seed, extra,
                                                   integrated_auxiliary, discrete, state_log_evidence), fit))
  }
  if (is.null(log_likelihood)) {
    if (!is.null(extra) || length(integrated_auxiliary)) {
      .bridge_error("An extra coordinate or integrated auxiliary requires an explicit log likelihood.")
    }
    log_likelihood <- bt_jags_target(fit)
  }
  plan <- .bridge_binding(fit, extra, integrated_auxiliary)
  plan$ids <- names(plan$laws)
  plan$aliases <- fit$model$aliases
  .mark_improper(.bridge_estimate(plan, bt_sample_info(fit$population)$chain, fit$source,
                                  log_likelihood, list(...), method, repetitions, maxiter,
                                  cores, silent, seed, integrated_auxiliary), fit)
}

# New backends supply one normalized joint target on their own independent
# coordinates. The same solver and uncertainty code serves all backends.
bt_bridge_draws <- function(draws, log_target, ..., lower = NULL, upper = NULL,
                            method = "normal", repetitions = 1L, maxiter = 10000L,
                            cores = 1L, silent = TRUE, seed = NULL) {
  if (inherits(draws, "bt_draws")) draws <- bt_samples(draws)
  data <- .draw_data(draws, "bt_samples")
  rows <- bt_sample_info(draws)
  if (!inherits(data$plan$owner, "bt_draws") || length(data$plan$conditions) ||
      !is.null(data$plan$allocation) || any(rows$log_weight != rows$log_weight[1L]) ||
      nrow(rows) != nrow(data$plan$blocks[[1L]]$rows)) {
    .bridge_error("Supply complete, unweighted posterior chains from a single model.")
  }
  block <- as.matrix(draws)
  ids <- data$ids
  bound <- function(value, default) {
    if (is.null(value)) return(setNames(rep(default, length(ids)), ids))
    if (!is.numeric(value) || !is.null(dim(value)) || length(value) != length(ids) ||
        anyNA(value) || (!is.null(names(value)) && !identical(names(value), ids))) {
      .bridge_error("Supply one bound per coordinate in posterior column order.")
    }
    setNames(as.numeric(value), ids)
  }
  lower <- bound(lower, -Inf)
  upper <- bound(upper, Inf)
  if (any(lower >= upper) || any(!is.finite(block)) || any(bt_sample_masks(draws)$atom, na.rm=TRUE) ||
      any(t(block) <= lower | t(block) >= upper)) {
    .bridge_error("Use finite continuous coordinates strictly inside their declared bounds.")
  }
  plan <- list(block = block, lower = lower, upper = upper, ids = ids)
  .bridge_estimate(plan, rows$chain, data$plan$owner, log_target, list(...), method,
                   repetitions, maxiter, cores, silent, seed, character())
}

.bridge_estimate <- function(plan, chain, source, log_likelihood, arguments, method,
                             repetitions, maxiter, cores, silent, seed, integrated_auxiliary) {
  if (!is.function(log_likelihood)) .bridge_error("Supply a joint log density function.")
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
    on.exit(.bridge_restore_rng(before, kinds), add = TRUE)
    set.seed(seed, kind = "Mersenne-Twister", normal.kind = "Inversion", sample.kind = "Rejection")
  }
  batch <- attr(log_likelihood, "bt_batch", exact = TRUE)
  if (!is.null(batch) && !is.function(batch)) .bridge_error("The batch likelihood must be a function.")
  blocks <- lapply(plan$groups, function(ids) list(ids = ids, context = .law_context(plan$laws[[ids[1L]]])))
  target <- list(callback = .bind_bridge_callback(log_likelihood, arguments),
                 batch = if (!is.null(batch)) .bind_bridge_callback(batch, arguments),
                 ids = plan$ids, blocks = blocks, constants = plan$constants, mapping = plan$mapping, logits=plan$logits,
                 aliases = plan$aliases, budget = plan$budget)
  if (!ncol(plan$block)) {
    value <- .bridge_integrand(numeric(), target)
    if (!is.finite(value)) .bridge_error("The exact likelihood must have finite logarithm.")
    return(list(logml = value, bridge = NULL, method = "exact", seed = seed, source = source,
                integrated_auxiliary = integrated_auxiliary, success = TRUE, converged = TRUE,
                root_converged = TRUE, overlap_adequate = TRUE, sampling_adequate = TRUE,
                usable_evidence = TRUE, iteration_limit_exceeded = FALSE))
  }

  split <- .bridge_split(chain)
  space <- .bridge_space(plan$block[split$training, , drop = FALSE], plan$lower, plan$upper)
  x <- plan$block[split$held, , drop = FALSE]
  z <- .bridge_forward(x, plan$lower, plan$upper)
  w <- .bridge_whiten(z, space)
  n <- nrow(w)
  p <- ncol(w)
  warp <- method == "warp3"
  workers <- .bridge_workers(as.integer(cores))
  if (!is.null(workers)) on.exit(parallel::stopCluster(workers), add = TRUE, after = FALSE)
  posterior <- .bridge_scores(w, z, x, target, space, warp, workers)
  results <- lapply(seq_len(repetitions), function(i) {
    if (!silent) message(sprintf("Bridge sampling, repetition %d of %d.", i, repetitions))
    reference <- matrix(stats::rnorm(n * p), nrow = n, ncol = p)
    proposed <- .bridge_unwhiten(reference, space)
    proposal <- .bridge_scores(reference, proposed, NULL, target, space, warp, workers)
    .bridge_solve(posterior, proposal, split$chain, method, maxiter)
  })
  columns <- lapply(names(results[[1L]]), function(field) {
    vapply(results, "[[", results[[1L]][[field]], field, USE.NAMES = FALSE)
  })
  names(columns) <- names(results[[1L]])
  info <- .bridge_repetitions(columns, repetitions, maxiter)
  record <- c(columns, list(method = method, repetitions = as.integer(repetitions),
                            diagnostics = info$repetitions, n_train = length(split$training),
                            n_posterior = n, n_proposal = n))
  class(record) <- c("bt_bridge_result", if (repetitions == 1L) "bridge" else "bridge_list", "list")
  c(list(logml = stats::median(record$logml), bridge = record, method = method, seed = seed,
         source = source, integrated_auxiliary = integrated_auxiliary,
         converged = all(record$converged), root_converged = all(record$root_converged),
         overlap_adequate = all(record$overlap_adequate)), info)
}
