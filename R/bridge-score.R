# Restore all fixed, structured and aliased values only after assigning the
# independent primitive densities. The callback never receives whitened data.
.bridge_values <- function(theta, target) {
  n <- nrow(theta)
  if (length(target$constants)) {
    fixed <- matrix(target$constants, n, length(target$constants), byrow = TRUE,
                    dimnames = list(NULL, names(target$constants)))
    theta <- cbind(theta, fixed)
  }
  # Ordered shares consume both tails of the logit, avoiding 1 - p.
  for (id in setdiff(names(target$logits),target$mapping$sticks)) {
    theta[,id] <- stats::plogis(theta[,id])
  }
  if (!is.null(target$mapping)) {
    keys <- target$mapping$output
    converted <- vapply(seq_len(n), function(i) {
      .bridge_coefficients(setNames(as.numeric(theta[i, ]), colnames(theta)), target$mapping)
    }, numeric(length(keys)), USE.NAMES = FALSE)
    theta <- matrix(converted, n, length(keys), byrow = TRUE, dimnames = list(NULL, keys))
  }
  if (length(target$aliases)) {
    aliases <- theta[, unname(target$aliases), drop = FALSE]
    colnames(aliases) <- names(target$aliases)
    theta <- cbind(theta, aliases)
  }
  if (any(!is.finite(theta))) .bridge_error("A physical bridge coefficient cannot be represented.")
  theta
}

.bridge_callback_values <- function(theta, target) {
  validate <- function(x, n) {
    if (!is.numeric(x) || !is.null(dim(x)) || length(x) != n || anyNA(x) || any(x == Inf)) {
      .bridge_error("The likelihood callback must return one natural log likelihood per proposal.")
    }
    unname(x)
  }
  if (!is.null(target$batch)) return(validate(target$batch(theta), nrow(theta)))
  ids <- colnames(theta)
  vapply(seq_len(nrow(theta)), function(i) {
    validate(target$callback(setNames(as.numeric(theta[i, ]), ids)), 1L)
  }, 0)
}

.bridge_log_target <- function(theta, target) {
  if (!is.matrix(theta) || !is.numeric(theta) || !nrow(theta) || any(!is.finite(theta)) ||
      (ncol(theta) && !identical(colnames(theta), target$ids))) {
    .bridge_error("A bridge proposal does not supply finite values for every fitted coordinate.")
  }
  n <- nrow(theta)
  prior <- numeric(n)
  for (id in names(target$logits)) {
    p <- target$logits[[id]]$parameters
    z <- theta[,id]
    prior <- prior + p$alpha * stats::plogis(z,log.p=TRUE) +
      p$beta * stats::plogis(-z,log.p=TRUE) - lbeta(p$alpha,p$beta)
  }
  for (block in target$blocks) {
    density <- .law_log_density(block$context, as.numeric(theta[, block$ids, drop = FALSE]))
    prior <- prior + rowSums(matrix(density, nrow = n))
  }
  if (!is.null(target$budget)) {
    values <- if (is.null(target$budget$budget$unit_variance)) theta else .bridge_values(theta, target)
    prior <- prior + bt_total_budget_density(target$budget$budget, values, target$budget$open)
  }
  if (anyNA(prior) || any(prior == Inf)) .bridge_error("The bridge log prior cannot be represented.")
  keep <- is.finite(prior)
  if (any(keep)) {
    values <- .bridge_values(theta[keep, , drop = FALSE], target)
    prior[keep] <- prior[keep] + .bridge_callback_values(values, target)
  }
  prior
}

.bridge_integrand <- function(theta, data) {
  values <- matrix(theta, nrow = 1L, dimnames = list(NULL, names(theta)))
  .bridge_log_target(values, data)[1L]
}

# Evaluate both reflections in the same coordinate system. Since the final
# warped score is even in w, applying a random sign to a posterior draw has
# exactly the same score. No extra sign sample is needed.
.bridge_score_piece <- function(piece, target, space, warp) {
  tryCatch({
    z <- piece$z
    x <- piece$x
    if (is.null(x)) x <- .bridge_inverse(z, space$lower, space$upper)
    primary <- .bridge_log_target(x, target) + .bridge_log_jacobian(z, space$lower, space$upper)
    if (!is.null(piece$x) && any(!is.finite(primary))) {
      .bridge_error("The fitted posterior contains a draw with zero or invalid target density.")
    }
    if (!warp) return(primary)
    reflected <- sweep(-z, 2L, 2 * space$center, "+")
    inverse <- .bridge_inverse(reflected, space$lower, space$upper)
    secondary <- .bridge_log_target(inverse, target) +
      .bridge_log_jacobian(reflected, space$lower, space$upper)
    maximum <- pmax(primary, secondary)
    ok <- is.finite(maximum)
    maximum[ok] <- maximum[ok] + log1p(exp(-abs(primary[ok] - secondary[ok]))) - log(2)
    maximum
  }, error = identity)
}

.bridge_scores <- function(w, z, x, target, space, warp, workers) {
  n <- nrow(w)
  width <- min(512L, ceiling(n / 4))
  groups <- split(seq_len(n), ceiling(seq_len(n) / width))
  pieces <- lapply(groups, function(i) {
    list(z = z[i, , drop = FALSE], x = if (!is.null(x)) x[i, , drop = FALSE])
  })
  answer <- if (is.null(workers)) {
    lapply(pieces, .bridge_score_piece, target = target, space = space, warp = warp)
  } else {
    parallel::parLapply(workers, pieces, .bridge_score_piece, target = target, space = space, warp = warp)
  }
  for (piece in answer) if (inherits(piece, "error")) stop(piece)
  score <- unlist(answer, use.names = FALSE) + space$log_det +
    .5 * (ncol(w) * log(2 * pi) + rowSums(w^2))
  if (length(score) != n || anyNA(score) || any(score == Inf)) {
    .bridge_error("The bridge log density ratio cannot be represented.")
  }
  unname(score)
}

# Set library paths before deserializing a package closure on a fresh
# worker. Proposal draws are always generated in the controller.
.bridge_library <- function(paths) {
  .libPaths(paths)
  loadNamespace("BayesTools")
  NULL
}
environment(.bridge_library) <- baseenv()

.bridge_workers <- function(count) {
  if (count < 2L) return(NULL)
  # Starting the socket cluster can itself use random numbers to choose
  # ports. Isolate that activity from the proposal stream.
  before <- get0(".Random.seed", envir = globalenv(), inherits = FALSE)
  kinds <- RNGkind()
  on.exit(.bridge_restore_rng(before, kinds), add = TRUE)
  workers <- parallel::makePSOCKcluster(count)
  tryCatch({
    parallel::clusterCall(workers, .bridge_library, .libPaths())
    workers
  }, error = function(e) {
    parallel::stopCluster(workers)
    .bridge_error(paste("Cannot initialize the bridge workers.", conditionMessage(e)))
  })
}
