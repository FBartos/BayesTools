# A Gaussian linear mixed model in reduced form. The orthogonal factor of
# the weighted predictors splits the response into its projection and a
# residual that no coefficient can change. Every group effect is a linear
# map of independent standard Normal innovations and is integrated in the
# likelihood. The loadings are in units of the residual SD.
# src/gaussian_reduced.h states the identity.

.gaussian_vector <- function(x, n, label, positive = FALSE) {
  if (is.null(x)) return(rep(if (positive) 1 else 0, n))
  if (!is.numeric(x) || !is.null(dim(x)) || length(x) != n || any(!is.finite(x)) || (positive && any(x <= 0))) {
    .model_stop(paste0("Supply one finite ", if (positive) "positive ", label, " per observation."))
  }
  as.double(x)
}

.gaussian_random <- function(random, n) {
  if (!is.list(random) || (length(random) && !.valid_ids(names(random)))) {
    .model_stop("Supply a named list of random terms.")
  }
  lapply(random, function(term) {
    if (!is.list(term) || !setequal(names(term), c("Z", "group"))) .model_stop("A random term needs 'Z' and 'group'.")
    Z <- term$Z
    group <- term$group
    if (!is.matrix(Z) || !is.numeric(Z) || nrow(Z) != n || !ncol(Z) || any(!is.finite(Z))) {
      .model_stop("A random term needs one finite design row per observation.")
    }
    if (!is.numeric(group) || length(group) != n || anyNA(group) || any(group < 1 | group != floor(group)) ||
        !setequal(group, seq_len(max(group)))) {
      .model_stop("Number the groups of a random term consecutively from one.")
    }
    Z <- unname(Z)
    storage.mode(Z) <- "double"
    list(Z = Z, group = as.integer(group))
  })
}

# The columns of a design and their order
.design_identity <- function(design) {
  digest::digest(list(design$ids, unname(design$matrix)), algo = "xxhash64", serializeVersion = 2L)
}

bt_gaussian <- function(design, y, weights = NULL, offset = NULL, random = list(), max_work = Inf) {
  .design_check(design)
  X <- design$matrix
  n <- nrow(X)
  if (!is.numeric(y) || length(y) != n || any(!is.finite(y))) .model_stop("Supply one finite response per observation.")
  if (!.law_scalar(max_work) && !identical(max_work, Inf)) .model_stop("Supply one bound for 'max_work'.")
  weights <- .gaussian_vector(weights, n, "weight", positive = TRUE)
  random <- .gaussian_random(random, n)
  row_scale <- sqrt(weights)
  response <- row_scale * (as.double(y) - .gaussian_vector(offset, n, "offset"))
  # The basis keeps every direction of the predictors. No tolerance
  # decides a rank, and the triangular factor is never inverted.
  factor <- qr(row_scale * unname(X), LAPACK = TRUE)
  Q <- qr.Q(factor)
  R <- qr.R(factor)[, order(factor$pivot), drop = FALSE]
  projection <- drop(crossprod(Q, response))
  residual <- response - drop(Q %*% projection)
  # One refinement removes the rounding error of the first projection.
  correction <- drop(crossprod(Q, residual))
  projection <- projection + correction
  residual <- residual - drop(Q %*% correction)
  if (nrow(R) == n) residual[] <- 0
  built <- .Call(C_bt_gaussian_plan, R, projection, sum(residual^2), sum(log(weights)), cbind(residual, Q),
                 unname(lapply(random, function(term) row_scale * term$Z)),
                 unname(lapply(random, `[[`, "group")), as.double(max_work))
  if (is.null(built[[1L]])) {
    .gaussian_work_stop(built[[2L]])
  }
  bt_record("bt_gaussian", list(plan = built[[1L]], output = nrow(R) * (nrow(R) + 1) / 2 + nrow(R) + 2, work = built[[2L]],
    n = n, columns = ncol(X), design = .design_identity(design), weighted = any(weights != weights[1L]),
    size = vapply(random, function(term) ncol(term$Z), 0L), groups = vapply(random, function(term) max(term$group), 0L)))
}

# Binomial data with a logit link have the same reduced form given one
# Polya-Gamma weight per row, which the sampler draws anew in each iteration.
# The rows keep the data that determine the reduction at any weights.
bt_binomial <- function(design, y, trials = NULL, offset = NULL, random = list(), max_work = Inf) {
  .design_check(design)
  X <- unname(design$matrix)
  storage.mode(X) <- "double"
  n <- nrow(X)
  if (is.null(trials)) trials <- rep(1, n)
  whole <- function(x) is.numeric(x) && length(x) == n && all(is.finite(x)) && all(x == floor(x)) && all(x < 1e9)
  if (!whole(trials) || any(trials < 1)) .model_stop("Supply one positive whole number of trials per observation.")
  if (!whole(y) || any(y < 0 | y > trials)) .model_stop("Supply one whole number of successes out of the trials per observation.")
  if (!.law_scalar(max_work) && !identical(max_work, Inf)) .model_stop("Supply one bound for 'max_work'.")
  random <- .gaussian_random(random, n)
  built <- .Call(C_bt_binomial_rows, X, as.double(y) - trials / 2, .gaussian_vector(offset, n, "offset"), as.double(trials),
                 unname(lapply(random, `[[`, "Z")), unname(lapply(random, `[[`, "group")), as.double(max_work))
  if (is.null(built[[1L]])) .gaussian_work_stop(built[[2L]])
  bt_record("bt_binomial", list(rows = built[[1L]], output = built[[3L]], trials = as.double(trials), work = built[[2L]],
    n = n, columns = ncol(X), design = .design_identity(design), weighted = any(trials != trials[1L]), size = vapply(random, function(term) ncol(term$Z), 0L),
    groups = vapply(random, function(term) max(term$group), 0L)))
}

.gaussian_work_stop <- function(work) {
  .model_stop(sprintf("The grouping factors need %.2g operations per evaluation of the likelihood.", work),
              "bt_gaussian_work_error")
}

# The likelihood statements and their data. 'binding' names the JAGS
# expressions of the residual SD, coefficients and loadings. A binomial
# likelihood also names the auxiliary law of each group effect
# ('effects') and brings the statements and data of its observations given
# these effects ('replay', 'replay_data') for the calculations after a fit.
.gaussian_code <- function(binding, contributions, auxiliary = NULL, design = NULL) {
  gaussian <- if (is.list(binding)) binding$likelihood
  binomial <- inherits(gaussian, "bt_binomial") && is.environment(gaussian) && environmentIsLocked(gaussian)
  fields <- if (binomial) c("effects", "replay", "replay_data") else "sd"
  if (!is.list(binding) || !all(names(binding) %in% c("likelihood", "coefficients", "loadings", fields))) {
    .model_stop("Bind a Gaussian 'likelihood' by its 'sd', 'coefficients' and 'loadings'.")
  }
  if (!binomial) .gaussian_check(gaussian)
  expressions <- function(x, count, label) {
    if (!is.character(x) || length(x) != count || anyNA(x) || any(!nzchar(x))) .model_stop(paste("Supply", label))
    unname(x)
  }
  if (!identical(gaussian$design, .design_identity(design))) .model_stop("Build the likelihood and the regression from the same design.")
  if (!is.null(binding$coefficients)) contributions <- binding$coefficients
  contributions <- expressions(contributions, gaussian$columns, "one coefficient per design column.")
  sd <- expressions(if (binomial) "1" else if (is.null(binding$sd)) "sigma" else binding$sd, 1L, "the name of the residual SD.")
  loadings <- binding$loadings
  if (length(loadings) != length(gaussian$size) || !setequal(names(loadings), names(gaussian$size)) ||
      !all(vapply(names(gaussian$size), function(id) {
        is.matrix(loadings[[id]]) && identical(unname(dim(loadings[[id]])), rep(gaussian$size[[id]], 2L))
      }, NA))) .model_stop("Supply one square matrix of loadings per random term.")
  loadings <- unlist(lapply(loadings[names(gaussian$size)], function(L) L[lower.tri(L, diag = TRUE)]), use.names = FALSE)
  loadings <- if (!length(loadings)) "0" else
    expressions(loadings, sum(gaussian$size * (gaussian$size + 1L) / 2L), "one expression per loading.")
  code <- c(sprintf("btBeta[%d] <- %s", seq_along(contributions), contributions),
            sprintf("btLoading[%d] <- %s", seq_along(loadings), loadings),
            sprintf("btScale <- %s", sd),
            "btState <- btreduce(btLoading,btPlan,btSize)",
            "btZero ~ dbtreduced(btBeta,btScale,btState,btPlan)")
  if (!binomial) {
    if (length(auxiliary)) .model_stop("A Gaussian likelihood integrates every group effect.")
    return(list(code = code, sd = sd, data = list(btPlan = gaussian$plan, btSize = gaussian$output, btZero = 0)))
  }
  if (!all(vapply(auxiliary, function(law) {
    isTRUE(law$distribution == "normal" && law$parameters$mean == 0 && law$parameters$sd == 1 && law$lower == -Inf && law$upper == Inf)
  }, NA))) .model_stop("Integrated group effects need standard normal auxiliary laws. Put scales and correlations into the loadings.")
  auxiliary <- names(auxiliary)
  count <- sum(gaussian$size * gaussian$groups)
  if (length(binding$effects) != count || !setequal(binding$effects, auxiliary) || anyDuplicated(binding$effects) ||
      !is.character(binding$replay) || !length(binding$replay) || !is.list(binding$replay_data)) {
    .model_stop("Name one auxiliary law per group effect and supply the observations given the effects.")
  }
  code <- c(code, "btWeight ~ dbtweights(btTrials)", "btPlan <- btweigh(btWeight,btRows)",
            if (count) "btEffect ~ dbteffects(btBeta,btLoading,btPlan,btIndex)")
  list(code = code, sd = sd, data = c(list(btRows = gaussian$rows, btTrials = gaussian$trials, btSize = gaussian$output, btZero = 0),
                             if (count) list(btIndex = seq_len(count))),
       auxiliary = sprintf("btEffect[%d]", match(auxiliary, binding$effects)),
       replay = binding$replay, replay_data = binding$replay_data)
}

.gaussian_check <- function(gaussian) {
  if (!inherits(gaussian, "bt_gaussian") || !is.environment(gaussian) || !environmentIsLocked(gaussian)) {
    .model_stop("Supply a Gaussian likelihood record.")
  }
}

.gaussian_values <- function(gaussian, coefficients, sd, loadings, effects) {
  .gaussian_check(gaussian)
  if (!is.matrix(coefficients) || !is.numeric(coefficients) || ncol(coefficients) != gaussian$columns ||
      any(!is.finite(coefficients))) .model_stop("Supply one row of coefficients per draw.")
  if (!is.numeric(sd) || length(sd) != nrow(coefficients) || any(!is.finite(sd) | sd <= 0)) {
    .model_stop("Supply one positive residual SD per draw.")
  }
  if (is.null(loadings)) loadings <- matrix(0, nrow(coefficients), 0L)
  if (!is.matrix(loadings) || !is.numeric(loadings) || nrow(loadings) != length(sd) ||
      ncol(loadings) != sum(gaussian$size * (gaussian$size + 1L) / 2L) || any(!is.finite(loadings))) {
    .model_stop("Supply one row of covariance loadings per draw.")
  }
  coefficients <- t(unname(coefficients))
  loadings <- t(unname(loadings))
  storage.mode(coefficients) <- storage.mode(loadings) <- "double"
  .Call(C_bt_gaussian_values, gaussian$plan, coefficients, as.double(sd), loadings, effects)
}

bt_gaussian_loglik <- function(gaussian, coefficients, sd, loadings = NULL) {
  drop(.gaussian_values(gaussian, coefficients, sd, loadings, FALSE))
}

# The innovations are independent of the chain given its parameters, so
# that one draw per retained row completes the joint posterior sample.
bt_gaussian_effects <- function(gaussian, coefficients, sd, loadings, seed = NULL) {
  .gaussian_check(gaussian)
  if (!is.null(seed)) {
    if (!.draw_integer(seed)) .model_stop("Supply one integer seed.")
    kinds <- RNGkind()
    before <- get0(".Random.seed", envir = globalenv(), inherits = FALSE)
    on.exit(.bridge_restore_rng(before, kinds))
    set.seed(seed, kind = "Mersenne-Twister", normal.kind = "Inversion")
  }
  if (!length(gaussian$size)) .model_stop("This Gaussian likelihood has no random terms.")
  values <- t(.gaussian_values(gaussian, coefficients, sd, loadings, TRUE))
  colnames(values) <- unlist(lapply(names(gaussian$size), function(id) {
    sprintf("%s[%d,%d]", id, rep(seq_len(gaussian$groups[[id]]), gaussian$size[[id]]),
            rep(seq_len(gaussian$size[[id]]), each = gaussian$groups[[id]]))
  }))
  values
}
