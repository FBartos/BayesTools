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
    if (!is.list(term) || !setequal(names(term), c("Z", "group", "loadings", "ids"))) {
      .model_stop("A random term needs 'Z', 'group', 'loadings' and 'ids'.")
    }
    Z <- term$Z
    group <- term$group
    if (!is.matrix(Z) || !is.numeric(Z) || nrow(Z) != n || !ncol(Z) || any(!is.finite(Z))) {
      .model_stop("A random term needs one finite design row per observation.")
    }
    if (!is.numeric(group) || length(group) != n || anyNA(group) || any(group < 1 | group != floor(group)) ||
        !setequal(group, seq_len(max(group)))) {
      .model_stop("Number the groups of a random term consecutively from one.")
    }
    size <- ncol(Z)
    if (!is.matrix(term$loadings) || !is.character(term$loadings) || !identical(dim(term$loadings), c(size, size)) ||
        anyNA(term$loadings)) .model_stop("Supply a square matrix of JAGS expressions for the loadings.")
    if (!is.matrix(term$ids) || !is.character(term$ids) || !identical(dim(term$ids), c(as.integer(max(group)), size))) {
      .model_stop("Name one innovation per group and random coefficient.")
    }
    Z <- unname(Z)
    storage.mode(Z) <- "double"
    list(Z = Z, group = as.integer(group), loadings = unname(term$loadings), ids = unname(term$ids))
  })
}

bt_gaussian <- function(design, y, sd = "sigma", weights = NULL, offset = NULL, random = list(),
                        coefficients = NULL, max_work = Inf) {
  .design_check(design)
  X <- design$matrix
  n <- nrow(X)
  if (!is.numeric(y) || length(y) != n || any(!is.finite(y))) .model_stop("Supply one finite response per observation.")
  if (!is.character(sd) || length(sd) != 1L || is.na(sd) || !nzchar(sd)) .model_stop("Name the residual SD.")
  if (!.law_scalar(max_work) && !identical(max_work, Inf)) .model_stop("Supply one bound for 'max_work'.")
  if (!is.null(coefficients) && (!is.character(coefficients) || length(coefficients) != ncol(X) || anyNA(coefficients))) {
    .model_stop("Supply one JAGS expression per design column.")
  }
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
    .model_stop(sprintf("The grouping factors need %.2g operations per evaluation of the likelihood.", built[[2L]]),
                "bt_gaussian_work_error")
  }
  bt_record("bt_gaussian", list(plan = built[[1L]], work = built[[2L]], sd = sd, coefficients = coefficients,
    loadings = unlist(lapply(random, function(term) term$loadings[lower.tri(term$loadings, diag = TRUE)]), use.names = FALSE),
    ids = unlist(lapply(random, `[[`, "ids"), use.names = FALSE), n = n, columns = ncol(X)))
}

# The likelihood statements and their data.
.gaussian_code <- function(gaussian, contributions) {
  .gaussian_check(gaussian)
  if (gaussian$columns != length(contributions)) .model_stop("Build the Gaussian likelihood from the same design.")
  if (!is.null(gaussian$coefficients)) contributions <- gaussian$coefficients
  loadings <- gaussian$loadings
  if (!length(loadings)) loadings <- "0"
  list(code = c(sprintf("btBeta[%d] <- %s", seq_along(contributions), contributions),
                sprintf("btLoading[%d] <- %s", seq_along(loadings), loadings),
                sprintf("btScale <- %s", gaussian$sd),
                "btState <- btreduce(btLoading,btPlan)",
                "btZero ~ dbtreduced(btBeta,btScale,btState,btPlan)"),
       data = list(btPlan = gaussian$plan, btZero = 0))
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
      ncol(loadings) != length(gaussian$loadings) || any(!is.finite(loadings))) {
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
  if (!length(gaussian$ids)) .model_stop("This Gaussian likelihood has no random terms.")
  values <- t(.gaussian_values(gaussian, coefficients, sd, loadings, TRUE))
  colnames(values) <- gaussian$ids
  values
}
