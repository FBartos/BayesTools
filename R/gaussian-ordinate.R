# Posterior density of a linear combination of regression coefficients. In
# every draw the coefficients with a Normal prior given the recorded scales
# are integrated together with the group effects, so that the density is an
# average of Normal densities. A t or Laplace prior is a scale mixture. One
# draw of its scale from the law given the coefficient completes the draw.
# The prior of a combination of a single coefficient may have any density.

.gaussian_unavailable <- function(message) .model_stop(message, "BayesTools_ordinate_unavailable")

# Evaluate with a seed and restore the random numbers of the session.
.with_seed <- function(seed, run) {
  if (is.null(seed)) return(run())
  if (!.draw_integer(seed)) .model_stop("Supply one integer seed.")
  kinds <- RNGkind()
  before <- get0(".Random.seed", envir = globalenv(), inherits = FALSE)
  on.exit(.bridge_restore_rng(before, kinds))
  set.seed(seed, kind = "Mersenne-Twister", normal.kind = "Inversion")
  run()
}

# Precision of the Normal law of x with this SD, given x itself.
.mixture_precision <- function(law, x) {
  sd <- law$parameters[[2L]]
  z <- (x - law$parameters[[1L]]) / sd
  if (law$distribution == "normal") return(rep(1 / sd^2, length(x)))
  if (law$distribution != "laplace") {
    df <- if (law$distribution == "cauchy") 1 else law$parameters$df
    return(stats::rgamma(length(x), (df + 1) / 2, rate = (df + z^2) / 2) / sd^2)
  }
  # An inverse Gaussian variable with mean 1 / |z| and unit shape
  z <- abs(z)
  y <- stats::rchisq(length(x), 1) / 2
  root <- z + y + sqrt(y * (2 * z + y))
  small <- stats::runif(length(x)) * (root + z) <= root
  ifelse(small, 1 / root, root / z^2) / sd^2
}

# The Normal prior of every coefficient given the scales of each draw. A
# missing precision marks a coefficient with another prior or a fixed value.
.conditional_priors <- function(model, draws, events, single) {
  design <- model$design
  ids <- design$ids
  empty <- matrix(NA_real_, nrow(draws), length(ids), dimnames = list(NULL, ids))
  out <- list(precision = empty, mean = replace(empty, TRUE, 0), joint = list(), other = list())
  open <- function(id, side) {
    group <- model$groups[[id]]
    on <- if (group %in% colnames(events)) events[, group] else rep(TRUE, nrow(draws))
    if (side == "null") !on else on
  }
  plan <- model$structured
  for (side in c("alternative", "null")) {
    laws <- if (side == "null") model$nulls else model$priors
    for (id in ids) {
      law <- laws[[id]]
      if (is.null(law) || inherits(law, "structured_law") || law$distribution == "point") next
      rows <- which(open(id, side))
      if (!length(rows)) next
      full <- law$lower == -Inf && law$upper == Inf
      if (full && (law$distribution == "normal" || (law$distribution %in% c("t", "cauchy", "laplace") && !id %in% single))) {
        out$precision[rows, id] <- .mixture_precision(law, draws[rows, id])
        out$mean[rows, id] <- law$parameters[[1L]]
      } else out$other[[length(out$other) + 1L]] <- list(id = id, law = law, rows = rows)
    }
  }
  for (i in seq_along(plan$units)) {
    unit <- plan$units[[i]]
    if (!all(unit$ids %in% ids) || isTRUE(unit$scale_component) || length(unit$component)) next
    rows <- which(open(unit$ids[1L], if (isTRUE(unit$null)) "null" else "alternative"))
    if (!length(rows)) next
    if (unit$law$distribution != "regularized") {
      out$other <- c(out$other, lapply(unit$ids, function(id) list(id = id, rows = rows)))
    } else out$precision[rows, unit$ids] <- if (identical(unit$law$family, "g")) 0 else
      .structured_sd(unit, i, draws[rows, , drop = FALSE])^-2
  }
  for (k in names(plan$grams)) {
    G <- plan$grams[[k]]
    if (!all(rownames(G) %in% ids)) next
    scale <- draws[, paste0("regularization_scale[", k, "]")] * plan$globals[[k]]$multiplier
    out$joint[[length(out$joint) + 1L]] <- list(columns = match(rownames(G), ids) - 1L, gram = as.numeric(G), scale = scale^-2)
  }
  out
}

# What the likelihood of each draw depends on besides the coefficients, as
# matrices with one column per draw
.likelihood_draws <- function(likelihood, X, draws, sd, loadings, effects, offset) {
  n <- nrow(draws)
  input <- function(x, columns, message) {
    if (!is.matrix(x) || !is.numeric(x) || !identical(dim(x), c(n, as.integer(columns))) || any(!is.finite(x))) .model_stop(message)
    x <- t(unname(x))
    storage.mode(x) <- "double"
    x
  }
  binomial <- inherits(likelihood, "bt_binomial")
  if (binomial) sd <- rep(1, n) else if (is.null(sd)) sd <- draws[, "sigma"]
  if (!is.numeric(sd) || length(sd) != n || any(!is.finite(sd) | sd <= 0)) .model_stop("Supply one positive residual SD per draw.")
  entries <- sum(likelihood$size * (likelihood$size + 1L) / 2L)
  count <- sum(likelihood$size * likelihood$groups)
  out <- list(plan = if (binomial) likelihood$rows else likelihood$plan, sd = as.double(sd))
  out$loadings <- input(if (is.null(loadings) && !entries) matrix(0, n, 0L) else loadings, entries,
                        "Supply one row of covariance loadings per draw.")
  if (binomial) {
    if (!is.null(offset)) .model_stop("A binomial likelihood has its offset in bt_binomial().")
    out$effects <- input(if (is.null(effects) && !count) matrix(0, n, 0L) else effects, count,
                         "Supply the innovations of all group effects of a binomial model.")
  }
  if (!is.null(offset)) {
    if (count) .model_stop("A likelihood that integrates group effects has no offsets of the draws.")
    out$shift <- crossprod(X * likelihood$weights, input(offset, nrow(X), "Supply one row of offsets per draw."))
  }
  out
}

bt_gaussian_ordinate <- function(fit, likelihood, weights, at, conditional = TRUE, sd = NULL, loadings = NULL,
                                 effects = NULL, offset = NULL, fixed = NULL, seed = NULL, nodes = 80L) {
  .require_fit(fit)
  model <- fit$model
  if (!inherits(likelihood, "bt_binomial")) .gaussian_check(likelihood)
  ids <- model$design$ids
  if (is.null(ids) || !identical(likelihood$design, .design_identity(model$design))) {
    .model_stop("Build the likelihood from the design of the fitted model.")
  }
  if (length(model$aliases)) .gaussian_unavailable("Coefficients that share a value have no conditional density here.")
  if (!is.numeric(weights) || !.valid_ids(names(weights)) || !all(names(weights) %in% ids) || any(!is.finite(weights)) ||
      !any(weights != 0)) .model_stop("Supply finite weights named by coefficients.")
  if (!is.numeric(at) || !length(at) || any(!is.finite(at))) .model_stop("Supply finite points.")
  draws <- as.matrix(fit$population)
  n <- nrow(draws)
  given <- .likelihood_draws(likelihood, model$design$matrix, draws, sd, loadings, effects, offset)
  weight <- stats::setNames(numeric(length(ids)), ids)
  weight[names(weights)] <- weights
  target <- names(weight)[weight != 0]
  single <- if (length(target) == 1L) target
  if (!is.null(fixed) && (!is.matrix(fixed) || !is.numeric(fixed) || nrow(fixed) != n || !.valid_ids(colnames(fixed)) ||
                          !all(colnames(fixed) %in% ids) || any(!is.finite(fixed)))) {
    .model_stop("Supply one named column per coefficient and one row per draw in 'fixed'.")
  }
  if (any(target %in% colnames(fixed))) .gaussian_unavailable("A coefficient that stays at its values has no conditional density.")
  event <- conditional
  if (!is.logical(event) || !length(event) %in% c(1L, n) || anyNA(event)) .model_stop("Set 'conditional' to TRUE, FALSE or one event per draw.")
  if (length(event) == 1L) {
    groups <- unique(model$groups[target])
    event <- if (event && all(groups %in% names(model$gates))) rowSums(fit$events[, groups, drop = FALSE]) > 0 else rep(TRUE, n)
  }
  .with_seed(seed, function() {
    prior <- .conditional_priors(model, draws, fit$events, single)
    prior$theta <- draws[, ids, drop = FALSE]
    prior$multiplier <- matrix(1, n, length(ids), dimnames = list(NULL, ids))
    for (id in names(model$modifiers)) {
      m <- model$modifiers[[id]]
      prior$multiplier[, id] <- if (is.character(m)) draws[, m] else m
    }
    if (!is.null(fixed)) {
      prior$theta[, colnames(fixed)] <- fixed
      prior$multiplier[, colnames(fixed)] <- 1
      prior$precision[, colnames(fixed)] <- NA_real_
    }
    # A prior without a representable width is a point.
    prior$precision[prior$precision == Inf] <- NA_real_
    # The kernel of a coefficient with another prior is that of a flat one.
    other <- Filter(function(x) x$id %in% target && any(event[x$rows]), prior$other)
    if (length(other) && (!length(single) || any(vapply(other, function(x) is.null(x$law), NA)))) {
      .gaussian_unavailable("The conditional density needs normal, t or Laplace priors, or a single coefficient.")
    }
    for (x in other) prior$precision[x$rows, x$id] <- 0
    column <- function(x) t(unname(x))
    law <- .Call(C_bt_gaussian_conditional, given$plan, column(prior$theta), column(prior$multiplier), given$sd, given$loadings,
                 column(prior$precision), column(prior$precision * prior$mean), prior$joint, matrix(as.double(weight)),
                 given$effects, given$shift)
    if (any(!is.finite(law))) .gaussian_unavailable("The data and priors do not determine all coefficients.")
    chain <- bt_sample_info(fit$population)$chain
    rows <- which(event & law[2L, ] > 0)
    if (!length(rows)) .gaussian_unavailable("No draws include these coefficients.")
    direct <- seq_len(n) %in% unlist(lapply(other, `[[`, "rows"))
    out <- bt_ordinate(drop(prior$theta %*% weight)[rows], at, gaussian = t(law)[rows, , drop = FALSE], chain = chain[rows], ids = rows,
                       control = list(samples = Inf), direct = direct[rows],
                       inverse = if (length(other)) .single_ordinate(other, weight[[target]], law, rows, nodes),
                       population = if (length(rows) < sum(event)) list(chain = chain[event], active = law[2L, event] > 0))
    out$event <- mean(event)
    out
  })
}

# Normalized density of w x for draws in which the prior of x multiplies a
# Normal kernel of w x, on the scale of 'inverse' in bt_ordinate().
.single_ordinate <- function(other, w, law, rows, nodes) {
  center <- law[1L, ] / w
  width <- law[2L, ] / abs(w)
  log_mass <- error <- numeric(length(center))
  for (x in other) {
    use <- intersect(x$rows, rows)
    if (!length(use)) next
    breaks <- if (x$law$distribution == "laplace") x$law$parameters[[1L]]
    rule <- function(nodes) bt_smoothed_density(x$law, center[use], width[use], nodes, breaks)
    fine <- rule(nodes)
    if (any(!is.finite(fine) | fine <= 0)) .gaussian_unavailable("The prior of this coefficient excludes the values that the data support.")
    log_mass[use] <- log(fine)
    error[use] <- abs(rule(max(nodes %/% 2L, 10L)) / fine - 1)
  }
  function(selected, value) {
    own <- rows[selected]
    log_density <- rep(NA_real_, length(own))
    for (x in other) {
      j <- which(own %in% x$rows)
      z <- value[j] / w
      log_density[j] <- bt_log_density(x$law, z) + stats::dnorm(z, center[own[j]], width[own[j]], log = TRUE) -
        log_mass[own[j]] - log(abs(w))
    }
    list(value = value, log_jacobian = numeric(length(own)), log_density = log_density, quadrature_error = error[own])
  }
}
