# An ungated constant shifts a projection without opening its population.
# A gated point alternative still carries information about inclusion.
# See .linear_states() for the model and derivation.
.linear_contributors <- function(model, weights) {
  ids <- names(weights)[weights != 0]
  keys <- unname(model$groups[ids])
  variable <- vapply(ids, function(id) {
    if (id %in% model$structured$ids) return(!model$structured$atom[[id]])
    model$priors[[id]]$distribution != "point"
  }, logical(1))
  unique(keys[variable | keys %in% names(model$gates)])
}

# Reduce a contrast to its nonzero coordinates before enumerating any gates.
# The resulting law is an exact mixture of affine Normal or constant terms.
# MODEL AND ESTIMAND: ask the maintainer before changing them, and record the decision in
# BayesToolsVerse (.agents/decisions/). The computation may change if it still returns the
# same quantities.
#' Prior gate states of a contrast
#'
#' Selects the population used by the prior laws and support calculations.
#'
#' @section Model and estimand of inclusion after cancellation:
#' Let \eqn{G} have the model's joint gate prior. The target is its law
#' given inclusion of at least one requested group. By default these are the
#' groups contributing to \eqn{T=\sum_j w_j X_j} after cancellation.
#'
#' @section Derivation:
#' 1. `.fold_aliases()` adds the weights of each source. Drop zero sums.
#'    `.event_groups()` uses `event` if supplied. Otherwise `.linear_contributors()`
#'    keeps variable terms and gated points. An ungated constant only shifts the sum.
#' 2. Enumerate `open` on the gated groups of the sum and the event. Ungated
#'    groups are always open. Let \eqn{E(g)} be the union of the openings
#'    in `opens`, or the whole space if none remain or `conditional` is false.
#' 3. Exponentiate the marginal log masses from `.gate_log_mass()` and normalize.
#'    \deqn{\mathrm{probability}_g=\frac{P(G=g)1_{E(g)}}{\sum_h P(G=h)1_{E(h)}}}
#'
#' @section What must not change:
#' Count shared gates once. A specified event may include groups outside the sum.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' * `tests/testthat/test-term-identity.R`
#' * `tests/testthat/test-gate-prior.R`
#' * `tests/testthat/test-projection.R`
#'
#' @param model Compiled model.
#' @param weights Named contrast weights.
#' @param conditional Restrict to inclusion.
#' @param event Optional group names.
#' @return Weights, groups, eligible states and their conditional probabilities.
#' @noRd
.linear_states <- function(model, weights, conditional = TRUE, event = NULL) {
  if (!inherits(model, "bt_model") || !is.numeric(weights) || !.valid_ids(names(weights)) ||
      !all(names(weights) %in% names(model$priors)) || any(!is.finite(weights))) {
    .model_stop("Use one weight per declared coefficient.")
  }
  opens <- .event_groups(model, weights, event)
  weights <- .fold_aliases(model,weights)
  weights <- weights[weights != 0]
  if (!length(weights)) .model_stop("The contrast is constant.", "BayesTools_linear_target_unavailable")
  groups <- model$groups[names(weights)]
  active <- unique(c(unname(groups), if (conditional) opens))
  gated <- intersect(active, names(model$gates))
  if (length(gated) > 14L) .model_stop("This request requires more than 16384 component laws.")
  components <- seq_len(2^length(gated))
  open <- matrix(TRUE, length(components), length(active), dimnames = list(NULL, active))
  for (i in seq_along(gated)) open[, gated[i]] <- bitwAnd(components - 1L, bitwShiftL(1L, i - 1L)) != 0L
  probability <- exp(.gate_log_mass(model, open[, gated, drop = FALSE]))
  keep <- if (!conditional || !length(opens)) rep(TRUE, nrow(open)) else rowSums(open[, opens, drop = FALSE]) > 0
  keep <- keep & probability > 0
  if (!any(keep)) .model_stop("The contrast has no eligible prior population.")
  open <- open[keep, , drop = FALSE]
  probability <- probability[keep] / sum(probability[keep])
  list(weights = weights, groups = groups, open = open, probability = probability)
}

# The support of the continuous part of a contrast, or with 'at' the connected
# part of it around a point. With 'effects', the weights are those of the
# effects of the coefficients, as in bt_effect_probability().
# MODEL AND ESTIMAND: ask the maintainer before changing them, and record the decision in
# BayesToolsVerse (.agents/decisions/). The computation may change if it still returns the
# same quantities.
#' Connected support of a continuous contrast
#'
#' Supplies reflection limits for density estimates of coefficients or effects.
#'
#' @section Model and estimand of continuous support:
#' For the selected prior of \eqn{T=w^\top X}, or its counterpart with
#' multipliers, take the closed support of the continuous part. With `at`,
#' return the connected interval containing that point.
#'
#' @section Derivation:
#' 1. In each eligible state of `.linear_states()`, expand mixtures. For
#'    independent coordinates with bounds \eqn{[l_j,u_j]}, add intervals
#'    to the joint bounds from `.structured_limits()`.
#'    \deqn{[L,U]=[L_0,U_0]+\sum_j [\min(w_j l_j,w_j u_j),\max(w_j l_j,w_j u_j)]}
#'    `.linear_limits()` skips zero weights. `.sum_ends()` treats near cancellation
#'    within \eqn{10^{-12}} times the added term as zero.
#' 2. For `effects`, `.effect_parts()` gives weights \eqn{a+sb} and shift
#'    \eqn{sd} at multiplier \eqn{s}. For each fixed realization the sum
#'    is affine in \eqn{s}, so extrema occur at its bounds. Include the
#'    projection of zero onto that range and use slope signs for infinite ends.
#' 3. `.connected_support()` discards singleton intervals, sorts on lower ends
#'    and merges intervals that meet within \eqn{10^{-12}} times the largest
#'    absolute finite end. Select with `bt_on_bounds()` or require one interval.
#'
#' @section What must not change:
#' An isolated point cannot widen the range used for smoothing.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' * `tests/testthat/test-term-identity.R`
#' * `tests/testthat/test-structured-laws.R`
#' * `tests/testthat/test-ordinates.R`
#'
#' @param model Compiled model.
#' @param weights Named contrast weights.
#' @param conditional Restrict to inclusion.
#' @param event Optional group names.
#' @param at Optional point to locate.
#' @param effects Use the multiplied coefficients.
#' @return Lower and upper ends.
#' @name bt_continuous_support
#' @noRd
NULL

#' @rdname bt_project
#' @order 3
bt_continuous_support <- function(model, weights, conditional = FALSE, event = NULL, at = NULL, effects = FALSE) {
  if (effects) {
    effect <- .effect_parts(model, weights, conditional, event)
    if (isTRUE(effect$constant)) .model_stop("There is no continuous component.")
    weights <- effect$weights
    conditional <- effect$conditional
  }
  if (!effects || is.null(effect$source)) {
    limits <- .linear_limits(model, .linear_states(model, weights, conditional, event))
  } else {
    whole <- effect$parts[1L, ] + effect$probe * effect$parts[2L, ]
    states <- if (length(whole)) .linear_states(model, whole, conditional, event)
    ends <- function(weights, shift) .sum_ends(if (length(whole)) .linear_limits(model, states, weights) else matrix(0, 1L, 2L), shift)
    # Every end is an extreme of linear functions of the multiplier, and thus
    # at one of its bounds. Without a bound, only the sign of a slope matters.
    scales <- c(effect$law$lower, effect$law$upper)
    limits <- lapply(unique(c(scales, min(max(0, scales[1L]), scales[2L]))), function(scale) {
      if (is.finite(scale)) return(ends(.sum_ends(effect$parts[1L, ], scale * effect$parts[2L, ]), scale * effect$direct))
      slope <- ends(sign(scale) * effect$parts[2L, ], sign(scale) * effect$direct)
      cbind(ifelse(slope[, 1L] < 0, -Inf, Inf), ifelse(slope[, 2L] > 0, Inf, -Inf))
    })
    limits <- cbind(do.call(pmin, lapply(limits, function(x) x[, 1L])), do.call(pmax, lapply(limits, function(x) x[, 2L])))
  }
  .connected_support(limits, at)
}

# The union of intervals, which must be one interval, or the part of it around a point
# See bt_continuous_support() for the model and derivation.
.connected_support <- function(limits, at = NULL) {
  limits <- limits[limits[, 1L] < limits[, 2L], , drop = FALSE]
  if (!nrow(limits)) .model_stop("There is no continuous component.")
  limits <- limits[order(limits[, 1L]), , drop = FALSE]
  # Intervals that meet can miss each other by rounding: 0.1 + 0.2 is not 0.3.
  least <- 1e-12 * max(0, abs(limits[is.finite(limits)]))
  part  <- cumsum(c(TRUE, limits[-1L, 1L] - cummax(limits[, 2L])[-nrow(limits)] > least))
  parts <- cbind(tapply(limits[, 1L], part, min), tapply(limits[, 2L], part, max))
  if (is.null(at)) {
    if (nrow(parts) > 1L) .model_stop("A single kernel cannot represent this disconnected continuous support.")
    return(as.vector(parts))
  }
  on <- bt_on_bounds(at, parts)
  parts <- parts[parts[, 1L] <= on & parts[, 2L] >= on, , drop = FALSE]
  if (!nrow(parts)) .model_stop("The point is outside of the continuous support.")
  # A rounded bound does not exclude the point.
  c(min(parts[1L, 1L], at), max(parts[1L, 2L], at))
}

# Terms that cancel can leave a rounding error: 3 * 0.1 - 0.3 is not 0.
# See bt_continuous_support() for the model and derivation.
.sum_ends <- function(x, y) {
  sum <- x + y
  sum[is.finite(sum) & abs(sum) <= 1e-12 * abs(y)] <- 0
  sum
}

# The ends of every component of a contrast. Other weights of the same
# coefficients give the ends of a part of it.
# See bt_continuous_support() for the model and derivation.
.linear_limits <- function(model, parts, weights = parts$weights) {
  weights <- weights[names(parts$weights)]
  ordered <- .structured_limits(model, replace(parts, "weights", list(weights[weights != 0])))
  # A point separated from a continuous component cannot extend its
  # support. Expand only active laws after applying the inclusion event.
  ids <- setdiff(names(parts$weights), ordered$ids)
  intervals <- lapply(seq_len(nrow(parts$open)),function(row) {
    origin <- c(ordered$lower[row],ordered$upper[row])
    if (!length(ids)) return(matrix(origin,nrow=1L))
    active <- lapply(ids,function(id) {
      if (parts$open[row,parts$groups[[id]]]) model$priors[[id]] else model$nulls[[id]]
    })
    do.call(rbind,lapply(bt_components(active),function(case) {
      bounds <- origin
      for (j in seq_along(ids)) {
        id <- ids[j]
        if (weights[[id]] == 0) next
        law <- case$laws[[j]]
        support <- if (inherits(law,"structured_law")) model$structured$bounds[id,] else c(law$lower,law$upper)
        bounds <- .sum_ends(bounds, range(weights[[id]] * support))
      }
      bounds
    }))
  })
  do.call(rbind,intervals)
}

# MODEL AND ESTIMAND: ask the maintainer before changing them, and record the decision in
# BayesToolsVerse (.agents/decisions/). The computation may change if it still returns the
# same quantities.
#' Gaussian mixture prior of a contrast
#'
#' Builds the branch table used by `bt_test()`.
#'
#' @section Model and estimand of the Gaussian contrast prior:
#' Within gate state \eqn{g} and component choice \eqn{k}, take independent
#' \eqn{X_j\sim N(\mu_j,\sigma_j^2)}, allowing constants with zero variance.
#' The target is the law of \eqn{T=w^\top X} in the selected population.
#'
#' @section Derivation:
#' 1. `.linear_states()` gives \eqn{p_g}. Select each open or null law and
#'    multiply by the case probability \eqn{q_{k\mid g}} from `bt_components()`.
#' 2. Linearity gives `center` and independence removes the cross terms in `variance`.
#'    \deqn{T\sim\sum_{g,k}p_g q_{k\mid g}N\left(\sum_j w_j\mu_j,\sum_j w_j^2\sigma_j^2\right)}
#'    Each row reports the square root of its variance.
#'
#' @section What must not change:
#' Combine aliases before squaring weights. A zero SD denotes an atom.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' * `tests/testthat/test-component-law.R`
#' * `tests/testthat/test-projection.R`
#' * `tests/testthat/test-term-identity.R`
#'
#' @param model Compiled model.
#' @param weights Named contrast weights.
#' @param conditional Restrict to inclusion.
#' @param event Optional group names.
#' @return One probability, mean and SD per branch.
#' @name bt_linear_law
#' @noRd
NULL

#' @rdname bt_project
#' @order 2
bt_linear_law <- function(model, weights, conditional = TRUE, event = NULL) {
  parts <- .linear_states(model, weights, conditional, event)
  weights <- parts$weights
  groups <- parts$groups
  open <- parts$open
  probability <- parts$probability
  pieces <- lapply(seq_len(nrow(open)),function(row) {
    laws <- lapply(names(weights),function(id) {
      if (open[row,groups[[id]]]) model$priors[[id]] else model$nulls[[id]]
    })
    do.call(rbind,lapply(bt_components(laws),function(case) {
      locs <- numeric(length(weights))
      variance <- 0
      for (j in seq_along(weights)) {
        law <- case$laws[[j]]
        p <- law$parameters
        if (law$distribution=="point") {
          locs[j] <- p$location
        } else if (law$distribution=="normal" && law$lower == -Inf && law$upper == Inf) {
          locs[j] <- p$mean
          variance <- variance + (weights[[j]]*p$sd)^2
        } else {
          .model_stop("This linear law requires point or untruncated Normal coefficients.",
                      "BayesTools_linear_target_unavailable")
        }
      }
      center <- .exact_dot_vec(weights, locs)
      c(probability=probability[row]*case$probability,mean=center,sd=sqrt(variance))
    }))
  })
  as.data.frame(do.call(rbind,pieces))
}

# MODEL AND ESTIMAND: ask the maintainer before changing them, and record the decision in
# BayesToolsVerse (.agents/decisions/). The computation may change if it still returns the
# same quantities.
#' Point and directional tests of Gaussian contrasts
#'
#' Compares the contrast prior with the corresponding fitted draws.
#'
#' @section Model and estimand of contrast evidence:
#' Under the encompassing model with likelihood \eqn{p(y\mid X,g)} use
#' the same inclusion event for the prior and posterior of \eqn{T=w^\top X}.
#' For equality the alternative is the encompassing model and the null fixes
#' \eqn{T=t} with its conditional nuisance prior. For a strict region
#' \eqn{A} the alternative is the restriction to \eqn{A} and the null to
#' its complement. Return the log marginal likelihood ratio for the alternative.
#'
#' @section Derivation:
#' 1. Obtain the mixture from `bt_linear_law()` and paired values `x` from `bt_project()`.
#' 2. At equality, Bayes' rule as in `bt_density_ratio()` gives
#'    \deqn{\log BF_{10}=\log\sum_k p_k\varphi_{s_k}(t-m_k)-\log\widehat f_{T\mid y}(t).}
#'    Here \eqn{\varphi_s} is the centered normal density with SD \eqn{s}.
#'    `bt_draws_log_density()` estimates the second term.
#' 3. For a region use the matching normal tail or point indicator per branch.
#'    Their weighted sum is `prior` and the observed fraction is `posterior`.
#'    Dividing the probability updates of the two regions gives
#'    \deqn{\log BF_{10}=\operatorname{logit}P(A\mid y)-\operatorname{logit}P(A).}
#'
#' @section What must not change:
#' Equality needs an atom-free law. A strict region excludes boundary atoms.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' * `tests/testthat/test-projection.R`
#'
#' @param fit Fitted model.
#' @param weights Named contrast weights.
#' @param relation Equality or strict direction.
#' @param threshold Value to test.
#' @param conditional Restrict to inclusion.
#' @param event Optional group names.
#' @return Log evidence, paired heights or probabilities and population metadata.
#' @name bt_test
#' @noRd
NULL

#' @rdname bt_project
#' @order 4
bt_test <- function(fit, weights, relation, threshold = 0, conditional = TRUE, event = NULL) {
  .require_fit(fit)
  if (!relation %in% c("=", ">", "<") || !is.numeric(threshold) ||
      length(threshold) != 1L || !is.finite(threshold)) .model_stop("Invalid linear test.")
  law <- bt_linear_law(fit$model, weights, conditional, event)
  projection <- bt_project(fit, matrix(weights, nrow = 1L, dimnames = list(NULL, names(weights))),
                           conditional = conditional, event = event)
  x <- as.numeric(projection$values)
  if (relation == "=") {
    if (any(law$sd == 0)) {
      .model_stop("A point-null density comparison requires an atom-free contrast. Resolve its inclusion first.",
                  "BayesTools_linear_target_unavailable")
    }
    if (!isTRUE(stats::sd(x) > 0)) .model_stop("Constant draws cannot estimate a continuous density.")
    prior <- sum(law$probability * stats::dnorm(threshold, law$mean, law$sd))
    posterior <- exp(bt_draws_log_density(x, threshold))
    if (min(prior, posterior) <= 0) .model_stop("Insufficient density at the requested null.")
    log_bf <- log(prior) - log(posterior)
  } else {
    in_region <- if (relation == ">") function(x) x > threshold else function(x) x < threshold
    probability <- as.numeric(in_region(law$mean))
    continuous <- law$sd > 0
    probability[continuous] <- stats::pnorm(threshold, law$mean[continuous], law$sd[continuous],
                                            lower.tail = relation == "<")
    prior <- sum(law$probability * probability)
    posterior <- mean(in_region(x))
    if (any(c(prior, posterior) %in% c(0, 1))) .model_stop("Both regions need prior and posterior support.")
    log_bf <- stats::qlogis(posterior) - stats::qlogis(prior)
  }
  list(log_bf = log_bf, prior = prior, posterior = posterior, rows = projection$rows,
       event = projection$event, groups = if (is.null(event)) .linear_contributors(fit$model, weights) else .event_groups(fit$model, weights, event))
}

# Coefficients sharing a source describe one random variable. Combine
# their weights before classifying cancellation or propagating variance.
# See .linear_states() for the model and derivation.
.fold_aliases <- function(model, weights) {
  if (!length(model$aliases)) return(weights)
  vector <- is.null(dim(weights))
  if (vector) weights <- matrix(weights,nrow=1L,dimnames=list(NULL,names(weights)))
  for (key in intersect(colnames(weights), names(model$aliases))) {
    owner <- model$aliases[[key]]
    if (owner %in% colnames(weights)) {
      weights[,owner] <- weights[,owner] + weights[,key]
      weights[,key] <- 0
    } else colnames(weights)[match(key,colnames(weights))] <- owner
  }
  if (!all(is.finite(weights))) .model_stop("The combined weight cannot be represented.")
  if (vector) setNames(as.numeric(weights),colnames(weights)) else weights
}

# The groups that open a contrast: the contributing ones, or those of 'event'.
# An ungated constant does not open anything. Without a group, every model counts.
# See .linear_states() for the model and derivation.
.event_groups <- function(model, weights, event = NULL) {
  if (is.null(event)) return(.linear_contributors(model, .fold_aliases(model, weights)))
  if (!is.character(event) || !length(event) || anyNA(event)) .model_stop("Unknown inclusion event.")
  shared <- event %in% names(model$aliases)
  event[shared] <- vapply(model$aliases[event[shared]], function(id) unname(model$groups[[id]]), "")
  if (!all(event %in% c(model$groups, names(model$inclusion)))) .model_stop("Unknown inclusion event.")
  own <- setdiff(names(model$groups)[model$groups %in% event], names(model$aliases))
  unique(event[event %in% c(names(model$gates), .linear_contributors(model, setNames(rep(1, length(own)), own)))])
}
