# Bind the declared independent dimensions before splitting chains.
# Domain packages can supply additional stochastic coordinates from
# the same fitted rows, for example local ratios of cumulative selection weights.
.bridge_error <- function(message) .model_stop(message, "bt_bridge_error")

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Free coordinates of a fitted model
#'
#' Bind the posterior rows and prior measures for one continuous model.
#'
#' @section Model and estimand of the bridge coordinates:
#' Let \eqn{x} contain one free variable per stochastic source and
#' \eqn{h(x)} the physical parameters. For auxiliaries \eqn{v} marginalized
#' by the caller, the joint density to integrate over \eqn{x} is
#' \deqn{f(x)=\prod_j\pi_j(x_j)\int L(y\mid h(x),v)F(y,x,v)\,\pi(v\mid x)\,dv.}
#' Here \eqn{L} is the observation likelihood and \eqn{F} the product of
#' replacement factors in `bt_regression()` (one if absent).
#'
#' @section Derivation:
#' 1. Take one column of `physical` per owner and retained auxiliary. Append
#'    `extra` on those same rows. For structured terms `.structured_bridge()`
#'    replaces dependent columns by their generating variables. Evaluate the
#'    likelihood at the reconstructed values without a second density for them.
#' 2. Integrating a point law gives \eqn{\int g(t)\,d\delta_c(t)=g(c)}.
#'    Move its value to `constants` and omit its column from `block`.
#' 3. For beta log odds \eqn{x=\log(u/(1-u))}, the derivative
#'    \eqn{du/dx=u(1-u)} turns the beta law into
#'    \eqn{u^a(1-u)^b/B(a,b)}. Use the saved log odds with infinite bounds.
#'    `.bridge_log_target()` scores these separately from `groups`, which
#'    collect identical laws while retaining every independent factor.
#'
#' @section What must not change:
#' Omit both draws and prior factors of `integrated_auxiliary`. The callback
#' supplies their full integral. Restore aliases from their owners.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-bridge.R` and `tests/testthat/test-structured-bridge.R`
#' @noRd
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
# See `bt_bridge()` for the constants tracked by `.mark_improper()`.
.improper_priors <- function(model, extra = list()) {
  laws <- Filter(function(law) inherits(law, "bt_law") && .law_improper(law),
                 c(model$priors[setdiff(names(model$priors), names(model$aliases))], model$auxiliary, extra))
  if (length(laws)) vapply(laws[order(names(laws))], `[[`, "", "distribution") else NULL
}
.mark_improper <- function(result, fit, extra) {
  improper <- .improper_priors(fit$model, extra)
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

# See `.bridge_estimate()` for how repetition diagnostics are combined.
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

# See `.bridge_estimate()` for the training and evaluation samples.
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

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Evidence of a declared model
#'
#' Combine the joint likelihood with each declared prior once.
#'
#' @section Model and estimand of fitted-model evidence:
#' For state mass \eqn{p_m}, retained sources \eqn{x}, marginalized
#' auxiliaries \eqn{v} and observation likelihood \eqn{L_m}, estimate
#' \deqn{\log Z=\log\sum_m p_m\int I_m(x)\prod_j\pi_{mj}(x_j)\,dx.}
#' The score includes the product \eqn{F_m} of any replacement factors.
#' \deqn{I_m(x)=\int L_m(y\mid x,v)F_m(y,x,v)\pi_m(v\mid x)\,dv.}
#' For proper normalized laws and \eqn{F_m=1}, this is log marginal
#' likelihood. An improper law with kernel \eqn{k_j} stands for
#' \eqn{C_j k_j}. The reported value uses \eqn{C_j=1} and has an
#' unknown additive constant \eqn{\sum_j\log C_j} on the log scale.
#'
#' @section Derivation:
#' 1. A replacement declared in `improper` has kernel \eqn{k_j F_j}
#'    in the sampling program. The bridge still assigns \eqn{k_j}.
#'    Return \eqn{\log I_m(x)} from `log_likelihood`. Only factors
#'    independent of \eqn{v} can leave the integral. Keep constants too.
#' 2. Without gates, scalar mixtures or `discrete`, `.bridge_binding()`
#'    supplies the plan for `.bridge_estimate()`. Otherwise use
#'    `.bridge_product_estimate()` even for one declared state.
#' 3. Multiply the raw gate mass, selected mixture probabilities and domain
#'    mass to get \eqn{p_m}. Sum fully enumerated point models exactly.
#'    Otherwise include the state prior-to-proposal mass ratio in the
#'    scores of both bridge samples.
#' 4. `.mark_improper()` records the sorted IDs and laws of improper prior
#'    owners, auxiliaries and `extra` coordinates from `.improper_priors()`
#'    for `.evidence_rows()`.
#'
#' @section What must not change:
#' The unknown constants cancel only for shared improper measures in the
#' same units. Names alone cannot establish that the units or factors agree.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-jeffreys.R`, `tests/testthat/test-product-space-bridge.R`
#' and `tests/testthat/test-maths-regression.R`
#' @name bt_bridge
#' @noRd
NULL
#' Estimate marginal likelihood from a fitted source and a joint likelihood
#'
#' Combine the model's priors on its physical coordinates with the joint
#' log likelihood from JAGS or a supplied function. Estimate evidence by
#' bridge sampling for a single model or across discrete model states.
#' Evaluate a fully fixed model exactly.
#'
#' @param fit A current [bt_fit()] result, either a single model or a product-space model with inclusion gates or scalar mixtures.
#' @param log_likelihood A function of a named vector in the declared
#'   parameterization, followed by any supplied arguments. Return the natural
#'   log of the joint observation likelihood including normalizing constants.
#'   Omit the base priors of retained coordinates. For a replacement in
#'   `bt_regression(improper = ...)`, include its additional factor once,
#'   even if constant. Replacements, additional coordinates, `discrete` and
#'   integrated auxiliaries require an explicit callback. Otherwise the
#'   default evaluates the fitted JAGS likelihood.
#' @param ... Additional arguments passed to `log_likelihood`.
#' @param method Use `"normal"` or `"warp3"`.
#' @param repetitions Number of independent proposal sets.
#' @param maxiter Maximum iterations per bridge.
#' @param cores Number of workers for posterior and proposal evaluations. The default is one.
#' @param silent Suppress progress output.
#' @param seed Optional nonnegative integer for the proposal generator.
#'   A seeded call restores the caller's RNG state even if the callback fails.
#' @param extra Optional function of the full fitted draw matrix. For domain
#'   models with additional stochastic coordinates, return a list containing
#'   `values`, an aligned numeric matrix, and `laws`, a named list
#'   of independent scalar priors in column order. For an untruncated beta
#'   law, name any columns that already contain logits in a character vector
#'   `logits`. The callback still receives probabilities. The beta
#'   density and the change of variables are evaluated together on the logit
#'   scale, without dividing rounded cumulative weights. Improper laws
#'   supplied here enter the prior comparison check of [bf()].
#' @param integrated_auxiliary Distinct IDs of declared auxiliary variables
#'   integrated out in the supplied likelihood. Integrate the likelihood
#'   and any dependent replacement factors together against the auxiliary
#'   prior before taking the log. The bridge omits these draws and densities.
#' @param discrete Optional list describing domain-level discrete model states for
#'   product-space bridge sampling: `state` (per-draw state labels),
#'   `log_prior` (named normalized log prior probabilities), and optional
#'   `extra(state_key, rows, physical)` returning per-state extra coordinates.
#'   Use finite log probabilities. The builder receives the domain label,
#'   row indices and full fitted matrix. Return `NULL` or a list with
#'   `values` and `laws` as for `extra`, aligned to those indices, and
#'   optionally `logits` and named finite `constants`. All states need
#'   the same improper laws. Do not supply both coordinate builders.
#' @param state_log_evidence Optional function `function(descriptor)` returning
#'   an exact log marginal likelihood for an unvisited positive-dimensional discrete
#'   state (or `NA_real_` when unavailable) so the completeness audit can certify
#'   whether unvisited states carry negligible posterior mass.
#'   The descriptor contains `key`, `gate_on`, `mix_choice`, `domain_key`
#'   and `log_prior`. Exclude the state prior probability from the return
#'   value. The audit adds it separately.
#'
#' @details
#' For an untruncated beta coordinate with either shape below one half,
#' the model samples and monitors the logit directly, also on the
#' corresponding side of a gate. The reported probability can round to
#' one without losing its logit. Sparse beta components inside scalar
#' mixtures lack these monitors and cannot be bridged. Ordered simplex
#' coordinates use the log odds of successive fractions of the remaining
#' allocation, using monitored logits for sparse allocations.
#' For a custom likelihood that depends on a tail smaller than floating
#' point resolution, expose the logit as a coordinate of `bt_bridge_draws`
#' and evaluate the tail on its log scale.
#'
#' For a sampled bridge and for every product space, including exact sums,
#' supply equal-length chains with at least four draws each. The first `round(n / 2)` draws of each chain of length `n`
#' train the proposal. The remaining draws
#' supply posterior evaluations. Real coordinates are unchanged. Half-bounded
#' coordinates use the logarithm of their distance from the finite endpoint,
#' and finite intervals use log odds. The absolute Jacobian enters the joint
#' density. The normal method fits a multivariate Gaussian in this space.
#' Warp-III averages the transformed density at opposite whitened coordinates
#' before comparing it to the standard Normal reference.
#'
#' Each repetition draws an independent proposal set against the same
#' held-out posterior draws and solves the bridge identity on the log scale.
#' The controller generates all proposal draws, so changing the number of
#' PSOCK workers preserves seeded results for deterministic callbacks.
#' Supply data explicitly via `...` or a serializable closure. Workers
#' do not inherit objects from the caller's global workspace. For vectorized
#' evaluation, set the callback's `"bt_batch"` attribute to a function
#' accepting a matrix with the same named columns, followed by the same
#' additional arguments. Return a vector of one log likelihood per row.
#'
#' Fitted coefficient identifiers are passed to the likelihood, even if
#' the JAGS variables have different names. Fixed values remain in the
#' parameter vector but are absent from the continuous bridge. Include
#' every stochastic dimension used by the likelihood in the model's priors
#' or auxiliary declarations, or supply an explicit additional binding.
#' Derived coordinates and undisclosed priors cannot be inferred from JAGS
#' syntax. `integrated_auxiliary` cannot remove model coefficients.
#' A supplied function is responsible for preserving the fitted
#' target and any coordinate mapping. In particular, do not multiply
#' predictive deletion scores to approximate a correlated joint density.
#'
#' For [prior_ordered()] models the bridge uses the total and
#' independent beta fractions of the remaining allocation, once per shared
#' simplex. For [prior_regularized()] it uses independent standard
#' Gaussian coefficients alongside the declared scales. The likelihood receives
#' the physical increments or regression coefficients in either case. Do not
#' supply the corresponding scale or allocation monitors through `extra`.
#'
#' @returns A list with `logml` (the median log evidence for repeated bridges),
#' `bridge` (a `bt_bridge_result` or `NULL` for an exact calculation),
#' `method`, `seed`, `integrated_auxiliary` and the fitted
#' `source` identifier. `success` indicates finite results.
#' For sampled bridges, `repetitions` reports one row per proposal set.
#' The same table appears in `bridge$diagnostics`, with one estimate,
#' iteration count, convergence flag, residual, overlap and precision record
#' per proposal set. Converged estimates report `mcse_logml` using a
#' chain-aware delta method with independent proposal uncertainty. This
#' estimate is conditional on the trained proposal. The posterior contribution
#' uses a monotone sequence of positive autocovariance pairs within each
#' chain, with independent-sample and between-chain variance checks. The
#' proposal contribution uses independent rows. The uncertainty estimate
#' excludes uncertainty in the fitted transformation. Warp-III uses the
#' same symmetrized score for both signs of a retained posterior draw.
#'
#' The pooled average of \eqn{4A(1-A)}, where \eqn{A=p/(p+q)} for the
#' normalized target and proposal in the whitened coordinates, estimates
#' their overlap. The effective crossover count equals half this estimate
#' times the number of held-out draws. The normal method reports the
#' approximate coefficient of variation `cv` and
#' `percentage` on the evidence scale.
#'
#' If the equation remains unresolved at `maxiter`, a finite result is
#' flagged with `converged = FALSE`, `iteration_limit_exceeded = TRUE`
#' and a `BayesTools_marglik_iteration_limit` warning. Top-level flags
#' `root_converged`, `overlap_adequate`, `sampling_adequate`, and
#' `usable_evidence` summarize whether each repetition converged, had adequate
#' target-proposal overlap, met Monte Carlo sampling adequacy, and produced usable
#' evidence for downstream comparisons. Product-space bridges additionally report `product_space`,
#' `n_states_declared`, `n_states_visited`, `n_states_covered`,
#' `state_exploration_adequate` and `coverage_rate`. For sampled bridges
#' coverage is the fraction of held-out draws in states with proposals.
#' `bridge$states` reports visited states and their training and held-out
#' counts, coverage, proposal weight and log prior. A continuous state with
#' `d` dimensions needs at least `max(d + 2, 4)` training draws and full
#' rank. Proposal weights are proportional to covered training counts.
#'
#' A sufficiently small all-point state space can be summed exactly.
#' The enumeration limit is 4096 for recognized all-point models and 256
#' otherwise. For enumerated unvisited states the combined omitted evidence
#' must be less than one millionth of the median estimate. Unresolved
#' or material omitted evidence or poor
#' between-state mixing trigger a `BayesTools_marglik_unexplored_states`
#' warning and mark `usable_evidence = FALSE`.
#' Fewer than one effective crossover between the two populations triggers a
#' `bt_bridge_overlap_error`. Non-finite repetition estimates raise
#' `BayesTools_marglik_repetition_failure`. A rank-deficient proposal
#' sample of a single model raises `BayesTools_marglik_rank_deficiency`. In a
#' product space a state with too few draws or a rank-deficient sample is left
#' out of the proposal and reported as not covered in `states`. The error is raised
#' only if no state remains.
#'
#' @examples
#' model <- bt_model("model { y ~ dnorm(mu, 1) }", list(y = 0.1),
#'                   list(mu = prior("normal", list(0, 1))))
#' \dontrun{
#' fit <- bt_fit(model, chains = 2L, sample = 500L, burnin = 100L,
#'               adapt = 100L, seed = 31L)
#' score <- function(theta, y) dnorm(y, theta[["mu"]], 1, log = TRUE)
#' bt_bridge(fit, score, y = 0.1, seed = 41L)$logml
#' }
bt_bridge <- function(fit, log_likelihood = NULL, ..., method = "normal", repetitions = 1L,
                      maxiter = 10000L, cores = 1L, silent = TRUE, seed = NULL, extra = NULL,
                      integrated_auxiliary = character(), discrete = NULL,
                      state_log_evidence = NULL) {
  .require_fit(fit)
  if (is.null(log_likelihood) && length(fit$model$improper)) {
    .bridge_error("Supply a log likelihood that includes the factor of the improper prior.")
  }
  # Improper laws of the extra coordinates. Discrete states that differ in them
  # would have arbitrary relative probabilities.
  added <- NULL
  watch <- function(build) {
    if (!is.function(build)) return(build)
    function(...) {
      out <- build(...)
      laws <- if (is.list(out) && is.list(out$laws)) out$laws else list()
      laws <- laws[vapply(laws, function(law) inherits(law, "bt_law") && .law_improper(law), NA)]
      if (is.null(added)) added <<- laws
      if (!isTRUE(all.equal(.improper_priors(list(), laws), .improper_priors(list(), added), tolerance = 1e-10))) {
        .model_stop("The discrete states have different improper priors of the extra coordinates. Use proper priors to compare them.",
                    c("BayesTools_improper_prior_mismatch", "BayesTools_prior_improper", "bt_bridge_error"))
      }
      out
    }
  }
  extra <- watch(extra)
  if (is.list(discrete)) discrete$extra <- watch(discrete$extra)
  product_space <- length(fit$model$gates) > 0L || length(fit$model$mixtures) > 0L || !is.null(discrete)
  if (product_space) {
    if (is.null(log_likelihood)) {
      if (!is.null(extra) || length(integrated_auxiliary) || !is.null(discrete)) {
        .bridge_error("An extra coordinate, discrete state, or integrated auxiliary requires an explicit log likelihood.")
      }
      log_likelihood <- .jags_physical_target(fit)
    }
    result <- .bridge_product_estimate(fit, log_likelihood, list(...), method, repetitions, maxiter, cores, silent, seed,
                                       extra, integrated_auxiliary, discrete, state_log_evidence)
    return(.mark_improper(result, fit, added))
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
  result <- .bridge_estimate(plan, bt_sample_info(fit$population)$chain, fit$source, log_likelihood, list(...), method,
                             repetitions, maxiter, cores, silent, seed, integrated_auxiliary)
  .mark_improper(result, fit, added)
}

# New backends supply one normalized joint target on their own independent
# coordinates. The same solver and uncertainty code serves all backends.
# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Evidence from external chains
#'
#' @section Model and estimand of external evidence:
#' For complete equally weighted draws from \eqn{p(x\mid y)=f(x)/Z}
#' on the open intervals `lower` to `upper`, estimate
#' \eqn{\log Z=\log\int f(x)\,dx}. The supplied `log_target` is
#' \eqn{\log f(x)}, including all priors and observation constants.
#'
#' @section Derivation:
#' If the original free coordinates are \eqn{\theta=g(x)} under a change
#' of variables, supply \eqn{\log p(y,g(x))+\log|\det Dg(x)|} and leave
#' prior blocks empty in `plan` so `.bridge_estimate()` adds only the
#' subsequent transformations.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-bridge-native.R` and `tests/testthat/test-maths-regression.R`
#' @name bt_bridge_draws
#' @noRd
NULL
#' Evidence and summaries for declared posterior populations
#'
#' Evaluate a full joint log density on complete scalar chains, combine model
#' probabilities and summarize a weighted posterior without resampling.
#'
#' @param draws A `bt_draws` or `bt_samples` object. Summaries also
#'   accept `bt_ensemble` and a numeric matrix with named columns, and
#'   `bt_quantiles` takes a matrix or a vector. Bridge input must consist of all rows of one
#'   equally weighted population with one column per independent continuous
#'   coordinate. Omit fixed and deterministic columns. Each draw must be
#'   finite and strictly inside its bounds. A projection must retain
#'   every row of one source, without conditioning or resampling.
#'   Chains must have equal lengths of at least four draws.
#' @param log_target Function of a named numeric vector. Return a scalar natural
#'   log joint density including likelihood constants, normalized priors and
#'   Jacobians for any transformations already applied to the supplied draws.
#'   The engine accounts for its own transformations from the specified bounds.
#'   An optional function attribute `bt_batch` receives a matrix with the
#'   same columns and returns a vector of row scores.
#' @param ... Additional arguments to the density function.
#' @param lower,upper Bounds in column order. Supply one per column or
#'   `NULL` for a wholly unbounded side.
#' @param method Either `"normal"` or `"warp3"`.
#' @param repetitions Number of independent proposal batches.
#' @param maxiter Maximum iterations of the log evidence solver.
#' @param cores Worker count. More than one requests independent socket workers
#'   and requires a serializable target.
#' @param silent Suppress progress messages.
#' @param seed Optional nonnegative integer seed for proposal sampling.
#' @param logml Numeric vector of log evidences in model order.
#' @param prior_weight Nonnegative prior masses in the same order.
#' @param status One of `"sampled"`, `"exact"`, `"failed"` or
#'   `"excluded"` per model. Failed and excluded models require zero prior
#'   weight. An unavailable positive-weight component raises `bt_missing_evidence`.
#' @param probs Distinct empirical quantile probabilities in `[0, 1]`.
#' @param chain Chain of each row. When supplied, the summary includes the
#'   statistics of \code{\link{bt_chain_stats}}, which need draws with equal weights.
#' @param tails Named orders below which the moments of a column exist, as from
#'   \code{\link{bt_tail_index}}, for parameters whose posterior keeps the tail of the
#'   prior. Moments that do not exist are `NA`, and the chains of a column without
#'   a variance (index at most two) are compared on the logarithmic
#'   scale. This requires positive draws for finite diagnostics. Both
#'   Monte Carlo errors are omitted for these columns. The mean is
#'   omitted for an index at most one.
#' @param na.rm Summarize each column over the draws that define it. Otherwise
#'   missing values are an error.
#'
#' @returns `bt_bridge_draws` returns the same evidence record as \code{\link{bt_bridge}}.
#' `bt_model_weights` returns posterior probabilities in input order,
#' proportional to prior mass times evidence. Any named model inputs
#' must use the same names in the same order.
#' `bt_summary` returns a data frame with `parameter`, `mean`, `sd`
#' and quantiles named by probability, such as `q0.5`. Those of a
#' matrix, the draws of one fit, agree with \code{\link[stats]{sd}} and
#' \code{\link[stats]{quantile}}. For a population they are the population SD and the
#' inverse of the empirical CDF, so that no quantile falls between a point mass
#' and a continuous part. `bt_quantiles` returns a matrix with one row per
#' column of the draws. It uses ordinary sample quantiles on the nonmissing
#' entries of each column. For a weighted population a positive mass at
#' infinity gives infinite mean
#' and undefined SD. Condition explicitly before summarizing a quantity
#' undefined in some components.
#'
#' @examples
#' x <- bt_draws(cbind(theta = c(1, 2, 4)), log_weights = log(c(2, 3, 5)))
#' bt_summary(x)
#' bt_model_weights(c(-3, -2), c(1, 1), c("sampled", "exact"))
#' @rdname bt_bridge_draws
#' @order 1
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

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Bridge integral in unconstrained coordinates
#'
#' Train a Gaussian proposal and estimate the normalizing constant on held-out draws.
#'
#' @section Model and estimand of the continuous bridge:
#' Let \eqn{f(x)} be the joint density assembled by `.bridge_log_target()`
#' from `target`, with respect to the free coordinates in `plan$block`.
#' Given posterior chains with density \eqn{f/Z}, estimate \eqn{\log Z}
#' where \eqn{Z=\int f(x)\,dx}. With no free coordinates,
#' `.bridge_integrand()` gives the exact log value.
#'
#' @section Derivation:
#' 1. `.bridge_split()` takes the first \eqn{\mathrm{round}(n/2)} rows of
#'    each length-\eqn{n} chain for `training` and reserves the rest as `held`.
#'    `.bridge_space()` fits the row map \eqn{z=\mu+wA} on training rows
#'    transformed by `.bridge_forward()`, with \eqn{A} the triangular
#'    factor times the diagonal matrix of column SDs.
#' 2. Write \eqn{x=T^{-1}(z)} and \eqn{S(z)=1/(1+e^{-z})}. The inverse
#'    derivative in absolute value is one on the real line, \eqn{e^z}
#'    for \eqn{x=a\pm e^z} at a single bound, and
#'    \eqn{(u-l)S(z)S(-z)} for \eqn{x=l+(u-l)S(z)} on a finite interval.
#'    The diagonal derivatives and affine determinant give
#'    \deqn{g(w)=f(T^{-1}(z))\,|\det A|\prod_j |dx_j/dz_j|,\qquad \int g(w)\,dw=Z.}
#' 3. Use \eqn{G=g} for the normal method. Warp-III uses
#'    \eqn{G(w)=[g(w)+g(-w)]/2}, also of integral \eqn{Z} by reflection.
#'    Its score is even, so either sign of each held-out draw suffices.
#'    For dimension \eqn{d}, `.bridge_scores()` returns
#'    \deqn{\log(G(w)/q(w))=\log G(w)+[d\log(2\pi)+ww^\top]/2,\qquad q=\mathrm{N}_d(0,I).}
#' 4. Generate as many independent `reference` rows from \eqn{q} as held-out
#'    rows. At the true \eqn{Z}, both expectations below integrate
#'    \eqn{Gq/(G+Zq)}. `.bridge_solve()` equates the two sample means.
#'    \deqn{E_q[G/(G+Zq)]=E_{G/Z}[Zq/(G+Zq)].}
#' 5. Reuse `posterior` and redraw `proposal` for each repetition. Return
#'    the median of `record$logml`. `.bridge_repetitions()` requires finite
#'    estimates and flags evidence for use only if all repetitions converge
#'    within budget and pass the sampling checks.
#'
#' @section What must not change:
#' Use the same transformation on both samples. Each saved beta logit
#' already includes its probability Jacobian in the prior score.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `maths/checks/bridge-identities.wl` and `tests/testthat/test-maths-regression.R`
#' @noRd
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
