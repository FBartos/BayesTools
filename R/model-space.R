# Inclusion of the gates of a fitted model and the models that its draws
# visited.
#
# Some gates have an effect only in the presence of others, as that of the
# correlation of two random effects. 'effective' names such gates, with functions
# of the matrix of states of all gates that return whether the gate has an effect in
# each row. They depend on gates without such a function and on earlier ones.
# States that differ only in a gate without effect are one model.

# See .model_space() for the model and derivation.
bt_model_space <- function(fit, effective = list()) {
  .require_fit(fit)
  gates <- names(fit$model$gates)
  if (!length(gates)) .model_stop("The model has no gates.")
  joint <- unlist(lapply(.gate_priors(fit$model), `[[`, "gates"))
  if (!is.list(effective) || (length(effective) && (!.valid_ids(names(effective)) || !all(names(effective) %in% setdiff(gates, joint)))) ||
      !all(vapply(effective, is.function, NA))) {
    .model_stop("Name functions by gates with a prior of their own.")
  }
  .model_space(fit$model, fit$events[, gates, drop = FALSE], effective)
}

# MODEL AND ESTIMAND: ask the maintainer before changing them, and record the decision in
# BayesToolsVerse (.agents/decisions/). The computation may change if it still returns the
# same quantities.
#' Gate inclusion and posterior model frequencies
#'
#' Summarizes effective states for `bt_model_space()`.
#'
#' @section Model and estimand of inclusion odds and model mass:
#' Given observations \eqn{y} and posterior gate draws, collapse terms under
#' a closed total. For a gate with an applicability rule \eqn{U_j}, define
#' inclusion among models with \eqn{U_j=1}. The target for a gate or model
#' event \eqn{A} is its prior and posterior probability and
#' \deqn{\mathrm{BF}_{A:\bar A}=\frac{P(A\mid y,U)/P(\bar A\mid y,U)}{P(A\mid U)/P(\bar A\mid U)},}
#' where \eqn{U} is applicability for that gate and the entire space for a
#' model or ordinary gate. Models identify states differing solely in
#' inapplicable switches.
#'
#' @section Derivation:
#' 1. `.effective_states()` computes `used` in dependency order and sets
#'    unused switches to false. For an independent gate `prior_prob` is
#'    its declared probability. This equals the conditional probability
#'    when \eqn{P(U_j=1)>0} by independence. Otherwise the conditional
#'    probability is undefined. Joint gates use `bt_gate_inclusion()`.
#' 2. Count each effective bit string. Its prior is the product of joint
#'    pattern probabilities and the Bernoulli masses of applicable independent
#'    gates. Each idle switch sums to \eqn{p+(1-p)=1}.
#' 3. Divide event counts by eligible draw counts \eqn{N} (`size`), using all
#'    rows for models. For `against`, bound posterior odds to
#'    \eqn{[1/(N-1),N-1]}. Return missing for \eqn{N<2} or a degenerate prior.
#'    A gate with no eligible draws has missing posterior probability.
#' 4. Without rules, multiply joint configuration counts by two for each
#'    free independent switch. With rules, `.count_models()` enumerates
#'    possible base states and forks only applicable switches. It returns
#'    missing above sixteen base gates or \eqn{2^{16}} intermediate states.
#'
#' @section What must not change:
#' Use eligible draws for gate odds but all draws for model odds. The
#' number of possible models includes those with no visits.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' * `tests/testthat/test-gate-prior.R`
#'
#' @param model,states Compiled model and posterior gate rows.
#' @param effective Ordered applicability functions.
#' @return Effective draws, gate summaries, visited models and support size.
#' @noRd
.model_space <- function(model, states, effective = list()) {
  gates <- colnames(states)
  joints <- .gate_priors(model)
  prior <- model$inclusion[gates]
  for (joint in joints) {
    # A closed total closes the other gates of its prior.
    if (!is.null(joint$total)) states[!states[, joint$total], joint$terms] <- FALSE
    prior[joint$gates] <- bt_gate_inclusion(joint)[joint$gates]
  }
  own <- names(effective)
  states <- .effective_states(states, effective)
  used <- attr(states, "used")
  attr(states, "used") <- NULL
  counts <- colMeans(states)
  for (gate in own) {
    # the probabilities where the gate has an effect
    counts[gate] <- if (any(used[, gate])) mean(states[used[, gate], gate]) else NA_real_
  }
  n <- nrow(states)
  # Draws that all agree bound the odds by their number. There is nothing to
  # compare when the prior excludes or requires a gate.
  against <- function(post, prior, size = n) {
    ifelse(prior > 0 & prior < 1 & size > 1L, pmin(pmax(post / (1 - post), 1 / (size - 1)), size - 1) / (prior / (1 - prior)), NA_real_)
  }
  size <- stats::setNames(rep(n, length(gates)), gates)
  size[own] <- colSums(used)

  key <- do.call(paste0, lapply(seq_along(gates), function(j) states[, j] + 0L))
  count <- table(key)
  count <- count[order(-count, names(count))]
  included <- states[match(names(count), key), , drop = FALSE]
  alone <- setdiff(gates, unlist(lapply(joints, `[[`, "gates")))
  probability <- Reduce(`*`, lapply(joints, bt_gate_probability, included), rep(1, nrow(included)))
  idle <- matrix(FALSE, nrow(included), length(gates), dimnames = list(NULL, gates))
  idle[, own] <- !attr(.effective_states(included, effective), "used")
  for (gate in alone) probability <- probability * ifelse(idle[, gate], 1, ifelse(included[, gate], prior[[gate]], 1 - prior[[gate]]))
  share <- as.numeric(count) / n
  list(states = states,
       gates = data.frame(gate = gates, prior_prob = unname(prior), post_prob = unname(counts), n_draws = unname(size),
                          inclusion_BF = unname(against(counts, prior, size))),
       included = included,
       models = data.frame(prior_prob = probability, post_prob = share, inclusion_BF = against(share, probability)),
       n_models = if (length(own)) .count_models(model, gates, joints, effective) else
         2^length(alone) * prod(vapply(joints, `[[`, 0, "configurations")))
}

# The states with the gates in 'effective' closed where they have no effect. A
# function sees the states that those before it leave, and no gate from its own on.
# See .model_space() for the model and derivation.
.effective_states <- function(states, effective) {
  own <- names(effective)
  used <- matrix(FALSE, nrow(states), length(own), dimnames = list(NULL, own))
  for (gate in own) {
    use <- function(states) {
      out <- effective[[gate]](states)
      if (!is.logical(out) || length(out) != nrow(states) || anyNA(out)) .model_stop("Return TRUE or FALSE for every state of the gates.")
      as.vector(out)
    }
    before <- states
    before[, own[match(gate, own):length(own)]] <- FALSE
    open <- use(before)
    if (!identical(open, use(states))) {
      .model_stop("The functions of 'effective' can depend only on gates without such a function or on earlier ones.")
    }
    used[, gate] <- open
    states[!open, gate] <- FALSE
  }
  structure(states, used = used)
}

# The number of models with gates that have an effect only in some of them,
# missing for more than sixteen other gates or 65536 models without the last gate
# See .model_space() for the model and derivation.
.count_models <- function(model, gates, joints, effective) {
  own <- names(effective)
  others <- setdiff(gates, own)
  if (length(others) > 16L) return(NA_real_)
  states <- matrix(.gate_bits(seq_len(2^length(others)) - 1, length(others)), 2^length(others), length(others), dimnames = list(NULL, others))
  possible <- rep(TRUE, nrow(states))
  for (joint in joints) {
    if (!is.null(joint$total)) possible <- possible & (states[, joint$total] | rowSums(states[, joint$terms, drop = FALSE]) == 0)
    possible <- possible & bt_gate_probability(joint, states) > 0
  }
  for (gate in setdiff(others, unlist(lapply(joints, `[[`, "gates")))) {
    inclusion <- model$inclusion[[gate]]
    if (inclusion == 0 || inclusion == 1) possible <- possible & states[, gate] == inclusion
  }
  complete <- matrix(FALSE, sum(possible), length(gates), dimnames = list(NULL, gates))
  complete[, others] <- states[possible, ]
  for (gate in own) {
    open <- complete
    open[, gate] <- rep(TRUE, nrow(open))
    use <- attr(.effective_states(open, effective[seq_len(match(gate, own))]), "used")[, gate]
    if (gate == own[length(own)]) return(as.numeric(nrow(complete)) + sum(use))
    complete <- rbind(complete, open[use, , drop = FALSE])
    if (nrow(complete) > 2^16) return(NA_real_)
  }
}
