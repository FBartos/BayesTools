# Inclusion of the gates of a fitted model and the models that its draws
# visited.
#
# Some gates have an effect only in the presence of others, as that of the
# correlation of two random effects. 'effective' names such gates, with functions
# of the matrix of states of all gates that return whether the gate has an effect in
# each row. They depend on gates without such a function and on earlier ones.
# States that differ only in a gate without effect are one model.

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

.model_space <- function(model, states, effective = list()) {
  gates <- colnames(states)
  joints <- .gate_priors(model)
  prior <- model$inclusion[gates]
  for (joint in joints) {
    # A closed total closes the other gates of its prior.
    if (!is.null(joint$total)) states[!states[, joint$total], joint$terms] <- FALSE
    prior[joint$gates] <- bt_gate_inclusion(joint)[joint$gates]
  }
  active <- function(states) {
    vapply(effective, function(own) {
      out <- own(states)
      if (!is.logical(out) || length(out) != nrow(states) || anyNA(out)) .model_stop("Return TRUE or FALSE for every state of the gates.")
      out
    }, logical(nrow(states)))
  }
  own <- names(effective)
  used <- matrix(active(states), nrow(states), dimnames = list(NULL, own))
  counts <- colMeans(states)
  for (gate in own) {
    # the probabilities where the gate has an effect
    counts[gate] <- if (any(used[, gate])) mean(states[used[, gate], gate]) else NA_real_
    states[!used[, gate], gate] <- FALSE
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
  idle[, own] <- !active(included)
  for (gate in alone) probability <- probability * ifelse(idle[, gate], 1, ifelse(included[, gate], prior[[gate]], 1 - prior[[gate]]))
  share <- as.numeric(count) / n
  list(states = states,
       gates = data.frame(gate = gates, prior_prob = unname(prior), post_prob = unname(counts),
                          inclusion_BF = unname(against(counts, prior, size))),
       included = included,
       models = data.frame(prior_prob = probability, post_prob = share, inclusion_BF = against(share, probability)),
       n_models = if (length(own)) .count_models(model, gates, joints, own, active) else
         2^length(alone) * prod(vapply(joints, `[[`, 0, "configurations")))
}

# The number of models with gates that have an effect only in some of them,
# missing for more than sixteen other gates
.count_models <- function(model, gates, joints, own, active) {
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
  counted <- active(complete)
  full <- complete
  full[, own] <- TRUE
  if (identical(counted, active(full))) return(sum(2^rowSums(matrix(counted, nrow(complete)))))
  # A function depends on earlier ones. Add their gates in this order.
  for (i in seq_along(own)) {
    use <- active(complete)[, i]
    full <- complete
    full[, own[i:length(own)]] <- TRUE
    if (!identical(use, active(full)[, i])) .model_stop("The functions of 'effective' can depend only on gates without such a function or on earlier ones.")
    open <- complete[use, , drop = FALSE]
    open[, own[i]] <- rep(TRUE, nrow(open))
    complete <- rbind(complete, open)
    if (nrow(complete) > 2^16) return(NA_real_)
  }
  nrow(complete)
}
