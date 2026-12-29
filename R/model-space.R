# Inclusion of the gates of a fitted model and the models that its draws
# visited.

bt_model_space <- function(fit) {
  .require_fit(fit)
  gates <- names(fit$model$gates)
  if (!length(gates)) .model_stop("The model has no gates.")
  .model_space(fit$model, fit$events[, gates, drop = FALSE])
}

.model_space <- function(model, states) {
  gates <- colnames(states)
  joints <- .gate_priors(model)
  prior <- model$inclusion[gates]
  for (joint in joints) {
    # A closed total closes the other gates of its prior.
    if (!is.null(joint$total)) states[!states[, joint$total], joint$terms] <- FALSE
    prior[joint$gates] <- bt_gate_inclusion(joint)[joint$gates]
  }
  n <- nrow(states)
  # Draws that all agree bound the odds by their number. There is nothing to
  # compare when the prior excludes or requires a gate.
  against <- function(post, prior) {
    ifelse(prior > 0 & prior < 1 & n > 1L, pmin(pmax(post / (1 - post), 1 / (n - 1)), n - 1) / (prior / (1 - prior)), NA_real_)
  }
  post <- colMeans(states)

  key <- do.call(paste0, lapply(seq_along(gates), function(j) states[, j] + 0L))
  count <- table(key)
  count <- count[order(-count, names(count))]
  included <- states[match(names(count), key), , drop = FALSE]
  alone <- setdiff(gates, unlist(lapply(joints, `[[`, "gates")))
  probability <- Reduce(`*`, lapply(joints, bt_gate_probability, included), rep(1, nrow(included)))
  for (gate in alone) probability <- probability * ifelse(included[, gate], prior[[gate]], 1 - prior[[gate]])
  share <- as.numeric(count) / n
  list(states = states,
       gates = data.frame(gate = gates, prior_prob = unname(prior), post_prob = unname(post),
                          inclusion_BF = unname(against(post, prior))),
       included = included,
       models = data.frame(prior_prob = probability, post_prob = share, inclusion_BF = against(share, probability)),
       n_models = 2^length(alone) * prod(vapply(joints, `[[`, 0, "configurations")))
}
