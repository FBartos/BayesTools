selection_model <- function(estimate_random_effects = "integrate", other_random_effects = "condition",
                            known_sampling_variance = "integrate", weight_rule = "product", group = NULL) {
  if (!identical(estimate_random_effects, "integrate") || !identical(other_random_effects, "condition") ||
      !identical(known_sampling_variance, "integrate") || !identical(weight_rule, "product") ||
      !is.null(group)) .model_stop("The current selection model supports independent marginal estimates only.")
  structure(list(estimate_random_effects = estimate_random_effects, other_random_effects = other_random_effects,
                 known_sampling_variance = known_sampling_variance, weight_rule = weight_rule,
                 group = group), class = "bt_selection")
}
