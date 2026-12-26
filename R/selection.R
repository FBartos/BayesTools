# Capture the column name, not its contents or its calling environment.
selection_model <- function(estimate_random_effects = "integrate", other_random_effects = "condition",
                            known_sampling_variance = "integrate", weight_rule = "product", group = NULL) {
  input <- substitute(group)
  key <- if (is.name(input)) as.character(input) else input
  if (!is.null(key) && (!is.character(key) || length(key) != 1L || is.na(key) || !nzchar(key))) {
    .model_stop("Use one publication column name for group.")
  }
  for (x in list(estimate_random_effects, other_random_effects, known_sampling_variance)) {
    if (!is.character(x) || length(x) != 1L || !x %in% c("condition","integrate")) {
      .model_stop("Select condition or integrate for each source of variation.")
    }
  }
  if (!is.character(weight_rule) || length(weight_rule) != 1L || !weight_rule %in% c("product","best")) {
    .model_stop("Select the product or best publication rule.")
  }
  # Later comparisons are exact, so names and other attributes of the supplied values must not be kept.
  structure(lapply(list(estimate_random_effects = estimate_random_effects, other_random_effects = other_random_effects,
                        known_sampling_variance = known_sampling_variance, weight_rule = weight_rule,
                        group = key), as.vector), class = "bt_selection")
}
