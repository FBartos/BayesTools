# Capture the column name, not its contents or its calling environment.
#' Declare the publication event and its population
#'
#' Specify which sources of variation to integrate in the selection
#' normalizer and how to combine publication weights. The fitting package
#' binds the declaration to the data.
#'
#' @param estimate_random_effects Use `"integrate"` or `"condition"` for
#'   random effects with a distinct group per estimate.
#' @param other_random_effects Use `"integrate"` or `"condition"` for the
#'   remaining random effects.
#' @param known_sampling_variance Use `"integrate"` for the full known
#'   sampling covariance or `"condition"` for the complete sampling error.
#' @param weight_rule Use `"product"` to multiply eligible weights or `"best"`
#'   to use the weight at the smallest eligible p-value in each group.
#' @param group Publication column for the best rule, as a bare name or one
#'   literal string. The product rule ignores the stored column.
#'
#' @details
#' Integrated sources contribute covariance to the selection normalizer.
#' Conditioned sources contribute a realized shift. The publication groups
#' define how to combine outcomes for selection. They do not determine
#' which outcomes are correlated. The three source choices are separate.
#' Conditioning retains the unknown realization in the normalizer.
#' Integrating averages over that source. This choice is separate from
#' how a sampler represents latent variables.
#'
#' Known sampling variance refers to the entire sampling error vector,
#' including dependence between estimates. Conditioning on that vector
#' leaves no independent part of it to integrate. Under the product rule
#' the product is the same under any partition into publication groups.
#' A singleton publication group can still be correlated with other groups.
#' When all sources of variation are conditioned on, the candidate result
#' is fixed and any positive selection weight cancels in normalization.
#' Zero acceptance probability leaves the selected law undefined.
#'
#' A bare symbol names the column exactly as written in the call to
#' `selection_model()`. Inside a wrapper this can be the wrapper's argument
#' name. To supply a column name stored in a variable, pass its value
#' through `do.call()`.
#'
#' @returns A `bt_selection` list containing the four choices and a character
#' column name or `NULL`.
#'
#' @examples
#' model <- selection_model(
#'   estimate_random_effects = "integrate",
#'   other_random_effects = "condition",
#'   known_sampling_variance = "integrate",
#'   weight_rule = "best",
#'   group = paper_id
#' )
#' model$group
#' column_name <- "publication"
#' do.call(selection_model, list(weight_rule = "best", group = column_name))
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
