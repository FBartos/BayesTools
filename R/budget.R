# Declarations independent of a design. The domain compiler binds each
# share and gate to a real term before creating any stochastic nodes.
.probability_law <- function(x, label, scalar = TRUE, open = FALSE) {
  if (scalar && .law_scalar(x) && x >= 0 && x <= 1) return(invisible(x))
  if (!inherits(x, "bt_law") || inherits(x, "structured_law")) {
    .law_error(paste("Invalid probability declaration for", label))
  }
  .law_context(x)
  if (x$lower < 0 || x$upper > 1 || (open && x$lower == 1)) {
    .law_error(paste("Invalid probability support for", label))
  }
  invisible(x)
}

# The prior inclusion probability of a gate. Each gate draws its own
# probability from a law, so that only the mean of the law matters.
bt_gate_mean <- function(probability) {
  .probability_law(probability, "probability")
  if (!inherits(probability, "bt_law")) return(probability)
  if (probability$distribution == "point") return(probability$lower)
  stats::integrate(function(p) bt_quantile(probability, p), 0, 1, rel.tol = 1e-8)$value
}

bt_gate <- function(law, probability = .5) {
  if (!inherits(law, c("bt_law", "bt_factor", "structured_law", "bt_lkj"))) {
    .law_error("Supply a scalar or structured prior for the active term.")
  }
  .require_proper(law, "the prior of a term that can be excluded")
  .probability_law(probability, "probability")
  structure(list(law = law, probability = probability), class = "bt_gate")
}

bt_r2 <- function(total = prior("beta", list(1,1)), concentration = 1,
                  share = prior("beta", list(1,1)), inclusion = NULL,
                  gate_action = c("remove", "redistribute"), total_inclusion = NULL, kernel = "exact", dilution = 0) {
  if (!.law_scalar(dilution) || dilution < 0) .law_error("Use finite nonnegative dilution.")
  gate_action <- match.arg(gate_action)
  .probability_law(total, "total", scalar = FALSE, open = TRUE)
  .probability_law(share, "share", scalar = FALSE)
  if (!is.numeric(concentration) || !is.null(dim(concentration)) || !length(concentration) ||
      any(!is.finite(concentration) | concentration <= 0) ||
      (is.null(names(concentration)) && length(concentration) != 1L) ||
      (!is.null(names(concentration)) && !.valid_ids(names(concentration)))) {
    .law_error("Supply one positive concentration or positive concentrations named by term.")
  }
  if (!is.null(inclusion)) {
    if (is.list(inclusion) && !inherits(inclusion, "bt_law")) {
      if (!length(inclusion) || !.valid_ids(names(inclusion))) .law_error("Name every term probability.")
      for (id in names(inclusion)) .probability_law(inclusion[[id]], id)
    } else .probability_law(inclusion, "inclusion")
  }
  if (!is.null(total_inclusion)) .probability_law(total_inclusion, "total_inclusion")
  if (!is.character(kernel) || length(kernel) != 1L || !kernel %in% c("exact", "normal", "laplace")) {
    .law_error("Choose 'exact', 'normal' or 'laplace' for the variance kernel.")
  }
  if (kernel != "exact" && !missing(share)) {
    .law_error("The 'normal' and 'laplace' kernels allocate a part to every SD of random effects. Set their 'concentration' instead of 'share'.")
  }
  structure(list(total = total, concentration = concentration, share = share,
                 inclusion = inclusion, gate_action = gate_action, total_inclusion = total_inclusion, kernel = kernel, dilution = dilution),
            class = "bt_r2")
}
