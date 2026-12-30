# Bind only the independent primitive laws. Reading their names from the
# model's bindings keeps user IDs separate from the internal JAGS nodes.
# See orbit_proposal() for the model and derivation.
bt_r2_orbit <- function(model, r2, amounts, gates = rep(NA_character_, length(amounts))) {
  fail <- function(message) .model_stop(message, "BayesTools_sampler_declaration_error")
  if (!inherits(model, "bt_model") || !is.environment(model) || !environmentIsLocked(model)) {
    fail("Supply a compiled BayesTools model.")
  }
  if (!is.character(r2) || !is.null(dim(r2)) || length(r2) != 1L ||
      !is.character(amounts) || !is.null(dim(amounts)) || length(amounts) < 2L ||
      !.valid_ids(c(r2, amounts))) {
    fail("Name one R-squared coordinate and at least two distinct allocation amounts.")
  }
  if (is.logical(gates) && all(is.na(gates))) storage.mode(gates) <- "character"
  if (!is.character(gates) || !is.null(dim(gates)) || length(gates) != length(amounts)) {
    fail("Specify a gate key or NA for each allocation amount.")
  }
  if (!is.null(names(gates))) {
    if (!.valid_ids(names(gates)) || !setequal(names(gates), amounts)) {
      fail("Name gate entries by their allocation amount IDs.")
    }
    gates <- gates[amounts]
  }
  if (!all(gates[!is.na(gates)] %in% names(model$gates))) fail("Unknown R-squared gate key.")

  primitive <- function(id, distribution, lower, upper) {
    if (!id %in% names(model$priors)) fail(paste("Unknown prior coordinate", id))
    law <- model$priors[[id]]
    site <- model$sites[[model$bindings[[id]]]]
    if (is.null(site) || !identical(site$id, id) || !is.null(site$gate) ||
        !identical(site$law, law) || !identical(law$distribution, distribution) ||
        law$lower != lower || law$upper != upper) {
      fail(paste("Coordinate", id, "must have a direct ungated, untruncated", distribution, "prior."))
    }
    law$parameters
  }
  beta <- primitive(unname(r2), "beta", 0, 1)
  alpha <- vapply(amounts, function(id) {
    law <- primitive(id, "gamma", 0, Inf)
    if (law$rate != 1) fail(paste("Allocation coordinate", id, "needs a unit-rate Gamma prior."))
    law$shape
  }, numeric(1), USE.NAMES = FALSE)
  if (!is.finite(sum(alpha)) || !is.finite(beta$alpha + beta$beta)) {
    fail("The total prior shape exceeds the numerical range.")
  }
  list(r2 = unname(r2), amounts = unname(amounts), gates = unname(gates),
       a = beta$alpha, b = beta$beta, alpha = alpha)
}
