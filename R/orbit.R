# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Coordinates of an R-squared orbit
#'
#' Binds primitive prior IDs to the joint proposal in `orbit_proposal()`.
#'
#' @section Model and estimand of the declared orbit:
#' Given the gates and other coordinates, let \eqn{r\sim\mathrm{Beta}(a,b)}
#' be independent of the mutually independent amounts
#' \eqn{X_j\sim\mathrm{Gamma}(\alpha_j,1)}. For open indicators \eqn{z_j}
#' the proposal preserves the active variance
#' \deqn{W=\frac{r}{1-r}\frac{\sum_j z_j X_j}{\sum_j X_j},}
#' and the relative open amounts when any are open. The corrected step
#' must preserve the product of those priors times the full likelihood.
#'
#' @section Derivation:
#' 1. Read `a` and `b` from the direct `r2` site and `alpha` from the
#'    unit-rate Gamma sites in `amounts` order. Resolve `gates` in that
#'    order. A missing key means always open and a repeated key gives
#'    the same indicator to several amounts.
#' 2. The conditional law and Jacobian in `orbit_proposal()` give prior
#'    reversibility at fixed \eqn{W}. Only the common scale changes if
#'    all are open. With none open redraw the independent priors.
#'
#' @section What must not change:
#' The sites themselves stay ungated. Other observations may depend on
#' individual amounts or on \eqn{r}, so keep the full likelihood ratio.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' * `tests/testthat/test-orbit.R`
#' * `maths/checks/covariance-orbit.wl`
#'
#' @name bt_r2_orbit
#' @noRd
NULL
#' Declare an R-squared allocation for joint sampling
#'
#' Identify a beta-distributed total and the independent gamma amounts whose
#' normalized proportions allocate the total variance budget. The declaration
#' lets JAGS update these coordinates jointly while fitting the supplied model.
#'
#' @param model A model compiled by \code{\link{bt_model}}.
#' @param r2 Prior ID of the full R-squared coordinate with an untruncated
#'   beta prior. Both shapes must be at least one half because a
#'   smaller shape uses a logit node instead of a direct beta site.
#' @param amounts Character vector of at least two distinct prior IDs, each
#'   with an independent, untruncated gamma prior of rate one. These coordinates
#'   and `r2` must be directly sampled and remain present in every model.
#' @param gates One inclusion group key per amount. Use `NA` for an
#'   always active amount. A repeated key ties amounts to the same indicator.
#'   A named vector must name every amount by its prior ID and is reordered to
#'   match `amounts`. An unnamed vector follows the order of `amounts`.
#'
#' @details
#' Write \eqn{r} for the full R-squared, \eqn{T} for the sum of all amounts,
#' and \eqn{S} for the fraction of \eqn{T} in active amounts. The model
#' syntax defines how these quantities enter the likelihood. The declaration
#' uses the model's prior IDs and inclusion group keys, which may differ from
#' the JAGS node names.
#'
#' After a coordinate slice sweep, the additional proposal preserves the
#' active variance budget \eqn{S r / (1-r)} and the relative proportions
#' within the active set. It refreshes \eqn{T} and the proportions within
#' the inactive set. With all amounts inactive, the proposal redraws the
#' coordinates from their priors. With all active, it changes only the
#' common scale of the amounts.
#'
#' With both active and inactive amounts, the conditional proposal for
#' \eqn{S} uses a direct draw when `a` equals the sum of `alpha`
#' and otherwise uses slice sampling on the logit scale. The proposal is
#' reversible under the independent priors. The sampler accepts or rejects
#' it using the full likelihood ratio, including any observations that
#' depend on the individual amounts or the full R-squared. A proposal outside
#' the representable interior of the coordinates is skipped.
#'
#' @returns A list with `r2`, `amounts`, `gates`, beta shapes
#' `a` and `b`, and gamma shapes `alpha`. Supply it to
#' \code{\link{bt_fit}} through `samplers = list(orbit = declaration)`.
#'
#' @examples
#' model <- bt_model(
#'   "model {
#'      fraction <- (u + z*v) / (u + v)
#'      y ~ dnorm(0, 1 / (1 + fraction * r / (1-r)))
#'    }",
#'   data = list(y = 0.4),
#'   priors = list(r = prior("beta", list(1, 2)),
#'                 u = prior("gamma", list(0.5, 1)),
#'                 v = prior("gamma", list(0.5, 1)),
#'                 z = prior("point", list(1))),
#'   nulls = list(z = prior("point", list(0)))
#' )
#' declaration <- bt_r2_orbit(model, "r", c("u", "v"), gates = c(NA, "z"))
#' \dontrun{
#' fit <- bt_fit(model, samplers = list(orbit = declaration))
#' fit$execution$samplers
#' }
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
