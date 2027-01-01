# The caller supplies the whitened likelihood and binds it to a fixed
# layout of scalar sites. Check the layout before compiling the graph.
# The sampler also checks the actual priors and compares changes in the
# declared Gaussian likelihood with changes on the graph.
# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Binding the Gaussian part of a mixture
#'
#' Validates the row basis and the ordering of scalar graph sites.
#'
#' @section Model and estimand of the Gaussian declaration:
#' Conditional on the Gaussian labels of a nine-branch mixture, rows
#' have a gated linear predictor, optional positive slope and Gaussian group
#' innovations. The plan describes the same observations as the fitted graph.
#'
#' @section Derivation:
#' 1. Read the response, `p` fixed columns and two slope columns of
#'    `design`. Its remaining columns give one or two sets of loadings.
#' 2. With `q` coefficients per group, count `q` innovations for each
#'    group and each parent. A nested group must have one parent.
#' 3. Align `nodes` with the branch, slope, slab, gate, SD, shape and
#'    innovation sites. Check zero spikes and the switches of split scales.
#'
#' @section What must not change:
#' The caller owns the transformed likelihood and prior families. Dormant slabs are still graph nodes.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-gaussian-average.R` and `maths/checks/gaussian-average.py`.
#' @noRd
.gaussian_average_plan <- function(x, model, sites, branches) {
  types <- c("fixed", "correlation", "nested", "cluster", "split", "diagonal")
  if (!is.list(x) || !is.character(x$type) || length(x$type) != 1L || !x$type %in% types ||
      branches != 9L || !is.null(model$gate_prior) || length(model$aliases) || length(model$modifiers) ||
      !is.character(x$nodes) || !.valid_ids(x$nodes) || !all(x$nodes %in% names(sites))) {
    .model_stop("A Gaussian average needs nine branches and distinct declared sites without joint priors.")
  }
  nested <- x$type == "nested"
  varying <- x$type %in% c("cluster", "split", "diagonal")
  split <- x$type %in% c("nested", "split", "diagonal")
  index <- function(i) {
    is.integer(i) && length(i) > 0L && !anyNA(i) && min(i) == 1L && length(unique(i)) == max(i)
  }
  n <- length(x$group)
  p <- length(x$gates)
  if (!index(x$group) || !index(x$gates) || max(x$gates) > 12L ||
      length(x$second) != n * nested ||
      (nested && (!index(x$second) || any(x$second != x$second[match(x$group, x$group)])))) {
    .model_stop("Give every coefficient one of at most twelve indicators and every row a group and, if nested, a parent group.")
  }
  finite <- function(y, size) is.numeric(y) && length(y) == size && all(is.finite(y))
  q <- switch(x$type, fixed = 2:3, correlation = 2L, nested = 4L, 1L)
  if (!is.matrix(x$design) || nrow(x$design) != n || !(ncol(x$design) - 3L - p) %in% q ||
      !finite(x$design, length(x$design)) || !finite(x$variance, n * varying) || any(x$variance <= 0)) {
    .model_stop("Check the response, coefficient, slope and loading columns and the positive sampling variances.")
  }
  if (x$type == "diagonal") {
    if (!is.character(x$sticks) || !length(x$sticks) || !.valid_ids(x$sticks) || !all(x$sticks %in% names(sites)) ||
        any(x$sticks %in% x$nodes) || !finite(x$diagonal, n * (length(x$sticks) + 1L)) || any(x$diagonal < 0)) {
      .model_stop("Give the diagonal components one more variance column than there are free shares.")
    }
  } else if (length(x$diagonal) || length(x$sticks)) {
    .model_stop("Only a diagonal variance model takes extra component shares.")
  }
  part <- x$component
  if (varying && split) {
    if (!is.list(part) || length(part$mean) != 1L || length(part$precision) != 1L || length(part$weights) != 6L) {
      .model_stop("Give the mean, precision and six sets of selection weights for the split component.")
    }
    refs <- c(part$mean, part$precision, part$weights)
    if (!is.character(refs) || length(refs) != 8L || !.valid_ids(refs) ||
        !finite(part$observed, 2L * n + 6L) || any(part$observed[n + seq_len(n)] <= 0) ||
        !part$observed[2L * n + 6L] %in% c(-1, 1)) {
      .model_stop("Split variances need the row observations, standard errors, five cuts, direction and graph references.")
    }
  } else if (length(part)) {
    .model_stop("Unexpected split component declaration.")
  }

  q <- (ncol(x$design) - 3L - p) / (1L + nested)
  ng <- max(x$gates)
  nz <- q * (max(x$group) + max(0L, x$second))
  expected <- c("branch", "bias_slope", "bias_slope", rep("coefficient", p), rep("indicator", ng),
                "scale", "indicator", if (x$type != "fixed") "parameter",
                if (split) "indicator" else if (x$type == "correlation") "parameter", rep("innovation", nz))
  own <- sites[x$nodes]
  roles <- vapply(own, function(site) site$role, "", USE.NAMES = FALSE)
  roles[roles == "intercept"] <- "coefficient"
  if (!identical(roles, expected)) .model_stop("The Gaussian average sites are out of order or incomplete.")
  for (j in 2:3) {
    if (!identical(own[[j]]$gate, x$nodes[[1L]]) || !identical(as.integer(own[[j]]$active), j + 6L)) {
      .model_stop("Branch eight and branch nine must each control a single positive slope.")
    }
  }
  for (j in seq_len(p)) {
    site <- own[[3L + j]]
    null <- model$nulls[[site$id]]
    if (!identical(unname(site$gate), x$nodes[[3L + p + x$gates[j]]]) ||
        !identical(as.integer(site$active), 1L) || !identical(null$distribution, "point") || null$lower != 0) {
      .model_stop("Each Gaussian coefficient must be zero when its indicator is off.")
    }
  }
  sd <- own[[4L + p + ng]]
  if (split) {
    if (!is.null(sd$gate)) .model_stop("The total SD of a split model must be ungated.")
  } else {
    null <- model$nulls[[sd$id]]
    if (!identical(unname(sd$gate), x$nodes[[5L + p + ng]]) || !identical(as.integer(sd$active), 1L) ||
        !identical(null$distribution, "point") || null$lower != 0) {
      .model_stop("The total SD must be zero when its indicator is off.")
    }
  }
  x
}
