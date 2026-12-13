# A projection reads an aligned sample block. It never writes into that block.
# Coefficients describe arithmetic. An inclusion event and a certificate about
# branch continuity describe two different properties of the same expression.

.quantity_stop <- function(message, class = "BayesTools_quantity_invalid") {
  stop(structure(list(message = message, call = NULL),
                 class = c(class, "BayesTools_quantity_error", "error", "condition")))
}

.quantity_id <- function(x) {
  if (!is.character(x) || !is.vector(x) || length(x) != 1L || is.na(x) || !nzchar(x)) {
    .quantity_stop("Expected one nonempty quantity identifier.")
  }
  unname(x)
}

.quantity_option <- function(x, choices, argument) {
  if (!is.character(x) || !is.vector(x) || length(x) != 1L || !x %in% choices) {
    .quantity_stop(paste0("Unknown '", argument, "'. Choose ", paste(choices, collapse = " or "), "."))
  }
  unname(x)
}

.quantity_numbers <- function(x, n, argument) {
  if (!is.numeric(x) || !is.vector(x) || length(x) != n || any(!is.finite(x))) {
    .quantity_stop(paste0("'", argument, "' must contain ", n, " finite numeric values."))
  }
  as.numeric(x)
}

# A gate domain is declared independently of which levels occur in a sample.
.quantity_gate <- function(gate) {
  if (is.character(gate)) gate <- list(id = gate, domain = 0:1, open = 1L)
  if (!is.list(gate) || !identical(sort(names(gate)), c("domain", "id", "open"))) {
    .quantity_stop("Specify a 0/1 gate column or a list with 'id', 'domain' and 'open'.")
  }
  states <- function(x, argument) {
    if (!is.numeric(x) || !is.vector(x) || !length(x) || any(!is.finite(x)) ||
        any(x != trunc(x)) || any(abs(x) > .Machine$integer.max) || anyDuplicated(x)) {
      .quantity_stop(paste0("Gate '", argument, "' must contain distinct integer states."))
    }
    sort(as.integer(x))
  }
  domain <- states(gate$domain, "domain")
  open <- states(gate$open, "open")
  if (!all(open %in% domain)) .quantity_stop("Each open state must belong to the gate domain.")
  list(id = .quantity_id(gate$id), domain = domain, open = open)
}

.quantity_event <- function(event) {
  if (is.list(event) && identical(names(event), "gate")) {
    return(list(gate = .quantity_gate(event$gate)))
  }
  if (is.list(event) && identical(names(event), "source")) {
    return(list(source = .quantity_id(event$source)))
  }
  .quantity_option(event, c("any", "all"), "event")
}

.quantity_plan_version <- 2L

.quantity_plan <- function(sources, weights, offset, event, joint, maps = character(), basis = NULL) {
  data <- list(version = .quantity_plan_version, sources = sources, weights = weights, offset = offset,
               event = event, joint = joint, maps = maps, basis = basis)
  structure(list(expression = data, fingerprint = rlang::hash(data)), class = "bt_quantity")
}

.quantity_read <- function(plan) {
  if (!identical(class(plan), "bt_quantity") || !is.list(plan) ||
      !identical(names(plan), c("expression", "fingerprint")) ||
      !is.list(plan$expression) || !identical(plan$expression$version, .quantity_plan_version) ||
      !identical(plan$fingerprint, rlang::hash(plan$expression))) {
    .quantity_stop("Invalid or modified quantity plan. Reconstruct it from its declarations.")
  }
  plan$expression
}

#' Resolve and evaluate a scalar quantity on aligned samples
#'
#' @description A source is a fitted coordinate of one joint sample block.
#' Build a linear combination, change the predictor basis or map the final
#' scalar through an ordered sequence of strictly monotone output maps.
#' Evaluation keeps every input row. A projection cannot be used as fitted
#' source draws.
#'
#' @param id One exact source column name.
#' @param modifier Optional finite scalar or the name of a column of the same
#'   sample block. A column is read on the corresponding draw, without applying
#'   its own formula modifier.
#' @param gate Optional name of a 0/1 column open at 1, or a list with
#'   `id`, `domain` and `open`. Declare the complete set of integer states in
#'   `domain` and a nonempty subset of those states in `open`. For instance,
#'   `list(id = "g", domain = 1:2, open = 1)` selects the first branch and
#'   `list(id = "g", domain = 1:4, open = c(2, 4))` selects two mixture
#'   components. Without a gate, read the source's inclusion mask.
#' @param modifier_law For a column multiplier, `"unknown"`, `"nonzero"`
#'   (certified nonzero) or `"gated"` (zero with positive prior probability).
#'   Gated multipliers are unavailable for applied requests. This law concerns
#'   the multiplier itself, independently of the gate of the coefficient.
#' @param terms Source names or a list of quantity plans. For a basis change,
#'   supply the names of the fitted terms as names of the list or vector.
#' @param weights One finite coefficient per term. Named weights are aligned
#'   by term name, unnamed weights by position.
#' @param offset A finite constant.
#' @param event `"any"` or `"all"` over the surviving sources, `list(gate = ...)`
#'   for a specific gate, or `list(source = "id")` for a source inclusion
#'   mask. The outer event replaces nested events. For a basis change,
#'   `"term"` keeps each named source's own event, even when other sources
#'   contribute a shift.
#' @param joint Use `"continuous"` only when the model establishes that, within
#'   each branch, the result is non-atomic whenever all contributor states
#'   are known and at least one active input is continuous. Without this
#'   certificate a product or sum with multiple continuous inputs can have
#'   unknown atom membership.
#' @param basis A finite numeric matrix mapping the fitted contributions to
#'   the requested basis. Columns name input terms. Rows name output terms.
#' @param plan A quantity plan.
#' @param transformation One of `"exp"`, `"log"` or `"tanh"`. Apply repeatedly
#'   to compose maps in order. A transformed plan is a final output and
#'   cannot be used as an input to a linear combination.
#' @param samples A `bt_samples` projection containing the required columns.
#' @param units `"declared"` reads the coefficient in the units of its
#'   declared prior. `"applied"` multiplies each fitted coefficient before
#'   combining the contributions. A basis change with modifiers requires
#'   applied units.
#' @details Exact cancellation of repeated sources removes both the value and
#'   its gate from an automatic event. A constant has no automatic inclusion
#'   event. Gates do not zero the values supplied by the fitted model.
#'   Inclusion is checked independently of definedness. An undefined gate
#'   yields unknown membership. For arithmetic and numeric checks a row must
#'   define every surviving source and every multiplier used in the requested
#'   units. Structural restrictions on applied units hold for the whole plan.
#'   A value of zero alone never identifies an atom. This interface describes
#'   membership per draw, not the mass of atoms in a population. It does not
#'   infer a prior density, Jacobian for a stochastic product or conditioning
#'   event from observed values.
#' @return A `bt_quantity` plan, a named list of plans for `quantity_basis()`,
#'   or a `bt_quantity_result` from `quantity_evaluate()`. The result contains
#'   numeric `values`, logical masks `included`, `defined` and `atom`, the
#'   `log_abs_jacobian` of the output maps only, the `plan`, `units` and
#'   source `rows`. Unknown inclusion and atom states are `NA`. Undefined
#'   values, their Jacobians and their atom states are `NA`.
#' @export
quantity_source <- function(id, modifier = NULL, gate = NULL, modifier_law = "unknown") {
  id <- .quantity_id(id)
  modifier_law <- .quantity_option(modifier_law, c("unknown", "nonzero", "gated"), "modifier_law")
  if (is.character(modifier)) {
    modifier <- .quantity_id(modifier)
  } else {
    if (modifier_law != "unknown") .quantity_stop("Only a column modifier takes a modifier law.")
    if (!is.null(modifier)) modifier <- .quantity_numbers(modifier, 1L, "modifier")
  }
  if (!is.null(gate)) gate <- .quantity_gate(gate)
  source <- list(id = id, modifier = modifier, gate = gate, law = modifier_law)
  .quantity_plan(stats::setNames(list(source), id), 1, 0, "any", "unknown")
}

.quantity_terms <- function(terms) {
  if (is.character(terms)) {
    if (is.null(names(terms)) && !anyDuplicated(terms)) names(terms) <- terms
    terms <- lapply(terms, quantity_source)
  }
  if (!is.list(terms) || !length(terms) || !is.null(dim(terms))) {
    .quantity_stop("Supply at least one quantity plan or source name.")
  }
  ids <- names(terms)
  if (!is.null(ids) && (anyNA(ids) || any(!nzchar(ids)) || anyDuplicated(ids))) {
    .quantity_stop("Term names must be nonempty and unique.")
  }
  lapply(terms, function(plan) {
    x <- .quantity_read(plan)
    if (length(x$maps)) .quantity_stop("Apply output maps after combining quantities.")
    x
  })
}

.quantity_product <- function(a, b) {
  v <- a * b
  bad <- !is.finite(v) | (v == 0 & a != 0 & b != 0)
  if (any(bad)) {
    .quantity_stop("A nonzero quantity product is outside numeric range. Check the source scales.",
                   "BayesTools_quantity_numeric")
  }
  v
}

#' @rdname quantity_source
#' @export
quantity_linear <- function(terms, weights, offset = 0, event = "any", joint = "unknown") {
  inputs <- .quantity_terms(terms)
  if (!is.null(names(weights))) {
    if (is.null(names(inputs)) || anyDuplicated(names(weights)) || !setequal(names(weights), names(inputs))) {
      .quantity_stop("Named weights must match the terms exactly.")
    }
    weights <- weights[names(inputs)]
  }
  weights <- .quantity_numbers(weights, length(inputs), "weights")
  offset <- .quantity_numbers(offset, 1L, "offset")
  event <- .quantity_event(event)
  joint <- .quantity_option(joint, c("unknown", "continuous"), "joint")
  sources <- list()
  factors <- list()
  constants <- offset
  for (i in which(weights != 0)) {
    x <- inputs[[i]]
    constants <- c(constants, .quantity_product(weights[i], x$offset))
    for (j in seq_along(x$sources)) {
      source <- x$sources[[j]]
      id <- source$id
      if (!is.null(sources[[id]]) && !identical(sources[[id]], source)) {
        .quantity_stop(paste0("Conflicting declarations for source '", id, "'."))
      }
      sources[[id]] <- source
      factors[[id]] <- c(factors[[id]], .quantity_product(weights[i], x$weights[j]))
    }
  }
  weights <- vapply(factors, sum, numeric(1L))
  offset <- sum(constants)
  if (!all(is.finite(c(weights, offset)))) .quantity_stop("The contrast is outside numeric range.")
  keep <- weights != 0
  basis <- unique(unlist(lapply(inputs, "[[", "basis"), use.names = FALSE))
  .quantity_plan(sources[keep], unname(weights[keep]), offset, event, joint, basis = basis)
}

#' @rdname quantity_source
#' @export
quantity_basis <- function(terms, basis, event = "term", joint = "unknown") {
  inputs <- .quantity_terms(terms)
  if (!is.matrix(basis) || !is.numeric(basis) || any(!is.finite(basis)) ||
      !nrow(basis) || is.null(names(inputs)) || is.null(rownames(basis)) ||
      anyNA(rownames(basis)) || any(!nzchar(rownames(basis))) || anyDuplicated(rownames(basis)) ||
      anyDuplicated(colnames(basis)) || !setequal(colnames(basis), names(inputs))) {
    .quantity_stop("The basis must have distinct output names and one column per named input term.")
  }
  if (is.character(terms) && is.null(names(terms))) names(terms) <- terms
  results <- lapply(rownames(basis), function(id) {
    rule <- event
    if (identical(event, "term")) {
      x <- inputs[[id]]
      if (is.null(x) || length(x$sources) != 1L) {
        .quantity_stop("Each output must name a single source when event = 'term'.")
      }
      source <- x$sources[[1L]]
      rule <- if (is.null(source$gate)) list(source = source$id) else list(gate = source$gate)
    }
    out <- quantity_linear(terms, basis[id, names(inputs)], event = rule, joint = joint)
    x <- out$expression
    x$basis <- id
    out$expression <- x
    out$fingerprint <- rlang::hash(x)
    out
  })
  stats::setNames(results, rownames(basis))
}

#' @rdname quantity_source
#' @export
quantity_transform <- function(plan, transformation) {
  x <- .quantity_read(plan)
  map <- .quantity_option(transformation, c("exp", "log", "tanh"), "transformation")
  x$maps <- c(x$maps, map)
  plan$expression <- x
  plan$fingerprint <- rlang::hash(x)
  plan
}
