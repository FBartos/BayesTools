# An explicit gate is a membership test, independent of the value expressed
# by the quantity. Unknown membership propagates by three-valued AND / OR.
.quantity_column <- function(x, id, rows = TRUE) {
  j <- match(id, colnames(x))
  if (is.na(j)) {
    .quantity_stop(paste0("Missing quantity source '", id, "'. Include it in the joint samples."),
                   "BayesTools_quantity_unavailable")
  }
  unname(x[rows, j])
}

.quantity_gate_rows <- function(gate, values) {
  state <- .quantity_column(values, gate$id)
  if (any(!is.na(state) & !state %in% gate$domain)) {
    .quantity_stop(paste0("Invalid state of gate '", gate$id, "' outside its declared domain."))
  }
  member <- state %in% gate$open
  member[is.na(state)] <- NA
  member
}

.quantity_included <- function(plan, values, masks) {
  event <- plan$event
  if (is.list(event)) {
    if (!is.null(event$gate)) return(.quantity_gate_rows(event$gate, values))
    return(.quantity_column(masks$included, event$source))
  }
  if (!length(plan$sources)) return(rep(NA, nrow(values)))
  members <- lapply(plan$sources, function(source) {
    if (is.null(source$gate)) return(.quantity_column(masks$included, source$id))
    .quantity_gate_rows(source$gate, values)
  })
  Reduce(if (event == "any") `|` else `&`, members)
}

# Establish the support of the entire expression before inspecting a single
# draw. Neither the order of terms nor a missing applied multiplier should
# expose a partial result to arithmetic or domain checks.
.quantity_defined <- function(sources, defined, applied) {
  rows <- rep(TRUE, nrow(defined))
  for (source in sources) {
    rows <- rows & .quantity_column(defined, source$id)
    m <- source$modifier
    if (!applied || is.null(m)) next
    if (source$law == "gated" || identical(m, 0)) {
      .quantity_stop(paste0("The multiplier for '", source$id,
                            "' is zero with positive prior probability. Request declared units."),
                     "BayesTools_quantity_unavailable")
    }
    if (is.character(m)) rows <- rows & .quantity_column(defined, m)
  }
  rows
}

.quantity_source_values <- function(source, values, atoms, rows, applied, joint) {
  x <- .quantity_column(values, source$id, rows)
  atom <- .quantity_column(atoms, source$id, rows)
  if (any(!is.finite(x))) {
    .quantity_stop(paste0("A defined draw of '", source$id, "' is outside numeric range."),
                   "BayesTools_quantity_numeric")
  }
  m <- source$modifier
  if (applied && !is.null(m)) {
    if (is.character(m)) {
      factor <- .quantity_column(values, m, rows)
      factor_atom <- .quantity_column(atoms, m, rows)
      if (source$law == "nonzero" && any(factor == 0)) {
        .quantity_stop(paste0("The supplied multiplier '", m, "' contradicts its nonzero declaration."))
      }
      # A zero is informative only with a point certificate. Two individually
      # continuous inputs can be reciprocals on the same row.
      zero <- (atom & x == 0) | (factor_atom & factor == 0)
      known <- !is.na(atom) & !is.na(factor_atom)
      point <- atom & factor_atom
      if (joint == "unknown") known <- known & (atom | factor_atom)
      point[!known] <- NA
      point[which(zero)] <- TRUE
      atom <- point
      m <- factor
    }
    x <- .quantity_product(x, m)
  }
  list(values = x, atom = atom)
}

.quantity_output <- function(x, maps) {
  jac <- numeric(length(x))
  for (map in maps) {
    if (map == "log" && any(x <= 0)) {
      .quantity_stop("The log output map requires positive values.", "BayesTools_quantity_numeric")
    }
    y <- switch(map, exp = exp(x), log = log(x), tanh = tanh(x))
    if (any(!is.finite(y)) || (map == "exp" && any(y == 0)) ||
        (map == "tanh" && any(abs(y) == 1))) {
      .quantity_stop(paste0("The image under '", map, "' is outside numeric range."),
                     "BayesTools_quantity_numeric")
    }
    jac <- jac + switch(map, exp = x, log = -y, tanh = log1p(-y^2))
    x <- y
  }
  list(values = x, log_abs_jacobian = jac)
}

#' @rdname quantity_source
#' @export
quantity_evaluate <- function(plan, samples, units = "declared") {
  x <- .quantity_read(plan)
  units <- .quantity_option(units, c("declared", "applied"), "units")
  applied <- units == "applied"
  if (!applied && !is.null(x$basis) && any(vapply(x$sources, function(s) {
    !is.null(s$modifier)
  }, logical(1)))) {
    .quantity_stop("The basis combines modified contributions. Request applied units.",
                   "BayesTools_quantity_unavailable")
  }
  if (!inherits(samples, "bt_samples")) {
    .quantity_stop("Supply one aligned 'bt_samples' block. A projected value is not a fitted coordinate.")
  }
  masks <- bt_sample_masks(samples)
  rows <- bt_sample_info(samples)
  values <- as.matrix(samples)
  n <- nrow(values)
  included <- .quantity_included(x, values, masks)
  defined <- .quantity_defined(x$sources, masks$defined, applied)
  k <- sum(defined)
  total <- rep(x$offset, k)
  unknown <- logical(k)
  continuous <- integer(k)
  for (j in seq_along(x$sources)) {
    source <- .quantity_source_values(x$sources[[j]], values, masks$atom, defined, applied, x$joint)
    unknown <- unknown | is.na(source$atom)
    continuous <- continuous + (!is.na(source$atom) & !source$atom)
    total <- total + .quantity_product(source$values, x$weights[j])
    if (any(!is.finite(total))) {
      .quantity_stop("The combined quantity is outside numeric range.", "BayesTools_quantity_numeric")
    }
  }
  known <- !unknown & (continuous <= 1L | x$joint == "continuous")
  atom <- rep(NA, n)
  atom[defined] <- ifelse(known, continuous == 0L, NA)
  output <- .quantity_output(total, x$maps)
  result <- rep(NA_real_, n)
  result[defined] <- output$values
  jac <- rep(NA_real_, n)
  jac[defined] <- output$log_abs_jacobian
  structure(list(values = result, defined = defined, included = included, atom = atom,
                 log_abs_jacobian = jac, plan = plan, units = units, rows = rows),
            class = "bt_quantity_result")
}
