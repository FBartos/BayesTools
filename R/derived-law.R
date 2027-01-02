# The prior of a quantity that several independent coordinates determine, such as
# the SD or the correlation of random coefficients in other units.

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Prior of a function of independent coordinates
#'
#' Gives packages the priors of quantities that are neither a multiple nor a
#' linear combination of coordinates, for tests and prior plots.
#'
#' @section Model and estimand of a derived prior:
#' Coordinates \eqn{X_1,\ldots,X_d} are independent given a state \eqn{s} with
#' probability \eqn{\pi_s}, in which each has one point or continuous law. The
#' target is the law of \eqn{T=g(X)} given that \eqn{T} is defined: its density
#' \eqn{f}, its strict tails and its points.
#'
#' @section Derivation:
#' 1. Write \eqn{X_i=F_i^{-1}(U_i)} with \eqn{U} uniform on the unit cube and
#'    \eqn{h(u)=g(F^{-1}(u))}. Where \eqn{\nabla h\ne 0}, the coarea formula gives
#'    \deqn{f(t)=\int_{\{h=t\}}\frac{dA}{\|\nabla h\|}.}
#' 2. The lines parallel to axis \eqn{i} cross the surface with the
#'    area element \eqn{dA=\|\nabla h\|/|\partial_i h|\,du_{-i}}. With
#'    weights \eqn{w_i=(\partial_i h)^2/\sum_{j\in K}(\partial_j h)^2}, which
#'    add up to one over a set \eqn{K} of axes,
#'    \deqn{f(t)=\sum_{i\in K}\mathrm{E}\sum_{u_i:\,h(u)=t}\frac{|\partial_i h|}{\sum_{j\in K}(\partial_j h)^2}.}
#'    One axis alone has the summand \eqn{1/|\partial_i h|}, which has no variance
#'    where \eqn{h} turns along the line. The weights remove these points.
#' 3. Average over the rows of a Kronecker sequence. Each row has one line per
#'    axis of \eqn{K}, the four that move \eqn{h} most. Bracket the
#'    crossings on a grid of the logit of \eqn{u_i}, solve them by regula falsi and
#'    take central differences at them. Divide differences in \eqn{x_j} by the
#'    density to get \eqn{\partial_j h}.
#' 4. The length of \eqn{\{u_i: h(u)<t\}} on each line gives the tails.
#' 5. A state in which no coordinate moves \eqn{h} is a point. States in
#'    which \eqn{g} is undefined are left out, and the others share the
#'    probability.
#' 6. The error is that of the means of 16 interleaved batches of rows.
#'
#' @section What must not change:
#' Neither smooth the values nor add a bandwidth. The laws are those of the
#' coordinates, and only the other coordinates are averaged.
#'
#' @section Decisions:
#' `2027-01-01-formula-parsing-changes-treatment-factors-only`
#'
#' @section Checks:
#' `tests/testthat/test-derived-law.R`
#' @name bt_derived_law
#' @noRd
NULL

#' Prior of a quantity that several coordinates determine
#'
#' Compute the prior density and probabilities of a function of independent
#' coordinates, or of the derived quantities of a model. Examples are the standard
#' deviation of a random intercept at another value of a predictor, which depends on
#' two standard deviations and their correlation, and its correlation with the slope.
#'
#' @param value A function of a matrix with a named column per coordinate and a row per
#'   draw that returns the quantity in each row, `NaN` where it is undefined. For
#'   `bt_node_law()`, a function of the list of the derived quantities `nodes`.
#' @param laws Named list of proper priors of the independent coordinates. A mixture
#'   can include points, as the zero of a coordinate that is not in every model.
#' @param states Optional list with a matrix `component`, which selects a component of
#'   the prior of each coordinate (columns) in each state (rows), and the `probability`
#'   of the states. By default the components are independent.
#' @param draws Number of points at which the other coordinates are averaged.
#' @param model,program A compiled model and its [bt_program()], or a list with its `expressions`.
#' @param nodes Names of derived quantities or coordinates that determine the value.
#' @param event Optional function of a logical matrix with the included gates
#'   in its columns that selects the rows to condition on.
#'
#' @details
#' The density is the average over the other coordinates of the exact density along
#' one coordinate at a time, without a kernel estimate. Its error is usually
#' below one percent and is reported. A density can be zero or infinite at the ends of the
#' support, such as a standard deviation of zero, where this average does
#' not show it.
#'
#' `bt_node_law()` finds the coordinates behind the nodes and the joint prior of their
#' gates. It refuses coordinates with a joint prior with a
#' `BayesTools_linear_target_unavailable` error.
#'
#' @returns A function of thresholds. It returns a list with the `density` of the
#'   continuous part, the probabilities `below` and `above`, the probability `atom` of
#'   the threshold itself and the `error` of the density. Its attribute
#'   `nodes` has representative values of the quantity with their `mass`, where `atom`
#'   marks the points of the prior.
#' @seealso [bt_random_coefficients()], [bt_program_law()]
#' @examples
#' sd <- prior("normal", list(0, 1), list(0, Inf))
#' # The SD of the intercept of (1 + x | g) two SDs of x below its mean
#' law <- bt_derived_law(function(x) {
#'   sqrt(x[, "a"]^2 + 4 * x[, "b"]^2 - 4 * x[, "a"] * x[, "b"] * x[, "rho"])
#' }, list(a = sd, b = sd, rho = prior("uniform", list(-1, 1))), draws = 2048)
#' law(c(.5, 1))$density
#' @rdname bt_derived_law
#' @order 1
bt_derived_law <- function(value, laws, states = NULL, draws = 16384L) {
  if (!is.function(value) || !is.list(laws) || !.valid_ids(names(laws))) .model_stop("Supply a function and a named list of priors.")
  if (!.draw_integer(draws, 256L)) .model_stop("Use at least 256 draws.")
  laws <- lapply(laws, .law_components)
  if (is.null(states)) {
    size <- lengths(lapply(laws, `[[`, "laws"))
    if (prod(size) > 4096) .model_stop("The priors have too many combinations of components.")
    component <- as.matrix(expand.grid(lapply(size, seq_len)))
    states <- list(component = component,
                   probability = Reduce(`*`, lapply(seq_along(laws), function(j) laws[[j]]$probability[component[, j]])))
  }
  if (!is.matrix(states$component) || ncol(states$component) != length(laws) || length(states$probability) != nrow(states$component) ||
      any(!is.finite(states$probability) | states$probability < 0) || !any(states$probability > 0)) {
    .model_stop("Supply one component of each prior and one probability for each state.")
  }
  mass <- states$probability / sum(states$probability)
  parts <- lapply(which(mass > 0), function(s) {
    own <- Map(function(law, k) law$laws[[k]], laws, states$component[s, ])
    c(.derived_state(value, own, max(64L, 16L * ceiling(draws * mass[s] / 16))), list(mass = mass[s]))
  })
  parts <- Filter(function(part) !is.null(part$values), parts)
  if (!length(parts)) .model_stop("The quantity is undefined in every state.", "BayesTools_linear_target_unavailable")
  mass <- vapply(parts, `[[`, 0, "mass")
  mass <- mass / sum(mass)
  structure(function(at) {
    if (!is.numeric(at) || !length(at) || anyNA(at)) .model_stop("Supply numeric thresholds.")
    out <- vapply(at, function(t) {
      own <- vapply(parts, .derived_at, numeric(5L), t = t)
      c(drop(own[1:4, , drop = FALSE] %*% mass), sqrt(sum((own[5L, ] * mass)^2)))
    }, numeric(5L))
    stats::setNames(lapply(1:5, function(i) out[i, ]), c("density", "below", "above", "atom", "error"))
  }, nodes = data.frame(value = unlist(lapply(parts, `[[`, "values")),
                        mass = rep(mass / lengths(lapply(parts, `[[`, "values")), lengths(lapply(parts, `[[`, "values"))),
                        atom = rep(vapply(parts, function(part) is.null(part$lines), NA), lengths(lapply(parts, `[[`, "values")))))
}

# The components of a prior with their probabilities
# See `bt_derived_law()` for the model and derivation.
.law_components <- function(law) {
  several <- is.list(law) && !is.null(law$laws)
  laws <- if (several) law$laws else list(law)
  for (own in laws) {
    if (!inherits(own, "bt_law") || inherits(own, "structured_law") || !is.null(own$contrast)) .model_stop("Every coordinate needs a prior of one value.", "BayesTools_linear_target_unavailable")
    if (!identical(own$distribution, "point")) .require_proper(own, "used for a derived quantity")
  }
  list(laws = laws, probability = if (several) law$probability else 1)
}

# The lines of one state: the values of the quantity on a grid of each of the
# coordinates that move it most, in all rows of the others. A constant
# quantity has one value and no lines.
# See `bt_derived_law()` for the model and derivation.
.derived_state <- function(value, laws, n) {
  point <- vapply(laws, function(law) law$distribution == "point", NA)
  free <- which(!point)
  x <- matrix(rep(vapply(laws, `[[`, 0, "lower"), each = n), n, dimnames = list(NULL, names(laws)))
  d <- length(free)
  root <- 2
  for (i in seq_len(60L)) root <- (1 + root)^(1 / (d + 1))
  u <- vapply(seq_len(d), function(j) (.5 + seq_len(n) * root^-j) %% 1, numeric(n))
  for (j in seq_len(d)) x[, free[j]] <- bt_quantile(laws[[free[j]]], u[, j])
  values <- value(x)
  defined <- !is.na(values)
  if (!any(defined)) return(NULL)
  x <- x[defined, , drop = FALSE]
  u <- u[defined, , drop = FALSE]
  values <- values[defined]
  along <- function(rows, j, at) vapply(at, function(one) {
    own <- x[rows, , drop = FALSE]
    own[, free[j]] <- one
    value(own)
  }, numeric(length(rows)))
  some <- unique(round(seq(1, length(values), length.out = 64L)))
  move <- vapply(seq_len(d), function(j) {
    own <- along(some, j, bt_quantile(laws[[free[j]]], c(.05, .3, .5, .7, .95)))
    range <- apply(own, 1L, max) - apply(own, 1L, min)
    mean(range > 1e-10 * max(abs(own), 1e-300, na.rm = TRUE), na.rm = TRUE) * mean(pmin(range, 1e300), na.rm = TRUE)
  }, 0)
  paths <- utils::head(order(-move), 4L)
  paths <- paths[move[paths] > 1e-3 * max(move, 0)]
  if (!length(paths)) return(list(values = values[1L]))
  logit <- seq(-14, 14, length.out = 49L)
  lines <- lapply(paths, function(j) {
    at <- bt_quantile(laws[[free[j]]], stats::plogis(logit))
    list(at = at, values = along(seq_along(values), j, at))
  })
  list(value = value, values = values, x = x[, , drop = FALSE], u = u[, paths, drop = FALSE], laws = laws[free[paths]], column = free[paths],
       logit = logit, lines = lines)
}

# The density, tails, atom and error of one state at a threshold
# See `bt_derived_law()` for the model and derivation.
.derived_at <- function(part, t) {
  if (is.null(part$lines)) {
    on <- abs(part$values - t) <= 1e-9 * max(1, abs(t))
    return(c(0, !on && part$values < t, !on && part$values > t, on, 0))
  }
  n <- length(part$values)
  k <- length(part$lines)
  height <- numeric(n)
  below <- 0
  grid <- length(part$logit)
  p <- c(0, stats::plogis(part$logit[-c(1L, grid)]), 1)
  slopes <- function(x, u) vapply(seq_len(k), function(j) {
    step <- 1e-4 * u[, j] * (1 - u[, j])
    by <- step / exp(bt_log_density(part$laws[[j]], x[, part$column[j]]))
    up <- down <- x
    up[, part$column[j]] <- x[, part$column[j]] + by
    down[, part$column[j]] <- x[, part$column[j]] - by
    (part$value(up) - part$value(down)) / (2 * step)
  }, numeric(nrow(x)))
  for (i in seq_len(k)) {
    line <- part$lines[[i]]
    side <- line$values - t
    first <- side[, -grid, drop = FALSE]
    last <- side[, -1L, drop = FALSE]
    crossing <- which(first * last < 0 & is.finite(first) & is.finite(last))
    share <- (first < 0 & last <= 0 | first <= 0 & last < 0) + 0
    if (!length(crossing)) {
      below <- below + sum(share %*% diff(p), na.rm = TRUE) / (n * k)
      next
    }
    row <- (crossing - 1L) %% n + 1L
    cell <- (crossing - 1L) %/% n + 1L
    x <- part$x[row, , drop = FALSE]
    u <- part$u[row, , drop = FALSE]
    left <- a <- line$at[cell]
    right <- b <- line$at[cell + 1L]
    fa <- first[crossing]
    fb <- last[crossing]
    for (step in 1:4) {
      at <- (a * fb - b * fa) / (fb - fa)
      x[, part$column[i]] <- at
      f <- part$value(x) - t
      same <- f * fa > 0
      a[same] <- at[same]
      b[!same] <- at[!same]
      # The end that stays gets half of its weight, so that both ends move.
      fb <- ifelse(same, fb / 2, f)
      fa <- ifelse(same, f, fa / 2)
    }
    u[, i] <- stats::plogis(part$logit[cell] + (at - left) / (right - left) * (part$logit[cell + 1L] - part$logit[cell]))
    at <- (u[, i] - p[cell]) / (p[cell + 1L] - p[cell])
    share[crossing] <- ifelse(first[crossing] < 0, at, 1 - at)
    below <- below + sum(share %*% diff(p), na.rm = TRUE) / (n * k)
    slope <- matrix(slopes(x, u), length(row))
    add <- abs(slope[, i]) / rowSums(slope^2)
    add[!is.finite(add)] <- 0
    add <- rowsum(add, row)
    own <- as.integer(rownames(add))
    height[own] <- height[own] + add[, 1L]
  }
  batch <- rep_len(1:16, n)
  c(mean(height), below, 1 - below, 0, stats::sd(rowsum(height, batch)[, 1L] / tabulate(batch)) / 4)
}

#' @rdname bt_derived_law
#' @order 2
bt_node_law <- function(model, program, nodes, value, event = NULL, draws = 16384L) {
  unavailable <- function(...) .model_stop(paste0(...), "BayesTools_linear_target_unavailable")
  if (!inherits(model, "bt_model") || !is.list(program$expressions)) .model_stop("Supply a compiled model and its program.")
  if (!is.character(nodes) || !length(nodes) || anyNA(nodes) || !is.function(value)) .model_stop("Name the nodes and supply a function of them.")
  used <- .program_inputs(program, nodes)
  program <- list(expressions = program$expressions[names(program$expressions) %in% used])
  ids <- setdiff(used, names(program$expressions))
  if (!all(ids %in% names(model$priors))) unavailable("The quantity depends on parameters without a prior.")
  if (any(ids %in% model$structured$ids)) unavailable("The quantity depends on a joint prior of several coefficients.")
  owners <- ifelse(ids %in% names(model$aliases), unname(model$aliases[ids]), ids)
  own <- unique(owners)
  gates <- .gate_states(model, intersect(model$groups[own], names(model$gates)), event)
  # A gated coordinate has the components of its prior, and then those of its null.
  laws <- lapply(stats::setNames(nm = own), function(id) {
    gated <- model$groups[[id]] %in% colnames(gates$open) && !is.null(model$nulls[[id]])
    sides <- c(list(.law_components(model$priors[[id]])), if (gated) list(.law_components(model$nulls[[id]])))
    list(laws = unlist(lapply(sides, `[[`, "laws"), recursive = FALSE), sides = lapply(sides, `[[`, "probability"))
  })
  states <- lapply(seq_len(nrow(gates$open)), function(s) {
    choices <- lapply(own, function(id) {
      sides <- laws[[id]]$sides
      closed <- length(sides) == 2L && !gates$open[s, model$groups[[id]]]
      data.frame(component = seq_along(sides[[1L + closed]]) + if (closed) length(sides[[1L]]) else 0L, probability = sides[[1L + closed]])
    })
    rows <- as.matrix(expand.grid(lapply(choices, function(choice) seq_len(nrow(choice)))))
    pick <- function(field) matrix(vapply(seq_along(choices), function(j) as.numeric(choices[[j]][[field]][rows[, j]]), numeric(nrow(rows))), nrow(rows))
    list(component = pick("component"), probability = gates$probability[s] * apply(pick("probability"), 1L, prod))
  })
  states <- list(component = do.call(rbind, lapply(states, `[[`, "component")), probability = unlist(lapply(states, `[[`, "probability")))
  column <- match(owners, own)
  bt_derived_law(function(x) {
    x <- x[, column, drop = FALSE]
    colnames(x) <- ids
    value(mget(nodes, envir = .program_env(program, x, check = FALSE)))
  }, laws, states, draws)
}

# The expressions and coordinates behind nodes of a program
.program_inputs <- function(program, nodes) {
  repeat {
    more <- unlist(lapply(program$expressions[intersect(nodes, names(program$expressions))], all.vars), use.names = FALSE)
    if (all(more %in% nodes)) return(nodes)
    nodes <- union(nodes, more)
  }
}

# The states of some gates of a model with their probabilities given an event.
# Many gates, and those with a joint prior, are drawn.
# See `bt_derived_law()` for the model and derivation.
.gate_states <- function(model, names, event = NULL) {
  joints <- Filter(function(joint) any(names %in% joint$gates), .gate_priors(model))
  single <- setdiff(names, unlist(lapply(joints, `[[`, "gates")))
  if (!length(joints) && length(single) <= 8L) {
    open <- as.matrix(expand.grid(rep(list(c(TRUE, FALSE)), length(single))))
    probability <- if (length(single)) {
      q <- rep(unlist(model$inclusion[single]), each = nrow(open))
      apply(ifelse(open, q, 1 - q), 1L, prod)
    } else 1
    if (!length(single)) open <- matrix(logical(), 1L, 0L)
    colnames(open) <- single
  } else {
    n <- 1e5L
    open <- do.call(cbind, c(lapply(joints, function(joint) bt_gate_draws(joint, n, effective = FALSE)[, intersect(names, joint$gates), drop = FALSE]),
                             lapply(stats::setNames(nm = single), function(gate) stats::runif(n) < model$inclusion[[gate]])))
    key <- apply(open + 0, 1L, paste, collapse = "")
    first <- !duplicated(key)
    probability <- as.numeric(table(factor(key, key[first]))) / n
    open <- open[first, , drop = FALSE]
  }
  keep <- probability > 0 & (if (is.null(event)) TRUE else event(open))
  if (!any(keep)) .model_stop("No state of the gates satisfies the event.", "BayesTools_linear_target_unavailable")
  list(open = open[keep, , drop = FALSE], probability = probability[keep] / sum(probability[keep]))
}
