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
#' 3. Average over the rows of 16 Kronecker sequences with independent random shifts.
#'    Each row has one line per axis of \eqn{K}, the four that move \eqn{h} most. An axis
#'    along which \eqn{h} only jumps, such as the one of a random sign, is averaged and has no lines.
#'    Evaluate \eqn{h} on a grid of the logit of \eqn{u_i} and move a node next to a turning
#'    point of the line to this point, so that a cell holds at most one crossing. Solve it by regula falsi to
#'    rounding and take central differences in the logits there.
#' 4. The length of \eqn{\{u_i: h(u)<t\}} on each line gives the tails.
#' 5. A state in which no coordinate moves \eqn{h} is a point. States in
#'    which \eqn{g} is undefined are left out, and the others share the
#'    probability. A state in which \eqn{g} is undefined or constant in a part of the
#'    cube only is refused.
#' 6. The means of the 16 sequences are independent and unbiased. Their
#'    standard error is the error of a state. States have independent shifts, so that
#'    their errors add up as variances. The error of a probability from \eqn{n} rows is at least
#'    \eqn{1/(10n)}, as rare rows can be missing from all sequences.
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
#'   draw that returns the quantity in each row, `NaN` where it is undefined. In each
#'   state it must be defined for all values or none, and constant or without
#'   values of positive probability. For
#'   `bt_node_law()`, a function of the list of the derived quantities `nodes`.
#' @param laws Named list of proper priors of the independent coordinates. A mixture
#'   can include points, as the zero of a coordinate that is not in every model.
#' @param states Optional list with a matrix `component`, which selects a component of
#'   the prior of each coordinate (columns) in each state (rows), and the `probability`
#'   of the states. By default the components are independent.
#' @param draws Number of points at which the other coordinates are averaged. They are divided
#'   among the states, and each state has at least 64, or up to 1024 if there are few states.
#' @param model,program A compiled model and its [bt_program()], or a list with its `expressions`.
#' @param nodes Names of derived quantities or coordinates that determine the value.
#' @param event Optional function of a logical matrix with the included gates
#'   in its columns that selects the rows to condition on.
#' @param constant Named values of coordinates on which the quantity does not depend, such as
#'   a residual standard deviation with an improper prior that cancels.
#'
#' @details
#' The density is the average over the other coordinates of the exact density along
#' one coordinate at a time, without a kernel estimate. The points of this average are random,
#' so that a seed is needed for the same result. The standard errors of the density
#' and of the probabilities are reported. A density can be zero or infinite at the ends of the
#' support, such as a standard deviation of zero, where this average does
#' not show it.
#'
#' `bt_node_law()` finds the coordinates behind the nodes and the joint prior of their
#' gates. It refuses coordinates with a joint prior with a
#' `BayesTools_linear_target_unavailable` error.
#'
#' @returns A function of thresholds. It returns a list with the `density` of the
#'   continuous part, the probabilities `below` and `above`, the probability `atom` of
#'   the threshold itself, the `error` of the density and the `tail_error` of `below` and `above`. Its attribute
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
  size <- lengths(lapply(laws, `[[`, "laws"))
  component <- states$component
  if (!is.matrix(component) || !is.numeric(component) || ncol(component) != length(laws) || length(states$probability) != nrow(component) ||
      !all(component %in% seq_len(max(size))) || any(component > rep(size, each = nrow(component))) ||
      !is.numeric(states$probability) || any(!is.finite(states$probability) | states$probability < 0) || !any(states$probability > 0)) {
    .model_stop("Supply one component of each prior and one probability for each state.")
  }
  mass <- states$probability / sum(states$probability)
  least <- max(64, min(1024, 32768 / sum(mass > 0)))
  parts <- lapply(which(mass > 0), function(s) {
    own <- Map(function(law, k) law$laws[[k]], laws, component[s, ])
    c(.derived_state(value, own, max(least, draws * mass[s])), list(mass = mass[s]))
  })
  parts <- Filter(function(part) !is.null(part$values), parts)
  if (!length(parts)) .model_stop("The quantity is undefined in every state.", "BayesTools_linear_target_unavailable")
  mass <- vapply(parts, `[[`, 0, "mass")
  mass <- mass / sum(mass)
  structure(function(at) {
    if (!is.numeric(at) || !length(at) || anyNA(at)) .model_stop("Supply numeric thresholds.")
    out <- vapply(at, function(t) {
      own <- vapply(parts, .derived_at, numeric(6L), t = t)
      c(drop(own[1:4, , drop = FALSE] %*% mass), sqrt(drop(own[5:6, , drop = FALSE]^2 %*% mass^2)))
    }, numeric(6L))
    stats::setNames(lapply(1:6, function(i) out[i, ]), c("density", "below", "above", "atom", "error", "tail_error"))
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
  size <- ceiling(n / 16)
  n <- 16L * size
  batch <- rep(1:16, each = size)
  d <- length(free)
  x <- matrix(rep(vapply(laws, `[[`, 0, "lower"), each = n), n, dimnames = list(NULL, names(laws)))
  logit <- matrix(0, n, d)
  # Square roots of primes are the steps of the sequence.
  primes <- Filter(function(k) all(k %% seq_len(floor(sqrt(k)))[-1L] != 0), 2:max(30, 12 * d))
  for (j in seq_len(d)) {
    u <- (rep(seq_len(size), 16L) * sqrt(primes[j]) + stats::runif(16L)[batch]) %% 1
    logit[, j] <- stats::qlogis(pmin(pmax(u, 1e-12), 1 - 1e-12))
    x[, free[j]] <- bt_quantile(laws[[free[j]]], stats::plogis(logit[, j]))
  }
  values <- value(x)
  if (all(is.na(values))) return(NULL)
  if (anyNA(values)) .model_stop("The quantity is undefined for a part of the values of its coordinates.", "BayesTools_linear_target_unavailable")
  # The quantity in some rows at other logits of the coordinate j
  along <- function(rows, j, at) {
    own <- x[rows, , drop = FALSE]
    own[, free[j]] <- bt_quantile(laws[[free[j]]], stats::plogis(at))
    value(own)
  }
  some <- unique(round(seq(1, n, length.out = 64L)))
  move <- vapply(seq_len(d), function(j) {
    own <- vapply(c(-3, -.85, 0, .85, 3), function(at) along(some, j, rep(at, length(some))), numeric(length(some)))
    range <- apply(own, 1L, max) - apply(own, 1L, min)
    mean(range > 1e-10 * max(abs(own), 1e-300, na.rm = TRUE), na.rm = TRUE) * mean(pmin(range, 1e300), na.rm = TRUE)
  }, 0)
  # A sign only moves the quantity by a jump, which has no density along its line.
  jump <- vapply(seq_len(d), function(j) move[j] > 0 && all(vapply(c(-3, -.85, .85, 3), function(at) {
    near <- abs(along(some, j, rep(at + 1e-3, length(some))) - along(some, j, rep(at, length(some))))
    mean(near > 1e-10 * max(abs(values), 1e-300), na.rm = TRUE) < .02
  }, NA)), NA)
  move[jump] <- 0
  paths <- utils::head(order(-move), 4L)
  paths <- paths[move[paths] > 1e-3 * max(move, 0)]
  if (!length(paths)) return(list(values = values[1L]))
  if (max(tabulate(match(values, values))) > max(2, n / 100)) {
    .model_stop("The quantity has one value for a part of the values of its coordinates.", "BayesTools_linear_target_unavailable")
  }
  grid <- seq(-14, 14, length.out = 49L)
  lines <- lapply(paths, function(j) {
    nodes <- matrix(rep(grid, each = n), n)
    own <- vapply(grid, function(at) along(seq_len(n), j, rep(at, n)), numeric(n))
    .turning_nodes(nodes, own, function(rows, at) along(rows, j, at))
  })
  list(values = values, batch = batch, logit = logit, paths = paths, along = along, lines = lines,
       slopes = function(rows, logit) vapply(paths, function(j) {
         at <- function(shift) {
           own <- x[rows, , drop = FALSE]
           for (k in paths) own[, free[k]] <- bt_quantile(laws[[free[k]]], stats::plogis(logit[, k] + shift * (k == j)))
           value(own)
         }
         (at(1e-4) - at(-1e-4)) / (stats::plogis(logit[, j] + 1e-4) - stats::plogis(logit[, j] - 1e-4))
       }, numeric(length(rows))))
}

# Move the nodes next to a turning point of their line to this point, by golden sections
# See `bt_derived_law()` for the model and derivation.
.turning_nodes <- function(nodes, values, along) {
  n <- nrow(nodes)
  grid <- ncol(nodes)
  step <- values[, -1L, drop = FALSE] - values[, -grid, drop = FALSE]
  noise <- 1e-12 * abs(values[, -c(1L, grid), drop = FALSE])
  before <- step[, -(grid - 1L), drop = FALSE]
  after <- step[, -1L, drop = FALSE]
  turn <- which(before * after < 0 & abs(before) > noise & abs(after) > noise)
  if (length(turn)) {
    at <- turn + n
    row <- (turn - 1L) %% n + 1L
    sign <- sign(before[turn])
    a <- nodes[at - n]
    b <- nodes[at + n]
    ratio <- (sqrt(5) - 1) / 2
    left <- b - ratio * (b - a)
    right <- a + ratio * (b - a)
    fl <- sign * along(row, left)
    fr <- sign * along(row, right)
    for (k in 1:24) {
      low <- is.na(fl) | !is.na(fr) & fl < fr
      a <- ifelse(low, left, a)
      b <- ifelse(low, b, right)
      new <- ifelse(low, a + ratio * (b - a), b - ratio * (b - a))
      f <- sign * along(row, new)
      old <- ifelse(low, right, left)
      fo <- ifelse(low, fr, fl)
      left <- ifelse(low, old, new)
      fl <- ifelse(low, fo, f)
      right <- ifelse(low, new, old)
      fr <- ifelse(low, f, fo)
    }
    best <- ifelse(fl > fr, left, right)
    f <- pmax(fl, fr)
    better <- which(f > sign * values[at])
    nodes[at[better]] <- best[better]
    values[at[better]] <- (sign * f)[better]
    # Two turning points in one cell can change places.
    wrong <- which(rowSums(nodes[, -1L] <= nodes[, -grid]) > 0)
    if (length(wrong)) {
      order <- t(apply(nodes[wrong, , drop = FALSE], 1L, order))
      index <- cbind(rep(wrong, grid), c(order))
      nodes[wrong, ] <- nodes[index]
      values[wrong, ] <- values[index]
    }
  }
  list(logit = nodes, values = values)
}

# The density, tails and atom of one state at a threshold with the errors of the density and tails
# See `bt_derived_law()` for the model and derivation.
.derived_at <- function(part, t) {
  if (is.null(part$lines)) {
    on <- abs(part$values - t) <= 1e-9 * max(1, abs(t))
    return(c(0, !on && part$values < t, !on && part$values > t, on, 0, 0))
  }
  n <- length(part$values)
  k <- length(part$lines)
  height <- below <- numeric(n)
  for (i in seq_len(k)) {
    line <- part$lines[[i]]
    grid <- ncol(line$values)
    under <- line$values < t
    first <- under[, -grid, drop = FALSE]
    last <- under[, -1L, drop = FALSE]
    # The ends of the grid stand for the tails beyond them.
    p <- cbind(0, stats::plogis(line$logit[, -c(1L, grid), drop = FALSE]), 1)
    share <- (first & last) * (p[, -1L, drop = FALSE] - p[, -grid, drop = FALSE])
    share[is.na(share)] <- 0
    crossing <- which(first != last & is.finite(line$values[, -grid]) & is.finite(line$values[, -1L]))
    if (length(crossing)) {
      row <- (crossing - 1L) %% n + 1L
      root <- .line_root(function(rows, at) part$along(row[rows], part$paths[i], at) - t, line$logit[crossing], line$logit[crossing + n],
                         line$values[crossing] - t, line$values[crossing + n] - t)
      u <- stats::plogis(root)
      share[crossing] <- ifelse(first[crossing], u - p[crossing], p[crossing + n] - u)
      logit <- part$logit[row, , drop = FALSE]
      logit[, part$paths[i]] <- root
      slope <- matrix(part$slopes(row, logit), length(row))
      add <- abs(slope[, i]) / rowSums(slope^2)
      add[!is.finite(add)] <- 0
      add <- rowsum(add, row)
      own <- as.integer(rownames(add))
      height[own] <- height[own] + add[, 1L]
    }
    below <- below + rowSums(share) / k
  }
  error <- function(x) stats::sd(rowsum(x, part$batch)[, 1L] / tabulate(part$batch)) / 4
  # Rows that no sequence has can hold a small probability.
  unseen <- if (ncol(part$logit) > 1L) .1 / n else 0
  c(mean(height), mean(below), 1 - mean(below), 0, error(height), max(error(below), unseen))
}

# The roots between pairs of points with values of different signs, by regula falsi in
# which an end that stays gets half of its weight, and by halving where this is slow
# See `bt_derived_law()` for the model and derivation.
.line_root <- function(f, a, b, fa, fb) {
  out <- ifelse(fa == 0, a, b)
  open <- which(fa != 0 & fb != 0)
  for (step in 1:80) {
    if (!length(open)) break
    at <- if (step %% 6L) (a[open] * fb[open] - b[open] * fa[open]) / (fb[open] - fa[open]) else (a[open] + b[open]) / 2
    value <- f(open, at)
    out[open] <- at
    same <- (value > 0) == (fa[open] > 0)
    left <- open[same]
    right <- open[!same]
    a[left] <- at[same]
    fb[left] <- fb[left] / 2
    fa[left] <- value[same]
    b[right] <- at[!same]
    fa[right] <- fa[right] / 2
    fb[right] <- value[!same]
    open <- open[!is.na(value) & value != 0 & abs(b[open] - a[open]) > 1e-12]
  }
  out
}

#' @rdname bt_derived_law
#' @order 2
bt_node_law <- function(model, program, nodes, value, event = NULL, draws = 16384L, constant = numeric()) {
  unavailable <- function(...) .model_stop(paste0(...), "BayesTools_linear_target_unavailable")
  if (!inherits(model, "bt_model") || !is.list(program$expressions)) .model_stop("Supply a compiled model and its program.")
  if (!is.character(nodes) || !length(nodes) || anyNA(nodes) || !is.function(value)) .model_stop("Name the nodes and supply a function of them.")
  # The program calls the coordinates of the design by their position.
  alias <- stats::setNames(as.character(model$design$ids), paste0("coefficient", seq_along(model$design$ids), recycle0 = TRUE))
  used <- .program_inputs(program, nodes)
  used <- ifelse(used %in% names(alias), alias[used], used)
  program <- list(expressions = program$expressions[names(program$expressions) %in% used])
  ids <- setdiff(used, names(program$expressions))
  if (!is.numeric(constant) || length(constant) && !.valid_ids(names(constant)) || any(!is.finite(constant))) .model_stop("Name the finite values of 'constant'.")
  constant <- constant[intersect(names(constant), ids)]
  ids <- setdiff(ids, names(constant))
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
    x <- cbind(x, matrix(rep(constant, each = nrow(x)), nrow(x), dimnames = list(NULL, names(constant))))
    value(mget(nodes, envir = .program_env(program, x, model$design, check = FALSE)))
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
