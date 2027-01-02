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
#'    Evaluate \eqn{h} on a grid of the logit of \eqn{u_i}, whose origin differs between the rows, with its slopes. A cell
#'    with slopes of both signs at its ends has a turning point, and one has two if the cubic with the same slopes and ends
#'    has. Add them as nodes, so that a cell holds at most one crossing. Solve it by regula falsi to
#'    rounding and take central differences in the logits there. Turning points closer than that are missed in some rows only
#'    and enter the error.
#' 4. The length of \eqn{\{u_i: h(u)<t\}} on each line gives the tails.
#' 5. A state in which \eqn{h} is constant is a point. This is decided at values all over the support of the
#'    coordinates, since \eqn{h} can hardly vary where the prior is: the correlation \eqn{-k b/\sqrt{a^2+k^2b^2}} of an intercept
#'    and a slope at a distant origin \eqn{k} is close to, but not, -1. Values of \eqn{h} in the rows of the prior that
#'    differ also show that it is not constant. One in which \eqn{h} only jumps, such as
#'    \eqn{\pm c}, has several points, whose probabilities are the shares of the rows. States in
#'    which \eqn{g} is undefined are left out, and the others share the
#'    probability. A state in which \eqn{g} is undefined in a part of the cube only is refused,
#'    and so is one that has a density and a point.
#' 6. The means of the 16 sequences are independent and unbiased. Their
#'    standard error is the error of a state. States have independent shifts, so that
#'    their errors add up as variances. With several free coordinates the error of a probability from
#'    \eqn{n} rows is at least \eqn{1/(10n)}, as rare rows can be missing from all sequences.
#'    The probabilities of the states of up to ten gates are exact. Those of more gates are proportions of \eqn{N} draws,
#'    which add the variance of \eqn{f_s} between the states divided by the number of draws in which \eqn{g} is defined.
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
#'   state it must be defined for all values or none, and have only values of positive
#'   probability, such as a constant, or none. For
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
#' @param constant Named values that coordinates have in all models that include them, instead of their priors. An
#'   example is a residual standard deviation with an improper prior that cancels from the quantity.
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
#'   marks the points of the prior. Its attribute `constant` is a function of a matrix of draws of the
#'   coordinates, and for `bt_node_law()` also of the included gates. It returns the quantity in the draws whose
#'   components of the priors make it constant and `NA` in the others. The attribute `states` of `bt_node_law()` has the
#'   included gates of the possible models in the rows of `open`, with their `probability`.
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
  constant <- .constant_rows(value, laws)
  parts <- lapply(which(mass > 0), function(s) {
    own <- Map(function(law, k) law$laws[[k]], laws, component[s, ])
    c(.derived_state(value, own, max(least, draws * mass[s])), list(mass = mass[s]))
  })
  parts <- Filter(function(part) !is.null(part$values), parts)
  # Draws of states in which the quantity is undefined do not count.
  drawn_states <- if (!is.null(states$draws)) states$draws * sum(vapply(parts, `[[`, 0, "mass"))
  if (!length(parts)) .model_stop("The quantity is undefined in every state.", "BayesTools_linear_target_unavailable")
  mass <- vapply(parts, `[[`, 0, "mass")
  mass <- mass / sum(mass)
  structure(function(at) {
    if (!is.numeric(at) || !length(at) || anyNA(at)) .model_stop("Supply numeric thresholds.")
    out <- vapply(at, function(t) {
      own <- vapply(parts, .derived_at, numeric(6L), t = t)
      mean <- drop(own[1:4, , drop = FALSE] %*% mass)
      # Drawn states have proportions instead of their probabilities.
      drawn <- if (is.null(drawn_states)) numeric(4L) else drop((own[1:4, , drop = FALSE] - mean)^2 %*% mass) / drawn_states
      c(mean, sqrt(drop(own[5:6, , drop = FALSE]^2 %*% mass^2) + c(drawn[1L], max(drawn[-1L]))))
    }, numeric(6L))
    stats::setNames(lapply(1:6, function(i) unname(out[i, ])), c("density", "below", "above", "atom", "error", "tail_error"))
  }, nodes = data.frame(value = unlist(lapply(parts, `[[`, "values")),
                        mass = unlist(Map(function(part, p) {
                          p * if (is.null(part$lines)) colMeans(part$shares) else rep(1 / length(part$values), length(part$values))
                        }, parts, mass)),
                        atom = rep(vapply(parts, function(part) is.null(part$lines), NA), lengths(lapply(parts, `[[`, "values")))),
  constant = constant)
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

# The value of the quantity in rows of its coordinates whose component of the prior makes it
# constant, and NA in the others. A coordinate at a point of its prior has this component.
# See `bt_derived_law()` for the model and derivation.
.constant_rows <- function(value, laws) function(x) {
  points <- vapply(names(laws), function(id) {
    own <- unlist(lapply(Filter(function(law) law$distribution == "point", laws[[id]]$laws), `[[`, "lower"))
    if (!id %in% colnames(x)) return(rep(if (length(own) == 1L && length(laws[[id]]$laws) == 1L) own else NA_real_, nrow(x)))
    at <- x[, id]
    for (point in own) at[which(abs(at - point) <= 1e-12 * max(1e-300, abs(point)))] <- point
    ifelse(at %in% own, at, NA_real_)
  }, numeric(nrow(x)))
  points <- matrix(points, nrow(x), length(laws), dimnames = list(NULL, names(laws)))
  key <- apply(points, 1L, paste, collapse = " ")
  first <- which(!duplicated(key))
  vapply(first, function(row) .constant_value(value, laws, points[row, ]), 0)[match(key, key[first])]
}

# The quantity with some coordinates fixed if it does not depend on the others, NA otherwise.
# It is evaluated all over their support, because it can hardly vary where their prior is, and
# where the prior is, as 'values' if these are known.
# See `bt_derived_law()` for the model and derivation.
.constant_value <- function(value, laws, fixed, values = NULL) {
  n <- 64L
  x <- matrix(rep(fixed, each = n), n, dimnames = list(NULL, names(laws)))
  likely <- matrix(rep(fixed, each = 1024L), 1024L, dimnames = list(NULL, names(laws)))
  primes <- Filter(function(k) all(k %% seq_len(floor(sqrt(k)))[-1L] != 0), 2:max(30, 12 * length(laws)))
  for (j in which(is.na(fixed))) {
    free <- Filter(function(law) law$distribution != "point", laws[[j]]$laws)
    lower <- min(vapply(free, `[[`, 0, "lower"))
    upper <- max(vapply(free, `[[`, 0, "upper"))
    u <- (seq_len(n) * sqrt(primes[j])) %% 1
    # Larger sizes of a log SD would exceed the range of numbers in parts of the quantity.
    size <- 10^(6 * u - 4)
    x[, j] <- if (is.finite(lower) && is.finite(upper)) lower + (upper - lower) * stats::plogis(8 * u - 4) else
      if (is.finite(lower)) lower + size else if (is.finite(upper)) upper - size else size * rep_len(c(-1, 1, 1, -1, 1), n)
    if (is.null(values)) {
      k <- rep_len(seq_along(free), nrow(likely))
      u <- (seq_len(nrow(likely)) * sqrt(primes[j])) %% 1
      for (i in seq_along(free)) likely[k == i, j] <- bt_quantile(free[[i]], u[k == i])
    }
  }
  out <- value(x)
  # A quantity can be undefined at far values.
  out <- out[is.finite(out)]
  if (length(out) < n / 2) return(NA_real_)
  varies <- function(out) diff(range(out)) > 1e-10 * max(abs(out))
  if (varies(out)) return(NA_real_)
  near <- if (is.null(values)) value(likely) else values
  if (anyNA(near) || varies(c(out, near))) NA_real_ else signif(out[1L], 14L)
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
  constant <- .constant_value(value, lapply(laws, .law_components), vapply(laws, function(law) if (law$distribution == "point") law$lower else NA_real_, 0), values)
  if (!is.na(constant)) return(list(values = constant, shares = matrix(1, 16L)))
  quantile <- lapply(laws[free], .logit_quantile)
  # The quantity in some rows at other logits of the coordinate j
  along <- function(rows, j, at) {
    own <- x[rows, , drop = FALSE]
    own[, free[j]] <- quantile[[j]](at)
    value(own)
  }
  some <- unique(round(seq(1, n, length.out = 64L)))
  move <- vapply(seq_len(d), function(j) {
    own <- vapply(c(-3, -.85, 0, .85, 3), function(at) along(some, j, rep(at, length(some))), numeric(length(some)))
    range <- apply(own, 1L, max) - apply(own, 1L, min)
    mean(range > 1e-14 * max(abs(own), 1e-300, na.rm = TRUE), na.rm = TRUE) * mean(pmin(range, 1e300), na.rm = TRUE)
  }, 0)
  # A sign only moves the quantity by a jump, which has no density along its line.
  jump <- vapply(seq_len(d), function(j) move[j] > 0 && all(vapply(c(-3, -.85, .85, 3), function(at) {
    near <- abs(along(some, j, rep(at + 1e-3, length(some))) - along(some, j, rep(at, length(some))))
    mean(near > max(1e-9 * move[j], 2e-15 * max(abs(values)), 1e-300), na.rm = TRUE) < .02
  }, NA)), NA)
  move[jump] <- 0
  paths <- utils::head(order(-move), 4L)
  paths <- paths[move[paths] > 1e-3 * max(move, 0)]
  if (!length(paths)) {
    # Values that only jump are points with the shares of the rows as their probabilities.
    key <- signif(values, 10)
    points <- unique(key)
    if (length(points) == 1L) .model_stop("The quantity varies less than its rounding error.", "BayesTools_linear_target_unavailable")
    return(list(values = values[match(points, key)], shares = table(batch, factor(match(key, points), seq_along(points))) / size))
  }
  if (max(tabulate(match(values, values))) > max(2, n / 100)) {
    .model_stop("The quantity has one value for a part of the values of its coordinates.", "BayesTools_linear_target_unavailable")
  }
  # Every line has its own grid, so that what a cell hides differs between the rows.
  grid <- seq(-14, 14, length.out = 49L)
  offset <- ((rep(seq_len(size), 16L) * sqrt(primes[d + 1L]) + stats::runif(16L)[batch]) %% 1 - .5) * (grid[2L] - grid[1L])
  lines <- lapply(paths, function(j) {
    nodes <- outer(offset, grid, `+`)
    own <- vapply(seq_along(grid), function(k) along(seq_len(n), j, nodes[, k]), numeric(n))
    .turning_nodes(nodes, own, function(rows, at) along(rows, j, at))
  })
  list(values = values, batch = batch, logit = logit, paths = paths, along = along, lines = lines,
       # The slopes in the probability of each coordinate of 'paths', with the coordinate i at other logits
       slopes = function(rows, i, root) {
         base <- x[rows, , drop = FALSE]
         base[, free[i]] <- quantile[[i]](root)
         vapply(paths, function(j) {
           center <- if (j == i) root else logit[rows, j]
           at <- function(shift) {
             own <- base
             own[, free[j]] <- quantile[[j]](center + shift)
             value(own)
           }
           (at(1e-4) - at(-1e-4)) / (stats::plogis(center + 1e-4) - stats::plogis(center - 1e-4))
         }, numeric(length(rows)))
       })
}

# The quantiles of a law at logits, by splines where these are as good
# See `bt_derived_law()` for the model and derivation.
.logit_quantile <- function(law) {
  exact <- function(at) bt_quantile(law, stats::plogis(at))
  nodes <- seq(-15, 15, by = .01)
  q <- exact(nodes)
  if (any(!is.finite(q))) return(exact)
  curve <- stats::splinefun(nodes, q)
  between <- nodes[-1L] - .005
  check <- exact(between)
  if (any(!is.finite(check)) || any(abs(curve(between) - check) > 1e-8 * (abs(check) + stats::median(abs(check))))) return(exact)
  function(at) {
    out <- curve(at)
    far <- which(abs(at) > 15)
    if (length(far)) out[far] <- exact(at[far])
    out
  }
}

# Add the turning points of the lines to their nodes, by golden sections
# See `bt_derived_law()` for the model and derivation.
.turning_nodes <- function(nodes, values, along) {
  n <- nrow(nodes)
  grid <- ncol(nodes)
  change <- function(after, before) {
    change <- after - before
    change[is.na(change) | abs(change) <= 1e-12 * abs(before)] <- 0
    change
  }
  width <- nodes[1L, 2L] - nodes[1L, 1L]
  slope <- change(vapply(seq_len(grid), function(k) along(seq_len(n), nodes[, k] + 1e-4), numeric(n)), values) * width / 1e-4
  step <- change(values[, -1L, drop = FALSE], values[, -grid, drop = FALSE])
  left <- slope[, -grid, drop = FALSE]
  right <- slope[, -1L, drop = FALSE]
  left[left == 0] <- step[left == 0]
  right[right == 0] <- step[right == 0]
  one <- sign(left) * sign(right) < 0
  # The turning points of the cubic with these slopes and ends, as fractions of the cell
  linear <- 3 * step - 2 * left - right
  square <- 3 * (left + right - 2 * step)
  root <- sqrt(pmax(0, linear^2 - square * left))
  before <- pmin((-linear - root) / square, (-linear + root) / square)
  after <- pmax((-linear - root) / square, (-linear + root) / square)
  two <- sign(left) * sign(right) > 0 & root > 0 & is.finite(before) & is.finite(after) & before > 0 & after < 1
  left <- sign(left)
  # The largest value of the quantity times 'sign' between two logits
  largest <- function(row, a, b, sign) {
    ratio <- (sqrt(5) - 1) / 2
    low <- b - ratio * (b - a)
    high <- a + ratio * (b - a)
    fl <- sign * along(row, low)
    fh <- sign * along(row, high)
    for (k in 1:28) {
      up <- is.na(fl) | !is.na(fh) & fl < fh
      a <- ifelse(up, low, a)
      b <- ifelse(up, b, high)
      new <- ifelse(up, a + ratio * (b - a), b - ratio * (b - a))
      f <- sign * along(row, new)
      old <- ifelse(up, high, low)
      fo <- ifelse(up, fh, fl)
      low <- ifelse(up, old, new)
      fl <- ifelse(up, fo, f)
      high <- ifelse(up, new, old)
      fh <- ifelse(up, f, fo)
    }
    best <- is.na(fl) | !is.na(fh) & fl < fh
    list(logit = ifelse(best, high, low), value = sign * ifelse(best, fh, fl))
  }
  out <- lapply(seq_len(grid), function(k) {
    own <- list(logit = nodes[, k], value = values[, k])
    rows <- if (k < grid) which(one[, k] | two[, k])
    if (!length(rows)) return(list(own))
    # The other rows have the node twice.
    first <- second <- own
    end <- ifelse(two[rows, k], after[rows, k], 1)
    found <- largest(rows, nodes[rows, k], nodes[rows, k] + end * (nodes[rows, k + 1L] - nodes[rows, k]), left[rows, k])
    first$logit[rows] <- second$logit[rows] <- found$logit
    first$value[rows] <- second$value[rows] <- found$value
    again <- which(two[, k])
    if (!length(again)) return(list(own, first))
    found <- largest(again, first$logit[again], nodes[again, k + 1L], -left[again, k])
    second$logit[again] <- found$logit
    second$value[again] <- found$value
    list(own, first, second)
  })
  out <- unlist(out, recursive = FALSE)
  list(logit = matrix(unlist(lapply(out, `[[`, "logit")), n), values = matrix(unlist(lapply(out, `[[`, "value")), n))
}

# The density, tails and atom of one state at a threshold with the errors of the density and tails
# See `bt_derived_law()` for the model and derivation.
.derived_at <- function(part, t) {
  if (is.null(part$lines)) {
    on <- abs(part$values - t) <= 1e-9 * max(1, abs(t))
    share <- cbind(below = rowSums(part$shares[, !on & part$values < t, drop = FALSE]),
                   above = rowSums(part$shares[, !on & part$values > t, drop = FALSE]))
    return(c(0, colMeans(share), 1 - sum(colMeans(share)), 0, max(apply(share, 2L, stats::sd)) / 4))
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
      slope <- matrix(part$slopes(row, part$paths[i], root), length(row))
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
    open <- open[!is.na(value) & value != 0 & abs(b[open] - a[open]) > 1e-9]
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
  if (!all(ids %in% names(model$priors))) unavailable("The quantity depends on parameters without a prior.")
  if (any(ids %in% model$structured$ids)) unavailable("The quantity depends on a joint prior of several coefficients.")
  owner <- function(ids) ifelse(ids %in% names(model$aliases), unname(model$aliases[ids]), ids)
  owners <- owner(ids)
  own <- unique(owners)
  priors <- as.list(model$priors)
  priors[owner(names(constant))] <- lapply(unname(constant), function(at) prior("point", list(at)))
  gates <- .gate_states(model, intersect(model$groups[own], names(model$gates)), event)
  # A gated coordinate has the components of its prior, and then those of its null.
  laws <- lapply(stats::setNames(nm = own), function(id) {
    gated <- model$groups[[id]] %in% colnames(gates$open) && !is.null(model$nulls[[id]])
    sides <- c(list(.law_components(priors[[id]])), if (gated) list(.law_components(model$nulls[[id]])))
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
  states <- list(component = do.call(rbind, lapply(states, `[[`, "component")), probability = unlist(lapply(states, `[[`, "probability")), draws = gates$draws)
  column <- match(owners, own)
  law <- bt_derived_law(function(x) {
    x <- x[, column, drop = FALSE]
    colnames(x) <- ids
    value(mget(nodes, envir = .program_env(program, x, model$design, check = FALSE)))
  }, laws, states, draws)
  constant <- attr(law, "constant")
  # A coordinate of a closed gate is at the point of its null.
  attr(law, "constant") <- function(draws, events) {
    x <- vapply(own, function(id) {
      at <- if (id %in% colnames(draws)) draws[, id] else rep(NA_real_, nrow(draws))
      gate <- model$groups[[id]]
      if (!gate %in% colnames(events)) return(at)
      null <- if (length(laws[[id]]$sides) == 2L) .law_components(model$nulls[[id]])$laws
      if (length(null) == 1L && null[[1L]]$distribution == "point") at[events[, gate] == 0] <- null[[1L]]$lower
      at
    }, numeric(nrow(draws)))
    constant(matrix(x, nrow(draws), length(own), dimnames = list(NULL, own)))
  }
  attr(law, "states") <- gates[c("open", "probability")]
  law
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
# The states of more than ten gates are drawn, and 'draws' is the number of those with the event.
# See `bt_derived_law()` for the model and derivation.
.gate_states <- function(model, names, event = NULL) {
  joints <- Filter(function(joint) any(names %in% joint$gates), .gate_priors(model))
  single <- setdiff(names, unlist(lapply(joints, `[[`, "gates")))
  n <- NULL
  if (length(names) <= 10L) {
    open <- if (length(names)) as.matrix(expand.grid(rep(list(c(TRUE, FALSE)), length(names)))) else matrix(logical(), 1L, 0L)
    colnames(open) <- names
    probability <- exp(.gate_log_mass(model, open))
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
  list(open = open[keep, , drop = FALSE], probability = probability[keep] / sum(probability[keep]), draws = if (!is.null(n)) n * sum(probability[keep]))
}
