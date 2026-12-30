# Laws of quantities that an R-squared budget determines. With the total r,
# the variance of a part in units of the residual variance is
#   v = r / (1 - r) * B_1 * ... * B_k
# with independent shares B_i on (0, 1). An SD is scale * sqrt(v), a
# coefficient scale * sqrt(v) * u, where u is one coordinate of a uniform
# direction (kernel "exact"), a standard Normal or a Laplace variable with
# unit variance. All but the innermost factor are integrated on nested
# double-exponential rules.
.de_rule <- function(step, reach) {
  t <- step * seq(-ceiling(reach[1L] / step), ceiling(reach[2L] / step))
  g <- pi * sinh(t)
  low <- -log1p(exp(-g))
  high <- -log1p(exp(g))
  list(log_low = low, log_high = high, log_weight = log(step * pi * cosh(t)) + low + high)
}

# How far a rule extends: to a negligible mass of a density ~ x^(order - 1)
# at both ends, and at the lower one to the smallest threshold, exp(-span).
.de_reach <- function(order, span) asinh(pmax(40 / pmin(order, 1), c(span + 5, 0)) / pi)

# A factor on (0, 1)
.share_factor <- function(law, span = 0) {
  if (.law_scalar(law)) law <- prior("point", list(law))
  .probability_law(law, "shares", scalar = FALSE)
  context <- .law_context(law)
  beta <- identical(law$distribution, "beta") && law$lower == 0 && law$upper == 1
  order <- if (context$point) c(1, 1) else c(.conv_end_order(law, "lower"), .conv_end_order(law, "upper"))
  list(law = law, point = context$point, value = if (context$point) law$lower, reach = .de_reach(order, span), span = span,
       shapes = if (beta) unlist(law$parameters[c("alpha", "beta")], use.names = FALSE), context = context,
       order = if (context$point || law$lower > 0) Inf else order[1L])
}

# Beta(a, b) * Beta(a + b, c) = Beta(a, b + c)
.absorb_shares <- function(factors) {
  repeat {
    shapes <- lapply(factors, `[[`, "shapes")
    pair <- NULL
    for (i in seq_along(factors)) for (j in seq_along(factors)) {
      if (i != j && is.null(pair) && !is.null(shapes[[i]]) && !is.null(shapes[[j]]) &&
          abs(sum(shapes[[i]]) - shapes[[j]][1L]) < 1e-12 * shapes[[j]][1L]) pair <- c(i, j)
    }
    if (is.null(pair)) return(factors)
    law <- prior("beta", list(shapes[[pair[1L]]][1L], shapes[[pair[1L]]][2L] + shapes[[pair[2L]]][2L]))
    factors <- c(factors[-pair], list(.share_factor(law, factors[[pair[1L]]]$span)))
  }
}

# Nodes of a factor on (from, to): their logs, or log odds, and weights
.share_nodes <- function(factor, step, from = factor$law$lower, to = factor$law$upper, width = to - from, odds = FALSE) {
  n <- length(from)
  if (!is.null(factor$nodes)) return(lapply(factor$nodes, function(v) matrix(v, n, length(v), byrow = TRUE)))
  rule <- .de_rule(step, factor$reach)
  low <- rep(rule$log_low, each = n)
  high <- rep(rule$log_high, each = n)
  k <- length(rule$log_low)
  # The distances to 0 and 1 are exact at the ends of the support.
  x <- from + width * exp(low)
  log_x <- ifelse(rep(from == 0, k), log(width) + low, log(x))
  log_y <- ifelse(rep(to == 1, k), log(width) + high, log1p(-x))
  law <- factor$law
  density <- if (!is.null(factor$shapes)) {
    (factor$shapes[1L] - 1) * log_x + (factor$shapes[2L] - 1) * log_y - lbeta(factor$shapes[1L], factor$shapes[2L])
  } else .conv_log_density(law, factor$context, x, x - law$lower, law$upper - x)
  weight <- ifelse(rep(width > 0, k), exp(density + log(width) + rep(rule$log_weight, each = n)), 0)
  shape <- function(v) matrix(v, n, k)
  list(log_x = shape(if (odds) log_x - log_y else log_x), weight = shape(weight))
}

# One rule for the product of two shares: its density at y is the integral of
# f_1(b) f_2(y / b) / b over b in (y, 1). Both are untruncated Beta laws.
.pair_factor <- function(one, two, step) {
  order <- c(min(one$order, two$order), 1)
  reach <- .de_reach(order, one$span)
  rule <- .de_rule(step, reach)
  y <- exp(rule$log_low)
  nodes <- .share_nodes(one, step, y, rep(1, length(y)), exp(rule$log_high))
  log_ratio <- rule$log_low - nodes$log_x
  inner <- .de_rule(step, one$reach)
  log_rest <- rule$log_high + rep(inner$log_low, each = length(y)) - nodes$log_x
  log_density <- (two$shapes[1L] - 1) * log_ratio + (two$shapes[2L] - 1) * log_rest - lbeta(two$shapes[1L], two$shapes[2L])
  density <- rowSums(nodes$weight * exp(as.vector(log_density) - nodes$log_x))
  list(point = FALSE, order = order[1L], reach = reach, law = list(lower = 0, upper = 1),
       nodes = list(log_x = rule$log_low, weight = density * exp(rule$log_weight)))
}

.share_below <- function(factor, at) {
  if (!is.null(factor$shapes)) return(stats::pbeta(pmin(at, 1), factor$shapes[1L], factor$shapes[2L]))
  out <- as.numeric(at >= 1)
  inside <- at < 1
  if (any(inside)) out[inside] <- bt_law_probability(factor$law, at[inside])$below
  out
}

# P(r / (1 - r) < exp(log_y)) and the density at this value
.odds_law <- function(factor, log_y) {
  if (!is.null(factor$shapes)) {
    a <- factor$shapes[1L]
    b <- factor$shapes[2L]
    low <- log_y < 0
    below <- above <- numeric(length(log_y))
    r <- stats::plogis(log_y[low])
    below[low] <- stats::pbeta(r, a, b)
    above[low] <- stats::pbeta(r, a, b, lower.tail = FALSE)
    s <- stats::plogis(-log_y[!low])
    below[!low] <- stats::pbeta(s, b, a, lower.tail = FALSE)
    above[!low] <- stats::pbeta(s, b, a)
    log_density <- a * stats::plogis(log_y, log.p = TRUE) + b * stats::plogis(-log_y, log.p = TRUE) - lbeta(a, b) - log_y
  } else {
    r <- stats::plogis(log_y)
    value <- bt_law_probability(factor$law, r)
    below <- value$below
    above <- value$above
    log_density <- log(value$density) + 2 * stats::plogis(-log_y, log.p = TRUE)
  }
  list(log_density = log_density, below = below, above = above)
}

# The law of v, or with 'realized' of
#   r S / (1 - r + r S) * B_1 * ... * B_k, S the 'retained' share,
# at positive thresholds. A kernel multiplies v by the square of a Normal or
# Laplace variable. Each step integrates one factor and replaces a threshold
# by those of the remaining ones: 'x' holds their logs, 'jacobian' the logs
# of their derivatives.
.variance_law <- function(total, shares, at, step, retained = NULL, realized = FALSE, kernel = "exact") {
  n <- length(at)
  x <- log(at)
  points <- vapply(shares, `[[`, NA, "point")
  constant <- sum(log(vapply(shares[points], `[[`, 0, "value")))
  shares <- shares[!points]
  if (total$point) {
    r <- total$value
    constant <- constant + if (realized) log(r) else stats::qlogis(r)
  }
  x <- x - constant
  jacobian <- rep(-constant, n)
  weight <- rep(1, n)
  owner <- seq_len(n)
  below <- numeric(n)
  add <- function(value) as.vector(tapply(value, factor(owner, seq_len(n)), sum, default = 0))
  # 'rest' are the factors that remain. Their product has a law with a kink
  # at every product of their finite positive ends, and none above the
  # largest one: the integral is split there.
  expand <- function(factor, rest, odds = FALSE) {
    # No value of the other factors can be at a threshold outside of the support.
    if (!length(x)) return()
    kinks <- if (kernel == "exact") Reduce(function(a, b) as.vector(outer(a, b, `+`)), rest, 0)
    kinks <- sort(unique(kinks), decreasing = TRUE)
    lower <- factor$law$lower
    upper <- factor$law$upper
    ends <- vapply(kinks, function(k) pmin(pmax(exp(x - k), lower), upper), numeric(length(x)))
    dim(ends) <- c(length(x), length(kinks))
    if (length(kinks)) below <<- below + add(weight * .share_below(factor, ends[, 1L]))
    from <- cbind(if (!length(kinks)) lower, ends)
    to <- cbind(ends[, -1L, drop = FALSE], upper)
    pieces <- lapply(seq_len(ncol(from)), function(j) {
      nodes <- .share_nodes(factor, step, rep_len(from[, j], length(x)), rep_len(to[, j], length(x)), odds = odds)
      k <- ncol(nodes$weight)
      keep <- as.vector(nodes$weight) > 0
      value <- as.vector(nodes$log_x)[keep]
      list(weight = (rep(weight, k) * as.vector(nodes$weight))[keep], jacobian = rep(jacobian, k)[keep] - value,
           x = rep(x, k)[keep] - value, owner = rep(owner, k)[keep])
    })
    bind <- function(field) unlist(lapply(pieces, `[[`, field), use.names = FALSE)
    weight <<- bind("weight")
    jacobian <<- bind("jacobian")
    x <<- bind("x")
    owner <<- bind("owner")
  }
  ends <- function(factor, odds = FALSE) {
    value <- c(factor$law$lower, factor$law$upper)
    if (!odds) return(log(value[value > 0]))
    # An unbounded product has no largest end, unless it has no other either.
    if (all(value %in% 0:1)) numeric() else stats::qlogis(value[value > 0])
  }
  expand_shares <- function(shares, rest) {
    for (j in seq_along(shares)) expand(shares[[j]], c(lapply(shares[-seq_len(j)], ends), rest))
  }
  if (!realized && (kernel != "exact" || !length(ends(total, TRUE)))) repeat {
    full <- which(vapply(shares, function(s) !is.null(s$shapes), NA))
    if (length(shares) < 3L || length(full) < 2L) break
    shares <- c(shares[-full[1:2]], list(.pair_factor(shares[[full[1L]]], shares[[full[2L]]], step)))
  }
  if (kernel != "exact") {
    if (!total$point) expand(total, list(), TRUE)
    expand_shares(shares, list())
    last <- .square_law(kernel, x)
  } else if (total$point && is.null(retained)) {
    if (!length(shares)) return(list(density = numeric(n), below = as.numeric(x > 0)))
    expand_shares(shares[-1L], list(ends(shares[[1L]])))
    if (!length(x)) return(list(density = numeric(n), below = below))
    last <- bt_law_probability(shares[[1L]]$law, pmin(exp(x), 1))
    last$log_density <- ifelse(x < 0, log(last$density), -Inf)
  } else {
    largest <- if (!realized) ends(total, TRUE) else if (!total$point) ends(total) else {
      # The ends of the realized total relative to r
      s <- c(retained$law$lower, retained$law$upper)
      s <- s[s > 0]
      log(s) - log1p(-total$value * (1 - s))
    }
    expand_shares(shares, list(largest))
    if (realized) {
      # The realized value is below y when r / (1 - r) < y / (1 - y) / S.
      open <- x < 0
      below <- below + add(weight * !open)
      if (!any(open)) return(list(density = numeric(n), below = below))
      top <- if (total$point) total$value else 1
      rest <- log1p(-top * exp(x[open]))
      x <- x[open] - rest
      jacobian <- jacobian[open] - 2 * rest
      weight <- weight[open]
      owner <- owner[open]
      if (!is.null(retained) && retained$point) {
        x <- x - log(retained$value)
        jacobian <- jacobian - log(retained$value)
      } else if (!is.null(retained) && !total$point) expand(retained, list(ends(total, TRUE)))
    }
    if (!length(x)) return(list(density = numeric(n), below = below))
    last <- if (total$point) {
      # The odds of r cancel up to 1 - r.
      x <- x + log1p(-total$value)
      jacobian <- jacobian + log1p(-total$value)
      value <- bt_law_probability(retained$law, pmin(exp(x), 1))
      list(below = value$below, log_density = ifelse(x < 0, log(value$density), -Inf))
    } else .odds_law(total, x)
  }
  below <- below + add(weight * last$below)
  log_density <- jacobian + last$log_density
  log_density[is.na(log_density)] <- -Inf
  list(density = add(weight * exp(log_density)), below = below)
}

# Halve the step until two rules agree. Halving about squares the error.
.resolve_variance_law <- function(total, shares, at, retained, realized, kernel) {
  # The factors that are integrated numerically
  shares_open <- Filter(function(s) !s$point, shares)
  outer <- if (kernel != "exact") c(shares_open, if (!total$point) list(total)) else
    if (!total$point) c(shares_open, if (!is.null(retained) && !retained$point) list(retained)) else
    if (is.null(retained)) shares_open[-1L] else shares_open
  if (!realized && !total$point && length(outer) > 3L) outer <- utils::tail(outer, 3L)
  reach <- vapply(outer, function(s) sum(s$reach), 0)
  below <- density <- numeric(length(at))
  open <- seq_along(at)
  previous <- NULL
  for (step in .4 / 2^(0:5)) {
    # A rule for many thresholds is evaluated in parts of bounded size.
    size <- prod(reach / step)
    if (size > 2e6) break
    parts <- split(open, ceiling(seq_along(open) * size / 2e6))
    value <- lapply(parts, function(i) .variance_law(total, shares, at[i], step, retained, realized, kernel))
    value <- list(density = unlist(lapply(value, `[[`, "density"), use.names = FALSE),
                  below = unlist(lapply(value, `[[`, "below"), use.names = FALSE))
    if (!is.null(previous)) {
      done <- is.finite(value$density) & abs(value$below - previous$below) < 5e-4 &
        abs(value$density - previous$density) <= 5e-3 * value$density
      done[is.na(done)] <- FALSE
      below[open[done]] <- value$below[done]
      density[open[done]] <- value$density[done]
      open <- open[!done]
      value <- lapply(value, `[`, !done)
      if (!length(open)) return(list(density = density, below = below))
    }
    previous <- value
  }
  .ordinate_error("The prior law of the variance allocation cannot be resolved.")
}

# The square of a kernel with unit variance at log thresholds
.square_law <- function(kernel, x) {
  z <- exp(x / 2)
  if (kernel == "normal") return(list(log_density = stats::dnorm(z, log = TRUE) - x / 2, below = 1 - 2 * stats::pnorm(-z)))
  list(log_density = -sqrt(2) * z - log(2) / 2 - x / 2, below = -expm1(-sqrt(2) * z))
}

# The density of a coefficient at zero. Near zero the factor with the
# smallest order p < 1/2 dominates and the density is infinite. It is zero
# when every order exceeds 1/2, because sqrt(v) is then nonlocal.
.coefficient_at_zero <- function(total, shares, dimension, kernel) {
  # E(W^(-1/2)) of each factor
  root <- function(factor, odds) {
    if (factor$point) return(if (odds) exp(-stats::qlogis(factor$value) / 2) else factor$value^-0.5)
    if (!is.null(factor$shapes)) {
      a <- factor$shapes[1L]
      b <- factor$shapes[2L]
      return(exp(lbeta(a - .5, b + if (odds) .5 else 0) - lbeta(a, b)))
    }
    nodes <- .share_nodes(factor, .05, odds = odds)
    sum(nodes$weight * exp(-nodes$log_x / 2))
  }
  factors <- c(list(total), shares)
  odds <- c(TRUE, logical(length(shares)))
  order <- vapply(factors, `[[`, 0, "order")
  if (kernel != "exact" || dimension > 1L) {
    if (any(order <= .5)) return(Inf)
    height <- switch(kernel, normal = stats::dnorm(0), laplace = 1 / sqrt(2),
                     exact = exp(-lbeta(.5, (dimension - 1) / 2)))
    return(height * prod(as.numeric(mapply(root, factors, odds))))
  }
  if (all(order > .5)) return(0)
  if (any(order < .5) || sum(order == .5) > 1L) return(Inf)
  own <- factors[[which(order == .5)]]
  if (is.null(own$shapes)) .ordinate_error("The prior density at zero cannot be resolved.")
  exp(-lbeta(.5, own$shapes[2L])) * prod(as.numeric(mapply(root, factors[order > .5], odds[order > .5])))
}

#' Prior law of quantities of an R-squared budget
#'
#' Computes the prior density and probabilities of the quantities that a budget
#' declared with \code{\link{prior_R2}} determines.
#'
#' @param total prior of total R-squared \eqn{r} on the unit interval,
#'   including a possible point law below one. Use a single scalar law.
#' @param at thresholds.
#' @param shares independent laws on the unit interval, or fixed fractions, whose product is the
#'   share of the part in the variance the budget allocates.
#' @param quantity `"sd"` for a standard deviation, `"coefficient"`
#'   for a coefficient, or `"r2"` for the part's contribution to
#'   R-squared. `bt_r2_average()` accepts only `"sd"` and `"r2"`.
#' @param scale positive multiplier of a standard deviation or coefficient.
#' @param dimension number of columns of the coefficient's term under the
#'   exact kernel.
#' @param kernel variance kernel of a coefficient, as in \code{\link{prior_R2}}.
#' @param retained law of the open parts' share \eqn{S} for the realized
#'   R-squared \eqn{r S / (1 - r + r S)}, independent of `shares`. In
#'   `bt_r2_average()` the draws of \eqn{S} that belong to `share`.
#' @param share draws of the part's share of the variance the budget allocates.
#'   Supply at least two draws in the unit interval. With `retained`
#'   supply paired draws with `share` no larger than `retained`.
#'
#' @details
#' With \eqn{B} the product of `shares`, a part has the variance
#' \eqn{v = B r / (1 - r)} in units of the residual variance. A standard
#' deviation is `scale` times \eqn{\sqrt{v}}. A coefficient is
#' `scale` times \eqn{\sqrt{v} u}, where \eqn{u} is one coordinate of a
#' uniform direction in `dimension` dimensions (`"exact"`), or a
#' Normal or Laplace variable with unit variance. A term's share of a
#' Dirichlet allocation with several terms has a Beta law. Its shapes
#' are the term's concentration and the sum of all other concentrations.
#'
#' For `quantity = "r2"` the two functions use different inputs.
#' In `bt_r2_probability()`, `B` is the fraction of the open budget.
#' The contribution is `B * r * S / (1 - r + r * S)`. In `bt_r2_average()`,
#' `share` is the fraction of the original budget. Omit `retained`
#' for a fully retained budget.
#'
#' The density of a coefficient at zero can be zero, finite and positive, or infinite. It is zero for
#' the only column of a term under the exact kernel when all shapes exceed 1/2.
#'
#' The integrals use nested double-exponential rules, refined until two rules
#' agree. A classed error is raised when they do not.
#'
#' `bt_r2_average()` averages the exact law given the shares over draws of
#' them. Use it when the shares are dependent, for example when parts of one
#' term have separate gates. With `retained`, its R-squared is
#' \eqn{r B / (1 - r + r S)} for a draw \eqn{B} of `share`.
#'
#' @returns A list with `density`, `below` and `above`, the
#' probabilities on both sides, and `atom` at each threshold.
#' `bt_r2_average()` adds `error`, the standard error of the density. With
#' a fixed total the draws give only probabilities, and both `density` and
#' `error` are missing. With a continuous total and at least one
#' positive share, the averaged SD density at zero is also missing.
#'
#' @examples
#' # The coefficient of one of three terms with one column
#' bt_r2_probability(prior("beta", list(1, 1)), at = c(.1, .5),
#'                   shares = list(prior("beta", list(1, 2))),
#'                   quantity = "coefficient")
#' @rdname bt_r2_probability
bt_r2_probability <- function(total, at, shares = list(), quantity = "sd", scale = 1, dimension = 1L,
                              kernel = "exact", retained = NULL) {
  if (!is.character(quantity) || length(quantity) != 1L || !quantity %in% c("sd", "coefficient", "r2")) {
    .ordinate_error("Choose 'sd', 'coefficient' or 'r2' for the quantity.")
  }
  if (!is.character(kernel) || length(kernel) != 1L || !kernel %in% c("exact", "normal", "laplace")) {
    .law_error("Choose 'exact', 'normal' or 'laplace' for the variance kernel.")
  }
  if (!is.numeric(at) || !length(at) || anyNA(at) || !.law_scalar(scale) || scale <= 0 ||
      !.law_scalar(dimension) || dimension < 1 || dimension != round(dimension)) {
    .ordinate_error("Provide numeric thresholds, a positive multiplier and a positive number of dimensions.")
  }
  shares <- if (inherits(shares, "bt_law")) list(shares) else as.list(shares)
  .probability_law(total, "total", scalar = FALSE, open = TRUE)
  x <- if (quantity == "r2") at else (at / scale)^2
  span <- max(0, -log(x[x > 0]))
  total <- .share_factor(total, span)
  shares <- lapply(shares, .share_factor, span)
  if (!is.null(retained)) {
    if (quantity != "r2") .ordinate_error("Only the realized R-squared depends on the retained share.")
    retained <- .share_factor(retained, span)
    # Two fixed values fix the realized total.
    if (retained$point && total$point) {
      total <- .share_factor(prior("point", list(total$value*retained$value/(1 - total$value*(1 - retained$value)))), span)
      retained <- NULL
    } else if (retained$point && retained$value == 1) retained <- NULL
  }
  zero <- any(vapply(c(list(total), shares, if (!is.null(retained)) list(retained)), function(s) s$point && s$value == 0, NA))
  if (zero) {
    return(list(density = numeric(length(at)), below = as.numeric(at > 0), above = as.numeric(at < 0),
                atom = as.numeric(at == 0)))
  }
  if (quantity != "coefficient") kernel <- "exact"
  signed <- quantity == "coefficient"
  direction <- signed && kernel == "exact" && dimension > 1L
  # A fixed total with fixed shares fixes an SD, an R-squared and, up to its
  # sign, the only coefficient of a term.
  fixed <- vapply(c(list(total), shares, if (!is.null(retained)) list(retained)), `[[`, NA, "point")
  if (all(fixed) && kernel == "exact" && !direction) {
    share <- prod(vapply(shares, `[[`, 0, "value"))
    value <- if (quantity == "r2") total$value * share else scale * sqrt(total$value / (1 - total$value) * share)
    laws <- lapply(if (signed) c(-value, value) else value, function(v) bt_law_probability(prior("point", list(v)), at))
    return(lapply(stats::setNames(nm = names(laws[[1L]])), function(field) rowMeans(do.call(cbind, lapply(laws, `[[`, field)))))
  }
  part <- shares
  if (direction) shares <- c(shares, list(.share_factor(prior("beta", list(1/2, (dimension - 1) / 2)), span)))
  shares <- .absorb_shares(shares)
  inside <- if (quantity == "r2") at > 0 & at < 1 else if (signed) at != 0 & is.finite(at) else at > 0 & is.finite(at)
  below <- if (signed) as.numeric(at != 0) else as.numeric(at > 0)
  density <- numeric(length(at))
  if (any(inside)) {
    fine <- .resolve_variance_law(total, shares, x[inside], retained, quantity == "r2", kernel)
    below[inside] <- fine$below
    density[inside] <- fine$density
  }
  if (quantity == "sd") {
    density <- density * 2 * at / scale^2
    # Half of it is the density of an SD with a random sign.
    if (any(at == 0)) density[at == 0] <- 2 * .coefficient_at_zero(total, part, 1L, "exact") / scale
  }
  if (signed) {
    density <- density * abs(at) / scale^2
    below <- ifelse(at > 0, .5 + below / 2, .5 - below / 2)
    if (any(at == 0)) {
      below[at == 0] <- .5
      density[at == 0] <- .coefficient_at_zero(total, part, dimension, kernel) / scale
    }
  }
  density[!is.finite(at)] <- 0
  list(density = density, below = below, above = 1 - below, atom = numeric(length(at)))
}

# The same laws given draws of the shares. The law given one draw is exact,
# so an average over draws has a small error and needs no smoothing. It
# applies where the shares have no joint law in closed form. A fixed total
# leaves the draws themselves, which give probabilities but no density.
#' @rdname bt_r2_probability
bt_r2_average <- function(total, at, share, retained = NULL, quantity = "sd", scale = 1) {
  if (!is.character(quantity) || length(quantity) != 1L || !quantity %in% c("sd", "r2")) {
    .ordinate_error("Choose 'sd' or 'r2' for the quantity.")
  }
  .probability_law(total, "total", scalar = FALSE, open = TRUE)
  valid <- function(x) is.numeric(x) && length(x) > 1L && all(is.finite(x) & x >= 0 & x <= 1 + 1e-12)
  if (!valid(share) || (length(retained) && (!valid(retained) || length(retained) != length(share) ||
                                               any(share > retained + 1e-12)))) {
    .ordinate_error("Supply draws of the share on [0, 1], and of the retained share that contains it.")
  }
  if (length(retained) && quantity != "r2") .ordinate_error("Only the realized R-squared depends on the retained share.")
  if (!is.numeric(at) || !length(at) || anyNA(at) || !.law_scalar(scale) || scale <= 0) {
    .ordinate_error("Provide numeric thresholds and a positive multiplier.")
  }
  n <- length(share)
  open <- share > 0
  share <- share[open]
  closed <- if (length(retained)) 1 - retained[open] else 0
  if (total$distribution == "point") {
    r <- total$lower
    value <- numeric(n)
    value[open] <- if (quantity == "r2") r * share / (1 - r * closed) else scale * sqrt(r / (1 - r) * share)
    # Equal up to rounding, such as the total itself with a share of one
    side <- function(q) { d <- value - q; d[abs(d) <= 1e-12 * abs(q)] <- 0; sign(d) }
    count <- vapply(at, function(q) if (is.finite(q)) tabulate(side(q) + 2, 3L) / n else c(q > 0, 0, q < 0), numeric(3))
    return(list(density = rep(NA_real_, length(at)), below = count[1L, ], above = count[3L, ], atom = count[2L, ],
                error = rep(NA_real_, length(at))))
  }
  value <- vapply(at, function(q) {
    # The density of an SD can have a positive or infinite limit at zero.
    limit <- q == 0 && quantity == "sd" && any(open)
    if (q <= 0) return(c(if (limit) NA else 0, 0, mean(open) + (q < 0) * mean(!open), (q == 0) * mean(!open), 0))
    if (!any(open) || q == Inf || (quantity == "r2" && q >= 1)) return(c(0, 1, 0, 0, 0))
    # The total r at which the quantity equals the threshold
    if (quantity == "r2") {
      r <- q / (share + q * closed)
      slope <- r / q * share / (share + q * closed)
    } else {
      v <- (q / scale)^2
      r <- v / (v + share)
      slope <- 2 * r * share / (v + share) / q
    }
    law <- bt_law_probability(total, pmin(r, 1))
    density <- ifelse(r < 1, law$density * slope, 0)
    mass <- c(sum(density), sum(law$below) + n - length(share), sum(law$above)) / n
    spread <- sum((density - mass[1L])^2) + (n - length(share)) * mass[1L]^2
    c(mass, 0, sqrt(spread / (n - 1) / n))
  }, numeric(5))
  list(density = value[1L, ], below = value[2L, ], above = value[3L, ], atom = value[4L, ], error = value[5L, ])
}
