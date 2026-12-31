# Laws of quantities that an R-squared budget determines. With the total r,
# the variance of a part in units of the residual variance is
#   v = r / (1 - r) * B_1 * ... * B_k
# with independent shares B_i on (0, 1). An SD is scale * sqrt(v), a
# coefficient scale * sqrt(v) * u, where u is one coordinate of a uniform
# direction (kernel "exact"), a standard Normal or a Laplace variable with
# unit variance. All but the innermost factor are integrated on nested
# double-exponential rules.
# See .share_nodes() for the model and derivation.
.de_rule <- function(step, reach) {
  t <- step * seq(-ceiling(reach[1L] / step), ceiling(reach[2L] / step))
  g <- pi * sinh(t)
  low <- -log1p(exp(-g))
  high <- -log1p(exp(g))
  list(log_low = low, log_high = high, log_weight = log(step * pi * cosh(t)) + low + high)
}

# How far a rule extends: to a negligible mass of a density ~ x^(order - 1)
# at both ends, and at the lower one to the smallest threshold, exp(-span).
# See .share_nodes() for the model and derivation.
.de_reach <- function(order, span) asinh(pmax(40 / pmin(order, 1), c(span + 5, 0)) / pi)

# A factor on (0, 1)
# See .share_nodes() for the model and derivation.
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
# See .share_nodes() for the model and derivation.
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
# MODEL AND ESTIMAND: ask the maintainer before changing them, and record the decision in
# BayesToolsVerse (.agents/decisions/). The computation may change if it still returns the
# same quantities.
#' Quadrature for independent variance shares
#'
#' Builds probability weights for `.variance_law()` and inverse moments for `.coefficient_at_zero()`.
#'
#' @section Model and estimand of integration over a share:
#' For a continuous factor \eqn{X} with normalized density \eqn{f} on a subset
#' of the unit interval, approximate the contribution
#' \deqn{\int_l^h H(g(x))f(x)\,dx,}
#' where \eqn{g(x)=\log x} or \eqn{\log[x/(1-x)]}. The integration measure
#' remains that of \eqn{X} in either case.
#'
#' @section Derivation:
#' 1. `.de_rule()` maps an equally spaced grid \eqn{t} by
#'    \eqn{u=(1+\exp[-\pi\sinh t])^{-1}}. Then
#'    \deqn{x=l+(h-l)u,\qquad dx/dt=(h-l)\pi\cosh(t)u(1-u).}
#'    `weight` multiplies the derivative by `step` and \eqn{f(x)}.
#'    A full Beta uses the stored log distances to evaluate
#'    \eqn{x^{a-1}(1-x)^{b-1}/\mathrm B(a,b)}. A truncated Beta includes
#'    the truncation normalizer but uses rounded distances, so a node
#'    rounded to a singular endpoint can receive infinite weight.
#' 2. `.share_factor()` records endpoint orders. For density of order
#'    \eqn{x^{p-1}} the omitted lower mass scales as \eqn{x^p}. Thus `.de_reach()`
#'    targets \eqn{\pi|\sinh t|\ge40/\min(p,1)} at each end and at least
#'    `span` plus five on the lower side. This is a grid heuristic.
#' 3. For independent full Betas with shapes \eqn{(a,b)} and \eqn{(a+b,c)},
#'    splitting three Gamma amounts shows their product is the first
#'    amount divided by the total, \eqn{\mathrm{Beta}(a,b+c)}.
#'    `.absorb_shares()` matches shapes within relative \eqn{10^{-12}}.
#' 4. Otherwise `.pair_factor()` can cache one rule for two full Betas.
#'    For \eqn{Y=X_1X_2}, condition on \eqn{X_1=s} and change \eqn{X_2} to \eqn{y/s}:
#'    \deqn{f_Y(y)=\int_y^1 f_1(s) f_2(y/s)\frac{ds}{s}.}
#'    Using \eqn{s=y+(1-y)u} gives \eqn{1-y/s=(1-y)u/s} for `log_rest`.
#'    Multiply this density by the outer quadrature weights.
#'
#' @section What must not change:
#' Every integrated factor needs its own density and interval Jacobian.
#' Use the odds only in the integrand when integrating on the original scale.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' * `tests/testthat/test-r2-law.R`
#' * `tests/testthat/test-maths-t3.R`
#'
#' @param factor,step Prepared law and grid spacing.
#' @param from,to,width Integration limits and interval lengths.
#' @param odds Whether to return log odds.
#' @return Log arguments and probability weights, one row per interval.
#' @noRd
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
# See .share_nodes() for the model and derivation.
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

# See .variance_law() for the model and derivation.
.share_below <- function(factor, at) {
  if (!is.null(factor$shapes)) return(stats::pbeta(pmin(at, 1), factor$shapes[1L], factor$shapes[2L]))
  out <- as.numeric(at >= 1)
  inside <- at < 1
  if (any(inside)) out[inside] <- bt_law_probability(factor$law, at[inside])$below
  out
}

# P(r / (1 - r) < exp(log_y)) and the density at this value
# See .variance_law() for the model and derivation.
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
# MODEL AND ESTIMAND: ask the maintainer before changing them, and record the decision in
# BayesToolsVerse (.agents/decisions/). The computation may change if it still returns the
# same quantities.
#' Density and lower tail of the variance product
#'
#' Integrates the positive quantities underlying `bt_r2_probability()`.
#'
#' @section Model and estimand of a product with a transformed total:
#' Let \eqn{B} be the product of independent shares, independent of total
#' \eqn{r}, retained fraction \eqn{S} (default one) and optional unit-variance
#' kernel \eqn{U}, all mutually independent. For a positive threshold \eqn{t}
#' compute \eqn{P(Y<t)} and \eqn{f_Y(t)} for
#' \deqn{Y=B\,r/(1-r),\quad B\,U^2 r/(1-r),\quad\text{or}\quad B\,Sr/(1-r+rS).}
#' In the last case \eqn{B} is a fraction within the retained budget.
#'
#' @section Derivation:
#' 1. Removing a known multiplier \eqn{c} replaces \eqn{t} by \eqn{t/c} and divides
#'    the density by \eqn{c}. Thus subtract `constant` (log multiplier)
#'    from both log threshold `x` and log `jacobian`. `expand` repeats
#'    this at each node \eqn{s} of `.share_nodes()` by conditioning:
#'    \deqn{F_{sX}(t\mid s)=F_X(t/s),\qquad f_{sX}(t\mid s)=f_X(t/s)/s.}
#'    `owner` keeps the original threshold and `weight` multiplies
#'    probability weights. Split at ratios to products of support ends.
#'    For continuous \eqn{r} the outer share splits use the ends of \eqn{r}
#'    even when \eqn{Sr/(1-r+rS)} has different ends, which can prevent convergence.
#'    `.share_below()` adds the whole lower tail where the remaining
#'    product cannot reach the threshold.
#' 2. For odds \eqn{y=r/(1-r)} invert to \eqn{r=y/(1+y)}, derivative
#'    \eqn{(1+y)^{-2}}. `.odds_law()` uses \eqn{F_r(r)} and \eqn{f_r(r)/(1+y)^2}.
#'    For a full Beta this density is \eqn{r^a(1-r)^b/[y\mathrm B(a,b)]}.
#'    Reflect the Beta for large odds to evaluate the upper tail.
#' 3. For a realized fraction after removing \eqn{B}, invert \eqn{t<1} to
#'    odds \eqn{t/[S(1-t)]} with derivative \eqn{1/[S(1-t)^2]}.
#'    `rest` holds \eqn{\log(1-t)} before conditioning on \eqn{S}.
#'    For fixed \eqn{r} the earlier constant already removed \eqn{r}.
#'    With the resulting threshold \eqn{z}, invert instead to
#'    \deqn{S=\frac{(1-r)z}{1-rz},\qquad \frac{dS}{dz}=\frac{1-r}{(1-rz)^2}.}
#'    For fixed total without a retained variable, finish on the first
#'    varying share. Values above the attainable range contribute only mass below.
#' 4. For a symmetric continuous kernel leave \eqn{U^2} last.
#'    Both roots at \eqn{\pm\sqrt y} contribute \eqn{1/(2\sqrt y)}, giving
#'    \eqn{f_{U^2}(y)=f_U(\sqrt y)/\sqrt y}. `.square_law()` uses
#'    \eqn{1-2\Phi(-\sqrt y)} for a standard normal and \eqn{1-e^{-\sqrt{2y}}}
#'    for Laplace, whose density at the positive root is \eqn{e^{-\sqrt{2y}}/\sqrt2}.
#' 5. Sum by `owner`, including the accumulated Jacobian only in the
#'    density. `.resolve_variance_law()` halves the step from 0.4,
#'    requiring consecutive CDFs within 0.0005 and density changes at
#'    most 0.005 times the new density. Unresolved thresholds raise an error.
#'    The rules can agree while missing a concentrated prior because
#'    the integrated mass is unchecked.
#'
#' @section What must not change:
#' Use the derivative of the inverse on the original scale. Keep the
#' retained fraction inside the realized ratio before taking expectations.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' * `tests/testthat/test-r2-law.R`
#' * `tests/testthat/test-maths-t3.R`
#'
#' @param total,shares Prepared total and independent factors.
#' @param at,step Positive thresholds and quadrature spacing.
#' @param retained,realized Optional retained fraction and realized-scale flag.
#' @param kernel Optional squared normal or Laplace multiplier.
#' @return Density and lower tail by threshold.
#' @noRd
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

# Compare successive rules at halved step sizes.
# See .variance_law() for the model and derivation.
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
# See .variance_law() for the model and derivation.
.square_law <- function(kernel, x) {
  z <- exp(x / 2)
  if (kernel == "normal") return(list(log_density = stats::dnorm(z, log = TRUE) - x / 2, below = 1 - 2 * stats::pnorm(-z)))
  list(log_density = -sqrt(2) * z - log(2) / 2 - x / 2, below = -expm1(-sqrt(2) * z))
}

# The density of a coefficient at zero depends on whether the direction
# is a random sign or has a continuous density.
# MODEL AND ESTIMAND: ask the maintainer before changing them, and record the decision in
# BayesToolsVerse (.agents/decisions/). The computation may change if it still returns the
# same quantities.
#' Central density of a budget coefficient
#'
#' Computes the limiting ordinate used by `bt_r2_probability()` before rescaling.
#'
#' @section Model and estimand of the continuous height at zero:
#' Let \eqn{V} be the product of independent positive factors \eqn{X_i} (the total
#' odds and the shares). For an independent symmetric direction or kernel
#' \eqn{U}, seek the density limit of \eqn{\sqrt V U} at zero, excluding point masses.
#'
#' @section Derivation:
#' 1. For a continuous kernel the conditional height is \eqn{f_U(0)/\sqrt V}.
#'    The normal, Laplace and spherical heights in dimension \eqn{d>1} are
#'    \eqn{1/\sqrt{2\pi}}, \eqn{1/\sqrt2} and \eqn{1/\mathrm B(1/2,(d-1)/2)}.
#'    Independence gives `height` times \eqn{\prod_i E[X_i^{-1/2}]}.
#' 2. A factor with density behaving as \eqn{c x^{p-1}} at zero has finite
#'    inverse root moment only if \eqn{p>1/2}. For full Beta shapes \eqn{a,b}
#'    integrate the changed powers to obtain
#'    \deqn{E[X^{-1/2}]=\frac{\mathrm B(a-1/2,b+\delta/2)}{\mathrm B(a,b)},}
#'    with \eqn{\delta=1} for odds and zero for a share. `root` evaluates
#'    constants directly. For other densities its fixed grid (step 0.05)
#'    uses the original order \eqn{p} instead of the integrand's \eqn{p-1/2},
#'    so it can miss lower tail mass or a narrow interior peak.
#' 3. For a fair sign, the density at \eqn{x>0} is \eqn{x f_V(x^2)}.
#'    Conditioning on the remaining product \eqn{D} gives a leading term
#'    \eqn{c x^{2p-1} E[D^{-p}]} for a unique smallest finite `order` \eqn{p}.
#'    Equal leading powers introduce a log factor by integration of
#'    \eqn{1/s}. Hence the limit vanishes if all orders exceed one half,
#'    diverges below one half or for tied halves, and for a unique
#'    half is \eqn{c E[D^{-1/2}]} with \eqn{c=1/\mathrm B(1/2,b)} for a full Beta.
#'    For a beta prime with lower bound zero, `.conv_end_order()` uses
#'    \eqn{p=1} regardless of the first shape, so the reported limit can be wrong.
#'
#' @section What must not change:
#' Do not substitute the continuous kernel height for a random sign.
#' An unsupported critical constant requires a diagnostic.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' * `tests/testthat/test-r2-law.R`
#'
#' @param total,shares Prepared total and factors before adding a direction.
#' @param dimension,kernel Number of axes and coefficient kernel.
#' @return The unscaled coefficient density limit.
#' @noRd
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

# MODEL AND ESTIMAND: ask the maintainer before changing them, and record the decision in
# BayesToolsVerse (.agents/decisions/). The computation may change if it still returns the
# same quantities.
#' Induced laws of a continuous or fixed budget
#'
#' Transforms variance products for the mixtures in `bt_r2_law()`.
#'
#' @section Model and estimand of the SD, coefficient and explained fraction:
#' For independent total \eqn{r}, product of shares \eqn{B}, retained fraction
#' \eqn{S} (default one) and direction \eqn{U}, set \eqn{V=B r/(1-r)}.
#' With scale \eqn{c} the respective targets are
#' \deqn{D=c\sqrt V,\qquad X=c\sqrt V U,\qquad H=B\frac{Sr}{1-r+rS}.}
#' Here \eqn{U} is a coordinate of a uniform unit direction in \eqn{d} dimensions
#' or an independent standard normal or unit-variance Laplace draw.
#' Report continuous density, both strict tail probabilities and equality mass.
#'
#' @section Derivation:
#' 1. A fixed zero multiplier puts unit mass at zero. Fixed \eqn{r,S}
#'    determine a single realized total. With all factors fixed, \eqn{D,H}
#'    are points and a one-dimensional exact \eqn{X} has two equiprobable
#'    signs. Evaluate their atoms separately.
#' 2. A normalized standard normal vector gives the uniform direction.
#'    Its first squared coordinate is one for \eqn{d=1} or the ratio of
#'    independent chi-square components with degrees \eqn{1,d-1} to their
#'    sum, hence \eqn{\mathrm{Beta}(1/2,(d-1)/2)} for \eqn{d>1}.
#'    Include that factor in `shares`. For the other kernels integrate
#'    the squared draw in `.variance_law()`.
#' 3. For \eqn{D} use \eqn{Y=V}, for \eqn{X} use \eqn{Y=VU^2}. At \eqn{t>0} evaluate the
#'    squared threshold \eqn{y=(t/c)^2}. The SD density is \eqn{2t f_Y(y)/c^2}
#'    with CDF \eqn{F_Y(y)}. Splitting equally over signs gives for \eqn{t\ne0}
#'    \deqn{f_X(t)=|t|f_Y((t/c)^2)/c^2,\qquad F_X(t)=[1+\mathrm{sign}(t)F_Y((t/c)^2)]/2.}
#' 4. At zero use `.coefficient_at_zero()` divided by \eqn{c}, doubled for
#'    the SD's right limit. For \eqn{H} use the realized product directly
#'    on \eqn{(0,1)}, with zero density returned outside that open interval.
#'
#' @section What must not change:
#' Equality mass belongs to neither strict tail. Use the independent
#' within-retained share here, unlike the paired draws of `bt_r2_average()`.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' * `tests/testthat/test-r2-law.R`
#' * `tests/testthat/test-maths-t3.R`
#' * `tests/testthat/test-maths-t3-gates.R`
#' * `maths/checks/gate-retained.wl`
#'
#' @param total,at Full fraction law and thresholds.
#' @param shares,retained Independent part factors and retained law.
#' @param quantity,scale Requested transformation and positive multiplier.
#' @param dimension,kernel Direction dimension and coefficient distribution.
#' @return Continuous densities, probabilities below and above, and atom masses.
#' @name bt_r2_probability
#' @noRd
NULL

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
# MODEL AND ESTIMAND: ask the maintainer before changing them, and record the decision in
# BayesToolsVerse (.agents/decisions/). The computation may change if it still returns the
# same quantities.
#' Average conditional laws over paired share draws
#'
#' Integrates the total analytically when `bt_r2_law()` simulates dependent shares.
#'
#' @section Model and estimand of the law averaged over allocations:
#' Let \eqn{(B_i,S_i)} be independent draws of paired selected and retained
#' shares of the original allocation with \eqn{B_i\le S_i}, and \eqn{S_i=1}
#' when absent. For an independent total \eqn{r} average the conditional
#' laws of \eqn{c\sqrt{B_i r/(1-r)}} or \eqn{B_i r/[1-r(1-S_i)]}.
#'
#' @section Derivation:
#' 1. For positive threshold \eqn{q} and positive \eqn{B}, invert the SD with
#'    \eqn{v=(q/c)^2} or the explained fraction with \eqn{d=1-S}:
#'    \deqn{r_D=\frac{v}{v+B},\quad r_D'=\frac{2r_D B}{q(v+B)},\qquad r_H=\frac q{B+qd},\quad r_H'=\frac B{(B+qd)^2}.}
#' 2. Evaluate the total CDF at the inverse, capped at one. Multiply
#'    its density by `slope` inside the range. A zero share contributes
#'    a point at zero. With fixed total count the three sides directly,
#'    treating differences within \eqn{10^{-12}|q|} as equality.
#' 3. Average over all \eqn{n} draws. For conditional densities \eqn{f_i} the
#'    estimated standard error is
#'    \deqn{\sqrt{\frac{\sum_i(f_i-\bar f)^2}{n(n-1)}}.}
#'    `spread` includes zeros for closed draws. The SD density limit
#'    at zero is left missing when there are positive shares.
#'
#' @section What must not change:
#' Keep selected and retained draws paired. A fixed total gives empirical
#' probabilities without a smoothed density or density error.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' * `tests/testthat/test-r2-law.R`
#' * `tests/testthat/test-maths-t3.R`
#'
#' @param total,at Total prior and thresholds.
#' @param share,retained Draws of original selected and retained fractions.
#' @param quantity,scale Transformation and SD multiplier.
#' @return Densities, strict probabilities, atom mass and density standard errors.
#' @name bt_r2_average
#' @noRd
NULL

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
