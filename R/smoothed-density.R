# The log density of a declared prior averaged over a Normal window, which is
# that of the prior plus independent Normal noise. A Gauss-Legendre rule on
# panels that resolve the window and the prior. The mass can lie between the
# two, or at a bound of the support, from where the window decays like an
# exponential function. A component of a mixture can be much narrower than the
# others and has panels of its own.
# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Prior density after Gaussian noise
#'
#' Integrates a prior against the normal window of a Gaussian ordinate.
#'
#' @section Model and estimand of the normal convolution:
#' Let \eqn{X} have continuous prior density \eqn{f} and independently
#' \eqn{Z\sim N(0,s^2)}. The target at `at` is
#' \deqn{\log f_{X+Z}(t)=\log\int f(x)\frac{\exp[-(x-t)^2/(2s^2)]}{s\sqrt{2\pi}}\,dx.}
#'
#' @section Derivation:
#' 1. Mix component integrals with their prior weights. For an unrestricted
#'    normal add variances. For a beta pole at one, split at `cut`, weight by
#'    branch masses and reflect the upper part by \eqn{x\mapsto 1-x},
#'    swapping shapes and reflecting `at` with unit absolute Jacobian.
#' 2. Factor the normal density at `center` \eqn{c}, the nearest supported
#'    point to \eqn{t}. The remaining exponential in `height` is
#'    \eqn{\exp[-(x-c)(x+c-2t)/(2s^2)]}.
#'    Use prior quantiles, bounds, the Laplace cusp and steps around
#'    \eqn{c} of scale \eqn{s^2/(s+|t-c|)} to place finite panels.
#' 3. Write distance from `end` as \eqn{d(u)} for a unit Legendre node.
#'    For panel length \eqn{D} and nearest distance \eqn{a}, the maps and
#'    absolute derivatives (`slope`) are
#'
#' \deqn{(Du^4,4Du^3),\quad(a+Du,D),\quad(a e^{ku},ka e^{ku}),\qquad k=\log(1+D/a).}
#'
#' Use the first at a bound or cusp and the last on wide panels with
#' positive `near`. Sum weighted heights and restore the factored log density.
#' For an endpoint power \eqn{d^{r-1}}, the first map gives
#' \eqn{4D^r u^{4r-1}}, still singular for \eqn{0<r<1/4}.
#' For small gamma shapes, density overflow or distances rounding to
#' zero can make the convolution infinite or understate its mass.
#'
#' @section What must not change:
#' Keep the normalizing constant and the panel derivative. This integral belongs to Gaussian ordinates. Point tests use the unsmoothed prior.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' * `tests/testthat/test-smoothed-density.R`
#'
#' @param prior Continuous scalar law.
#' @param at Window centers.
#' @param sd Noise SDs.
#' @param nodes Rule order at a bound or cusp.
#' @return Log convolution at each center.
#' @noRd
.log_smoothed_density <- function(prior, at, sd, nodes = 40L) {
  sd <- rep_len(sd, length(at))
  if (prior$distribution == "point" || .has_atom(prior)) .ordinate_error("A prior with a point mass has no density.")
  if (inherits(prior, "bt_mixture")) {
    return(Reduce(.law_logadd, Map(function(law, p) log(p) + .log_smoothed_density(law, at, sd, nodes),
                                   prior$laws, prior$probability)))
  }
  if (prior$distribution == "normal" && prior$lower == -Inf && prior$upper == Inf) {
    return(stats::dnorm(at, prior$parameters[[1L]], sqrt(prior$parameters[[2L]]^2 + sd^2), log = TRUE))
  }
  # Double precision has no small distances from one. The upper half of a Beta
  # prior with a pole there is the lower half of its reflection.
  if (prior$distribution == "beta" && prior$parameters[[2L]] < 1 && prior$upper == 1) {
    shapes <- unname(prior$parameters)
    cut <- max(prior$lower, .5)
    above <- .log_smoothed_density(prior("beta", rev(shapes), list(0, 1 - cut)), 1 - at, sd, nodes)
    if (cut == prior$lower) return(above)
    inside <- bt_law_probability(prior, cut)
    return(.law_logadd(log(inside$below) + .log_smoothed_density(prior("beta", shapes, list(prior$lower, cut)), at, sd, nodes),
                       log(inside$above) + above))
  }
  cusp <- if (prior$distribution == "laplace") prior$parameters[[1L]]
  cusp <- cusp[cusp > prior$lower & cusp < prior$upper]
  # Panels at a bound or a cusp have all nodes, the others a fifth of them. The
  # rules differ from those with half the nodes, which measure the error.
  rules <- lapply(c(max(2L, as.integer(nodes) %/% 5L), nodes), bt_gl_rule)
  ends <- c(prior$lower, cusp, prior$upper)
  center <- pmin(pmax(at, ends[1L]), ends[length(ends)])
  width <- sd^2 / (sd + abs(at - center))
  steps <- c(2, 5, 9, 15, 25)
  window <- center + outer(width, c(-rev(steps), steps))
  ends <- ends[is.finite(ends)]
  tail <- c(1e-10, 1e-6, 1e-3, .02, .15)
  fixed <- c(ends, ends[-1L] - diff(ends) / 2, bt_quantile(prior, c(tail, .5, 1 - tail)))
  edges <- cbind(window, matrix(fixed, length(at), length(fixed), byrow = TRUE))
  edges <- pmin(pmax(edges, prior$lower), prior$upper)
  edges <- matrix(edges[order(row(edges), edges)], length(at), byrow = TRUE)
  total <- numeric(length(at))
  for (j in seq_len(ncol(edges) - 1L)) {
    wide <- edges[, j + 1L] > edges[, j]
    touches <- edges[, j] %in% ends | edges[, j + 1L] %in% ends
    for (side in 1:2) {
      open <- which(wide & touches == (side == 2L))
      if (!length(open)) next
      rule <- rules[[side]]
      from <- edges[open, j]
      to <- edges[open, j + 1L]
      # The fourth power weakens an endpoint pole. On wide panels away
      # from the endpoint, integrate in log distance.
      size <- to - from
      end <- if (length(ends)) ends[max.col(-abs(outer((from + to) / 2, ends, "-")), ties.method = "first")] else from
      right <- to <= end
      near <- ifelse(right, end - to, from - end)
      if (side == 2L) {
        distance <- outer(size, rule$x^4)
        slope <- outer(size, 4 * rule$x^3)
      } else {
        distance <- near + outer(size, rule$x)
        slope <- matrix(size, length(open), length(rule$x))
        k <- which(near > 0 & size > near)
        span <- log1p(size[k] / near[k])
        distance[k, ] <- near[k] * exp(outer(span, rule$x))
        slope[k, ] <- distance[k, ] * span
      }
      points <- end + ifelse(right, -1, 1) * distance
      c0 <- center[open]
      height <- matrix(exp(bt_log_density(prior, as.vector(points))), nrow(points)) *
        exp(-(points - c0) * (points + c0 - 2 * at[open]) / (2 * sd[open]^2)) * slope
      height[points == end] <- 0   # points that round to a pole
      total[open] <- total[open] + drop(height %*% rule$w)
    }
  }
  log(total) + stats::dnorm(center, at, sd, log = TRUE)
}
