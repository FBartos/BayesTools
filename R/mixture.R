# Gating and component choice are distinct. A point alternative can
# be included and still be an atom. The component ID is a sampled node.
# MODEL AND ESTIMAND: ask the maintainer before changing them, and record the decision in
# BayesToolsVerse (.agents/decisions/). The computation may change if it still returns the
# same quantities.
#' Prior components within one inclusion state
#'
#' Builds the law used by `prior_mixture()`, the model compiler and `bt_components()`.
#'
#' @section Model and estimand of a mixture and its relative weight:
#' For positive weights \eqn{w_j} let \eqn{W=\sum_j w_j},
#' \eqn{P(J=j)=\pi_j=w_j/W} and \eqn{X\mid J=j\sim P_j}.
#' The prior measure is \eqn{\sum_j\pi_j P_j}. The state has weight \eqn{W}.
#'
#' @section Derivation:
#' 1. Normalize `weights` once into `probability`. Retain `raw_weights`
#'    for CDF comparisons, allowing a common power of two. Bounds are the
#'    outermost component limits. For any integrable \eqn{h},
#'    \deqn{E[h(X)]=\sum_j\pi_j E_j[h(X)].}
#'    This gives moments with \eqn{h(x)=x^k} and atom masses with
#'    \eqn{h(x)=1[x=t]}. If means and variances exist, expanding around
#'    \eqn{\mu=\sum_j\pi_j\mu_j} gives
#'    \eqn{\mathrm{Var}(X)=\sum_j\pi_j[v_j+(\mu_j-\mu)^2]}.
#' 2. `.mixture_code()` draws `choice` by `dcat` and one value per
#'    component via `bt_law_jags()`. The inner product selects
#'    \eqn{\sum_j1[J=j]X_j}. Unused proper priors integrate to one.
#' 3. Against a null of weight \eqn{w_0}, ordinary prior odds are
#'    \eqn{W/w_0}. Conditional component probabilities still sum to one.
#'
#' @section What must not change:
#' Normalize each truncated component before mixing. A point alternative
#' is still an alternative. Component identity does not define inclusion.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-component-law.R`, `tests/testthat/test-maths-t1.R`
#'
#' @param laws At least two proper scalar component laws.
#' @return A mixture with normalized probabilities and total weight.
#' @name bt_mixture
#' @noRd
NULL

#' Declare scalar prior components and model dependencies
#'
#' Explicit scalar mixture membership is monitored for each retained posterior draw. Inclusion in the alternative and membership in a point
#' component are separate events. Module declarations travel with the graph.
#'
#' @param laws List of prior laws. For `bt_mixture` supply at least
#'   two proper scalar priors without a contrast, `multiply_by` attribute
#'   or nested mixture. Their positive prior weights give the relative
#'   probabilities within the mixture. The sum is the weight of the mixture
#'   when compared to a different inclusion state.
#' @param law A prior.
#' @param model A compiled `bt_model`.
#' @param modules Character vector of package names providing JAGS modules.
#'
#' @details
#' A continuous single-model bridge cannot score a mixture directly.
#' [bt_bridge()] treats the component choices as discrete states and
#' combines their evidences with the declared prior masses.
#' Use [bt_law_probability()] to distinguish a point mass from density.
#'
#' @returns `bt_mixture` returns a `bt_law`. For each independent
#' combination of laws, `bt_components` returns its product probability
#' and the selected scalar laws. It refuses expansions over 16,384 terms.
#' `bt_spike_gate` returns the \code{\link{bt_gate}} of the other components
#' of a mixture containing both a point at zero and other components.
#' Its inclusion probability is their combined probability. All other
#' inputs, including a mixture of zero points only, pass through unchanged.
#' `bt_model_modules` returns the model with the union of required module
#' names, reusing it if no module is added.
#'
#' @examples
#' law <- bt_mixture(list(prior("point", list(0)), prior("normal", list(0, .4))))
#' bt_law_probability(law, 0)
#' @rdname bt_mixture
#' @order 1
bt_mixture <- function(laws) {
  valid <- function(x) inherits(x,"bt_law") && !inherits(x,c("structured_law","bt_mixture")) &&
    is.null(x$contrast) && is.null(attr(x,"multiply_by",exact=TRUE))
  if (!is.list(laws) || length(laws)<2L || !all(vapply(laws,valid,logical(1)))) {
    .law_error("Supply at least two scalar component laws.")
  }
  invisible(lapply(laws,.law_context))
  lapply(laws, .require_proper, "a component of a mixture")
  weights <- vapply(laws,function(x) x$weight,0,USE.NAMES=FALSE)
  if (!is.finite(sum(weights)) || any(weights/sum(weights)==0)) .law_error("Rescale the mixture weights.")
  # Keep exact mantissas (rescale only by an exact power of two if extreme)
  # so rational ratios like 11/20, 55/100, and 5*0.01/(6*0.01) stay exact.
  mx <- max(weights)
  raw_weights <- if (mx > 1e100 || mx < 1e-100) weights * 2^(-floor(log2(mx))) else weights
  structure(list(distribution="mixture", laws=unname(laws), probability=weights/sum(weights),
                 raw_weights=raw_weights, weight=sum(weights),
                 lower=min(vapply(laws,function(x) x$lower,0)),
                 upper=max(vapply(laws,function(x) x$upper,0))), class=c("bt_mixture","bt_law"))
}

# A mixture with a point at zero states the inclusion of its other components.
# MODEL AND ESTIMAND: ask the maintainer before changing them, and record the decision in
# BayesToolsVerse (.agents/decisions/). The computation may change if it still returns the
# same quantities.
#' Inclusion implied by a zero spike
#'
#' Converts an explicit zero component into a gate for domain compilers.
#'
#' @section Model and estimand of the probability of selecting a non-spike component:
#' In `bt_mixture()` let \eqn{A} contain the indices other than declared
#' points at zero. With both classes present use \eqn{I=1[J\in A]}.
#'
#' @section Derivation:
#' 1. Summing component masses gives \eqn{P(I=1)=\sum_{j\in A}w_j/\sum_jw_j}.
#'    Conditional on inclusion `active` assigns probability
#'    \eqn{w_j/\sum_{i\in A}w_i} to each retained law.
#'
#' @section What must not change:
#' Pool all zero spikes. Keep nonzero points and the multiplier.
#' Without both classes return the input unchanged.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-structured-laws.R`, `tests/testthat/test-maths-t1.R`
#'
#' @param law Prior declaration.
#' @return A gate or the original declaration.
#' @name bt_spike_gate
#' @noRd
NULL

#' @rdname bt_mixture
#' @order 3
bt_spike_gate <- function(law) {
  if (!inherits(law, "bt_mixture")) return(law)
  zero <- vapply(law$laws, function(x) x$distribution == "point" && x$lower == 0, NA)
  if (!any(zero) || all(zero)) return(law)
  active <- law$laws[!zero]
  active <- if (length(active) > 1L) bt_mixture(active) else active[[1L]]
  attr(active, "multiply_by") <- attr(law, "multiply_by", exact = TRUE)
  bt_gate(active, sum(law$raw_weights[!zero]) / sum(law$raw_weights))
}

# See `bt_mixture()` for the model and derivation.
.mixture_code <- function(law, node, key) {
  choice <- paste0(key,"Choice")
  branches <- paste0(key,"Value",seq_along(law$laws))
  probabilities <- paste(vapply(law$probability,.law_number,""),collapse=",")
  code <- c(sprintf("%s ~ dcat(c(%s))",choice,probabilities),
            vapply(seq_along(branches),function(i) bt_law_jags(law$laws[[i]],branches[i]),""),
            sprintf("%s <- inprod(%s,c(%s))",node,
                    paste0("c(",paste(sprintf("equals(%s,%d)",choice,seq_along(branches)),collapse=","),")"),
                    paste(branches,collapse=",")))
  list(node=choice,code=code)
}

# Enumerate only components that actually participate in the target.
# MODEL AND ESTIMAND: ask the maintainer before changing them, and record the decision in
# BayesToolsVerse (.agents/decisions/). The computation may change if it still returns the
# same quantities.
#' Joint component probabilities
#'
#' Enumerates independent component choices for active sources.
#'
#' @section Model and estimand of the discrete prior over component tuples:
#' Given the active laws, each independent mixture selects one component
#' with its declared probability. A single law has one choice of mass one.
#'
#' @section Derivation:
#' 1. Start `cases` with the supplied laws and unit probability.
#'    Appending choice \eqn{i} at source \eqn{j} multiplies each partial
#'    mass by \eqn{\pi_{ji}}. Thus the final probability is
#'    \eqn{\prod_j\pi_{j,i_j}} and the sum over tuples is one.
#'
#' @section What must not change:
#' Supply each participating source once. An alias makes no new choice.
#' Keep the limit of 16,384 cases explicit.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-component-law.R`, `tests/testthat/test-maths-t1.R`
#'
#' @param laws Active independent priors.
#' @return Cases with selected laws and product probabilities.
#' @name bt_components
#' @noRd
NULL

#' @rdname bt_mixture
#' @order 2
bt_components <- function(laws) {
  if (!is.list(laws) || !length(laws) || !all(vapply(laws,inherits,logical(1),"bt_law"))) {
    .model_stop("Supply a list of active priors.")
  }
  cases <- list(list(laws=laws, probability=1))
  for (j in which(vapply(laws,inherits,logical(1),"bt_mixture"))) {
    x <- laws[[j]]
    if (length(cases)*length(x$laws)>16384) .model_stop("Too many prior components to enumerate.")
    cases <- do.call(c, lapply(cases, function(case) {
      lapply(seq_along(x$laws), function(i) {
        branch <- case
        branch$laws[[j]] <- x$laws[[i]]
        branch$probability <- case$probability*x$probability[i]
        branch
      })
    }))
  }
  cases
}

# See `.mixture_cdf_sign()` for the model and derivation.
.mixture_logsum <- function(values) {
  values <- values[is.finite(values)]
  if (!length(values)) return(-Inf)
  peak <- max(values)
  peak + log(sum(exp(values - peak)))
}

# Exact Dekker double-double primitives for scale-invariant mixture mass comparisons.
# See `.mixture_cdf_eval()` for the model and derivation.
.dd_two_sum <- function(a, b) {
  s <- a + b
  v <- s - a
  e <- (a - (s - v)) + (b - v)
  c(s, e)
}

# See `.mixture_cdf_eval()` for the model and derivation.
.dd_add <- function(x, y) {
  s <- .dd_two_sum(x[1L], y[1L])
  t <- .dd_two_sum(x[2L], y[2L])
  s[2L] <- s[2L] + t[1L]
  s <- .dd_two_sum(s[1L], s[2L])
  s[2L] <- s[2L] + t[2L]
  .dd_two_sum(s[1L], s[2L])
}

# See `.mixture_cdf_eval()` for the model and derivation.
.dd_sum <- function(vals) {
  acc <- c(0, 0)
  for (v in vals) acc <- .dd_add(acc, c(v, 0))
  acc
}

# See `.mixture_cdf_eval()` for the model and derivation.
.dd_two_prod <- function(a, b) {
  p <- a * b
  split <- 134217729 # 2^27 + 1
  ca <- split * a
  ah <- ca - (ca - a)
  al <- a - ah
  cb <- split * b
  bh <- cb - (cb - b)
  bl <- b - bh
  err <- ((ah * bh - p) + ah * bl + al * bh) + al * bl
  c(p, err)
}

# See `.mixture_cdf_eval()` for the model and derivation.
.dd_mul_d <- function(x, b) {
  p <- .dd_two_prod(x[1L], b)
  p[2L] <- p[2L] + x[2L] * b
  .dd_two_sum(p[1L], p[2L])
}

# See `.mixture_cdf_eval()` for the model and derivation.
.dd_div_ratio <- function(dd_num, dd_den) {
  q1 <- dd_num[1L] / dd_den[1L]
  rem <- .dd_add(dd_num, c(-1, -1) * .dd_mul_d(dd_den, q1))
  q1 + (rem[1L] + rem[2L]) / dd_den[1L]
}

# Compensated mixture CDF matching .mixture_cdf_sign() bit-for-bit on discrete
# jumps and structural endpoints, invariant under uniform weight rescaling.
# MODEL AND ESTIMAND: ask the maintainer before changing them, and record the decision in
# BayesToolsVerse (.agents/decisions/). The computation may change if it still returns the
# same quantities.
#' Weighted CDF including point masses
#'
#' Computes `bt_cdf()` for a mixture using the same weights as its inverse.
#'
#' @section Model and estimand of a mixture probability:
#' With component CDFs \eqn{F_j} from `bt_cdf()`, conditioning on component
#' membership gives \eqn{F(x)=\sum_j w_jF_j(x)/\sum_jw_j}.
#'
#' @section Derivation:
#' 1. Each row of `c_mat` contains the component CDFs at one value.
#'    `dd_num` sums their products with `w` and `dd_tot` sums the weights.
#'    All-zero and all-one rows give the corresponding support limits.
#' 2. Each pair represents a leading value and its rounding residual.
#'    `.dd_two_sum()` recovers the parts missed by addition. Splitting
#'    each factor into high and low parts in `.dd_two_prod()` gives
#'    \deqn{ab-p=(a_h b_h-p)+a_h b_l+a_l b_h+a_l b_l}
#'    for rounded product \eqn{p}. Accumulate the residuals as well.
#' 3. For numerator \eqn{N} and denominator \eqn{D}, refine the leading
#'    quotient `q1` by \eqn{(N-q_1D)/D} using `rem` and the leading
#'    denominator. Return the rounded ratio within the probability bounds.
#'
#' @section What must not change:
#' The denominator contains all components even at a jump. Use the same
#' rounded ratio for a purely discrete comparison in `.mixture_cdf_sign()`.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-component-law.R`, `tests/testthat/test-maths-t1.R`
#'
#' @param law Mixture.
#' @param x Evaluation values.
#' @return One right-continuous probability per value.
#' @noRd
.mixture_cdf_eval <- function(law, x) {
  .law_values(x)
  w <- if (!is.null(law$raw_weights)) law$raw_weights else law$probability
  dd_tot <- .dd_sum(w)
  c_mat <- vapply(law$laws, bt_cdf, numeric(length(x)), x = x)
  if (length(x) == 1L) c_mat <- matrix(c_mat, nrow = 1L)
  vapply(seq_along(x), function(i) {
    ci <- c_mat[i, ]
    if (all(ci <= 0)) return(0)
    if (all(ci >= 1)) return(1)
    dd_num <- c(0, 0)
    for (k in seq_along(w)) {
      if (ci[k] != 0) dd_num <- .dd_add(dd_num, .dd_two_prod(w[k], ci[k]))
    }
    val <- .dd_div_ratio(dd_num, dd_tot)
    min(1, max(0, val))
  }, numeric(1))
}

# Compare F(x) against target probability p using unnormalized scale-invariant
# raw weights with compensated double-double arithmetic and log tails so neither
# weight rescaling nor normalized-mass rounding perturbs exact boundaries.
# Returns -1 (F < p), 0 (F == p), or +1 (F > p). With strict = TRUE,
# point masses at x are excluded (evaluating the left limit F(x-)).
# MODEL AND ESTIMAND: ask the maintainer before changing them, and record the decision in
# BayesToolsVerse (.agents/decisions/). The computation may change if it still returns the
# same quantities.
#' Compare a mixture probability with the quantile level
#'
#' Supplies monotone comparisons to `.mixture_quantile()`.
#'
#' @section Model and estimand of a signed CDF difference:
#' Return the sign of \eqn{F(x)-p}, replacing \eqn{F(x)} by
#' \eqn{F(x^-)=P(X<x)} for `strict`.
#'
#' @section Derivation:
#' 1. For the left limit give coincident atoms zero numerator.
#'    Let `left_mask` select \eqn{L=\{j:F_j(x)>1/2\}} after that
#'    replacement. Let \eqn{R} be its complement and \eqn{W_A=\sum_{j\in A}w_j}.
#' 2. Write \eqn{F_j=1-S_j} in \eqn{L} and multiply by the total weight.
#'    \deqn{W[F(x)-p]=W_L(1-p)-W_Rp+\sum_{j\in R}w_j F_j(x)-\sum_{j\in L}w_j S_j(x).}
#'    `dd_delta` holds the first two terms using the arithmetic of
#'    `.mixture_cdf_eval()`. With no remaining tails compare the rounded
#'    ratio \eqn{W_L/W} directly to `p`.
#' 3. Otherwise add the magnitude of `delta` to the side of its sign.
#'    `.mixture_logsum()` sums each side as
#'    \eqn{m+\log\sum_i e^{l_i-m}} on the log scale with `peak`
#'    \eqn{m=\max_i l_i}. An empty side has log mass \eqn{-\infty}.
#'    Compare `log_pos` to `log_neg`.
#'
#' @section What must not change:
#' Keep the small tails even when a component CDF rounds to one.
#' The left limit retains the full denominator.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-maths-t1.R`, `tests/testthat/test-component-law.R`
#'
#' @param law Mixture.
#' @param x Candidate quantile.
#' @param p Probability level.
#' @param strict Use the left limit.
#' @return Minus one, zero or one.
#' @noRd
.mixture_cdf_sign <- function(law, x, p, strict = FALSE) {
  w <- if (!is.null(law$raw_weights)) law$raw_weights else law$probability
  log_w <- log(w)
  left_mask <- logical(length(w))
  pos_logs <- numeric()
  neg_logs <- numeric()
  for (k in seq_along(law$laws)) {
    child <- law$laws[[k]]
    if (strict && child$distribution == "point" && child$lower == x) next
    tails <- .law_log_tails(child, x)
    if (tails$log_lower > tails$log_upper) {
      left_mask[k] <- TRUE
      if (is.finite(tails$log_upper)) neg_logs <- c(neg_logs, log_w[k] + tails$log_upper)
    } else if (is.finite(tails$log_lower)) {
      pos_logs <- c(pos_logs, log_w[k] + tails$log_lower)
    }
  }
  dd_L <- .dd_sum(w[left_mask])
  dd_R <- .dd_sum(w[!left_mask])
  dd_tot <- .dd_add(dd_L, dd_R)
  # Pure discrete jump (no continuous tails): share the exact double-double ratio
  # with .mixture_cdf_eval() so bt_quantile(m, bt_cdf(m, x)) agrees identically.
  if (!length(pos_logs) && !length(neg_logs)) {
    cdf_val <- if (!any(left_mask)) 0 else if (all(left_mask)) 1 else min(1, max(0, .dd_div_ratio(dd_L, dd_tot)))
    if (cdf_val == p) return(0L)
    return(if (cdf_val > p) 1L else -1L)
  }
  # Exact symmetric baseline: W_L * (1 - p) - W_R * p in double-double.
  dd_1mp <- .dd_add(c(1, 0), c(-p, 0))
  term_L <- .dd_add(.dd_mul_d(dd_L, dd_1mp[1L]), .dd_mul_d(dd_L, dd_1mp[2L]))
  term_R <- .dd_mul_d(dd_R, p)
  dd_delta <- .dd_add(term_L, c(-term_R[1L], -term_R[2L]))
  delta <- dd_delta[1L] + dd_delta[2L]
  if (delta > 0) pos_logs <- c(pos_logs, log(delta))
  if (delta < 0) neg_logs <- c(neg_logs, log(-delta))
  log_pos <- .mixture_logsum(pos_logs)
  log_neg <- .mixture_logsum(neg_logs)
  if (log_pos == log_neg) 0L else if (log_pos > log_neg) 1L else -1L
}

# MODEL AND ESTIMAND: ask the maintainer before changing them, and record the decision in
# BayesToolsVerse (.agents/decisions/). The computation may change if it still returns the
# same quantities.
#' Generalized inverse across jumps and gaps
#'
#' Implements `bt_quantile()` for a mixture.
#'
#' @section Model and estimand of the first crossing of a mixture CDF:
#' For \eqn{0<p<1} seek \eqn{\inf\{x:\sum_j\pi_j F_j(x)\ge p\}}.
#' Use the outer support endpoints at zero and one.
#'
#' @section Derivation:
#' 1. Below the smallest component quantile every CDF is below `p`.
#'    At the largest every CDF reaches it. Their range gives `bounds`.
#' 2. At an atom \eqn{a} test \eqn{F(a^-)<p\le F(a)} with
#'    `.mixture_cdf_sign()`. If the lower bound already reaches `p` it
#'    is the answer. Otherwise keep a strict lower and weak upper bracket.
#' 3. Bisect, moving the upper bound on equality. Return that bound when
#'    `mid` cannot split the interval or after 160 iterations.
#'
#' @section What must not change:
#' Equality at the left limit can represent an entire gap. Return its
#' left edge. Averaging component quantiles does not invert the mixture.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-component-law.R`, `tests/testthat/test-maths-t1.R`
#'
#' @param law Mixture.
#' @param p Probability levels.
#' @return Mixture quantiles.
#' @noRd
.mixture_quantile <- function(law, p) {
  q <- lapply(law$laws, bt_quantile, p = p)
  vapply(seq_along(p), function(i) {
    bounds <- range(vapply(q, "[[", 0, i))
    if (bounds[1L] == bounds[2L] || p[i] == 0) return(bounds[1L])
    if (p[i] == 1) return(bounds[2L])
    atoms <- Filter(function(x) x$distribution == "point", law$laws)
    for (a in atoms) {
      if (.mixture_cdf_sign(law, a$lower, p[i], strict = TRUE) < 0L &&
          .mixture_cdf_sign(law, a$lower, p[i], strict = FALSE) >= 0L) {
        return(a$lower)
      }
    }
    if (.mixture_cdf_sign(law, bounds[1L], p[i]) >= 0L) return(bounds[1L])
    if (.mixture_cdf_sign(law, bounds[2L], p[i]) < 0L) {
      .law_error("Cannot resolve this mixture quantile. Rescale its components.")
    }
    # Invert monotonically. An entire gap between two components can
    # have a constant CDF; the quantile is its leftmost solution.
    for (iteration in seq_len(160L)) {
      mid <- bounds[1L] / 2 + bounds[2L] / 2
      if (mid == bounds[1L] || mid == bounds[2L]) return(bounds[2L])
      if (.mixture_cdf_sign(law, mid, p[i]) >= 0L) bounds[2L] <- mid else bounds[1L] <- mid
    }
    if (.mixture_cdf_sign(law, bounds[2L], p[i]) < 0L) {
      .law_error("Cannot resolve this mixture quantile. Rescale its components.")
    }
    bounds[2L]
  }, 0)
}
