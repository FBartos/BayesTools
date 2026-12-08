# The dilution role of the coefficient of a term outside a diluted R-squared
# budget, and the representability of that coefficient in the emitted model.
#
# Roles. The dilution design needs one of three roles of the coefficient of
# such a term (its prior draw times its 'multiply_by' multiplier): absent
# (zero on every draw), a known offset (one nonzero constant) or compulsory
# (nonzero with probability one and not constant); a coefficient that is zero
# with positive probability is another inclusion owner. Roles are properties
# of the real-valued model that the priors declare
# (.bt_R2_dilution_multiplier_law()): a node with a continuous law has no
# point mass, combinations of operands that depend on disjoint sets of
# independently declared priors keep the claims their operands establish,
# and operands that share a node establish no more than their range does:
# s / s and s - s are not folded, so their constancy is unknown. The
# identities 1 ^ x = 1, x ^ 0 = 1 and 0 * x = 0 hold for every finite x and
# are folded when x is established. A coefficient whose prior is continuous
# given its parameters has a continuous law given them, so its product with
# a nonzero multiplier that does not depend on the coefficient's node varies
# even when the multiplier shares a node with those parameters
# (.bt_R2_dilution_prior_role(): normal(0, tau) times tau); the guard below
# bounds that product by the marginals of its factors, and its variation in
# double precision by probe boxes of positive probability
# (.bt_R2_guard_varies()).
#
# Representability. JAGS evaluates the emitted coefficient in double
# precision, where its role can differ from the role in the reals: an exact
# zero (exp(s) with s ~ U(-1000, -900), (1e16 + s) - 1e16, a Gamma(0.01, 1)
# draw below the smallest subnormal), a subnormal, infinite or undefined
# value of the coefficient or of an operation inside it (1e200 * s inside
# (1e200 * s) * 1e-200), a parameter of a conditional law computed as 0 or
# infinity, or a value that varies in the reals but is one double over the
# support (1e16 + s). The coefficient of a term whose role counts (an offset
# or a compulsory direction) is certified
# (.bt_R2_dilution_coefficient_guard()) when such a difference has prior
# probability at most .bt_R2_tau, and refused otherwise.
#
# Enclosures (.bt_R2_evaluate()). An expression is evaluated over boxes of
# its leaves (the nodes with a scalar law) in interval arithmetic whose ends
# contain both the real value and every double JAGS can compute: + - * / and
# sqrt(), correctly rounded, are widened by .bt_R2_ulps_basic unit in the
# last place where their result is inexact (checked with the error-free
# transformations of Knuth and Dekker, so that 1 - 1 is exactly 0); this also
# covers a fused multiply-add of a product and a sum, and JAGS evaluates
# chained sums and products left to right, as R parses them. exp(), log(),
# pow() and ilogit(), whose library implementations differ, are widened by
# .bt_R2_ulps_library units; the draw of a leaf by .bt_R2_ulps_draw units of
# its value (its sampler's rounding), plus the arithmetic of a generated node
# (the 'ulps' of its leaf), plus the absolute error of a location-scale draw
# location + scale * z (its 'offset', .bt_R2_location_offset()), plus, for
# a truncated Laplace law, the distance of JAGS's draw through its quantile
# function from the real draw (its 'quantum', .bt_R2_laplace_reach()), and
# the probability that a sampler leaves its law (an underflow of the unit-rate
# Gamma draw, .bt_R2_gamma_sampler_underflow()) is the 'extra' of its leaf.
#
# The common gate (.bt_R2_gate(), its own section below). Every acceptance
# of the doubles of an emitted expression is the decision of one function,
# whatever rule bounds its value: the probability that some node of the
# emitted tree (the expression, each operation as JAGS evaluates it, each
# leaf and number) leaves its range (.bt_R2_gate_root for the coefficient, a
# finite normal double at least 2^-1021; .bt_R2_gate_inner for every other
# node, a finite normal double or an exact zero of the reals), or that a leaf
# leaves its law, must be at most .bt_R2_tau. When some node leaves its
# range, a node whose nodes below all keep theirs does, so the gate adds the
# leaves' 'extra' and, over the nodes, a bound on the probability that the
# node leaves its range while the nodes below keep theirs
# (.bt_R2_guard_value()); in-place enclosures of every node on the whole
# support decide it at once when none can leave its range
# (.bt_R2_gate_box()). The coefficient guard, the zero flags of generated
# coordinates (.bt_R2_components_zero(), among them those of the nodes of an
# R-squared budget in R/priors-R2-gates.R) and the parameters of conditional
# laws (.bt_R2_conditional_resolve()) all call it.
#
# Value tiers (.bt_R2_guard_value()), each an upper bound on the probability
# that one node leaves a range while the nodes below it keep theirs. (a) An
# enclosure over the whole support inside the range: none. (b) A product or
# quotient of factors (.bt_R2_guard_product()): the partial products are
# nodes below it, inside their ranges, so the product is the real product of
# its factors' doubles to a few rounding errors, and it is inside the range
# when each factor other than a constant is inside its share of the range's
# binary exponents (the lower and the upper end separately, at the even
# split or, for two factors, uneven ones); the bound is the sum of those of
# the factors (no independence between them needed). (c) An expression of
# one leaf: branch and bound over the support of that leaf
# (.bt_R2_guard_bnb()): boxes with a bad enclosure are split (at the
# midpoint, or at the midpoint of the binary exponents for wide boxes) until
# they are clean or negligible, and the prior probability of the remaining
# boxes is bounded from the declared law of the leaf (.bt_R2_law_mass(): the
# smaller of the differences of its distribution and survival functions and
# of the width times the largest density, which bounds the narrow boxes where
# those differences cancel, each from bounds that include the rounding of
# the logarithms they are computed from; see "Bounds on the probabilities of
# a law" below). (d) An operation of several
# leaves (.bt_R2_guard_boxed()): its operands are inside the inner range,
# the operand of a square root or a positive power also inside the preimage
# of the range at the cost of its own bound, and on boxes of the leaves at a
# tail level whose exclusion mass comes from their declared laws
# (.bt_R2_leaf_box()) the bound is that exclusion mass plus the probability
# of a result outside the range from operands in their boxes, which is none
# where interval arithmetic excludes it. For a sum or difference of operands
# a and b that depend on disjoint sets of independently declared priors, the
# rounded sum is below a threshold m only when |a_d + b_d| < m' (m two
# doubles up), and |a_d + b_d| >= |a + b| - e_a - e_b with e_a and e_b the
# errors of the operands' doubles on the boxes (.bt_R2_abs_error(): the
# widening above, propagated); so it adds at most 2 (m' + e_a + e_b) sup f,
# with sup f the bound on the density of either operand
# (.bt_R2_density_bound()). Two independent standard normals give about
# 1e-14 (the exact small-ball probability of their sum is 1 / sqrt(2) of the
# bound); the draw of s ~ N(1e5, 1) is known only to its widening of about
# 6e-11, so s - 1e5 and s - t with t ~ N(1e5, 1) stay above .bt_R2_tau. A sum
# of two operands of one sign is below m only when both are, and above M
# only when one is above M / 2 (.bt_R2_guard_sum()). Anything else, such as
# a sum of operands that share a node and can have opposite signs, is not
# certified and is refused where its role counts.
#
# Conditional laws. JAGS draws a node whose declared prior has expression
# parameters from its family given the doubles of those parameters
# (.bt_R2_conditional_law(): normal, t, Cauchy and Laplace priors with any
# location and scale and any truncation, and the coordinates of multivariate
# normal, t and Cauchy priors; gamma and exponential priors by their shape
# and rate, inverse gamma priors by their shape and scale, beta priors by
# their shapes, lognormal priors; the last four untruncated). Its law is
# bounded conditionally on the parameters: P(x in A) <= P(theta outside B) +
# sup over theta in B of P(x in A | theta), with B a box of parameter values
# whose exclusion mass is bounded from boxes of the parameters' leaves (a
# union over the parameters, .bt_R2_conditional_rows()), per branch of the
# indicators of their nodes (the largest over the branches), and the
# supremum at the worst corner of B (.bt_R2_conditional_mass(), from the
# monotonicity of each family's probabilities in its parameters, checked on
# grids in the tests; for a truncated location-scale law the largest of
# bounds on pieces of B, each the probability given the truncation taken
# jointly through the hazard where that is monotone,
# .bt_R2_location_scale_log_mass(); all of them bounds that include the
# rounding of their logarithms). A truncated law whose draw has an error
# that depends on its parameters (a location-scale law with a nonzero
# location, a truncated Laplace law) is searched on boxes of the double of
# its draw, its support widened at each finite end by that error at the
# row's parameters (.bt_R2_draw_reach()). The parameters' expressions pass the common
# gate, which is charged to the leaf's 'extra'.

# The prior probability, per coefficient, at or below which a difference
# between the double-precision value of a coefficient and its real role is
# accepted. An unintended exact-zero spike of prior mass p0 acts as a spike
# and slab component whose posterior mass is about p0 times the Bayes factor
# for a zero coefficient, so p0 must stay negligible even after a large Bayes
# factor; an ordinary crossing of zero by a continuous prior (as of
# prior_par_s_tau - 1, the Gamma(2.5, 2.5) scale of a multivariate t prior
# minus 1) puts about 1e-16 on the doubles that round to zero and must pass.
# The budget bounds a spike on a value that changes the role of a
# coefficient because a likelihood can multiply its posterior mass by a Bayes
# factor. A value of the lattice of JAGS's uniform generator (2^-32: an exact
# zero of uniform(-1, 1), drawn as -1 + 2 U, at U = 1/2) is drawn only where
# JAGS forward-samples a node (one without observed descendants), where no
# likelihood acts on it: there an exact zero is a value of the support with
# positive density, and nothing downstream reads it differently; a node with
# a likelihood is drawn by a sampler that places no mass on such a value. So
# the guard models the rounding of each law to doubles and the arithmetic of
# JAGS's samplers on their real-valued variates (the Gamma underflow, the t
# ratio, the inversion of a truncated Laplace law, the offset of a
# location-scale draw), not the 2^-32 lattice of the uniform generator.
.bt_R2_tau <- 1e-12

# The widening, in units in the last place, of the correctly rounded
# operations (+ - * / sqrt), of the library functions (exp, log, pow,
# ilogit) and of the draw of a leaf.
.bt_R2_ulps_basic <- 1L
.bt_R2_ulps_library <- 4L
.bt_R2_ulps_draw <- 4L

# The smallest positive normal double, and the largest finite one.
.bt_R2_normal_min <- 2^-1022
.bt_R2_double_max <- .Machine$double.xmax

# The ranges of the magnitude of a node of an emitted expression in the
# common gate (.bt_R2_gate()): list(lo, hi, zero = <an exact zero of the
# reals is admitted>). The emitted coefficient (the root) is a normal double
# at least 2^-1021, so that its product with the data keeps its relative
# precision, and finite; every other node (an intermediate, a leaf or a
# constant) is a finite normal double or an exact zero of the reals.
.bt_R2_gate_root <- list(lo = 2^-1021, hi = .Machine$double.xmax, zero = FALSE)
.bt_R2_gate_inner <- list(lo = 2^-1022, hi = .Machine$double.xmax, zero = TRUE)

# The ranges of the parameters of a conditional law in the common gate
# (.bt_R2_conditional_resolve()): a location is an inner node, a scale,
# precision, rate or shape a finite normal double (and positive, which the
# real analysis establishes).
.bt_R2_gate_positive <- list(lo = 2^-1022, hi = .Machine$double.xmax, zero = FALSE)

# ---------------------------------------------------------------------------
# Bounds on the probabilities of a law. Every probability that the guard
# takes from a law is an upper bound, and every mass that a truncation
# retains a lower bound, that includes the rounding of the numbers it is
# computed from: the argument of a library function (a standardized value
# (q - location) / scale, a scaled value q rate, a logarithm) is enclosed in
# the reals (.bt_R2_enclose(), .bt_R2_down(), .bt_R2_up()), the function is
# evaluated at the end of the enclosure that makes the probability larger
# (or smaller), and a logarithm L of a probability or a density that it
# returns is taken within .bt_R2_log_allowance(L) of the exact one. Two such
# logarithms of magnitude |L| differ by that allowance, about 2^-46 |L|, so a
# difference of distribution functions where a truncation retains little
# mass (normal(-1e4, 1) T(0,): |log C| = 5e7, an allowance of 7e-7) bounds
# only boxes of a larger relative probability; a narrower box cancels (its
# probability 1e-9 computed as 1e-14 at fb148a5f) and is bounded by its width
# times the largest density, with the same allowance on the density.

# The allowance of a logarithm L of a probability or a density that a library
# function (pnorm(), pt() through pbeta(), pgamma(), pbeta(), log(), exp(),
# lgamma()) computes at a double argument, or that a few operations combine
# from such numbers: 64 units of 2^-52 (|L| + 1), with 'magnitude' the sum of
# the magnitudes of the terms where they can cancel. It covers a few units in
# the last place of the logarithm or of its terms for the library (their tail
# series and continued fractions, whose relative accuracy is a few units)
# and for each rounded operation.
.bt_R2_log_ulps <- 64
.bt_R2_log_allowance <- function(L, magnitude = abs(L)){
  if(is.infinite(L)) 0 else .bt_R2_log_ulps * 2^-52 * (magnitude + 1)
}

# exp() of an upper bound L on a logarithm, rounded up (with the allowance
# of the difference of terms of total magnitude 'magnitude' that L is).
.bt_R2_exp_up <- function(L, magnitude = abs(L)){
  exp(L + .bt_R2_log_allowance(L, magnitude))
}

# The enclosure c(lo, hi) of the real value of a few rounded operations whose
# double is 'value' and whose terms have total magnitude 'magnitude': 16
# units of 2^-52 of the magnitude and 2^-1060 (the error of a result in the
# subnormal range); an infinite value is exact (an infinite operand).
.bt_R2_enclose <- function(value, magnitude = abs(value)){
  if(is.na(value) || is.infinite(value)){
    return(c(value, value))
  }
  e <- 2^-48 * magnitude + 2^-1060
  c(value - e, value + e)
}

# The lower and the upper end of the enclosure of the real value of one or
# two rounded operations (a product, a quotient, a library log() or exp()) of
# double 'x'; an infinite double from an overflow is at least the largest
# double in magnitude, a genuine infinity keeps an infinite end on its side.
.bt_R2_down <- function(x){
  if(is.na(x) || x == -Inf) return(x)
  if(x == Inf) return(.Machine$double.xmax * (1 - 2^-48))
  x - abs(x) * 2^-48 - 2^-1060
}

.bt_R2_up <- function(x){
  if(is.na(x) || x == Inf) return(x)
  if(x == -Inf) return(-.Machine$double.xmax * (1 - 2^-48))
  x + abs(x) * 2^-48 + 2^-1060
}

# The enclosures of the standardized value (q - location) / scale (scale >
# 0), of (log(q) - location) / scale (q > 0), and of the logarithms log(x r)
# and log(s / q) of positive doubles (from their logarithms, so that x r can
# be out of range: pgamma(2^-1021, 0.01, rate = 1e-100) is 0, while the
# probability is 8.5e-5).
.bt_R2_standardized <- function(q, location, scale){
  if(is.infinite(q)) return(c(q, q))
  d <- q - location
  c(.bt_R2_down(.bt_R2_down(d) / scale), .bt_R2_up(.bt_R2_up(d) / scale))
}

.bt_R2_log_standardized <- function(q, location, scale){
  if(q == Inf) return(c(Inf, Inf))
  log_q <- log(q)
  d <- .bt_R2_enclose(log_q - location, abs(log_q) + abs(location))
  c(.bt_R2_down(d[[1L]] / scale), .bt_R2_up(d[[2L]] / scale))
}

.bt_R2_log_product <- function(x, r){
  if(!(x > 0)) return(c(-Inf, -Inf))
  if(x == Inf) return(c(Inf, Inf))
  .bt_R2_enclose(log(x) + log(r), abs(log(x)) + abs(log(r)))
}

.bt_R2_log_quotient <- function(s, q){
  if(!(q > 0)) return(c(Inf, Inf))
  if(q == Inf) return(c(-Inf, -Inf))
  .bt_R2_enclose(log(s) - log(q), abs(log(s)) + abs(log(q)))
}

# A bound on log(exp(x) - exp(y)) for log probabilities y < x: an upper bound
# ('upper') from an upper bound x of the larger and a lower bound y of the
# smaller probability, a lower bound from the reverse; -Inf where they do not
# separate.
.bt_R2_log_difference <- function(x, y, upper){

  if(is.na(x) || is.na(y) || x == -Inf || !(y < x)){
    return(-Inf)
  }
  if(y == -Inf){
    return(x)
  }
  t <- y - x
  rest <- if(t > -log(2)) log(-expm1(t)) else log1p(-exp(t))
  value <- x + rest
  e <- .bt_R2_log_allowance(value, abs(x) + abs(rest) + abs(t))

  if(upper) min(0, value + e) else value - e
}

# A lower bound on log(1 - exp(x) - exp(y)) from upper bounds x and y on the
# logarithms of two disjoint outer tails: exp(), the two subtractions and the
# subtraction of 2^-50 round by at most 2^-50 in all (the terms are at most
# 1), and the logarithm takes its allowance; -Inf below 2^-40.
.bt_R2_log_middle <- function(x, y){
  middle <- 1 - exp(x) - exp(y)
  if(is.na(middle) || !(middle > 2^-40)){
    return(-Inf)
  }
  L <- log(middle - 2^-50)

  L - .bt_R2_log_allowance(L)
}

# Bounds c(lo, hi) on log P(Z <= z) ('lower') or log P(Z >= z) of a standard
# law (.bt_R2_standard_log_p()) for z in the enclosure 'z'; a library warning,
# an error or a value that is not a number establishes nothing (the bounds
# -Inf and 0).
.bt_R2_standard_log_tail <- function(z, standard, df, lower){

  at <- function(x, up){
    L <- tryCatch(.bt_R2_standard_log_p(x, standard, df, lower), warning = function(w) NA_real_,
                  error = function(e) NA_real_)
    if(is.na(L)) return(if(up) 0 else -Inf)
    if(up) min(0, L + .bt_R2_log_allowance(L)) else L - .bt_R2_log_allowance(L)
  }

  if(lower) c(at(z[[1L]], FALSE), at(z[[2L]], TRUE)) else c(at(z[[2L]], FALSE), at(z[[1L]], TRUE))
}

# An upper bound on the logarithm of the largest standard density on the
# enclosure 'z' (unimodal at 0).
.bt_R2_standard_log_density_sup <- function(z, standard, df){

  nearest <- if(z[[1L]] <= 0 && z[[2L]] >= 0) 0 else if(z[[1L]] > 0) z[[1L]] else z[[2L]]
  L <- .bt_R2_standard_log_d(nearest, standard, df)

  L + .bt_R2_log_allowance(L)
}

# Bounds c(lo, hi) on log P(G <= y) ('lower') or log P(G >= y) of G ~
# Gamma(k, 1) for y in exp() of the enclosure 'log_y'. The lower tail
# increases in y, so its upper bound is taken at the largest y (moved up)
# and its lower bound at the smallest (moved down), the upper tail the
# reverse. Below exp(-700), where y is not a normal double, y^k e^-y /
# Gamma(k + 1) <= P(G <= y) <= y^k / Gamma(k + 1) (the density of G is between
# u^(k - 1) e^-y / Gamma(k) and u^(k - 1) / Gamma(k) on [0, y]). A library
# warning, an error or a value that is not a number establishes nothing (the
# bounds -Inf and 0).
.bt_R2_gamma_log_tail <- function(log_y, k, lower){

  tail <- function(y) tryCatch(stats::pgamma(y, k, lower.tail = lower, log.p = TRUE),
                               warning = function(w) NA_real_, error = function(e) NA_real_)
  at <- function(l, up){
    if(is.na(l)) return(if(up) 0 else -Inf)
    if(l == -Inf) return(if(lower) -Inf else 0)
    if(l == Inf) return(if(lower) 0 else -Inf)
    if(l < -700){
      small <- k * l - lgamma(k + 1)
      e <- .bt_R2_log_allowance(small, abs(k * l) + abs(lgamma(k + 1)))
      if(lower){
        return(if(up) min(0, small + e) else small - exp(l) - e)
      }
      return(if(up) 0 else .bt_R2_log_difference(0, small + e, FALSE))
    }
    if(l > 709){
      # (y above exp(709): the lower tail's lower bound and the upper tail's
      # upper bound at the smaller argument exp(709))
      if(lower && up) return(0)
      if(!lower && !up) return(-Inf)
      L <- tail(exp(709))
    }else{
      y <- exp(l)
      # (the argument moved to the side that enlarges the bounded tail, or
      # shrinks it for a lower bound)
      L <- tail(if(up == lower) .bt_R2_up(y) else max(0, .bt_R2_down(y)))
    }
    if(is.na(L)) return(if(up) 0 else -Inf)
    if(up) min(0, L + .bt_R2_log_allowance(L)) else L - .bt_R2_log_allowance(L)
  }

  if(lower) c(at(log_y[[1L]], FALSE), at(log_y[[2L]], TRUE)) else c(at(log_y[[2L]], FALSE), at(log_y[[1L]], TRUE))
}

# An upper bound on the probability that X ~ Gamma(k, rate r) is at most x.
.bt_R2_gamma_lower <- function(x, k, r){
  min(1, .bt_R2_exp_up(.bt_R2_gamma_log_tail(.bt_R2_log_product(x, r), k, TRUE)[[2L]]))
}

# An upper bound on the largest value of m log(y) - y - lgamma(k) for y in
# exp() of the enclosure 'log_y' (the logarithm of the density of Gamma(k,
# 1) with m = k - 1, and of other laws of a Gamma variable): unimodal at y =
# m for m > 0, decreasing otherwise. The rounding of m from the shapes, of
# log(y) and of lgamma() is in the allowance of the terms' magnitude.
.bt_R2_gamma_log_density_sup <- function(log_y, m, k){

  value <- function(y){
    if(y == Inf){
      return(-Inf)
    }
    if(y == 0){
      return(if(m > 0) -Inf else if(m < 0) Inf else -lgamma(k) + .bt_R2_log_allowance(lgamma(k)))
    }
    log_y <- log(y)
    L <- (if(m == 0) 0 else m * log_y) - y - lgamma(k)
    L + .bt_R2_log_allowance(L, abs(m * log_y) + y + abs(lgamma(k)))
  }
  y_lo <- if(log_y[[1L]] == -Inf) 0 else max(0, .bt_R2_down(exp(log_y[[1L]])))
  y_hi <- if(log_y[[2L]] == Inf) Inf else .bt_R2_up(exp(log_y[[2L]]))
  if(m > 0 && y_lo <= m && m <= y_hi){
    return(value(m))
  }

  max(value(y_lo), value(y_hi))
}

# An upper bound on the probability that JAGS's gamma sampler (rgamma() of
# its jrmath library, also the Gamma coordinates of dgamma() and ddirch())
# leaves the law of its draw by an underflow: it draws the unit-rate variable
# U (for a shape k < 1 as exp(log(p) / k), which underflows) and multiplies it
# by the scale, so the draw is zero or of lost precision when U is below the
# smallest normal (2^-1021 with the rounding of exp()), whatever the rate:
# P(U < 2^-1021) <= 2^(-1021 k) / Gamma(k + 1), times 4 for the granularity of
# the uniforms of JAGS's generators (32 bits: P(V < t) <= t + 2^-32 <= 3 t
# wherever V can be below t) and its acceptance step (the factor 4 instead of
# 3 also covers the rounding of exp() of the exponent, a relative error below
# 2^-40 for the exponents above the smallest double). For k >= 1 (algorithm
# GD) it is below 2^-1021. The t sampler (rt(), for dt() and so for the t and
# Cauchy laws) draws a Gamma variable too: .bt_R2_t_sampler_underflow(). JAGS's
# other samplers that the guard certifies do not: rexp() multiplies a unit
# exponential that is at least 2^-33 (no underflow), rbeta() (Cheng's
# algorithms BB and BC) returns a / (a + w), which is zero or subnormal only
# where the real draw is below about 2^-1022 (w capped at the largest
# double), and the inverse gamma of BayesTools (dbt_invgamma) inverts its
# distribution function at one uniform and stops the model on a draw that is
# not finite and positive; the tails of their laws at the guard's thresholds
# cover them.
.bt_R2_gamma_sampler_underflow <- function(k){
  min(1, 4 * exp(-1021 * log(2) * k - lgamma(k + 1)))
}

# An upper bound on the probability that JAGS's sampler of a t law with 'df'
# degrees of freedom (dt(), also a Cauchy law, df = 1; DT::r() draws rt(df) /
# sqrt(precision) + location) leaves its law: rt() divides a normal variate
# by sqrt(rchisq(df) / df), and rchisq(df) is rgamma(df / 2, 2), so where its
# unit-rate Gamma variable underflows (.bt_R2_gamma_sampler_underflow() at
# the shape df / 2) the draw is infinite or of lost precision: t(0, 1, 0.04)
# is infinite in 34 of 1e8 draws of JAGS 5.0.2 (the bound is 2.9e-6). A
# truncated law ('truncated') is drawn from those draws by rejection where
# its truncation keeps more than a quarter of the law
# (RScalarDist::randomSample(), which accepts an infinite draw on an open
# side), so the probability is at most u / (1/4 - u), with the rounding of
# JAGS's retained mass; a truncation that keeps less is drawn by inversion,
# without a Gamma variable.
.bt_R2_t_sampler_underflow <- function(df, truncated = FALSE){
  u <- .bt_R2_gamma_sampler_underflow(df / 2)
  if(!truncated){
    return(u)
  }
  retained <- 0.25 * (1 - 2^-20) - u

  if(retained > 0) min(1, u / retained) else 1
}

# The absolute error of JAGS's double of a location-scale draw (dnorm(),
# dt(), ddexp(), their truncations, and the coordinates of dmt()) beyond the
# relative widening of a leaf (.bt_R2_ulps_draw): the sampler computes
# location + scale * z, so the double x of the draw y (the law with the scale
# that the sampler rounds, inside the outward rounding of the scales) has
# |x - y| <= u |y - location| + u |x| with u = 2^-53, which is within a few
# units of |x| plus 2^-52 |location|. Where the draw cancels against its
# location that absolute part dominates: normal(-1e5, 1) T(0,) is drawn as
# -1e5 + y with y >= 1e5 on the grid of the doubles near 1e5, exactly 0 with
# probability about 7e-7 (6.5e-7 in 2e7 draws of JAGS 5.0.2), while its law
# puts about 4e-303 below 2^-1021.
.bt_R2_location_offset <- function(location){
  2^-52 * max(abs(location)) * (1 + 2^-40)
}

# Where JAGS's draws of a truncated Laplace law (ddexp() T(, ); untruncated,
# it draws mu +- s E exactly) lie relative to the real draws y of that law
# they stand for, for locations in 'location' and scales in 'scales'
# (ranges): with 'up', a point at least every draw from y <= x and every y
# whose draw is at most x (the draw of a y <= x is at most the reach of x);
# else a point at most every draw from y >= x and every y whose draw is at
# least x. JAGS 5.0.2 draws a truncation that keeps at most a quarter of the
# law by inversion (RScalarDist::randomSample()), at a probability uniform
# over the truncation (in logarithms in a tail), and its quantile function
# (DDexp::q()) maps a probability of the upper half through 1 - p: there it
# draws the upper-tail probability p = P(X > y) = exp(-(y - mu) / s) / 2
# rounded to a multiple of 2^-53, the quantile mu - s log(2 r) of an r
# within e = c 2^-54 of p, which is infinite where r = 0: c = 1 in its
# upper-tail branch, which it takes where P(X < lower) > 3/4 (the lower
# truncation 'lower' more than log(2) scales above every location: the
# rounding of 1 - p to nearest, r = 1 - (1 - p) then exact), else c = 4 (the
# central branch also rounds plower + u (pupper - plower) near 1, a few such
# errors). Below the location it
# takes p = P(X < y) as exp(log(p)), whose underflow moves p by at most e =
# 2^-1074 with the rounding of exp() (to 0, an infinite draw). The quantile
# is monotone in r and the error of r does not depend on y, so both
# questions have the answer the quantile of p(x) + e or p(x) - e: above the
# location, x - s log(1 + e / p) below x and x + s (-log(1 - e / p)) above
# it (infinite for p <= e); below the location, x - s (-log(1 - e / p)) and
# x + s log(1 + e / p); with p at the location and scale of the box that make
# e / p largest. Where e / p > 1 the side of s log(1 + e / p) is also the
# quantile of about 2 e itself: mu - s log(exp(-d / s) + 2 e) >= mu + min(d,
# s log(1 / (2 e))) - s log(2) (d = x - mu; and the mirror image below the
# location), at the corners of the box, which keeps that end away from x
# far out. 2^-50 s covers the relative rounding of p elsewhere. So
# laplace(-30, 1) T(0, ) is drawn on about 420 doubles, 1e-3 of them
# infinite, and laplace(-37, 1) T(0, ) only as infinity, while laplace(30,
# 1) T(, 0) is drawn accurately (each in 20,000 draws of JAGS 5.0.2).
.bt_R2_laplace_reach <- function(location, scales, x, up, lower = -Inf){
  if(is.na(x) || anyNA(location) || anyNA(scales)){
    return(if(up) Inf else -Inf)
  }
  s1 <- scales[[1L]]
  s2 <- scales[[2L]] * (1 + 2^-40)
  # (log(1 / (2 e)) above the location: 53 log(2) in the upper-tail branch,
  # with a margin for JAGS's rounding of P(X < lower), else 51 log(2))
  tail_branch <- isTRUE(lower - location[[2L]] >= s2 * log(2) * (1 + 2^-20))
  edge <- if(tail_branch) 53 * log(2) else 51 * log(2)
  # (the largest distances of x above and below a location, and log(e / p):
  # 2 c 2^-54 exp(above / s1) and 2 2^-1074 exp(below / s1))
  above <- if(x > location[[1L]]) .bt_R2_up(x - location[[1L]]) else 0
  below <- if(x < location[[2L]]) .bt_R2_up(location[[2L]] - x) else 0
  ratio <- function(distance, edge){
    log_ratio <- .bt_R2_up(distance / s1) - edge
    log_ratio + 2^-40 * (1 + abs(log_ratio))
  }
  plus <- ratio(above, edge)
  minus <- ratio(below, 1073 * log(2))
  # (s (-log(1 - e / p)), infinite where e >= p; and s log(1 + e / p))
  away <- function(log_ratio) if(!(log_ratio < -2^-20)) Inf else s2 * -log1p(-exp(log_ratio)) * (1 + 2^-40)
  toward <- function(log_ratio){
    s2 * (if(log_ratio > 0) .bt_R2_up(log_ratio + log1p(exp(-log_ratio))) else log1p(exp(log_ratio))) * (1 + 2^-40)
  }
  floor <- s2 * 2^-50
  if(up){
    # (above the location: the quantile of p - e; below it: of p + e, at most
    # max(x, mu2 - s1 log(1 / (2 e))) + s2 log(2))
    reach <- .bt_R2_up(x + max(away(plus), floor))
    if(minus > 0){
      reach <- max(reach, min(.bt_R2_up(x + toward(minus)),
                              .bt_R2_up(max(x, .bt_R2_up(location[[2L]] - .bt_R2_down(1073 * log(2) * s1))) +
                                          s2 * log(2) * (1 + 2^-40))))
    }else{
      reach <- max(reach, .bt_R2_up(x + max(toward(minus), floor)))
    }
    return(if(is.na(reach)) Inf else reach)
  }
  # (below the location: the quantile of p - e; above it: of p + e, at least
  # min(x, mu1 + s1 log(1 / (2 e))) - s2 log(2))
  reach <- .bt_R2_down(x - max(away(minus), floor))
  if(plus > 0){
    reach <- min(reach, max(.bt_R2_down(x - toward(plus)),
                            .bt_R2_down(min(x, .bt_R2_down(location[[1L]] + .bt_R2_down(edge * s1))) -
                                          s2 * log(2) * (1 + 2^-40))))
  }else{
    reach <- min(reach, .bt_R2_down(x - max(toward(plus), floor)))
  }

  if(is.na(reach)) -Inf else reach
}

# The largest distance between a draw of a truncated Laplace law at the
# point x and the real draw there (.bt_R2_laplace_reach()).
.bt_R2_laplace_quantum <- function(location, scales, x, lower = -Inf){
  max(.bt_R2_up(x - .bt_R2_laplace_reach(location, scales, x, FALSE, lower)),
      .bt_R2_up(.bt_R2_laplace_reach(location, scales, x, TRUE, lower) - x))
}

# ---------------------------------------------------------------------------
# Doubles.

# The double next to the double 'x' upwards ('up') or downwards; the
# infinities and NA are returned as they are.
.bt_double_step <- function(x, up){

  if(is.na(x) || is.infinite(x)){
    return(x)
  }
  if(x == 0){
    return(if(up) 2^-1074 else -2^-1074)
  }
  m <- abs(x)
  away <- (x > 0) == up
  if(m < 2^-1022 || (m == 2^-1022 && !away)){
    # (the subnormal spacing, also from the smallest normal towards zero)
    spacing <- 2^-1074
  }else{
    e <- floor(log2(m))
    if(2^e > m) e <- e - 1
    if(2^(e + 1) <= m) e <- e + 1
    spacing <- 2^(e - 52)
    # (towards zero from a power of two the spacing below it is half)
    if(!away && m == 2^e) spacing <- spacing / 2
  }

  x + if(up) spacing else -spacing
}

.bt_double_steps <- function(x, k, up){
  for(i in seq_len(k)) x <- .bt_double_step(x, up)
  x
}

# Whether the double 's' = fl(a + b) is the exact sum of the doubles 'a' and
# 'b' (Knuth's two-sum error is zero).
.bt_double_exact_sum <- function(a, b, s){

  if(!is.finite(s) || !is.finite(a) || !is.finite(b)){
    return(FALSE)
  }
  bb <- s - a
  ((a - (s - bb)) + (b - bb)) == 0
}

# Whether the double 'p' = fl(a * b) is the exact product of the doubles 'a'
# and 'b' (Dekker's two-product error is zero); FALSE where the splitting
# could overflow or the error underflow.
.bt_double_exact_product <- function(a, b, p){

  if(!is.finite(p) || !is.finite(a) || !is.finite(b)){
    return(FALSE)
  }
  if(p == 0){
    return(a == 0 || b == 0)
  }
  if(abs(a) >= 2^995 || abs(b) >= 2^995 || abs(p) < 2^-968){
    return(FALSE)
  }
  split <- function(x){
    c <- 134217729 * x
    high <- c - (c - x)
    c(high, x - high)
  }
  A <- split(a)
  B <- split(b)

  (((A[[1L]] * B[[1L]] - p) + A[[1L]] * B[[2L]] + A[[2L]] * B[[1L]]) + A[[2L]] * B[[2L]]) == 0
}

# Whether the double 'q' = fl(a / b) is the exact quotient.
.bt_double_exact_quotient <- function(a, b, q){
  is.finite(q) && .bt_double_exact_product(q, b, q * b) && q * b == a
}

# ---------------------------------------------------------------------------
# Interval arithmetic of enclosures list(lo, hi, exact = <one value that is
# exactly the real value>, nan = <undefined somewhere in the box>).

.bt_iv <- function(lo, hi, exact = FALSE){
  list(lo = lo, hi = hi, exact = exact, nan = FALSE)
}

.bt_iv_nan <- function(){
  list(lo = -Inf, hi = Inf, exact = FALSE, nan = TRUE)
}

.bt_iv_constant <- function(value){
  .bt_iv(value, value, exact = TRUE)
}

# An end 'value' of an enclosure, widened outwards by 'ulps' units unless
# 'exact'.
.bt_iv_end <- function(value, exact, ulps, up){
  if(exact || is.infinite(value)) value else .bt_double_steps(value, ulps, up)
}

.bt_iv_add <- function(a, b){

  if(isTRUE(a$nan) || isTRUE(b$nan)){
    return(.bt_iv_nan())
  }
  lo <- a$lo + b$lo
  hi <- a$hi + b$hi
  if(is.nan(lo) || is.nan(hi)){
    return(.bt_iv_nan())
  }
  lo_exact <- .bt_double_exact_sum(a$lo, b$lo, lo)
  hi_exact <- .bt_double_exact_sum(a$hi, b$hi, hi)

  .bt_iv(.bt_iv_end(lo, lo_exact, .bt_R2_ulps_basic, FALSE), .bt_iv_end(hi, hi_exact, .bt_R2_ulps_basic, TRUE),
         exact = a$exact && b$exact && lo_exact)
}

.bt_iv_negate <- function(a){
  a[c("lo", "hi")] <- list(-a$hi, -a$lo)
  a
}

# The enclosure of a product or quotient 'f' (with the exactness check
# 'exact') from the corners of its operands. A corner that is undefined only
# through an infinite end (0 * Inf) is dropped: the infinite end is itself a
# bad intermediate wherever the corner can be approached.
.bt_iv_corners <- function(a, b, f, exact){

  ends_a <- c(a$lo, a$lo, a$hi, a$hi)
  ends_b <- c(b$lo, b$hi, b$lo, b$hi)
  corners <- f(ends_a, ends_b)
  keep <- !is.nan(corners)
  if(!any(keep)){
    return(.bt_iv_nan())
  }
  corners <- corners[keep]
  ends_a <- ends_a[keep]
  ends_b <- ends_b[keep]
  low <- which.min(corners)
  high <- which.max(corners)
  lo_exact <- exact(ends_a[[low]], ends_b[[low]], corners[[low]])
  hi_exact <- exact(ends_a[[high]], ends_b[[high]], corners[[high]])

  .bt_iv(.bt_iv_end(corners[[low]], lo_exact, .bt_R2_ulps_basic, FALSE),
         .bt_iv_end(corners[[high]], hi_exact, .bt_R2_ulps_basic, TRUE),
         exact = a$exact && b$exact && lo_exact)
}

# Whether the enclosure 'a' is the exact zero.
.bt_iv_is_zero <- function(a){
  isTRUE(a$exact) && a$lo == 0 && a$hi == 0
}

.bt_iv_multiply <- function(a, b){

  if(isTRUE(a$nan) || isTRUE(b$nan)){
    return(.bt_iv_nan())
  }
  if(.bt_iv_is_zero(a) || .bt_iv_is_zero(b)){
    # (exactly 0 for every finite operand, in the reals and in double
    # precision; an infinite end of the other operand is itself a bad
    # intermediate)
    return(.bt_iv_constant(0))
  }
  .bt_iv_corners(a, b, `*`, .bt_double_exact_product)
}

.bt_iv_divide <- function(a, b){

  if(isTRUE(a$nan) || isTRUE(b$nan) || (b$lo == 0 && b$hi == 0)){
    return(.bt_iv_nan())
  }
  if(b$lo <= 0 && b$hi >= 0){
    # (a denominator that reaches zero: the quotient is unbounded)
    return(.bt_iv(-Inf, Inf))
  }
  if(.bt_iv_is_zero(a)){
    return(.bt_iv_constant(0))
  }
  .bt_iv_corners(a, b, `/`, .bt_double_exact_quotient)
}

# exp(), log(), sqrt() and ilogit() (increasing) of an enclosure.
.bt_iv_increasing <- function(a, f){

  if(isTRUE(a$nan) || (f %in% c("log", "sqrt") && a$lo < 0)){
    return(.bt_iv_nan())
  }
  apply_f <- function(x){
    switch(f,
      exp    = exp(x),
      log    = log(x),
      sqrt   = sqrt(x),
      # (R's plogis() and JAGS's 1 / (1 + exp(-x)): the smaller and the larger)
      ilogit = c(stats::plogis(x), 1 / (1 + exp(-x)))
    )
  }
  exact_at <- function(x, value){
    switch(f,
      exp    = x == 0,
      log    = x == 1,
      sqrt   = .bt_double_exact_product(value, value, value * value) && value * value == x,
      ilogit = x == 0
    )
  }
  lo <- min(apply_f(a$lo))
  hi <- max(apply_f(a$hi))
  ulps <- if(identical(f, "sqrt")) .bt_R2_ulps_basic else .bt_R2_ulps_library
  lo_exact <- is.finite(a$lo) && exact_at(a$lo, lo)
  hi_exact <- is.finite(a$hi) && exact_at(a$hi, hi)
  lo <- .bt_iv_end(lo, lo_exact, ulps, FALSE)
  hi <- .bt_iv_end(hi, hi_exact, ulps, TRUE)
  if(f %in% c("exp", "sqrt", "ilogit")) lo <- max(0, lo)
  if(identical(f, "ilogit")) hi <- min(1, hi)

  .bt_iv(lo, hi, exact = a$exact && lo_exact)
}

.bt_iv_abs <- function(a){

  if(isTRUE(a$nan) || a$lo >= 0){
    return(a)
  }
  if(a$hi <= 0){
    return(.bt_iv_negate(a))
  }
  .bt_iv(0, max(-a$lo, a$hi))
}

# a ^ b (and pow(a, b)): of an exact constant exponent p by the sign of the
# base (an even power of a base that reaches zero has its minimum at zero, a
# negative power of it a pole); otherwise of a positive base, at the corners.
.bt_iv_power <- function(a, b){

  if(isTRUE(a$nan) || isTRUE(b$nan)){
    return(.bt_iv_nan())
  }
  power_end <- function(x, p, up){
    value <- x^p
    exact <- x %in% c(0, 1) || (p == 2 && .bt_double_exact_product(x, x, value))
    .bt_iv_end(value, exact, .bt_R2_ulps_library, up)
  }
  if(b$exact){
    p <- b$lo
    if(p == 0){
      return(.bt_iv_constant(1))
    }
    if(p == 1){
      return(a)
    }
    integer <- p == round(p)
    even <- integer && p %% 2 == 0
    if(!integer && a$lo < 0){
      return(.bt_iv_nan())
    }
    if(a$lo < 0 && a$hi > 0){
      if(p < 0){
        return(.bt_iv(if(even) 0 else -Inf, Inf))
      }
      if(even){
        return(.bt_iv(0, power_end(max(-a$lo, a$hi), p, TRUE)))
      }
      return(.bt_iv(power_end(a$lo, p, FALSE), power_end(a$hi, p, TRUE)))
    }
    if(p < 0 && (a$lo == 0 || a$hi == 0)){
      return(.bt_iv(if(even || a$lo >= 0) 0 else -Inf, Inf))
    }
    x <- c(a$lo, a$hi)
    low <- which.min(x^p)
    lo <- power_end(x[[low]], p, FALSE)
    hi <- power_end(x[[3L - low]], p, TRUE)
    if(a$lo >= 0 || even) lo <- max(0, lo)
    exact <- a$exact && (a$lo %in% c(0, 1) || (p == 2 && .bt_double_exact_product(a$lo, a$lo, a$lo^2)))
    return(.bt_iv(lo, hi, exact = exact))
  }
  if(a$exact && a$lo == 1){
    return(.bt_iv_constant(1))
  }
  if(!(a$lo > 0)){
    return(.bt_iv_nan())
  }
  corners <- c(a$lo^b$lo, a$lo^b$hi, a$hi^b$lo, a$hi^b$hi)
  corners <- corners[!is.nan(corners)]
  if(length(corners) == 0L){
    return(.bt_iv_nan())
  }

  .bt_iv(max(0, .bt_double_steps(min(corners), .bt_R2_ulps_library, FALSE)),
         .bt_double_steps(max(corners), .bt_R2_ulps_library, TRUE))
}

# The operations of multiplier expressions, with their arities.
.bt_R2_operations <- c("(" = 1L, "exp" = 1L, "log" = 1L, "sqrt" = 1L, "abs" = 1L, "ilogit" = 1L, "*" = 2L,
                       "/" = 2L, "^" = 2L, "pow" = 2L, "+" = 2L, "-" = 2L)

# The operation of the call 'expr' when it is a supported operation with its
# arity (unary + and - included), NULL otherwise.
.bt_R2_operation <- function(expr){

  if(!is.call(expr) || !is.symbol(expr[[1L]])){
    return(NULL)
  }
  operation <- as.character(expr[[1L]])
  n <- length(expr) - 1L
  if(operation %in% c("+", "-") && n == 1L){
    return(operation)
  }
  if(!operation %in% names(.bt_R2_operations) || n != .bt_R2_operations[[operation]]){
    return(NULL)
  }

  operation
}

# The enclosure of the operation 'operation' of the enclosures 'args'.
.bt_iv_apply <- function(operation, args){

  a <- args[[1L]]
  b <- if(length(args) == 2L) args[[2L]]
  switch(
    operation,
    "("   = a,
    "+"   = if(is.null(b)) a else .bt_iv_add(a, b),
    "-"   = if(is.null(b)) .bt_iv_negate(a) else .bt_iv_add(a, .bt_iv_negate(b)),
    "*"   = .bt_iv_multiply(a, b),
    "/"   = .bt_iv_divide(a, b),
    "^"   = ,
    "pow" = .bt_iv_power(a, b),
    "abs" = .bt_iv_abs(a),
    .bt_iv_increasing(a, operation)
  )
}

# ---------------------------------------------------------------------------
# Leaves: the nodes of a resolved expression (.bt_R2_resolve()) with a
# scalar law. A leaf is list(prior = <a scalar continuous prior with numeric
# parameters>, or points = <its finite support>, or opaque = <a law known
# only by list(zero, bounds, continuous)>, or conditional = <a family law
# whose parameters are expressions of other nodes, .bt_R2_conditional_law()>,
# dep = <the independently drawn prior it depends on, NA when not
# established; for a conditional law its own draw, its parameters adding
# theirs>, ulps = <extra widening of its double>, extra = <a bound on the
# probability that its double departs from its law beyond that widening, as
# when the Gamma variables of a ratio underflow, and for a Gamma or t prior
# the underflow of its sampler, .bt_R2_gamma_sampler_underflow() and
# .bt_R2_t_sampler_underflow()>, name = <its
# node>, offset = <the absolute widening of its double, for a location-scale
# prior .bt_R2_location_offset() of its location>, log_retained = <for a
# prior, the lower bound on the log mass its truncation retains,
# .bt_R2_law_log_retained()>, sampler = <for a t law, the part of 'extra'
# from the Gamma variable of its sampler, list(df = <its degrees of freedom,
# or the text of their expression>, charge, near_zero = <for an expression, a
# bound on their prior probability below 0.1>), for messages>).

.bt_R2_leaf <- function(prior = NULL, points = NULL, opaque = NULL, dep, ulps = 0L, extra = 0, name = NULL,
                        conditional = NULL, offset = 0, sampler = NULL){
  if(!is.null(prior) && identical(prior$distribution, "gamma")){
    extra <- extra + .bt_R2_gamma_sampler_underflow(prior$parameters[["shape"]])
  }
  if(!is.null(prior) && identical(prior$distribution, "t")){
    # (the Gamma variable of JAGS's t sampler, also of a Cauchy law)
    truncated <- !all(is.infinite(unlist(prior$truncation[c("lower", "upper")])))
    df <- prior$parameters[["df"]]
    sampler <- list(df = df, charge = .bt_R2_t_sampler_underflow(df, truncated))
    extra <- extra + sampler$charge
  }
  if(!is.null(prior) && isTRUE(prior$distribution %in% c("normal", "t", "cauchy", "laplace"))){
    location <- prior$parameters[[if(identical(prior$distribution, "normal")) "mean" else "location"]]
    if(is.numeric(location) && length(location) == 1L && is.finite(location)){
      offset <- offset + .bt_R2_location_offset(location)
    }
  }
  # (the lower bound on the mass that its truncation retains,
  # .bt_R2_law_log_retained(), computed once for .bt_R2_law_mass())
  log_retained <- if(!is.null(prior)) .bt_R2_law_log_retained(prior)
  # (a truncated Laplace prior: the parameters of the distance of its draw,
  # .bt_R2_laplace_reach(), with the scale that the sampler rounds)
  quantum <- NULL
  if(!is.null(prior) && identical(prior$distribution, "laplace") &&
     !all(is.infinite(unlist(prior$truncation[c("lower", "upper")])))){
    scale <- prior$parameters[["scale"]]
    quantum <- list(location = rep(prior$parameters[["location"]], 2L), scales = scale * c(1 - 2^-40, 1 + 2^-40),
                    lower = prior$truncation[["lower"]])
  }
  list(prior = prior, points = points, opaque = opaque, conditional = conditional, dep = dep, ulps = ulps,
       extra = extra, name = name, offset = offset, log_retained = log_retained, quantum = quantum, sampler = sampler)
}

# Where the draws of the leaf 'leaf' reach beyond its real draws at the point
# x on the side 'up' (.bt_R2_laplace_reach() of its 'quantum', for a
# truncated Laplace law; else x), and their largest distance there
# (.bt_R2_laplace_quantum(); else 0).
.bt_R2_leaf_reach <- function(leaf, x, up){
  if(is.null(leaf$quantum)) x else .bt_R2_laplace_reach(leaf$quantum$location, leaf$quantum$scales, x, up, leaf$quantum$lower)
}

.bt_R2_leaf_quantum <- function(leaf, x){
  if(is.null(leaf$quantum)) 0 else .bt_R2_laplace_quantum(leaf$quantum$location, leaf$quantum$scales, x, leaf$quantum$lower)
}

# The independently drawn priors that the leaf 'leaf' depends on (with the
# parameters of a conditional law); NA when not established.
.bt_R2_leaf_deps <- function(leaf){

  deps <- c(leaf$dep, leaf$conditional$param_deps)
  if(length(deps) == 0L || anyNA(deps)) NA_character_ else unique(deps)
}

# The natural support of a continuous family (its truncation applies on top).
.bt_R2_family_support <- function(prior){

  p <- prior$parameters
  switch(
    prior$distribution,
    gamma     = ,
    invgamma  = ,
    lognormal = ,
    exp       = c(0, Inf),
    beta      = c(0, 1),
    uniform   = c(p[["a"]], p[["b"]]),
    c(-Inf, Inf)
  )
}

# The support of a leaf, c(lo, hi).
.bt_R2_leaf_support <- function(leaf){

  if(!is.null(leaf$points)){
    return(range(leaf$points))
  }
  if(!is.null(leaf$opaque)){
    return(leaf$opaque$bounds)
  }
  if(!is.null(leaf$conditional)){
    natural <- switch(leaf$conditional$family, location_scale = c(-Inf, Inf), beta = c(0, 1), c(0, Inf))
    truncation <- leaf$conditional$truncation
    return(c(max(natural[[1L]], truncation[[1L]]), min(natural[[2L]], truncation[[2L]])))
  }
  natural <- .bt_R2_family_support(leaf$prior)
  c(max(natural[[1L]], leaf$prior$truncation[["lower"]]), min(natural[[2L]], leaf$prior$truncation[["upper"]]))
}

# The enclosure of the double of a leaf drawn in the box [x1, x2], widened
# by its units in the last place and its absolute 'offset'. The ends of the
# support of a declared prior, moved out by that offset, bound its draws (its
# sampler draws within them up to its rounding), and a generated node of
# nonnegative values (a ratio or sum of them, 'ulps' > 0) keeps its sign, so
# the widening does not cross them.
.bt_R2_leaf_iv <- function(leaf, box){

  if(!is.null(leaf$points) && box[[1L]] == box[[2L]]){
    return(.bt_iv_constant(box[[1L]]))
  }
  ulps <- .bt_R2_ulps_draw + leaf$ulps
  offset <- if(length(leaf$offset) == 1L) leaf$offset else 0
  # (an end moved out to the reach of the draws of a truncated Laplace law
  # from the real draws beyond the point 'at', .bt_R2_leaf_reach(), widened
  # by its units in the last place, and by the offset, rounded outwards)
  out <- function(x, up, at){
    if(!is.null(leaf$quantum)){
      reach <- .bt_R2_leaf_reach(leaf, at, up)
      x <- if(up) max(x, .bt_iv_end(reach, FALSE, ulps, TRUE)) else min(x, .bt_iv_end(reach, FALSE, ulps, FALSE))
    }
    if(offset > 0 && is.finite(x)) .bt_double_step(if(up) x + offset else x - offset, up) else x
  }
  lo <- out(.bt_iv_end(box[[1L]], FALSE, ulps, FALSE), FALSE, box[[1L]])
  hi <- out(.bt_iv_end(box[[2L]], FALSE, ulps, TRUE), TRUE, box[[2L]])
  if(!is.null(leaf$prior) || !is.null(leaf$points) || !is.null(leaf$conditional)){
    support <- .bt_R2_leaf_support(leaf)
    if(leaf$ulps == 0L){
      lo <- max(lo, out(support[[1L]], FALSE, support[[1L]]))
      hi <- min(hi, out(support[[2L]], TRUE, support[[2L]]))
    }else{
      if(support[[1L]] >= 0) lo <- max(lo, 0)
      if(support[[2L]] <= 0) hi <- min(hi, 0)
    }
  }

  .bt_iv(lo, hi)
}

# Narrow boxes of a leaf, 'm' at most, at evenly spaced probabilities of its
# law, each of positive probability (a nondegenerate interval inside the
# support of a law with a positive density there) and separated from the
# others; its distinct points for a finite support; NULL when not
# established.
.bt_R2_leaf_probe_boxes <- function(leaf, m){

  if(!is.null(leaf$points)){
    points <- sort(unique(leaf$points))
    if(length(points) < 2L){
      return(NULL)
    }
    points <- points[unique(round(seq(1, length(points), length.out = min(m, length(points)))))]
    return(lapply(points, rep, 2L))
  }
  if(!is.null(leaf$opaque)){
    return(NULL)
  }
  if(!is.null(leaf$conditional)){
    # (a member of the conditional law: its family has a positive density on
    # the inside of the support whatever its parameters, so each box inside
    # has positive probability)
    member <- .bt_R2_conditional_member(leaf$conditional)
    return(if(!is.null(member)) .bt_R2_leaf_probe_boxes(.bt_R2_leaf(member, dep = leaf$dep), m))
  }
  support <- .bt_R2_leaf_support(leaf)
  centers <- (seq_len(m) - 0.5) / m
  probabilities <- rbind(centers - 0.05 / m, centers + 0.05 / m)
  q <- tryCatch(suppressWarnings(.prior_simple_quant(leaf$prior, as.vector(probabilities))),
                error = function(e) rep(NA_real_, 2L * m))
  if(length(q) != 2L * m || anyNA(q)){
    return(NULL)
  }
  boxes <- lapply(seq_len(m), function(i){
    box <- c(max(q[[2L * i - 1L]], support[[1L]]), min(q[[2L * i]], support[[2L]]))
    if(box[[1L]] < box[[2L]]) box
  })
  boxes <- Filter(Negate(is.null), boxes)

  if(length(boxes) >= 2L) boxes
}

# Bounds c(lo, hi) on the logarithm of P(X <= q) ('lower') or P(X >= q) of the
# untruncated law of the continuous prior 'prior' with numeric parameters
# (.bt_R2_numeric_continuous_prior()); c(-Inf, 0) where they are not
# established (a library warning, a family without a bound). The argument
# of each tail function is the enclosure of its standardized or scaled
# value in the reals: (q - location) / scale for the normal, t and Laplace
# laws (JAGS's ddexp() with the rate 1 / scale), (log(q) - meanlog) / sdlog
# for the lognormal law, log(q rate) for the gamma and exponential laws,
# log(scale / q) for the inverse gamma law (P(X <= q) = P(G >= scale / q),
# G ~ Gamma(shape, 1)), q itself for the beta law and the exact ratio for the
# uniform law; the nonlocal laws by their radial Gamma variable
# (.bt_R2_nonlocal_log_tail()).
.bt_R2_law_log_tail <- function(prior, q, lower){

  unknown <- c(-Inf, 0)
  if(is.na(q)){
    return(unknown)
  }
  p <- prior$parameters
  # (a law on the positive reals, or on [0, 1], beyond an end of its support)
  outside <- function(below) if(below == lower) c(-Inf, -Inf) else c(0, 0)
  out <- tryCatch(switch(
    prior$distribution,
    normal    = .bt_R2_standard_log_tail(.bt_R2_standardized(q, p[["mean"]], p[["sd"]]), "normal", Inf, lower),
    t         = .bt_R2_standard_log_tail(.bt_R2_standardized(q, p[["location"]], p[["scale"]]), "t", p[["df"]],
                                         lower),
    laplace   = .bt_R2_standard_log_tail(.bt_R2_standardized(q, p[["location"]], p[["scale"]]), "laplace", Inf,
                                         lower),
    lognormal = if(q <= 0) outside(TRUE) else
      .bt_R2_standard_log_tail(.bt_R2_log_standardized(q, p[["meanlog"]], p[["sdlog"]]), "normal", Inf, lower),
    gamma     = if(q <= 0) outside(TRUE) else
      .bt_R2_gamma_log_tail(.bt_R2_log_product(q, p[["rate"]]), p[["shape"]], lower),
    exp       = if(q <= 0) outside(TRUE) else .bt_R2_gamma_log_tail(.bt_R2_log_product(q, p[["rate"]]), 1, lower),
    invgamma  = if(q <= 0) outside(TRUE) else
      .bt_R2_gamma_log_tail(.bt_R2_log_quotient(p[["scale"]], q), p[["shape"]], !lower),
    beta      = {
      if(q <= 0){
        outside(TRUE)
      }else if(q >= 1){
        outside(FALSE)
      }else{
        L <- stats::pbeta(q, p[["alpha"]], p[["beta"]], lower.tail = lower, log.p = TRUE)
        c(L - .bt_R2_log_allowance(L), min(0, L + .bt_R2_log_allowance(L)))
      }
    },
    uniform   = {
      # (the exact fraction (q - a) / (b - a), or (b - q) / (b - a), rounded
      # outwards)
      a <- p[["a"]]
      b <- p[["b"]]
      if(q <= a){
        outside(TRUE)
      }else if(q >= b){
        outside(FALSE)
      }else{
        numerator <- if(lower) q - a else b - q
        width <- b - a
        log(c(max(0, .bt_R2_down(.bt_R2_down(numerator) / .bt_R2_up(width))),
              min(1, .bt_R2_up(.bt_R2_up(numerator) / .bt_R2_down(width)))))
      }
    },
    moment    = ,
    invmoment = .bt_R2_nonlocal_log_tail(prior, q, lower),
    NULL
  ), warning = function(w) NULL, error = function(e) NULL)
  if(length(out) != 2L || anyNA(out)){
    return(unknown)
  }

  c(min(0, out[[1L]]), min(0, out[[2L]]))
}

# The enclosure of the logarithm of the radial Gamma variable of a nonlocal
# prior at q (.bt_R2_nonlocal_log_tail()): d^2 / (2 tau) for a moment prior
# and (tau / d^2)^order for an inverse moment prior, d = |q - location|.
.bt_R2_nonlocal_log_radial <- function(q, location, tau, order, inverse){

  if(is.infinite(q)){
    log_d <- c(Inf, Inf)
  }else{
    d <- abs(q - location)
    lo <- .bt_R2_down(d)
    log_d <- c(if(lo > 0) .bt_R2_down(log(lo)) else -Inf, .bt_R2_up(log(.bt_R2_up(d))))
  }
  if(inverse){
    value <- order * (log(tau) - 2 * rev(log_d))
    magnitude <- order * (abs(log(tau)) + 2 * abs(rev(log_d)))
  }else{
    value <- 2 * log_d - log(2) - log(tau)
    magnitude <- 2 * abs(log_d) + log(2) + abs(log(tau))
  }

  c(.bt_R2_enclose(value[[1L]], magnitude[[1L]])[[1L]], .bt_R2_enclose(value[[2L]], magnitude[[2L]])[[2L]])
}

# Bounds on the log tails of a moment or inverse moment prior (BayesTools'
# nonlocal laws: the sign of X - location is +-1 with probability 1/2 and
# the radial variable r of the distance, .bt_R2_nonlocal_log_radial(), is
# Gamma(order + 1/2, 1) for a moment prior and Gamma(df / (2 order), 1) for
# an inverse moment prior, src/nonlocal/BTNonlocalCore.cc). The tail beyond
# q on the side of q is P(r >= r_q) / 2 for a moment prior (r grows with the
# distance) and P(r <= r_q) / 2 for an inverse moment prior; the other tail
# is 1 minus it.
.bt_R2_nonlocal_log_tail <- function(prior, q, lower){

  p <- prior$parameters
  location <- p[["location"]]
  inverse <- identical(prior$distribution, "invmoment")
  shape <- if(inverse) p[["df"]] / p[["order"]] / 2 else p[["order"]] + 0.5
  if(is.infinite(q)){
    return(if((q < 0) == lower) c(-Inf, -Inf) else c(0, 0))
  }
  half <- .bt_R2_enclose(-log(2))
  if(q == location){
    return(half)
  }
  log_r <- .bt_R2_nonlocal_log_radial(q, location, p[["tau"]], p[["order"]], inverse)
  far <- .bt_R2_gamma_log_tail(log_r, shape, inverse)
  far <- c(.bt_R2_enclose(far[[1L]] + half[[1L]], abs(far[[1L]]) + 1)[[1L]],
           .bt_R2_enclose(far[[2L]] + half[[2L]], abs(far[[2L]]) + 1)[[2L]])
  if((q < location) == lower){
    return(far)
  }

  c(.bt_R2_log_difference(0, far[[2L]], FALSE), .bt_R2_log_difference(0, far[[1L]], TRUE))
}

# A lower bound on the logarithm of the mass that the truncation of the
# numeric prior 'prior' retains of its untruncated law, P(lower <= X <=
# upper) (0 without one): the larger of the differences of the distribution
# function and of the survival function at its ends, and of 1 minus both
# outer tails; -Inf where it is not established.
.bt_R2_law_log_retained <- function(prior){

  natural <- .bt_R2_family_support(prior)
  lower <- prior$truncation[["lower"]]
  upper <- prior$truncation[["upper"]]
  if(lower <= natural[[1L]] && upper >= natural[[2L]]){
    return(0)
  }
  F_lower <- .bt_R2_law_log_tail(prior, lower, TRUE)
  F_upper <- .bt_R2_law_log_tail(prior, upper, TRUE)
  S_lower <- .bt_R2_law_log_tail(prior, lower, FALSE)
  S_upper <- .bt_R2_law_log_tail(prior, upper, FALSE)
  # (1 - P(X < lower) - P(X > upper), its rounding a few units of 2^-53,
  # and the allowance of the logarithm)
  middle <- .bt_R2_log_middle(F_lower[[2L]], S_upper[[2L]])

  max(.bt_R2_log_difference(F_upper[[1L]], F_lower[[2L]], FALSE),
      .bt_R2_log_difference(S_lower[[1L]], S_upper[[2L]], FALSE), middle)
}

# An upper bound on the logarithm of the largest density of the untruncated
# law of the numeric prior 'prior' on [a, b] (a < b); Inf where it is not
# established. The standardized or scaled enclosure of the interval
# (.bt_R2_law_log_tail()) and the shape of each density: the standard
# densities of the location-scale laws are unimodal at 0; a lognormal
# density is at most the largest normal density of its log scale over (a
# sdlog) and at most its value at the mode; the gamma, exponential and inverse gamma densities are r g(y) with
# g of the form of .bt_R2_gamma_log_density_sup(), y = x r (inverse gamma:
# y^(shape + 1) e^-y / (Gamma(shape) scale), y = scale / x); a beta density is
# unimodal, monotone or U-shaped (its ends and its mode); the nonlocal
# densities are, in their radial variable r, r^order e^-r / (Gamma(order +
# 1/2) sqrt(2 tau)) (moment) and order tau^(-1/2) r^(s + 1 / (2 order)) e^-r /
# Gamma(s), s = df / (2 order) (inverse moment).
.bt_R2_law_log_density_sup <- function(prior, a, b){

  p <- prior$parameters
  location_scale <- function(location, scale, standard, df){
    z <- c(.bt_R2_standardized(a, location, scale)[[1L]], .bt_R2_standardized(b, location, scale)[[2L]])
    L <- .bt_R2_standard_log_density_sup(z, standard, df)
    L - log(scale) + .bt_R2_log_allowance(L, abs(L) + abs(log(scale)))
  }
  shift <- function(L, constant) L + constant + .bt_R2_log_allowance(L, abs(L) + abs(constant))
  out <- tryCatch(switch(
    prior$distribution,
    normal    = location_scale(p[["mean"]], p[["sd"]], "normal", Inf),
    t         = location_scale(p[["location"]], p[["scale"]], "t", p[["df"]]),
    laplace   = location_scale(p[["location"]], p[["scale"]], "laplace", Inf),
    lognormal = {
      # (the density at the mode exp(meanlog - sdlog^2) is exp(-meanlog +
      # sdlog^2 / 2) / (sdlog sqrt(2 pi)), the largest on any interval)
      meanlog <- p[["meanlog"]]
      sdlog <- p[["sdlog"]]
      top <- -meanlog + sdlog^2 / 2 - log(sdlog) - log(2 * pi) / 2
      top <- top + .bt_R2_log_allowance(top, abs(meanlog) + sdlog^2 / 2 + abs(log(sdlog)) + 1)
      if(!(a > 0)){
        top
      }else{
        z <- c(.bt_R2_log_standardized(a, meanlog, sdlog)[[1L]], .bt_R2_log_standardized(b, meanlog, sdlog)[[2L]])
        min(top, shift(.bt_R2_standard_log_density_sup(z, "normal", Inf), -.bt_R2_down(log(a)) - log(sdlog)))
      }
    },
    gamma     = ,
    exp       = {
      k <- if(identical(prior$distribution, "exp")) 1 else p[["shape"]]
      log_y <- c(.bt_R2_log_product(a, p[["rate"]])[[1L]], .bt_R2_log_product(b, p[["rate"]])[[2L]])
      shift(.bt_R2_gamma_log_density_sup(log_y, k - 1, k), log(p[["rate"]]))
    },
    invgamma  = {
      k <- p[["shape"]]
      log_y <- c(.bt_R2_log_quotient(p[["scale"]], b)[[1L]], .bt_R2_log_quotient(p[["scale"]], a)[[2L]])
      shift(.bt_R2_gamma_log_density_sup(log_y, k + 1, k), -log(p[["scale"]]))
    },
    beta      = {
      alpha <- p[["alpha"]]
      beta <- p[["beta"]]
      mode <- if(alpha > 1 && beta > 1) (alpha - 1) / (alpha + beta - 2)
      # (the mode where it can lie inside, with a margin for its rounding)
      inside <- !is.null(mode) && a <= mode * (1 + 2^-40) && mode * (1 - 2^-40) <= b
      L <- max(stats::dbeta(c(a, b, if(inside) mode), alpha, beta, log = TRUE))
      L + .bt_R2_log_allowance(L)
    },
    uniform   = {
      L <- -log(.bt_R2_down(p[["b"]] - p[["a"]]))
      L + .bt_R2_log_allowance(L)
    },
    moment    = ,
    invmoment = {
      location <- p[["location"]]
      inverse <- identical(prior$distribution, "invmoment")
      radial <- function(x) .bt_R2_nonlocal_log_radial(x, location, p[["tau"]], p[["order"]], inverse)
      ends <- rbind(radial(a), radial(b))
      log_r <- c(min(ends[, 1L]), max(ends[, 2L]))
      # (an interval around the location reaches the distance 0)
      if(a < location && b > location){
        log_r <- if(inverse) c(log_r[[1L]], Inf) else c(-Inf, log_r[[2L]])
      }
      if(inverse){
        s <- p[["df"]] / p[["order"]] / 2
        shift(.bt_R2_gamma_log_density_sup(log_r, s + 1 / (2 * p[["order"]]), s), log(p[["order"]]) - log(p[["tau"]]) / 2)
      }else{
        shift(.bt_R2_gamma_log_density_sup(log_r, p[["order"]], p[["order"]] + 0.5), -log(2 * p[["tau"]]) / 2)
      }
    },
    Inf
  ), warning = function(w) Inf, error = function(e) Inf)
  if(length(out) != 1L || is.na(out)){
    return(Inf)
  }

  out
}

# An upper bound on the probability that the leaf 'leaf' is drawn in [x1,
# x2]. A declared prior: its interval probability P(a <= X <= b) of the
# untruncated law, bounded by the differences of the distribution function
# and of the survival function (.bt_R2_law_log_tail(),
# .bt_R2_log_difference()) and by the width times the largest density
# (.bt_R2_law_log_density_sup(), sharp for narrow boxes, where the
# differences cancel), divided by a lower bound on the mass its truncation
# retains (.bt_R2_law_log_retained(), the leaf's 'log_retained'), rounded up,
# and 2^-1000 added for a probability below the double range; 1 where the
# retained mass is not established. A point of a finite support or an
# opaque law inside the box counts with probability 1. A conditional law is
# bounded given the parameter box of its row 'row' (.bt_R2_conditional_mass()),
# or else by the largest over the branches of its parameters of the smallest
# over the branch's rows of the row's exclusion mass plus that bound.
.bt_R2_law_mass <- function(leaf, x1, x2, row = NULL){

  if(!is.null(leaf$points)){
    return(if(any(leaf$points >= x1 & leaf$points <= x2)) 1 else 0)
  }
  if(!is.null(leaf$conditional)){
    if(!is.null(row)){
      return(min(1, .bt_R2_conditional_mass(leaf$conditional, row, x1, x2)))
    }
    return(min(1, max(vapply(leaf$conditional$branches, function(branch){
      min(1, vapply(branch$rows, function(row) row$tail + .bt_R2_conditional_mass(leaf$conditional, row, x1, x2),
                    numeric(1)))
    }, numeric(1)))))
  }
  support <- .bt_R2_leaf_support(leaf)
  a <- max(x1, support[[1L]])
  b <- min(x2, support[[2L]])
  if(!is.null(leaf$opaque)){
    return(if(a <= b) 1 else 0)
  }
  if(!(a < b)){
    return(0)
  }
  prior <- leaf$prior
  log_retained <- if(!is.null(leaf$log_retained)) leaf$log_retained else .bt_R2_law_log_retained(prior)
  if(!(log_retained > -Inf)){
    return(1)
  }
  F_a <- .bt_R2_law_log_tail(prior, a, TRUE)
  F_b <- .bt_R2_law_log_tail(prior, b, TRUE)
  S_a <- .bt_R2_law_log_tail(prior, a, FALSE)
  S_b <- .bt_R2_law_log_tail(prior, b, FALSE)
  log_interval <- min(.bt_R2_log_difference(F_b[[2L]], F_a[[1L]], TRUE),
                      .bt_R2_log_difference(S_a[[2L]], S_b[[1L]], TRUE))
  log_width <- log(.bt_R2_up(b - a)) + .bt_R2_law_log_density_sup(prior, a, b)
  log_mass <- min(log_interval, log_width, na.rm = TRUE) - log_retained
  if(is.na(log_mass)){
    return(1)
  }

  min(1, .bt_R2_exp_up(log_mass, abs(log_mass) + 2 * abs(log_retained)) + 2^-1000)
}

# ---------------------------------------------------------------------------
# Conditional laws: a node whose declared prior has expression parameters is
# drawn by JAGS from its family given the doubles of those parameters. Its
# law is bounded conditionally on the parameters: P(x in A) <= P(theta
# outside B) + sup over theta in B of P(x in A | theta), with B a box of
# parameter values (a row, .bt_R2_conditional_rows()) whose exclusion mass is
# bounded per parameter expression (the boxes of its leaves, a union bound
# over the parameters), and the supremum at the worst corner of B for
# families whose probabilities are monotone in each parameter, or the
# largest bound over pieces of B for a truncated location-scale law
# (.bt_R2_conditional_mass()). Parameters that are expressions of nodes with
# several branches (a mixture) have rows per joint branch, and P(x in A) is
# at most the largest of the branches' bounds. The arithmetic of the
# parameters is checked by the common gate (.bt_R2_conditional_resolve()).

# The tail levels of the parameter boxes of a conditional law.
.bt_R2_conditional_levels <- c(0, 1e-100, 1e-50, 1e-30, 1e-20, 1e-16, 1e-15, 1e-14, 1e-13, 1e-12, 1e-10, 1e-6,
                               1e-3, 0.1, 0.5)

# The scale range c(s1, s2) of the row ranges 'ranges' of a location-scale
# law: 1 / sqrt(precision), or 1 / rate for a Laplace law, rounded outwards.
.bt_R2_conditional_scales <- function(ranges){
  if(!is.null(ranges$rate)){
    return(c(1 / ranges$rate[[2L]] * (1 - 2^-40), 1 / ranges$rate[[1L]] * (1 + 2^-40)))
  }
  c(1 / sqrt(ranges$precision[[2L]]) * (1 - 2^-40), 1 / sqrt(ranges$precision[[1L]]) * (1 + 2^-40))
}

# The standard laws of the location-scale families: the logarithm of the
# distribution function (lower) or of the survival function at z, the
# logarithm of the density, and the quantile of an upper tail probability p:
# normal, t (Cauchy with one degree of freedom) and Laplace (JAGS's ddexp():
# density rate / 2 exp(-rate |x - location|)).
.bt_R2_standard_log_p <- function(z, standard, df, lower){
  switch(
    standard,
    t       = stats::pt(z, df, lower.tail = lower, log.p = TRUE),
    laplace = {
      z <- if(lower) z else -z
      if(z < 0) log(0.5) + z else log1p(-0.5 * exp(-z))
    },
    stats::pnorm(z, lower.tail = lower, log.p = TRUE)
  )
}

.bt_R2_standard_log_d <- function(z, standard, df){
  switch(standard, t = stats::dt(z, df, log = TRUE), laplace = log(0.5) - abs(z), stats::dnorm(z, log = TRUE))
}

.bt_R2_standard_upper_q <- function(p, standard, df){
  switch(
    standard,
    t       = stats::qt(p, df, lower.tail = FALSE),
    laplace = if(p <= 0.5) -log(2 * p) else log(2 * (1 - p)),
    stats::qnorm(p, lower.tail = FALSE)
  )
}

# The width of the band around the point x in which JAGS's double of a
# location-scale draw with a location of magnitude at most 'location' can
# lie on the other side of x (.bt_R2_location_offset()): a (location + 2
# |x|) + b with a = 2^-52 and b = 2^-1074, each rounded up (a sum of terms
# that does not overflow for |x| up to the largest double).
.bt_R2_location_band <- function(location, x){
  2^-52 * (1 + 2^-40) * location + 2^-51 * (1 + 2^-40) * abs(x) + 2^-1074 * (1 + 2^-40)
}

# The point beyond x on the side 'up' that the doubles of the draws of the
# location-scale conditional law 'law' from the other side of x reach, and
# that bounds the draws whose doubles lie on the other side of x, given the
# row ranges 'ranges': x moved out by .bt_R2_location_band() of their
# largest location; for a truncated Laplace law also by
# .bt_R2_laplace_reach() at their locations and scales, between two such
# bands (the double of the draw of its real draw).
.bt_R2_draw_reach <- function(law, ranges, x, up){
  reach <- max(abs(ranges$location))
  band <- function(x) if(up) .bt_R2_up(x + .bt_R2_location_band(reach, x)) else .bt_R2_down(x - .bt_R2_location_band(reach, x))
  if(!identical(law$standard, "laplace") || all(is.infinite(law$truncation))){
    return(band(x))
  }
  band(.bt_R2_laplace_reach(ranges$location, .bt_R2_conditional_scales(ranges), band(x), up, law$truncation[[1L]]))
}

# The refinement of a parameter box of a truncated location-scale law
# (.bt_R2_location_scale_log_mass()): it ends at a bound within the factor
# 1.25 of the largest probability found at points of the pieces, at a bound
# below .bt_R2_tau / 64 (which leaves the guard's decision to the other terms
# of its sums; a sharper bound would cost pieces), at a probability found at
# a point of at least .bt_R2_tau (no bound can be smaller), or at the 64th
# piece.
.bt_R2_piece_tolerance <- log(1.25)
.bt_R2_piece_target <- log(.bt_R2_tau / 64)
.bt_R2_piece_limit <- 64L

# The logarithm of P(za <= Z <= zb) of a standard law, as the library
# computes it (no bound: the estimate that ends a refinement), with 'width'
# the width zb - za computed from the unstandardized ends (a difference of
# standardized ends far from the location keeps only a few units in their
# last place): the width times the density at the middle where the
# logarithm of the density varies by less than about 0.1 over the interval
# (its slope is at most 1 + |z| for the normal, t and Laplace laws), else
# the difference of the tails on the side of the interval away from the mode.
.bt_R2_standard_log_interval <- function(za, zb, standard, df, width = zb - za){

  if(!(za < zb) || !(width > 0)){
    return(-Inf)
  }
  if(is.finite(width) && width * (1 + max(abs(za), abs(zb))) < 0.1){
    return(log(width) + .bt_R2_standard_log_d(za + width / 2, standard, df))
  }
  p <- function(z, lower) .bt_R2_standard_log_p(z, standard, df, lower)
  if(za < 0 && zb > 0){
    return(log1p(-exp(p(za, TRUE)) - exp(p(zb, FALSE))))
  }
  outer <- if(za >= 0) p(za, FALSE) else p(zb, TRUE)
  inner <- if(za >= 0) p(zb, FALSE) else p(za, TRUE)

  outer + log(-expm1(inner - outer))
}

# The logarithm of an upper bound on the supremum over the location range
# 'location' and the scale range 'scales' of P(a <= x <= b | lower <= x <=
# upper) for a location-scale law x = mu + s Z truncated to 'truncation' =
# c(lower, upper) (an untruncated law: c(-Inf, Inf)); with 'band', for the
# doubles of the draws in [a, b] (.bt_R2_guard_bnb()): [a, b] widened at each
# finite end by .bt_R2_location_band() of the largest location of the piece.
#
# The supremum over a union of pieces of the box is the largest of their
# suprema, so the box is subdivided and the result is the largest of the
# pieces' bounds: the piece of the largest bound is split (in the location,
# at a truncation bound or an end of the interval inside it, or at the
# geometric mean of its distances to the nearest one where they span more
# than a factor 4, else at the middle; or in the logarithm of the scale where
# the standardized ends move more with it) until that bound is within
# .bt_R2_piece_tolerance of the largest probability computed at points of
# the pieces (their corners and the location nearest the interval), below
# .bt_R2_piece_target, once that probability reaches .bt_R2_tau, or at
# .bt_R2_piece_limit pieces. Each piece's bound is
# an upper bound on its supremum, so the result is one at any stop; an
# untruncated law is one piece. The bound of a piece [m1, m2] x [s1, s2] is
# the smallest of:
# - the numerator over the retained mass: P(a <= x <= b) is at most F(zb) -
#   F(za) (both tails, as differences of their logarithms) with zb the
#   largest and za the smallest standardized end over the piece ((x - mu) /
#   s is monotone in mu, and in s for each mu, so these are at corners), and
#   at most (b - a) / s1 times the largest standard density on [za, zb]; the
#   retained mass is at least .bt_R2_retained_log_mass() over the piece;
# - the ratio taken jointly at the lower end l: P(a <= x <= b) / P(l <= x <=
#   u) <= A(z, t_b) / A(z, t_u) with z = (l - mu) / s, t_b = (b - l) / s,
#   t_u = (u - l) / s and A(z, t) = P(z <= Z <= z + t) / P(Z >= z) = 1 -
#   exp(-(H(z + t) - H(z))), H the cumulative hazard of the hazard rate h(z)
#   = f(z) / P(Z >= z). Where h does not decrease on the windows [z, z + t]
#   of the piece, A does not decrease in z, and it never decreases in t: the
#   numerator is at most A at the largest z and t_b and the denominator at
#   least A at the smallest z and t_u; where h does not increase, the
#   numerator is at most A at the smallest z and the denominator at least A
#   at the largest z. The normal and Laplace hazards do not decrease
#   (log-concave densities). The hazard of a t law with df = v increases on
#   (-Inf, 0] (f increases, P(Z >= z) decreases) and decreases on [sqrt(v),
#   Inf): h' = h (h - psi) with psi = -f' / f = (v + 1) z / (v + z^2), and h
#   < psi there because G(z) = P(Z >= z) - f(z) (v + z^2) / ((v + 1) z) has
#   G' = f (v - z^2) / ((v + 1) z^2) < 0 (from d/dz (v + z^2) f = (1 - v) z
#   f) and G(Inf) = 0. For an interval inside the truncation (a > l), the
#   numerator P(a <= x <= b) / P(x >= l) is also exp(-(H(z + t_a) - H(z)))
#   A(z_a, t_ab), t_a = (a - l) / s, z_a = (a - mu) / s, t_ab = (b - a) / s,
#   at most the product of the suprema of the factors: the first is largest
#   at the smallest t_a and at the smallest z where h does not decrease (the
#   largest where it does not increase), the second as A. Each A of a
#   numerator is also at most t times the largest
#   density on [z, z + t] over P(Z >= z), sharp for the narrow intervals
#   at the end where a difference of tails cancels, and the denominator at
#   least the retained mass over the piece over P(Z >= z) at the smallest z
#   (1 for u = Inf). The same at the upper end u, by the symmetry of the law
#   (x -> -x).
# So a law truncated far from its location is bounded at the parameters that
# make an interval at its end most probable: normal(m, 1) T(0, ) with m in
# [-60, -50] at m = -60, instead of the numerator at m = -50 over the
# retained mass at m = -60. Each logarithm carries its allowance
# (.bt_R2_standard_log_tail(), .bt_R2_log_difference(), .bt_R2_log_allowance())
# and each standardized value is rounded towards the larger bound.
.bt_R2_location_scale_log_mass <- function(a, b, truncation, location, scales, standard, df, band = FALSE){

  lower <- truncation[[1L]]
  upper <- truncation[[2L]]
  truncated <- lower > -Inf || upper < Inf
  tail <- function(z, lower_tail) .bt_R2_standard_log_tail(c(z, z), standard, df, lower_tail)
  # (the enclosure of (x - mu) / s over the piece, from its corners)
  z_range <- function(x, m, s){
    if(is.infinite(x)) return(c(x, x))
    corners <- c(.bt_R2_standardized(x, m[[1L]], s[[1L]]), .bt_R2_standardized(x, m[[1L]], s[[2L]]),
                 .bt_R2_standardized(x, m[[2L]], s[[1L]]), .bt_R2_standardized(x, m[[2L]], s[[2L]]))
    c(min(corners[c(1L, 3L, 5L, 7L)]), max(corners[c(2L, 4L, 6L, 8L)]))
  }
  # (the interval of the piece within the truncation; with 'band', the real
  # draws whose doubles can lie in [a, b] at the parameters of the piece,
  # .bt_R2_draw_reach())
  piece_law <- list(standard = standard, truncation = truncation)
  ends <- function(m, s){
    lo <- a
    hi <- b
    if(band){
      ranges <- list(location = m, rate = 1 / rev(s), precision = 1 / rev(s)^2)
      if(identical(standard, "laplace")) ranges$precision <- NULL else ranges$rate <- NULL
      if(is.finite(lo)) lo <- .bt_R2_draw_reach(piece_law, ranges, lo, FALSE)
      if(is.finite(hi)) hi <- .bt_R2_draw_reach(piece_law, ranges, hi, TRUE)
    }
    c(max(lo, lower), min(hi, upper))
  }
  # (an upper bound on log P(lo <= x <= hi) over the piece)
  numerator <- function(lo, hi, m, s){
    za <- z_range(lo, m, s)[[1L]]
    zb <- z_range(hi, m, s)[[2L]]
    difference <- min(.bt_R2_log_difference(tail(zb, TRUE)[[2L]], tail(za, TRUE)[[1L]], TRUE),
                      .bt_R2_log_difference(tail(za, FALSE)[[2L]], tail(zb, FALSE)[[1L]], TRUE))
    width <- Inf
    if(is.finite(hi - lo)){
      log_width <- log(.bt_R2_up(hi - lo)) - log(s[[1L]])
      log_f <- .bt_R2_standard_log_density_sup(c(za, zb), standard, df)
      width <- log_width + log_f
      width <- width + .bt_R2_log_allowance(width, abs(log(.bt_R2_up(hi - lo))) + abs(log(s[[1L]])) + abs(log_f))
    }
    min(0, difference, width)
  }
  # (an upper bound on log P(lo <= x <= hi) - log P(l <= x <= u) over the
  # piece, from the hazard at the lower end l <= lo, with 'retained' the
  # lower bound on log P(lower <= x <= upper) over the piece; 0 where none
  # is established)
  hazard <- function(l, u, lo, hi, m, s, retained){
    if(!is.finite(l) || !is.finite(hi)){
      return(0)
    }
    zl <- z_range(l, m, s)
    t <- .bt_R2_up(.bt_R2_up(hi - l) / s[[1L]])
    # (whether the hazard does not decrease on the windows of the piece: the
    # numerator at the largest z, the denominator at the smallest; or does
    # not increase: the reverse)
    increasing <- if(standard %in% c("normal", "laplace")){
      TRUE
    }else if(zl[[1L]] >= sqrt(df) * (1 + 2^-40)){
      FALSE
    }else if(.bt_R2_up(zl[[2L]] + t) <= 0){
      TRUE
    }else return(0)
    # (log A(z, t) at the end of the enclosure 'zr' of z where it is largest:
    # one minus the ratio of the survival functions, and the width times the
    # density over the survival function)
    upper_A <- function(zr, t){
      z <- if(increasing) zr[[2L]] else zr[[1L]]
      zt <- .bt_R2_up(z + t)
      S_z <- tail(z, FALSE)
      S_zt <- tail(zt, FALSE)
      ratio <- S_zt[[1L]] - S_z[[2L]]
      ratio <- ratio - .bt_R2_log_allowance(ratio, abs(S_zt[[1L]]) + abs(S_z[[2L]]))
      survival <- if(is.na(ratio)) 0 else .bt_R2_log_difference(0, min(0, ratio), TRUE)
      log_f <- .bt_R2_standard_log_density_sup(c(z, zt), standard, df)
      width <- log(t) + log_f - S_z[[1L]]
      width <- width + .bt_R2_log_allowance(width, abs(log(t)) + abs(log_f) + abs(S_z[[1L]]))
      min(0, survival, if(is.na(width)) Inf else width)
    }
    # (the numerator P(l <= x <= hi) / P(x >= l); and for lo > l the product
    # P(x >= lo) / P(x >= l) A(z_lo, t_lo,hi), whose first factor exp(-(H(z
    # + t_a) - H(z))) is largest at the smallest t_a = (lo - l) / s and at
    # the smallest z where the hazard does not decrease, the largest where it
    # does not increase)
    log_A <- upper_A(zl, t)
    if(lo > l){
      z <- if(increasing) zl[[1L]] else zl[[2L]]
      S_a <- tail(.bt_R2_down(z + .bt_R2_down(.bt_R2_down(lo - l) / s[[2L]])), FALSE)[[2L]]
      S_l <- tail(z, FALSE)[[1L]]
      first <- S_a - S_l
      first <- min(0, first + .bt_R2_log_allowance(first, abs(S_a) + abs(S_l)))
      second <- upper_A(z_range(lo, m, s), .bt_R2_up(.bt_R2_up(hi - lo) / s[[1L]]))
      product <- first + second
      product <- product + .bt_R2_log_allowance(product, abs(first) + abs(second))
      if(!is.na(product)) log_A <- min(log_A, product)
    }
    if(u == Inf){
      return(log_A)
    }
    # (the denominator: the retained mass over the survival function at the
    # smallest z; and, where the hazard is monotone on its windows, from the
    # survival functions, the distribution functions, and the width times the
    # smaller density at the ends of [z, z + t_u])
    S_first <- tail(zl[[1L]], FALSE)[[2L]]
    forms <- retained - S_first - .bt_R2_log_allowance(retained - S_first, abs(retained) + abs(S_first))
    t <- .bt_R2_down(.bt_R2_down(u - l) / s[[2L]])
    z <- if(increasing) zl[[1L]] else zl[[2L]]
    zt <- c(.bt_R2_down(z + t), .bt_R2_up(z + t))
    # (the windows [z, z + t_u] of a t law inside (-Inf, 0] where its
    # hazard increases)
    windows <- !increasing || standard %in% c("normal", "laplace") ||
      .bt_R2_up(zl[[2L]] + .bt_R2_up(.bt_R2_up(u - l) / s[[1L]])) <= 0
    if(t > 0 && windows){
      S_z <- tail(z, FALSE)
      S_zt <- tail(zt[[1L]], FALSE)[[2L]]
      ratio <- S_zt - S_z[[1L]]
      ratio <- ratio + .bt_R2_log_allowance(ratio, abs(S_zt) + abs(S_z[[1L]]))
      survival <- if(is.na(ratio) || ratio >= 0) -Inf else .bt_R2_log_difference(0, ratio, FALSE)
      difference <- .bt_R2_log_difference(tail(zt[[1L]], TRUE)[[1L]], tail(z, TRUE)[[2L]], FALSE)
      distribution <- difference - S_z[[2L]]
      distribution <- distribution - .bt_R2_log_allowance(distribution, abs(difference) + abs(S_z[[2L]]))
      log_d <- min(.bt_R2_standard_log_d(z, standard, df), .bt_R2_standard_log_d(zt[[1L]], standard, df),
                   .bt_R2_standard_log_d(zt[[2L]], standard, df))
      width <- log(t) + log_d - S_z[[2L]]
      width <- width - .bt_R2_log_allowance(width, abs(log(t)) + abs(log_d) + abs(S_z[[2L]]))
      forms <- c(forms, survival, distribution, width)
    }
    log_B <- max(forms[!is.na(forms)], -Inf)
    if(!(log_B > -Inf)){
      return(0)
    }
    out <- log_A - min(0, log_B)

    out + .bt_R2_log_allowance(out, abs(log_A) + abs(log_B))
  }
  bound <- function(m, s){
    e <- ends(m, s)
    if(!(e[[1L]] < e[[2L]])){
      return(-Inf)
    }
    log_p <- numerator(e[[1L]], e[[2L]], m, s)
    if(!truncated){
      return(log_p)
    }
    retained <- .bt_R2_retained_log_mass(lower, upper, m, s, standard, df)
    ratio <- log_p - retained
    ratio <- ratio + .bt_R2_log_allowance(ratio, abs(log_p) + abs(retained))
    # (the hazard bounds at the lower end, and at the upper end by symmetry)
    at_lower <- hazard(lower, upper, e[[1L]], e[[2L]], m, s, retained)
    at_upper <- hazard(-upper, -lower, -e[[2L]], -e[[1L]], -rev(m), s, retained)

    min(c(0, ratio, at_lower, at_upper), na.rm = TRUE)
  }
  # (the largest probability, as the library computes it, at the corners of
  # the piece and at its location nearest the middle of the interval, each
  # with the band of its own location)
  estimate <- function(m, s){
    finite <- c(a, b)[is.finite(c(a, b))]
    points <- list(c(m[[1L]], s[[1L]]), c(m[[1L]], s[[2L]]), c(m[[2L]], s[[1L]]), c(m[[2L]], s[[2L]]))
    if(length(finite) > 0L){
      points[[5L]] <- c(min(max(mean(finite), m[[1L]]), m[[2L]]), s[[1L]])
    }
    max(vapply(points, function(point){
      tryCatch({
        mu <- point[[1L]]
        sd <- point[[2L]]
        e <- ends(c(mu, mu), c(sd, sd))
        value <- .bt_R2_standard_log_interval((e[[1L]] - mu) / sd, (e[[2L]] - mu) / sd, standard, df,
                                              (e[[2L]] - e[[1L]]) / sd) -
          .bt_R2_standard_log_interval((lower - mu) / sd, (upper - mu) / sd, standard, df, (upper - lower) / sd)
        if(is.na(value)) -Inf else value
      }, warning = function(w) -Inf, error = function(e) -Inf)
    }, numeric(1)))
  }
  # (the halves of a piece; NULL when it holds no double between its ends)
  halves <- function(m, s){
    points <- c(lower, upper, ends(m, s))
    points <- points[is.finite(points)]
    middle <- m[[1L]] / 2 + m[[2L]] / 2
    reach <- max(1, abs(points - middle) / (sqrt(s[[1L]]) * sqrt(s[[2L]])))
    at <- middle
    inside <- points[points > m[[1L]] & points < m[[2L]]]
    if(length(inside) > 0L){
      at <- inside[[which.min(abs(inside - middle))]]
    }else if(length(points) > 0L){
      nearest <- points[[which.min(pmin(abs(points - m[[1L]]), abs(points - m[[2L]])))]]
      d <- sort(abs(nearest - m))
      d[[1L]] <- max(d[[1L]], s[[1L]])
      if(d[[2L]] > 4 * d[[1L]]){
        at <- nearest + sign(middle - nearest) * sqrt(d[[1L]]) * sqrt(d[[2L]])
      }
    }
    if(!(m[[1L]] < at && at < m[[2L]])){
      at <- middle
    }
    by_location <- m[[1L]] < at && at < m[[2L]] &&
      (m[[2L]] - m[[1L]]) / s[[1L]] >= log(s[[2L]] / s[[1L]]) * reach
    geometric <- exp(log(s[[1L]]) / 2 + log(s[[2L]]) / 2)
    if(by_location || !(s[[1L]] < geometric && geometric < s[[2L]])){
      if(!(m[[1L]] < at && at < m[[2L]])){
        return(NULL)
      }
      return(list(list(m = c(m[[1L]], at), s = s), list(m = c(at, m[[2L]]), s = s)))
    }

    list(list(m = m, s = c(s[[1L]], geometric)), list(m = m, s = c(geometric, s[[2L]])))
  }

  pieces <- list(list(m = location, s = scales))
  bounds <- bound(location, scales)
  if(!truncated || is.na(bounds) || bounds <= .bt_R2_piece_target){
    return(if(is.na(bounds)) 0 else bounds)
  }
  best <- estimate(location, scales)
  repeat{
    i <- which.max(bounds)
    if(bounds[[i]] <= .bt_R2_piece_target || bounds[[i]] <= best + .bt_R2_piece_tolerance ||
       best >= log(.bt_R2_tau) || length(pieces) >= .bt_R2_piece_limit){
      return(bounds[[i]])
    }
    children <- halves(pieces[[i]]$m, pieces[[i]]$s)
    if(is.null(children)){
      return(bounds[[i]])
    }
    pieces <- c(pieces[-i], children)
    child_bounds <- vapply(children, function(piece) bound(piece$m, piece$s), numeric(1))
    bounds <- c(bounds[-i], ifelse(is.na(child_bounds), 0, child_bounds))
    best <- max(best, vapply(children, function(piece) estimate(piece$m, piece$s), numeric(1)))
  }
}

# The logarithm of a lower bound on the probability that a location-scale
# law with the location range 'location' and the scale range 'scales' retains
# under its truncation [lower, upper] (0 without one): the smallest over the
# corners of the box, -Inf when it is not established. The retained mass
# P(lower <= mu + s Z <= upper) is quasi-concave in the location (a symmetric
# unimodal density integrated over an interval: increasing up to the
# interval's middle, decreasing after it) and in the scale (decreasing for a
# location inside the interval; for one outside it, the sign of its
# derivative is that of d1 f(d1 / s) - d2 f(d2 / s) with 0 < d1 < d2 the
# distances to the ends, which changes once for the normal, t and Laplace
# densities), so its smallest value over the box is at a corner (verified on
# grids in the tests). At a corner, over the standardized interval rounded
# inwards (whose mass is at most the true one), it is the largest of the
# differences of the distribution and of the survival function and of 1
# minus both outer tails, from bounds on their logarithms that carry their
# allowances (.bt_R2_standard_log_tail(), .bt_R2_log_difference()), and of
# the width of that interval times the smaller density at its ends.
.bt_R2_retained_log_mass <- function(lower, upper, location, scales, standard, df){

  if(lower == -Inf && upper == Inf){
    return(0)
  }
  tail <- function(z, lower_tail) .bt_R2_standard_log_tail(c(z, z), standard, df, lower_tail)
  corner <- function(mu, s){
    zl <- .bt_R2_standardized(lower, mu, s)[[2L]]
    zu <- .bt_R2_standardized(upper, mu, s)[[1L]]
    if(is.na(zl) || is.na(zu) || !(zl < zu)){
      return(-Inf)
    }
    F_l <- tail(zl, TRUE)
    F_u <- tail(zu, TRUE)
    S_l <- tail(zl, FALSE)
    S_u <- tail(zu, FALSE)
    # (1 - P(Z < zl) - P(Z > zu), .bt_R2_log_middle())
    middle <- .bt_R2_log_middle(F_l[[2L]], S_u[[2L]])
    width <- if(is.finite(zu - zl)){
      log_width <- log(.bt_R2_down(zu - zl))
      log_d <- min(.bt_R2_standard_log_d(zl, standard, df), .bt_R2_standard_log_d(zu, standard, df))
      log_width + log_d - .bt_R2_log_allowance(log_width + log_d, abs(log_width) + abs(log_d))
    }else -Inf
    max(.bt_R2_log_difference(S_l[[1L]], S_u[[2L]], FALSE), .bt_R2_log_difference(F_u[[1L]], F_l[[2L]], FALSE),
        middle, width)
  }
  logs <- c(corner(location[[1L]], scales[[1L]]), corner(location[[1L]], scales[[2L]]),
            corner(location[[2L]], scales[[1L]]), corner(location[[2L]], scales[[2L]]))
  if(anyNA(logs)){
    return(-Inf)
  }

  min(logs)
}

# An upper bound on sup over the parameters of the row 'row' of P(x in [x1,
# x2] | parameters) for the conditional law 'law' (its rows' exclusion mass
# not included), from the parameter ranges of the row and the monotonicity
# of each family's probabilities in its parameters (verified on grids in the
# tests):
# - a location-scale family (normal, t, Laplace) with location mu in [l1, l2]
#   and scale s in [s1, s2], under its truncation:
#   .bt_R2_location_scale_log_mass(), the supremum of the conditional
#   probability given the truncation over pieces of the box (no bound where
#   the retained mass can vanish); with 'band', of the doubles of its draws
#   in [x1, x2] (.bt_R2_guard_bnb());
# - a lognormal law is its normal law on the logarithms of the ends (rounded
#   outwards by 2^-40 of their magnitude, which covers log());
# - a gamma law with shape k in [k1, k2] and rate r in [r1, r2]: P(x <= b)
#   decreases in k and increases in r (largest at k1, r2), P(x >= a) is
#   largest at k2, r1, for k1 >= 1 the density is at most r2 times the
#   largest density of Gamma(k1, 1), and an interval that reaches below
#   2^-1021 / r1 adds the underflow of the sampler at k1
#   (.bt_R2_gamma_sampler_underflow());
# - an inverse gamma law with shape a and scale b: P(x <= c) = P(G >= b / c),
#   G ~ Gamma(a, 1), largest at a2, b1, and P(x >= c) = P(G <= b / c) at a1,
#   b2 (in logarithms, so that b / c can be out of range);
# - a beta law with shapes alpha and beta: P(x <= b) decreases in alpha and
#   increases in beta (largest at alpha1, beta2), P(x >= a) at alpha2, beta1.
# The tails are bounds on their logarithms with their allowances
# (.bt_R2_standard_log_tail(), .bt_R2_gamma_log_tail()), turned into
# probabilities rounded up (.bt_R2_exp_up(), with the allowance of a
# difference of the logarithms of a truncation); the result is the smallest
# of these bounds, with a relative allowance of 1e-9 for the rounding of the
# products of the width bound and the sums, and 2^-1000 for a probability
# below the double range; 1 where a library warning, an error or a value that
# is not a number leaves it unestablished.
.bt_R2_conditional_mass <- function(law, row, x1, x2, band = FALSE){

  support <- .bt_R2_leaf_support(list(conditional = law))
  a <- max(x1, support[[1L]])
  b <- min(x2, support[[2L]])
  if(!band && !(a < b)){
    return(0)
  }
  ranges <- row$ranges
  mass <- tryCatch(switch(
    law$family,
    location_scale = if(length(law$integrated) > 0L){
      # (integrated degrees of freedom of an untruncated t law)
      .bt_R2_integrated_t_mass(row, if(band) x1 else a, if(band) x2 else b, band)
    }else{
      scales <- .bt_R2_conditional_scales(ranges)
      .bt_R2_exp_up(.bt_R2_location_scale_log_mass(if(band) x1 else a, if(band) x2 else b, law$truncation,
                                                   ranges$location, scales, law$standard, law$df, band))
    },
    lognormal = {
      scales <- .bt_R2_conditional_scales(ranges)
      # (the logarithms of the ends rounded outwards)
      .bt_R2_exp_up(.bt_R2_location_scale_log_mass(if(a > 0) log(a) * (1 - sign(log(a)) * 2^-40) else -Inf,
                                                   if(is.finite(b)) log(b) * (1 + sign(log(b)) * 2^-40) else Inf,
                                                   c(-Inf, Inf), ranges$location, scales, "normal", Inf))
    },
    gamma = {
      k <- ranges$shape
      rates <- ranges$rate * c(1 - 2^-40, 1 + 2^-40)
      lower_tail <- if(is.finite(b)) exp(.bt_R2_gamma_log_tail(.bt_R2_log_product(b, rates[[2L]]), k[[1L]], TRUE)[[2L]]) else 1
      upper_tail <- if(a > 0) exp(.bt_R2_gamma_log_tail(.bt_R2_log_product(a, rates[[1L]]), k[[2L]], FALSE)[[2L]]) else 1
      width <- if(k[[1L]] >= 1) (b - a) * stats::dgamma(k[[1L]] - 1, k[[1L]], rate = 1) * rates[[2L]] else 1
      sampler <- if(a <= 2^-1021 / rates[[1L]] * (1 + 2^-40)) .bt_R2_gamma_sampler_underflow(k[[1L]]) else 0
      min(1, lower_tail, upper_tail, width) + sampler
    },
    invgamma = {
      shape <- ranges$shape
      scale <- ranges$scale * c(1 - 2^-40, 1 + 2^-40)
      lower_tail <- if(is.finite(b)) exp(.bt_R2_gamma_log_tail(.bt_R2_log_quotient(scale[[1L]], b), shape[[2L]], FALSE)[[2L]]) else 1
      upper_tail <- if(a > 0) exp(.bt_R2_gamma_log_tail(.bt_R2_log_quotient(scale[[2L]], a), shape[[1L]], TRUE)[[2L]]) else 1
      min(1, lower_tail, upper_tail)
    },
    beta = {
      tail <- function(q, alpha, beta, lower){
        L <- stats::pbeta(q, alpha, beta, lower.tail = lower, log.p = TRUE)
        if(is.na(L)) 1 else .bt_R2_exp_up(L)
      }
      lower_tail <- if(b < 1) tail(b, ranges$alpha[[1L]], ranges$beta[[2L]], TRUE) else 1
      upper_tail <- if(a > 0) tail(a, ranges$alpha[[2L]], ranges$beta[[1L]], FALSE) else 1
      min(1, lower_tail, upper_tail)
    }
  ), warning = function(w) NA_real_, error = function(e) NA_real_)
  if(length(mass) != 1L || is.na(mass)){
    return(1)
  }

  min(1, mass * (1 + 1e-9) + 2^-1000)
}

# An upper bound, given the parameters of the row 'row', on the probability
# that the draw y of the location-scale conditional law 'law' lies within w =
# a (|location| + 2 |x|) + b of the point x (a = 2^-52, b = 2^-1074, rounded
# up, .bt_R2_location_band()), the band in which JAGS's double of the draw
# can fall on the other side of x (.bt_R2_location_offset()): the
# conditional bound of that interval
# (.bt_R2_conditional_mass(), its ends rounded outwards), or 2 w f(t) at most
# 2 (a f0(1) + (3 a |x| + a w + b) f0(0) / s1) / M, since |location| <= |t -
# location| + |t| and |z| f0(z) is at most f0(1) for the normal, t and
# Laplace laws (M a lower bound on the retained mass of a truncation,
# .bt_R2_retained_log_mass(); the factor 1 + 1e-9 covers the rounding of
# exp() of the densities at 0 and 1 and of M, whose logarithms are at most
# 745 in magnitude where M is a normal double). Far from the location the
# band is a few units of |x|; near it the bound is about 1e-16 whatever the
# scale. A truncated Laplace law takes the interval between the reaches of
# its draws (.bt_R2_draw_reach()), of half-width W = w + q at most, which
# adds 2 q f0(0) / (s1 M) to the analytic bound (and q to |t| <= |x| + w).
.bt_R2_location_edge <- function(law, row, x){

  if(!is.finite(x)){
    return(0)
  }
  a <- 2^-52 * (1 + 2^-40)
  b <- 2^-1074 * (1 + 2^-40)
  w <- .bt_R2_location_band(max(abs(row$ranges$location)), x)
  ends <- c(.bt_R2_down(x - w), .bt_R2_up(x + w))
  q <- 0
  if(identical(law$standard, "laplace") && !all(is.infinite(law$truncation))){
    ends <- c(.bt_R2_draw_reach(law, row$ranges, x, FALSE), .bt_R2_draw_reach(law, row$ranges, x, TRUE))
    q <- max(0, .bt_R2_up(max(x - ends[[1L]], ends[[2L]] - x) - w))
    w <- .bt_R2_up(w + q)
  }
  scales <- .bt_R2_conditional_scales(row$ranges)
  retained <- .bt_R2_retained_log_mass(law$truncation[[1L]], law$truncation[[2L]], row$ranges$location, scales,
                                       law$standard, law$df)
  # (integrated degrees of freedom of an untruncated t law: the t density at
  # 0 and at 1 increases with nu to the normal one, verified on grids in the
  # tests)
  d <- if(length(law$integrated) > 0L) stats::dnorm else function(z) exp(.bt_R2_standard_log_d(z, law$standard, law$df))
  analytic <- 2 * (a * d(1) + (3 * a * abs(x) + a * w + b + q) * d(0) / scales[[1L]]) * (1 + 1e-9) / exp(retained)

  min(1, .bt_R2_conditional_mass(law, row, ends[[1L]], ends[[2L]]), analytic, na.rm = TRUE)
}

# The box of the conditional leaf 'leaf' at the tail level 'p'
# (.bt_R2_leaf_box()): per branch, from the row of the largest level up to
# 'p', the quantiles of the family at the worst corners of its parameter box
# (under a truncation at the level p times a lower bound on its retained
# mass), the tail being the row's exclusion mass plus the conditional bound
# outside the box (.bt_R2_conditional_mass()); over the branches the hull of
# their boxes and the largest of their tails.
.bt_R2_conditional_box <- function(leaf, p){

  law <- leaf$conditional
  support <- .bt_R2_leaf_support(leaf)
  whole <- list(box = support, tail = 0)
  if(p <= 0){
    return(whole)
  }
  boxes <- lapply(law$branches, function(branch){
    rows <- Filter(function(row) row$level <= p, branch$rows)
    if(length(rows) == 0L){
      return(NULL)
    }
    row <- rows[[which.max(vapply(rows, `[[`, numeric(1), "level"))]]
    ranges <- row$ranges
    box <- tryCatch(suppressWarnings(switch(
      law$family,
      location_scale = {
        scales <- .bt_R2_conditional_scales(ranges)
        retained <- .bt_R2_retained_log_mass(law$truncation[[1L]], law$truncation[[2L]], ranges$location, scales,
                                             law$standard, law$df)
        # (integrated degrees of freedom: the quantile at the lower end of the
        # narrowest piece of nu that excludes at most p / 2; the tail outside
        # the box is integrated below)
        df <- if(length(law$integrated) > 0L){
          lo <- row$integrated$lo[row$integrated$tau <= p / 2]
          if(length(lo) > 0L && max(lo) > 0) max(lo) else NA_real_
        }else law$df
        z <- if(is.na(df)) Inf else .bt_R2_standard_upper_q(min(0.5, p * exp(retained) / 2), law$standard, df)
        c(ranges$location[[1L]] - z * scales[[2L]], ranges$location[[2L]] + z * scales[[2L]])
      },
      lognormal = {
        s2 <- .bt_R2_conditional_scales(ranges)[[2L]]
        exp(c(ranges$location[[1L]] - stats::qnorm(p / 2, lower.tail = FALSE) * s2,
              ranges$location[[2L]] + stats::qnorm(p / 2, lower.tail = FALSE) * s2))
      },
      gamma = c(stats::qgamma(p / 2, ranges$shape[[1L]], rate = ranges$rate[[2L]]),
                stats::qgamma(p / 2, ranges$shape[[2L]], rate = ranges$rate[[1L]], lower.tail = FALSE)),
      invgamma = c(ranges$scale[[1L]] / stats::qgamma(p / 2, ranges$shape[[2L]], lower.tail = FALSE),
                   ranges$scale[[2L]] / stats::qgamma(p / 2, ranges$shape[[1L]])),
      beta = c(stats::qbeta(p / 2, ranges$alpha[[1L]], ranges$beta[[2L]]),
               stats::qbeta(p / 2, ranges$alpha[[2L]], ranges$beta[[1L]], lower.tail = FALSE))
    )), error = function(e) c(NA_real_, NA_real_))
    if(length(box) != 2L || anyNA(box)){
      return(NULL)
    }
    box <- c(max(support[[1L]], box[[1L]]), min(support[[2L]], box[[2L]]))
    if(!(box[[1L]] <= box[[2L]])){
      return(NULL)
    }
    tail <- row$tail + .bt_R2_conditional_mass(law, row, -Inf, box[[1L]]) +
      .bt_R2_conditional_mass(law, row, box[[2L]], Inf)
    list(box = box, tail = tail)
  })
  if(length(boxes) == 0L || any(vapply(boxes, is.null, logical(1)))){
    return(whole)
  }

  list(box = c(min(vapply(boxes, function(x) x$box[[1L]], numeric(1))),
               max(vapply(boxes, function(x) x$box[[2L]], numeric(1)))),
       tail = min(1, max(vapply(boxes, `[[`, numeric(1), "tail"))))
}

# A member of the conditional law 'law': its family at the middle of the
# parameter box of the narrowest row of its first branch, as a numeric
# prior; NULL without rows.
.bt_R2_conditional_member <- function(law){

  rows <- law$branches[[1L]]$rows
  if(length(rows) == 0L){
    return(NULL)
  }
  row <- rows[[which.max(vapply(rows, `[[`, numeric(1), "level"))]]
  middle <- function(range) range[[1L]] / 2 + range[[2L]] / 2
  ranges <- row$ranges
  truncation <- as.list(law$truncation)
  tryCatch(switch(
    law$family,
    location_scale = {
      scale <- middle(.bt_R2_conditional_scales(ranges))
      location <- middle(ranges$location)
      # (integrated degrees of freedom: the lower end of their narrowest piece)
      df <- if(length(law$integrated) > 0L) max(1, row$integrated$lo) else law$df
      switch(law$standard,
             t       = prior("t", list(location, scale, df), truncation = truncation),
             laplace = prior("laplace", list(location, scale), truncation = truncation),
             prior("normal", list(location, scale), truncation = truncation))
    },
    lognormal = prior("lognormal", list(middle(ranges$location), 1 / sqrt(middle(ranges$precision)))),
    gamma     = prior("gamma", list(middle(ranges$shape), middle(ranges$rate))),
    invgamma  = prior("invgamma", list(middle(ranges$shape), middle(ranges$scale))),
    beta      = prior("beta", list(middle(ranges$alpha), middle(ranges$beta)))
  ), error = function(e) NULL)
}

# The parameter boxes of a branch of the conditional law 'law', with the
# resolved parameters 'parameters' (each list(expr, leaves)): per level of
# .bt_R2_conditional_levels, the boxes of the leaves of each parameter at
# that level (.bt_R2_leaf_box()) and the enclosures of the parameters'
# doubles over them, list(level, tail = <the exclusion mass of the leaves'
# boxes and their 'extra'>, ranges = <named by parameter>). The enclosures
# hold the doubles that JAGS computes on the boxes whatever its
# intermediates (whose bad arithmetic the common gate charges to the leaf,
# .bt_R2_conditional_resolve()); a level whose enclosure of a parameter is
# undefined or not finite, or of a parameter of law$positive not positive, is
# left out.
.bt_R2_conditional_rows <- function(law, parameters){

  rows <- list()
  for(level in .bt_R2_conditional_levels){
    tail <- 0
    ranges <- list()
    # (the degrees of freedom of a t law, integrated over their own pieces,
    # are not a range of the rows, .bt_R2_conditional_integrated())
    for(name in setdiff(names(parameters), law$integrated)){
      parameter <- parameters[[name]]
      names <- .bt_R2_expression_leaves(parameter$expr, parameter$leaves)
      boxes <- lapply(parameter$leaves[names], .bt_R2_leaf_box, p = level / max(1L, length(names)))
      tail <- tail + sum(vapply(boxes, `[[`, numeric(1), "tail")) +
        sum(vapply(parameter$leaves[names], `[[`, numeric(1), "extra"))
      iv <- .bt_R2_evaluate(parameter$expr, lapply(boxes, `[[`, "box"), parameter$leaves[names])$iv
      if(isTRUE(iv$nan) || !is.finite(iv$lo) || !is.finite(iv$hi) || (name %in% law$positive && !(iv$lo > 0))){
        ranges <- NULL
        break
      }
      ranges[[name]] <- c(iv$lo, iv$hi)
    }
    if(!is.null(ranges)){
      rows[[length(rows) + 1L]] <- list(level = level, tail = min(1, tail), ranges = ranges)
    }
  }

  rows
}

# The tail levels of the pieces of integrated degrees of freedom
# (.bt_R2_integrated_pieces()).
.bt_R2_integrated_levels <- c(0, 10^seq(-30, log10(0.5), by = 0.125))

# The degrees of freedom nu of a t law are an expression of nodes (an
# untruncated law, .bt_R2_conditional_law()): its probabilities are bounded
# by integrating over the law of nu bounds g(nu) that do not increase in nu,
# instead of taking their supremum over a box of nu. The pieces of nu, from
# the parameter 'parameter' (list(expr, leaves)) of a branch, are the
# enclosures of nu over the boxes of its leaves at the levels
# .bt_R2_integrated_levels (.bt_R2_leaf_box()), list(lo = <their lower
# ends>, tau = <their exclusion mass, the leaves' 'extra' included>): the
# boxes are nested (each leaf's box at a larger level lies inside the one at
# a smaller level, and an enclosure is monotone in its box), so P(nu < v) is
# at most F(v), the smallest tau of a piece whose lower end is at least v
# (.bt_R2_integrated_below()). NULL where no level gives a finite positive
# enclosure.
.bt_R2_integrated_pieces <- function(parameter){

  names <- .bt_R2_expression_leaves(parameter$expr, parameter$leaves)
  extra <- sum(vapply(parameter$leaves[names], `[[`, numeric(1), "extra"))
  lo <- numeric()
  tau <- numeric()
  for(level in .bt_R2_integrated_levels){
    boxes <- lapply(parameter$leaves[names], .bt_R2_leaf_box, p = level / max(1L, length(names)))
    iv <- .bt_R2_evaluate(parameter$expr, lapply(boxes, `[[`, "box"), parameter$leaves[names])$iv
    if(isTRUE(iv$nan) || is.na(iv$lo) || !(iv$lo >= 0) || !(iv$hi > 0)){
      next
    }
    lo <- c(lo, iv$lo)
    tau <- c(tau, min(1, sum(vapply(boxes, `[[`, numeric(1), "tail")) + extra))
  }
  if(length(lo) == 0L){
    return(NULL)
  }

  list(lo = lo, tau = tau)
}

# F(v) of the pieces 'pieces' (.bt_R2_integrated_pieces()): a bound on
# P(nu < v).
.bt_R2_integrated_below <- function(pieces, v){
  min(1, pieces$tau[pieces$lo >= v])
}

# The values of nu at which an integrated bound is evaluated: from the
# smallest lower end of the pieces, geometric with the ratio 10^(1/8) from
# 1e-5 to 1e3.
.bt_R2_integrated_grid <- 10^seq(-5, 3, by = 0.125)

# An upper bound on E[g(nu)] for a function 'g' of the degrees of freedom
# that does not increase in nu, with values in [0, 1], over the law of nu
# given by the pieces 'pieces' (.bt_R2_integrated_pieces()): with the grid
# v_0 < ... < v_J (.bt_R2_integrated_grid, from the lower end of the widest
# piece), g(nu) <= g(v_j) on [v_j, v_{j+1}), so (Abel summation, with
# P(nu < v) <= F(v), .bt_R2_integrated_below(), and g(v_j) - g(v_{j+1}) >= 0)
# E[g(nu)] <= g(v_J) + sum_j F(v_{j+1}) (g(v_j) - g(v_{j+1})) + F(v_0) (1 -
# g(v_0)). The values are made nonincreasing by a running minimum (each is
# an upper bound at its point, so the minimum of the values at smaller nu
# is one too), and once a value is at most 2^-1000 the later ones are taken
# as that value. A relative allowance of 1e-9 covers the rounding of the
# sums.
.bt_R2_integrated_bound <- function(pieces, g){

  v <- .bt_R2_integrated_grid
  v <- c(pieces$lo[[1L]], v[v > pieces$lo[[1L]]])
  values <- numeric(length(v))
  current <- 1
  for(j in seq_along(v)){
    if(current > 2^-1000){
      current <- min(current, g(v[[j]]))
    }
    values[[j]] <- current
  }
  J <- length(v)
  F <- vapply(v, .bt_R2_integrated_below, numeric(1), pieces = pieces)
  bound <- values[[J]] + F[[1L]] * (1 - values[[1L]])
  if(J > 1L){
    bound <- bound + sum(F[-1L] * (values[-J] - values[-1L]))
  }

  min(1, bound * (1 + 1e-9))
}

# The bound of .bt_R2_conditional_mass() for a location-scale t law with
# integrated degrees of freedom (the pieces 'row$integrated' of the row
# 'row'): P(x in [a, b], (mu, s) in the row's box) <= E[g(nu)] with g(nu) the
# supremum over the box of P(x in [a, b] | mu, s, nu), integrated over the
# law of nu (.bt_R2_integrated_bound(); the box's exclusion mass is the
# row's). The density of a t law is at most its density at its location,
# which increases with nu to that of the normal law, 1 / sqrt(2 pi), so g is
# at most (b - a) / (s1 sqrt(2 pi)) for every nu; where [a, b] lies above
# the largest location (below the smallest), it is at most the upper (lower)
# tail P(x >= a) at the box's worst corner (.bt_R2_location_scale_log_mass()
# at that nu, an untruncated law being one piece), which decreases in nu
# (P(T > z) decreases in nu for z >= 0; both verified on grids in the
# tests). With 'band', the ends move out by the band of the box's largest
# location (.bt_R2_location_band()). The ends are those of the interval
# within the support.
.bt_R2_integrated_t_mass <- function(row, a, b, band){

  location <- row$ranges$location
  scales <- .bt_R2_conditional_scales(row$ranges)
  reach <- max(abs(location))
  lo_end <- if(band && is.finite(a)) .bt_R2_down(a - .bt_R2_location_band(reach, a)) else a
  hi_end <- if(band && is.finite(b)) .bt_R2_up(b + .bt_R2_location_band(reach, b)) else b
  width <- if(is.finite(lo_end) && is.finite(hi_end)){
    .bt_R2_up(.bt_R2_up(hi_end - lo_end) / scales[[1L]]) * stats::dnorm(0) * (1 + 1e-9)
  }else Inf
  side <- if(lo_end > location[[2L]]) "upper" else if(hi_end < location[[1L]]) "lower" else "none"
  if(identical(side, "none")){
    return(min(1, width))
  }
  g <- function(nu){
    log_tail <- .bt_R2_location_scale_log_mass(if(identical(side, "upper")) a else -Inf,
                                               if(identical(side, "upper")) Inf else b, c(-Inf, Inf), location,
                                               scales, "t", nu, band)
    min(1, width, .bt_R2_exp_up(log_tail))
  }

  .bt_R2_integrated_bound(row$integrated, g)
}

# ---------------------------------------------------------------------------
# Evaluation of a resolved expression (numbers, leaf symbols and operations)
# over a box of its leaves: the enclosure of its value, whether a node below
# it (any subexpression but the expression itself, leaves and numbers
# included) is bad, that is outside the range .bt_R2_gate_inner of the common
# gate (.bt_R2_range_bad(): a finite normal double or an exact zero of the
# reals), and whether it is a constant.
.bt_R2_evaluate <- function(expr, box, leaves){

  bad <- FALSE
  walk <- function(e){
    if(is.numeric(e)){
      return(list(iv = .bt_iv_constant(e), constant = TRUE))
    }
    if(is.symbol(e)){
      name <- as.character(e)
      return(list(iv = .bt_R2_leaf_iv(leaves[[name]], box[[name]]), constant = FALSE))
    }
    operation <- .bt_R2_operation(e)
    if(is.null(operation)){
      return(list(iv = .bt_iv_nan(), constant = FALSE))
    }
    args <- lapply(as.list(e)[-1L], walk)
    if(!identical(operation, "(")){
      for(arg in args) if(.bt_R2_range_bad(arg$iv, .bt_R2_gate_inner)$bad) bad <<- TRUE
    }
    list(iv = .bt_iv_apply(operation, lapply(args, `[[`, "iv")),
         constant = all(vapply(args, `[[`, logical(1), "constant")))
  }
  root <- walk(expr)

  list(iv = root$iv, bad = bad || isTRUE(root$iv$nan), constant = root$constant)
}

# The leaf symbols of a resolved expression.
.bt_R2_expression_leaves <- function(expr, leaves){
  intersect(all.names(expr), names(leaves))
}

# The full-support box of the leaves 'leaves'.
.bt_R2_support_box <- function(leaves){
  lapply(leaves, .bt_R2_leaf_support)
}

# ---------------------------------------------------------------------------
# Real-valued laws of resolved expressions.

# A state of the real analysis: list(zero = <TRUE: zero with positive
# probability, FALSE: nonzero with probability one, NA>, constant = <TRUE: one
# value, FALSE: established to vary, NA>, value = <the constant, as R
# computes it>, iv = <an enclosure of its real values: the supports of its
# leaves, the operations widened where inexact>, atomless = <no point mass>,
# deps = <the independently drawn priors it depends on, NA when not
# established>, known = <its law is established>).
.bt_R2_real_unknown <- function(){
  list(zero = NA, constant = NA, value = NULL, iv = .bt_iv(-Inf, Inf), atomless = FALSE, deps = NA_character_,
       known = FALSE)
}

.bt_R2_real_independent <- function(a, b){
  isTRUE(a$constant) || isTRUE(b$constant) ||
    (!anyNA(a$deps) && !anyNA(b$deps) && length(intersect(a$deps, b$deps)) == 0L)
}

.bt_R2_real_deps <- function(a, b){
  if(anyNA(a$deps) || anyNA(b$deps)) NA_character_ else union(a$deps, b$deps)
}

.bt_R2_real_exact <- function(state, value){
  isTRUE(state$constant) && isTRUE(state$iv$exact) && state$iv$lo == value
}

# Whether the real values are established finite: a known law that is
# defined on its support (a leaf, or an expression of leaves that is).
.bt_R2_real_finite <- function(state){
  isTRUE(state$known) && !isTRUE(state$iv$nan)
}

# The state of a constant with the enclosure 'iv' (its value 'value').
.bt_R2_real_constant <- function(value, iv){

  zero <- if(iv$exact && iv$lo == 0) TRUE else if(iv$lo > 0 || iv$hi < 0) FALSE else NA
  list(zero = zero, constant = TRUE, value = value, iv = iv, atomless = FALSE, deps = character(), known = TRUE)
}

# The state of the leaf 'leaf'.
.bt_R2_real_leaf <- function(leaf){

  support <- .bt_R2_leaf_support(leaf)
  iv <- .bt_iv(support[[1L]], support[[2L]])
  if(!is.null(leaf$points)){
    points <- unique(leaf$points)
    if(length(points) == 1L){
      return(.bt_R2_real_constant(points, .bt_iv_constant(points)))
    }
    return(list(zero = 0 %in% points, constant = FALSE, value = NULL, iv = iv, atomless = FALSE,
                deps = leaf$dep, known = TRUE))
  }
  if(!is.null(leaf$opaque)){
    continuous <- isTRUE(leaf$opaque$continuous)
    zero <- leaf$opaque$zero
    return(list(zero = zero, constant = if(continuous && isFALSE(zero)) FALSE else NA, value = NULL, iv = iv,
                atomless = continuous, deps = leaf$dep, known = TRUE))
  }
  if(!is.null(leaf$conditional)){
    # (continuous given each value of its parameters, whose precision or
    # rate is positive and finite with probability one)
    if(!isTRUE(leaf$conditional$resolved)){
      return(.bt_R2_real_unknown())
    }
    return(list(zero = FALSE, constant = FALSE, value = NULL, iv = iv, atomless = TRUE,
                deps = .bt_R2_leaf_deps(leaf), known = TRUE))
  }

  list(zero = FALSE, constant = FALSE, value = NULL, iv = iv, atomless = TRUE, deps = leaf$dep, known = TRUE)
}

# The real state of the resolved expression 'expr' with the leaves 'leaves'.
# Numbers are exact constants, leaves have their laws (.bt_R2_real_leaf()),
# and the operations combine them: a product is zero exactly where a factor
# is; a sum of operands of one sign is zero only where both are; a sum, a
# product or a quotient of independent operands is atom-free when an
# operand is (a product: and the other is nonzero) and varies when an operand
# varies (a product or quotient: and the other is nonzero); exp() and
# ilogit() are positive; strictly monotone functions keep atom-freeness and
# variation; operands that share a node establish no more than their range
# does.
.bt_R2_real_state <- function(expr, leaves){

  if(is.numeric(expr)){
    return(.bt_R2_real_constant(expr, .bt_iv_constant(expr)))
  }
  if(is.symbol(expr)){
    return(.bt_R2_real_leaf(leaves[[as.character(expr)]]))
  }
  operation <- .bt_R2_operation(expr)
  if(is.null(operation)){
    return(.bt_R2_real_unknown())
  }
  args <- lapply(as.list(expr)[-1L], .bt_R2_real_state, leaves = leaves)
  if(!all(vapply(args, `[[`, logical(1), "known"))){
    return(.bt_R2_real_unknown())
  }
  a <- args[[1L]]
  b <- if(length(args) == 2L) args[[2L]]
  iv <- .bt_iv_apply(operation, lapply(args, `[[`, "iv"))
  if(identical(operation, "/") && isFALSE(b$zero) && (b$iv$lo >= 0 || b$iv$hi <= 0) &&
     b$iv$lo <= 0 && b$iv$hi >= 0 && !isTRUE(a$iv$nan)){
    # (a denominator of one sign that is nonzero with probability one, its
    # support reaching zero: the quotient has the sign of the numerator
    # times that sign, unbounded)
    iv <- .bt_R2_real_quotient_signs(a$iv, b$iv)
  }
  if(isTRUE(iv$nan)){
    return(.bt_R2_real_unknown())
  }
  if(all(vapply(args, function(x) isTRUE(x$constant), logical(1)))){
    f <- switch(operation, ilogit = stats::plogis, pow = `^`, get(operation, envir = baseenv()))
    value <- tryCatch(do.call(f, lapply(args, `[[`, "value")), error = function(e) NA_real_)
    if(length(value) != 1L || !is.finite(value)){
      return(.bt_R2_real_unknown())
    }
    return(.bt_R2_real_constant(value, iv))
  }
  nonzero <- function(x) isFALSE(x$zero)
  nonnegative <- function(x) x$iv$lo >= 0
  nonpositive <- function(x) x$iv$hi <= 0
  independent <- !is.null(b) && .bt_R2_real_independent(a, b)
  state <- list(zero = NA, constant = NA, value = NULL, iv = iv, atomless = FALSE,
                deps = if(is.null(b)) a$deps else .bt_R2_real_deps(a, b), known = TRUE)
  monotone <- function(x){
    state$zero <- if(x$atomless) FALSE else NA
    state$atomless <- x$atomless
    state$constant <- x$constant
    state
  }
  state <- switch(
    operation,
    "(" = a,
    "+" = ,
    "-" = {
      if(is.null(b)){
        a$iv <- iv
        a
      }else if(.bt_R2_real_exact(b, 0) && .bt_R2_real_finite(a)){
        a
      }else if(.bt_R2_real_exact(a, 0) && .bt_R2_real_finite(b) && identical(operation, "+")){
        b
      }else{
        if(independent){
          state$atomless <- a$atomless || b$atomless
          state$constant <- if(isFALSE(a$constant) || isFALSE(b$constant)) FALSE else NA
          if(state$atomless) state$zero <- FALSE
        }
        # (operands of one sign, after the sign of the subtrahend: zero only
        # where both are)
        same_sign <- if(identical(operation, "+")){
          (nonnegative(a) && nonnegative(b)) || (nonpositive(a) && nonpositive(b))
        }else (nonnegative(a) && nonpositive(b)) || (nonpositive(a) && nonnegative(b))
        if(same_sign && (nonzero(a) || nonzero(b))) state$zero <- FALSE
        state
      }
    },
    "*" = {
      if((.bt_R2_real_exact(a, 0) && .bt_R2_real_finite(b)) || (.bt_R2_real_exact(b, 0) && .bt_R2_real_finite(a))){
        .bt_R2_real_constant(0, .bt_iv_constant(0))
      }else if(.bt_R2_real_exact(a, 1)){
        b
      }else if(.bt_R2_real_exact(b, 1)){
        a
      }else{
        state$zero <- if(isTRUE(a$zero) || isTRUE(b$zero)) TRUE else if(nonzero(a) && nonzero(b)) FALSE else NA
        if(independent){
          state$atomless <- (a$atomless && nonzero(b)) || (b$atomless && nonzero(a))
          state$constant <- if((isFALSE(a$constant) && nonzero(b)) || (isFALSE(b$constant) && nonzero(a))) FALSE else NA
        }
        state
      }
    },
    "/" = {
      if(!nonzero(b)){
        .bt_R2_real_unknown()
      }else if(.bt_R2_real_exact(b, 1)){
        a
      }else{
        state$zero <- a$zero
        if(independent){
          state$atomless <- (a$atomless && nonzero(b)) || (b$atomless && nonzero(a))
          state$constant <- if(isFALSE(a$constant) || (isFALSE(b$constant) && nonzero(a))) FALSE else NA
        }
        state
      }
    },
    "exp" = ,
    "ilogit" = {
      state <- monotone(a)
      state$zero <- FALSE
      state
    },
    "log" = {
      if(!(a$iv$lo > 0 || (nonnegative(a) && nonzero(a)))){
        .bt_R2_real_unknown()
      }else{
        monotone(a)
      }
    },
    "sqrt" = {
      if(!nonnegative(a)){
        .bt_R2_real_unknown()
      }else{
        state <- monotone(a)
        state$zero <- a$zero
        state
      }
    },
    "abs" = {
      state$zero <- a$zero
      state$atomless <- a$atomless
      state$constant <- if(a$atomless) FALSE else if(nonnegative(a) || nonpositive(a)) a$constant else NA
      state
    },
    "^" = ,
    "pow" = .bt_R2_real_power(a, b, state)
  )
  if(!isTRUE(state$known)){
    return(state)
  }
  if(!identical(operation, "(")){
    state$iv <- iv
  }
  if(state$iv$lo > 0 || state$iv$hi < 0){
    state$zero <- FALSE
  }

  state
}

# An enclosure of the real quotients a / b of a numerator in the enclosure 'a'
# and a nonzero denominator of one sign in the enclosure 'b', which reaches
# zero: the half-line (or the line) of the signs of the quotient.
.bt_R2_real_quotient_signs <- function(a, b){

  positive <- b$lo >= 0
  if(a$lo >= 0) return(if(positive) .bt_iv(0, Inf) else .bt_iv(-Inf, 0))
  if(a$hi <= 0) return(if(positive) .bt_iv(-Inf, 0) else .bt_iv(0, Inf))

  .bt_iv(-Inf, Inf)
}

# The real state of a ^ b: a ^ 0 = 1 and 1 ^ b = 1 for an established finite
# operand; with an exact constant exponent p a function of a that is zero
# only at a zero base (p > 0), defined for a nonzero base (p < 0) and a
# nonnegative one (p not an integer), at most two to one (atom-free and
# varying with an atom-free base); of an exact positive constant base c != 1
# a strictly monotone positive function of b.
.bt_R2_real_power <- function(a, b, state){

  if(.bt_R2_real_exact(b, 0) && .bt_R2_real_finite(a)){
    return(.bt_R2_real_constant(1, .bt_iv_constant(1)))
  }
  if(.bt_R2_real_exact(a, 1) && .bt_R2_real_finite(b)){
    return(.bt_R2_real_constant(1, .bt_iv_constant(1)))
  }
  if(.bt_R2_real_exact(b, 1)){
    return(a)
  }
  if(isTRUE(b$constant) && isTRUE(b$iv$exact)){
    p <- b$value
    integer <- p == round(p)
    if((!integer && !(a$iv$lo >= 0)) || (p < 0 && !isFALSE(a$zero))){
      return(.bt_R2_real_unknown())
    }
    state$zero <- if(p > 0) a$zero else FALSE
    state$atomless <- a$atomless
    state$constant <- if(a$atomless) FALSE else if(a$iv$lo >= 0 || !(integer && p %% 2 == 0)) a$constant else NA
    return(state)
  }
  if(isTRUE(a$constant) && isTRUE(a$iv$exact) && a$iv$lo > 0 && a$value != 1){
    state$zero <- FALSE
    state$atomless <- b$atomless
    state$constant <- b$constant
    return(state)
  }

  .bt_R2_real_unknown()
}

# ---------------------------------------------------------------------------
# Laws of the nodes of a multiplier in the compilation context.

# The text of a multiplier expression parsed with its numbers as JAGS reads
# them (.JAGS_read_number(): JAGS's strtod and R's parser may round a long
# decimal to different doubles); a number token that JAGS does not read as a
# finite number is NA (not established).
.bt_R2_multiplier_parse <- function(multiplier){

  parsed <- parse(text = multiplier, keep.source = TRUE)
  tokens <- utils::getParseData(parsed)
  tokens <- tokens[tokens$terminal & tokens$token == "NUM_CONST", , drop = FALSE]
  tokens <- tokens[order(tokens$line1, tokens$col1), , drop = FALSE]
  values <- vapply(tokens$text, function(text){
    if(!grepl(.bt_formula_multiplier_jags_number_pattern, text)) return(NA_real_)
    value <- .JAGS_read_number(text)
    if(is.finite(value)) value else NA_real_
  }, numeric(1), USE.NAMES = FALSE)
  position <- 0L
  # (the number tokens in source order are the constants of the call in
  # depth-first order)
  replace <- function(expr){
    if(is.atomic(expr) && length(expr) == 1L && !is.character(expr)){
      position <<- position + 1L
      return(if(position <= length(values)) values[[position]] else NA_real_)
    }
    if(is.call(expr)){
      for(i in seq_along(expr)[-1L]){
        if(!identical(expr[[i]], quote(expr = )) && !is.null(expr[[i]])) expr[[i]] <- replace(expr[[i]])
      }
    }
    expr
  }

  replace(parsed[[1L]])
}

# A component of the law of a node: the expression 'expr' of the leaves
# 'leaves' (named by the symbols of 'expr'); its other symbols are nodes of
# the model, resolved in the compilation context.
.bt_R2_component <- function(expr, leaves = list()){
  list(expr = expr, leaves = leaves)
}

# The law of a node: list(kind = "law", choice = <the identity of the
# indicator that selects among its components, or NULL>, components = <named
# by branch>), or list(kind = "undecided", reason = ), with 'unsupported' TRUE
# where the family or structure of the node's prior is not one whose law the
# guard establishes (rather than its parameters being out of range).
.bt_R2_node_law <- function(components, choice = NULL){
  list(kind = "law", choice = choice, components = components)
}

.bt_R2_node_undecided <- function(reason, unsupported = FALSE){
  c(list(kind = "undecided", reason = reason), if(unsupported) list(unsupported = TRUE))
}

# The law of one leaf.
.bt_R2_leaf_law <- function(leaf){
  .bt_R2_node_law(list(.bt_R2_component(as.name("x"), list(x = leaf))))
}

# The scalar prior of one coordinate of a multivariate normal, t or Cauchy
# prior (the emitter's diagonal precision makes the coordinates normal or t
# with the declared scale) or of a factor prior with independent levels
# (treatment or independent contrasts); NULL for any other prior or
# nonnumeric parameters.
.bt_R2_multiplier_marginal_prior <- function(declared){

  if(!(is.prior.vector(declared) || is.prior.factor(declared)) || is.prior.mixture(declared) ||
     is.prior.ordered(declared) || is.prior.spike_and_slab(declared) || .is_prior_expression(declared)){
    return(NULL)
  }
  parameters <- declared$parameters
  numeric_parameters <- function(names) all(vapply(parameters[names], function(x) is.numeric(x) && length(x) == 1L &&
                                                     is.finite(x), logical(1)))
  if(identical(declared$distribution, "mnormal") && numeric_parameters(c("mean", "sd"))){
    return(prior("normal", list(parameters[["mean"]], parameters[["sd"]])))
  }
  if(identical(declared$distribution, "mt") && numeric_parameters(c("location", "scale", "df"))){
    return(prior("t", list(parameters[["location"]], parameters[["scale"]], parameters[["df"]])))
  }
  if(identical(declared$distribution, "mcauchy") && numeric_parameters(c("location", "scale"))){
    return(prior("t", list(parameters[["location"]], parameters[["scale"]], 1)))
  }
  if(is.prior.factor(declared) && (is.prior.treatment(declared) || is.prior.independent(declared)) &&
     isTRUE(declared$distribution %in% .bt_random_effect_continuous_families)){
    marginal <- tryCatch(prior(declared$distribution, parameters, truncation = declared$truncation),
                         error = function(e) NULL)
    if(!is.null(marginal) && .bt_R2_numeric_continuous_prior(marginal)){
      return(marginal)
    }
  }

  NULL
}

# Whether 'prior' is a scalar continuous prior with numeric parameters.
.bt_R2_numeric_continuous_prior <- function(prior){
  .bt_random_effect_continuous_prior(prior) && !.is_prior_expression(prior) &&
    all(vapply(prior$parameters, function(x) is.numeric(x) && length(x) == 1L && is.finite(x), logical(1)))
}

# The declared priors that the entry 'name' of a prior list with the prior
# 'prior' depends on: the entry, or NA when its prior shares nodes with other
# entries (an R-squared budget or prior, a regularized term, a prior with an
# expression parameter).
.bt_R2_multiplier_entry_deps <- function(name, prior){

  if(is.null(name) || is.null(prior) || is.prior.R2(prior) || is.prior.R2_budget(prior) ||
     is.prior.regularized_term(prior) || .bt_prior_has_expression(prior)){
    return(NA_character_)
  }

  name
}

# The law of a node (or of the coordinate 'coordinate' of it) that the
# declared prior 'prior' gives, drawn independently of the priors other than
# 'dep' (NA when not established): a point is its number; a continuous prior
# with numeric parameters (also the marginal of a coordinate of a
# multivariate or independent factor prior, and the Beta marginal of a
# coordinate of a Dirichlet prior, a ratio of Gamma variables) one leaf; a
# discrete prior with numeric parameters the points of its support; a
# mixture or spike-and-slab prior the components it reaches, selected by its
# indicator.
.bt_R2_prior_node_law <- function(prior, dep, coordinate = NULL, node = NULL){

  leaf <- function(law, ...) .bt_R2_leaf_law(.bt_R2_leaf(law, dep = dep, name = node, ...))
  number <- function(value) .bt_R2_node_law(list(.bt_R2_component(value)))
  if(is.null(prior) || !is.null(attr(prior, "multiply_by", exact = TRUE))){
    return(.bt_R2_node_undecided("a node whose prior does not establish its law"))
  }
  if(is.prior.regularized_term(prior)){
    return(.bt_R2_regularized_law(prior, dep, coordinate, node))
  }
  point <- .bt_random_effect_point_location(prior)
  if(!is.null(point)){
    return(number(point))
  }
  if(is.prior.point(prior) && !is.prior.mixture(prior)){
    location <- prior$parameters[["location"]]
    if(is.numeric(location) && all(is.finite(location))){
      if(length(location) == 1L) return(number(location))
      if(length(coordinate) == 1L && coordinate <= length(location)) return(number(location[[coordinate]]))
    }
    if(.is_prior_expression(prior) && length(location) == 1L){
      # (an expression location: the expression of model nodes that the prior
      # syntax writes, its nodes resolved in turn)
      text <- tryCatch(.prior_expression_to_character(prior)$parameters[["location"]], error = function(e) NULL)
      expr <- if(is.character(text) && length(text) == 1L){
        tryCatch(.bt_R2_multiplier_parse(text), error = function(e) NULL)
      }
      if(!is.null(expr)){
        return(.bt_R2_node_law(list(.bt_R2_component(expr))))
      }
    }
    return(.bt_R2_node_undecided("a node whose point prior is not one established number"))
  }
  if(.bt_R2_numeric_continuous_prior(prior)){
    return(leaf(prior))
  }
  marginal <- .bt_R2_multiplier_marginal_prior(prior)
  if(!is.null(marginal)){
    if(isTRUE(prior$distribution %in% c("mt", "mcauchy"))){
      # (a coordinate of a multivariate t or Cauchy prior is z / sqrt(s) +
      # location with s ~ Gamma(df / 2, df / 2): the rounding of that node;
      # the underflow of the sampler of s is that of the t leaf,
      # .bt_R2_t_sampler_underflow())
      return(leaf(marginal, ulps = 3L))
    }
    return(leaf(marginal))
  }
  if((is.prior.vector(prior) || is.prior.factor(prior)) && !is.prior.mixture(prior) &&
     identical(prior$distribution, "dirichlet")){
    alpha <- prior$parameters[["alpha"]]
    K <- length(alpha)
    if(is.numeric(alpha) && all(is.finite(alpha) & alpha > 0) && K > 1L && length(coordinate) == 1L &&
       coordinate <= K){
      marginal <- prior("beta", list(alpha[[coordinate]], sum(alpha) - alpha[[coordinate]]))
      # (a ratio of Gamma variables: the rounding of the sum and the
      # quotient, and the underflow of the sampler of each Gamma variable)
      return(leaf(marginal, ulps = K + 2L, extra = sum(vapply(alpha, .bt_R2_gamma_sampler_underflow, numeric(1)))))
    }
  }
  if(is.prior.discrete(prior) && !is.prior.mixture(prior) && all(vapply(prior$parameters, is.numeric, logical(1)))){
    support <- .posterior_support_from_prior(prior)
    if(!is.null(support) && length(support$points) > 0L && all(is.finite(support$points))){
      return(.bt_R2_leaf_law(.bt_R2_leaf(points = support$points, dep = dep, name = node)))
    }
  }
  if(is.prior.mixture(prior) || is.prior.spike_and_slab(prior)){
    reached <- .bt_random_effect_reached_components(prior)
    if(!is.null(reached) && length(reached) > 0L){
      branches <- lapply(reached, .bt_R2_prior_node_law, dep = dep, coordinate = coordinate, node = node)
      if(all(vapply(branches, function(branch) identical(branch$kind, "law") && is.null(branch$choice) &&
                    length(branch$components) == 1L, logical(1)))){
        components <- lapply(branches, function(branch) branch$components[[1L]])
        # (JAGS draws every component on every iteration and multiplies the
        # ones that are not selected by zero, .bt_R2_mixture_siblings())
        siblings <- .bt_R2_mixture_siblings(prior, reached, dep, coordinate, node)
        if(is.character(siblings)){
          return(.bt_R2_node_undecided(siblings))
        }
        for(i in seq_along(components)) components[[i]]$siblings <- siblings[[i]]
        names(components) <- paste0("component", seq_along(components))
        return(.bt_R2_node_law(components, choice = paste0(if(is.na(dep)) node else dep, ":indicator")))
      }
    }
  }
  conditional <- .bt_R2_conditional_law(prior, dep, node)
  if(!is.null(conditional)){
    return(conditional)
  }

  .bt_R2_node_undecided(if(.bt_prior_has_expression(prior)){
    "a node whose prior has expression parameters, so its law is not established"
  }else "a node whose prior does not establish its law", unsupported = TRUE)
}

# The law of the coefficient 'node' (its coordinate 'coordinate' for a
# factor term) of the regularized term prior 'prior', drawn independently of
# the other priors but 'dep' and the scales of its group: the conditional
# leaf (.bt_R2_conditional_law()) of the statement its emitter writes
# (.bt_regularized_jags()), a normal law of location zero and the precision
# expression of its global, local, variance and slab scales (ridge,
# horseshoe, group and slab variants), or a Laplace law of location zero and
# the rate expression of its scales (lasso), the scales being nodes of the
# model resolved in the compilation context. Undecided where the statement
# is not one of these.
.bt_R2_regularized_law <- function(prior, dep, coordinate, node){

  undecided <- .bt_R2_node_undecided("a node whose regularized prior does not establish its law", unsupported = TRUE)
  base <- if(is.null(node)) NULL else .bt_jags_parameter_base(node)
  if(is.null(base) || is.na(base) || (is.prior.factor(prior) && length(coordinate) != 1L)){
    return(undecided)
  }
  statements <- tryCatch(strsplit(.bt_regularized_jags(prior, base), "\n", fixed = TRUE)[[1L]],
                         error = function(e) NULL)
  target <- if(is.prior.factor(prior)) paste0(base, "[", coordinate, "]") else base
  line <- statements[startsWith(trimws(statements), paste0(target, " ~ "))]
  if(length(line) != 1L){
    return(undecided)
  }
  law <- tryCatch(.bt_R2_multiplier_parse(sub("^[^~]*~[[:space:]]*", "", trimws(line))), error = function(e) NULL)
  if(!is.call(law) || length(law) != 3L || !identical(law[[2L]], 0) ||
     !as.character(law[[1L]]) %in% c("dnorm", "ddexp")){
    return(undecided)
  }
  normal <- identical(as.character(law[[1L]]), "dnorm")
  scale <- stats::setNames(list(law[[3L]]), if(normal) "precision" else "rate")
  conditional <- list(family = "location_scale", standard = if(normal) "normal" else "laplace", df = Inf,
                      parameters = c(list(location = 0), scale), positive = names(scale),
                      truncation = c(-Inf, Inf), resolved = FALSE)
  owner <- if(length(dep) == 1L && !is.na(dep)) dep else node

  .bt_R2_leaf_law(.bt_R2_leaf(conditional = conditional, dep = owner, name = node))
}

# The laws of the components that JAGS draws besides each reached component
# 'reached' (.bt_random_effect_reached_components()) of the mixture or
# spike-and-slab prior 'prior' (of the node 'node' or its coordinate
# 'coordinate', drawn independently of the other priors but 'dep'): the
# emitter writes a mixture node as the sum of every component times its
# indicator, c_1 * (indicator == 1) + c_2 * (indicator == 2) + ..., with
# every component drawn on every iteration (also those of weight zero), and
# a spike-and-slab node as its slab variable times its 0/1 indicator
# (.bt_dnode_prior_mixture_emit()), so a component that is not selected
# makes the node NaN (Inf * 0) where its draw is not finite: per reached
# component, the laws of the other drawn components (of a mixture, every
# other component; of the spike of a spike-and-slab prior, the slab; of its
# slab, none), each one leaf or number (.bt_R2_siblings_charge()). Or why
# not established: a component whose law is not, and a publication-bias
# mixture, whose emitter writes other nodes.
.bt_R2_mixture_siblings <- function(prior, reached, dep, coordinate, node){

  if(inherits(prior, "prior.bias_mixture")){
    return("a node of a publication-bias mixture, whose components are other nodes")
  }
  base <- if(length(dep) == 1L && !is.na(dep)) dep else if(!is.null(node)) node else "mixture"
  law_of <- function(component, suffix){
    law <- .bt_R2_prior_node_law(component, paste0(base, ":", suffix), coordinate,
                                 if(!is.null(node)) paste0(node, "_", suffix))
    if(identical(law$kind, "law") && is.null(law$choice) && length(law$components) == 1L){
      return(law)
    }
    paste0("a node whose prior's component '", suffix, "', which JAGS draws on every iteration, has no ",
           "established law", if(identical(law$kind, "undecided")) paste0(" (", sub("^a node whose ", "", law$reason), ")"))
  }
  if(is.prior.spike_and_slab(prior)){
    state <- .get_spike_and_slab_inclusion_state(prior)
    kinds <- c(if(!identical(state, 1)) "null", if(!identical(state, 0)) "alternative")
    slab <- law_of(.get_spike_and_slab_variable(prior), "variable")
    if(is.character(slab)){
      return(slab)
    }
    return(lapply(kinds, function(kind) if(identical(kind, "null")) list(slab) else list()))
  }
  components <- unclass(prior)
  laws <- list()
  for(k in seq_along(components)){
    laws[[k]] <- law_of(components[[k]], paste0("component_", k))
    if(is.character(laws[[k]])){
      return(laws[[k]])
    }
  }
  indices <- .posterior_support_positive_prior_indices(prior)
  if(length(indices) != length(reached)){
    return("a node whose mixture components are not established")
  }

  lapply(indices, function(r) laws[-r])
}

# The range of the common gate (.bt_R2_gate()) that only a draw that is not
# finite leaves: the other components of a mixture node
# (.bt_R2_siblings_charge()) make it NaN only then.
.bt_R2_gate_finite <- list(lo = 0, hi = .Machine$double.xmax, zero = TRUE)

# An upper bound on the probability that one of the other drawn components
# 'siblings' of a mixture node (.bt_R2_mixture_siblings()) is not finite, so
# that the node is NaN: the sum of their common gates (.bt_R2_gate()) with
# the range .bt_R2_gate_finite, each resolved in the compilation context
# 'context' below the depth 'depth' (.bt_R2_resolve(); a sibling whose value
# is itself selected among components, the sum over them). Without a
# context (NULL), NA for a component of the nodes of the model or of a
# conditional law. Or why not established.
.bt_R2_siblings_charge <- function(siblings, context = NULL, depth = 0L){

  charge <- 0
  for(k in seq_along(siblings)){
    law <- siblings[[k]]
    if(is.null(context)){
      for(component in law$components){
        if(is.numeric(component$expr)){
          next
        }
        if(length(setdiff(all.vars(component$expr), names(component$leaves))) > 0L ||
           any(vapply(component$leaves, function(leaf) !is.null(leaf$conditional), logical(1)))){
          return(NA_real_)
        }
        charge <- charge + .bt_R2_gate(component$expr, component$leaves, root = .bt_R2_gate_finite)$mass
      }
    }else{
      name <- paste0(".bt_sibling_", depth, "_", k)
      context$given_laws[[name]] <- law
      resolved <- .bt_R2_resolve(as.name(name), context, depth + 1L)
      if(!is.null(resolved$undecided)){
        return(paste0("a node whose prior's component that JAGS draws on every iteration is an expression of '",
                      names(resolved$undecided)[[1L]], "', which is ", resolved$undecided[[1L]]))
      }
      # (a sibling selected among its own components: the sum over them)
      charge <- charge + sum(vapply(resolved$assignments, function(a){
        if(is.numeric(a$expr)) 0 else .bt_R2_gate(a$expr, a$leaves, root = .bt_R2_gate_finite)$mass
      }, numeric(1)))
    }
  }

  min(1, charge)
}

# The component 'component' of a node with the probability 'charge' that
# another drawn component makes it NaN (.bt_R2_siblings_charge()) added to
# the 'extra' of its first leaf, a number becoming a one-point leaf of the
# dependency 'dep'; NULL when it has neither.
.bt_R2_component_charged <- function(component, charge, dep){

  component$siblings <- NULL
  if(charge <= 0){
    return(component)
  }
  if(is.numeric(component$expr) && length(component$expr) == 1L){
    return(.bt_R2_component(as.name("x"), list(x = .bt_R2_leaf(points = component$expr, dep = dep, extra = charge))))
  }
  first <- intersect(all.vars(component$expr), names(component$leaves))
  if(length(first) == 0L){
    return(NULL)
  }
  component$leaves[[first[[1L]]]]$extra <- min(1, component$leaves[[first[[1L]]]]$extra + charge)

  component
}

# The law of the node 'node' whose continuous prior 'prior' has expression
# parameters (the node drawn independently of the other priors but 'dep' and
# its parameters' nodes): a conditional leaf (.bt_R2_leaf()) with the family
# that JAGS draws it from given the doubles of its parameters, written as the
# prior syntax writes them (.JAGS_prior.simple(), .JAGS_prior.vector()): a
# location-scale family (a normal, t or Cauchy prior by its location and its
# precision 1 / pow(scale, 2), the degrees of freedom a number or, for an
# untruncated law, an expression integrated over its law
# (.bt_R2_integrated_pieces()); a Laplace
# prior by its location and its rate 1/(scale)) on its natural range or any
# truncation; a lognormal prior by its location and the precision of its log
# scale; a gamma prior by its shape and rate (an exponential prior with shape
# 1), an inverse gamma prior by its shape and scale, a beta prior by its two
# shapes, the last four on their natural range. A coordinate of a
# multivariate normal prior has the normal law of its mean and the diagonal
# precision; a coordinate of a multivariate t or Cauchy prior, z / sqrt(s) +
# location with z normal and s ~ Gamma(df / 2, df / 2), the t law, with the
# rounding of its deterministic node ('ulps') and the underflow of s
# ('extra'), as JAGS's sampler of a t prior underflows
# (.bt_R2_t_sampler_underflow()). The parameters are resolved with the expression
# (.bt_R2_conditional_resolve()). A parameter that is a number not finite
# in double precision (a scale whose precision overflows) is undecided (not
# unsupported, .bt_R2_node_undecided()). NULL for any other prior, family or
# truncation.
.bt_R2_conditional_law <- function(prior, dep, node){

  owner <- if(length(dep) == 1L && !is.na(dep)) dep else node
  vector <- (is.prior.vector(prior) || is.prior.factor(prior)) && !is.prior.simple(prior)
  if(is.prior.mixture(prior) || is.prior.spike_and_slab(prior) || is.prior.point(prior) ||
     !.is_prior_expression(prior) || length(owner) != 1L || is.na(owner) ||
     !(is.prior.simple(prior) || (vector && isTRUE(prior$distribution %in% c("mnormal", "mt", "mcauchy"))))){
    return(NULL)
  }
  parameters <- tryCatch(.prior_expression_to_character(prior)$parameters, error = function(e) NULL)
  truncation <- if(vector) c(-Inf, Inf) else c(prior$truncation[["lower"]], prior$truncation[["upper"]])
  if(is.null(parameters) || !is.numeric(truncation) || length(truncation) != 2L || anyNA(truncation)){
    return(NULL)
  }
  # (a number, or the expression as JAGS reads it)
  nonfinite <- FALSE
  read <- function(value){
    if(is.numeric(value)){
      if(length(value) == 1L && is.finite(value)) return(value)
      nonfinite <<- TRUE
      return(NULL)
    }
    if(is.character(value) && length(value) == 1L) tryCatch(.bt_R2_multiplier_parse(value), error = function(e) NULL)
  }
  number <- function(value) is.numeric(value) && length(value) == 1L && is.finite(value)
  family <- prior$distribution
  # (a numeric scale whose precision is not a finite nonzero double is
  # refused by the prior syntax, .JAGS_parameter_to_precision())
  precision <- function(scale){
    value <- tryCatch(.JAGS_parameter_to_precision(scale, family), error = function(e) NULL)
    if(is.null(value) && is.numeric(scale)) nonfinite <<- TRUE
    read(value)
  }
  default <- vector || isTRUE(.is_prior_default_range(prior))
  location_scale <- function(standard, location, scale, df = Inf){
    list(family = "location_scale", standard = standard, df = df,
         parameters = c(list(location = read(location)), scale), positive = names(scale))
  }
  ulps <- 0L
  extra <- 0
  sampler <- NULL
  law <- switch(
    family,
    normal  = ,
    mnormal = location_scale("normal", parameters[["mean"]], list(precision = precision(parameters[["sd"]]))),
    t       = {
      df <- parameters[["df"]]
      if(number(df) && df > 0){
        # (the Gamma variable of JAGS's t sampler, .bt_R2_t_sampler_underflow())
        sampler <- list(df = df, charge = .bt_R2_t_sampler_underflow(df, !all(is.infinite(truncation))))
        extra <- sampler$charge
        location_scale("t", parameters[["location"]], list(precision = precision(parameters[["scale"]])), df)
      }else if(is.character(df) && length(df) == 1L && all(is.infinite(truncation))){
        # (degrees of freedom that are an expression, of an untruncated law:
        # integrated over their law, .bt_R2_conditional_integrated(); the
        # underflow of the sampler is charged by .bt_R2_conditional_resolve())
        sampler <- list(df = df, charge = 0)
        law <- location_scale("t", parameters[["location"]], list(precision = precision(parameters[["scale"]])), NA_real_)
        law$parameters$df <- read(df)
        law$positive <- c(law$positive, "df")
        law$integrated <- "df"
        law
      }
    },
    mt      = ,
    mcauchy = {
      df <- if(identical(family, "mcauchy")) 1 else parameters[["df"]]
      if(number(df) && df > 0){
        ulps <- 3L
        sampler <- list(df = df, charge = .bt_R2_t_sampler_underflow(df))
        extra <- sampler$charge
        location_scale("t", parameters[["location"]], list(precision = precision(parameters[["scale"]])), df)
      }
    },
    laplace = {
      scale <- parameters[["scale"]]
      rate <- if(is.numeric(scale)){
        if(number(scale) && scale > 0) 1 / scale
      }else if(is.character(scale) && length(scale) == 1L) read(paste0("1/(", scale, ")"))
      location_scale("laplace", parameters[["location"]], list(rate = rate))
    },
    lognormal = if(default){
      list(family = "lognormal", standard = "normal", df = Inf, positive = "precision",
           parameters = list(location = read(parameters[["meanlog"]]), precision = precision(parameters[["sdlog"]])))
    },
    gamma    = ,
    exp      = if(default){
      list(family = "gamma", positive = c("shape", "rate"),
           parameters = list(shape = if(identical(family, "exp")) 1 else read(parameters[["shape"]]),
                             rate = read(parameters[["rate"]])))
    },
    invgamma = if(default){
      list(family = "invgamma", positive = c("shape", "scale"),
           parameters = list(shape = read(parameters[["shape"]]), scale = read(parameters[["scale"]])))
    },
    beta     = if(default){
      list(family = "beta", positive = c("alpha", "beta"),
           parameters = list(alpha = read(parameters[["alpha"]]), beta = read(parameters[["beta"]])))
    },
    NULL
  )
  if(!is.null(law) && nonfinite && any(vapply(law$parameters, is.null, logical(1)))){
    return(.bt_R2_node_undecided("a node whose prior's parameters are not finite doubles"))
  }
  if(is.null(law) || any(vapply(law$parameters, is.null, logical(1)))){
    return(NULL)
  }
  law$truncation <- truncation
  law$resolved <- FALSE

  .bt_R2_leaf_law(.bt_R2_leaf(conditional = law, dep = owner, name = node, ulps = ulps, extra = extra,
                              sampler = sampler))
}

# The conditional leaf 'leaf' (.bt_R2_conditional_law()) with its parameters
# resolved in the compilation context 'context' (.bt_R2_resolve(), together,
# so that a node shared by several parameters is one leaf in each joint
# branch of the indicators of their nodes, below the depth 'depth'): per
# branch the parameters and their boxes ('rows',
# .bt_R2_conditional_rows()), their dependencies ('param_deps'); the common
# gate of each parameter's emitted expression (.bt_R2_gate(), with the range
# .bt_R2_gate_positive or .bt_R2_gate_inner), the largest over the branches,
# is charged to the leaf's 'extra', so that every bound of the leaf counts
# the bad arithmetic of its parameters; a location-scale law adds the
# absolute error of its draw at the largest location of its rows to the
# leaf's 'offset' (.bt_R2_location_offset()). Or why its law is not established: a
# parameter whose law is not, a positive parameter that is not established
# to be positive with probability one, parameters that are not finite
# (positive) doubles on any box of their nodes, or a truncation whose
# retained mass can vanish on every box of tail at most .bt_R2_tau.
.bt_R2_conditional_resolve <- function(leaf, context, depth){

  law <- leaf$conditional
  text <- function(expr) gsub("`", "", paste(deparse(expr), collapse = " "), fixed = TRUE)
  written <- vapply(Filter(Negate(is.numeric), law$parameters), text, character(1))
  # (each parameter alone, for the reason of a law that is not established)
  for(value in Filter(Negate(is.numeric), law$parameters)){
    nested <- .bt_R2_resolve(value, context, depth + 1L)
    if(!is.null(nested$undecided)){
      return(paste0("a node whose prior's parameter '", text(value), "' is an expression of ",
                    paste0("'", names(nested$undecided), "', which is ", nested$undecided, collapse = ", and of ")))
    }
  }
  names <- names(law$parameters)
  joined <- Reduce(function(a, b) call("+", a, b), lapply(law$parameters, function(value) call("(", value)))
  resolved <- .bt_R2_resolve(joined, context, depth + 1L)
  if(!is.null(resolved$undecided)){
    return(paste0("a node whose prior's parameters are expressions of ",
                  paste0("'", names(resolved$undecided), "', which is ", resolved$undecided, collapse = ", and of ")))
  }
  split <- function(e, k) if(k == 1L) list(e[[2L]]) else c(split(e[[2L]], k - 1L), list(e[[3L]][[2L]]))
  invalid <- "a node whose prior's parameters are not established to be valid"
  branches <- list()
  deps <- character()
  charge <- 0
  location <- 0
  sampler_charge <- 0
  near_zero <- 0
  for(assignment in resolved$assignments){
    parameters <- lapply(split(assignment$expr, length(names)), function(e){
      list(expr = e, leaves = assignment$leaves[.bt_R2_expression_leaves(e, assignment$leaves)])
    })
    names(parameters) <- names
    states <- lapply(parameters, function(parameter) .bt_R2_real_state(parameter$expr, parameter$leaves))
    if(!all(vapply(states, function(state) isTRUE(state$known), logical(1))) ||
       !all(vapply(states[law$positive], function(state) isFALSE(state$zero) && state$iv$lo >= 0, logical(1)))){
      return(invalid)
    }
    deps <- Reduce(function(x, state) if(anyNA(x) || anyNA(state$deps)) NA_character_ else union(x, state$deps),
                   states, deps)
    rows <- .bt_R2_conditional_rows(law, parameters)
    if(length(law$integrated) > 0L){
      # (the pieces of the law of the degrees of freedom, carried by each row,
      # and the underflow of the sampler integrated over them)
      pieces <- .bt_R2_integrated_pieces(parameters[[law$integrated]])
      if(is.null(pieces)){
        return(paste0("a node whose prior's degrees of freedom ('", written[[law$integrated]], "') are not ",
                      "finite positive doubles on any box of their nodes"))
      }
      rows <- lapply(rows, function(row) c(row, list(integrated = pieces)))
      sampler_charge <- max(sampler_charge, .bt_R2_integrated_bound(pieces, function(df){
        .bt_R2_t_sampler_underflow(df)
      }))
      near_zero <- max(near_zero, .bt_R2_integrated_below(pieces, 0.1))
    }
    if(length(rows) == 0L){
      return(paste0("a node whose prior's parameters (", paste0("'", written, "'", collapse = ", "), ") are not ",
                    "finite", if(length(law$positive) > 0L) " positive", " doubles on any box of their nodes"))
    }
    if(identical(law$family, "location_scale") && !all(is.infinite(law$truncation)) &&
       !any(vapply(rows, function(row){
         row$tail <= .bt_R2_tau && .bt_R2_retained_log_mass(
           law$truncation[[1L]], law$truncation[[2L]], row$ranges$location, .bt_R2_conditional_scales(row$ranges),
           law$standard, law$df) > -Inf
       }, logical(1)))){
      return(paste0("a node whose truncated prior can retain no representable mass on [",
                    format(law$truncation[[1L]]), ", ", format(law$truncation[[2L]]), "] for the values of its ",
                    "parameters (", paste0("'", written, "'", collapse = ", "), ")"))
    }
    charge <- max(charge, sum(vapply(names, function(name){
      .bt_R2_gate(parameters[[name]]$expr, parameters[[name]]$leaves,
                  if(name %in% law$positive) .bt_R2_gate_positive else .bt_R2_gate_inner)$mass
    }, numeric(1))))
    if(identical(law$family, "location_scale") && !identical(law$parameters$location, 0)){
      location <- max(location, vapply(rows, function(row) max(abs(row$ranges$location)), numeric(1)))
    }
    branches[[length(branches) + 1L]] <- list(parameters = parameters, rows = rows)
  }
  law$branches <- branches
  law$param_deps <- deps
  law$resolved <- TRUE
  leaf$conditional <- law
  leaf$extra <- min(1, leaf$extra + charge)
  if(length(law$integrated) > 0L){
    # (the underflow of JAGS's t sampler at the degrees of freedom of the
    # draw, the largest over the branches, .bt_R2_integrated_bound())
    leaf$sampler <- list(df = leaf$sampler$df, charge = sampler_charge, near_zero = near_zero)
    leaf$extra <- min(1, leaf$extra + sampler_charge)
  }
  # (the absolute error of the draw at the largest location of its rows; a
  # literal zero location has none)
  if(location > 0){
    leaf$offset <- leaf$offset + .bt_R2_location_offset(location)
  }
  # (a truncated Laplace law: the distance of its draw over the hull of the
  # parameters of its rows, .bt_R2_laplace_quantum(); a search given one row
  # takes that row's, .bt_R2_guard_bnb())
  if(identical(law$family, "location_scale") && identical(law$standard, "laplace") && !all(is.infinite(law$truncation))){
    rows <- unlist(lapply(branches, `[[`, "rows"), recursive = FALSE)
    leaf$quantum <- list(location = range(unlist(lapply(rows, function(row) row$ranges$location))),
                         scales = range(unlist(lapply(rows, function(row) .bt_R2_conditional_scales(row$ranges)))),
                         lower = law$truncation[[1L]])
  }

  leaf
}

# The law of a generated node from its coordinate law 'law'
# (.bt_node_coordinate_law()) of the owner 'owner': its components (the
# exact law that its emitter writes), or else its finite support, or else
# an opaque leaf that keeps whether it can be zero and is continuous (its
# role established, its doubles not).
.bt_R2_generated_node_law <- function(law, owner, node){

  if(!is.null(law$components)){
    return(.bt_R2_node_law(law$components, law$choice))
  }
  support <- law$support
  if(!is.null(support) && identical(support$type, "points") && length(support$points) > 0L &&
     all(is.finite(support$points))){
    return(.bt_R2_leaf_law(.bt_R2_leaf(points = support$points, dep = owner, name = node)))
  }
  if(isTRUE(law$zero) || (isFALSE(law$zero) && isTRUE(law$continuous))){
    bounds <- if(is.null(support)) c(-Inf, Inf) else support$bounds
    return(.bt_R2_leaf_law(.bt_R2_leaf(opaque = list(zero = law$zero, bounds = bounds, continuous = law$continuous),
                                       dep = owner, name = node)))
  }

  .bt_R2_node_undecided("a generated node whose law is not established")
}

# The law of the node 'node' of a multiplier in the compilation context
# 'context': a law given by the caller ('given_laws'), of the declared prior
# of the fit that owns it or of the node that prior generates
# (.bt_prior_node_owner(): the declared prior, the laws of generated nodes
# by their components, the Gamma variables of a Dirichlet prior, the 0/1
# indicator of a spike-and-slab prior and the indices of a mixture), or the
# observed number of the model data (an element of a datum by its index:
# with k = c(NA, 1), 'k[2]' is the constant 1 and 'k[1]' a parameter);
# undecided otherwise, with why.
.bt_R2_multiplier_node_law <- function(node, context){

  if(!is.null(context$given_laws[[node]])){
    return(context$given_laws[[node]])
  }
  owner <- .bt_prior_node_owner(node, context$prior_list)
  if(!is.null(owner)){
    dep <- .bt_R2_multiplier_entry_deps(owner$owner, context$prior_list[[owner$owner]])
    points <- function(values) .bt_R2_leaf_law(.bt_R2_leaf(points = values, dep = dep, name = node))
    return(switch(
      owner$kind,
      prior = .bt_R2_prior_node_law(owner$prior, dep, owner$coordinate, node),
      law = .bt_R2_generated_node_law(owner$law, if(is.na(dep)) owner$owner else dep, node),
      positive = {
        declared <- context$prior_list[[owner$owner]]
        alpha <- if(is.prior(declared) && identical(declared$distribution, "dirichlet")) declared$parameters[["alpha"]]
        if(is.numeric(alpha) && length(owner$coordinate) == 1L && owner$coordinate <= length(alpha) &&
           is.finite(alpha[[owner$coordinate]]) && alpha[[owner$coordinate]] > 0){
          .bt_R2_leaf_law(.bt_R2_leaf(prior("gamma", list(alpha[[owner$coordinate]], 1)), dep = dep, name = node))
        }else{
          .bt_R2_leaf_law(.bt_R2_leaf(opaque = list(zero = FALSE, bounds = c(0, Inf), continuous = TRUE),
                                      dep = dep, name = node))
        }
      },
      spike_indicator = {
        state <- .get_spike_and_slab_inclusion_state(owner$prior)
        points(c(if(!identical(state, 1)) 0, if(!identical(state, 0)) 1))
      },
      mixture_indicator = points(.posterior_support_positive_prior_indices(owner$prior)),
      .bt_R2_node_undecided("a generated node whose law is not established")
    ))
  }
  if(is.null(context$data)){
    return(.bt_R2_node_undecided(paste0("not declared by this formula, and JAGS_formula() alone does not know the ",
                                        "model data and priors of the fit")))
  }
  base <- .bt_jags_parameter_base(node)
  if(!base %in% names(context$data)){
    return(.bt_R2_node_undecided("neither a parameter with a declared prior nor model data"))
  }
  value <- .bt_jags_data_element(context$data[[base]], .bt_jags_node_index(node))
  if(is.null(value)){
    return(.bt_R2_node_undecided("model data that is not one observed number"))
  }

  .bt_R2_node_law(list(.bt_R2_component(value)))
}

# The resolution of the parsed expression 'expr' in the compilation context
# 'context': list(assignments = <one per joint branch of the indicators that
# select among the components of its nodes, each list(expr = <numbers, leaf
# symbols and operations>, leaves = )>, undecided = <the nodes whose law is
# not established, with why>). The symbols 'fixed' (named leaves) are leaves
# already; the nodes of the expression of a component (the scale of a
# precision diagonal) are resolved in turn, to a bounded depth.
.bt_R2_resolve <- function(expr, context, depth = 0L, fixed = list()){

  laws <- list()
  undecided <- character()
  node_text <- function(e) gsub("[[:space:]]", "", paste(deparse(e), collapse = ""))
  placeholder <- function(i) paste0(".bt_node_", depth, "_", i)
  collect <- function(e){
    if(is.numeric(e)){
      if(length(e) != 1L || !is.finite(e)){
        undecided[["a number"]] <<- "a number that JAGS does not read as one finite number"
      }
      return(e)
    }
    if(is.symbol(e) && as.character(e) %in% names(fixed)){
      return(e)
    }
    if(is.symbol(e) || (is.call(e) && identical(e[[1L]], as.name("[")))){
      node <- node_text(e)
      if(is.null(laws[[node]])){
        law <- if(depth > 4L) .bt_R2_node_undecided("a node whose law is not established") else
          .bt_R2_multiplier_node_law(node, context)
        laws[[node]] <<- law
        if(identical(law$kind, "undecided")) undecided[[node]] <<- law$reason
      }
      return(as.name(placeholder(match(node, names(laws)))))
    }
    if(!is.call(e) || is.null(.bt_R2_operation(e))){
      operation <- if(is.call(e) && is.symbol(e[[1L]])) as.character(e[[1L]]) else node_text(e)
      undecided[[operation]] <<- "an operation that the dilution does not establish"
      return(e)
    }
    for(i in seq_along(e)[-1L]) e[[i]] <- collect(e[[i]])
    e
  }
  template <- collect(expr)
  if(length(undecided) > 0L){
    return(list(assignments = NULL, undecided = undecided))
  }
  # (the branches of each indicator, and every joint branch)
  choices <- list()
  for(law in laws){
    if(!is.null(law$choice)) choices[[law$choice]] <- union(choices[[law$choice]], names(law$components))
  }
  joint <- if(length(choices) == 0L) list(character()) else {
    grid <- expand.grid(choices, stringsAsFactors = FALSE)
    lapply(seq_len(nrow(grid)), function(i) unlist(grid[i, , drop = FALSE]))
  }
  if(length(joint) > 64L){
    return(list(assignments = NULL, undecided = stats::setNames(
      "an expression of nodes whose laws have too many joint branches to establish", node_text(expr))))
  }
  counter <- 0L
  assignments <- list()
  for(branch in joint){
    leaves <- fixed
    nodes <- list()
    failed <- character()
    for(i in seq_along(laws)){
      law <- laws[[i]]
      component <- if(is.null(law$choice)) law$components[[1L]] else law$components[[branch[[law$choice]]]]
      if(is.null(component)){
        failed[[names(laws)[[i]]]] <- "a node whose law is not established in every branch of its indicator"
        next
      }
      # (the other components that JAGS draws, .bt_R2_mixture_siblings())
      siblings <- component$siblings
      component$siblings <- NULL
      if(length(setdiff(all.vars(component$expr), names(component$leaves))) > 0L){
        nested <- .bt_R2_resolve(component$expr, context, depth + 1L, fixed = component$leaves)
        if(!is.null(nested$undecided) || length(nested$assignments) != 1L){
          failed[[names(laws)[[i]]]] <- if(!is.null(nested$undecided)) nested$undecided[[1L]] else
            "a generated node whose law has several branches inside its expression"
          next
        }
        component <- nested$assignments[[1L]]
      }
      # (the parameters of a conditional law are resolved in turn)
      for(name in names(component$leaves)){
        leaf <- component$leaves[[name]]
        if(!is.null(leaf$conditional) && !isTRUE(leaf$conditional$resolved)){
          leaf <- if(depth > 4L) "a node whose law is not established" else
            .bt_R2_conditional_resolve(leaf, context, depth)
          if(is.character(leaf)){
            failed[[names(laws)[[i]]]] <- leaf
            break
          }
          component$leaves[[name]] <- leaf
        }
      }
      if(names(laws)[[i]] %in% names(failed)){
        next
      }
      if(length(siblings) > 0L){
        charge <- .bt_R2_siblings_charge(siblings, context, depth)
        component <- if(is.character(charge)) NULL else
          .bt_R2_component_charged(component, charge, paste0(names(laws)[[i]], ":siblings"))
        if(is.null(component)){
          failed[[names(laws)[[i]]]] <- if(is.character(charge)) charge else
            "a node whose mixture component is not established"
          next
        }
      }
      # (the leaves of each component get names of their own, and a label in
      # messages: the node itself, or the variable of the node it is part of)
      renames <- list()
      for(name in names(component$leaves)){
        counter <- counter + 1L
        fresh <- paste0(".bt_leaf_", depth, "_", counter)
        renames[[name]] <- as.name(fresh)
        leaf <- component$leaves[[name]]
        if(is.null(leaf$name)){
          leaf$name <- if(identical(component$expr, as.name(name))) names(laws)[[i]] else
            paste0(name, " of ", names(laws)[[i]])
        }
        leaves[[fresh]] <- leaf
      }
      nodes[[placeholder(i)]] <- if(length(renames) > 0L) do.call(substitute, list(component$expr, renames)) else
        component$expr
    }
    if(length(failed) > 0L){
      return(list(assignments = NULL, undecided = failed))
    }
    assignments[[length(assignments) + 1L]] <- list(expr = do.call(substitute, list(template, nodes)),
                                                    leaves = leaves)
  }

  list(assignments = assignments, undecided = NULL)
}

# ---------------------------------------------------------------------------
# The real law of a multiplier.

# The law of the character multiplier 'multiplier' of a formula term in the
# compilation context 'context' (.bt_R2_dilution_multiplier_context()), which
# decides the role of the term (.bt_R2_dilution_prior_role()):
# list(law = "zero" (the constant 0), "constant" (a nonzero constant, with its
# 'value'), "uncertain" (nonzero with probability one and not constant),
# "nonzero" (nonzero with probability one, whether constant not established),
# "owner" (zero with positive probability), "undecided" (with its 'reason')
# or "legacy", deps = <the declared priors an uncertain or nonzero
# multiplier depends on>), in the real-valued model (the header of this
# file): the laws of its nodes (.bt_R2_multiplier_node_law()), joined over
# the branches of the indicators that select among their components (zero
# when it is zero in some branch, varying when it varies in some branch or
# takes two constants). Undecided: a node that is neither declared nor data,
# an element of the data that is not one observed number, a node whose
# prior does not establish its law, an expression whose law is not
# established (as "max(0, sigma - 1)" or "s - s"), a constant whose value
# may be zero, and in JAGS_formula() alone, which knows neither the model
# data nor the priors of the fit, a node that its formula does not declare.
# A rebuild of a fitted design replays the laws its dilution tables recorded
# ('stored'); a rebuild of a design saved before they were recorded keeps the
# role of the earlier versions ("legacy").
.bt_R2_dilution_multiplier_law <- function(multiplier, context){

  if(isTRUE(context$legacy)){
    return(list(law = "legacy"))
  }
  if(!is.null(context$stored)){
    stored <- context$stored[[multiplier]]
    return(if(!is.null(stored)) stored else list(law = "undecided", reason = "not a multiplier of the fitted model"))
  }
  node <- !.bt_formula_multiplier_is_expression(multiplier)
  expr <- tryCatch(.bt_R2_multiplier_parse(multiplier), error = function(e) NULL)
  if(is.null(expr)){
    return(list(law = "undecided", reason = "an expression that the dilution cannot read"))
  }
  resolved <- .bt_R2_resolve(expr, context)
  if(!is.null(resolved$undecided)){
    return(list(law = "undecided", reason = if(node) resolved$undecided[[1L]] else paste0(
      "an expression of ", paste0("'", names(resolved$undecided), "', which is ", resolved$undecided,
                                  collapse = ", and of "))))
  }
  states <- lapply(resolved$assignments, function(a) .bt_R2_real_state(a$expr, a$leaves))
  unknown <- list(law = "undecided", reason = if(node){
    "a node whose law does not establish whether it can be zero"
  }else "an expression whose value the laws of its nodes do not establish to be nonzero or to be zero")
  if(!all(vapply(states, `[[`, logical(1), "known"))){
    return(unknown)
  }
  zero <- vapply(states, function(s) as.logical(s$zero), logical(1))
  constant <- vapply(states, function(s) as.logical(s$constant), logical(1))
  deps <- Reduce(function(x, s) if(anyNA(x) || anyNA(s$deps)) NA_character_ else union(x, s$deps), states,
                 character())
  if(all(constant %in% TRUE)){
    values <- vapply(states, `[[`, numeric(1), "value")
    if(all(zero %in% TRUE)){
      return(list(law = "zero", value = 0))
    }
    if(anyNA(zero)){
      return(list(law = "undecided", reason = paste0(
        "a constant whose value in the double-precision arithmetic of the model is not established to be ",
        "nonzero or to be zero")))
    }
    if(all(zero %in% FALSE) && length(unique(values)) == 1L){
      return(list(law = "constant", value = values[[1L]]))
    }
  }
  if(any(zero %in% TRUE)){
    return(list(law = "owner"))
  }
  if(all(zero %in% FALSE)){
    values <- unlist(lapply(states[constant %in% TRUE], `[[`, "value"))
    varies <- any(constant %in% FALSE) || length(unique(values)) > 1L
    if(!varies && anyNA(constant)){
      # (operands that share a node, as in s * s: disjoint enclosures of
      # boxes of positive probability establish that the value varies)
      varies <- any(vapply(resolved$assignments, function(a) .bt_R2_guard_varies(a$expr, a$leaves), logical(1)))
    }
    return(list(law = if(varies) "uncertain" else "nonzero", deps = deps))
  }

  unknown
}

# Whether the components 'components' of a generated coordinate (each with
# its leaves, .bt_R2_component()) can be exactly zero in double precision:
# TRUE when one is zero with positive probability in the reals, FALSE when
# for each the probability that its double is zero, subnormal or not finite
# is at most .bt_R2_tau (the common gate, .bt_R2_gate(), with the other
# components that JAGS draws of a mixture node charged,
# .bt_R2_siblings_charge()), NA otherwise (also for a component of nodes of
# the model or a conditional law, which need the compilation context).
.bt_R2_components_zero <- function(components){

  if(is.null(components) || length(components) == 0L){
    return(NA)
  }
  flags <- vapply(components, function(component){
    # (the other components that JAGS draws, .bt_R2_mixture_siblings())
    if(length(component$siblings) > 0L){
      charge <- .bt_R2_siblings_charge(component$siblings)
      if(!is.numeric(charge) || is.na(charge)){
        return(NA)
      }
      component <- .bt_R2_component_charged(component, charge, "siblings")
      if(is.null(component)){
        return(NA)
      }
    }
    if(length(setdiff(all.vars(component$expr), names(component$leaves))) > 0L ||
       any(vapply(component$leaves, function(leaf) !is.null(leaf$conditional), logical(1)))){
      return(NA)
    }
    state <- .bt_R2_real_state(component$expr, component$leaves)
    if(!isTRUE(state$known)){
      return(NA)
    }
    if(isTRUE(state$zero)){
      return(TRUE)
    }
    if(!isFALSE(state$zero)){
      return(NA)
    }
    mass <- .bt_R2_gate(component$expr, component$leaves)$mass
    if(mass <= .bt_R2_tau) FALSE else NA
  }, logical(1))

  if(any(flags %in% TRUE)) TRUE else if(anyNA(flags)) NA else FALSE
}

# ---------------------------------------------------------------------------
# The common gate.
#
# Every acceptance of the doubles of an emitted expression is the decision of
# .bt_R2_gate(), whatever rule bounds the value of the expression: the
# coefficient of a term whose role counts (.bt_R2_dilution_coefficient_guard(),
# with the range .bt_R2_gate_root), a generated coordinate that is nonzero
# (.bt_R2_components_zero(): also the zero flags of the Gamma coordinates,
# allocations, total and slab variable of an R-squared budget,
# .bt_R2_core_allocation_laws() and .bt_R2_core_slab_zero() in
# R/priors-R2-gates.R) and the parameters of a conditional law
# (.bt_R2_conditional_resolve(), with .bt_R2_gate_inner or
# .bt_R2_gate_positive; charged to the law's leaf). The gate bounds the
# probability that a node of the emitted tree leaves its range: the
# expression itself, each operation inside it as JAGS evaluates it, each
# leaf and each number (.bt_R2_gate_nodes(); every node but the expression
# has the range .bt_R2_gate_inner), or that a leaf departs from its law (the
# 'extra' of the leaves, among them the bad arithmetic of the parameters of a
# conditional leaf). When some node leaves its range, one whose nodes below
# all keep theirs does, so the probability is at most the sum of the
# 'extra' and, over the nodes v, of a bound on the probability that v leaves
# its range while every node below it keeps its own
# (.bt_R2_guard_value(), whose tiers may take the nodes below to be inside
# their ranges); the sum is 'extra' alone when the in-place check of every
# node on the whole support passes (.bt_R2_gate_box()). An acceptance needs
# the gate's bound at most .bt_R2_tau.

# Whether the enclosure 'iv' of a node leaves the range 'range'
# (.bt_R2_gate_root): list(bad, surely = <the whole enclosure is outside>).
# Its magnitude must be at least range$lo (unless 0) and at most range$hi,
# an exact zero being inside when range$zero.
.bt_R2_range_bad <- function(iv, range){

  if(isTRUE(iv$nan)){
    return(list(bad = TRUE, surely = FALSE))
  }
  if(range$zero && .bt_iv_is_zero(iv)){
    return(list(bad = FALSE, surely = FALSE))
  }
  low <- range$lo > 0 && iv$lo < range$lo && iv$hi > -range$lo
  high <- iv$hi > range$hi || iv$lo < -range$hi
  surely <- (low && abs(iv$lo) < range$lo && abs(iv$hi) < range$lo) || iv$lo > range$hi || iv$hi < -range$hi

  list(bad = low || high, surely = surely)
}

# The in-place check of the emitted expression 'expr' on the box 'box' of its
# leaves 'leaves': list(pass = <every node below the expression is inside
# .bt_R2_gate_inner (.bt_R2_evaluate()) and the expression inside the range
# 'root'>, iv = <its enclosure>).
.bt_R2_gate_box <- function(expr, box, leaves, root){

  evaluated <- .bt_R2_evaluate(expr, box, leaves)

  list(pass = !evaluated$bad && !.bt_R2_range_bad(evaluated$iv, root)$bad, iv = evaluated$iv)
}

# The nodes of the emitted expression 'expr': the expression and each
# distinct operation, leaf and number inside it, list(expr, root = <the
# expression itself>). Parentheses and a sign are no nodes: they keep the
# magnitude of their operand.
.bt_R2_gate_nodes <- function(expr){

  nodes <- list()
  keys <- character()
  walk <- function(e, root){
    while(is.call(e) && (identical(e[[1L]], as.name("(")) ||
                         (length(e) == 2L && isTRUE(as.character(e[[1L]]) %in% c("+", "-"))))){
      e <- e[[2L]]
    }
    key <- paste(deparse(e), collapse = " ")
    if(key %in% keys){
      return(invisible())
    }
    keys <<- c(keys, key)
    nodes[[length(nodes) + 1L]] <<- list(expr = e, root = root)
    if(is.call(e)){
      for(operand in as.list(e)[-1L]) walk(operand, FALSE)
    }
  }
  walk(expr, TRUE)

  nodes
}

# The common gate of the emitted expression 'expr' of the leaves 'leaves'
# with the range 'root' of its value (the header of this section):
# list(mass = <an upper bound on the probability that a node leaves its range
# or a leaf departs from its law>, factor = <the factor whose bound is the
# largest, for messages>).
.bt_R2_gate <- function(expr, leaves, root = .bt_R2_gate_root){

  leaves <- leaves[.bt_R2_expression_leaves(expr, leaves)]
  extra <- sum(vapply(leaves, `[[`, numeric(1), "extra"))
  if(.bt_R2_gate_box(expr, .bt_R2_support_box(leaves), leaves, root)$pass){
    return(list(mass = min(1, extra), factor = expr))
  }
  nodes <- .bt_R2_gate_nodes(expr)
  budget <- .bt_R2_tau / (2 * length(nodes))
  total <- extra
  worst <- list(mass = -1, factor = expr)
  for(node in nodes){
    value <- .bt_R2_guard_value(node$expr, leaves, if(node$root) root else .bt_R2_gate_inner, budget)
    total <- total + value$mass
    if(value$mass > worst$mass){
      worst <- value
    }
    if(total >= 1){
      break
    }
  }

  list(mass = min(1, total), factor = worst$factor)
}

# ---------------------------------------------------------------------------
# Bounds on the value of a node (tiers a to d of the header of this file),
# each an upper bound on the probability that the double of the node leaves
# a range while the nodes below it keep theirs (.bt_R2_gate()).

# The top-level factors of the resolved expression 'expr': list(numerators,
# denominators) of the operands of its outermost products and quotients
# (through parentheses and a unary sign).
.bt_R2_guard_factors <- function(expr){

  numerators <- list()
  denominators <- list()
  split <- function(e, inverted){
    operation <- .bt_R2_operation(e)
    if(identical(operation, "(") || (isTRUE(operation %in% c("+", "-")) && length(e) == 2L)){
      return(split(e[[2L]], inverted))
    }
    if(identical(operation, "*") || identical(operation, "/")){
      split(e[[2L]], inverted)
      split(e[[3L]], if(identical(operation, "/")) !inverted else inverted)
      return(invisible())
    }
    if(inverted) denominators[[length(denominators) + 1L]] <<- e else numerators[[length(numerators) + 1L]] <<- e
  }
  split(expr, FALSE)

  list(numerators = numerators, denominators = denominators)
}

# Whether the value of the expression 'expr' leaves the range 'range' on the
# box 'box' of its leaves 'leaves' (.bt_R2_range_bad() of its enclosure,
# which holds its double whatever the nodes below it): list(bad, surely).
.bt_R2_guard_check <- function(expr, box, leaves, range){

  evaluated <- .bt_R2_evaluate(expr, box, leaves)
  result <- .bt_R2_range_bad(evaluated$iv, range)
  if(isTRUE(evaluated$iv$nan)){
    result$surely <- evaluated$constant
  }

  result
}

# An upper bound on the probability that the value of the expression 'expr'
# of the single leaf 'leaf' (named 'name') leaves the range 'range', by
# branch and bound over the support of the leaf (tier c of the header of
# this file): the box of largest probability is checked next
# (.bt_R2_guard_check()); a bad box is split unless it is surely bad,
# negligible (at most 'budget' / 1e4) or cannot be split, and then counts
# with its probability. The search stops once the count exceeds 'budget',
# once the count and the unchecked boxes together are at most 'budget', or
# after 'max_boxes' checks (the unchecked boxes counted). A conditional leaf
# is searched given the parameter box of each row of each branch of its
# parameters ('row': the probabilities given those parameters, its exclusion
# mass added): the largest over the branches of the smallest over their rows.
# The boxes of a location-scale conditional law whose location can be
# nonzero are boxes of the double of its draw (location + scale * z, within
# .bt_R2_location_band() of the draw y): they cover the support moved out by
# that band at its finite ends (a draw at a truncation bound can have its
# double beyond it), each is checked on an enclosure that keeps only the
# units in the last place of the draw, and its probability P(double in
# [x1, x2]) is at most P(y in [x1 - w1, x2 + w2]) with the bands of the
# piece's largest location (.bt_R2_conditional_mass() with 'band'), or at
# most P(y in [x1, x2]) plus the probabilities of the bands at its ends
# (.bt_R2_location_edge(), in which a draw outside the box has its double
# inside), the smaller.
.bt_R2_guard_bnb <- function(expr, name, leaf, range, budget, max_boxes = 1500L, row = NULL){

  leaves <- stats::setNames(list(leaf), name)
  check <- function(box) .bt_R2_guard_check(expr, stats::setNames(list(box), name), leaves, range)
  if(!is.null(leaf$points)){
    bad <- vapply(unique(leaf$points), function(point) check(c(point, point))$bad, logical(1))
    return(if(any(bad)) 1 else 0)
  }
  if(!is.null(leaf$conditional) && is.null(row)){
    worst <- 0
    for(branch in leaf$conditional$branches){
      best <- 1
      for(row in Filter(function(row) row$tail <= budget, branch$rows)){
        best <- min(best, row$tail + .bt_R2_guard_bnb(expr, name, leaf, range, budget - row$tail, max_boxes, row = row))
        if(best <= budget / 4) break
      }
      worst <- max(worst, best)
      if(worst > budget) break
    }
    return(worst)
  }
  mass_of <- function(box) min(1, .bt_R2_law_mass(leaf, box[[1L]], box[[2L]], row))
  banded <- FALSE
  if(!is.null(row) && !is.null(leaf$quantum)){
    # (a truncated Laplace law given the row: the distance of its draw at the
    # row's parameters)
    leaf$quantum <- list(location = row$ranges$location, scales = .bt_R2_conditional_scales(row$ranges),
                         lower = leaf$quantum$lower)
    leaves <- stats::setNames(list(leaf), name)
  }
  if(!is.null(row) && ((length(leaf$offset) == 1L && leaf$offset > 0) || !is.null(leaf$quantum))){
    # (a location-scale conditional law whose location can be nonzero, or a
    # truncated Laplace law: the boxes of the double of its draw, over its
    # support moved out by the band and the reach of the sampler at each
    # finite end; the enclosure of a draw in a box would otherwise add the
    # offset of the largest location and the reach at the corners of the
    # row's location and scale ranges taken apart, .bt_R2_leaf_iv())
    law <- leaf$conditional
    truncation <- law$truncation
    if(is.finite(truncation[[1L]])){
      truncation[[1L]] <- .bt_R2_draw_reach(law, row$ranges, truncation[[1L]], FALSE)
    }
    if(is.finite(truncation[[2L]])){
      truncation[[2L]] <- .bt_R2_draw_reach(law, row$ranges, truncation[[2L]], TRUE)
    }
    leaf$offset <- 0
    leaf$quantum <- NULL
    leaf$conditional$truncation <- truncation
    leaves <- stats::setNames(list(leaf), name)
    known <- new.env(parent = emptyenv())
    mass_of <- function(box){
      key <- sprintf("%a %a", box[[1L]], box[[2L]])
      if(is.null(known[[key]])){
        known[[key]] <- min(1, .bt_R2_conditional_mass(law, row, box[[1L]], box[[2L]], band = TRUE),
                            .bt_R2_conditional_mass(law, row, box[[1L]], box[[2L]]) +
                              .bt_R2_location_edge(law, row, box[[1L]]) + .bt_R2_location_edge(law, row, box[[2L]]))
      }
      known[[key]]
    }
    banded <- TRUE
  }
  support <- .bt_R2_leaf_support(leaf)
  boxes <- list(support)
  masses <- mass_of(support)
  bad <- 0
  bad_boxes <- list()
  # (with bands, the boxes of a run of adjacent boxes hold the doubles of the
  # draws in the run widened by its bands, so the run is bounded as one box:
  # the bands of its inner ends are not counted twice)
  joined <- function(parts, sum){
    if(!banded || length(parts) < 2L){
      return(sum)
    }
    ends <- matrix(unlist(parts), ncol = 2L, byrow = TRUE)
    ends <- ends[order(ends[, 1L]), , drop = FALSE]
    runs <- 0
    start <- ends[1L, 1L]
    end <- ends[1L, 2L]
    for(k in seq_len(nrow(ends))[-1L]){
      if(ends[k, 1L] > end){
        runs <- runs + mass_of(c(start, end))
        start <- ends[k, 1L]
      }
      end <- max(end, ends[k, 2L])
    }
    min(sum, runs + mass_of(c(start, end)))
  }
  evaluations <- 0L
  repeat{
    counted <- joined(bad_boxes, bad)
    total <- if(bad + sum(masses) <= budget) bad + sum(masses) else joined(c(bad_boxes, boxes), bad + sum(masses))
    if(length(boxes) == 0L || total <= budget || counted > budget || evaluations >= max_boxes){
      return(total)
    }
    i <- which.max(masses)
    box <- boxes[[i]]
    mass <- masses[[i]]
    boxes[[i]] <- NULL
    masses <- masses[-i]
    evaluations <- evaluations + 1L
    result <- check(box)
    if(!result$bad){
      next
    }
    split <- if(result$surely || mass <= budget * 1e-4) NA_real_ else .bt_R2_split_point(box[[1L]], box[[2L]])
    if(is.na(split)){
      bad <- bad + mass
      bad_boxes[[length(bad_boxes) + 1L]] <- box
      next
    }
    for(child in list(c(box[[1L]], split), c(split, box[[2L]]))){
      child_mass <- mass_of(child)
      if(child_mass > 0){
        boxes[[length(boxes) + 1L]] <- child
        masses <- c(masses, child_mass)
      }
    }
  }
}

# An upper bound on the probability that the double of the expression 'expr'
# (of the leaves 'leaves') leaves the range 'range' while the nodes below it
# keep theirs: list(mass, factor = <the factor of the largest share, for
# messages>). None when its enclosure over the whole support is inside (tier
# a); for a product or quotient the union bound over its factors
# (.bt_R2_guard_product(), tier b); for an expression of one leaf branch and
# bound (.bt_R2_guard_bnb(), tier c), else its operands
# (.bt_R2_guard_boxed() and .bt_R2_guard_sum(), tier d), the smallest of
# them; 1 otherwise.
.bt_R2_guard_value <- function(expr, leaves, range, budget = .bt_R2_tau){

  names <- .bt_R2_expression_leaves(expr, leaves)
  leaves <- leaves[names]
  whole <- .bt_R2_guard_check(expr, .bt_R2_support_box(leaves), leaves, range)
  if(!whole$bad){
    return(list(mass = 0, factor = expr))
  }
  parts <- .bt_R2_guard_factors(expr)
  if(whole$surely || length(names) == 0L){
    # (a product of random factors names the factor that fails, for messages)
    factor <- if(length(names) > 0L && length(parts$numerators) + length(parts$denominators) > 1L){
      .bt_R2_guard_product(parts, leaves, range, budget)$factor
    }else expr
    return(list(mass = 1, factor = factor))
  }
  best <- list(mass = 1, factor = expr)
  if(length(parts$numerators) + length(parts$denominators) > 1L){
    best <- .bt_R2_guard_product(parts, leaves, range, budget)
  }
  if(best$mass > budget){
    mass <- if(length(names) == 1L){
      .bt_R2_guard_bnb(expr, names, leaves[[1L]], range, budget)
    }else min(.bt_R2_guard_boxed(expr, leaves, range), .bt_R2_guard_sum(expr, leaves, range))
    if(mass < best$mass){
      best <- list(mass = mass, factor = expr)
    }
  }

  best
}

# The union bound over the top-level factors 'parts' (.bt_R2_guard_factors())
# of a product or quotient of the leaves 'leaves' for the range 'range'. The
# partial products are nodes below it, inside their ranges (normal doubles,
# or an exact zero, which a factor of the union then is), so the double of
# the product is the real product of the doubles of its factors to a relative
# error of a unit in the last place per operation. With the binary exponents
# c1 <= c2 of the magnitude of the constant factors (their enclosures), the
# product is at least 2^lo = range$lo when each factor other than a constant
# has its share f_i of lo - c1 (a numerator at least 2^(f_i (lo - c1)), a
# denominator at most 2^(-f_i (lo - c1))), and at most range$hi likewise; a
# margin of 1e-6 binary exponents per factor covers the rounding. So the
# probability that it leaves the range is at most the sum of those of its
# factors at their shares (.bt_R2_guard_value(), the lower and the upper end
# separately, each at the best of the even split and, for two such factors,
# uneven ones). A constant factor that is zero or not finite gives 1.
.bt_R2_guard_product <- function(parts, leaves, range, budget){

  factors <- c(parts$numerators, parts$denominators)
  inverted <- rep(c(FALSE, TRUE), c(length(parts$numerators), length(parts$denominators)))
  random <- vapply(factors, function(factor) length(.bt_R2_expression_leaves(factor, leaves)) > 0L, logical(1))
  constant <- c(0, 0)
  for(i in which(!random)){
    iv <- .bt_R2_evaluate(factors[[i]], list(), list())$iv
    if(isTRUE(iv$nan) || !is.finite(iv$lo) || !is.finite(iv$hi) || (iv$lo <= 0 && iv$hi >= 0)){
      return(list(mass = 1, factor = factors[[i]]))
    }
    exponents <- log2(range(abs(c(iv$lo, iv$hi))))
    constant <- constant + if(inverted[[i]]) -rev(exponents) else exponents
  }
  indices <- which(random)
  k <- length(indices)
  margin <- 1e-6 * k
  lower <- if(range$lo > 0) log2(range$lo) - constant[[1L]] + margin else -Inf
  upper <- if(is.finite(range$hi)) log2(range$hi) - constant[[2L]] - margin else Inf
  if(k == 0L || !(lower < upper)){
    return(list(mass = 1, factor = factors[[if(k == 0L) 1L else indices[[1L]]]]))
  }
  splits <- list(rep(1 / k, k))
  if(k == 2L){
    splits <- c(splits, lapply(c(0.05, 0.25, 0.75, 0.95), function(f) c(f, 1 - f)))
  }
  # (the lower end: 'low'; a factor at least or at most its share)
  side <- function(exponent, low){
    if(is.infinite(exponent)){
      return(list(mass = 0, factor = NULL, worst = 0))
    }
    best <- list(mass = Inf, factor = NULL, worst = 0)
    for(fractions in splits){
      values <- lapply(seq_len(k), function(j){
        i <- indices[[j]]
        share <- exponent * fractions[[j]]
        bound <- 2^(if(inverted[[i]]) -share else share)
        factor_range <- if(low != inverted[[i]]){
          list(lo = max(bound, .bt_R2_normal_min), hi = Inf, zero = FALSE)
        }else list(lo = 0, hi = min(bound, .bt_R2_double_max), zero = TRUE)
        .bt_R2_guard_value(factors[[i]], leaves, factor_range, budget / (2 * k))
      })
      masses <- vapply(values, `[[`, numeric(1), "mass")
      if(sum(masses) < best$mass){
        best <- list(mass = sum(masses), factor = values[[which.max(masses)]]$factor, worst = max(masses))
      }
      if(best$mass <= budget / 2){
        break
      }
    }
    best
  }
  low <- side(lower, TRUE)
  high <- side(upper, FALSE)
  factor <- if(is.null(high$factor) || (!is.null(low$factor) && low$worst >= high$worst)) low$factor else high$factor

  list(mass = min(1, low$mass + high$mass), factor = if(is.null(factor)) factors[[indices[[1L]]]] else factor)
}

# The split point of the box [x1, x2] of a leaf: the midpoint for a box of
# one sign within a factor of two, otherwise the midpoint of the signed binary
# exponents (so that wide and infinite boxes are halved in order of
# magnitude); NA when the box holds no double between its ends.
.bt_R2_split_point <- function(x1, x2){

  if(is.finite(x1) && is.finite(x2) && x1 != 0 && x2 != 0 && sign(x1) == sign(x2) &&
     max(abs(c(x1, x2))) <= 2 * min(abs(c(x1, x2)))){
    m <- x1 / 2 + x2 / 2
  }else{
    key <- function(x){
      if(is.infinite(x)) return(sign(x) * 2100)
      if(x == 0) return(0)
      sign(x) * (log2(abs(x)) + 1075)
    }
    k <- (key(x1) + key(x2)) / 2
    m <- if(abs(k) < 1e-9) 0 else sign(k) * 2^(abs(k) - 1075)
    if(!is.finite(m) || m <= x1 || m >= x2){
      m <- if(is.finite(x1) && is.finite(x2)) x1 / 2 + x2 / 2 else NA_real_
    }
  }
  if(is.na(m) || m <= x1 || m >= x2){
    return(NA_real_)
  }

  m
}

# The tail levels of the boxes of the leaves (.bt_R2_leaf_box()) that a
# bound of several leaves tries, for all its leaves together (each leaf gets
# its share); 0 is the whole support.
.bt_R2_box_levels <- c(1e-13, 1e-14, 1e-15, 1e-16, 1e-18, 1e-20, 1e-25, 1e-30, 1e-50, 1e-100, 0)

# The box of the leaf 'leaf' at the tail level 'p': list(box = c(lo, hi),
# tail = <an upper bound on the probability that the leaf is drawn outside
# it>): the quantiles p / 2 and 1 - p / 2 of its declared law within its
# support, the tail bounded from that law (.bt_R2_law_mass(), so that an
# inaccurate quantile costs sharpness, not soundness); the support with tail
# 0 at level 0, for a finite support or an opaque law, and where the
# quantiles are not established; for a conditional law
# .bt_R2_conditional_box().
.bt_R2_leaf_box <- function(leaf, p){

  if(!is.null(leaf$conditional)){
    return(.bt_R2_conditional_box(leaf, p))
  }
  support <- .bt_R2_leaf_support(leaf)
  whole <- list(box = support, tail = 0)
  if(p <= 0 || is.null(leaf$prior)){
    return(whole)
  }
  q <- tryCatch(suppressWarnings(.prior_simple_quant(leaf$prior, c(p / 2, 1 - p / 2))),
                error = function(e) c(NA_real_, NA_real_))
  if(length(q) != 2L || anyNA(q)){
    return(whole)
  }
  box <- c(max(support[[1L]], q[[1L]]), min(support[[2L]], q[[2L]]))
  if(!(box[[1L]] <= box[[2L]])){
    return(whole)
  }

  list(box = box, tail = .bt_R2_law_mass(leaf, -Inf, box[[1L]]) + .bt_R2_law_mass(leaf, box[[2L]], Inf))
}

# The independently drawn priors that the resolved expression 'expr' (of the
# leaves 'leaves') depends on; NA when not established.
.bt_R2_expression_deps <- function(expr, leaves){

  deps <- character()
  for(leaf in leaves[.bt_R2_expression_leaves(expr, leaves)]){
    leaf_deps <- .bt_R2_leaf_deps(leaf)
    if(anyNA(leaf_deps)){
      return(NA_character_)
    }
    deps <- union(deps, leaf_deps)
  }

  deps
}

# Whether the resolved expressions 'a' and 'b' depend on disjoint sets of
# independently drawn priors (a constant depends on none).
.bt_R2_independent_operands <- function(a, b, leaves){

  deps_a <- .bt_R2_expression_deps(a, leaves)
  deps_b <- .bt_R2_expression_deps(b, leaves)
  !anyNA(deps_a) && !anyNA(deps_b) && length(intersect(deps_a, deps_b)) == 0L
}

# An upper bound on the density of the real value of the resolved expression
# 'expr' (of the leaves 'leaves'); Inf when not established. A leaf with a
# declared continuous prior has the largest density of its law
# (.bt_R2_law_log_density_sup() over its support, divided by the lower bound
# on the mass its truncation retains, .bt_R2_law_log_retained()); a sign, parentheses and the addition of a
# constant keep it; a constant factor c divides it by |c| and a constant
# divisor multiplies it by |c| (the extreme magnitudes of their enclosures);
# abs() at most doubles it; and a sum or difference of independent operands
# has at most the smaller of their bounds (its density is an average of
# shifted densities of either operand).
.bt_R2_density_bound <- function(expr, leaves){

  if(is.symbol(expr)){
    leaf <- leaves[[as.character(expr)]]
    if(is.null(leaf$prior)){
      return(Inf)
    }
    support <- .bt_R2_leaf_support(leaf)
    log_retained <- if(!is.null(leaf$log_retained)) leaf$log_retained else .bt_R2_law_log_retained(leaf$prior)
    log_density <- .bt_R2_law_log_density_sup(leaf$prior, support[[1L]], support[[2L]]) - log_retained
    if(is.na(log_density) || !(log_retained > -Inf)){
      return(Inf)
    }
    return(.bt_R2_exp_up(log_density, abs(log_density) + 2 * abs(log_retained)))
  }
  operation <- .bt_R2_operation(expr)
  if(is.null(operation) || length(.bt_R2_expression_leaves(expr, leaves)) == 0L){
    return(Inf)
  }
  a <- expr[[2L]]
  b <- if(length(expr) == 3L) expr[[3L]]
  constant <- function(e) length(.bt_R2_expression_leaves(e, leaves)) == 0L
  # (the smallest and the largest magnitude of a constant, NA when it is not
  # finite and nonzero)
  magnitudes <- function(e){
    iv <- .bt_R2_evaluate(e, list(), list())$iv
    if(isTRUE(iv$nan) || !is.finite(iv$lo) || !is.finite(iv$hi) || (iv$lo <= 0 && iv$hi >= 0)) return(c(NA, NA))
    range(abs(c(iv$lo, iv$hi)))
  }
  bound <- switch(
    operation,
    "(" = .bt_R2_density_bound(a, leaves),
    "abs" = 2 * .bt_R2_density_bound(a, leaves),
    "+" = ,
    "-" = {
      if(is.null(b)){
        .bt_R2_density_bound(a, leaves)
      }else if(constant(a)){
        .bt_R2_density_bound(b, leaves)
      }else if(constant(b)){
        .bt_R2_density_bound(a, leaves)
      }else if(.bt_R2_independent_operands(a, b, leaves)){
        min(.bt_R2_density_bound(a, leaves), .bt_R2_density_bound(b, leaves))
      }else Inf
    },
    "*" = {
      if(constant(a)){
        .bt_R2_density_bound(b, leaves) / magnitudes(a)[[1L]]
      }else if(constant(b)){
        .bt_R2_density_bound(a, leaves) / magnitudes(b)[[1L]]
      }else Inf
    },
    "/" = if(constant(b)) .bt_R2_density_bound(a, leaves) * magnitudes(b)[[2L]] else Inf,
    Inf
  )

  if(is.na(bound)) Inf else bound * (1 + 2^-40)
}

# The error of the double of the resolved expression 'expr' (of the leaves
# 'leaves') on the box 'box' of its leaves: list(E = <an upper bound on
# |double - real value| over the box, Inf when not established>, iv = <its
# enclosure>). With ulp(M) = max(2^-52 M, 2^-1074) the spacing of the doubles
# up to the magnitude M of an enclosure: a leaf is drawn within its widening
# (.bt_R2_leaf_iv()), a correctly rounded operation adds ulp(M) and a library
# function (exp, log, pow, ilogit) 4 ulp(M) of its result, and the errors of
# the operands propagate by the mean value theorem over their enclosures
# (which hold both the real values and the doubles): e_a + e_b for a sum,
# e_a |b| + |a| e_b for a product, e_a / |b| + |a| e_b / |b|^2 for a quotient,
# the derivative's largest magnitude times e_a for exp(), log(), sqrt(),
# ilogit() and powers with a constant exponent (sqrt(e_a) and e_a^p by
# Hoelder for a square root or a power 0 < p < 1 of an operand that reaches
# zero). Underflowed intermediates are covered: their error is at most
# 2^-1074 per operation.
.bt_R2_abs_error <- function(expr, box, leaves){

  ulp <- function(M) max(2^-52 * M, 2^-1074)
  fail <- list(E = Inf, iv = .bt_iv_nan())
  finite <- function(iv) !isTRUE(iv$nan) && is.finite(iv$lo) && is.finite(iv$hi)
  magnitude <- function(iv) max(abs(c(iv$lo, iv$hi)))
  # (the smallest magnitude of an enclosure)
  low <- function(iv) if(iv$lo > 0) iv$lo else if(iv$hi < 0) -iv$hi else 0
  if(is.numeric(expr)){
    return(list(E = 0, iv = .bt_iv_constant(expr)))
  }
  if(is.symbol(expr)){
    leaf <- leaves[[as.character(expr)]]
    iv <- .bt_R2_leaf_iv(leaf, box[[as.character(expr)]])
    if(!finite(iv)){
      return(fail)
    }
    offset <- if(length(leaf$offset) == 1L) leaf$offset else 0
    ends <- box[[as.character(expr)]]
    offset <- offset + max(.bt_R2_leaf_quantum(leaf, ends[[1L]]), .bt_R2_leaf_quantum(leaf, ends[[2L]]))
    return(list(E = (.bt_R2_ulps_draw + leaf$ulps) * ulp(magnitude(iv)) + offset, iv = iv))
  }
  operation <- .bt_R2_operation(expr)
  if(is.null(operation)){
    return(fail)
  }
  args <- lapply(as.list(expr)[-1L], .bt_R2_abs_error, box = box, leaves = leaves)
  if(!all(is.finite(vapply(args, `[[`, numeric(1), "E")))){
    return(fail)
  }
  iv <- .bt_iv_apply(operation, lapply(args, `[[`, "iv"))
  if(!finite(iv)){
    return(fail)
  }
  M <- magnitude(iv)
  a <- args[[1L]]
  b <- if(length(args) == 2L) args[[2L]]
  power <- function(){
    if(!isTRUE(b$iv$exact) || b$iv$lo != b$iv$hi){
      return(Inf)
    }
    p <- b$iv$lo
    if(p == 0){
      return(0)
    }
    if(p == 1){
      return(a$E)
    }
    d <- if(p >= 1){
      p * magnitude(a$iv)^(p - 1) * a$E
    }else if(p > 0){
      min(if(low(a$iv) > 0) p * low(a$iv)^(p - 1) * a$E else Inf, if(a$iv$lo >= 0) a$E^p else Inf)
    }else if(low(a$iv) > 0) -p * low(a$iv)^(p - 1) * a$E else Inf
    d + .bt_R2_ulps_library * ulp(M)
  }
  E <- switch(
    operation,
    "(" = ,
    "abs" = a$E,
    "+" = ,
    "-" = if(is.null(b)) a$E else a$E + b$E + .bt_R2_ulps_basic * ulp(M),
    "*" = a$E * magnitude(b$iv) + magnitude(a$iv) * b$E + .bt_R2_ulps_basic * ulp(M),
    "/" = if(low(b$iv) > 0){
      a$E / low(b$iv) + magnitude(a$iv) * b$E / low(b$iv)^2 + .bt_R2_ulps_basic * ulp(M)
    }else Inf,
    "sqrt" = min(sqrt(a$E), if(a$iv$lo > 0) a$E / (2 * sqrt(a$iv$lo)) else Inf) + .bt_R2_ulps_basic * ulp(M),
    # (exp(hi) of the operand is at most the upper end of the enclosure)
    "exp" = M * a$E + .bt_R2_ulps_library * ulp(M),
    "log" = if(a$iv$lo > 0) a$E / a$iv$lo + .bt_R2_ulps_library * ulp(M) else Inf,
    "ilogit" = a$E / 4 + .bt_R2_ulps_library * ulp(M),
    "^" = ,
    "pow" = power(),
    Inf
  )
  if(!is.finite(E)){
    return(fail)
  }

  list(E = E * (1 + 2^-40), iv = iv)
}

# The parts of the enclosure 'iv' at least 'limit' in magnitude (a list of
# up to two enclosures); an exact zero is kept whole.
.bt_iv_outside <- function(iv, limit){

  if(.bt_iv_is_zero(iv) || iv$lo >= limit || iv$hi <= -limit){
    return(list(iv))
  }
  parts <- list()
  if(iv$lo <= -limit) parts[[length(parts) + 1L]] <- .bt_iv(iv$lo, min(iv$hi, -limit))
  if(iv$hi >= limit) parts[[length(parts) + 1L]] <- .bt_iv(max(iv$lo, limit), iv$hi)

  parts
}

# An upper bound on the probability that the double of the expression 'expr'
# of several leaves leaves the range 'range' while the nodes below it keep
# theirs, by its operation and operands (tier d of the header of this file):
# a sign, parentheses or abs() leave its magnitude to their operand; else its
# operands are inside .bt_R2_gate_inner (finite normal doubles, or an exact
# zero where the reals have one), and the operand of a square root or a
# positive power is also inside the preimage of 'range' (at the cost of its
# own bound, .bt_R2_guard_value()); then for the boxes of the leaves at one
# of the levels .bt_R2_box_levels (.bt_R2_leaf_box(), the smallest bound
# over the levels) the bound is the probability that a leaf leaves its box,
# plus that of a result outside 'range' from operands inside their ranges in
# their boxes: none when the operation of those parts of their enclosures is
# inside, and for a sum or difference of independent operands a and b below
# the lower end only (its double is below m only when |a + b| < m' + e_a +
# e_b, with m' the lower end two doubles up and e_a, e_b the errors of the
# operands' doubles in the boxes, .bt_R2_abs_error()) at most 2 (m' + e_a +
# e_b) times the bound on the density of either operand
# (.bt_R2_density_bound()). 1 otherwise.
.bt_R2_guard_boxed <- function(expr, leaves, range){

  operation <- .bt_R2_operation(expr)
  if(is.null(operation)){
    return(1)
  }
  operands <- as.list(expr)[-1L]
  if(operation %in% c("(", "abs") || (operation %in% c("+", "-") && length(operands) == 1L)){
    return(.bt_R2_guard_value(operands[[1L]], leaves, range)$mass)
  }
  inner <- .bt_R2_gate_inner
  limits <- rep(list(inner), length(operands))
  operand_mass <- 0
  exponent <- if(identical(operation, "sqrt")){
    2
  }else if(operation %in% c("^", "pow") && is.numeric(operands[[2L]]) && length(operands[[2L]]) == 1L &&
           is.finite(operands[[2L]]) && operands[[2L]] > 0){
    1 / operands[[2L]]
  }
  if(!is.null(exponent)){
    # (|a|^(1 / exponent) >= lo when |a| >= exp((log(lo) + 2^-30) exponent), and <= hi likewise)
    lo <- if(range$lo > 0) exp((log(range$lo) + 2^-30) * exponent) else 0
    hi <- if(is.finite(range$hi)) exp((log(range$hi) - 2^-30) * exponent) else Inf
    if(lo > inner$lo || hi < inner$hi){
      limits[[1L]] <- list(lo = max(lo, inner$lo), hi = min(hi, inner$hi), zero = inner$zero && !(range$lo > 0))
      operand_mass <- .bt_R2_guard_value(operands[[1L]], leaves, limits[[1L]])$mass
      if(operand_mass >= 1){
        return(1)
      }
    }
  }
  # (the parts of the enclosure of an operand inside its range, an exact zero
  # where it can be one)
  parts_of <- function(iv, limit){
    if(.bt_iv_is_zero(iv)){
      return(if(limit$zero) list(iv) else list())
    }
    parts <- lapply(.bt_iv_outside(iv, limit$lo), function(part){
      if(part$lo >= -limit$hi && part$hi <= limit$hi) part else .bt_iv(max(part$lo, -limit$hi), min(part$hi, limit$hi))
    })
    parts <- Filter(function(part) part$lo <= part$hi, parts)
    if(limit$zero && iv$lo <= 0 && iv$hi >= 0){
      parts[[length(parts) + 1L]] <- .bt_iv_constant(0)
    }
    parts
  }
  names <- .bt_R2_expression_leaves(expr, leaves)
  operand_leaves <- lapply(operands, .bt_R2_expression_leaves, leaves = leaves)
  independent_sum <- operation %in% c("+", "-") && length(operands) == 2L &&
    .bt_R2_independent_operands(operands[[1L]], operands[[2L]], leaves)
  density <- if(independent_sum){
    min(.bt_R2_density_bound(operands[[1L]], leaves), .bt_R2_density_bound(operands[[2L]], leaves))
  }else Inf
  best <- Inf
  for(level in .bt_R2_box_levels){
    boxes <- lapply(leaves[names], .bt_R2_leaf_box, p = level / length(names))
    mass <- sum(vapply(boxes, `[[`, numeric(1), "tail"))
    if(mass >= best){
      next
    }
    box <- lapply(boxes, `[[`, "box")
    ivs <- lapply(seq_along(operands), function(i){
      .bt_R2_evaluate(operands[[i]], box[operand_leaves[[i]]], leaves[operand_leaves[[i]]])$iv
    })
    if(any(vapply(ivs, function(iv) isTRUE(iv$nan), logical(1)))){
      next
    }
    parts <- lapply(seq_along(ivs), function(i) parts_of(ivs[[i]], limits[[i]]))
    if(any(lengths(parts) == 0L)){
      next
    }
    choices <- as.matrix(expand.grid(lapply(parts, seq_along)))
    results <- lapply(seq_len(nrow(choices)), function(r){
      .bt_iv_apply(operation, lapply(seq_along(parts), function(i) parts[[i]][[choices[r, i]]]))
    })
    if(any(vapply(results, function(iv) .bt_R2_range_bad(iv, range)$bad, logical(1)))){
      # (a sum of independent operands near zero, its other ends inside)
      if(!independent_sum || !is.finite(density) || !(range$lo > 0) || any(vapply(results, function(iv){
        isTRUE(iv$nan) || iv$hi > range$hi || iv$lo < -range$hi
      }, logical(1)))){
        next
      }
      errors <- vapply(seq_along(operands), function(i){
        .bt_R2_abs_error(operands[[i]], box[operand_leaves[[i]]], leaves[operand_leaves[[i]]])$E
      }, numeric(1))
      radius <- .bt_double_steps(range$lo, 2L, TRUE) + sum(errors)
      mass <- mass + 2 * radius * density * (1 + 2^-40)
    }
    best <- min(best, mass)
  }

  min(1, operand_mass + best)
}

# An upper bound on the probability that the double of the sum 'expr' of two
# operands that cannot have opposite signs (their enclosures over the support
# of the leaves 'leaves') leaves the range 'range'; 1 for any other
# expression. The rounded sum of two such doubles is at least as large in
# magnitude as each of them, so it is below range$lo only when both operands
# are, and above range$hi only when one operand is above range$hi / 2: the
# smaller of the operands' lower bounds plus the sum of their upper ones
# (.bt_R2_guard_value() at those ends).
.bt_R2_guard_sum <- function(expr, leaves, range){

  if(!identical(.bt_R2_operation(expr), "+") || length(expr) != 3L){
    return(1)
  }
  operands <- list(expr[[2L]], expr[[3L]])
  ivs <- lapply(operands, function(operand){
    names <- .bt_R2_expression_leaves(operand, leaves)
    .bt_R2_evaluate(operand, .bt_R2_support_box(leaves[names]), leaves[names])$iv
  })
  if(any(vapply(ivs, function(iv) isTRUE(iv$nan), logical(1))) ||
     !(all(vapply(ivs, `[[`, numeric(1), "lo") >= 0) || all(vapply(ivs, `[[`, numeric(1), "hi") <= 0))){
    return(1)
  }
  lower <- if(range$lo > 0){
    min(vapply(operands, function(operand){
      .bt_R2_guard_value(operand, leaves, list(lo = range$lo, hi = Inf, zero = FALSE))$mass
    }, numeric(1)))
  }else 0
  upper <- if(is.finite(range$hi)){
    sum(vapply(operands, function(operand){
      .bt_R2_guard_value(operand, leaves, list(lo = 0, hi = range$hi / 2, zero = TRUE))$mass
    }, numeric(1)))
  }else 0

  min(1, lower + upper)
}

# The directions (+1 increasing, -1 decreasing, named by leaf) in which the
# real value of the resolved expression 'expr' is monotone in each of its
# leaves 'leaves' over their supports; NULL when that is not established.
# Sums add the directions of their operands, a difference negates its
# subtrahend's; a product or quotient by a constant of one sign keeps or
# negates them, of two nonnegative operands (a positive divisor) adds them
# (the divisor negated); exp(), log(), sqrt(), ilogit() keep them, a power
# with a constant exponent of a nonnegative base keeps them (negates them for
# a negative exponent), a power of a constant base above 1 keeps those of its
# exponent (below 1 negates them), abs() of an operand of one sign keeps or
# negates them. A leaf with opposite directions in two operands is not
# monotone.
.bt_R2_monotone_directions <- function(expr, leaves){

  merge <- function(a, b){
    if(is.null(a) || is.null(b)) return(NULL)
    shared <- intersect(names(a), names(b))
    if(any(a[shared] != b[shared])) return(NULL)
    c(a, b[setdiff(names(b), shared)])
  }
  negate <- function(a) if(is.null(a)) NULL else -a
  range_of <- function(e){
    names <- .bt_R2_expression_leaves(e, leaves)
    .bt_R2_evaluate(e, .bt_R2_support_box(leaves[names]), leaves[names])$iv
  }
  constant <- function(e) length(.bt_R2_expression_leaves(e, leaves)) == 0L
  walk <- function(e){
    if(is.numeric(e)){
      return(numeric())
    }
    if(is.symbol(e)){
      return(stats::setNames(1, as.character(e)))
    }
    operation <- .bt_R2_operation(e)
    if(is.null(operation)){
      return(NULL)
    }
    a <- e[[2L]]
    b <- if(length(e) == 3L) e[[3L]]
    switch(
      operation,
      "(" = walk(a),
      "+" = if(is.null(b)) walk(a) else merge(walk(a), walk(b)),
      "-" = if(is.null(b)) negate(walk(a)) else merge(walk(a), negate(walk(b))),
      "*" = ,
      "/" = {
        ra <- range_of(a)
        rb <- range_of(b)
        if(isTRUE(ra$nan) || isTRUE(rb$nan)){
          NULL
        }else if(constant(b) && (rb$lo > 0 || rb$hi < 0)){
          if(rb$lo > 0) walk(a) else negate(walk(a))
        }else if(identical(operation, "*") && constant(a) && (ra$lo > 0 || ra$hi < 0)){
          if(ra$lo > 0) walk(b) else negate(walk(b))
        }else if(ra$lo >= 0 && rb$lo >= 0 && (identical(operation, "*") || rb$lo > 0)){
          merge(walk(a), if(identical(operation, "*")) walk(b) else negate(walk(b)))
        }else NULL
      },
      "exp"    = ,
      "log"    = ,
      "sqrt"   = ,
      "ilogit" = walk(a),
      "^"      = ,
      "pow"    = {
        ra <- range_of(a)
        rb <- range_of(b)
        if(constant(b) && isTRUE(rb$exact) && ra$lo >= 0){
          if(rb$lo > 0) walk(a) else if(rb$lo < 0 && ra$lo > 0) negate(walk(a)) else NULL
        }else if(constant(a) && isTRUE(ra$exact) && ra$lo > 0 && ra$lo != 1){
          if(ra$lo > 1) walk(b) else negate(walk(b))
        }else NULL
      },
      "abs" = {
        ra <- range_of(a)
        if(ra$lo >= 0) walk(a) else if(ra$hi <= 0) negate(walk(a)) else NULL
      },
      NULL
    )
  }

  walk(expr)
}

# Whether the value of the resolved expression 'expr' (of the leaves
# 'leaves') is established to vary, in the reals and in double precision: two
# choices of the probe boxes of its leaves (.bt_R2_leaf_probe_boxes()) give
# disjoint enclosures, each choice having positive probability: the leaves
# are distinct draws (their own priors 'dep' differ), drawn independently or,
# for a conditional leaf, from a family with a positive density on the inside
# of its support whatever its parameters, so that a box of positive
# probability of the other leaves keeps positive probability with it. The
# choices are the lowest and the highest boxes of the leaves in the
# directions in which the expression is monotone
# (.bt_R2_monotone_directions(), any number of leaves), else up to 64
# choices of up to six leaves.
.bt_R2_guard_varies <- function(expr, leaves){

  names <- .bt_R2_expression_leaves(expr, leaves)
  if(length(names) == 0L){
    return(FALSE)
  }
  deps <- lapply(leaves[names], `[[`, "dep")
  if(length(names) > 1L && (anyNA(unlist(deps)) || anyDuplicated(unlist(deps)))){
    return(FALSE)
  }
  enclosure <- function(box) .bt_R2_evaluate(expr, stats::setNames(box, names), leaves[names])$iv
  directions <- .bt_R2_monotone_directions(expr, leaves[names])
  if(!is.null(directions) && all(names %in% names(directions))){
    boxes <- lapply(leaves[names], .bt_R2_leaf_probe_boxes, m = 5L)
    if(!any(vapply(boxes, is.null, logical(1)))){
      ends <- lapply(boxes, function(b) list(b[[1L]], b[[length(b)]]))
      low <- lapply(names, function(n) ends[[n]][[if(directions[[n]] > 0) 1L else 2L]])
      high <- lapply(names, function(n) ends[[n]][[if(directions[[n]] > 0) 2L else 1L]])
      if(.bt_R2_disjoint_enclosures(list(enclosure(low), enclosure(high)))){
        return(TRUE)
      }
    }
  }
  if(length(names) > 6L){
    return(FALSE)
  }
  m <- min(5L, max(2L, floor(64^(1 / length(names)) + 1e-9)))
  boxes <- lapply(leaves[names], .bt_R2_leaf_probe_boxes, m = m)
  if(any(vapply(boxes, is.null, logical(1)))){
    return(FALSE)
  }
  choices <- as.matrix(expand.grid(lapply(boxes, seq_along)))
  enclosures <- lapply(seq_len(nrow(choices)), function(r){
    enclosure(lapply(seq_along(names), function(j) boxes[[j]][[choices[r, j]]]))
  })

  .bt_R2_disjoint_enclosures(enclosures)
}

# Whether two of the enclosures 'enclosures' are disjoint.
.bt_R2_disjoint_enclosures <- function(enclosures){

  enclosures <- Filter(function(iv) !isTRUE(iv$nan), enclosures)
  if(length(enclosures) < 2L){
    return(FALSE)
  }
  lo <- vapply(enclosures, `[[`, numeric(1), "lo")
  hi <- vapply(enclosures, `[[`, numeric(1), "hi")

  min(hi) < max(lo)
}

# The coefficients of the ordered prior 'prior' (bound to its formula's
# levels) of the entry 'entry', as the emitter writes them
# (.prior_ordered_coefficient_expression(), .bt_dnode_ordered_*_emit()):
# list(expressions = <per coefficient, the total (of its slice) times the
# coordinate of each ordered factor's allocation, a fixed share a number>,
# given = <the laws of their nodes, by name (the given laws of
# .bt_R2_resolve())>). Each slice of the total has the law of the total's
# prior (.bt_R2_prior_node_law(), its own node); a coordinate k of a
# Dirichlet allocation is eta_k / sum(eta) with eta_j ~ Gamma(alpha_j, 1),
# the Beta(alpha_k, sum(alpha) - alpha_k) marginal with the rounding of the
# sum and the quotient and the underflow of each Gamma variable
# (.bt_R2_gamma_sampler_underflow(); 0 / 0 where all underflow), and of one
# coordinate the number 1 with that underflow; the allocations are drawn
# independently of the total and of each other. Or why not established: an
# ordered prior that is not bound, or a Dirichlet allocation without numeric
# positive concentrations.
.bt_R2_ordered_coefficients <- function(prior, entry){

  metadata <- attr(prior, "ordered_metadata", exact = TRUE)
  if(is.null(metadata) || is.null(entry)){
    return("a node whose ordered prior is not bound to the levels of its formula")
  }
  total <- .prior_ordered_total_name(entry)
  slices <- if(metadata$theta_dim == 1L) total else paste0(total, "[", seq_len(metadata$theta_dim), "]")
  given <- list()
  for(s in seq_along(slices)){
    given[[slices[[s]]]] <- .bt_R2_prior_node_law(prior$total, slices[[s]], if(metadata$theta_dim > 1L) s,
                                                  slices[[s]])
  }
  for(record in metadata$allocations){
    if(!identical(record$spec$type, "dirichlet")){
      next
    }
    alpha <- record$spec$alpha
    if(!is.numeric(alpha) || length(alpha) < 1L || !all(is.finite(alpha) & alpha > 0)){
      return("a node whose ordered prior's allocation has no numeric positive concentrations")
    }
    K <- length(alpha)
    extra <- sum(vapply(alpha, .bt_R2_gamma_sampler_underflow, numeric(1)))
    for(k in seq_len(K)){
      node <- paste0(record$node, "[", k, "]")
      leaf <- if(K > 1L){
        .bt_R2_leaf(prior("beta", list(alpha[[k]], sum(alpha) - alpha[[k]])), dep = record$node, ulps = K + 2L,
                    extra = extra, name = node)
      }else .bt_R2_leaf(points = 1, dep = record$node, extra = extra, name = node)
      given[[node]] <- .bt_R2_leaf_law(leaf)
    }
  }
  expressions <- lapply(seq_along(metadata$slice_index), function(i){
    .bt_R2_multiplier_parse(.prior_ordered_coefficient_expression(prior, entry, i))
  })

  list(expressions = expressions, given = given)
}

# The guard of the coefficient of a term whose role counts in the design
# (.bt_R2_dilution_design(): an offset, "constant", or a compulsory
# direction, "compulsory"): its prior 'prior' (without the multiplier) times
# its multiplier 'multiplier' (numbers, the text of an expression, or NULL)
# in the compilation context 'context', the coefficient being the node
# 'entry'. NULL when the double-precision value is certified to have the
# role with prior probability above 1 - .bt_R2_tau (the header of this
# file); otherwise list(reason = <why, naming the quantity and its scale>,
# remedy = <the remedy for that cause, NULL for the general one>). Rebuilds
# replay the fitted roles and are not checked again.
.bt_R2_dilution_coefficient_guard <- function(prior, multiplier, context, entry, role){

  if(is.null(context) || isTRUE(context$legacy) || !is.null(context$stored)){
    return(NULL)
  }
  times <- if(!is.null(multiplier)) paste0(" times its multiplier '", paste(format(multiplier, digits = 15),
                                                                            collapse = "', '"), "'")
  # (a prior whose family or structure the guard does not serve, named as
  # printed, with the remedy that applies to it)
  unsupported <- function(subject, of, reason){
    text <- tryCatch(trimws(gsub("\\s*\n\\s*", " ", paste(print(of, silent = TRUE), collapse = "\n"))),
                     error = function(e) of$distribution)
    list(reason = paste0(subject, ", ", text, ", is not supported for a term outside a diluted budget (",
                         sub("^a node whose ", "its ", reason), ")"),
         remedy = "Choose another prior for the term, or set 'dilution' = 0.")
  }
  if(is.prior.ordered(prior)){
    # (each level's coefficient as its emitter writes it, of the laws of the
    # total and the allocations, .bt_R2_ordered_coefficients())
    ordered <- .bt_R2_ordered_coefficients(prior, entry)
    if(is.character(ordered)){
      return(unsupported("its ordered prior", prior, ordered))
    }
    given <- ordered$given
    coefficients <- lapply(seq_along(ordered$expressions), function(i){
      list(expr = ordered$expressions[[i]], quantity = paste0(
        "the coefficient '", entry, "[", i, "]' of the term (its ordered prior's total times its allocation",
        times, ")"))
    })
  }else{
    # (the coordinates of a regularized factor term have their own scales)
    coordinates <- if(is.prior.regularized_term(prior) && is.prior.factor(prior)){
      as.list(seq_len(prior$regularization$dimension))
    }else list(NULL)
    given <- list()
    coefficients <- list()
    for(coordinate in coordinates){
      name <- paste0(".bt_coefficient", if(!is.null(coordinate)) paste0("_", coordinate))
      node <- if(is.null(coordinate)) entry else paste0(entry, "[", coordinate, "]")
      coefficient <- .bt_R2_prior_node_law(prior, .bt_R2_multiplier_entry_deps(entry, prior), coordinate, node)
      if(isTRUE(coefficient$unsupported)){
        return(unsupported("its prior", prior, coefficient$reason))
      }
      if(identical(coefficient$kind, "undecided")){
        return(list(reason = paste0("the law of its coefficient's prior is not established in double precision (",
                                    sub("^a node whose ", "", coefficient$reason), ")")))
      }
      given[[name]] <- coefficient
      coefficients[[length(coefficients) + 1L]] <- list(expr = as.name(name), quantity = paste0(
        "the coefficient ", if(!is.null(coordinate)) paste0("'", node, "' "), "of the term (its prior's draw", times,
        ")"))
    }
  }
  multipliers <- if(is.null(multiplier)) list(NULL) else if(is.numeric(multiplier)) as.list(unique(multiplier)) else
    list(.bt_R2_multiplier_parse(multiplier))
  context$given_laws <- given
  for(coefficient in coefficients) for(m in multipliers){
    quantity <- coefficient$quantity
    draw <- if(is.symbol(coefficient$expr)) coefficient$expr else call("(", coefficient$expr)
    expr <- if(is.null(m)) coefficient$expr else call("*", if(is.numeric(m)) m else call("(", m), draw)
    resolved <- .bt_R2_resolve(expr, context)
    if(any(names(given) %in% names(resolved$undecided))){
      # (the parameters of the coefficient's prior, or of the ordered total)
      node <- intersect(names(resolved$undecided), names(given))[[1L]]
      if(isTRUE(given[[node]]$unsupported)){
        return(unsupported("its ordered prior's total", prior$total, given[[node]]$reason))
      }
      return(list(reason = paste0(
        "the law of its ", if(startsWith(node, ".bt_coefficient")) "coefficient's prior" else
          paste0("ordered prior's ", if(startsWith(node, .prior_ordered_total_name(entry))) "total" else "node", " '",
                 node, "'"), " is not established in double precision (",
        sub("^a node whose ", "", resolved$undecided[[node]]), ")")))
    }
    if(!is.null(resolved$undecided)){
      return(list(reason = paste0(quantity, " is an expression of ", paste0(
        "'", names(resolved$undecided), "', which is ", resolved$undecided, collapse = ", and of "))))
    }
    worst <- list(mass = 0)
    for(assignment in resolved$assignments){
      result <- .bt_R2_gate(assignment$expr, assignment$leaves)
      if(result$mass > worst$mass){
        worst <- c(result, list(leaves = assignment$leaves))
      }
    }
    if(worst$mass > .bt_R2_tau){
      note <- .bt_R2_guard_sampler_note(worst)
      return(list(reason = paste0(.bt_R2_guard_reason(quantity, worst), note$reason), remedy = note$remedy))
    }
    if(identical(role, "compulsory")){
      varies <- any(vapply(resolved$assignments, function(a) .bt_R2_guard_varies(a$expr, a$leaves), logical(1))) ||
        .bt_R2_disjoint_enclosures(lapply(resolved$assignments, function(a){
          .bt_R2_evaluate(a$expr, .bt_R2_support_box(a$leaves), a$leaves)$iv
        }))
      if(!varies){
        return(list(reason = paste0(
          quantity, " varies in the model, but its double-precision value is not established to take more than ",
          "one value: rounding can absorb its variation over the support of its priors")))
      }
    }
  }

  NULL
}

# The message part of a guard refusal: the quantity, the factor whose double
# can leave the normal range (written with the nodes of the model), its range
# over the support, and the probability bound.
.bt_R2_guard_reason <- function(quantity, worst){

  factor <- worst$factor
  leaves <- worst$leaves
  names <- .bt_R2_expression_leaves(factor, leaves)
  labels <- lapply(leaves[names], function(leaf) as.name(if(is.null(leaf$name)) "?" else leaf$name))
  text <- paste(deparse(if(length(labels) > 0L) do.call(substitute, list(factor, labels)) else factor), collapse = " ")
  text <- gsub("`", "", text, fixed = TRUE)
  # (the range of its real values over the support of its nodes)
  real <- .bt_R2_real_state(factor, leaves[names])
  iv <- if(isTRUE(real$known)) real$iv else .bt_R2_evaluate(factor, .bt_R2_support_box(leaves[names]), leaves[names])$iv
  range <- if(isTRUE(iv$nan)) "values that are not defined everywhere" else
    paste0("values in [", format(iv$lo, digits = 3), ", ", format(iv$hi, digits = 3), "]")

  paste0(quantity, ", with the factor '", text, "' taking ", range, ", can be exactly zero, subnormal (below ",
         "2.2e-308 in magnitude) or not finite in the double-precision arithmetic of the model with prior ",
         "probability up to ", format(min(1, worst$mass), digits = 3), " (above ", format(.bt_R2_tau), ")")
}

# When most of the refused probability 'worst$mass' (.bt_R2_gate() of the
# leaves 'worst$leaves') is the underflow of JAGS's t sampler (the 'sampler'
# of the t leaves, .bt_R2_t_sampler_underflow()): list(reason = <the
# addition naming the degrees of freedom>, remedy = <the remedy for them>);
# otherwise NULL.
.bt_R2_guard_sampler_note <- function(worst){

  samplers <- Filter(Negate(is.null), lapply(worst$leaves, `[[`, "sampler"))
  charge <- sum(vapply(samplers, `[[`, numeric(1), "charge"))
  if(length(samplers) == 0L || charge < worst$mass / 2){
    return(NULL)
  }
  numeric <- Filter(function(s) is.numeric(s$df), samplers)
  expression <- Filter(function(s) !is.numeric(s$df), samplers)
  parts <- c(
    if(length(numeric) > 0L){
      paste0("its t prior has ", paste(unique(format(vapply(numeric, `[[`, numeric(1), "df"), digits = 3)),
                                       collapse = ", "), " degrees of freedom")
    },
    vapply(expression, function(s){
      paste0("the degrees of freedom '", s$df, "' of its t prior have prior probability ",
             if(is.null(s$near_zero)) "" else paste0("up to ", format(s$near_zero, digits = 3), " "), "below 0.1")
    }, character(1))
  )

  list(
    reason = paste0(" (most of it from JAGS's sampler of the t law, whose Gamma variable underflows to zero at ",
                    "few degrees of freedom: ", paste(parts, collapse = "; "), ")"),
    remedy = if(length(expression) > 0L){
      paste0("Truncate the prior of the degrees of freedom from below (e.g. at 0.1), give the t prior at least ",
             "0.1 degrees of freedom, or set 'dilution' = 0.")
    }else "Give the t prior at least 0.1 degrees of freedom, or set 'dilution' = 0."
  )
}
