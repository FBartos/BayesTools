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
# draw below the smallest subnormal), a subnormal or overflowing
# intermediate, or a value that varies in the reals but is one double over
# the support (1e16 + s). The coefficient of a term whose role counts (an
# offset or a compulsory direction) is certified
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
# (the 'ulps' of its leaf). An intermediate value is bad when its enclosure
# reaches below the smallest normal magnitude 2^-1022 (subnormal or zero,
# unless it is an exact zero in the reals as well), is infinite (overflow)
# or undefined.
#
# Certification (.bt_R2_guard_expression()) has three tiers. (a) An expression
# whose enclosure over the whole support of its leaves has no bad
# intermediate and stays away from zero holds on every draw. (b) An
# expression of one leaf is certified by branch and bound over the support of
# that leaf (.bt_R2_guard_bnb()): boxes with a bad enclosure are split (at
# the midpoint, or at the midpoint of the binary exponents for wide boxes)
# until they are clean or negligible, and the prior probability of the
# remaining boxes is bounded from the declared law of the leaf
# (.bt_R2_law_mass(): tail probabilities where a box reaches an end of the
# support, the width times the largest density for narrow inner boxes). The
# top-level product (and quotient) of factors, the prior draw times the
# multiplier among them, is certified by a union bound: the coefficient is a
# normal double when every numerator factor has magnitude at least m_i and
# every denominator factor at most M_j, with prod(m) / prod(M) >= 2^-1021
# (every partial product then also lies above the smallest normal, in any
# order of evaluation), so its bad probability is at most the sum of those of
# its factors (a bound that needs no independence between the factors, each
# taken over the law of its own leaves). An infinite product of nonzero
# factors stays nonzero, so the overflow of that product changes no role. A
# numerator factor that is a sum of two operands of one sign is good when one
# operand reaches its threshold and the other is a normal double (neither
# with a bad intermediate), so its bad probability is at most the bad
# probability of one operand at the threshold plus that of the other as a
# normal double, the smaller of the two such sums (.bt_R2_guard_sum()).
# (c) A factor of several leaves is bounded through its operands
# (.bt_R2_guard_boxed()): the bound of each operand (as an intermediate,
# recursively) plus, on boxes of the leaves at a tail level whose exclusion
# mass comes from their declared laws (.bt_R2_leaf_box()), the probability of
# a bad result of good operands, which is none where interval arithmetic
# excludes it. For a sum or difference of operands a and b that depend on
# disjoint sets of independently declared priors, the rounded sum is zero or
# subnormal exactly when |a_d + b_d| < 2^-1022 (such sums of doubles are
# exact) and below a threshold m only when |a_d + b_d| < m' (m two doubles
# up), and |a_d + b_d| >= |a + b| - e_a - e_b with e_a and e_b the errors of
# the operands' doubles on the boxes (.bt_R2_abs_error(): the widening above,
# propagated); so the bad probability is at most P(a leaf leaves its box) +
# 2 (m' + e_a + e_b) sup f, with sup f the bound on the density of either
# operand (.bt_R2_density_bound()), and the boxes minimize it. Two
# independent standard normals give about 1e-14 (the exact small-ball
# probability of their sum is 1 / sqrt(2) of the bound); the draw of
# s ~ N(1e5, 1) is known only to its widening of about 6e-11, so s - 1e5 and
# s - t with t ~ N(1e5, 1) stay above .bt_R2_tau. Anything else, such as a
# sum of operands that share a node and can have opposite signs, is not
# certified and is refused where its role counts.
#
# Conditional laws. JAGS draws a node whose declared prior has expression
# parameters from its family given the doubles of those parameters
# (.bt_R2_conditional_law(): normal, t and Cauchy priors with any location
# and an expression scale, the centred ones also truncated at zero; gamma
# and exponential priors with a numeric shape and an expression rate;
# lognormal priors). Its law is bounded conditionally on the parameters:
# P(x in A) <= P(theta outside B) + sup over theta in B of P(x in A | theta),
# with B a box of parameter values whose exclusion mass is bounded from boxes
# of the parameters' leaves (tiers a and b, a union over the parameters,
# .bt_R2_conditional_rows()) and the supremum at the worst corner of B
# (.bt_R2_conditional_mass()): for a location-scale family P(|x| < m | mu,
# s) <= 2 m f_0(0) / s whatever the location, and its tails are largest at
# an extreme location and an end of the scales; pgamma(m, shape, rate)
# increases in the rate; a lognormal law is its normal law on the log scale.
# The node is one double that JAGS stores (widened as any draw), not a sum,
# so its location needs no sum tier. Other families and truncations with
# expression parameters are refused where their law counts.

# The prior probability, per coefficient, at or below which a difference
# between the double-precision value of a coefficient and its real role is
# accepted. An unintended exact-zero spike of prior mass p0 acts as a spike
# and slab component whose posterior mass is about p0 times the Bayes factor
# for a zero coefficient, so p0 must stay negligible even after a large Bayes
# factor; an ordinary crossing of zero by a continuous prior (as of
# prior_par_s_tau - 1, the Gamma(2.5, 2.5) scale of a multivariate t prior
# minus 1) puts about 1e-16 on the doubles that round to zero and must pass.
.bt_R2_tau <- 1e-12

# The widening, in units in the last place, of the correctly rounded
# operations (+ - * / sqrt), of the library functions (exp, log, pow,
# ilogit) and of the draw of a leaf.
.bt_R2_ulps_basic <- 1L
.bt_R2_ulps_library <- 4L
.bt_R2_ulps_draw <- 4L

# The smallest positive normal double.
.bt_R2_normal_min <- 2^-1022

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
# when the Gamma variables of a ratio underflow>, name = <its node>).

.bt_R2_leaf <- function(prior = NULL, points = NULL, opaque = NULL, dep, ulps = 0L, extra = 0, name = NULL,
                        conditional = NULL){
  list(prior = prior, points = points, opaque = opaque, conditional = conditional, dep = dep, ulps = ulps,
       extra = extra, name = name)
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
    natural <- if(identical(leaf$conditional$family, "location_scale")) c(-Inf, Inf) else c(0, Inf)
    truncation <- leaf$conditional$truncation
    return(c(max(natural[[1L]], truncation[[1L]]), min(natural[[2L]], truncation[[2L]])))
  }
  natural <- .bt_R2_family_support(leaf$prior)
  c(max(natural[[1L]], leaf$prior$truncation[["lower"]]), min(natural[[2L]], leaf$prior$truncation[["upper"]]))
}

# The enclosure of the double of a leaf drawn in the box [x1, x2]. The ends
# of the support of a declared prior bound its draws (its sampler draws
# within them), and a generated node of nonnegative values (a ratio or sum of
# them, 'ulps' > 0) keeps its sign, so the widening does not cross them.
.bt_R2_leaf_iv <- function(leaf, box){

  if(!is.null(leaf$points) && box[[1L]] == box[[2L]]){
    return(.bt_iv_constant(box[[1L]]))
  }
  ulps <- .bt_R2_ulps_draw + leaf$ulps
  lo <- .bt_iv_end(box[[1L]], FALSE, ulps, FALSE)
  hi <- .bt_iv_end(box[[2L]], FALSE, ulps, TRUE)
  if(!is.null(leaf$prior) || !is.null(leaf$points) || !is.null(leaf$conditional)){
    support <- .bt_R2_leaf_support(leaf)
    if(leaf$ulps == 0L){
      lo <- max(lo, support[[1L]])
      hi <- min(hi, support[[2L]])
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

# The largest density of the continuous prior 'prior' (with the log mass
# 'log_C' of its truncation) on [a, b]: at the ends and at the mode when it
# lies inside, for the families whose densities are unimodal, monotone or
# U-shaped there; Inf when that is not established.
.bt_R2_law_density_sup <- function(prior, a, b, log_C){

  p <- prior$parameters
  mode <- switch(
    prior$distribution,
    normal    = p[["mean"]],
    t         = p[["location"]],
    laplace   = p[["location"]],
    lognormal = exp(p[["meanlog"]] - p[["sdlog"]]^2),
    gamma     = if(p[["shape"]] >= 1) (p[["shape"]] - 1) / p[["rate"]] else NA_real_,
    invgamma  = p[["scale"]] / (p[["shape"]] + 1),
    beta      = if(p[["alpha"]] > 1 && p[["beta"]] > 1) (p[["alpha"]] - 1) / (p[["alpha"]] + p[["beta"]] - 2) else NA_real_,
    exp       = NA_real_,
    uniform   = NA_real_,
    return(Inf)
  )
  points <- c(a, b, if(!is.na(mode) && mode > a && mode < b) mode)
  density <- suppressWarnings(exp(.prior_simple_base_d(prior, points, log = TRUE) - log_C))
  if(anyNA(density)){
    return(Inf)
  }

  max(density)
}

# An upper bound on the probability that the leaf 'leaf' is drawn in [x1,
# x2]: the tail probability where the interval reaches an end of the support
# (the tail functions are accurate there); inside, the smaller of the
# difference of the distribution function (with a relative error allowance
# of 64 eps of the tail probabilities) and the width times the largest
# density (sharp for narrow boxes, where the difference cancels). A point of
# a finite support or an opaque law inside the box counts with probability 1.
# A conditional law is bounded given the parameter box of its row 'row'
# (.bt_R2_conditional_mass()), or else by the smallest over its rows of the
# row's exclusion mass plus that bound.
.bt_R2_law_mass <- function(leaf, x1, x2, row = NULL){

  if(!is.null(leaf$points)){
    return(if(any(leaf$points >= x1 & leaf$points <= x2)) 1 else 0)
  }
  if(!is.null(leaf$conditional)){
    if(!is.null(row)){
      return(min(1, .bt_R2_conditional_mass(leaf$conditional, row, x1, x2)))
    }
    masses <- vapply(leaf$conditional$rows, function(row){
      row$tail + .bt_R2_conditional_mass(leaf$conditional, row, x1, x2)
    }, numeric(1))
    return(min(1, masses))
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
  mass <- tryCatch(suppressWarnings({
    log_C <- if(.is_prior_default_range(prior)) 0 else .prior_simple_log_C(prior)
    cdf_mass <- exp(.prior_simple_log_interval_mass(prior, a, b) - log_C)
    if(a <= support[[1L]] || b >= support[[2L]]){
      cdf_mass
    }else{
      tails <- c(exp(.prior_simple_base_p(prior, a, log.p = TRUE) - log_C),
                 exp(.prior_simple_base_p(prior, b, lower.tail = FALSE, log.p = TRUE) - log_C))
      slack <- 64 * .Machine$double.eps * min(1, max(tails))
      width <- .bt_double_step(b - a, TRUE)
      min(cdf_mass + slack, width * .bt_R2_law_density_sup(prior, a, b, log_C), na.rm = TRUE)
    }
  }), error = function(e) NA_real_)
  if(length(mass) != 1L || is.na(mass)){
    return(1)
  }

  min(1, max(0, mass))
}

# ---------------------------------------------------------------------------
# Conditional laws: a node whose declared prior has expression parameters is
# drawn by JAGS from its family given the doubles of those parameters. Its
# law is bounded conditionally on the parameters: P(x in A) <= P(theta
# outside B) + sup over theta in B of P(x in A | theta), with B a box of
# parameter values (a row, .bt_R2_conditional_rows()) whose exclusion mass is
# bounded per parameter expression (the boxes of its leaves, a union bound
# over the parameters), and the supremum at the worst corner of B for
# families whose probabilities are monotone in each parameter
# (.bt_R2_conditional_mass()).

# The tail levels of the parameter boxes of a conditional law.
.bt_R2_conditional_levels <- c(0, 1e-100, 1e-50, 1e-30, 1e-20, 1e-16, 1e-15, 1e-14, 1e-13, 1e-12, 1e-10, 1e-6,
                               1e-3, 0.1, 0.5)

# The scale range c(s1, s2) that the precision range 'precision' of a row
# gives (1 / sqrt(precision), rounded outwards).
.bt_R2_conditional_scales <- function(precision){
  c(1 / sqrt(precision[[2L]]) * (1 - 2^-40), 1 / sqrt(precision[[1L]]) * (1 + 2^-40))
}

# An upper bound on sup over the parameters of the row 'row' of P(x in [x1,
# x2] | parameters) for the conditional law 'law' (its rows' exclusion mass
# not included). A location-scale family (normal, t; Cauchy is t with one
# degree of freedom) with location mu in [l1, l2] and scale s in [s1, s2]:
# P(x <= b) = F((b - mu) / s) is largest at l1 and an end of the scales,
# P(x >= a) at l2 and an end of the scales, and P(a <= x <= b) <= (b - a)
# f_0(0) / s1 whatever the location (the bound 2 m f_0(0) / s1 of the ball
# |x| < m); a centred law truncated at zero has twice the mass of the
# untruncated law on the truncated side. A gamma law with a numeric shape k and
# rate r in [r1, r2]: P(x <= b) = pgamma(b, k, r) increases in r (largest at
# r2), P(x >= a) is largest at r1, and for k >= 1 the density is at most r2
# times the largest density of rate 1. A lognormal law is its normal law on
# the logarithms of the ends. The result is the smallest of these bounds,
# with a relative allowance for the rounding of its arithmetic.
.bt_R2_conditional_mass <- function(law, row, x1, x2){

  support <- .bt_R2_leaf_support(list(conditional = law))
  a <- max(x1, support[[1L]])
  b <- min(x2, support[[2L]])
  if(!(a < b)){
    return(0)
  }
  # (a location-scale family on [a, b] with the location range 'location'
  # and the scale range 'scales')
  location_scale <- function(a, b, location, scales, standard, df){
    p <- function(z, lower) if(identical(standard, "t")) stats::pt(z, df, lower.tail = lower) else
      stats::pnorm(z, lower.tail = lower)
    f0 <- if(identical(standard, "t")) stats::dt(0, df) else stats::dnorm(0)
    lower_tail <- if(is.finite(b)) max(p((b - location[[1L]]) / scales, TRUE)) else 1
    upper_tail <- if(is.finite(a)) max(p((a - location[[2L]]) / scales, FALSE)) else 1
    min(1, lower_tail, upper_tail, (b - a) * f0 / scales[[1L]])
  }
  ranges <- row$ranges
  mass <- tryCatch(suppressWarnings(switch(
    law$family,
    location_scale = {
      scales <- .bt_R2_conditional_scales(ranges$precision)
      if(support[[1L]] == 0 || support[[2L]] == 0){
        2 * location_scale(a, b, c(0, 0), scales, law$standard, law$df)
      }else location_scale(a, b, ranges$location, scales, law$standard, law$df)
    },
    lognormal = {
      scales <- .bt_R2_conditional_scales(ranges$precision)
      # (the logarithms of the ends rounded outwards)
      location_scale(if(a > 0) log(a) * (1 - sign(log(a)) * 2^-40) else -Inf,
                     if(is.finite(b)) log(b) * (1 + sign(log(b)) * 2^-40) else Inf,
                     ranges$location, scales, "normal", Inf)
    },
    gamma = {
      k <- law$shape
      rates <- ranges$rate * c(1 - 2^-40, 1 + 2^-40)
      lower_tail <- if(is.finite(b)) stats::pgamma(b, k, rate = rates[[2L]]) else 1
      upper_tail <- if(a > 0) stats::pgamma(a, k, rate = rates[[1L]], lower.tail = FALSE) else 1
      width <- if(k >= 1) (b - a) * stats::dgamma(k - 1, k, rate = 1) * rates[[2L]] else 1
      min(1, lower_tail, upper_tail, width)
    }
  )), error = function(e) NA_real_)
  if(length(mass) != 1L || is.na(mass)){
    return(1)
  }

  min(1, mass * (1 + 1e-9))
}

# The box of the conditional leaf 'leaf' at the tail level 'p'
# (.bt_R2_leaf_box()): from the row of the largest level up to 'p', the
# quantiles p / 2 and 1 - p / 2 of the family at the worst corners of its
# parameter box, the tail being the row's exclusion mass plus the
# conditional bound outside the box (.bt_R2_conditional_mass()).
.bt_R2_conditional_box <- function(leaf, p){

  law <- leaf$conditional
  support <- .bt_R2_leaf_support(leaf)
  rows <- Filter(function(row) row$level <= p, law$rows)
  if(p <= 0 || length(rows) == 0L){
    return(list(box = support, tail = 0))
  }
  row <- rows[[which.max(vapply(rows, `[[`, numeric(1), "level"))]]
  ranges <- row$ranges
  q <- function(probability){
    if(identical(law$standard, "t")) stats::qt(probability, law$df, lower.tail = FALSE) else
      stats::qnorm(probability, lower.tail = FALSE)
  }
  box <- tryCatch(suppressWarnings(switch(
    law$family,
    location_scale = {
      s2 <- .bt_R2_conditional_scales(ranges$precision)[[2L]]
      if(support[[1L]] == 0) c(0, q(p / 4) * s2) else if(support[[2L]] == 0) c(-q(p / 4) * s2, 0) else
        c(ranges$location[[1L]] - q(p / 2) * s2, ranges$location[[2L]] + q(p / 2) * s2)
    },
    lognormal = {
      s2 <- .bt_R2_conditional_scales(ranges$precision)[[2L]]
      exp(c(ranges$location[[1L]] - stats::qnorm(p / 2, lower.tail = FALSE) * s2,
            ranges$location[[2L]] + stats::qnorm(p / 2, lower.tail = FALSE) * s2))
    },
    gamma = c(stats::qgamma(p / 2, law$shape, rate = ranges$rate[[2L]]),
              stats::qgamma(p / 2, law$shape, rate = ranges$rate[[1L]], lower.tail = FALSE))
  )), error = function(e) c(NA_real_, NA_real_))
  if(length(box) != 2L || anyNA(box)){
    return(list(box = support, tail = 0))
  }
  box <- c(max(support[[1L]], box[[1L]]), min(support[[2L]], box[[2L]]))
  if(!(box[[1L]] <= box[[2L]])){
    return(list(box = support, tail = 0))
  }
  tail <- row$tail + .bt_R2_conditional_mass(law, row, -Inf, box[[1L]]) + .bt_R2_conditional_mass(law, row, box[[2L]], Inf)

  list(box = box, tail = min(1, tail))
}

# A member of the conditional law 'law': its family at the middle of the
# parameter box of its narrowest row, as a numeric prior; NULL without rows.
.bt_R2_conditional_member <- function(law){

  if(length(law$rows) == 0L){
    return(NULL)
  }
  row <- law$rows[[which.max(vapply(law$rows, `[[`, numeric(1), "level"))]]
  middle <- function(range) range[[1L]] / 2 + range[[2L]] / 2
  ranges <- row$ranges
  truncation <- as.list(law$truncation)
  tryCatch(switch(
    law$family,
    location_scale = {
      scale <- 1 / sqrt(middle(ranges$precision))
      location <- if(law$truncation[[1L]] == 0 || law$truncation[[2L]] == 0) 0 else middle(ranges$location)
      if(identical(law$standard, "t")) prior("t", list(location, scale, law$df), truncation = truncation) else
        prior("normal", list(location, scale), truncation = truncation)
    },
    lognormal = prior("lognormal", list(middle(ranges$location), 1 / sqrt(middle(ranges$precision)))),
    gamma = prior("gamma", list(law$shape, middle(ranges$rate)))
  ), error = function(e) NULL)
}

# The parameter boxes of the conditional law 'law' with resolved parameters
# (each list(expr, leaves)): per level of .bt_R2_conditional_levels, the
# boxes of the leaves of each parameter at that level (.bt_R2_leaf_box()) and
# the enclosures of the parameters' doubles over them, list(level, tail = <the
# exclusion mass of the leaves' boxes and their 'extra'>, ranges = <named by
# parameter>); a level whose enclosure of a parameter is undefined, not
# finite or has a non-finite intermediate, or of a precision or rate not
# positive, is left out.
.bt_R2_conditional_rows <- function(law){

  rows <- list()
  for(level in .bt_R2_conditional_levels){
    tail <- 0
    ranges <- list()
    for(name in names(law$parameters)){
      parameter <- law$parameters[[name]]
      names <- .bt_R2_expression_leaves(parameter$expr, parameter$leaves)
      boxes <- lapply(parameter$leaves[names], .bt_R2_leaf_box, p = level / max(1L, length(names)))
      tail <- tail + sum(vapply(boxes, `[[`, numeric(1), "tail")) +
        sum(vapply(parameter$leaves[names], `[[`, numeric(1), "extra"))
      evaluated <- .bt_R2_evaluate(parameter$expr, lapply(boxes, `[[`, "box"), parameter$leaves[names])
      iv <- evaluated$iv
      if(evaluated$infinite || isTRUE(iv$nan) || !is.finite(iv$lo) || !is.finite(iv$hi) ||
         (name %in% c("precision", "rate") && !(iv$lo > 0))){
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

# ---------------------------------------------------------------------------
# Evaluation of a resolved expression (numbers, leaf symbols and operations)
# over a box of its leaves: the enclosure of its value, whether an
# intermediate (any subexpression but the expression itself, leaves
# included) is bad, and whether one surely is on the whole box (its
# enclosure lies within the subnormal band or beyond the largest double, or
# it is a constant); 'infinite': whether an intermediate can be undefined or
# not finite.
.bt_R2_evaluate <- function(expr, box, leaves){

  flags <- new.env(parent = emptyenv())
  flags$bad <- FALSE
  flags$surely <- FALSE
  flags$infinite <- FALSE
  N <- .bt_R2_normal_min
  check <- function(iv, constant){
    if(isTRUE(iv$nan)){
      flags$bad <- TRUE
      flags$infinite <- TRUE
      if(constant) flags$surely <- TRUE
      return(invisible())
    }
    zero <- iv$exact && iv$lo == 0 && iv$hi == 0
    band <- !zero && iv$lo < N && iv$hi > -N
    over <- !is.finite(iv$lo) || !is.finite(iv$hi)
    if(over) flags$infinite <- TRUE
    if(band || over){
      flags$bad <- TRUE
      if(constant || (band && abs(iv$lo) < N && abs(iv$hi) < N) || iv$lo == Inf || iv$hi == -Inf){
        flags$surely <- TRUE
      }
    }
  }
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
      for(arg in args) check(arg$iv, arg$constant)
    }
    list(iv = .bt_iv_apply(operation, lapply(args, `[[`, "iv")),
         constant = all(vapply(args, `[[`, logical(1), "constant")))
  }
  root <- walk(expr)
  if(isTRUE(root$iv$nan)){
    flags$bad <- TRUE
    if(root$constant) flags$surely <- TRUE
  }

  list(iv = root$iv, bad = flags$bad, surely = flags$surely, constant = root$constant, infinite = flags$infinite)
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
# by branch>), or list(kind = "undecided", reason = ).
.bt_R2_node_law <- function(components, choice = NULL){
  list(kind = "law", choice = choice, components = components)
}

.bt_R2_node_undecided <- function(reason){
  list(kind = "undecided", reason = reason)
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
    return(.bt_R2_node_undecided("a node whose point prior is not one established number"))
  }
  if(.bt_R2_numeric_continuous_prior(prior)){
    return(leaf(prior))
  }
  marginal <- .bt_R2_multiplier_marginal_prior(prior)
  if(!is.null(marginal)){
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
      # quotient, and the underflow of the Gamma variables)
      return(leaf(marginal, ulps = K + 2L, extra = sum(stats::pgamma(.bt_R2_normal_min, alpha, 1))))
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
  }else "a node whose prior does not establish its law")
}

# The law of the node 'node' whose scalar continuous prior 'prior' has
# expression parameters (the node drawn independently of the other priors
# but 'dep' and its parameters' nodes): a conditional leaf (.bt_R2_leaf())
# with the family that JAGS draws it from given the doubles of its
# parameters, written as the prior syntax writes them (.JAGS_prior.simple()):
# a normal or t prior (Cauchy is t with one degree of freedom) by its
# location and its precision 1 / pow(scale, 2), the degrees of freedom a
# number, on its natural range or, centred at zero, truncated at zero; a
# lognormal prior by its location and the precision of its log scale; a gamma
# prior by its numeric shape and its rate, an exponential prior by its rate
# (shape 1); the last two on their natural range. The parameters are resolved
# with the expression (.bt_R2_conditional_resolve()). NULL for any other
# prior, family or truncation.
.bt_R2_conditional_law <- function(prior, dep, node){

  owner <- if(length(dep) == 1L && !is.na(dep)) dep else node
  if(!is.prior.simple(prior) || is.prior.mixture(prior) || is.prior.point(prior) || !.is_prior_expression(prior) ||
     length(owner) != 1L || is.na(owner)){
    return(NULL)
  }
  parameters <- tryCatch(.prior_expression_to_character(prior)$parameters, error = function(e) NULL)
  truncation <- c(prior$truncation[["lower"]], prior$truncation[["upper"]])
  if(is.null(parameters) || !is.numeric(truncation) || length(truncation) != 2L || anyNA(truncation)){
    return(NULL)
  }
  # (a number, or the expression as JAGS reads it)
  read <- function(value){
    if(is.numeric(value)) return(if(length(value) == 1L && is.finite(value)) value)
    if(is.character(value) && length(value) == 1L) tryCatch(.bt_R2_multiplier_parse(value), error = function(e) NULL)
  }
  number <- function(value) is.numeric(value) && length(value) == 1L && is.finite(value)
  precision <- function(scale) read(tryCatch(.JAGS_parameter_to_precision(scale), error = function(e) NULL))
  default <- isTRUE(.is_prior_default_range(prior))
  family <- prior$distribution
  law <- switch(
    family,
    normal = ,
    t = {
      t_prior <- identical(family, "t")
      location <- parameters[[if(t_prior) "location" else "mean"]]
      df <- if(t_prior) parameters[["df"]] else Inf
      at_zero <- isTRUE(all(truncation == c(0, Inf))) || isTRUE(all(truncation == c(-Inf, 0)))
      if((number(df) || (!t_prior && identical(df, Inf))) && df > 0 &&
         (default || (at_zero && isTRUE(location == 0)))){
        list(family = "location_scale", standard = if(t_prior) "t" else "normal", df = df,
             parameters = list(location = read(location), precision = precision(parameters[[if(t_prior) "scale" else "sd"]])))
      }
    },
    lognormal = if(default){
      list(family = "lognormal", standard = "normal", df = Inf,
           parameters = list(location = read(parameters[["meanlog"]]), precision = precision(parameters[["sdlog"]])))
    },
    gamma = ,
    exp = {
      shape <- if(identical(family, "exp")) 1 else parameters[["shape"]]
      if(default && number(shape) && shape > 0){
        list(family = "gamma", shape = shape, parameters = list(rate = read(parameters[["rate"]])))
      }
    },
    NULL
  )
  if(is.null(law) || any(vapply(law$parameters, is.null, logical(1)))){
    return(NULL)
  }
  law$truncation <- truncation
  law$resolved <- FALSE

  .bt_R2_leaf_law(.bt_R2_leaf(conditional = law, dep = owner, name = node))
}

# The conditional leaf 'leaf' (.bt_R2_conditional_law()) with its parameters
# resolved in the compilation context 'context' (.bt_R2_resolve(), one
# branch each, below the depth 'depth'), their dependencies ('param_deps')
# and parameter boxes ('rows', .bt_R2_conditional_rows()); or why its law is
# not established: a parameter whose law is not, a precision or rate that is
# not established to be positive with probability one, or parameters that are
# not finite (positive) doubles on any box of their nodes.
.bt_R2_conditional_resolve <- function(leaf, context, depth){

  law <- leaf$conditional
  text <- function(expr) gsub("`", "", paste(deparse(expr), collapse = " "), fixed = TRUE)
  written <- vapply(Filter(Negate(is.numeric), law$parameters), text, character(1))
  parameters <- list()
  for(name in names(law$parameters)){
    value <- law$parameters[[name]]
    if(is.numeric(value)){
      parameters[[name]] <- list(expr = value, leaves = list())
      next
    }
    nested <- .bt_R2_resolve(value, context, depth + 1L)
    if(!is.null(nested$undecided)){
      return(paste0("a node whose prior's parameter '", text(value), "' is an expression of ",
                    paste0("'", names(nested$undecided), "', which is ", nested$undecided, collapse = ", and of ")))
    }
    if(length(nested$assignments) != 1L){
      return(paste0("a node whose prior's parameter '", text(value), "' has several branches"))
    }
    parameters[[name]] <- nested$assignments[[1L]]
  }
  states <- lapply(parameters, function(parameter) .bt_R2_real_state(parameter$expr, parameter$leaves))
  positive <- intersect(names(states), c("precision", "rate"))
  if(!all(vapply(states, function(state) isTRUE(state$known), logical(1))) ||
     !all(vapply(states[positive], function(state) isFALSE(state$zero) && state$iv$lo >= 0, logical(1)))){
    return("a node whose prior's parameters are not established to be valid")
  }
  law$parameters <- parameters
  law$param_deps <- Reduce(function(x, state) if(anyNA(x) || anyNA(state$deps)) NA_character_ else
    union(x, state$deps), states, character())
  law$rows <- .bt_R2_conditional_rows(law)
  law$resolved <- TRUE
  if(length(law$rows) == 0L){
    return(paste0("a node whose prior's parameters (", paste0("'", written, "'", collapse = ", "), ") are not finite",
                  if(length(positive) > 0L) " positive", " doubles on any box of their nodes"))
  }
  leaf$conditional <- law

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
# is at most .bt_R2_tau (.bt_R2_guard_expression()), NA otherwise (also for a
# component of nodes of the model or a conditional law, which need the
# compilation context).
.bt_R2_components_zero <- function(components){

  if(is.null(components) || length(components) == 0L){
    return(NA)
  }
  flags <- vapply(components, function(component){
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
    mass <- .bt_R2_guard_expression(component$expr, component$leaves)$mass
    if(mass <= .bt_R2_tau) FALSE else NA
  }, logical(1))

  if(any(flags %in% TRUE)) TRUE else if(anyNA(flags)) NA else FALSE
}

# ---------------------------------------------------------------------------
# The representability guard.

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

# Whether a factor is bad on the box 'box': a bad intermediate, or a value of
# magnitude below 'threshold' (a numerator) or, for a denominator, below the
# smallest normal, above 'threshold' or not finite. Returns list(bad, surely).
.bt_R2_guard_check <- function(factor, box, leaves, threshold, denominator){

  evaluated <- .bt_R2_evaluate(factor, box, leaves)
  iv <- evaluated$iv
  if(isTRUE(iv$nan)){
    return(list(bad = TRUE, surely = evaluated$surely))
  }
  bad <- evaluated$bad
  surely <- evaluated$surely
  if(denominator){
    low <- .bt_R2_normal_min
    if((iv$lo < low && iv$hi > -low) || iv$hi > threshold || iv$lo < -threshold){
      bad <- TRUE
      if((abs(iv$lo) < low && abs(iv$hi) < low) || iv$lo > threshold || iv$hi < -threshold) surely <- TRUE
    }
  }else if(iv$lo < threshold && iv$hi > -threshold){
    bad <- TRUE
    if(abs(iv$lo) < threshold && abs(iv$hi) < threshold) surely <- TRUE
  }

  list(bad = bad, surely = surely)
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

# An upper bound on the probability that the factor 'factor' of the single
# leaf 'leaf' (named 'name') is bad (.bt_R2_guard_check()), by branch and
# bound over the support of the leaf (tier b of the header of this file):
# the box of largest probability is checked next; a bad box is split unless
# it is surely bad, negligible (at most 'budget' / 1e4) or cannot be split,
# and then counts with its probability. The search stops once the count
# exceeds 'budget', once the count and the unchecked boxes together are at
# most 'budget', or after 'max_boxes' checks (the unchecked boxes counted).
# A conditional leaf is searched given the parameter box of each of its rows
# ('row': the probabilities given those parameters), its exclusion mass
# added.
.bt_R2_guard_bnb <- function(factor, name, leaf, threshold, denominator, budget, max_boxes = 1500L, row = NULL){

  leaves <- stats::setNames(list(leaf), name)
  check <- function(box) .bt_R2_guard_check(factor, stats::setNames(list(box), name), leaves, threshold, denominator)
  if(!is.null(leaf$points)){
    bad <- vapply(unique(leaf$points), function(point) check(c(point, point))$bad, logical(1))
    return(if(any(bad)) 1 else 0)
  }
  if(!is.null(leaf$conditional) && is.null(row)){
    # (given the parameter box of each row with its exclusion mass, the
    # smallest bound over the rows)
    best <- 1
    for(row in Filter(function(row) row$tail <= budget, leaf$conditional$rows)){
      best <- min(best, row$tail + .bt_R2_guard_bnb(factor, name, leaf, threshold, denominator, budget - row$tail,
                                                    max_boxes, row = row))
      if(best <= budget / 4) break
    }
    return(best)
  }
  support <- .bt_R2_leaf_support(leaf)
  boxes <- list(support)
  masses <- .bt_R2_law_mass(leaf, support[[1L]], support[[2L]], row)
  bad <- 0
  evaluations <- 0L
  repeat{
    if(length(boxes) == 0L || bad + sum(masses) <= budget || bad > budget || evaluations >= max_boxes){
      return(bad + sum(masses))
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
      next
    }
    for(child in list(c(box[[1L]], split), c(split, box[[2L]]))){
      child_mass <- .bt_R2_law_mass(leaf, child[[1L]], child[[2L]], row)
      if(child_mass > 0){
        boxes[[length(boxes) + 1L]] <- child
        masses <- c(masses, child_mass)
      }
    }
  }
}

# An upper bound on the probability that the factor 'factor' (of the leaves
# 'leaves') is bad (.bt_R2_guard_check()) with the threshold 'threshold':
# none for an expression whose enclosure over the whole support is clean
# (tier a), by branch and bound for a factor of one leaf (tier b), for a
# numerator that is a sum of two operands of one sign by its operands
# (.bt_R2_guard_sum()), and 1 otherwise; plus the probability 'extra' of its
# leaves.
.bt_R2_guard_factor <- function(factor, leaves, threshold, denominator, budget){

  names <- .bt_R2_expression_leaves(factor, leaves)
  factor_leaves <- leaves[names]
  extra <- sum(vapply(factor_leaves, `[[`, numeric(1), "extra"))
  whole <- .bt_R2_guard_check(factor, .bt_R2_support_box(factor_leaves), factor_leaves, threshold, denominator)
  if(!whole$bad){
    return(min(1, extra))
  }
  if(whole$surely){
    return(1)
  }
  if(length(names) != 1L){
    # (the bounds of the operands include the probability 'extra' of their leaves)
    mass <- .bt_R2_guard_boxed(factor, factor_leaves, threshold, denominator)
    if(!denominator) mass <- min(mass, .bt_R2_guard_sum(factor, factor_leaves, threshold))
    return(min(1, mass))
  }

  min(1, extra + .bt_R2_guard_bnb(factor, names, factor_leaves[[1L]], threshold, denominator, budget))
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
# (.bt_R2_law_density_sup()); a sign, parentheses and the addition of a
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
    density <- tryCatch(suppressWarnings({
      log_C <- if(.is_prior_default_range(leaf$prior)) 0 else .prior_simple_log_C(leaf$prior)
      .bt_R2_law_density_sup(leaf$prior, support[[1L]], support[[2L]], log_C)
    }), error = function(e) Inf)
    return(if(length(density) == 1L && !is.na(density)) density * (1 + 2^-40) else Inf)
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
    return(list(E = (.bt_R2_ulps_draw + leaf$ulps) * ulp(magnitude(iv)), iv = iv))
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

# Whether the enclosure 'iv' of a factor is bad with the threshold
# 'threshold' (.bt_R2_guard_check(), without its intermediates).
.bt_R2_root_bad <- function(iv, threshold, denominator){

  if(isTRUE(iv$nan)){
    return(TRUE)
  }
  if(denominator){
    low <- .bt_R2_normal_min
    return((iv$lo < low && iv$hi > -low) || !is.finite(iv$lo) || !is.finite(iv$hi) || iv$hi > threshold ||
             iv$lo < -threshold)
  }

  iv$lo < threshold && iv$hi > -threshold
}

# An upper bound on the probability that the factor 'factor' of several
# leaves is bad with the threshold 'threshold' (.bt_R2_guard_check()), by
# its operation and operands (tier c of the header of this file): a sign,
# parentheses or abs() leave the factor's magnitude to their operand; else
# the probability that an operand is bad (its double below the smallest
# normal, or below the magnitude whose image under a square root or a
# positive power reaches the threshold, or with a bad intermediate,
# .bt_R2_guard_expression()) plus, for the boxes of the leaves at one of the
# levels .bt_R2_box_levels (.bt_R2_leaf_box(), the smallest bound over the
# levels), the probability that a leaf leaves its box and that of a bad
# result of good operands in their boxes: none when the operation of the good
# parts of their enclosures is not bad, and for a sum or difference of
# independent operands a and b, whose double is bad only when |a + b| < m' +
# e_a + e_b (m' the threshold, or the smallest normal for a denominator, two
# doubles up; e_a and e_b the errors of the operands' doubles in the boxes,
# .bt_R2_abs_error()), at most 2 (m' + e_a + e_b) times the bound on the
# density of either operand (.bt_R2_density_bound()). 1 otherwise.
.bt_R2_guard_boxed <- function(factor, leaves, threshold, denominator){

  operation <- .bt_R2_operation(factor)
  if(is.null(operation)){
    return(1)
  }
  operands <- as.list(factor)[-1L]
  if(operation %in% c("(", "abs") || (operation %in% c("+", "-") && length(operands) == 1L)){
    return(.bt_R2_guard_factor(operands[[1L]], leaves, threshold, denominator, .bt_R2_tau))
  }
  N <- .bt_R2_normal_min
  # (the magnitude below which an operand counts as bad)
  limits <- rep(N, length(operands))
  if(!denominator){
    exponent <- if(identical(operation, "sqrt")) 2 else if(operation %in% c("^", "pow") &&
                                                            is.numeric(operands[[2L]]) && operands[[2L]] > 0){
      1 / operands[[2L]]
    }
    if(!is.null(exponent)) limits[[1L]] <- max(N, threshold^exponent * (1 + 2^-40))
  }
  # (each operand's mass is bounded at the binary exponent of its limit)
  limits <- 2^log2(limits)
  operand_mass <- 0
  operand_leaves <- lapply(operands, .bt_R2_expression_leaves, leaves = leaves)
  for(i in seq_along(operands)){
    if(length(operand_leaves[[i]]) == 0L){
      evaluated <- .bt_R2_evaluate(operands[[i]], list(), list())
      iv <- evaluated$iv
      if(evaluated$bad || isTRUE(iv$nan) || !is.finite(iv$lo) || !is.finite(iv$hi) ||
         !(.bt_iv_is_zero(iv) || iv$lo >= limits[[i]] || iv$hi <= -limits[[i]])){
        return(1)
      }
    }else{
      operand_mass <- operand_mass + .bt_R2_guard_expression(operands[[i]], leaves, log2(limits[[i]]))$mass
    }
  }
  if(operand_mass >= 1){
    return(1)
  }
  names <- .bt_R2_expression_leaves(factor, leaves)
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
    if(any(vapply(ivs, function(iv) isTRUE(iv$nan) || !is.finite(iv$lo) || !is.finite(iv$hi), logical(1)))){
      next
    }
    parts <- lapply(seq_along(ivs), function(i) .bt_iv_outside(ivs[[i]], limits[[i]]))
    if(any(lengths(parts) == 0L)){
      next
    }
    choices <- as.matrix(expand.grid(lapply(parts, seq_along)))
    results <- lapply(seq_len(nrow(choices)), function(r){
      .bt_iv_apply(operation, lapply(seq_along(parts), function(i) parts[[i]][[choices[r, i]]]))
    })
    if(any(vapply(results, .bt_R2_root_bad, logical(1), threshold = threshold, denominator = denominator))){
      # (a sum of independent operands near zero, its other ends good)
      if(!independent_sum || !is.finite(density) || any(vapply(results, function(iv){
        isTRUE(iv$nan) || (denominator && !(is.finite(iv$lo) && is.finite(iv$hi) && max(abs(c(iv$lo, iv$hi))) <= threshold))
      }, logical(1)))){
        next
      }
      errors <- vapply(seq_along(operands), function(i){
        .bt_R2_abs_error(operands[[i]], box[operand_leaves[[i]]], leaves[operand_leaves[[i]]])$E
      }, numeric(1))
      radius <- .bt_double_steps(if(denominator) N else threshold, 2L, TRUE) + sum(errors)
      mass <- mass + 2 * radius * density * (1 + 2^-40)
    }
    best <- min(best, mass)
  }

  min(1, operand_mass + best)
}

# An upper bound on the probability that the sum 'factor' of two operands
# that cannot have opposite signs (their enclosures over the support of the
# leaves 'leaves') is bad with the threshold 'threshold'; 1 for any other
# factor. The rounded sum of two such doubles is at least as large in
# magnitude as each of them, so the sum is bad only when one operand is below
# the threshold or has a bad intermediate, or the other operand is not a
# normal double or has a bad intermediate: the smaller of the two unions
# (.bt_R2_guard_expression() of each operand).
.bt_R2_guard_sum <- function(factor, leaves, threshold){

  if(!identical(.bt_R2_operation(factor), "+") || length(factor) != 3L){
    return(1)
  }
  operands <- list(factor[[2L]], factor[[3L]])
  ivs <- lapply(operands, function(operand){
    names <- .bt_R2_expression_leaves(operand, leaves)
    .bt_R2_evaluate(operand, .bt_R2_support_box(leaves[names]), leaves[names])$iv
  })
  if(any(vapply(ivs, function(iv) isTRUE(iv$nan), logical(1))) ||
     !(all(vapply(ivs, `[[`, numeric(1), "lo") >= 0) || all(vapply(ivs, `[[`, numeric(1), "hi") <= 0))){
    return(1)
  }
  normal <- vapply(operands, function(operand) .bt_R2_guard_expression(operand, leaves)$mass, numeric(1))
  small <- vapply(operands, function(operand) .bt_R2_guard_expression(operand, leaves, log2(threshold))$mass,
                  numeric(1))

  min(1, small[[1L]] + normal[[2L]], small[[2L]] + normal[[1L]])
}

# The magnitude of a constant factor (the smallest, or for a denominator the
# largest, over its enclosure); NA when it is not a normal double.
.bt_R2_guard_constant <- function(factor, denominator){

  evaluated <- .bt_R2_evaluate(factor, list(), list())
  iv <- evaluated$iv
  if(evaluated$bad || isTRUE(iv$nan) || !is.finite(iv$lo) || !is.finite(iv$hi) ||
     (iv$lo < .bt_R2_normal_min && iv$hi > -.bt_R2_normal_min)){
    return(NA_real_)
  }
  magnitudes <- abs(c(iv$lo, iv$hi))

  if(denominator) max(magnitudes) else min(magnitudes)
}

# An upper bound on the probability that the double-precision value of the
# resolved coefficient expression 'expr' (of the leaves 'leaves') is below
# 2^'log2_threshold' in magnitude (by default not a normal double), or has a
# bad intermediate, where its real value is nonzero (the header of this
# file): the union bound over its top-level factors, with the binary exponent
# of the thresholds split evenly between the factors that are not constants
# (and for two such factors, unevenly as well); tier (a) or (b) for an
# expression of one factor. Returns list(mass, factor = <the worst factor>).
.bt_R2_guard_expression <- function(expr, leaves, log2_threshold = -1021){

  tau <- .bt_R2_tau
  parts <- .bt_R2_guard_factors(expr)
  factors <- c(parts$numerators, parts$denominators)
  inverted <- rep(c(FALSE, TRUE), c(length(parts$numerators), length(parts$denominators)))
  factor_leaves <- lapply(factors, .bt_R2_expression_leaves, leaves = leaves)
  if(length(factors) == 1L){
    return(list(mass = .bt_R2_guard_factor(expr, leaves, 2^log2_threshold, FALSE, tau), factor = expr))
  }
  random <- lengths(factor_leaves) > 0L
  constant_log2 <- 0
  for(i in which(!random)){
    magnitude <- .bt_R2_guard_constant(factors[[i]], inverted[[i]])
    if(is.na(magnitude)){
      return(list(mass = 1, factor = factors[[i]]))
    }
    constant_log2 <- constant_log2 + if(inverted[[i]]) -max(0, log2(magnitude)) else min(0, log2(magnitude))
  }
  k <- sum(random)
  available <- min(0, log2_threshold - constant_log2)
  if(k == 0L){
    return(list(mass = if(constant_log2 >= log2_threshold) 0 else 1, factor = expr))
  }
  splits <- list(rep(1 / k, k))
  if(k == 2L){
    splits <- c(splits, lapply(c(0.05, 0.25, 0.75, 0.95), function(f) c(f, 1 - f)))
  }
  best <- list(mass = Inf, factor = expr)
  for(fractions in splits){
    masses <- numeric(k)
    for(j in seq_len(k)){
      i <- which(random)[[j]]
      exponent <- available * fractions[[j]]
      threshold <- if(inverted[[i]]) 2^(-exponent) else 2^exponent
      masses[[j]] <- .bt_R2_guard_factor(factors[[i]], leaves, threshold, inverted[[i]], tau)
    }
    if(sum(masses) < best$mass){
      best <- list(mass = sum(masses), factor = factors[[which(random)[[which.max(masses)]]]])
    }
    if(best$mass <= tau){
      break
    }
  }

  best
}

# Whether the value of the resolved expression 'expr' (of the leaves
# 'leaves') is established to vary, in the reals and in double precision: two
# choices of the probe boxes of its leaves (.bt_R2_leaf_probe_boxes(), at most
# 64 choices) give disjoint enclosures, each choice having positive
# probability: the leaves are distinct draws (their own priors 'dep'
# differ), drawn independently or, for a conditional leaf, from a family
# with a positive density on the inside of its support whatever its
# parameters, so that a box of positive probability of the other leaves
# keeps positive probability with it.
.bt_R2_guard_varies <- function(expr, leaves){

  names <- .bt_R2_expression_leaves(expr, leaves)
  if(length(names) == 0L || length(names) > 6L){
    return(FALSE)
  }
  deps <- lapply(leaves[names], `[[`, "dep")
  if(length(names) > 1L && (anyNA(unlist(deps)) || anyDuplicated(unlist(deps)))){
    return(FALSE)
  }
  m <- min(5L, max(2L, floor(64^(1 / length(names)) + 1e-9)))
  boxes <- lapply(leaves[names], .bt_R2_leaf_probe_boxes, m = m)
  if(any(vapply(boxes, is.null, logical(1)))){
    return(FALSE)
  }
  choices <- as.matrix(expand.grid(lapply(boxes, seq_along)))
  enclosures <- lapply(seq_len(nrow(choices)), function(r){
    box <- stats::setNames(lapply(seq_along(names), function(j) boxes[[j]][[choices[r, j]]]), names)
    .bt_R2_evaluate(expr, box, leaves[names])$iv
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

# The guard of the coefficient of a term whose role counts in the design
# (.bt_R2_dilution_design(): an offset, "constant", or a compulsory
# direction, "compulsory"): its prior 'prior' (without the multiplier) times
# its multiplier 'multiplier' (numbers, the text of an expression, or NULL)
# in the compilation context 'context', the coefficient being the node
# 'entry'. NULL when the double-precision value is certified to have the
# role with prior probability above 1 - .bt_R2_tau (the header of this
# file); otherwise list(reason = <why, naming the quantity and its scale>).
# Rebuilds replay the fitted roles and are not checked again.
.bt_R2_dilution_coefficient_guard <- function(prior, multiplier, context, entry, role){

  if(is.null(context) || isTRUE(context$legacy) || !is.null(context$stored)){
    return(NULL)
  }
  coefficient <- .bt_R2_prior_node_law(prior, .bt_R2_multiplier_entry_deps(entry, prior), node = entry)
  if(identical(coefficient$kind, "undecided")){
    return(list(reason = paste0("the law of its coefficient's prior is not established in double precision (",
                                sub("^a node whose ", "", coefficient$reason), ")")))
  }
  quantity <- paste0("the coefficient of the term (its prior's draw", if(!is.null(multiplier)) paste0(
    " times its multiplier '", paste(format(multiplier, digits = 15), collapse = "', '"), "'"), ")")
  multipliers <- if(is.null(multiplier)) list(NULL) else if(is.numeric(multiplier)) as.list(unique(multiplier)) else
    list(.bt_R2_multiplier_parse(multiplier))
  context$given_laws <- list(.bt_coefficient = coefficient)
  for(m in multipliers){
    expr <- if(is.null(m)) quote(.bt_coefficient) else call("*", if(is.numeric(m)) m else call("(", m),
                                                             quote(.bt_coefficient))
    resolved <- .bt_R2_resolve(expr, context)
    if(".bt_coefficient" %in% names(resolved$undecided)){
      # (the parameters of the coefficient's prior)
      return(list(reason = paste0("the law of its coefficient's prior is not established in double precision (",
                                  sub("^a node whose ", "", resolved$undecided[[".bt_coefficient"]]), ")")))
    }
    if(!is.null(resolved$undecided)){
      return(list(reason = paste0(quantity, " is an expression of ", paste0(
        "'", names(resolved$undecided), "', which is ", resolved$undecided, collapse = ", and of "))))
    }
    worst <- list(mass = 0)
    for(assignment in resolved$assignments){
      result <- .bt_R2_guard_expression(assignment$expr, assignment$leaves)
      if(result$mass > worst$mass){
        worst <- c(result, list(leaves = assignment$leaves))
      }
    }
    if(worst$mass > .bt_R2_tau){
      return(list(reason = .bt_R2_guard_reason(quantity, worst)))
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
