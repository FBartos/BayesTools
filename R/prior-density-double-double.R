# ---- double-double enclosures of support-end images ---------------------------
#
# The image of a support end that is no double (log(3), exp(log(c) / 2),
# (o + s b)^n, the end of a mixture component) is enclosed in an interval much
# narrower than a double, so that the side of a queried double against it is
# decided (.prior_density_ordinate_end_side()) where the rounding of ordinary
# double arithmetic leaves it open. An enclosure is a midpoint and a radius:
# 'terms', an expansion of at most two doubles (nonoverlapping, the larger
# last, as the error-free arithmetic above produces), whose exact sum is the
# midpoint, and 'radius', a double that bounds the distance of the enclosed
# number from it. Every operation returns such an enclosure of its exact result
# over the enclosures of its arguments, or NULL where it does not apply; NULL
# propagates, and the caller then falls back to the coarser enclosures.
#
# Rigour. Sums and products of expansions are exact (.prior_exact_two_sum(),
# Dekker's TwoProduct in .prior_exact_expansion_scale()); truncating an exact
# expansion to its two largest terms moves the rest into the radius. Division,
# square roots, exp and log are bounded a posteriori from exact residuals or
# from an enclosure of the inverse function: x / j by the residual
# x - q j, sqrt(x) by |x - s^2| / s, 1 / x by |1 - q x| / |x|, exp by its
# Taylor remainder and the error of the double-double ln 2, log(x) by
# |x - exp(y)| / min(x, exp(y)) with exp(y) enclosed. The propagated radius of
# an argument uses a Lipschitz bound of the operation over the argument's
# enclosure. Radii are computed in double arithmetic with at most a few dozen
# roundings each, so every radius is rounded up by .prior_dd_up(): a relative
# 2^-45 and an absolute 2^-1000 for terms that underflow.
#
# Range. TwoProduct is exact only where no partial product leaves the normal
# range: every enclosure keeps its largest term within [2^-300, 2^300] (or is
# exactly 0) and flushes a lower term below 2^-450 into the radius (a relative
# 2^-150), so that the products of two terms stay above 2^-900 with errors
# above 2^-1006. An end outside this range is not enclosed (NULL).
#
# Accuracy (verified against mpmath at 50 digits over the operations' domains,
# tests/testthat/test-prior-density-double-double.R): radii stay below a
# relative 2^-90 for the compositions that occur (affine maps, products,
# integer powers, square roots, exp and log, and o + w log(b),
# exp(log(c) / 2), (log b)^2, (o + s b)^n), and the exact value lies inside.

.prior_dd_up <- function(x, inexact = TRUE){
  if(inexact) x * (1 + 2^-45) + 2^-1000 else 0
}

# An enclosure of the exact sum of the expansion 'terms' with the radius
# 'radius' (see above); NULL outside the range.
.prior_dd <- function(terms, radius = 0){

  terms <- terms[terms != 0]
  if(any(!is.finite(terms)) || !is.finite(radius) || radius < 0){
    return(NULL)
  }
  if(length(terms) > 1L){
    # renormalized to hi + lo: hi the rounded sum, lo the rounded sum of the
    # exact residual, and the exact rest in the radius (the two largest terms
    # of a sparse expansion can carry fewer than 106 bits)
    high <- sum(terms)
    residual <- .prior_exact_expansion_sum(terms, -high)
    low <- if(length(residual) == 0L) 0 else sum(residual)
    rest <- if(low == 0) residual else .prior_exact_expansion_sum(residual, -low)
    if(length(rest) > 0L){
      radius <- .prior_dd_up(radius + sum(abs(rest)))
    }
    terms <- c(low, high)
    terms <- terms[terms != 0]
  }
  small <- abs(terms) < 2^-450
  if(any(small)){
    radius <- .prior_dd_up(radius + sum(abs(terms[small])))
    terms <- terms[!small]
  }
  if(length(terms) > 0L && (max(abs(terms)) < 2^-300 || max(abs(terms)) > 2^300)){
    return(NULL)
  }
  list(terms = terms, radius = radius)
}

# The double 'x' (exact) as an enclosure.
.prior_dd_number <- function(x){

  if(!is.numeric(x) || length(x) != 1L || !is.finite(x)) NULL else .prior_dd(x)
}

# An upper bound of the absolute value of every number in the enclosure 'x',
# and a lower bound (0 where the enclosure contains 0).
.prior_dd_upper_magnitude <- function(x){
  .prior_dd_up(sum(abs(x$terms)) + x$radius)
}
.prior_dd_lower_magnitude <- function(x){

  terms <- abs(x$terms)
  if(length(terms) == 0L){
    return(0)
  }
  lower <- (max(terms) - sum(terms[-which.max(terms)])) * (1 - 2^-50) - .prior_dd_up(x$radius)
  max(lower, 0)
}

# The sign of the enclosure 'x' where it does not contain 0, and 0 otherwise.
.prior_dd_sign <- function(x){

  if(.prior_dd_lower_magnitude(x) <= 0) 0 else sign(x$terms[which.max(abs(x$terms))])
}

.prior_dd_add <- function(x, y){

  if(is.null(x) || is.null(y)){
    return(NULL)
  }
  .prior_dd(.prior_exact_expansion_sum(x$terms, y$terms),
            .prior_dd_up(x$radius + y$radius, x$radius > 0 || y$radius > 0))
}

.prior_dd_negate <- function(x){

  if(is.null(x)) NULL else list(terms = -x$terms, radius = x$radius)
}

# The exact product of two expansions (both within the range above).
.prior_dd_product_terms <- function(x, y){

  terms <- numeric()
  if(length(x) == 0L){
    return(terms)
  }
  for(b in y){
    terms <- .prior_exact_expansion_sum(terms, .prior_exact_expansion_scale(x, b))
  }
  terms
}

# x y: |x' y' - x y| <= |x| r_y + |y| r_x + r_x r_y.
.prior_dd_multiply <- function(x, y){

  if(is.null(x) || is.null(y)){
    return(NULL)
  }
  radius <- .prior_dd_up(sum(abs(x$terms)) * y$radius + sum(abs(y$terms)) * x$radius + x$radius * y$radius,
                        x$radius > 0 || y$radius > 0)
  .prior_dd(.prior_dd_product_terms(x$terms, y$terms), radius)
}

# x / j for a positive integer j <= 2^20: the quotient q = q1 + q2 with the
# exact residual x - q j, |x / j - q| = |x - q j| / j.
.prior_dd_divide_integer <- function(x, j){

  if(is.null(x)){
    return(NULL)
  }
  if(length(x$terms) == 0L){
    return(.prior_dd(numeric(), .prior_dd_up(x$radius / j, x$radius > 0)))
  }
  q1 <- sum(x$terms) / j
  residual <- .prior_exact_expansion_sum(x$terms, -.prior_exact_expansion_scale(q1, j))
  q2 <- if(length(residual) == 0L) 0 else sum(residual) / j
  if(q2 != 0){
    residual <- .prior_exact_expansion_sum(residual, -.prior_exact_expansion_scale(q2, j))
  }
  quotient <- .prior_exact_two_sum(q1, q2)
  .prior_dd(c(quotient$error, quotient$s),
            .prior_dd_up((sum(abs(residual)) + x$radius) / j, length(residual) > 0L || x$radius > 0))
}

# 1 / x for an enclosure that excludes 0: q = q1 + q2 with the exact residual
# 1 - q x, |1 / x - q| = |1 - q x| / |x|; over the enclosure,
# |1 / x' - 1 / x| <= r / (|x| - r)^2.
.prior_dd_reciprocal <- function(x){

  if(is.null(x)){
    return(NULL)
  }
  low <- .prior_dd_lower_magnitude(x)
  if(low <= 0){
    return(NULL)
  }
  q1 <- 1 / sum(x$terms)
  residual <- .prior_exact_expansion_sum(1, -.prior_exact_expansion_scale(x$terms, q1))
  q2 <- if(length(residual) == 0L) 0 else sum(residual) * q1
  if(q2 != 0){
    residual <- .prior_exact_expansion_sum(residual, -.prior_exact_expansion_scale(x$terms, q2))
  }
  quotient <- .prior_exact_two_sum(q1, q2)
  radius <- .prior_dd_up(sum(abs(residual)) / low + x$radius / (low * low), length(residual) > 0L || x$radius > 0)
  .prior_dd(c(quotient$error, quotient$s), radius)
}

# sqrt(x) for a positive enclosure: s = s1 + s2 with the exact residual
# x - s^2, |sqrt(x) - s| = |x - s^2| / (sqrt(x) + s) <= |x - s^2| / s; over
# the enclosure, |sqrt(x') - sqrt(x)| <= r / (2 sqrt(x - r)).
.prior_dd_sqrt <- function(x){

  if(is.null(x)){
    return(NULL)
  }
  low <- .prior_dd_lower_magnitude(x)
  if(low <= 0 || .prior_dd_sign(x) < 0){
    return(NULL)
  }
  s1 <- sqrt(sum(x$terms))
  square <- .prior_exact_two_product(s1, s1)
  residual <- .prior_exact_expansion_sum(x$terms, -c(square$error, square$p))
  s2 <- if(length(residual) == 0L) 0 else sum(residual) / (2 * s1)
  root <- .prior_exact_two_sum(s1, s2)
  terms <- c(root$error, root$s)
  terms <- terms[terms != 0]
  residual <- .prior_exact_expansion_sum(x$terms, -.prior_dd_product_terms(terms, terms))
  s_low <- (s1 - abs(s2)) * (1 - 2^-50)
  radius <- .prior_dd_up(sum(abs(residual)) / s_low + x$radius / (2 * sqrt(low) * (1 - 2^-50)),
                        length(residual) > 0L || x$radius > 0)
  .prior_dd(terms, radius)
}

# x^n for an integer n by binary powering (a negative n through the
# reciprocal of x^|n|).
.prior_dd_power <- function(x, n){

  if(is.null(x) || !is.finite(n) || n != round(n) || abs(n) > 1024){
    return(NULL)
  }
  if(n == 0){
    return(.prior_dd(1))
  }
  out <- NULL
  factor <- x
  remaining <- abs(n)
  while(remaining > 0){
    if(remaining %% 2 == 1){
      out <- if(is.null(out)) factor else .prior_dd_multiply(out, factor)
      if(is.null(out)) return(NULL)
    }
    remaining <- remaining %/% 2
    if(remaining > 0){
      factor <- .prior_dd_multiply(factor, factor)
      if(is.null(factor)) return(NULL)
    }
  }
  if(n < 0) .prior_dd_reciprocal(out) else out
}

# ln 2 = .prior_dd_ln2_terms[2] + .prior_dd_ln2_terms[1] + e with
# |e| <= 2^-110 (checked with mpmath: e = -1.95e-33 < 2^-109.6).
.prior_dd_ln2_terms <- c(0x1.abc9e3b39803fp-56, 0x1.62e42fefa39efp-1)
.prior_dd_ln2_error <- 2^-109

# exp(x): x = k ln 2 + r with k = round(x / ln 2) (|r| <= 0.35 + the error of
# ln 2), exp(r) = exp(r / 2^10)^(2^10) with the Taylor polynomial of degree 8
# of exp(r / 2^10) by Horner's rule (remainder |t|^9 / 9! e^|t|, |t| < 2^-11)
# and ten squarings; then 2^k exactly. Over the enclosure,
# |exp(x') - exp(x)| <= exp(x) (exp(r_x) - 1).
.prior_dd_exp <- function(x){

  if(is.null(x)){
    return(NULL)
  }
  if(length(x$terms) == 0L && x$radius == 0){
    # exp(0) = 1 exactly
    return(.prior_dd(1))
  }
  approximate <- sum(x$terms)
  if(abs(approximate) > 200){
    return(NULL)
  }
  k <- round(approximate / log(2))
  shift <- if(k == 0) numeric() else .prior_exact_expansion_scale(.prior_dd_ln2_terms, -k)
  reduced <- .prior_dd(.prior_exact_expansion_sum(x$terms, shift), .prior_dd_up(abs(k) * .prior_dd_ln2_error, k != 0))
  if(is.null(reduced)){
    return(NULL)
  }
  t <- list(terms = reduced$terms * 2^-10, radius = reduced$radius * 2^-10)
  t_max <- .prior_dd_upper_magnitude(t)
  if(t_max > 2^-9){
    return(NULL)
  }
  one <- .prior_dd(1)
  polynomial <- one
  for(j in 8:1){
    polynomial <- .prior_dd_add(one, .prior_dd_divide_integer(.prior_dd_multiply(t, polynomial), j))
    if(is.null(polynomial)) return(NULL)
  }
  remainder <- t_max^9 / 362880 * exp(t_max)
  polynomial$radius <- .prior_dd_up(polynomial$radius + remainder)
  for(i in 1:10){
    polynomial <- .prior_dd_multiply(polynomial, polynomial)
    if(is.null(polynomial)) return(NULL)
  }
  scaled <- list(terms = .prior_exact_ldexp(polynomial$terms, k), radius = .prior_exact_ldexp(polynomial$radius, k))
  scaled <- .prior_dd(scaled$terms, scaled$radius)
  if(is.null(scaled)){
    return(NULL)
  }
  if(x$radius > 0){
    scaled$radius <- .prior_dd_up(scaled$radius + .prior_dd_upper_magnitude(scaled) * expm1(x$radius) * (1 + 2^-45))
  }
  scaled
}

# log(x) for a positive enclosure: y = y0 + q, a Newton step from the double
# y0 = log(x) with exp(y0) enclosed, and the bound
# |log(x) - y| <= (|x - E| + r_E) / min(x, E - r_E) for the enclosure E of
# exp(y) (the mean value theorem); over the enclosure of x,
# |log(x') - log(x)| <= r / (x - r). log(1) = 0 is exact.
.prior_dd_log <- function(x){

  if(is.null(x)){
    return(NULL)
  }
  low <- .prior_dd_lower_magnitude(x)
  if(low <= 0 || .prior_dd_sign(x) < 0){
    return(NULL)
  }
  if(x$radius == 0 && length(x$terms) == 1L && x$terms == 1){
    return(.prior_dd(numeric()))
  }
  midpoint <- list(terms = x$terms, radius = 0)
  y0 <- log(sum(x$terms))
  start <- .prior_dd_exp(.prior_dd(y0))
  if(is.null(start)){
    return(NULL)
  }
  q <- sum(.prior_exact_expansion_sum(x$terms, -start$terms)) / sum(start$terms)
  step <- .prior_exact_two_sum(y0, q)
  y <- .prior_dd(c(step$error, step$s))
  if(is.null(y)){
    return(NULL)
  }
  exponential <- .prior_dd_exp(y)
  if(is.null(exponential)){
    return(NULL)
  }
  difference <- .prior_exact_expansion_sum(x$terms, -exponential$terms)
  denominator <- min(.prior_dd_lower_magnitude(midpoint), .prior_dd_lower_magnitude(exponential))
  if(denominator <= 0){
    return(NULL)
  }
  radius <- .prior_dd_up((sum(abs(difference)) + exponential$radius) / denominator + x$radius / low)
  y$radius <- .prior_dd_up(y$radius + radius)
  y
}

# The enclosure of the image of the enclosure 'x' under a named
# transformation (lin, exp, exp_lin; NULL for others): exp_lin with a = 0 as
# the square root (b = 1/2) or the integer power x^b, and otherwise
# exp(a + b log(x)).
.prior_dd_transform <- function(x, transformation, arguments){

  if(is.null(x)){
    return(NULL)
  }
  switch(
    transformation,
    "lin"     = .prior_dd_add(.prior_dd_multiply(x, .prior_dd_number(arguments$b)),
                              if(arguments$a == 0) .prior_dd(numeric()) else .prior_dd_number(arguments$a)),
    "exp"     = .prior_dd_exp(x),
    "exp_lin" = {
      a <- arguments$a
      b <- arguments$b
      if(a == 0 && b == 1 / 2){
        .prior_dd_sqrt(x)
      }else if(a == 0 && b == round(b) && abs(b) <= 1024){
        .prior_dd_power(x, b)
      }else{
        exponent <- .prior_dd_multiply(.prior_dd_log(x), .prior_dd_number(b))
        .prior_dd_exp(if(a == 0) exponent else .prior_dd_add(exponent, .prior_dd_number(a)))
      }
    },
    NULL
  )
}

# The ends of the enclosure 'x' as expansions (exact): its midpoint minus and
# plus its radius.
.prior_dd_ends <- function(x){

  list(.prior_exact_expansion_sum(x$terms, -x$radius), .prior_exact_expansion_sum(x$terms, x$radius))
}

# A memoized enclosure: 'compute' () is evaluated at the first call.
.prior_dd_lazy <- function(compute){

  value <- NULL
  done <- FALSE
  function(){
    if(!done){
      value <<- compute()
      done <<- TRUE
    }
    value
  }
}
