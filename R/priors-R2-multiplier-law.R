# The dilution role of the coefficient of a term outside a diluted R-squared
# budget, decided in the reals from the declared priors.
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
# are folded when x is established. A prior with expression parameters has
# its family's law given them, continuous when its scale, shape, rate and
# degrees of freedom are positive with probability one
# (.bt_R2_conditional_law()); so a coefficient whose prior is continuous
# given its parameters varies under a nonzero multiplier that does not depend
# on the coefficient's node (.bt_R2_dilution_prior_role(): normal(0, tau)
# times tau). A constant is the double R computes from the expression; a
# last-bit difference from the double JAGS reads changes no role. A role that
# these rules do not establish (operands that share a node, an operation or a prior whose law
# is not established) is refused where it decides the design.
#
# The roles are not checked in the double-precision arithmetic of the model:
# JAGS computes the coefficient from the declared laws, and a difference from
# the reals below the precision of doubles is immaterial next to Monte Carlo
# error. The exception is a truncation that keeps a negligible share of its
# law (.bt_R2_dilution_truncation_refusal()), which JAGS does not draw from
# the declared law.

# ---------------------------------------------------------------------------
# Truncations that keep a negligible share of their law.

# The smallest share of its untruncated mass that a truncated continuous
# prior with numeric parameters keeps where its draws decide a dilution role.
.bt_R2_truncation_min_mass <- 1e-8

# The share of its untruncated mass that the truncation of the continuous
# prior 'prior' with numeric parameters keeps, from the family's
# distribution function in R on the tail away from the bulk (the upper tails
# for a truncation above the median), where the difference of the two
# probabilities is accurate; 1 for an untruncated prior.
.bt_R2_truncation_kept_mass <- function(prior){

  lower <- prior$truncation[["lower"]]
  upper <- prior$truncation[["upper"]]
  if(is.infinite(lower) && is.infinite(upper)){
    return(1)
  }
  p <- function(q, lower_tail) suppressWarnings(.prior_simple_base_p(prior, q, lower.tail = lower_tail))
  if(isTRUE(p(lower, TRUE) > 0.5)) p(lower, FALSE) - p(upper, FALSE) else p(upper, TRUE) - p(lower, TRUE)
}

# The truncated continuous priors with numeric parameters among the laws of
# the prior 'prior' of a coefficient: the prior itself, the reached
# components of a mixture or spike-and-slab prior, the total of an ordered
# prior, the marginal of a vector or factor prior.
.bt_R2_truncated_priors <- function(prior){

  if(is.null(prior) || !is.prior(prior)){
    return(list())
  }
  if(is.prior.ordered(prior)){
    return(.bt_R2_truncated_priors(prior$total))
  }
  if(is.prior.mixture(prior) || is.prior.spike_and_slab(prior)){
    reached <- .bt_random_effect_reached_components(prior)
    return(do.call(c, c(list(list()), lapply(reached, .bt_R2_truncated_priors))))
  }
  marginal <- .bt_R2_multiplier_marginal_prior(prior)
  if(!is.null(marginal)){
    prior <- marginal
  }
  if(.bt_R2_numeric_continuous_prior(prior) && any(is.finite(unlist(prior$truncation[c("lower", "upper")])))){
    return(list(prior))
  }

  list()
}

# Why the coefficient of a term whose dilution role counts (an offset or a
# compulsory direction) cannot be drawn from its declared law: its prior
# 'prior' (without the multiplier), or a prior that its character multiplier
# names (the leaves of its law 'law', .bt_R2_dilution_multiplier_law(), with
# a numeric continuous prior), is a
# truncated continuous prior with numeric parameters that keeps less than
# .bt_R2_truncation_min_mass of its untruncated mass, or a mass that is not a
# positive finite number. JAGS draws such a truncation by inverting the
# distribution function at a probability rounded to double precision, which
# can return the bound, zero or an infinite value instead of a draw of the
# truncated law (t(0, 1, 3) T(0, 1e-12) is exactly zero on 15 of 1e5 draws,
# t(0, 1, 0.5) T(1e33, ) infinite on every draw). Priors with expression
# parameters are not checked. Returns list(prior, mass) of the first such
# prior, or NULL; rebuilds replay the fitted roles and are not checked.
.bt_R2_dilution_truncation_refusal <- function(prior, law, context){

  if(is.null(context) || isTRUE(context$legacy) || !is.null(context$stored)){
    return(NULL)
  }
  for(candidate in c(.bt_R2_truncated_priors(prior), law$truncated)){
    mass <- .bt_R2_truncation_kept_mass(candidate)
    if(!(is.finite(mass) && mass >= .bt_R2_truncation_min_mass)){
      return(list(prior = candidate, mass = mass))
    }
  }

  NULL
}

# The prior 'prior' as print() writes it, on one line.
.bt_R2_prior_text <- function(prior){
  tryCatch(trimws(gsub("\\s*\n\\s*", " ", paste(print(prior, silent = TRUE), collapse = "\n"))),
           error = function(e) prior$distribution)
}

# The truncated simple prior 'prior' with numeric parameters as its family
# and its interval, the bounds to three significant digits (print() rounds
# them to two decimals, T(0, 1e-12) to [0, 0]).
.bt_R2_truncated_prior_text <- function(prior){
  family <- tryCatch(.bt_R2_prior_text(prior(prior$distribution, prior$parameters)),
                     error = function(e) prior$distribution)
  bounds <- vapply(prior$truncation[c("lower", "upper")], format, character(1), digits = 3)
  paste0(family, "[", bounds[[1L]], ", ", bounds[[2L]], "]")
}

# ---------------------------------------------------------------------------
# Operations and ranges.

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

# The range c(lo, hi) of the real values of the operation 'operation' of
# operands in the ranges 'a' and 'b' (NULL for a unary operation), from the
# ends of the operands; NULL where the operation is not defined on the whole
# range (the logarithm of a range that reaches below zero).
.bt_R2_range <- function(operation, a, b = NULL){

  corners <- function(f){
    x <- f(c(a[[1L]], a[[1L]], a[[2L]], a[[2L]]), c(b[[1L]], b[[2L]], b[[1L]], b[[2L]]))
    x <- x[!is.nan(x)]
    if(length(x) > 0L) range(x)
  }
  range <- switch(
    operation,
    "("      = a,
    "+"      = if(is.null(b)) a else a + b,
    "-"      = if(is.null(b)) -rev(a) else a - rev(b),
    "*"      = if(all(a == 0) || all(b == 0)) c(0, 0) else corners(`*`),
    "/"      = if(all(b == 0)) NULL else if(b[[1L]] <= 0 && b[[2L]] >= 0) c(-Inf, Inf) else corners(`/`),
    "exp"    = exp(a),
    "ilogit" = stats::plogis(a),
    "log"    = if(a[[1L]] >= 0) log(a),
    "sqrt"   = if(a[[1L]] >= 0) sqrt(a),
    "abs"    = if(a[[1L]] >= 0) a else if(a[[2L]] <= 0) -rev(a) else c(0, max(-a[[1L]], a[[2L]])),
    "^"      = ,
    "pow"    = .bt_R2_range_power(a, b)
  )
  if(is.null(range) || anyNA(range)) NULL else range
}

# The range of a ^ b: of a constant exponent p by the sign of the base (an
# even power of a base that reaches zero has its minimum at zero, a negative
# power of it a pole); otherwise of a positive base, at the corners.
.bt_R2_range_power <- function(a, b){

  if(b[[1L]] == b[[2L]]){
    p <- b[[1L]]
    if(p == 0){
      return(c(1, 1))
    }
    integer <- p == round(p)
    even <- integer && p %% 2 == 0
    if(!integer && a[[1L]] < 0){
      return(NULL)
    }
    if(a[[1L]] < 0 && a[[2L]] > 0){
      if(p < 0) return(c(if(even) 0 else -Inf, Inf))
      return(if(even) c(0, max(-a[[1L]], a[[2L]])^p) else a^p)
    }
    if(p < 0 && any(a == 0)){
      return(c(if(even || a[[1L]] >= 0) 0 else -Inf, Inf))
    }
    return(range(a^p))
  }
  if(!(a[[1L]] > 0)){
    return(NULL)
  }

  range(c(a[[1L]]^b, a[[2L]]^b))
}

# ---------------------------------------------------------------------------
# Leaves: the nodes of a resolved expression (.bt_R2_resolve()) with a
# scalar law. A leaf is list(prior = <a scalar continuous prior with numeric
# parameters>, or points = <its finite support>, or opaque = <a law known
# only by list(zero, bounds, continuous, varies)>, or conditional = <a family
# law whose parameters are expressions of other nodes,
# .bt_R2_conditional_law()>, dep = <the independently drawn prior it depends
# on, NA when not established; for a conditional law its own draw, its
# parameters adding theirs>).
.bt_R2_leaf <- function(prior = NULL, points = NULL, opaque = NULL, dep, conditional = NULL){
  list(prior = prior, points = points, opaque = opaque, conditional = conditional, dep = dep)
}

# The independently drawn priors that the leaf 'leaf' depends on (with the
# parameters of a conditional law); NA when not established.
.bt_R2_leaf_deps <- function(leaf){

  deps <- c(leaf$dep, leaf$conditional$param_deps)
  if(length(deps) == 0L || anyNA(deps)) NA_character_ else unique(deps)
}

# The natural support of a continuous family (its truncation applies on top).
.bt_R2_family_support <- function(distribution, parameters = list()){

  switch(
    distribution,
    gamma     = ,
    invgamma  = ,
    lognormal = ,
    exp       = c(0, Inf),
    beta      = c(0, 1),
    uniform   = c(parameters[["a"]], parameters[["b"]]),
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
    return(leaf$conditional$support)
  }
  natural <- .bt_R2_family_support(leaf$prior$distribution, leaf$prior$parameters)

  c(max(natural[[1L]], leaf$prior$truncation[["lower"]]), min(natural[[2L]], leaf$prior$truncation[["upper"]]))
}

# ---------------------------------------------------------------------------
# Real-valued laws of resolved expressions.

# A state of the real analysis: list(zero = <TRUE: zero with positive
# probability, FALSE: nonzero with probability one, NA>, constant = <TRUE: one
# value, FALSE: established to vary, NA>, value = <the constant, as R
# computes it>, range = <c(lo, hi), a range of its real values>, atomless =
# <no point mass>, deps = <the independently drawn priors it depends on, NA
# when not established>, known = <its law is established>).
.bt_R2_real_unknown <- function(){
  list(zero = NA, constant = NA, value = NULL, range = c(-Inf, Inf), atomless = FALSE, deps = NA_character_,
       known = FALSE)
}

.bt_R2_real_independent <- function(a, b){
  isTRUE(a$constant) || isTRUE(b$constant) ||
    (!anyNA(a$deps) && !anyNA(b$deps) && length(intersect(a$deps, b$deps)) == 0L)
}

.bt_R2_real_deps <- function(a, b){
  if(anyNA(a$deps) || anyNA(b$deps)) NA_character_ else union(a$deps, b$deps)
}

# Whether the state is the constant 'value'.
.bt_R2_real_exact <- function(state, value){
  isTRUE(state$constant) && isTRUE(state$value == value)
}

# Whether the real values are established finite: a known law (a leaf, or an
# expression of leaves that is defined on their supports).
.bt_R2_real_finite <- function(state){
  isTRUE(state$known)
}

# The state of the constant 'value'.
.bt_R2_real_constant <- function(value){
  list(zero = value == 0, constant = TRUE, value = value, range = c(value, value), atomless = FALSE,
       deps = character(), known = TRUE)
}

# The state of the leaf 'leaf'.
.bt_R2_real_leaf <- function(leaf){

  support <- .bt_R2_leaf_support(leaf)
  if(!is.null(leaf$points)){
    points <- unique(leaf$points)
    if(length(points) == 1L){
      return(.bt_R2_real_constant(points))
    }
    return(list(zero = 0 %in% points, constant = FALSE, value = NULL, range = support, atomless = FALSE,
                deps = leaf$dep, known = TRUE))
  }
  if(!is.null(leaf$opaque)){
    # (a law with a continuous part, also beside atoms, is not constant)
    continuous <- isTRUE(leaf$opaque$continuous)
    zero <- leaf$opaque$zero
    return(list(zero = zero, constant = if((continuous || isTRUE(leaf$opaque$varies)) && isFALSE(zero)) FALSE else NA,
                value = NULL, range = support, atomless = continuous, deps = leaf$dep, known = TRUE))
  }
  if(!is.null(leaf$conditional)){
    # (continuous given each value of its parameters, which are positive
    # where they must be with probability one, .bt_R2_conditional_resolve())
    if(!isTRUE(leaf$conditional$resolved)){
      return(.bt_R2_real_unknown())
    }
    return(list(zero = FALSE, constant = FALSE, value = NULL, range = support, atomless = TRUE,
                deps = .bt_R2_leaf_deps(leaf), known = TRUE))
  }

  list(zero = FALSE, constant = FALSE, value = NULL, range = support, atomless = TRUE, deps = leaf$dep, known = TRUE)
}

# The real state of the resolved expression 'expr' with the leaves 'leaves'.
# Numbers are constants, leaves have their laws (.bt_R2_real_leaf()), and the
# operations combine them: a product is zero exactly where a factor is; a sum
# of operands of one sign is zero only where both are; a sum, a product or a
# quotient of independent operands is atom-free when an operand is (a
# product: and the other is nonzero) and varies when an operand varies (a
# product or quotient: and the other is nonzero); a product of an operand
# with itself is its square (.bt_R2_real_power()); exp() and ilogit() are
# positive; strictly monotone functions keep atom-freeness and variation;
# operands that share a node establish no more than their range does.
.bt_R2_real_state <- function(expr, leaves){

  if(is.numeric(expr)){
    return(.bt_R2_real_constant(expr))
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
  # (a product of an operand with itself is its square, with the range of one)
  square <- identical(operation, "*") && identical(expr[[2L]], expr[[3L]])
  range <- if(square) .bt_R2_range("^", a$range, c(2, 2)) else .bt_R2_range(operation, a$range, b$range)
  if(identical(operation, "/") && isFALSE(b$zero) && (b$range[[1L]] >= 0 || b$range[[2L]] <= 0) &&
     b$range[[1L]] <= 0 && b$range[[2L]] >= 0){
    # (a denominator of one sign that is nonzero with probability one, its
    # support reaching zero: the quotient has the sign of the numerator
    # times that sign, unbounded)
    range <- .bt_R2_real_quotient_signs(a$range, b$range)
  }
  if(is.null(range)){
    return(.bt_R2_real_unknown())
  }
  if(all(vapply(args, function(x) isTRUE(x$constant), logical(1)))){
    f <- switch(operation, ilogit = stats::plogis, pow = `^`, get(operation, envir = baseenv()))
    value <- tryCatch(do.call(f, lapply(args, `[[`, "value")), error = function(e) NA_real_)
    if(length(value) != 1L || !is.finite(value)){
      return(.bt_R2_real_unknown())
    }
    return(.bt_R2_real_constant(value))
  }
  nonzero <- function(x) isFALSE(x$zero)
  nonnegative <- function(x) x$range[[1L]] >= 0
  nonpositive <- function(x) x$range[[2L]] <= 0
  independent <- !is.null(b) && .bt_R2_real_independent(a, b)
  state <- list(zero = NA, constant = NA, value = NULL, range = range, atomless = FALSE,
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
        a$range <- range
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
        .bt_R2_real_constant(0)
      }else if(.bt_R2_real_exact(a, 1)){
        b
      }else if(.bt_R2_real_exact(b, 1)){
        a
      }else if(square){
        .bt_R2_real_power(a, .bt_R2_real_constant(2), state)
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
      if(!(a$range[[1L]] > 0 || (nonnegative(a) && nonzero(a)))){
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
  if(!identical(operation, "(") && !isTRUE(state$constant)){
    state$range <- range
  }
  if(state$range[[1L]] > 0 || state$range[[2L]] < 0){
    state$zero <- FALSE
  }

  state
}

# A range of the real quotients a / b of a numerator in the range 'a' and a
# nonzero denominator of one sign in the range 'b', which reaches zero: the
# half-line (or the line) of the signs of the quotient.
.bt_R2_real_quotient_signs <- function(a, b){

  positive <- b[[1L]] >= 0
  if(a[[1L]] >= 0) return(if(positive) c(0, Inf) else c(-Inf, 0))
  if(a[[2L]] <= 0) return(if(positive) c(-Inf, 0) else c(0, Inf))

  c(-Inf, Inf)
}

# The real state of a ^ b: a ^ 0 = 1 and 1 ^ b = 1 for an established finite
# operand; with a constant exponent p a function of a that is zero only at a
# zero base (p > 0), defined for a nonzero base (p < 0) and a nonnegative one
# (p not an integer), at most two to one (atom-free and varying with an
# atom-free base); of a positive constant base c != 1 a strictly monotone
# positive function of b.
.bt_R2_real_power <- function(a, b, state){

  if(.bt_R2_real_exact(b, 0) && .bt_R2_real_finite(a)){
    return(.bt_R2_real_constant(1))
  }
  if(.bt_R2_real_exact(a, 1) && .bt_R2_real_finite(b)){
    return(.bt_R2_real_constant(1))
  }
  if(.bt_R2_real_exact(b, 1)){
    return(a)
  }
  if(isTRUE(b$constant)){
    p <- b$value
    integer <- p == round(p)
    if((!integer && !(a$range[[1L]] >= 0)) || (p < 0 && !isFALSE(a$zero))){
      return(.bt_R2_real_unknown())
    }
    state$zero <- if(p > 0) a$zero else FALSE
    state$atomless <- a$atomless
    state$constant <- if(a$atomless) FALSE else if(a$range[[1L]] >= 0 || !(integer && p %% 2 == 0)) a$constant else NA
    return(state)
  }
  if(isTRUE(a$constant) && a$value > 0 && a$value != 1){
    state$zero <- FALSE
    state$atomless <- b$atomless
    state$constant <- b$constant
    return(state)
  }

  .bt_R2_real_unknown()
}

# ---------------------------------------------------------------------------
# Laws of the nodes of a multiplier in the compilation context.

# A component of the law of a node: the expression 'expr' of the leaves
# 'leaves' (named by the symbols of 'expr'); its other symbols are nodes of
# the model, resolved in the compilation context.
.bt_R2_component <- function(expr, leaves = list()){
  list(expr = expr, leaves = leaves)
}

# The law of a node: list(kind = "law", choice = <the identity of the
# indicator that selects among its components, or NULL>, choice_dep = <the
# independently drawn prior that indicator belongs to, NA when not
# established>, components = <named by branch>), or list(kind = "undecided",
# reason = ).
.bt_R2_node_law <- function(components, choice = NULL, choice_dep = NA_character_){
  list(kind = "law", choice = choice, choice_dep = if(!is.null(choice)) choice_dep, components = components)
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
# coordinate of a Dirichlet prior) one leaf; a discrete prior with numeric
# parameters the points of its support; a mixture or spike-and-slab prior the
# components it reaches, selected by its indicator (which belongs to 'dep');
# a coordinate of an ordered prior its total times its shares
# (.bt_R2_ordered_node_law()); a prior with expression parameters its
# family's law given them (.bt_R2_conditional_law()).
.bt_R2_prior_node_law <- function(prior, dep, coordinate = NULL, node = NULL){

  leaf <- function(law) .bt_R2_leaf_law(.bt_R2_leaf(law, dep = dep))
  number <- function(value) .bt_R2_node_law(list(.bt_R2_component(value)))
  if(is.null(prior) || !is.null(attr(prior, "multiply_by", exact = TRUE))){
    return(.bt_R2_node_undecided("a node whose prior does not establish its law"))
  }
  if(is.prior.ordered(prior)){
    return(.bt_R2_ordered_node_law(prior, dep, coordinate, node))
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
      expr <- if(is.character(text) && length(text) == 1L) tryCatch(str2lang(text), error = function(e) NULL)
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
    return(leaf(marginal))
  }
  if((is.prior.vector(prior) || is.prior.factor(prior)) && !is.prior.mixture(prior) &&
     identical(prior$distribution, "dirichlet")){
    alpha <- prior$parameters[["alpha"]]
    K <- length(alpha)
    if(is.numeric(alpha) && all(is.finite(alpha) & alpha > 0) && K > 1L && length(coordinate) == 1L &&
       coordinate <= K){
      # (the Beta marginal of a ratio of Gamma variables, the other shapes
      # summed directly)
      return(leaf(prior("beta", list(alpha[[coordinate]], sum(alpha[-coordinate])))))
    }
  }
  if(is.prior.discrete(prior) && !is.prior.mixture(prior) && all(vapply(prior$parameters, is.numeric, logical(1)))){
    support <- .posterior_support_from_prior(prior)
    if(!is.null(support) && length(support$points) > 0L && all(is.finite(support$points))){
      return(.bt_R2_leaf_law(.bt_R2_leaf(points = support$points, dep = dep)))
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
        return(.bt_R2_node_law(components, choice = paste0(if(is.na(dep)) node else dep, ":indicator"), choice_dep = dep))
      }
    }
  }
  conditional <- .bt_R2_conditional_law(prior, dep, node)
  if(!is.null(conditional)){
    return(conditional)
  }

  .bt_R2_node_undecided(paste0("a node whose prior, ", .bt_R2_prior_text(prior), ", does not establish its law",
                               if(.bt_prior_has_expression(prior)) " given its expression parameters"))
}

# The law of the coefficient 'coordinate' of the ordered prior 'prior' (of the
# node 'node', drawn independently of the other priors but 'dep'): its total
# times one share per ordered factor (.prior_ordered_coefficient_expression()),
# by the branches of the total's law: a fixed share is its number, a share of
# a Dirichlet allocation with numeric concentrations its Beta marginal, drawn
# independently of the total ("<dep>:<allocation node>",
# .bt_prior_generated_node()). Undecided without bound metadata or for
# another allocation.
.bt_R2_ordered_node_law <- function(prior, dep, coordinate, node){

  metadata <- attr(prior, "ordered_metadata", exact = TRUE)
  undecided <- .bt_R2_node_undecided(paste0("a node whose prior, ", .bt_R2_prior_text(prior),
                                            ", does not establish its law"))
  if(is.null(metadata) || length(coordinate) != 1L || is.na(coordinate) || coordinate > metadata$coefficient_dim){
    return(undecided)
  }
  total <- .bt_R2_prior_node_law(prior$total, dep, node = node)
  if(!identical(total$kind, "law")){
    return(total)
  }
  factors <- list()
  shares <- list()
  slice <- metadata$slice_index[[coordinate]]
  for(factor_term in metadata$ordered_terms){
    allocation <- .prior_ordered_allocation_for_coefficient(metadata, factor_term, slice)
    increment <- metadata$coefficient_grid[[factor_term]][[coordinate]]
    alpha <- allocation$spec$alpha
    if(identical(allocation$spec$type, "fixed")){
      factors <- c(factors, list(allocation$spec$weights[[increment]]))
    }else if(identical(allocation$spec$type, "dirichlet") && is.numeric(alpha) && length(alpha) > 1L &&
             all(is.finite(alpha) & alpha > 0)){
      name <- paste0(".bt_share_", length(shares) + 1L)
      shares[[name]] <- .bt_R2_leaf(prior("beta", list(alpha[[increment]], sum(alpha[-increment]))),
                                    dep = if(is.na(dep)) NA_character_ else paste0(dep, ":", allocation$node))
      factors <- c(factors, list(as.name(name)))
    }else{
      return(undecided)
    }
  }
  components <- lapply(total$components, function(component){
    .bt_R2_component(Reduce(function(x, share) call("*", x, share), factors, component$expr),
                     c(component$leaves, shares))
  })

  .bt_R2_node_law(components, total$choice, total$choice_dep)
}

# The law of the node 'node' whose continuous prior 'prior' has expression
# parameters (the node drawn independently of the other priors but 'dep' and
# its parameters' nodes): a conditional leaf (.bt_R2_leaf()) of its family
# given its parameters, written as the prior syntax writes them
# (.JAGS_prior.simple(), .JAGS_prior.vector()), continuous on the family's
# support within its truncation when its scale, shape, rate and degrees of
# freedom are positive (.bt_R2_conditional_resolve()): a normal, t, Laplace,
# lognormal, gamma, exponential, inverse gamma or beta prior, and a
# coordinate of a multivariate normal, t or Cauchy prior. NULL for any other
# prior or a truncation that leaves no interval.
.bt_R2_conditional_law <- function(prior, dep, node){

  owner <- if(length(dep) == 1L && !is.na(dep)) dep else node
  vector <- (is.prior.vector(prior) || is.prior.factor(prior)) && !is.prior.simple(prior)
  families <- c("normal", "t", "laplace", "lognormal", "gamma", "exp", "invgamma", "beta")
  if(is.prior.mixture(prior) || is.prior.spike_and_slab(prior) || is.prior.point(prior) ||
     !.is_prior_expression(prior) || length(owner) != 1L || is.na(owner) ||
     !((is.prior.simple(prior) && isTRUE(prior$distribution %in% families)) ||
       (vector && isTRUE(prior$distribution %in% c("mnormal", "mt", "mcauchy"))))){
    return(NULL)
  }
  parameters <- tryCatch(.prior_expression_to_character(prior)$parameters, error = function(e) NULL)
  parameters <- parameters[setdiff(names(parameters), "K")]
  truncation <- if(vector) c(-Inf, Inf) else c(prior$truncation[["lower"]], prior$truncation[["upper"]])
  if(is.null(parameters) || !is.numeric(truncation) || length(truncation) != 2L || anyNA(truncation)){
    return(NULL)
  }
  # (a number, or the expression as JAGS reads it)
  read <- function(value){
    if(is.numeric(value)) return(if(length(value) == 1L && is.finite(value)) value)
    if(is.character(value) && length(value) == 1L) tryCatch(str2lang(value), error = function(e) NULL)
  }
  parameters <- lapply(parameters, read)
  natural <- .bt_R2_family_support(prior$distribution)
  support <- c(max(natural[[1L]], truncation[[1L]]), min(natural[[2L]], truncation[[2L]]))
  if(any(vapply(parameters, is.null, logical(1))) || !(support[[1L]] < support[[2L]])){
    return(NULL)
  }
  law <- list(parameters = parameters, positive = setdiff(names(parameters), c("mean", "location", "meanlog")),
              support = support, resolved = FALSE)

  .bt_R2_leaf_law(.bt_R2_leaf(conditional = law, dep = owner))
}

# The conditional leaf 'leaf' (.bt_R2_conditional_law()) with its parameters
# resolved in the compilation context 'context' below the depth 'depth'
# (.bt_R2_resolve()): their dependencies ('param_deps'), each parameter's law
# established and, for a scale, shape, rate or degrees of freedom, positive
# with probability one. Or why its law is not established.
.bt_R2_conditional_resolve <- function(leaf, context, depth){

  law <- leaf$conditional
  text <- function(expr) gsub("`", "", paste(deparse(expr), collapse = " "), fixed = TRUE)
  deps <- character()
  for(name in names(law$parameters)){
    value <- law$parameters[[name]]
    if(is.numeric(value)){
      if(name %in% law$positive && !(value > 0)){
        return("a node whose prior's parameters are not established to be valid")
      }
      next
    }
    resolved <- .bt_R2_resolve(value, context, depth + 1L)
    if(!is.null(resolved$undecided)){
      return(paste0("a node whose prior's parameter '", text(value), "' is an expression of ",
                    paste0("'", names(resolved$undecided), "', which is ", resolved$undecided, collapse = ", and of ")))
    }
    for(assignment in resolved$assignments){
      state <- .bt_R2_real_state(assignment$expr, assignment$leaves)
      if(!isTRUE(state$known) || (name %in% law$positive && !(isFALSE(state$zero) && state$range[[1L]] >= 0))){
        return(paste0("a node whose prior's parameter '", text(value), "' is not established to be ",
                      if(name %in% law$positive) "positive" else "finite"))
      }
      deps <- if(anyNA(deps) || anyNA(state$deps)) NA_character_ else union(deps, state$deps)
    }
  }
  law$param_deps <- deps
  law$resolved <- TRUE
  leaf$conditional <- law

  leaf
}

# The law of a generated node from its coordinate law 'law'
# (.bt_node_coordinate_law()) of the owner 'owner': its components (the
# exact law that its emitter writes), or else its finite support, or else
# an opaque leaf that keeps whether it can be zero, is continuous, or varies
# (a continuous part beside atoms: the share of an R-squared budget unit
# that another unit can join, .bt_R2_core_node_laws()).
.bt_R2_generated_node_law <- function(law, owner){

  if(!is.null(law$components)){
    return(.bt_R2_node_law(law$components, law$choice, owner))
  }
  support <- law$support
  if(!is.null(support) && identical(support$type, "points") && length(support$points) > 0L &&
     all(is.finite(support$points))){
    return(.bt_R2_leaf_law(.bt_R2_leaf(points = support$points, dep = owner)))
  }
  if(isTRUE(law$zero) || (isFALSE(law$zero) && (isTRUE(law$continuous) || isTRUE(law$varies)))){
    bounds <- if(is.null(support)) c(-Inf, Inf) else support$bounds
    return(.bt_R2_leaf_law(.bt_R2_leaf(opaque = list(zero = law$zero, bounds = bounds, continuous = law$continuous,
                                                     varies = law$varies), dep = owner)))
  }

  .bt_R2_node_undecided("a generated node whose law is not established")
}

# The law of the node 'node' of a multiplier in the compilation context
# 'context': of the declared prior of the fit that owns it or of the node that prior generates
# (.bt_prior_node_owner(): the declared prior, the laws of generated nodes
# by their components, the Gamma variables of a Dirichlet prior, the 0/1
# indicator of a spike-and-slab prior and the indices of a mixture), or the
# observed number of the model data (an element of a datum by its index:
# with k = c(NA, 1), 'k[2]' is the constant 1 and 'k[1]' a parameter);
# undecided otherwise, with why.
.bt_R2_multiplier_node_law <- function(node, context){

  owner <- .bt_prior_node_owner(node, context$prior_list)
  if(!is.null(owner)){
    dep <- .bt_R2_multiplier_entry_deps(owner$owner, context$prior_list[[owner$owner]])
    points <- function(values) .bt_R2_leaf_law(.bt_R2_leaf(points = values, dep = dep))
    return(switch(
      owner$kind,
      prior = .bt_R2_prior_node_law(owner$prior, dep, owner$coordinate, node),
      law = .bt_R2_generated_node_law(owner$law, if(is.na(dep)) owner$owner else dep),
      positive = {
        declared <- context$prior_list[[owner$owner]]
        alpha <- if(is.prior(declared) && identical(declared$distribution, "dirichlet")) declared$parameters[["alpha"]]
        if(is.numeric(alpha) && length(owner$coordinate) == 1L && owner$coordinate <= length(alpha) &&
           is.finite(alpha[[owner$coordinate]]) && alpha[[owner$coordinate]] > 0){
          .bt_R2_leaf_law(.bt_R2_leaf(prior("gamma", list(alpha[[owner$coordinate]], 1)), dep = dep))
        }else{
          .bt_R2_leaf_law(.bt_R2_leaf(opaque = list(zero = FALSE, bounds = c(0, Inf), continuous = TRUE), dep = dep))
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
# symbols and operations>, leaves = )>, choice_deps = <the priors those
# indicators belong to, NA when not established>, undecided = <the nodes
# whose law is not established, with why>). The symbols 'fixed' (named leaves) are leaves
# already; the nodes of the expression of a component (the scale of a
# precision diagonal) and the parameters of a conditional law are resolved
# in turn, to a bounded depth.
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
  choice_deps <- character()
  for(law in laws){
    if(!is.null(law$choice)){
      choices[[law$choice]] <- union(choices[[law$choice]], names(law$components))
      choice_deps <- if(anyNA(choice_deps) || anyNA(law$choice_dep)) NA_character_ else union(choice_deps, law$choice_dep)
    }
  }
  if(prod(lengths(choices)) > 64L){
    return(list(assignments = NULL, undecided = stats::setNames(
      "an expression of nodes whose laws have too many joint branches to establish", node_text(expr))))
  }
  # (the first indicator varies fastest, as in expand.grid())
  joint <- list(character())
  for(choice in names(choices)){
    joint <- unlist(lapply(choices[[choice]], function(k){
      lapply(joint, function(branch) c(branch, stats::setNames(k, choice)))
    }), recursive = FALSE)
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
      # (the leaves of each component get names of their own)
      renames <- list()
      for(name in names(component$leaves)){
        counter <- counter + 1L
        fresh <- paste0(".bt_leaf_", depth, "_", counter)
        renames[[name]] <- as.name(fresh)
        leaves[[fresh]] <- component$leaves[[name]]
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

  list(assignments = assignments, choice_deps = choice_deps, undecided = NULL)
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
# multiplier depends on, the priors of the indicators that select among the
# components of its nodes among them>, truncated = <the truncated continuous
# priors with numeric parameters of its leaves, for
# .bt_R2_dilution_truncation_refusal()>), in the real-valued model (the
# header of this file): the laws of its nodes (.bt_R2_multiplier_node_law()),
# joined over the branches of the indicators that select among their
# components (zero when it is zero in some branch, varying when it varies in
# some branch or takes two constants). Undecided: a node that is neither declared nor data,
# an element of the data that is not one observed number, a node whose
# prior does not establish its law, an expression whose law is not
# established (as "max(0, sigma - 1)" or "s - s"), and in JAGS_formula()
# alone, which knows neither the model data nor the priors of the fit, a
# node that its formula does not declare. A rebuild of a fitted design
# replays the laws its dilution tables recorded ('stored'); a rebuild of a
# design saved before they were recorded keeps the role of the earlier
# versions ("legacy").
.bt_R2_dilution_multiplier_law <- function(multiplier, context){

  if(isTRUE(context$legacy)){
    return(list(law = "legacy"))
  }
  if(!is.null(context$stored)){
    stored <- context$stored[[multiplier]]
    return(if(!is.null(stored)) stored else list(law = "undecided", reason = "not a multiplier of the fitted model"))
  }
  node <- !.bt_formula_multiplier_is_expression(multiplier)
  expr <- tryCatch(str2lang(multiplier), error = function(e) NULL)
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
  truncated <- list()
  for(assignment in resolved$assignments){
    for(leaf in assignment$leaves) truncated <- c(truncated, .bt_R2_truncated_priors(leaf$prior))
  }
  unknown <- list(law = "undecided", reason = if(node){
    "a node whose law does not establish whether it can be zero"
  }else "an expression whose value the laws of its nodes do not establish to be nonzero or to be zero")
  if(!all(vapply(states, `[[`, logical(1), "known"))){
    return(unknown)
  }
  zero <- vapply(states, function(s) as.logical(s$zero), logical(1))
  constant <- vapply(states, function(s) as.logical(s$constant), logical(1))
  deps <- Reduce(function(x, s) if(anyNA(x) || anyNA(s$deps)) NA_character_ else union(x, s$deps), states,
                 resolved$choice_deps)
  if(all(constant %in% TRUE)){
    values <- vapply(states, `[[`, numeric(1), "value")
    if(all(values == 0)){
      return(list(law = "zero", value = 0, truncated = truncated))
    }
    if(length(unique(values)) == 1L){
      return(list(law = "constant", value = values[[1L]], truncated = truncated))
    }
  }
  if(any(zero %in% TRUE)){
    return(list(law = "owner", truncated = truncated))
  }
  if(all(zero %in% FALSE)){
    values <- unlist(lapply(states[constant %in% TRUE], `[[`, "value"))
    varies <- any(constant %in% FALSE) || length(unique(values)) > 1L
    return(list(law = if(varies) "uncertain" else "nonzero", deps = deps, truncated = truncated))
  }

  unknown
}

# Whether the components 'components' of a generated coordinate (each with
# its leaves, .bt_R2_component()) can be exactly zero, from their real laws
# (.bt_R2_real_state()): TRUE when one is zero with positive probability,
# FALSE when each is nonzero with probability one, NA otherwise (also for a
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
    if(isTRUE(state$known)) as.logical(state$zero) else NA
  }, logical(1))

  if(any(flags %in% TRUE)) TRUE else if(anyNA(flags)) NA else FALSE
}
