# The law of a character 'multiply_by' multiplier of a term outside a diluted
# R-squared budget, in the arithmetic of the emitted model.
#
# The dilution design needs one of three roles of the coefficient of such a
# term (its prior draw times the multiplier): absent (zero on every draw), a
# known offset (one nonzero constant) or compulsory (nonzero on every draw and
# not constant). JAGS evaluates the multiplier in double precision, so zero,
# nonzero and constant are claims about the doubles it computes. Rounding to
# nearest is monotone, so a monotone operation evaluated at the ends of the
# enclosures of its operands, in the order the emitted expression evaluates,
# encloses the doubles JAGS computes (.bt_R2_multiplier_state()). Addition,
# subtraction, multiplication, division and sqrt() are correctly rounded in R
# and in JAGS; the enclosure ends of exp(), log() and powers are widened by one
# unit in the last place, since the math libraries may differ there. An
# enclosure [0, 0] is the constant zero, one that excludes zero is nonzero,
# and a one-point enclosure is that constant: exp(s) with s ~ U(-1000, -900)
# is the constant 0, and (1e16 + s) - 1e16 with s ~ U(0.1, 0.5) is exactly 0 on
# every draw, because 1e16 + s rounds to 1e16.
#
# The enclosure of a node with a continuous law ends at the quantiles of tail
# probability .bt_R2_multiplier_tail (or at a finite end of its support other
# than zero), so the claims hold except on events of that prior probability,
# which no run realizes. Underflow or overflow at an enclosure end leaves the
# claim it would decide unknown (exp(s) with s ~ U(-750, -700) is zero with
# positive probability).
#
# A state also carries an inner interval [ilo, ihi] with positive probability
# at or below ilo and at or above ihi (the quartiles of a node), so ilo < ihi
# establishes that it is not constant; whether it is a constant (an
# expression of numbers and data, whose value R computes up to the widening
# above); whether it is atom-free at working precision (.bt_R2_multiplier_spread);
# and the declared priors it depends on ('deps': the prior-list entries, NA
# when not established). Operands that depend on disjoint sets of
# independently declared priors combine their inner intervals; operands that
# share a node, or whose dependence is not established, leave the result's
# constancy unknown (s / (2 * s)), except identical operands, which are one
# double (s - s is 0, s / s is 1).

# The tail probability beyond which the enclosure of a continuous node is cut:
# 2^-64 (5.4e-20) per draw, which no MCMC run reaches (10^12 draws of 1000
# multipliers realize such an event with probability 5e-5).
.bt_R2_multiplier_tail <- 2^-64

# An atom-free law stays atom-free at working precision when its inner
# interval (the quartiles of a node, the central half of its probability)
# spans more than 2^40 doubles at the largest magnitude of that interval: no
# double then holds more than about 2^-41 (4.5e-13) of the probability of the
# central half, below the 1e-12 accuracy of the dilution tables, so a sum
# that is zero only where an atom-free operand equals one double is zero with
# negligible probability. A sum with a constant that leaves fewer doubles
# (1e16 + s with s ~ U(0.1, 0.5), or s ~ N(1e5, 1) minus 1e5) is not
# atom-free.
.bt_R2_multiplier_spread <- 2^40

# The law of the character multiplier 'multiplier' of a formula term in the
# compilation context 'context' (.bt_R2_dilution_multiplier_context()), which
# decides the role of the term (.bt_R2_dilution_prior_role()):
# list(law = "zero" (the constant 0), "constant" (a nonzero constant, with its
# 'value'), "uncertain" (nonzero on every draw and not constant), "nonzero"
# (nonzero on every draw, whether constant not established), "owner" (zero
# with positive probability), "undecided" (with its 'reason') or "legacy",
# deps = <the declared priors an uncertain or nonzero multiplier depends on>).
# A node that a declared prior of the fit owns has the law of that prior or of
# the node it generates; a node that is an observed element of the model data
# is that number; an expression has the law its operations establish
# (.bt_R2_multiplier_state()). Undecided: a node that is neither declared nor
# data, an element of the data that is not one observed number (a missing
# value is a parameter whose law no declared prior gives), a node whose prior
# does not establish whether it can be zero, an expression whose law is not
# established (as "max(0, sigma - 1)"), a constant whose value in the model's
# arithmetic may be zero, and in JAGS_formula() alone, which knows neither the
# model data nor the priors of the fit, a node that its formula does not
# declare. A rebuild of a fitted design replays the laws its dilution tables
# recorded ('stored'); a rebuild of a design saved before they were recorded
# keeps the role of the earlier versions ("legacy").
.bt_R2_dilution_multiplier_law <- function(multiplier, context){

  if(isTRUE(context$legacy)){
    return(list(law = "legacy"))
  }
  if(!is.null(context$stored)){
    stored <- context$stored[[multiplier]]
    return(if(!is.null(stored)) stored else list(law = "undecided", reason = "not a multiplier of the fitted model"))
  }
  node <- !.bt_formula_multiplier_is_expression(multiplier)
  state <- if(node){
    .bt_R2_multiplier_node_state(trimws(multiplier), context)
  }else{
    .bt_R2_multiplier_state(.bt_R2_multiplier_parse(multiplier), context)
  }
  if(isTRUE(state$constant)){
    if(state$lo == 0 && state$hi == 0){
      return(list(law = "zero", value = 0))
    }
    if(state$lo > 0 || state$hi < 0){
      return(list(law = "constant", value = state$value))
    }
    return(list(law = "undecided", reason = paste0(
      "a constant whose value in the double-precision arithmetic of the model is not established to be ",
      "nonzero or to be zero")))
  }
  if(isTRUE(state$zero)){
    return(list(law = "owner"))
  }
  if(isFALSE(state$zero)){
    return(list(law = if(isFALSE(state$constant)) "uncertain" else "nonzero", deps = state$deps))
  }
  reason <- if(node && length(state$undecided) > 0L){
    state$undecided[[1L]]
  }else if(length(state$undecided) > 0L){
    paste0("an expression of ", paste0("'", names(state$undecided), "', which is ", state$undecided,
                                      collapse = ", and of "))
  }else if(node){
    "a node whose value its law does not establish to be nonzero or to be zero"
  }else{
    "an expression whose value the laws of its nodes do not establish to be nonzero or to be zero"
  }

  list(law = "undecided", reason = reason)
}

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

# The law of the value of the parsed multiplier expression 'expr' in the
# compilation context 'context', as list(lo, hi = <an enclosure of the doubles
# JAGS computes>, ilo, ihi = <an inner interval: positive probability at or
# below ilo and at or above ihi, NA when not established>, constant = <TRUE
# for one value on every draw, FALSE when it varies, NA>, value = <the
# constant>, zero = <TRUE when zero with positive probability, FALSE when
# nonzero on every draw, NA>, atomless = <TRUE when atom-free at working
# precision, NA otherwise>, deps = <the declared priors it depends on, NA when
# not established>, undecided = <why the law of a node is not established,
# named by the node>). Numbers and data are constants, nodes have the laws of
# .bt_R2_multiplier_node_state(), and the operations +, -, *, /, ^ and pow()
# (with a constant exponent, or of a positive constant), exp(), log(), sqrt()
# and abs() combine them (the header of this file). Any other operation, and
# one outside the domain where its law is established, is not established.
.bt_R2_multiplier_state <- function(expr, context){

  if(is.numeric(expr) && length(expr) == 1L){
    return(.bt_R2_multiplier_constant(expr))
  }
  if(is.symbol(expr) || (is.call(expr) && identical(expr[[1L]], as.name("[")))){
    return(.bt_R2_multiplier_node_state(gsub("[[:space:]]", "", paste(deparse(expr), collapse = "")), context))
  }
  if(!is.call(expr) || !is.symbol(expr[[1L]])){
    return(.bt_R2_multiplier_unknown())
  }
  operation <- as.character(expr[[1L]])
  args <- lapply(as.list(expr)[-1L], .bt_R2_multiplier_state, context = context)
  undecided <- unlist(lapply(args, `[[`, "undecided"))
  undecided <- undecided[!duplicated(names(undecided))]
  arity <- c("(" = 1L, "exp" = 1L, "log" = 1L, "sqrt" = 1L, "abs" = 1L, "*" = 2L, "/" = 2L, "^" = 2L,
             "pow" = 2L, "+" = 2L, "-" = 2L)
  if(operation %in% c("+", "-") && length(args) == 1L){
    arity[[operation]] <- 1L
  }
  if(!operation %in% names(arity) || length(args) != arity[[operation]]){
    return(.bt_R2_multiplier_unknown(undecided))
  }
  a <- args[[1L]]
  b <- if(length(args) == 2L) args[[2L]]
  # identical operands are one double in the model (JAGS evaluates the same
  # text from the same nodes): x - x is 0 for a finite x, x / x is 1 for a
  # finite nonzero x, and x * x is its square
  if(!is.null(b) && operation %in% c("-", "/", "*") && identical(expr[[2L]], expr[[3L]])){
    finite <- is.finite(a$lo) && is.finite(a$hi)
    state <- switch(
      operation,
      "-" = if(finite) .bt_R2_multiplier_constant(0) else .bt_R2_multiplier_unknown(),
      "/" = if(finite && isFALSE(a$zero)) .bt_R2_multiplier_constant(1) else .bt_R2_multiplier_unknown(),
      "*" = .bt_R2_multiplier_power_constant(a, 2)
    )
    state$undecided <- undecided
    return(state)
  }
  state <- switch(
    operation,
    "("    = a,
    "+"    = if(is.null(b)) a else .bt_R2_multiplier_sum(a, b),
    "-"    = if(is.null(b)) .bt_R2_multiplier_negate(a) else .bt_R2_multiplier_sum(a, .bt_R2_multiplier_negate(b)),
    "*"    = .bt_R2_multiplier_product(a, b),
    "/"    = .bt_R2_multiplier_quotient(a, b),
    "^"    = ,
    "pow"  = .bt_R2_multiplier_power(a, b),
    "exp"  = .bt_R2_multiplier_monotone(a, "exp"),
    "log"  = .bt_R2_multiplier_monotone(a, "log"),
    "sqrt" = .bt_R2_multiplier_monotone(a, "sqrt"),
    "abs"  = .bt_R2_multiplier_abs(a)
  )
  state$undecided <- undecided

  state
}

# A state whose law is not established.
.bt_R2_multiplier_unknown <- function(undecided = character()){
  list(lo = -Inf, hi = Inf, ilo = NA_real_, ihi = NA_real_, constant = NA, value = NULL, zero = NA,
       atomless = NA, deps = NA_character_, undecided = undecided)
}

# The constant with the value 'value' (as R computes it) and the enclosure
# [lo, hi] of the double JAGS computes; a value that is not finite is not
# established.
.bt_R2_multiplier_constant <- function(value, lo = value, hi = value){

  if(length(value) != 1L || !is.finite(value) || !is.finite(lo) || !is.finite(hi)){
    return(.bt_R2_multiplier_unknown())
  }
  .bt_R2_multiplier_finish(list(lo = lo, hi = hi, ilo = NA_real_, ihi = NA_real_, constant = TRUE,
                                value = as.numeric(value), zero = NA, atomless = FALSE, deps = character(),
                                undecided = character()))
}

# The claims that the enclosures of a state establish: a one-point enclosure
# is that constant, an enclosure that excludes zero is nonzero, a constant is
# zero only when its enclosure is [0, 0], and an atom-free state or an inner
# interval with ilo < ihi varies.
.bt_R2_multiplier_finish <- function(state){

  if(anyNA(c(state$lo, state$hi)) || state$lo > state$hi){
    return(.bt_R2_multiplier_unknown(state$undecided))
  }
  if(state$lo == state$hi){
    state$constant <- TRUE
    state$value <- state$lo
    state$atomless <- FALSE
  }
  if(isTRUE(state$constant)){
    state$ilo <- state$ihi <- NA_real_
    state$zero <- if(state$lo == 0 && state$hi == 0) TRUE else if(state$lo > 0 || state$hi < 0) FALSE else NA
    return(state)
  }
  if(state$lo > 0 || state$hi < 0){
    state$zero <- FALSE
  }
  if(isTRUE(state$atomless) || (!anyNA(c(state$ilo, state$ihi)) && state$ilo < state$ihi)){
    state$constant <- FALSE
  }

  state
}

# The spacing of doubles at the magnitude |x|.
.bt_double_spacing <- function(x){

  m <- abs(x)
  if(!is.finite(m)){
    return(Inf)
  }
  if(m < 2^-1022){
    return(2^-1074)
  }
  e <- floor(log2(m))
  if(2^e > m) e <- e - 1
  if(2^(e + 1) <= m) e <- e + 1

  2^(e - 52)
}

# The double next to 'x' upwards ('up') or downwards.
.bt_double_step <- function(x, up){

  if(!is.finite(x)){
    return(x)
  }
  if(x == 0){
    return(if(up) 2^-1074 else -2^-1074)
  }
  spacing <- .bt_double_spacing(x)
  # (towards zero at a power of two the spacing below it is half)
  if((x > 0) != up && abs(x) >= 2^-1022 && abs(x) == spacing * 2^52){
    spacing <- spacing / 2
  }

  x + if(up) spacing else -spacing
}

# Whether the state 'state' is atom-free at working precision at the
# magnitude 'magnitude' (.bt_R2_multiplier_spread).
.bt_R2_multiplier_wide <- function(state, magnitude){

  isTRUE(state$atomless) && !anyNA(c(state$ilo, state$ihi, magnitude)) &&
    (state$ihi - state$ilo) > .bt_R2_multiplier_spread * .bt_double_spacing(magnitude)
}

# Whether two states are independent: one is a constant, or they depend on
# disjoint sets of independently declared priors.
.bt_R2_multiplier_independent <- function(a, b){
  isTRUE(a$constant) || isTRUE(b$constant) ||
    (!anyNA(a$deps) && !anyNA(b$deps) && length(intersect(a$deps, b$deps)) == 0L)
}

.bt_R2_multiplier_deps <- function(a, b){
  if(anyNA(a$deps) || anyNA(b$deps)) NA_character_ else union(a$deps, b$deps)
}

.bt_R2_multiplier_exact <- function(state, value){
  isTRUE(state$constant) && state$lo == value && state$hi == value
}

# Whether the inner interval of a state is known.
.bt_R2_multiplier_inner <- function(state){
  !anyNA(c(state$ilo, state$ihi))
}

.bt_R2_multiplier_negate <- function(a){

  a$value <- if(!is.null(a$value)) -a$value
  bounds <- c(-a$hi, -a$lo)
  inner <- c(-a$ihi, -a$ilo)
  a$lo <- bounds[[1L]]
  a$hi <- bounds[[2L]]
  a$ilo <- inner[[1L]]
  a$ihi <- inner[[2L]]
  a
}

# A sum of two states. The doubles JAGS computes for a + b lie in [fl(a_lo +
# b_lo), fl(a_hi + b_hi)] whatever the dependence; the sum is zero exactly
# where a = -b (gradual underflow makes small sums exact), which an atom-free
# operand independent of the other reaches with negligible probability. It is
# atom-free when an atom-free operand spans more than 2^40 doubles at the
# magnitude of the sum's inner interval, so (1e16 + s) is not when s spans
# less than that.
.bt_R2_multiplier_sum <- function(a, b){

  if(.bt_R2_multiplier_exact(b, 0) && is.finite(a$lo) && is.finite(a$hi)){
    return(a)
  }
  if(.bt_R2_multiplier_exact(a, 0) && is.finite(b$lo) && is.finite(b$hi)){
    return(b)
  }
  lo <- a$lo + b$lo
  hi <- a$hi + b$hi
  if(is.nan(lo) || is.nan(hi) || (is.infinite(lo) && is.finite(a$lo) && is.finite(b$lo)) ||
     (is.infinite(hi) && is.finite(a$hi) && is.finite(b$hi))){
    return(.bt_R2_multiplier_unknown())
  }
  if(isTRUE(a$constant) && isTRUE(b$constant)){
    return(.bt_R2_multiplier_constant(a$value + b$value, lo, hi))
  }
  independent <- .bt_R2_multiplier_independent(a, b)
  ilo <- ihi <- NA_real_
  if(independent){
    inner_a <- if(isTRUE(a$constant)) c(a$value, a$value) else c(a$ilo, a$ihi)
    inner_b <- if(isTRUE(b$constant)) c(b$value, b$value) else c(b$ilo, b$ihi)
    if(!anyNA(c(inner_a, inner_b))){
      ilo <- inner_a[[1L]] + inner_b[[1L]]
      ihi <- inner_a[[2L]] + inner_b[[2L]]
    }
  }
  magnitude <- if(!anyNA(c(ilo, ihi))) max(abs(c(ilo, ihi))) else NA_real_
  atomless <- independent && (.bt_R2_multiplier_wide(a, magnitude) || .bt_R2_multiplier_wide(b, magnitude))
  zero <- if(lo > 0 || hi < 0){
    FALSE
  }else if(independent && (isTRUE(a$atomless) || isTRUE(b$atomless))){
    FALSE
  }else NA

  .bt_R2_multiplier_finish(list(lo = lo, hi = hi, ilo = ilo, ihi = ihi, constant = NA, value = NULL, zero = zero,
                                atomless = if(atomless) TRUE else NA, deps = .bt_R2_multiplier_deps(a, b),
                                undecided = character()))
}

# Whether a product (or quotient) of the operand 'x' with another operand can
# underflow to zero only on a negligible event: |x| below 'threshold' gives
# zero, and either no double of x lies there, or x is atom-free and that band
# holds a negligible part of its inner interval.
.bt_R2_multiplier_underflow_safe <- function(x, threshold){

  if(!is.finite(threshold)){
    return(FALSE)
  }
  if(threshold < 2^-1074 || x$lo >= threshold || x$hi <= -threshold){
    return(TRUE)
  }
  isTRUE(x$atomless) && .bt_R2_multiplier_inner(x) && 2 * threshold <= .bt_R2_multiplier_tail * (x$ihi - x$ilo)
}

# The smallest magnitude in the enclosure of a state (0 when it reaches zero).
.bt_R2_multiplier_min_magnitude <- function(x){
  if(x$lo > 0) x$lo else if(x$hi < 0) -x$hi else 0
}

.bt_R2_multiplier_max_magnitude <- function(x){
  max(abs(c(x$lo, x$hi)))
}

# The enclosure of a monotone binary operation 'f' of the enclosures of 'a'
# and 'b' (its four corners); NULL on overflow (an infinite corner of finite
# ends). 'underflow' flags a zero corner of nonzero ends.
.bt_R2_multiplier_corners <- function(a_ends, b_ends, f){

  ends_a <- c(a_ends[[1L]], a_ends[[1L]], a_ends[[2L]], a_ends[[2L]])
  ends_b <- c(b_ends[[1L]], b_ends[[2L]], b_ends[[1L]], b_ends[[2L]])
  corners <- f(ends_a, ends_b)
  # (zero times an infinite end: the other corners hold the extremes)
  corners[is.nan(corners)] <- 0
  if(any(is.infinite(corners) & is.finite(ends_a) & is.finite(ends_b))){
    return(NULL)
  }

  list(range = range(corners), underflow = any(corners == 0 & ends_a != 0 & ends_b != 0))
}

# Whether the enclosure of a state has one sign (does not straddle zero).
.bt_R2_multiplier_signed <- function(x){
  x$lo >= 0 || x$hi <= 0
}

# A product of two states. A factor that is zero with positive probability
# makes it zero with positive probability; nonzero factors give a nonzero
# product unless it underflows (.bt_R2_multiplier_underflow_safe()). Scaling
# by a nonzero constant keeps an atom-free law atom-free (relative spacing is
# preserved) unless it underflows; 0 * x is 0 and 1 * x is x for finite x.
.bt_R2_multiplier_product <- function(a, b){

  finite <- function(x) is.finite(x$lo) && is.finite(x$hi)
  if((.bt_R2_multiplier_exact(a, 0) && finite(b)) || (.bt_R2_multiplier_exact(b, 0) && finite(a))){
    return(.bt_R2_multiplier_constant(0))
  }
  if(.bt_R2_multiplier_exact(a, 1)) return(b)
  if(.bt_R2_multiplier_exact(b, 1)) return(a)
  outer <- .bt_R2_multiplier_corners(c(a$lo, a$hi), c(b$lo, b$hi), `*`)
  if(is.null(outer)){
    return(.bt_R2_multiplier_unknown())
  }
  if(isTRUE(a$constant) && isTRUE(b$constant)){
    return(.bt_R2_multiplier_constant(a$value * b$value, outer$range[[1L]], outer$range[[2L]]))
  }
  lo <- outer$range[[1L]]
  hi <- outer$range[[2L]]
  independent <- .bt_R2_multiplier_independent(a, b)
  safe <- !outer$underflow &&
    .bt_R2_multiplier_underflow_safe(a, if(.bt_R2_multiplier_signed(b) && .bt_R2_multiplier_min_magnitude(b) > 0)
      2^-1074 / .bt_R2_multiplier_min_magnitude(b) else 2^-537) &&
    .bt_R2_multiplier_underflow_safe(b, if(.bt_R2_multiplier_signed(a) && .bt_R2_multiplier_min_magnitude(a) > 0)
      2^-1074 / .bt_R2_multiplier_min_magnitude(a) else 2^-537)
  zero <- if(lo > 0 || hi < 0){
    FALSE
  }else if((isTRUE(a$zero) && finite(b)) || (isTRUE(b$zero) && finite(a))){
    TRUE
  }else if(isFALSE(a$zero) && isFALSE(b$zero) && safe){
    FALSE
  }else NA
  ilo <- ihi <- NA_real_
  if(isTRUE(a$constant) || isTRUE(b$constant)){
    scaled <- if(isTRUE(a$constant)) list(factor = a$value, x = b) else list(factor = b$value, x = a)
    if(.bt_R2_multiplier_inner(scaled$x) && .bt_R2_multiplier_exact(if(isTRUE(a$constant)) a else b, scaled$factor)){
      inner <- sort(scaled$factor * c(scaled$x$ilo, scaled$x$ihi))
      ilo <- inner[[1L]]
      ihi <- inner[[2L]]
    }
  }else if(independent && .bt_R2_multiplier_inner(a) && .bt_R2_multiplier_inner(b) &&
           .bt_R2_multiplier_signed(a) && .bt_R2_multiplier_signed(b)){
    inner <- .bt_R2_multiplier_corners(c(a$ilo, a$ihi), c(b$ilo, b$ihi), `*`)
    if(!is.null(inner)){
      ilo <- inner$range[[1L]]
      ihi <- inner$range[[2L]]
    }
  }
  one_constant <- isTRUE(a$constant) || isTRUE(b$constant)
  magnitude <- if(!anyNA(c(ilo, ihi))) max(abs(c(ilo, ihi))) else NA_real_
  atomless <- (independent || one_constant) && safe && (isTRUE(a$atomless) || isTRUE(b$atomless)) &&
    (is.na(magnitude) || (ihi - ilo) > .bt_R2_multiplier_spread * .bt_double_spacing(magnitude))

  .bt_R2_multiplier_finish(list(lo = lo, hi = hi, ilo = ilo, ihi = ihi, constant = NA, value = NULL, zero = zero,
                                atomless = if(atomless) TRUE else NA, deps = .bt_R2_multiplier_deps(a, b),
                                undecided = character()))
}

# A quotient a / b, which JAGS computes as one division: established only for
# a denominator that is nonzero on every draw; a denominator whose enclosure
# reaches zero must be atom-free with a negligible probability of a quotient
# that overflows.
.bt_R2_multiplier_quotient <- function(a, b){

  finite <- function(x) is.finite(x$lo) && is.finite(x$hi)
  if(!isFALSE(b$zero) || !finite(b)){
    return(.bt_R2_multiplier_unknown())
  }
  if(.bt_R2_multiplier_exact(a, 0) && finite(b)){
    return(.bt_R2_multiplier_constant(0))
  }
  if(.bt_R2_multiplier_exact(b, 1)){
    return(a)
  }
  separated <- b$lo > 0 || b$hi < 0
  if(separated){
    outer <- .bt_R2_multiplier_corners(c(a$lo, a$hi), c(b$lo, b$hi), `/`)
    if(is.null(outer)){
      return(.bt_R2_multiplier_unknown())
    }
    if(isTRUE(a$constant) && isTRUE(b$constant)){
      return(.bt_R2_multiplier_constant(a$value / b$value, outer$range[[1L]], outer$range[[2L]]))
    }
    lo <- outer$range[[1L]]
    hi <- outer$range[[2L]]
    underflow <- outer$underflow
  }else{
    # |a / b| overflows where |b| < |a| 2^-1024
    if(!finite(a) || !.bt_R2_multiplier_underflow_safe(b, .bt_R2_multiplier_max_magnitude(a) * 2^-1024)){
      return(.bt_R2_multiplier_unknown())
    }
    lo <- -Inf
    hi <- Inf
    underflow <- FALSE
  }
  independent <- .bt_R2_multiplier_independent(a, b)
  # |a / b| underflows where |a| < 2^-1074 |b|
  safe <- !underflow && .bt_R2_multiplier_underflow_safe(a, 2^-1074 * .bt_R2_multiplier_max_magnitude(b))
  zero <- if(lo > 0 || hi < 0){
    FALSE
  }else if(isTRUE(a$zero)){
    TRUE
  }else if(isFALSE(a$zero) && safe){
    FALSE
  }else NA
  ilo <- ihi <- NA_real_
  if(separated && isTRUE(b$constant) && .bt_R2_multiplier_exact(b, b$value) && .bt_R2_multiplier_inner(a)){
    inner <- sort(c(a$ilo, a$ihi) / b$value)
    ilo <- inner[[1L]]
    ihi <- inner[[2L]]
  }else if(separated && (independent || isTRUE(a$constant)) && .bt_R2_multiplier_signed(a) &&
           .bt_R2_multiplier_inner(b) && (isTRUE(a$constant) || .bt_R2_multiplier_inner(a))){
    inner_a <- if(isTRUE(a$constant)) c(a$value, a$value) else c(a$ilo, a$ihi)
    if(!isTRUE(a$constant) || .bt_R2_multiplier_exact(a, a$value)){
      inner <- .bt_R2_multiplier_corners(inner_a, c(b$ilo, b$ihi), `/`)
      if(!is.null(inner)){
        ilo <- inner$range[[1L]]
        ihi <- inner$range[[2L]]
      }
    }
  }
  magnitude <- if(!anyNA(c(ilo, ihi))) max(abs(c(ilo, ihi))) else NA_real_
  atomless <- (independent || isTRUE(a$constant) || isTRUE(b$constant)) && safe &&
    (isTRUE(a$atomless) || isTRUE(b$atomless)) &&
    (is.na(magnitude) || (ihi - ilo) > .bt_R2_multiplier_spread * .bt_double_spacing(magnitude))

  .bt_R2_multiplier_finish(list(lo = lo, hi = hi, ilo = ilo, ihi = ihi, constant = NA, value = NULL, zero = zero,
                                atomless = if(atomless) TRUE else NA, deps = .bt_R2_multiplier_deps(a, b),
                                undecided = character()))
}

# The double of the elementary function 'f' at 'x' as an end of an enclosure,
# widened by one unit in the last place outwards ('up' for an upper end):
# the math libraries of R and JAGS need not round alike. exp() of an argument
# below -746 is 0 in every library (its value is below a quarter of the
# smallest subnormal), log(1) is 0 and the correctly rounded sqrt() is not
# widened. An overflow from a finite argument is NA.
.bt_R2_multiplier_function_end <- function(x, f, up){

  value <- switch(f, exp = exp(x), log = log(x), sqrt = sqrt(x))
  if(is.na(value) || (is.infinite(value) && is.finite(x))){
    return(NA_real_)
  }
  if(identical(f, "sqrt") || is.infinite(value) || (identical(f, "log") && x == 1)){
    return(value)
  }
  if(value == 0){
    return(if(up && x > -746) 2^-1074 else 0)
  }
  value <- .bt_double_step(value, up)
  if(identical(f, "exp")) max(0, value) else value
}

# An increasing function (exp(), log(), sqrt()) of a state, on its domain
# (log() of a positive enclosure, sqrt() of a nonnegative one). exp() is
# nonzero only when the double of its lower end is positive; log() is zero
# exactly at 1, which an atom-free operand reaches with negligible
# probability; sqrt() is zero exactly where its operand is.
.bt_R2_multiplier_monotone <- function(a, f){

  if((identical(f, "log") && !(a$lo > 0)) || (identical(f, "sqrt") && !(a$lo >= 0))){
    return(.bt_R2_multiplier_unknown())
  }
  lo <- .bt_R2_multiplier_function_end(a$lo, f, FALSE)
  hi <- .bt_R2_multiplier_function_end(a$hi, f, TRUE)
  if(anyNA(c(lo, hi))){
    return(.bt_R2_multiplier_unknown())
  }
  if(isTRUE(a$constant)){
    value <- switch(f, exp = exp(a$value), log = log(a$value), sqrt = sqrt(a$value))
    return(.bt_R2_multiplier_constant(value, lo, hi))
  }
  ilo <- ihi <- NA_real_
  if(.bt_R2_multiplier_inner(a)){
    # (inwards by the widening: the ends keep positive probability beyond)
    ilo <- .bt_R2_multiplier_function_end(a$ilo, f, TRUE)
    ihi <- .bt_R2_multiplier_function_end(a$ihi, f, FALSE)
    if(anyNA(c(ilo, ihi))) ilo <- ihi <- NA_real_
  }
  magnitude <- if(!anyNA(c(ilo, ihi))) max(abs(c(ilo, ihi))) else NA_real_
  atomless <- isTRUE(a$atomless) && !is.na(magnitude) && (ihi - ilo) > .bt_R2_multiplier_spread * .bt_double_spacing(magnitude)
  zero <- switch(
    f,
    exp  = if(lo > 0) FALSE else NA,
    log  = if(lo > 0 || hi < 0) FALSE else if(isTRUE(a$atomless)) FALSE else NA,
    sqrt = a$zero
  )

  .bt_R2_multiplier_finish(list(lo = lo, hi = hi, ilo = ilo, ihi = ihi, constant = NA, value = NULL, zero = zero,
                                atomless = if(atomless) TRUE else NA, deps = a$deps, undecided = character()))
}

# abs() of a state: zero exactly where its operand is; at most two doubles
# map to one, so an atom-free operand stays atom-free.
.bt_R2_multiplier_abs <- function(a){

  if(isTRUE(a$constant)){
    bounds <- if(a$lo <= 0 && a$hi >= 0) c(0, max(abs(c(a$lo, a$hi)))) else sort(abs(c(a$lo, a$hi)))
    return(.bt_R2_multiplier_constant(abs(a$value), bounds[[1L]], bounds[[2L]]))
  }
  if(.bt_R2_multiplier_signed(a)){
    out <- if(a$hi <= 0) .bt_R2_multiplier_negate(a) else a
    out$value <- NULL
    return(out)
  }
  ilo <- ihi <- NA_real_
  if(isTRUE(a$atomless) && .bt_R2_multiplier_inner(a) && a$ilo < 0 && a$ihi > 0){
    # (an atom-free law with zero inside its inner interval puts mass on
    # [-m, m], m the smaller magnitude of the inner ends)
    ilo <- min(-a$ilo, a$ihi)
    ihi <- max(-a$ilo, a$ihi)
  }

  .bt_R2_multiplier_finish(list(lo = 0, hi = max(abs(c(a$lo, a$hi))), ilo = ilo, ihi = ihi, constant = NA,
                                value = NULL, zero = a$zero, atomless = a$atomless, deps = a$deps,
                                undecided = character()))
}

# The double of x^p as an end of an enclosure, widened by one unit in the last
# place ('up' for an upper end); 0 from a nonzero base is exactly 0 only when
# |x|^p is below 2^-1076; NA on overflow.
.bt_R2_multiplier_power_end <- function(x, p, up){

  value <- x^p
  if(is.na(value) || (is.infinite(value) && is.finite(x))){
    return(NA_real_)
  }
  if(p == 1 || x == 1 || x == 0 || is.infinite(value)){
    return(value)
  }
  if(value == 0){
    return(if(up && p * log2(abs(x)) >= -1076) 2^-1074 else 0)
  }
  .bt_double_step(value, up)
}

# A power a^b (or pow(a, b)): b^0 = 1, 1^b = 1 for finite b, with a constant
# exponent p a monotone function on each sign of a (integer p, or a
# nonnegative base; a negative p needs a base that is not zero), and of a
# positive constant base c a monotone function of b.
.bt_R2_multiplier_power <- function(a, b){

  finite <- function(x) is.finite(x$lo) && is.finite(x$hi)
  if(.bt_R2_multiplier_exact(b, 0)){
    return(.bt_R2_multiplier_constant(1))
  }
  if(.bt_R2_multiplier_exact(a, 1) && finite(b)){
    return(.bt_R2_multiplier_constant(1))
  }
  if(.bt_R2_multiplier_exact(b, 1)){
    return(a)
  }
  if(isTRUE(b$constant) && .bt_R2_multiplier_exact(b, b$value)){
    return(.bt_R2_multiplier_power_constant(a, b$value))
  }
  if(isTRUE(a$constant) && .bt_R2_multiplier_exact(a, a$value) && a$value > 0 && finite(b)){
    return(.bt_R2_multiplier_power_base(a$value, b))
  }

  .bt_R2_multiplier_unknown()
}

.bt_R2_multiplier_power_constant <- function(a, p){

  integer <- p == round(p)
  if((!integer && a$lo < 0) || (p < 0 && !(a$lo > 0 || a$hi < 0))){
    return(.bt_R2_multiplier_unknown())
  }
  # x^p on the sign of the base: increasing for p > 0 on [0, Inf), and with
  # an odd integer p on (-Inf, 0]; even integer powers are those of |a|
  even <- integer && p %% 2 == 0
  base <- if(even && !(a$lo >= 0)) .bt_R2_multiplier_abs(a) else a
  ends <- function(x_lo, x_hi, inward){
    if(p > 0){
      c(.bt_R2_multiplier_power_end(x_lo, p, inward), .bt_R2_multiplier_power_end(x_hi, p, !inward))
    }else{
      # (a negative power of a positive base decreases; of a negative base
      # with an odd exponent it decreases as well, and an even exponent was
      # taken of |a|)
      c(.bt_R2_multiplier_power_end(x_hi, p, inward), .bt_R2_multiplier_power_end(x_lo, p, !inward))
    }
  }
  outer <- ends(base$lo, base$hi, FALSE)
  if(anyNA(outer)){
    return(.bt_R2_multiplier_unknown())
  }
  if(isTRUE(a$constant)){
    return(.bt_R2_multiplier_constant(a$value^p, min(outer), max(outer)))
  }
  inner <- if(.bt_R2_multiplier_inner(base)) ends(base$ilo, base$ihi, TRUE) else c(NA_real_, NA_real_)
  # (the inward widening of a narrow inner interval can cross it over)
  if(anyNA(inner) || inner[[1L]] > inner[[2L]]) inner <- c(NA_real_, NA_real_)
  underflow <- p > 0 && ((outer[[1L]] == 0 && base$lo != 0) || (outer[[2L]] == 0 && base$hi != 0))
  # |a|^p underflows where |a| < 2^(-1075 / p)
  safe <- p < 0 || (!underflow && .bt_R2_multiplier_underflow_safe(a, 2^(-1075 / p)))
  zero <- if(min(outer) > 0 || max(outer) < 0){
    FALSE
  }else if(p > 0 && isTRUE(a$zero)){
    TRUE
  }else if(isFALSE(a$zero) && safe){
    FALSE
  }else NA
  magnitude <- if(!anyNA(inner)) max(abs(inner)) else NA_real_
  # (a power |p| >= 1 does not shrink relative spacing, so distinct doubles of
  # an atom-free base stay distinct; a smaller power needs the inner interval)
  atomless <- isTRUE(base$atomless) && safe && (abs(p) >= 1 || (!is.na(magnitude) &&
    abs(inner[[2L]] - inner[[1L]]) > .bt_R2_multiplier_spread * .bt_double_spacing(magnitude)))

  .bt_R2_multiplier_finish(list(lo = min(outer), hi = max(outer), ilo = inner[[1L]], ihi = inner[[2L]],
                                constant = NA, value = NULL, zero = zero, atomless = if(atomless) TRUE else NA,
                                deps = a$deps, undecided = character()))
}

# c^b of a positive constant c: increasing in b for c > 1, decreasing for c < 1.
.bt_R2_multiplier_power_base <- function(c, b){

  ends <- function(x_lo, x_hi, inward){
    sort(c(.bt_R2_multiplier_power_end(c, x_lo, if(c > 1) inward else !inward),
           .bt_R2_multiplier_power_end(c, x_hi, if(c > 1) !inward else inward)))
  }
  outer <- ends(b$lo, b$hi, FALSE)
  if(anyNA(outer)){
    return(.bt_R2_multiplier_unknown())
  }
  if(isTRUE(b$constant)){
    return(.bt_R2_multiplier_constant(c^b$value, outer[[1L]], outer[[2L]]))
  }
  inner <- if(.bt_R2_multiplier_inner(b)){
    # (inward: the lower end rounds up, the upper end down)
    x <- c(.bt_R2_multiplier_power_end(c, if(c > 1) b$ilo else b$ihi, TRUE),
           .bt_R2_multiplier_power_end(c, if(c > 1) b$ihi else b$ilo, FALSE))
    if(anyNA(x) || x[[1L]] > x[[2L]]) c(NA_real_, NA_real_) else x
  }else c(NA_real_, NA_real_)
  magnitude <- if(!anyNA(inner)) max(abs(inner)) else NA_real_
  atomless <- isTRUE(b$atomless) && !is.na(magnitude) &&
    (inner[[2L]] - inner[[1L]]) > .bt_R2_multiplier_spread * .bt_double_spacing(magnitude)

  .bt_R2_multiplier_finish(list(lo = outer[[1L]], hi = outer[[2L]], ilo = inner[[1L]], ihi = inner[[2L]],
                                constant = NA, value = NULL, zero = if(outer[[1L]] > 0) FALSE else NA,
                                atomless = if(atomless) TRUE else NA, deps = b$deps, undecided = character()))
}

# The law of the node 'node' of a multiplier (.bt_R2_multiplier_state()): of
# the declared prior of the fit that owns it or of the node that prior
# generates (.bt_prior_node_owner(), .bt_R2_multiplier_owner_state()), or the
# observed number of the model data (an element of a datum by its index: with
# k = c(NA, 1), 'k[2]' is the constant 1 and 'k[1]' a parameter); undecided
# otherwise, with why.
.bt_R2_multiplier_node_state <- function(node, context){

  undecided <- function(reason){
    state <- .bt_R2_multiplier_unknown()
    state$undecided <- stats::setNames(reason, node)
    state
  }
  owner <- .bt_prior_node_owner(node, context$prior_list)
  if(!is.null(owner)){
    state <- .bt_R2_multiplier_owner_state(owner, context$prior_list)
    if(is.na(state$zero) && !isTRUE(state$constant)){
      return(undecided(if(isFALSE(.bt_random_effect_node_zero_mass(owner))){
        "a node whose prior puts probability on values that the double-precision arithmetic of the model may round to zero"
      }else "a node whose prior does not establish whether it can be zero"))
    }
    return(state)
  }
  if(is.null(context$data)){
    return(undecided(paste0("not declared by this formula, and JAGS_formula() alone does not know the model ",
                            "data and priors of the fit")))
  }
  base <- .bt_jags_parameter_base(node)
  if(!base %in% names(context$data)){
    return(undecided("neither a parameter with a declared prior nor model data"))
  }
  value <- .bt_jags_data_element(context$data[[base]], .bt_jags_node_index(node))
  if(is.null(value)){
    return(undecided("model data that is not one observed number"))
  }

  .bt_R2_multiplier_constant(value)
}

# The state of a node owned by 'owner' (.bt_prior_node_owner()) among the
# priors 'prior_list': one point is its constant; a scalar continuous law
# (a declared prior, the marginal of a coordinate, or the law the emitter
# gives a generated node) has the enclosures of its quantiles
# (.bt_R2_multiplier_prior_state()); finitely many points vary between them;
# any other law has its support and zero mass, and varies when it is
# continuous and not zero. It depends on the entry of the prior that owns it.
.bt_R2_multiplier_owner_state <- function(owner, prior_list){

  deps <- .bt_R2_multiplier_entry_deps(owner$owner, prior_list[[owner$owner]])
  support <- .bt_prior_node_support(owner)
  if(!is.null(support) && identical(support$type, "points") && length(support$points) == 1L){
    return(.bt_R2_multiplier_constant(support$points))
  }
  law <- .bt_R2_multiplier_owner_law(owner)
  if(!is.null(law$prior)){
    state <- .bt_R2_multiplier_prior_state(law$prior)
    if(!is.null(state)){
      state$deps <- deps
      state <- .bt_R2_multiplier_finish(state)
      if(identical(law$transform, "exp")){
        state <- .bt_R2_multiplier_monotone(state, "exp")
      }else if(is.numeric(law$transform)){
        state <- .bt_R2_multiplier_product(.bt_R2_multiplier_constant(law$transform), state)
      }
      return(state)
    }
  }
  zero <- .bt_random_effect_node_zero_mass(owner)
  if(!is.null(support) && identical(support$type, "points") && !is.na(zero)){
    points <- support$points
    return(.bt_R2_multiplier_finish(list(lo = min(points), hi = max(points), ilo = min(points), ihi = max(points),
                                         constant = NA, value = NULL, zero = 0 %in% points, atomless = NA,
                                         deps = deps, undecided = character())))
  }
  bounds <- if(is.null(support)) c(-Inf, Inf) else support$bounds
  varies <- isFALSE(zero) && isTRUE(law$continuous)

  .bt_R2_multiplier_finish(list(lo = bounds[[1L]], hi = bounds[[2L]], ilo = NA_real_, ihi = NA_real_,
                                constant = if(varies) FALSE else NA, value = NULL, zero = zero,
                                atomless = if(varies) TRUE else NA, deps = deps, undecided = character()))
}

# The declared priors that the entry 'name' of a prior list with the prior
# 'prior' depends on: the entry, or NA when its prior shares nodes with other
# entries (an R-squared budget or prior, a regularized term, a prior with an
# expression parameter).
.bt_R2_multiplier_entry_deps <- function(name, prior){

  if(is.null(prior) || is.prior.R2(prior) || is.prior.R2_budget(prior) || is.prior.regularized_term(prior) ||
     .bt_prior_has_expression(prior)){
    return(NA_character_)
  }

  name
}

# The scalar law of a node owned by 'owner' as list(prior = <a scalar prior
# with that law, or NULL>, transform = <"exp", a number that scales it, or
# NULL>, continuous = <whether its law has no point mass>): the owner's
# continuous scalar prior, the marginal of a coordinate of a multivariate
# normal or t prior or of a factor prior with independent levels, or the law
# that the emitter gives a generated node.
.bt_R2_multiplier_owner_law <- function(owner){

  if(identical(owner$kind, "law")){
    return(list(prior = owner$law$prior, transform = owner$law$transform, continuous = isTRUE(owner$law$continuous)))
  }
  if(identical(owner$kind, "positive")){
    return(list(continuous = TRUE))
  }
  prior <- owner$prior
  if(!identical(owner$kind, "prior") || is.null(prior)){
    return(list(continuous = FALSE))
  }
  if(.bt_random_effect_continuous_prior(prior)){
    return(list(prior = prior, continuous = TRUE))
  }
  marginal <- .bt_R2_multiplier_marginal_prior(prior)

  list(prior = marginal, continuous = !is.null(marginal) || .bt_random_effect_continuous_element_prior(prior) ||
         .bt_R2_multiplier_continuous_mixture(prior))
}

# The scalar prior of one coordinate of a multivariate normal or t prior (the
# emitter's diagonal precision makes the coordinates normal or t with the
# declared scale) or of a factor prior with independent levels (treatment or
# independent contrasts); NULL for any other prior or nonnumeric parameters.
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
  if(is.prior.factor(declared) && (is.prior.treatment(declared) || is.prior.independent(declared)) &&
     isTRUE(declared$distribution %in% .bt_random_effect_continuous_families)){
    marginal <- tryCatch(prior(declared$distribution, parameters, truncation = declared$truncation),
                         error = function(e) NULL)
    if(!is.null(marginal) && .bt_random_effect_continuous_prior(marginal)){
      return(marginal)
    }
  }

  NULL
}

# Whether 'prior' is a mixture whose components with positive weight are all
# continuous scalar priors (no point mass).
.bt_R2_multiplier_continuous_mixture <- function(prior){

  if(!is.prior.mixture(prior) || is.prior.spike_and_slab(prior)){
    return(FALSE)
  }
  components <- lapply(.posterior_support_positive_prior_indices(prior), function(i) prior[[i]])
  length(components) > 0L && all(vapply(components, .bt_random_effect_continuous_prior, logical(1)))
}

# The state of a node with the continuous scalar prior 'prior' (numeric
# parameters and truncation): its enclosure ends at the quantiles of tail
# probability .bt_R2_multiplier_tail where the support is unbounded, at a
# finite end other than zero, and above an end at zero where the law puts at
# most that probability (.bt_R2_multiplier_zero_end()); its inner interval is
# its quartiles. It is nonzero when its enclosure excludes zero, or when zero
# lies strictly inside and it is atom-free at working precision. NULL when a
# quantile cannot be computed.
.bt_R2_multiplier_prior_state <- function(prior){

  if(!.bt_random_effect_continuous_prior(prior) || .is_prior_expression(prior)){
    return(NULL)
  }
  state <- tryCatch(suppressWarnings({
    tail <- .bt_R2_multiplier_tail
    lower <- prior$truncation[["lower"]]
    upper <- prior$truncation[["upper"]]
    log_C <- if(.is_prior_default_range(prior)) 0 else .prior_simple_log_C(prior)
    lo <- if(is.infinite(lower)){
      .prior_simple_base_q(prior, log(tail) + log_C, lower.tail = TRUE, log.p = TRUE)
    }else if(lower == 0){
      .bt_R2_multiplier_zero_end(prior, log_C, lower_end = TRUE)
    }else lower
    hi <- if(is.infinite(upper)){
      .prior_simple_base_q(prior, log(tail) + log_C, lower.tail = FALSE, log.p = TRUE)
    }else if(upper == 0){
      -.bt_R2_multiplier_zero_end(prior, log_C, lower_end = FALSE)
    }else upper
    inner <- if(.is_prior_default_range(prior)) .prior_simple_base_q(prior, c(0.25, 0.75)) else
      .prior_simple_quant(prior, c(0.25, 0.75))
    list(lo = lo, hi = hi, inner = inner)
  }), error = function(e) NULL)
  if(is.null(state) || anyNA(c(state$lo, state$hi)) || state$lo > state$hi){
    return(NULL)
  }
  ilo <- state$inner[[1L]]
  ihi <- state$inner[[2L]]
  if(anyNA(c(ilo, ihi)) || !is.finite(ilo) || !is.finite(ihi) || ilo > ihi){
    ilo <- ihi <- NA_real_
  }
  out <- list(lo = state$lo, hi = state$hi, ilo = ilo, ihi = ihi, constant = NA, value = NULL, zero = NA,
              atomless = NA, deps = NA_character_, undecided = character())
  if(!is.na(ilo) && (ihi - ilo) > .bt_R2_multiplier_spread * .bt_double_spacing(max(abs(c(ilo, ihi))))){
    out$atomless <- TRUE
  }
  out$zero <- if(out$lo > 0 || out$hi < 0){
    FALSE
  }else if(out$lo < 0 && out$hi > 0 && isTRUE(out$atomless)){
    FALSE
  }else NA

  out
}

# A positive bound below which the continuous scalar prior 'prior' (with the
# log mass 'log_C' of its truncation) puts at most .bt_R2_multiplier_tail of
# its probability next to a support end at zero (the lower end, or the upper
# end for 'lower_end' = FALSE, where the bound is returned as a magnitude):
# its quantile where the base law has no mass beyond zero (as a Gamma or a
# Beta), otherwise the tail probability over twice the largest density at
# zero, its quartiles, its median and its location. 0 when that quantile
# underflows: a Gamma(0.01, 1) is exactly zero in double precision with
# positive probability.
.bt_R2_multiplier_zero_end <- function(prior, log_C, lower_end){

  tail <- .bt_R2_multiplier_tail
  beyond <- .prior_simple_base_p(prior, 0, lower.tail = lower_end)
  if(isTRUE(beyond == 0)){
    end <- .prior_simple_base_q(prior, log(tail) + log_C, lower.tail = lower_end, log.p = TRUE)
    return(if(is.finite(end)) abs(end) else 0)
  }
  location <- unlist(prior$parameters[intersect(c("mean", "location"), names(prior$parameters))])
  points <- c(0, .prior_simple_quant(prior, c(0.25, 0.5, 0.75)), location)
  points <- points[is.finite(points)]
  density <- exp(.prior_simple_base_d(prior, points, log = TRUE) - log_C)
  M <- 2 * max(density, na.rm = TRUE)
  if(!is.finite(M) || M <= 0){
    return(0)
  }

  tail / M
}
