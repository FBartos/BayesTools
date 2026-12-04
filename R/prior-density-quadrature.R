# Batched adaptive quadrature of prior densities at many values.
#
# A plotted density whose route has quadrature leaves (conditional-normal
# mixtures, scale mixtures and two-term convolutions) needs the ordinate's 1-D
# integral at every displayed value. Instead of one adaptive QUADPACK call per
# value, the integrals of all values are refined together: each value keeps the
# breakpoints of its ordinate (the same pieces), every round evaluates all
# pending intervals of all values in one call of an integrand vectorized over
# (node, value) pairs, and the intervals of values whose summed error estimate
# exceeds their tolerance are bisected. The rules and error estimates are
# QUADPACK's: qk21 on finite intervals, and qk15i on an interval with an
# infinite end, mapped to t in (0, 1] by x = a + d (1 - t) / t (d = +-1). The
# acceptance criterion, summed error <= relative * value, is applied per value
# with a positive finite value (a purely relative criterion, so a saturated
# first estimate of a far-tail value is refined as well); a value that does not
# meet it within the round cap is NA, and callers then evaluate its ordinate.
# Bisection without extrapolation converges too slowly next to an integrable
# singularity of the integrand (a term with an infinite density at a finite
# support bound, .prior_density_singular_bounds()) to reach 1e-8, so such
# leaves are batched only for display grids, with the ordinates' acceptance
# criterion of 1e-4 (.prior_density_route_quadrature_density()). Next to a
# strong singularity (.prior_density_strong_singularity()) the error estimate
# of the bisection is not reliable at that criterion either, so those leaves
# are not batched at all.

.prior_density_quadrature_tolerance <- function(){

  list(relative = 1e-8, max_rounds = 60L, max_intervals = 4096L)
}

# Whether the declared density of a simple continuous prior is infinite at each
# of the finite values 'bounds' (its support bounds by default).
.prior_density_singular_bounds <- function(prior,
                                           bounds = unlist(prior$truncation[c("lower", "upper")],
                                                           use.names = FALSE)){

  vapply(bounds, function(bound){
    is.finite(bound) && isTRUE(is.infinite(suppressWarnings(exp(lpdf(prior, bound)))))
  }, logical(1))
}

# The logarithm of an upper bound of the density of a simple continuous prior
# on [lower, upper] intersected with its support (-Inf for an empty
# intersection), NA where none is established (a family that is not listed,
# or a density that cannot be evaluated). The densities of the listed
# families are monotone between their stationary points (the mode and, for the
# Beta, moment and inverse-moment families, an antimode), which are known in
# closed form: normal, t and Cauchy at the location, laplace at its kink,
# lognormal exp(meanlog - sdlog^2), gamma (shape - 1) / rate for a shape
# above 1 (decreasing otherwise), inverse gamma scale / (shape + 1), Beta
# (alpha - 1) / (alpha + beta - 2) (monotone for alpha + beta = 2), the
# exponential and uniform densities monotone; the moment density
# d^(2 n) exp(-d^2 / (2 tau)) at the distance d = 0 and sqrt(2 n tau) from the
# location, the inverse-moment density d^(-nu - 1) exp(-tau^n d^(-2 n)) at
# d = (2 n tau^n / (nu + 1))^(1 / (2 n)) on either side
# (.prior_scale_product_factor_tail_start() has their parameterization). The
# supremum is then the largest density at the ends of the interval and at the
# stationary points inside it (a density infinite at an end gives Inf), raised
# by a relative 1e-8 for the rounding of its evaluation, as
# .prior_ordered_product_density_supremum() does for the bounds of a total.
.prior_density_interval_log_supremum <- function(prior, lower, upper){

  lower <- max(lower, prior$truncation$lower)
  upper <- min(upper, prior$truncation$upper)
  if(is.na(lower) || is.na(upper) || lower > upper){
    return(-Inf)
  }
  parameters <- prior$parameters
  stationary <- switch(
    prior$distribution,
    "normal"    = parameters$mean,
    "t"         = parameters$location,
    "cauchy"    = parameters$location,
    "laplace"   = parameters$location,
    "lognormal" = exp(parameters$meanlog - parameters$sdlog^2),
    "gamma"     = if(parameters$shape > 1) (parameters$shape - 1) / parameters$rate else numeric(),
    "invgamma"  = parameters$scale / (parameters$shape + 1),
    "beta"      = if(parameters$alpha + parameters$beta != 2){
      (parameters$alpha - 1) / (parameters$alpha + parameters$beta - 2)
    }else numeric(),
    "exp"       = numeric(),
    "uniform"   = numeric(),
    "moment"    = parameters$location + c(-1, 0, 1) * sqrt(2 * parameters$order * parameters$tau),
    "invmoment" = parameters$location + c(-1, 1) * exp((log(2 * parameters$order) +
      parameters$order * log(parameters$tau) - log(parameters$df + 1)) / (2 * parameters$order)),
    NULL
  )
  if(is.null(stationary) || anyNA(stationary)){
    return(NA_real_)
  }
  points <- unique(c(lower, upper, stationary[stationary > lower & stationary < upper]))
  # a density vanishes at an infinite end of the support of these families
  points <- points[is.finite(points)]
  if(length(points) == 0L){
    return(NA_real_)
  }
  log_density <- tryCatch(
    suppressWarnings(.prior_simple_lpdf(prior, points)),
    error = function(e) rep(NA_real_, length(points))
  )
  if(anyNA(log_density)){
    return(NA_real_)
  }
  max(log_density) + log1p(1e-8)
}

# The error-free product of doubles (Dekker's splitting, without a fused
# multiply-add): a b = p + e exactly with p = fl(a b), vectorized; e is NA
# where the splitting could overflow or the error term be subnormal (a, b or
# p nonzero outside [2^-480, 2^480]).
.prior_two_product <- function(a, b){

  p <- a * b
  split <- function(x){
    c <- 134217729 * x
    high <- c - (c - x)
    list(high = high, low = x - high)
  }
  sa <- split(a)
  sb <- split(b)
  e <- ((sa$high * sb$high - p) + sa$high * sb$low + sa$low * sb$high) + sa$low * sb$low
  in_range <- function(x) !is.na(x) & (x == 0 | (abs(x) >= 2^-480 & abs(x) <= 2^480))
  e[!(in_range(a) & in_range(b) & in_range(p))] <- NA_real_
  list(p = p, e = e)
}

# The sign of x - y z for doubles, exactly (y z = p + e by .prior_two_product();
# within a factor two of p, x - p is exact and fl((x - p) - e) has the sign of
# the exact difference; farther away the sign of x - p decides), NA where the
# product is not error-free.
.prior_sign_difference_product <- function(x, y, z){

  product <- .prior_two_product(y, z)
  if(is.na(product$e)){
    return(NA_real_)
  }
  p <- product$p
  if(!(p / 2 <= x && x <= 2 * p) && !(2 * p <= x && x <= p / 2)){
    return(sign(x - p))
  }
  sign((x - p) - product$e)
}

# The sign of a^2 - b^2 k for positive doubles a, b and k: the four exact parts
# of b^2 k (a^2 = p_1 + e_1, b^2 = p_2 + e_2, p_2 k = p_3 + e_3,
# e_2 k = p_4 + e_4) leave p_1 - p_3, exact within a factor two, and small
# parts summed with an error of at most 4 units of eps of their magnitudes; NA
# where that error leaves the sign open or a product is not error-free.
.prior_sign_square_difference <- function(a, b, k){

  t1 <- .prior_two_product(a, a)
  t2 <- .prior_two_product(b, b)
  t3 <- .prior_two_product(t2$p, k)
  t4 <- .prior_two_product(t2$e, k)
  if(anyNA(c(t1$e, t2$e, t3$e, t4$e))){
    return(NA_real_)
  }
  if(t1$p > 2 * t3$p || t3$p > 2 * t1$p){
    return(sign(t1$p - t3$p))
  }
  small <- c(t1$e, -t3$e, -t4$p, -t4$e)
  total <- (t1$p - t3$p) + sum(small)
  error <- 2 * .Machine$double.eps * (sum(abs(small)) + abs(total))
  if(total == 0 && all(small == 0)){
    return(0)
  }
  if(abs(total) > error) sign(total) else NA_real_
}

# The logarithm of an upper bound of P(lower < X < upper) for a simple
# continuous prior X (with its truncation), -Inf for an empty interval and NA
# where none is established. It is the smaller of two bounds: the interval mass
# from the prior's tail probabilities (.prior_simple_log_interval_mass(), which
# takes the difference within the smaller tail), raised by a relative 1e-8 and
# by 1e-13 of that tail for the cancellation and the rounding of the two tail
# probabilities (a difference of two tails cannot resolve an interval of a few
# units in the last place), and the width of the interval times the density's
# supremum on it (.prior_density_interval_log_supremum()), which resolves such
# an interval where the density is finite.
.prior_log_interval_probability_bound <- function(prior, lower, upper){

  lower <- max(lower, prior$truncation$lower)
  upper <- min(upper, prior$truncation$upper)
  if(is.na(lower) || is.na(upper)){
    return(NA_real_)
  }
  if(lower >= upper){
    return(-Inf)
  }
  from_tails <- tryCatch(suppressWarnings({
    log_normalizer <- if(.is_prior_default_range(prior)) 0 else .prior_simple_log_C(prior)
    log_mass <- .prior_simple_log_interval_mass(prior, lower, upper)
    log_tail <- min(
      .prior_simple_base_p(prior, upper, log.p = TRUE),
      .prior_simple_base_p(prior, lower, lower.tail = FALSE, log.p = TRUE)
    )
    .prior_normal_logaddexp(log_mass + log1p(1e-8), log(1e-13) + log_tail) - log_normalizer
  }), error = function(e) NA_real_)
  if(isTRUE(is.nan(from_tails))){
    from_tails <- NA_real_
  }
  from_density <- if(is.finite(upper - lower)){
    log(upper - lower) + .prior_density_interval_log_supremum(prior, lower, upper)
  }else{
    NA_real_
  }
  out <- suppressWarnings(min(c(from_tails, from_density), na.rm = TRUE))
  if(!is.finite(out) && out != -Inf) NA_real_ else min(out, 0)
}

# Smallest exponent p of an infinite density at a finite bound (a density
# ~ distance^(p - 1) there: the shape of a gamma density at 0, of a beta
# density at either bound, .prior_density_bound_exponent()) that is not a
# strong singularity.
.prior_density_quadrature_strong_exponent <- function(){

  0.1
}

# Whether a simple continuous prior has a strong singularity at one of the
# finite values 'bounds' (its support bounds by default): an infinite density
# whose exponent is below .prior_density_quadrature_strong_exponent() or not
# known (e.g. a Beta share of a Dirichlet(0.05) allocation). The batched
# bisection's error estimate is not reliable next to such a singularity, also
# where the other term's density cancels it at the bound (a zero bound of the
# share of a product): accepted at an estimate of 1e-4, grid values of a
# Beta(0.05, 0.15) share were 4.3e-4 off, and of a Beta(0.3, 0.05) multiplier
# 2.8e-4. Leaves with such a term therefore take per-value ordinates even in
# display grids (.prior_density_route_quadrature_density()).
.prior_density_strong_singularity <- function(prior,
                                              bounds = unlist(prior$truncation[c("lower", "upper")],
                                                              use.names = FALSE)){

  singular <- .prior_density_singular_bounds(prior, bounds)
  if(!any(singular)){
    return(FALSE)
  }
  exponents <- vapply(bounds[singular], function(bound){
    .prior_density_bound_exponent(prior, bound)
  }, numeric(1))
  any(is.na(exponents) | exponents < .prior_density_quadrature_strong_exponent())
}

# Gauss-Kronrod rules on [-1, 1] (QUADPACK qk21 and qk15i): nodes, Kronrod
# weights and the embedded Gauss weights (zero at Kronrod-only nodes).
.prior_density_quadrature_rules <- function(){

  mirror <- function(half){
    c(half[-length(half)], half[length(half)], rev(half[-length(half)]))
  }
  k21_nodes <- c(
    0.995657163025808080735527280689003, 0.973906528517171720077964012084452,
    0.930157491355708226001207180059508, 0.865063366688984510732096688423493,
    0.780817726586416897063717578345042, 0.679409568299024406234327365114874,
    0.562757134668604683339000099272694, 0.433395394129247190799265943165784,
    0.294392862701460198131126603103866, 0.148874338981631210884826001129720,
    0
  )
  k21_kronrod <- c(
    0.011694638867371874278064396062192, 0.032558162307964727478818972459390,
    0.054755896574351996031381300244580, 0.075039674810919952767043140916190,
    0.093125454583697605535065465083366, 0.109387158802297641899210590325805,
    0.123491976262065851077600525472847, 0.134709217311473325928054001771707,
    0.142775938577060080797094273138717, 0.147739104901338491374841515972068,
    0.149445554002916905664936468389821
  )
  k21_gauss <- c(
    0, 0.066671344308688137593568809893332,
    0, 0.149451349150580593145776339657697,
    0, 0.219086362515982043995534934228163,
    0, 0.269266719309996355091226921569469,
    0, 0.295524224714752870173892994651338,
    0
  )
  k15_nodes <- c(
    0.991455371120812639206854697526329, 0.949107912342758524526189684047851,
    0.864864423359769072789712788640926, 0.741531185599394439863864773280788,
    0.586087235467691130294144845693013, 0.405845151377397166906606412076961,
    0.207784955007898467600689403773245, 0
  )
  k15_kronrod <- c(
    0.022935322010529224963732008058970, 0.063092092629978553290700663189204,
    0.104790010322250183839876322541518, 0.140653259715525918745189590510238,
    0.169004726639267902826583426598550, 0.190350578064785409913256402421014,
    0.204432940075298892414161999234649, 0.209482141084727828012999174891714
  )
  k15_gauss <- c(
    0, 0.129484966168869693270611432679082,
    0, 0.279705391489276667901467771423780,
    0, 0.381830050505118944950369775488975,
    0, 0.417959183673469387755102040816327
  )
  list(
    finite   = list(nodes   = c(-k21_nodes[-11L], k21_nodes[11L], rev(k21_nodes[-11L])),
                    kronrod = mirror(k21_kronrod),
                    gauss   = mirror(k21_gauss)),
    infinite = list(nodes   = c(-k15_nodes[-8L], k15_nodes[8L], rev(k15_nodes[-8L])),
                    kronrod = mirror(k15_kronrod),
                    gauss   = mirror(k15_gauss))
  )
}

# Kronrod estimates and QUADPACK error estimates of the intervals
# [lower, upper] (in t for an infinite end) of 'kind' 0 (finite), 1 (x = anchor
# + (1 - t) / t) or -1 (x = anchor - (1 - t) / t), with 'index' the value of
# each interval. 'integrand(nodes, index)' is vectorized over pairs; an
# integrand given as list(shared, value) is value(shared(nodes), index), where
# 'shared' returns a list of the terms that do not depend on the value. The
# values of a leaf share most of their intervals, so the nodes and the shared
# terms are computed once per distinct interval.
.prior_density_quadrature_coordinate <- function(lower, upper, logarithmic = FALSE,
                                                 finite_nodes = .prior_density_quadrature_rules()$finite$nodes){

  kind <- if(is.finite(lower) && is.finite(upper)) 0L else if(is.finite(lower)) 1L else -1L
  anchor <- if(kind == 1L) lower else if(kind == -1L) upper else 0
  out <- list(lower = if(kind == 0L) lower else 0,
    upper = if(kind == 0L) upper else 1, kind = kind, anchor = anchor,
    physical_lower = lower, physical_upper = upper, log_scale = 0)
  if(kind != 0L && logarithmic){
    exponent <- if(anchor == 0) 0 else floor(log2(abs(anchor)))
    if(exponent == 1024) exponent <- 1023
    scale <- 2^exponent
    if(!is.finite(scale) || scale <= 0){
      .prior_numerical_signal("quadrature coordinate", "declared", "finite", integer(),
        "The physical anchor has no representable affine source scale", error = TRUE)
    }
    out$log_scale <- log(scale)
  }else if(logarithmic && lower != 0 && upper != 0 && sign(lower) == sign(upper)){
    bounds <- sort(log(abs(c(lower, upper))))
    nodes <- bounds[1L] / 2 + bounds[2L] / 2 +
      (bounds[2L] - bounds[1L]) / 2 * finite_nodes
    mapped <- sign(lower) * exp(nodes)
    # The logarithms of the ends of a piece whose relative width r is small
    # differ by about r, while each is rounded at about 1e-16: the transported
    # nodes move by a fraction of about 1e-16 / r of the piece (1e-4 at
    # r = 1e-12), and the integral with them. Such a piece takes the affine
    # transport, which has no such error.
    narrow <- (upper - lower) / max(abs(c(lower, upper))) < 1e-3
    if(!narrow && bounds[1L] < bounds[2L] && all(is.finite(mapped)) && all(mapped != 0) &&
       all(mapped > lower & mapped < upper) && !anyDuplicated(mapped)){
      out$lower <- bounds[1L]
      out$upper <- bounds[2L]
      out$kind <- 2L * sign(lower)
    }else{
      # Preselect an affine power-of-two transport for narrow physical
      # geometry that rounded logarithms cannot preserve. This also carries
      # the interval scale in log space before a tiny kernel is exponentiated.
      exponent <- floor(log2(max(abs(c(lower, upper)))))
      if(exponent == 1024) exponent <- 1023
      scale <- 2^exponent
      affine <- c(lower, upper) / scale
      nodes <- affine[1L] / 2 + affine[2L] / 2 +
        (affine[2L] - affine[1L]) / 2 * finite_nodes
      mapped <- scale * nodes
      if(!is.finite(scale) || scale <= 0 || any(!is.finite(affine)) ||
         any(affine == 0) || affine[1L] >= affine[2L] ||
         any(!is.finite(mapped)) || any(mapped <= lower | mapped >= upper) || anyDuplicated(mapped)){
        .prior_numerical_signal("quadrature coordinate", "declared", "finite", integer(),
          "The narrow finite piece has no representable affine interior correspondence", error = TRUE)
      }
      out$lower <- affine[1L]
      out$upper <- affine[2L]
      out$kind <- 3L
      out$log_scale <- log(scale)
    }
  }
  out
}

.prior_density_quadrature_source <- function(nodes, kind, anchor, log_scale = 0){

  kind <- rep_len(kind, length(nodes))
  anchor <- rep_len(anchor, length(nodes))
  log_scale <- rep_len(log_scale, length(nodes))
  log_jacobian <- rep(0, length(nodes))
  source <- nodes
  infinite <- abs(kind) == 1L
  logarithmic <- abs(kind) == 2L
  affine <- kind == 3L
  if(any(affine)){
    source[affine] <- 2^round(log_scale[affine] / log(2)) * nodes[affine]
    log_jacobian[affine] <- log_scale[affine]
    if(any(!is.finite(source[affine]) | source[affine] == 0)){
      .prior_numerical_signal("quadrature source map", "declared", "finite", which(affine),
        "A required affine source node lost representable range", error = TRUE)
    }
  }
  if(any(infinite)){
    t <- nodes[infinite]
    scale <- 2^round(log_scale[infinite] / log(2))
    step <- scale * (1 - t) / t
    mapped <- anchor[infinite] + kind[infinite] * step
    bad <- !is.finite(mapped)
    if(any(bad)){
      mapped[bad] <- (anchor[infinite][bad] * t[bad] +
        kind[infinite][bad] * scale[bad] * (1 - t[bad])) / t[bad]
    }
    if(any(!is.finite(mapped)) || any(t < 1 & mapped == anchor[infinite])){
      .prior_numerical_signal("quadrature source map", "declared", "finite", which(infinite),
        "A required physical source node lost representable range or correspondence", error = TRUE)
    }
    source[infinite] <- mapped
    log_jacobian[infinite] <- log_scale[infinite] - 2 * log(t)
  }
  if(any(logarithmic)){
    source[logarithmic] <- sign(kind[logarithmic]) * exp(nodes[logarithmic])
    log_jacobian[logarithmic] <- nodes[logarithmic]
    if(any(!is.finite(source[logarithmic]) | source[logarithmic] == 0)){
      .prior_numerical_signal("quadrature source map", "declared", "finite", which(logarithmic),
        "A required logarithmic source node lost representable range", error = TRUE)
    }
  }
  list(source = source, log_jacobian = log_jacobian)
}

.prior_density_quadrature_evaluate <- function(integrand, lower, upper, kind,
                                               anchor, index, rules,
                                               physical_lower = lower, physical_upper = upper,
                                               log_scale = rep(0, length(lower))){

  value <- error <- numeric(length(lower))
  use_log <- !is.function(integrand) && is.function(integrand$log_value)
  for(infinite in c(FALSE, TRUE)){
    selected <- which((abs(kind) == 1L) == infinite)
    if(length(selected) == 0L){
      next
    }
    rule <- if(infinite) rules$infinite else rules$finite
    k <- length(rule$nodes)
    # Exact tuple grouping avoids formatted-double keys and packed indices.
    key <- rep(1L, length(selected))
    for(field in list(lower, upper, kind, anchor, physical_lower, physical_upper, log_scale)){
      tuple <- complex(real = key, imaginary = field[selected])
      key <- match(tuple, tuple)
    }
    distinct <- which(!duplicated(key))
    map <- match(key, key[distinct])
    first <- selected[distinct]
    centre <- (lower[first] + upper[first]) / 2
    half <- (upper[first] - lower[first]) / 2
    nodes <- rep(centre, each = k) + rep(half, each = k) * rule$nodes
    mapped <- if(use_log){
      .prior_density_quadrature_source(nodes, rep(kind[first], each = k),
        rep(anchor[first], each = k), rep(log_scale[first], each = k))
    }else list(source = if(infinite){
      rep(anchor[first], each = k) + rep(kind[first], each = k) * (1 - nodes) / nodes
    }else nodes, log_jacobian = rep(0, length(nodes)))
    source <- mapped$source
    log_pieces <- which(abs(kind[first]) %in% c(2L, 3L))
    for(piece in log_pieces){
      selected_nodes <- (piece - 1L) * k + seq_len(k)
      physical <- source[selected_nodes]
      if(anyDuplicated(physical) || any(physical <= physical_lower[first[piece]] |
                                         physical >= physical_upper[first[piece]])){
        .prior_numerical_signal("quadrature source map", "declared", "finite", selected_nodes,
          "Transported nodes lost physical interior order or correspondence", error = TRUE)
      }
    }
    columns <- rep((map - 1L) * k, each = k) + seq_len(k)
    pair_index <- rep(index[selected], each = k)
    f <- if(is.function(integrand)){
      integrand(source[columns], pair_index)
    }else{
      evaluator <- if(use_log) integrand$log_value else integrand$value
      evaluator(lapply(integrand$shared(source), `[`, columns), pair_index)
    }
    if(use_log){
      f <- exp(f + mapped$log_jacobian[columns])
    }else if(infinite){
      f <- f / (nodes^2)[columns]
    }
    half <- half[map]
    f <- matrix(f, nrow = k)
    # an interval with a non-finite integrand value gets an infinite error
    finite <- is.finite(f)
    invalid <- colSums(!finite) > 0
    f[!finite] <- 0
    kronrod <- colSums(rule$kronrod * f)
    gauss <- colSums(rule$gauss * f)
    absolute <- colSums(rule$kronrod * abs(f))
    mean_f <- kronrod / 2
    spread <- colSums(rule$kronrod * abs(f - rep(mean_f, each = k)))
    estimate_error <- abs((kronrod - gauss) * half)
    absolute <- absolute * abs(half)
    spread <- spread * abs(half)
    scaled <- spread != 0 & estimate_error != 0
    estimate_error[scaled] <- spread[scaled] *
      pmin(1, (200 * estimate_error[scaled] / spread[scaled])^1.5)
    roundoff <- absolute > .Machine$double.xmin / (50 * .Machine$double.eps)
    estimate_error[roundoff] <- pmax(50 * .Machine$double.eps * absolute[roundoff],
                                     estimate_error[roundoff])
    estimate <- kronrod * half
    invalid <- invalid | !is.finite(estimate) | !is.finite(estimate_error)
    estimate_error[invalid] <- Inf
    value[selected] <- estimate
    error[selected] <- estimate_error
  }
  list(value = value, error = error)
}

# Integrals over the pieces between consecutive 'breakpoints[[j]]' (sorted;
# infinite ends allowed) of integrand(nodes, index) (or its split form, see
# .prior_density_quadrature_evaluate()) for each value j, refined
# in one batched loop. Returns the integrals, NA where the acceptance
# criterion is not met (including zero and non-finite integrals). An optional
# 'omitted' (per value, nonnegative) bounds a part of the value's integral that
# the integrand leaves out: it is added to the value's error estimate before
# the criterion, and a value whose omitted part alone reaches its criterion is
# not refined further (NA). A numerical condition (e.g. a piece without a
# representable node transport) discards only the values it concerns: a
# failing batch is halved until the failing values are isolated, and those
# are NA.
.prior_density_quadrature_batch <- function(integrand, breakpoints,
                                            tolerance = .prior_density_quadrature_tolerance(),
                                            omitted = NULL){

  n_values <- length(breakpoints)
  attempt <- function(selected){
    kept <- rep(list(numeric()), n_values)
    kept[selected] <- breakpoints[selected]
    tryCatch(
      .prior_density_quadrature_batch_values(integrand, kept, tolerance, omitted)[selected],
      BayesTools_numerical_condition = function(condition){
        if(length(selected) == 1L){
          return(NA_real_)
        }
        first <- seq_len(length(selected) %/% 2L)
        c(attempt(selected[first]), attempt(selected[-first]))
      }
    )
  }
  out <- rep(NA_real_, n_values)
  if(n_values > 0L){
    out[] <- attempt(seq_len(n_values))
  }
  out
}

.prior_density_quadrature_batch_values <- function(integrand, breakpoints, tolerance, omitted = NULL){

  n_values <- length(breakpoints)
  out <- rep(NA_real_, n_values)
  if(n_values == 0L){
    return(out)
  }
  if(is.null(omitted)){
    omitted <- rep(0, n_values)
  }
  rules <- .prior_density_quadrature_rules()

  pieces <- lengths(breakpoints) - 1L
  index <- rep(seq_len(n_values), pmax(pieces, 0L))
  a <- unlist(lapply(breakpoints, function(points) points[-length(points)]), use.names = FALSE)
  b <- unlist(lapply(breakpoints, function(points) points[-1L]), use.names = FALSE)
  if(length(a) == 0L){
    return(out)
  }
  # a doubly infinite piece is split at zero
  both <- is.infinite(a) & is.infinite(b)
  if(any(both)){
    index <- c(index[!both], index[both], index[both])
    a_new <- c(a[!both], a[both], rep(0, sum(both)))
    b <- c(b[!both], rep(0, sum(both)), b[both])
    a <- a_new
  }
  kind <- ifelse(is.finite(a) & is.finite(b), 0L, ifelse(is.finite(a), 1L, -1L))
  anchor <- ifelse(kind == 1L, a, ifelse(kind == -1L, b, 0))
  logarithmic <- !is.function(integrand) && is.function(integrand$log_value)
  coordinates <- lapply(seq_along(a), function(i){
    .prior_density_quadrature_coordinate(a[[i]], b[[i]], logarithmic, rules$finite$nodes)
  })
  lower <- vapply(coordinates, `[[`, numeric(1), "lower")
  upper <- vapply(coordinates, `[[`, numeric(1), "upper")
  kind <- vapply(coordinates, `[[`, numeric(1), "kind")
  log_scale <- vapply(coordinates, `[[`, numeric(1), "log_scale")
  physical_lower <- a
  physical_upper <- b
  keep <- lower < upper
  lower <- lower[keep]; upper <- upper[keep]; kind <- kind[keep]
  anchor <- anchor[keep]; index <- index[keep]
  log_scale <- log_scale[keep]; physical_lower <- physical_lower[keep]; physical_upper <- physical_upper[keep]

  estimate <- .prior_density_quadrature_evaluate(
    integrand, lower, upper, kind, anchor, index, rules, physical_lower, physical_upper, log_scale
  )
  value <- estimate$value
  error <- estimate$error
  active <- rep(TRUE, n_values)
  # per-value summaries of the intervals' 'x' (NA for a value without
  # intervals), each over the value's intervals in their order
  per_value <- function(x, summary){
    present <- which(tabulate(index, nbins = n_values) > 0L)
    codes <- integer(n_values)
    codes[present] <- seq_along(present)
    groups <- structure(codes[index], levels = as.character(seq_along(present)),
                        class = "factor")
    out <- rep(NA_real_, n_values)
    out[present] <- vapply(base::split(x, groups), summary, numeric(1))
    out
  }
  for(round in seq_len(tolerance$max_rounds + 1L)){
    total <- per_value(value, sum)
    total_error <- per_value(error, sum)
    bound <- tolerance$relative * abs(total)
    accepted <- active & is.finite(total) & total > 0 & is.finite(total_error) &
      total_error + omitted <= bound
    out[accepted] <- total[accepted]
    active <- active & !accepted
    # refinement cannot reduce an omitted part that alone reaches the criterion
    active[which(active & omitted > 0 & omitted >= bound)] <- FALSE
    # a value whose refinement has produced too many intervals ends (NA)
    active[tabulate(index, nbins = n_values) > tolerance$max_intervals] <- FALSE
    if(!any(active) || round > tolerance$max_rounds){
      break
    }
    # only the intervals of pending values are refined further
    pending <- active[index]
    lower <- lower[pending]; upper <- upper[pending]; kind <- kind[pending]
    anchor <- anchor[pending]; index <- index[pending]
    log_scale <- log_scale[pending]; physical_lower <- physical_lower[pending]; physical_upper <- physical_upper[pending]
    value <- value[pending]; error <- error[pending]
    # bisect the intervals with the largest errors of each pending value;
    # an interval that can no longer be bisected ends that value's refinement
    largest <- per_value(error, max)
    split <- error > 0 & error >= largest[index] / 8
    middle <- lower[split] / 2 + upper[split] / 2
    stuck <- middle <= lower[split] | middle >= upper[split]
    if(any(stuck)){
      active[unique(index[split][stuck])] <- FALSE
      split[which(split)[stuck]] <- FALSE
      middle <- middle[!stuck]
    }
    if(!any(split)){
      break
    }
    split_at <- which(split)
    left <- list(lower = lower[split_at], upper = middle)
    right <- list(lower = middle, upper = upper[split_at])
    halves <- .prior_density_quadrature_evaluate(
      integrand,
      c(left$lower, right$lower), c(left$upper, right$upper),
      rep(kind[split_at], 2L), rep(anchor[split_at], 2L), rep(index[split_at], 2L),
      rules, rep(physical_lower[split_at], 2L), rep(physical_upper[split_at], 2L), rep(log_scale[split_at], 2L)
    )
    n_split <- length(split_at)
    upper[split_at] <- middle
    value[split_at] <- halves$value[seq_len(n_split)]
    error[split_at] <- halves$error[seq_len(n_split)]
    lower <- c(lower, right$lower)
    upper <- c(upper, right$upper)
    kind <- c(kind, kind[split_at])
    anchor <- c(anchor, anchor[split_at])
    log_scale <- c(log_scale, log_scale[split_at])
    physical_lower <- c(physical_lower, physical_lower[split_at])
    physical_upper <- c(physical_upper, physical_upper[split_at])
    index <- c(index, index[split_at])
    value <- c(value, halves$value[n_split + seq_len(n_split)])
    error <- c(error, halves$error[n_split + seq_len(n_split)])
  }
  out
}
