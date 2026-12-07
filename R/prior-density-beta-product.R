# Prior densities of products of independent Beta shares.
#
# The SD of a nested variance allocation multiplies its scale prior T by the
# square roots of independent Dirichlet margins S_i ~ Beta(a_i, b_i) of its
# levels (R/prior-density-allocation.R). Chains of shares are first reduced
# exactly: Beta(a, b) x Beta(a + b, c) is Beta(a, b + c) (in either order), so a
# chain may collapse to one share, whose route is the Beta-share scale
# product. Two shares that remain are the multiplier law of this file: the law
# of U = log P, P = S_1 S_2, on (-Inf, 0). With X_i = -log S_i (density
# f_i(x) = exp(-a_i x) (1 - exp(-x))^(b_i - 1) / B(a_i, b_i), x > 0), the
# density of U at u = -w is the convolution
#
#   h(u) = int_0^w f_2(y) f_1(w - y) dy,
#
# a positive integral (no cancellation; the closed form
# f_P(p) = G p^(a_1 - 1) (1 - p)^(b_1 + b_2 - 1)
# 2F1(a_1 + b_1 - a_2, b_2; b_1 + b_2; 1 - p), G = Gamma(a_1 + b_1)
# Gamma(a_2 + b_2) / (Gamma(a_1) Gamma(a_2) Gamma(b_1 + b_2)), cancels
# catastrophically near integer a_2 - a_1 and is used only by the tests). The
# integral over y is a double-exponential quadrature (the rules of the R2
# densities, .bt_R2_density_de_piece()) on pieces split at the features of the
# integrand: the bulk of both log-Beta factors, the transitions of
# 1 - exp(-y) at distance 1 from both ends, the decay exp(-(a_2 - a_1) y)
# beyond them, the end layers where the other factor decays quickly, and the
# mode of the integrand with its local scale. The end pieces take the power
# substitution of their singular end. A value is accepted when the steps h and
# 2 h agree within .prior_beta_product_kernel_error() on the log scale and no
# node at the limits of a rule carries mass; other values are integrated by
# stats::integrate() over the logistic share of the distance
# (.bt_R2_density_integrate()), and a value that also fails there stops with a
# numerical condition. The accepted step difference is an error estimate, not
# a bound (comparisons with high-precision references found errors of at most
# 3.8e-9 where it accepted 1e-6); the scale-product quadratures add it to
# their error estimates. The R2 kernel of
# the same integral (.bt_R2_density_log_h()) is not used: its pieces keep the
# decay exp(-(a_2 - a_1) y) inside one long piece, where its step check fails
# for distances beyond about 50 (a difference of 6e-5 for Beta(1.5, 2.5) x
# Beta(1, 2)) and every such value falls back to stats::integrate(), and it
# relaxes the check below a log density of -745, where an error of 9.6e-4
# was accepted for Beta(2, 2) x Beta(4, 100).
#
# Endpoint behavior: with a_min = min(a_i) and m the number of shares at a_min,
# f_P(p) ~ C p^(a_min - 1) log(1 / p)^(m - 1) at 0, C = B(|a_2 - a_1|, b_k) /
# (B(a_1, b_1) B(a_2, b_2)) for the share k with the larger a, and
# 1 / (B(a_1, b_1) B(a_2, b_2)) for m = 2; at 1, f_P(p) ~
# B(b_1, b_2) / (B(a_1, b_1) B(a_2, b_2)) (1 - p)^(b_1 + b_2 - 1). The mapped
# multiplier sqrt(k P) has the density 2 C k^(-a_min) v^(2 a_min - 1)
# log(k / v^2)^(m - 1) near 0.

.prior_beta_product_law <- function(alpha, beta){

  valid <- is.numeric(alpha) && is.numeric(beta) && length(alpha) == 2L &&
    length(beta) == 2L && all(is.finite(c(alpha, beta))) && all(c(alpha, beta) > 0)
  if(!valid){
    stop("A Beta-product law needs two positive finite shapes 'alpha' and 'beta'.", call. = FALSE)
  }
  # the share with the smaller 'alpha' first (ties ordered by 'beta'), so that
  # equal laws have one representation
  order <- order(alpha, beta)
  list(type = "beta_product", alpha = unname(alpha[order]), beta = unname(beta[order]))
}

.prior_beta_product_is <- function(x){

  is.list(x) && identical(x$type, "beta_product")
}

# The exact reduction of independent Beta shares: Beta(a, b) x Beta(a + b, c) is
# Beta(a, b + c). 'shares' are lists with 'alpha', 'beta' and 'scale' (the
# shares sqrt(scale * S)); the scales of a reduced pair multiply. Pairs are
# reduced until none matches (the result does not depend on the order of the
# shares for chains of matching pairs). a + b matches a shape within four
# machine epsilons relative (0.1 + 0.2 is not 0.3 in floating point; the
# Dirichlet shapes of a chain are sums of declared concentrations).
.prior_beta_product_reduce <- function(shares){

  matches <- function(alpha, sum){
    abs(alpha - sum) <= 4 * .Machine$double.eps * max(abs(alpha), abs(sum))
  }
  repeat{
    n <- length(shares)
    if(n < 2L){
      return(shares)
    }
    pair <- NULL
    for(i in seq_len(n)){
      for(j in seq_len(n)){
        if(i != j && matches(shares[[j]]$alpha, shares[[i]]$alpha + shares[[i]]$beta)){
          pair <- c(i, j)
          break
        }
      }
      if(!is.null(pair)){
        break
      }
    }
    if(is.null(pair)){
      return(shares)
    }
    reduced <- shares[[pair[1L]]]
    reduced$beta <- reduced$beta + shares[[pair[2L]]]$beta
    reduced$scale <- reduced$scale * shares[[pair[2L]]]$scale
    shares <- c(list(reduced), shares[-pair])
  }
}

# Accepted error estimate of the log density h (the step-halving difference of
# the double-exponential quadrature, and the relative tolerance of its
# stats::integrate() fallback, far below it).
.prior_beta_product_kernel_error <- function(){

  1e-6
}

# Step of the double-exponential rules of the kernel (the coarse step is
# twice as long).
.prior_beta_product_de_step <- function(){

  1 / 8
}

.prior_beta_product_log_normalizer <- function(law){

  lbeta(law$alpha[1L], law$beta[1L]) + lbeta(law$alpha[2L], law$beta[2L])
}

# log h(u), the density of U = log(S_1 S_2) at u (vectorized). u = 0 takes the
# limit at P = 1 ((-u)^(b_1 + b_2 - 1)); u = -Inf has density 0.
.prior_beta_product_log_h <- function(law, u){

  out <- rep(NA_real_, length(u))
  known <- !is.na(u)
  out[known & (u > 0 | u == -Inf)] <- -Inf
  one <- which(known & u == 0)
  if(length(one) > 0L){
    total <- sum(law$beta)
    out[one] <- if(total > 1) -Inf else if(total < 1) Inf else
      lbeta(law$beta[1L], law$beta[2L]) - .prior_beta_product_log_normalizer(law)
  }
  inside <- which(known & u < 0 & u > -Inf)
  if(length(inside) == 0L){
    return(out)
  }
  w <- -u[inside]
  quadrature <- .prior_beta_product_log_h_de(law, w)
  value <- quadrature$log
  failed <- which(!is.finite(value) | quadrature$truncation |
                    quadrature$difference > .prior_beta_product_kernel_error())
  for(i in failed){
    value[i] <- .prior_beta_product_log_h_integrate(law, w[i], quadrature$breaks[i, ])
  }
  out[inside] <- value
  out
}

# The features of the integrand at the distances w (a matrix, one row per value,
# NA where a feature lies outside (0, w)).
.prior_beta_product_breaks <- function(law, w){

  a1 <- law$alpha[1L]; b1 <- law$beta[1L]
  a2 <- law$alpha[2L]; b2 <- law$beta[2L]
  delta <- a2 - a1
  n <- length(w)
  # the bulk of X_2 (from 0) and of X_1 (from w)
  bulk_2 <- rep(digamma(a2 + b2) - digamma(a2), n)
  bulk_1 <- w - (digamma(a1 + b1) - digamma(a1))
  # the decay exp(-delta y) beyond the transition of 1 - exp(-y) at y = 1
  decay <- if(delta > 0) outer(rep(1, n), 1 + c(1, 4, 16, 64) / delta) else matrix(NA_real_, n, 0L)
  # the end layers where the other factor varies quickly next to an end, at
  # the rate (b - 1) / (exp(w) - 1) (only where its scale is short against w)
  layer <- function(b){
    rate <- abs(b - 1) / expm1(w)
    outer(ifelse(rate > 8 / w, 1 / rate, NA_real_), c(1, 4, 16))
  }
  layer_0 <- layer(b1)
  layer_w <- w - layer(b2)
  # the mode of the integrand: with t = exp(-y) and p = exp(-w), the zero of
  # the derivative of the log integrand is a root of A t^2 + B t + C, and its
  # local scale is the inverse square root of the curvature there
  p <- exp(-w)
  A <- b2 - 1 + delta
  B <- p * (b1 - b2) - delta * (1 + p)
  C <- p * (delta - b1 + 1)
  discriminant <- B^2 - 4 * A * C
  q <- -(B + ifelse(B >= 0, 1, -1) * sqrt(pmax(discriminant, 0))) / 2
  roots <- cbind(q / A, C / q)
  roots[!(is.finite(roots) & discriminant >= 0 & roots > p & roots < 1)] <- NA
  modes <- -log(roots)
  curvature <- function(y){
    (b2 - 1) * exp(-y) / expm1(-y)^2 + (b1 - 1) * exp(-(w - y)) / expm1(-(w - y))^2
  }
  # a maximum (positive curvature of the negative log integrand), split at
  # its local scale when that is short against w
  mode_breaks <- matrix(NA_real_, n, 0L)
  for(k in seq_len(ncol(modes))){
    y <- modes[, k]
    curvature_y <- curvature(y)
    scale <- rep(NA_real_, n)
    maximum <- !is.na(curvature_y) & curvature_y > 0 & is.finite(curvature_y)
    scale[maximum] <- 1 / sqrt(curvature_y[maximum])
    y[!is.finite(scale)] <- NA
    scale[!is.finite(scale) | scale >= w / 8] <- NA
    mode_breaks <- cbind(mode_breaks, y, outer(y, rep(1, 4L)) + outer(scale, c(-2, 2, -8, 8)))
  }
  breaks <- cbind(bulk_2, bulk_1, 1, w - 1, decay, layer_0, layer_w, mode_breaks)
  breaks[!(is.finite(breaks) & breaks > 0 & breaks < w)] <- NA
  breaks
}

# log h at the distances w = -u > 0 by double-exponential quadrature on the
# pieces between the sorted features: the log value, the step-halving
# difference, the truncation check and the break points.
.prior_beta_product_log_h_de <- function(law, w, h = .prior_beta_product_de_step()){

  a1 <- law$alpha[1L]; b1 <- law$beta[1L]
  a2 <- law$alpha[2L]; b2 <- law$beta[2L]
  n <- length(w)
  breaks <- .prior_beta_product_breaks(law, w)
  k <- ncol(breaks)
  # sorted break points of each row, padded by repeating the last one
  # (zero-length pieces carry no mass); a row without break points takes w / 2
  sorted <- matrix(breaks[order(row(breaks), breaks, na.last = TRUE)], n, k, byrow = TRUE)
  valid <- rowSums(!is.na(sorted))
  sorted[valid == 0L, 1L] <- w[valid == 0L] / 2
  valid <- pmax(valid, 1L)
  last <- sorted[cbind(seq_len(n), valid)]
  missing <- is.na(sorted)
  sorted[missing] <- matrix(last, n, k)[missing]
  starts <- cbind(0, sorted)
  stops <- cbind(sorted, w)

  log_f <- function(y, log_y, rest, log_rest){
    .bt_R2_density_log_beta_at(y, a2, b2, log_y) + .bt_R2_density_log_beta_at(rest, a1, b1, log_rest)
  }
  fine <- coarse <- truncated <- matrix(-Inf, n, ncol(starts))
  for(j in seq_len(ncol(starts))){
    length_j <- pmax(stops[, j] - starts[, j], 0)
    if(j == 1L){
      # singular left end: distance from 0
      nodes <- .bt_R2_density_de_piece(length_j, min(b2, 1), h)
      log_y <- nodes$log_d
      y <- exp(log_y)
      rest <- w - y
      log_rest <- log(rest)
    }else if(j == ncol(starts)){
      # singular right end: distance from w
      nodes <- .bt_R2_density_de_piece(length_j, min(b1, 1), h)
      log_rest <- nodes$log_d
      rest <- exp(log_rest)
      y <- w - rest
      log_y <- log(y)
    }else{
      nodes <- .bt_R2_density_de_piece(length_j, 1, h)
      y <- starts[, j] + exp(nodes$log_d)
      log_y <- log(y)
      rest <- w - y
      log_rest <- log(rest)
    }
    terms <- log_f(y, log_y, rest, log_rest) + nodes$log_weight
    terms[!is.finite(terms)] <- -Inf
    total <- .bt_R2_density_logsumexp_rows(terms)
    m <- ncol(terms)
    edge <- .bt_R2_density_row_max(terms[, c(1:3, (m - 2):m), drop = FALSE])
    fine[, j] <- total
    coarse[, j] <- .bt_R2_density_logsumexp_rows(terms[, nodes$coarse, drop = FALSE]) + log(2)
    truncated[, j] <- ifelse(is.finite(total), edge - total, -Inf)
  }
  fine_total <- .bt_R2_density_logsumexp_rows(fine)
  coarse_total <- .bt_R2_density_logsumexp_rows(coarse)
  relevant <- fine > fine_total + .bt_R2_density_de_truncation
  list(
    log        = fine_total,
    difference = abs(fine_total - coarse_total),
    truncation = rowSums(relevant & truncated > .bt_R2_density_de_truncation) > 0,
    breaks     = sorted
  )
}

# log h at one distance w by stats::integrate() over the logistic share s of the
# distance (y = w plogis(s)), split at the images of the break points; a
# numerical condition when the integration fails.
.prior_beta_product_log_h_integrate <- function(law, w, breaks){

  a1 <- law$alpha[1L]; b1 <- law$beta[1L]
  a2 <- law$alpha[2L]; b2 <- law$beta[2L]
  log_f <- function(s){
    log_g <- stats::plogis(s, log.p = TRUE)
    log_g1 <- stats::plogis(-s, log.p = TRUE)
    log(w) + log_g + log_g1 +
      .bt_R2_density_log_beta_at(w * exp(log_g), a2, b2, log(w) + log_g) +
      .bt_R2_density_log_beta_at(w * exp(log_g1), a1, b1, log(w) + log_g1)
  }
  breaks <- unique(breaks[is.finite(breaks) & breaks > 0 & breaks < w])
  tryCatch(
    .bt_R2_density_integrate(log_f, -Inf, Inf, c(0, stats::qlogis(breaks / w)),
                             .prior_beta_product_kernel_error() / 1e4, "log share of the product"),
    BayesTools_R2_density_unavailable = function(e){
      .prior_numerical_signal("Beta-product kernel", "beta", "logarithmic", 1L,
        "The density of the product of two Beta shares could not be resolved at the requested value",
        error = TRUE)
    }
  )
}

# Approximate quantiles of U = log P (break points only): W = -U matched by its
# mean and variance (sums of digamma and trigamma differences) to a gamma law.
.prior_beta_product_quantile <- function(law, probabilities){

  gamma <- .prior_beta_product_gamma_approximation(law)
  -stats::qgamma(probabilities, shape = gamma$shape, rate = gamma$rate, lower.tail = FALSE)
}

# The gamma law matched to W = -U by its mean and variance.
.prior_beta_product_gamma_approximation <- function(law){

  mean <- sum(digamma(law$alpha + law$beta) - digamma(law$alpha))
  variance <- sum(trigamma(law$alpha) - trigamma(law$alpha + law$beta))
  list(shape = mean^2 / variance, rate = mean / variance)
}

# Break-point setup of the multiplier U on (-Inf, 0) (as
# .prior_conditional_normal_breakpoint_setup()): its bound 0 is singular when
# b_1 + b_2 < 1.
.prior_beta_product_breakpoint_setup <- function(law){

  singular <- c(FALSE, sum(law$beta) < 1)
  probabilities <- c(1e-6, 1e-3, .02, .25, .5, .75, .98, 1 - 1e-3, if(!singular[2L]) 1 - 1e-6)
  list(lower = -Inf, upper = 0, singular = singular,
       quantiles = .prior_beta_product_quantile(law, probabilities),
       quartiles = if(any(singular)) .prior_beta_product_quantile(law, c(.25, .75)))
}

# Whether the singularity of h at u = 0 ((-u)^(b_1 + b_2 - 1)) is strong
# (.prior_density_strong_singularity()).
.prior_beta_product_strong_singularity <- function(law){

  sum(law$beta) < .prior_density_quadrature_strong_exponent()
}

# The coordinate v of an integral over u in (-Inf, 0) whose integrand behaves
# as (-u)^(B - 1) at u = 0 (h of a law with B = b_1 + b_2 < 1, times a factor
# that is smooth there, the map being sqrt(k) > 0): v = u below -1 and
# v = -(-u)^B on [-1, 0], continuous and increasing, so that the integrand
# times du / dv = (-v)^(1 / B - 1) / B is finite and positive at v = 0 and the
# far tail keeps its coordinate. 'points' maps break points (adding -1, where
# the Jacobian has a kink), 'from' maps nodes back to u and 'log_jacobian'
# is log(du / dv).
.prior_beta_product_end_map <- function(power){

  near <- function(x) x > -1
  list(
    points = function(u){
      v <- u
      v[near(u)] <- -(-u[near(u)])^power
      sort(unique(c(v, if(min(u) < -1 && max(u) > -1) -1)))
    },
    from = function(v){
      u <- v
      u[near(v)] <- -(-v[near(v)])^(1 / power)
      u
    },
    log_jacobian = function(v){
      out <- numeric(length(v))
      out[near(v)] <- (1 / power - 1) * log(-v[near(v)]) - log(power)
      out
    }
  )
}

# The behavior of f_P at 0: the exponent a_min, the multiplicity m of a_min
# (m = 2: a log(1 / p) factor) and log C of f_P(p) ~ C p^(a_min - 1)
# log(1 / p)^(m - 1).
.prior_beta_product_zero <- function(law){

  alpha <- law$alpha
  multiplicity <- sum(alpha == min(alpha))
  log_coefficient <- -.prior_beta_product_log_normalizer(law) +
    if(multiplicity == 1L) lbeta(alpha[2L] - alpha[1L], law$beta[2L]) else 0
  list(exponent = min(alpha), multiplicity = multiplicity, log_coefficient = log_coefficient)
}

# The exponent d of a simple continuous scale prior at 0, f(t) ~ c t^(d - 1):
# the gamma shape, the beta alpha, 1 for families with a positive finite
# density at a lower bound 0, Inf when the support starts above 0 or the
# density vanishes faster than any power (lognormal, inverse gamma); NA
# otherwise.
.prior_beta_product_factor_exponent <- function(prior){

  lower <- prior$truncation$lower
  if(!is.numeric(lower) || length(lower) != 1L || is.na(lower) || lower < 0){
    return(NA_real_)
  }
  if(lower > 0){
    return(Inf)
  }
  switch(
    prior$distribution,
    "gamma"     = prior$parameters$shape,
    "beta"      = prior$parameters$alpha,
    "normal"    = ,
    "t"         = ,
    "cauchy"    = ,
    "laplace"   = ,
    "exp"       = ,
    "uniform"   = 1,
    "lognormal" = ,
    "invgamma"  = Inf,
    NA_real_
  )
}

# log E[T^(-s)] of a scale prior T: closed forms for the untruncated gamma
# (s log(rate) + lgamma(shape - s) - lgamma(shape), shape > s), lognormal
# (-s meanlog + s^2 sdlog^2 / 2) and inverse-gamma (1 / T ~ Gamma(shape,
# rate = scale): lgamma(shape + s) - lgamma(shape) - s log(scale)) families;
# for a prior whose support starts above 0 (E[T^(-s)] finite for every s) the
# quadrature of f(t) t^(-s) of .prior_density_inverse_moment() (NA when it is
# rejected); NA otherwise.
.prior_beta_product_factor_log_inverse_moment <- function(prior, s){

  parameters <- prior$parameters
  lower <- prior$truncation$lower
  untruncated <- isTRUE(lower == 0) && isTRUE(prior$truncation$upper == Inf)
  if(untruncated && identical(prior$distribution, "gamma")){
    if(parameters$shape <= s){
      return(NA_real_)
    }
    return(s * log(parameters$rate) + lgamma(parameters$shape - s) - lgamma(parameters$shape))
  }
  if(untruncated && identical(prior$distribution, "lognormal")){
    return(-s * parameters$meanlog + s^2 * parameters$sdlog^2 / 2)
  }
  if(untruncated && identical(prior$distribution, "invgamma")){
    return(lgamma(parameters$shape + s) - lgamma(parameters$shape) - s * log(parameters$scale))
  }
  if(is.numeric(lower) && length(lower) == 1L && isTRUE(lower > 0)){
    moment <- .prior_density_inverse_moment(prior, .prior_linear_density_default_grid(), power = s)
    return(if(isTRUE(is.finite(moment$log_value))) moment$log_value else NA_real_)
  }
  NA_real_
}

# The power of the density of X = scale * T * sqrt(k P) at 0 (T the scale
# prior 'factor', P the product of the law): for independent positive factors
# whose densities behave as t^(d - 1) and v^(2 a_min - 1) log(1 / v)^(m - 1)
# at 0, f(x) ~ C x^(r - 1) log(1 / x)^(j - 1) with r = min(d, 2 a_min) and j
# the multiplicity of r among (d, 2 a_min with multiplicity m) (the poles of
# the Mellin transforms add). With j = 1, C = c_T E[M^(-d)] when d = r (c_T the
# coefficient of the scale prior) and c_M E[T^(-r)] when 2 a_min = r (c_M =
# 2 C_P k^(-a_min), C_P of .prior_beta_product_zero(); E[T^(-r)] of
# .prior_beta_product_factor_log_inverse_moment(), NA where it has no value),
# times scale^(-r).
# NULL when the exponent of the scale prior is not known. The square of an SD
# reads it (.prior_density_ordinate_exp_lin_boundary()).
.prior_beta_product_scale_zero <- function(factor, law, k, scale = 1){

  d <- .prior_beta_product_factor_exponent(factor)
  if(is.na(d)){
    return(NULL)
  }
  zero <- .prior_beta_product_zero(law)
  exponents <- c(d, rep(2 * zero$exponent, zero$multiplicity))
  r <- min(exponents)
  j <- sum(exponents == r)
  log_coefficient <- NA_real_
  if(j == 1L){
    log_coefficient <- if(d == r){
      .prior_density_ordinate_lower_log_coefficient(.prior_density_ordinate_prior_provenance(factor), d) -
        d / 2 * log(k) + .prior_beta_product_log_inverse_moment(law, d / 2)
    }else{
      log(2) + zero$log_coefficient - zero$exponent * log(k) +
        .prior_beta_product_factor_log_inverse_moment(factor, r)
    }
    log_coefficient <- log_coefficient - r * log(abs(scale))
    if(!is.finite(log_coefficient)){
      log_coefficient <- NA_real_
    }
  }
  list(exponent = r, log_power = j - 1L, log_coefficient = log_coefficient)
}

# log E[P^(-s)] (Inf when an alpha is at most s).
.prior_beta_product_log_inverse_moment <- function(law, s){

  if(any(law$alpha <= s)){
    return(Inf)
  }
  sum(lbeta(law$alpha - s, law$beta) - lbeta(law$alpha, law$beta))
}

# log of an upper bound of P(U < u), U = log P (vectorized over u): the
# Chernoff bound P(P < e^u) <= E[P^(-s)] e^(s u) for every s in (0, a_min),
# at the s that stats::optimize() finds (any s gives a valid bound), and at
# most 1.
.prior_beta_product_log_lower_tail_bound <- function(law, u){

  a_min <- min(law$alpha)
  vapply(u, function(value){
    if(is.na(value) || value >= 0){
      return(0)
    }
    if(value == -Inf){
      return(-Inf)
    }
    bound <- stats::optimize(function(s){
      .prior_beta_product_log_inverse_moment(law, s) + s * value
    }, c(0, a_min))$objective
    min(0, bound)
  }, numeric(1))
}

# log of an upper bound of P(lower < U < upper), U = log(S_1 S_2) = V_1 + V_2
# with V_i = log S_i of density g_i(v) = e^(a_i v) (1 - e^v)^(b_i - 1) /
# B(a_i, b_i) on (-Inf, 0), from closed forms (the kernel h is an estimate,
# .prior_beta_product_log_h()). G_j(y), the supremum of g_j on (-Inf, y], is
# g_j(y) for b_j <= 1 (g_j increases) and g_j(min(y, v_j)) at the mode
# v_j = log(a_j / (a_j + b_j - 1)) of the log-concave g_j otherwise, and
# T_j(e) = P(V_j > -e) the Beta tail P(1 - S_j < 1 - e^-e). Given V_i = v, U
# is in the interval of width w = upper - lower when V_j is in a window of
# width w ending at upper - v: for v in [lower, upper] that window reaches
# above -w, and for v in a piece [v_l, v_r] of [upper, 0] it lies below
# upper - v_l and above lower - v_r, so
#   P <= P(V_i in [lower, upper]) T_j(w)
#        + sum over the pieces P(V_i in [v_l, v_r]) min(w G_j(upper - v_l), T_j(v_r - lower)),
# with the probabilities of V_i from its Beta tails. The pieces are geometric
# towards v = upper (where G_j may be singular) and 64 equal ones, so the
# bound stays within a small factor of the probability (a bound from the
# suprema of g_i alone was e^(23 a) too large at u = -46 and refused SDs of
# 1e-10 with truncated scales); the smaller of the two orders of the shares,
# and P(V_i > lower) (U <= V_i), each raised by a relative 1e-8 and by 1e-13
# of the tail it takes for the rounding of the Beta tails.
.prior_beta_product_log_interval_bound <- function(law, lower, upper){

  upper <- min(upper, 0)
  if(is.na(lower) || is.na(upper)){
    return(NA_real_)
  }
  if(lower >= upper){
    return(-Inf)
  }
  # log sup of g_j on (-Inf, y] (vectorized over y <= 0)
  log_sup <- function(j, y){
    alpha <- law$alpha[j]
    beta <- law$beta[j]
    if(beta > 1){
      y <- pmin(y, log(alpha / (alpha + beta - 1)))
    }
    out <- alpha * y - lbeta(alpha, beta) + if(beta == 1) 0 else (beta - 1) * log(-expm1(y))
    out[y == 0] <- if(beta < 1) Inf else if(beta == 1) log(alpha) else -Inf
    out
  }
  # log P(V_j > -e) (vectorized over e >= 0)
  log_tail <- function(j, e){
    out <- stats::pbeta(-expm1(-e), law$beta[j], law$alpha[j], log.p = TRUE)
    out[e == Inf] <- 0
    out
  }
  # log of a bound of P(l < V_i < r) for l < r <= 0 (vectorized)
  log_mass <- function(i, l, r){
    alpha <- law$alpha[i]
    beta <- law$beta[i]
    log_lower <- function(x){
      out <- stats::pbeta(exp(x), alpha, beta, log.p = TRUE)
      small <- exp(x) < .Machine$double.xmin
      out[small] <- alpha * x[small] - log(alpha) - lbeta(alpha, beta)
      out
    }
    low <- r <= log(.5)
    out <- numeric(length(l))
    tail <- numeric(length(l))
    if(any(low)){
      top <- log_lower(r[low])
      out[low] <- .prior_logdiffexp(top, log_lower(l[low]))
      tail[low] <- top
    }
    if(any(!low)){
      first <- log_tail(i, -l[!low])
      out[!low] <- .prior_logdiffexp(first, log_tail(i, -r[!low]))
      tail[!low] <- first
    }
    .prior_normal_logaddexp(out + log1p(1e-8), log(1e-13) + tail)
  }
  log_width <- log(upper - lower)
  fractions <- sort(unique(c(0, 2^(-(0:80) / 2), (1:63) / 64)))
  points <- unique(upper * (1 - fractions))
  points <- sort(points[points >= upper & points <= 0])
  v_l <- points[-length(points)]
  v_r <- points[-1L]
  candidates <- c(log_tail(1L, -lower), log_tail(2L, -lower))
  for(order in list(c(1L, 2L), c(2L, 1L))){
    i <- order[1L]
    j <- order[2L]
    terms <- log_mass(i, lower, upper) + log_tail(j, upper - lower)
    if(length(v_l) > 0L){
      window <- pmin(log_width + log_sup(j, upper - v_l), log_tail(j, v_r - lower))
      terms <- c(terms, log_mass(i, v_l, v_r) + window)
    }
    terms <- terms[!is.na(terms) & terms > -Inf]
    candidates <- c(candidates, if(length(terms) == 0L) -Inf else max(terms) + log(sum(exp(terms - max(terms)))))
  }
  candidates <- candidates[!is.na(candidates)]
  if(length(candidates) == 0L){
    return(NA_real_)
  }
  min(min(candidates) + log1p(1e-8), 0)
}

# The message of a region integral that is zero at every node.
.prior_beta_product_zero_region <- function(){

  "zero probability for a structurally positive region"
}

# log of an upper bound of P(U > u), U = log P (vectorized over u): the
# Chernoff bound P(P > e^u) <= E[P^s] e^(-s u) for every s > 0 (E[P^s] =
# prod B(a_i + s, b_i) / B(a_i, b_i)), at the s that stats::optimize() finds
# over log(s) (any s gives a valid bound), and at most 1.
.prior_beta_product_log_upper_tail_bound <- function(law, u){

  vapply(u, function(value){
    if(is.na(value) || value < 0 && !is.finite(value)){
      return(0)
    }
    if(value >= 0){
      return(-Inf)
    }
    bound <- stats::optimize(function(log_s){
      s <- exp(log_s)
      sum(lbeta(law$alpha + s, law$beta) - lbeta(law$alpha, law$beta)) - s * value
    }, c(-20, 700))$objective
    min(0, bound)
  }, numeric(1))
}

.prior_beta_product_provenance <- function(law){

  list(kind = "beta_product", alpha = law$alpha, beta = law$beta, coordinate = "log")
}

# The law of U = log S of one share S ~ Beta(alpha, beta), for the
# 'beta_product_power' leaf of a point scale times one share: its density
# e^(alpha u) (1 - e^u)^(beta - 1) / B(alpha, beta) is closed-form, with the
# complement 1 - e^u = -expm1(u) stable next to u = 0.
.prior_beta_share_law <- function(alpha, beta){

  if(!is.numeric(alpha) || !is.numeric(beta) || length(alpha) != 1L || length(beta) != 1L ||
     !is.finite(alpha) || !is.finite(beta) || alpha <= 0 || beta <= 0){
    stop("A Beta-share law needs a positive finite 'alpha' and 'beta'.", call. = FALSE)
  }
  list(type = "beta_share", alpha = alpha, beta = beta)
}

.prior_beta_share_is <- function(x){

  is.list(x) && identical(x$type, "beta_share")
}

# log of the density of U = log S at u (vectorized; the limit at u = 0).
.prior_beta_share_log_h <- function(law, u){

  out <- rep(NA_real_, length(u))
  known <- !is.na(u)
  out[known & (u > 0 | u == -Inf)] <- -Inf
  one <- known & u == 0
  out[one] <- if(law$beta < 1) Inf else if(law$beta > 1) -Inf else log(law$alpha)
  inside <- known & u < 0 & u > -Inf
  out[inside] <- law$alpha * u[inside] - lbeta(law$alpha, law$beta) +
    if(law$beta == 1) 0 else (law$beta - 1) * log(-expm1(u[inside]))
  out
}

# P(U in the union of the disjoint intervals (lower, upper) of (-Inf, 0]) of
# one share in closed form: the lower tail P(S < e^u) up to u = log(1 / 2)
# (e^(alpha u) / (alpha B(alpha, beta)) once e^u is subnormal, where
# (1 - s)^(beta - 1) is 1 to within it), and otherwise the upper tail
# P(1 - S < -expm1(u)) of 1 - S ~ Beta(beta, alpha); with the bound 1e-13 of
# the tail it takes of the rounding of each difference of tails ('error').
.prior_beta_share_probability <- function(law, lower, upper){

  lower_tail <- function(u){
    ifelse(u == -Inf, 0, ifelse(exp(u) < .Machine$double.xmin,
      exp(law$alpha * u - log(law$alpha) - lbeta(law$alpha, law$beta)),
      stats::pbeta(exp(u), law$alpha, law$beta)))
  }
  upper_tail <- function(u){
    ifelse(u == -Inf, 1, stats::pbeta(-expm1(u), law$beta, law$alpha))
  }
  low_side <- upper <= log(.5)
  list(value = sum(ifelse(low_side, lower_tail(upper) - lower_tail(lower), upper_tail(lower) - upper_tail(upper))),
       error = 1e-13 * sum(ifelse(low_side, lower_tail(upper), upper_tail(lower))))
}

# ---- a positive point scale times the product --------------------------------

# Y = exp(a + b U), b > 0, of U = log P: a positive point scale t times
# sqrt(k P) (a = log(t) + log(k) / 2, b = 1 / 2; the logarithms are added) and
# its square (a and b doubled), the 'beta_product_power' leaf of an allocation
# product (R/prior-density-allocation.R), for a product of two shares and,
# with the closed-form law of .prior_beta_share_law(), for one share P = S.
# Its density on (0, e^a) is
#   f_Y(y) = h((log(y) - a) / b) / (b y),
# the kernel itself at the mapped value (no quadrature over a second
# variable; its accepted error is .prior_beta_product_kernel_error()). At 0,
# h(u) ~ C e^(a_min u) (-u)^(m - 1) (.prior_beta_product_zero()) gives
# f_Y(y) ~ C / b e^(-a a_min / b) y^(a_min / b - 1) ((a - log(y)) / b)^(m - 1):
# zero for a_min > b, infinite for a_min < b or a tie of the shares at
# a_min = b, and C e^(-a) / b otherwise. At e^a, h(u) ~ D (-u)^e with
# e = b_1 + b_2 - 1 (b - 1 for one share). Region probabilities integrate h
# over the mapped intervals (.prior_beta_product_probability()).
# 'top' is the upper end of the support computed in double arithmetic from
# the physical quantities (t sqrt(k), its square for the variance; exp(a) by
# default), within 'top_rounding' of the exact end
# (.prior_allocation_point_map()). The hull, the ordinate, the display density
# and the regions compare values with it before taking logarithms: exp(a) and
# the logarithm of a value next to it round independently (exp(log(2) / 2) is
# one unit in the last place below sqrt(2)), and values within a factor two
# below it take log(y / top) as log1p of the exact difference y - top over
# 'top'. Next to the end (.prior_beta_product_power_position()) a value
# within 'top_rounding' of it has no side of the end and no density; values
# clearly above it have density 0. Below it, the mapped argument u is known
# to within the rounding of the end and of its own evaluation
# (.prior_beta_product_power_argument_rounding()), and a value has a density
# only where h at the ends of that interval differs from h at u by at most
# the relative 1e-4 accepted for an exact value
# (.prior_beta_product_power_kernel()): a Beta(1, 0.3) share's density 10
# units in the last place below the end sqrt(0.37), computed from its double,
# was 1.1% off ((-u)^-0.7), and a Beta(1e14, 1) share's 4 units below the end
# 0.3 sqrt(1.5) 1.6% off (e^(1e14 u)). 'top_form' is the exact form of the end
# (.prior_exact_form(), NULL when not declared): where it certifies 'top' as
# the end itself, 'top_rounding' is 0, so the values next to it are on known
# sides, and the ordinate at 'top' is the limit from inside the support.
.prior_beta_product_power <- function(law, a, b, top = exp(a),
                                      top_rounding = 4 * .Machine$double.eps * top * (1 + abs(a)),
                                      top_form = NULL){

  if(!(.prior_beta_product_is(law) || .prior_beta_share_is(law)) ||
     !is.numeric(a) || length(a) != 1L || !is.finite(a) ||
     !is.numeric(b) || length(b) != 1L || !is.finite(b) || b <= 0 ||
     !is.numeric(top) || length(top) != 1L || is.na(top) || top < 0 ||
     !is.numeric(top_rounding) || length(top_rounding) != 1L || !is.finite(top_rounding) || top_rounding < 0){
    stop("A Beta-product power needs a Beta-product law, a finite 'a', a positive 'b', a nonnegative 'top' and a nonnegative finite 'top_rounding'.",
         call. = FALSE)
  }
  top_exact <- FALSE
  if(!is.null(top_form)){
    certified <- .prior_exact_form_value(top_form)
    top_exact <- identical(certified$status, "exact") && certified$value > 0
    if(top_exact){
      top <- certified$value
      top_rounding <- 0
    }
  }
  list(law = law, a = a, b = b, top = top, top_rounding = top_rounding, top_form = top_form,
       top_exact = top_exact)
}

# The kernel h of the leaf's law (one share or a product of two) and its
# exponent e at the end u = 0, h ~ (-u)^e there (e = sum(beta) - 1).
.prior_beta_power_log_h <- function(law, u){

  if(.prior_beta_share_is(law)) .prior_beta_share_log_h(law, u) else .prior_beta_product_log_h(law, u)
}

# The structural behavior of the density at the end of the support:
# "infinite", "regular" or "zero" by the limit of h at u = 0.
.prior_beta_product_power_end_behavior <- function(spec){

  log_h <- .prior_beta_power_log_h(spec$law, 0)
  if(log_h == Inf) "infinite" else if(log_h == -Inf) "zero" else "regular"
}

# The position of the values y against the upper end (vectorized,
# .prior_density_critical_position()): 1 clearly above it, -1 clearly below
# it, and 0 within its rounding 'top_rounding', where the side of the end is
# open.
.prior_beta_product_power_position <- function(spec, y){

  .prior_density_critical_position(y, spec$top, spec$top_rounding)
}

.prior_beta_product_power_hull <- function(spec){

  c(0, spec$top)
}

# log(y / e^a) at positive values y up to the upper end 'top': within a factor
# two of a normal 'top' it is log1p((y - top) / top) (y - top is exact there,
# so it is negative below 'top' and zero at it), below that log(y) - a.
.prior_beta_product_power_log_ratio <- function(spec, y){

  out <- log(y) - spec$a
  if(.prior_beta_product_power_near(spec)){
    near <- y >= spec$top / 2
    out[near] <- log1p((y[near] - spec$top) / spec$top)
  }
  out
}

# Whether log(y / top) is taken as log1p of the difference from a normal 'top'
# (at the values within a factor two below it).
.prior_beta_product_power_near <- function(spec){

  is.finite(spec$top) && spec$top >= .Machine$double.xmin
}

# The rounding Delta of the mapped arguments u = log(y / top) / b of values y
# inside the support (vectorized; 'ratio' their log ratios,
# .prior_beta_product_power_log_ratio()), against the u of the exact end: the
# end's relative rounding top_rounding / top, the quotient and log1p of the
# difference from 'top' (2 eps |ratio|), and away from 'top' the logarithms
# of y and of the end and the difference of a from log(top). b is a power of
# two (1 / 2, or 1 for the variance) and divides exactly.
.prior_beta_product_power_argument_rounding <- function(spec, y, ratio){

  eps <- .Machine$double.eps
  far <- y < spec$top / 2 | !.prior_beta_product_power_near(spec)
  (2 * eps * abs(ratio) + spec$top_rounding / spec$top + ifelse(
    far, 2 * eps * (abs(log(y)) + abs(log(spec$top))) + abs(spec$a - log(spec$top)), 0
  )) / spec$b
}

# The log kernel h at the mapped arguments u of values y inside the support
# and outside the end's rounding (vectorized), with 'resolved' FALSE where the
# rounding Delta of u (.prior_beta_product_power_argument_rounding()),
# carried through h, changes it by more than the relative tolerance of an
# exact value (.prior_linear_density_refinement_tolerance()), or where
# u + Delta reaches the end u = 0: h is evaluated at u and at u +- Delta
# (it is monotone there, or its mode varies by less than the ends). This is
# the rounding of the end that the density sees: next to a singular or
# vanishing end, h ~ (-u)^e moves by |e| Delta / |u|, and for concentrated
# shares, h ~ e^(alpha u), by alpha Delta also away from the end.
.prior_beta_product_power_kernel <- function(spec, y){

  ratio <- .prior_beta_product_power_log_ratio(spec, y)
  u <- ratio / spec$b
  delta <- .prior_beta_product_power_argument_rounding(spec, y, ratio)
  n <- length(y)
  values <- .prior_beta_power_log_h(spec$law, c(u, u - delta, u + delta))
  log_h <- values[seq_len(n)]
  change <- abs(expm1(matrix(values[-seq_len(n)], n) - log_h))
  tolerance <- .prior_linear_density_refinement_tolerance()$relative
  list(
    log_h    = log_h,
    resolved = is.finite(log_h) & u + delta < 0 & rowSums(!(change <= tolerance)) == 0
  )
}

.prior_beta_product_power_provenance <- function(spec){

  list(
    kind         = "beta_product_power",
    multiplier   = if(.prior_beta_share_is(spec$law)){
      list(kind = "beta_share", alpha = spec$law$alpha, beta = spec$law$beta, coordinate = "log")
    }else{
      .prior_beta_product_provenance(spec$law)
    },
    a            = spec$a,
    b            = spec$b,
    support      = .prior_beta_product_power_hull(spec),
    kernel_error = if(.prior_beta_share_is(spec$law)) 0 else .prior_beta_product_kernel_error()
  )
}

# The behavior of f_Y at 0 and its log value there (see above).
.prior_beta_product_power_zero <- function(spec){

  zero <- if(.prior_beta_share_is(spec$law)){
    # h(u) ~ e^(alpha u) / B(alpha, beta) as u -> -Inf
    list(exponent = spec$law$alpha, multiplicity = 1L, log_coefficient = -lbeta(spec$law$alpha, spec$law$beta))
  }else{
    .prior_beta_product_zero(spec$law)
  }
  exponent <- zero$exponent / spec$b
  behavior <- if(exponent > 1) "zero" else
    if(exponent < 1 || zero$multiplicity > 1L) "infinite" else "regular"
  list(
    behavior    = behavior,
    log_density = switch(
      behavior,
      "zero"     = -Inf,
      "infinite" = Inf,
      "regular"  = zero$log_coefficient - log(spec$b) - spec$a
    )
  )
}

# The refusal of an ordinate by the rounding of the upper end, with its
# numerical condition: within the end's rounding its side of the end is open
# ("unknown"); below that its density is regular but not resolved
# (.prior_beta_product_power_kernel()).
.prior_beta_product_power_end_refusal <- function(spec, value, provenance, open){

  reason <- if(open){
    paste0("The requested value is within the rounding of the upper end of the prior support ",
           "(t sqrt(k), or its square for the variance, in double arithmetic), which leaves its side of the end open")
  }else{
    paste0("The rounding of the upper end of the prior support (t sqrt(k), or its square for the variance, ",
           "in double arithmetic) and of the requested value's mapped argument changes its density by more than a relative 1e-4")
  }
  provenance$numerical_condition <- .prior_numerical_condition(
    "ordinate", "allocation product", "full precision", 1L, reason
  )
  .prior_density_ordinate_result(
    value = value, behavior = if(open) "unknown" else "regular", log_density = NA_real_, exact = FALSE,
    method = "scale_mixture", reason = paste0(reason, "."), provenance = provenance
  )
}

.prior_beta_product_power_ordinate <- function(spec, value){

  provenance <- .prior_beta_product_power_provenance(spec)
  result <- function(behavior, log_density, reason = NULL){
    .prior_density_ordinate_result(
      value = value, behavior = behavior, log_density = log_density, exact = TRUE,
      method = "scale_mixture", reason = reason, provenance = provenance
    )
  }
  outside <- "The requested value is outside the prior support."
  if(value < 0){
    return(result("zero", -Inf, outside))
  }
  if(value == 0){
    provenance$structural_regularity <- "beta_product_power_zero"
    zero <- .prior_beta_product_power_zero(spec)
    return(result(zero$behavior, zero$log_density))
  }
  position <- .prior_beta_product_power_position(spec, value)
  if(position > 0){
    return(result("zero", -Inf, outside))
  }
  if(position == 0 && isTRUE(spec$top_exact) && value == spec$top){
    # the certified end: the limit from inside the support, h at u = 0
    provenance$structural_regularity <- "beta_product_power_end_limit"
    log_h <- .prior_beta_power_log_h(spec$law, 0)
    return(switch(
      .prior_beta_product_power_end_behavior(spec),
      "infinite" = result("infinite", Inf),
      "zero"     = result("zero", -Inf),
      result("regular", log_h - log(spec$b) - log(value))
    ))
  }
  if(position == 0){
    return(.prior_beta_product_power_end_refusal(spec, value, provenance, open = TRUE))
  }
  if(!.prior_density_full_precision(value)){
    return(.prior_density_ordinate_imprecise(value, "The requested value", "scale_mixture", provenance))
  }
  kernel <- tryCatch(
    .prior_beta_product_power_kernel(spec, value),
    BayesTools_numerical_condition = function(condition) condition
  )
  if(inherits(kernel, "BayesTools_numerical_condition")){
    provenance$numerical_condition <- kernel
    return(.prior_density_ordinate_imprecise(value, kernel$reason, "scale_mixture", provenance))
  }
  if(!kernel$resolved){
    return(.prior_beta_product_power_end_refusal(spec, value, provenance, open = FALSE))
  }
  provenance$structural_regularity <- "beta_product_power_inside_support"
  result("regular", kernel$log_h - log(spec$b) - log(value))
}

# Bounds (log scale, 'lower' and 'upper') of the density
# f_Y(y) = h(u) / (b y), u = (log(y) - a) / b, of the leaf of one share over
# [lo, hi] (.prior_density_inverse_variation()). Its log kernel
# log h(u) = alpha u + (beta - 1) log(1 - e^u) - log B(alpha, beta) has the
# derivative alpha - (beta - 1) e^u / (1 - e^u): it increases for beta <= 1,
# and for beta > 1 it has one maximum, at e^u = alpha / (alpha + beta - 1),
# with the value alpha log(alpha) + (beta - 1) log(beta - 1) -
# (alpha + beta - 1) log(alpha + beta - 1) - log B(alpha, beta). So h over
# the interval of u (the mapped ends, widened by their rounding,
# .prior_beta_product_power_argument_rounding()) lies between its smaller
# value at the ends and the larger one, or the maximum where the mode
# (within its rounding) meets the interval; 1 / (b y) lies between its
# values at hi and lo. Each logarithm has a margin of 4 eps times the sum of
# the magnitudes of its terms. Nothing (-Inf) below 0 or clearly above the
# end; NULL where the interval meets 0 or the end's rounding
# (.prior_beta_product_power_position()), where the widened interval reaches
# u = 0, and for a product of two shares, whose kernel has no closed form.
.prior_beta_product_power_interval_bound <- function(spec, lo, hi){

  eps <- .Machine$double.eps
  if(hi < 0 || (lo > 0 && .prior_beta_product_power_position(spec, lo) > 0)){
    return(list(lower = -Inf, upper = -Inf))
  }
  if(!.prior_beta_share_is(spec$law) || lo <= 0 || .prior_beta_product_power_position(spec, hi) >= 0){
    return(NULL)
  }
  y <- c(lo, hi)
  ratio <- .prior_beta_product_power_log_ratio(spec, y)
  delta <- .prior_beta_product_power_argument_rounding(spec, y, ratio)
  u <- c(ratio[1L] / spec$b - delta[1L], ratio[2L] / spec$b + delta[2L])
  if(!all(is.finite(u)) || u[2L] >= 0){
    return(NULL)
  }
  alpha <- spec$law$alpha
  beta <- spec$law$beta
  normalizer <- lbeta(alpha, beta)
  log_h <- .prior_beta_share_log_h(spec$law, u)
  margin <- 4 * eps * (abs(alpha * u) + abs((beta - 1) * log(-expm1(u))) + abs(normalizer))
  lower <- min(log_h - margin)
  upper <- max(log_h + margin)
  if(beta > 1){
    mode <- log(alpha / (alpha + beta - 1))
    reach <- 4 * eps * (1 + abs(mode))
    if(mode + reach >= u[1L] && mode - reach <= u[2L]){
      terms <- c(alpha * log(alpha), (beta - 1) * log(beta - 1), -(alpha + beta - 1) * log(alpha + beta - 1),
                 -normalizer)
      upper <- max(upper, sum(terms) + 4 * eps * sum(abs(terms)))
    }
  }
  jacobian <- log(spec$b) + log(y)
  jacobian_margin <- 4 * eps * (abs(log(spec$b)) + abs(log(y)))
  list(lower = lower - max(jacobian + jacobian_margin), upper = upper - min(jacobian - jacobian_margin))
}

# The continuous density of Y at the values 'x' for display (vectorized): the
# kernel where the ordinate has a value, NA where it is refused (the
# full-precision rule, the end's rounding and the rounding of the mapped
# argument, .prior_beta_product_power_kernel()), 0 above the double end, the
# ordinate's limit at 0, and at the double end itself the limit of h at
# u = 0 (a display value; its ordinate is refused).
.prior_beta_product_power_density <- function(spec, x){

  out <- rep(0, length(x))
  out[is.na(x)] <- NA_real_
  interior <- !is.na(x) & x > 0 & x < spec$top
  out[which(interior)] <- NA_real_
  inside <- which(interior & .prior_density_full_precision(x) & .prior_beta_product_power_position(spec, x) < 0)
  if(length(inside) > 0L){
    kernel <- tryCatch(.prior_beta_product_power_kernel(spec, x[inside]),
                       BayesTools_numerical_condition = function(condition) NULL)
    if(is.null(kernel)){
      parts <- lapply(x[inside], function(value){
        tryCatch(.prior_beta_product_power_kernel(spec, value),
                 BayesTools_numerical_condition = function(condition) list(log_h = NA_real_, resolved = FALSE))
      })
      kernel <- list(log_h = vapply(parts, `[[`, numeric(1), "log_h"),
                     resolved = vapply(parts, `[[`, logical(1), "resolved"))
    }
    resolved <- which(kernel$resolved)
    out[inside[resolved]] <- exp(kernel$log_h[resolved] - log(spec$b) - log(x[inside[resolved]]))
  }
  out[which(!is.na(x) & x == 0)] <- .prior_density_ordinate_height_value(.prior_beta_product_power_ordinate(spec, 0))
  out[which(!is.na(x) & x == spec$top & spec$top > 0)] <- exp(.prior_beta_power_log_h(spec$law, 0) - log(spec$b) -
                                                                log(spec$top))
  out
}

# Region probability of Y: the intervals mapped to U and integrated there. An
# endpoint within the rounding of the upper end leaves its side of the end
# open and is refused with a numerical condition, as are distinct endpoints
# inside the support that the map sends to one value (0.125 and
# 0.12500000000000003 of a variance uniform on [0, 1] both map to
# -2.0794415416798357; the interval was dropped and the probability reported
# as 0 with error 0). The error of the probability adds the rounding of the
# mapped endpoints (.prior_beta_product_power_endpoint_error()) to that of the
# tails or the quadrature, and a probability whose error exceeds the relative
# 1e-4 of an accepted value has none (a narrow region next to the end, or one
# a few units in the last place wide, whose difference of tails was 2.8 times
# its probability with an error of 0). A positive probability below
# .Machine$double.xmin / 1e-4, or one computed as zero, is not carried to the
# tolerance by double precision and is refused with a numerical condition.
.prior_beta_product_power_region <- function(spec, region, n_grid){

  if(nrow(region$intervals) == 0L){
    return(.prior_region_result(0))
  }
  if(.prior_region_whole(region)){
    return(.prior_region_result(1))
  }
  ends <- as.vector(region$intervals)
  open <- which(is.finite(ends) & .prior_beta_product_power_position(spec, ends) == 0)
  if(length(open) > 0L){
    .prior_numerical_signal("region", "allocation product", "full precision", open, paste0(
      "A region endpoint is within the rounding of the upper end of the prior support ",
      "(t sqrt(k), or its square for the variance, in double arithmetic), which leaves its side of the end open"
    ), error = TRUE)
  }
  outside <- .prior_region_hull_probability(region, .prior_beta_product_power_hull(spec))
  if(!is.null(outside)){
    return(.prior_region_result(outside))
  }
  to_u <- function(y){
    u <- rep(-Inf, length(y))
    u[y >= spec$top] <- 0
    interior <- y > 0 & y < spec$top
    u[interior] <- pmin(0, .prior_beta_product_power_log_ratio(spec, y[interior]) / spec$b)
    u
  }
  lower <- to_u(region$intervals[, 1L])
  upper <- to_u(region$intervals[, 2L])
  clipped <- cbind(pmax(region$intervals[, 1L], 0), pmin(region$intervals[, 2L], spec$top))
  inside <- clipped[, 1L] < clipped[, 2L]
  .prior_region_check_inverse_intervals(clipped[inside, , drop = FALSE], cbind(lower, upper)[inside, , drop = FALSE])
  keep <- lower < upper
  endpoint_error <- .prior_beta_product_power_endpoint_error(spec, as.vector(region$intervals[keep, , drop = FALSE]))
  if(.prior_beta_share_is(spec$law)){
    probability <- .prior_beta_share_probability(spec$law, lower[keep], upper[keep])
    result <- .prior_region_result(probability$value)
    result$absolute_error <- probability$error + endpoint_error
  }else{
    integral <- .prior_beta_product_probability(spec$law, lower[keep], upper[keep], n_grid)
    result <- .prior_region_result(integral$value, integral$integration)
    result$absolute_error <- result$absolute_error + endpoint_error
  }
  tolerance <- .prior_linear_density_refinement_tolerance()$relative
  if(isTRUE(result$converged) && !(result$probability >= .Machine$double.xmin / tolerance)){
    # the region overlaps the support with positive length (a region outside
    # it returned an exact 0 above), so its probability is positive; below
    # .Machine$double.xmin / 1e-4 the rounding of the subnormal tails and of
    # their difference can exceed 1e-4 of it (a variance S, S ~ Beta(2, 1), on
    # (0, 1e-161), of probability 1e-322, was 1.2% low with an error of 0, and
    # on (0, 1.9e-162) zero)
    .prior_numerical_signal("region", "allocation product", "full precision", 1L, paste0(
      "The probability is below the resolution of double precision (below .Machine$double.xmin / ",
      format(tolerance), ", the rounding of subnormal numbers can exceed its relative tolerance ", format(tolerance), ")"
    ), error = TRUE)
  }
  if(isTRUE(result$converged) && result$absolute_error > tolerance * result$probability){
    # the observed metric, as for a rejected quadrature
    result$messages <- paste0("relative error estimate ",
                              format(signif(result$absolute_error / result$probability, 3)))
    result$probability <- NA_real_
    result$converged <- FALSE
  }
  result
}

# A bound of the change of a region probability of Y by the rounding of its
# mapped endpoints u = log(y / top) / b, at the finite endpoints y inside
# (0, top) (vectorized over y): the rounding Delta of u
# (.prior_beta_product_power_argument_rounding(), as for an ordinate) times
# twice the largest h at u and u +- Delta (h is monotone there, or its mode
# lies within and exceeds them by less than that factor); infinite where the
# kernel has no value.
.prior_beta_product_power_endpoint_error <- function(spec, y){

  y <- y[is.finite(y) & y > 0 & y < spec$top]
  if(length(y) == 0L){
    return(0)
  }
  ratio <- .prior_beta_product_power_log_ratio(spec, y)
  delta <- .prior_beta_product_power_argument_rounding(spec, y, ratio)
  u <- ratio / spec$b
  height <- tryCatch(pmax(
    exp(.prior_beta_power_log_h(spec$law, u - delta)),
    exp(.prior_beta_power_log_h(spec$law, u)),
    exp(.prior_beta_power_log_h(spec$law, pmin(u + delta, 0)))
  ), BayesTools_numerical_condition = function(condition) Inf)
  sum(2 * height * delta)
}

# P(U in the union of the disjoint intervals (lower, upper) of (-Inf, 0]) by the
# conditional-normal quadrature of h over w = (-u)^c, c = min(b_1 + b_2, 1):
# u = -w^(1 / c) removes the singularity (-u)^(b_1 + b_2 - 1) of h at u = 0
# (h(-w^(1 / c)) w^(1 / c - 1) / c is finite and positive at w = 0). A
# region with an interval reaching u = -Inf beyond the median of U is one
# minus the probability of its complement in (-Inf, 0], whose intervals are
# finite (a complement whose density underflows at every node, next to u = 0
# for concentrated shares, is zero within the Chernoff bound of P(U > its
# lower end), .prior_beta_product_log_upper_tail_bound(), which is its error).
# Otherwise that interval ends at a cut u_cut: upper - 60 / a_min,
# beyond which h decays as e^(a_min u) (the kernel resolves no distance of the
# order of 1e15 in double precision), or lower where that point lies in the
# bulk of concentrated shares (for Dirichlet(200, 200) shares it is 0.3 below
# the interval's end, with a tail bound of 4e-4 at the median): the quantile
# of U at 1e-12 of the interval's probability under the gamma approximation
# of .prior_beta_product_quantile() (a placement only). The omitted
# P(U < u_cut) (.prior_beta_product_log_lower_tail_bound(), evaluated at the
# cut) is added to the error estimate, as is the kernel's accepted error. The
# pieces are split at the interval ends and at the quantiles of U.
.prior_beta_product_probability <- function(law, lower, upper, n_grid){

  tail <- lower == -Inf
  if(any(tail) && max(upper[tail]) >= .prior_beta_product_quantile(law, .5)){
    order <- order(lower)
    complement <- list(lower = upper[order], upper = c(lower[order][-1L], 0))
    finite <- complement$lower < complement$upper
    if(!any(finite)){
      return(list(value = 1, integration = NULL))
    }
    integral <- .prior_beta_product_probability(law, complement$lower[finite], complement$upper[finite], n_grid)
    tolerance <- .prior_linear_density_refinement_tolerance()$relative
    if(is.na(integral$value) && identical(integral$integration$message, .prior_beta_product_zero_region())){
      # the complement's density underflows at every node (next to u = 0 for
      # concentrated shares, h ~ (-u)^(b_1 + b_2 - 1)): its probability is at
      # most the Chernoff bound of P(U > its lower end)
      bound <- exp(.prior_beta_product_log_upper_tail_bound(law, min(complement$lower[finite])))
      if(bound <= tolerance * (1 - bound)){
        integral$value <- 0
        integral$integration$absolute_error <- bound
        integral$integration$converged <- TRUE
        integral$integration$message <- "OK"
        integral$integration$omitted_error <- bound
      }
    }
    if(!is.na(integral$value)){
      integral$value <- 1 - integral$value
      integral$integration$complement <- TRUE
      if(integral$integration$absolute_error > tolerance * integral$value){
        integral$value <- NA_real_
        integral$integration$converged <- FALSE
      }
    }
    return(integral)
  }
  power <- min(sum(law$beta), 1)
  to_w <- function(u) (-u)^power
  if(any(tail)){
    gamma <- .prior_beta_product_gamma_approximation(law)
    log_probability <- stats::pgamma(-upper[tail], shape = gamma$shape, rate = gamma$rate,
                                     lower.tail = FALSE, log.p = TRUE)
    deep <- -stats::qgamma(log_probability + log(1e-12), shape = gamma$shape, rate = gamma$rate,
                           lower.tail = FALSE, log.p = TRUE)
    lower[tail] <- pmin(upper[tail] - 60 / min(law$alpha), ifelse(is.finite(deep), deep, Inf))
  }
  omitted <- sum(exp(.prior_beta_product_log_lower_tail_bound(law, lower[tail])))
  w_lower <- to_w(upper)
  w_upper <- to_w(lower)
  # distinct endpoints that the transform sends to one w (u = -2.5091953381045289
  # and -2.5091953381045284 of two Beta(1, 0.3) shares, (-u)^0.6 equal) are
  # refused as a collapsed inversion, not integrated to a zero
  .prior_region_check_inverse_intervals(cbind(lower, upper), cbind(w_lower, w_upper))
  inside <- function(w){
    out <- rep(FALSE, length(w))
    for(i in seq_along(w_lower)){
      out <- out | (w > w_lower[i] & w < w_upper[i])
    }
    out
  }
  log_integrand <- function(w){
    out <- rep(-Inf, length(w))
    selected <- which(inside(w))
    if(length(selected) > 0L){
      out[selected] <- .prior_beta_product_log_h(law, -w[selected]^(1 / power)) - log(power) +
        (1 / power - 1) * log(w[selected])
    }
    out
  }
  quantiles <- to_w(.prior_beta_product_quantile(law, c(1e-6, 1e-3, .02, .25, .5, .75, .98, 1 - 1e-3)))
  points <- sort(unique(c(w_lower, w_upper, quantiles[inside(quantiles)])))
  .prior_conditional_normal_quadrature(
    function(w) exp(log_integrand(w)), points, n_grid,
    zero_message = .prior_beta_product_zero_region(),
    kind = "scale_mixture",
    log_integrand = log_integrand,
    kernel_error = .prior_beta_product_kernel_error(),
    omitted_error = omitted
  )
}
