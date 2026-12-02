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
# numerical condition. The accepted step difference bounds the error of the
# coarser step, so it bounds the error of the returned value; the
# scale-product quadratures add it to their error estimates. The R2 kernel of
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
# shares for chains of matching pairs).
.prior_beta_product_reduce <- function(shares){

  repeat{
    n <- length(shares)
    if(n < 2L){
      return(shares)
    }
    pair <- NULL
    for(i in seq_len(n)){
      for(j in seq_len(n)){
        if(i != j && shares[[j]]$alpha == shares[[i]]$alpha + shares[[i]]$beta){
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

# Accepted error of the log density h (the step-halving difference of the
# double-exponential quadrature, and the relative tolerance of its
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

  mean <- sum(digamma(law$alpha + law$beta) - digamma(law$alpha))
  variance <- sum(trigamma(law$alpha) - trigamma(law$alpha + law$beta))
  -stats::qgamma(probabilities, shape = mean^2 / variance, rate = mean / variance,
                 lower.tail = FALSE)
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

# log E[T^(-s)] of an untruncated gamma scale prior (shape > s); NA otherwise.
.prior_beta_product_factor_log_inverse_moment <- function(prior, s){

  if(!identical(prior$distribution, "gamma") || !isTRUE(prior$truncation$lower == 0) ||
     !isTRUE(prior$truncation$upper == Inf) || prior$parameters$shape <= s){
    return(NA_real_)
  }
  s * log(prior$parameters$rate) + lgamma(prior$parameters$shape - s) - lgamma(prior$parameters$shape)
}

# The power of the density of X = scale * T * sqrt(k P) at 0 (T the scale
# prior 'factor', P the product of the law): for independent positive factors
# whose densities behave as t^(d - 1) and v^(2 a_min - 1) log(1 / v)^(m - 1)
# at 0, f(x) ~ C x^(r - 1) log(1 / x)^(j - 1) with r = min(d, 2 a_min) and j
# the multiplicity of r among (d, 2 a_min with multiplicity m) (the poles of
# the Mellin transforms add). With j = 1, C = c_T E[M^(-d)] when d = r (c_T the
# coefficient of the scale prior) and c_M E[T^(-r)] when 2 a_min = r (c_M =
# 2 C_P k^(-a_min), C_P of .prior_beta_product_zero(); E[T^(-r)] is closed
# form for an untruncated gamma prior and NA otherwise), times scale^(-r).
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

.prior_beta_product_provenance <- function(law){

  list(kind = "beta_product", alpha = law$alpha, beta = law$beta, coordinate = "log")
}
