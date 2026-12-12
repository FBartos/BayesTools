# Conditional on the open set, the relative allocation within it is
# independent of the total mass of the open set. Mix the products within
# states, never the marginal laws of the total and share separately.
.bt_R2_part_law <- function(priors, key, conditional){

  record <- .bt_R2_budget_records(priors)[[key$total]]
  term <- .bt_R2_share_units(record)[[key$term]]
  core <- record$core
  if(key$top == 0) return(prior("spike", list(0)))
  if(is.null(core)){
    shapes <- function(prior) c(prior$parameters[["alpha"]], prior$parameters[["beta"]])
    factors <- list(shapes(priors[[key$total]]))
    if(record$n_units > 1L){
      alpha <- priors[[record$allocation_name]]$parameters[["alpha"]]
      if(length(term$units) < length(alpha)){
        factors <- c(factors, list(c(sum(alpha[term$units]), sum(alpha[-term$units]))))
      }
    }
    if(!is.null(key$share) && !is.prior.point(priors[[key$share]])){
      split <- shapes(priors[[key$share]])
      factors <- c(factors, list(if(key$part == "fixed") split else rev(split)))
    }
    if(!is.null(key$child)){
      alpha <- priors[[key$child]]$parameters[["alpha"]]
      factors <- c(factors, list(c(alpha[[key$index]], sum(alpha[-key$index]))))
    }
    return(.bt_R2_part_component(record, factors, scale = key$top))
  }

  if(!is.null(core$split)){
    core <- .bt_R2_split_flat_core(core)
    term$key <- core$unit_term[term$units[[1L]]]
  }
  states <- .bt_R2_core_term_states(core, term$key)
  open <- states$open
  alpha <- .bt_R2_core_term_alpha(core, term$key)
  active <- alpha + open$A
  shapes <- .bt_R2_core_state_shapes(core, active)
  remove <- .bt_R2_removes(core)
  if(remove){
    A <- sum(core$unit_alpha)
    if(A - min(core$unit_alpha) == A){
      .bt_R2_unavailable("The allocation concentrations cannot distinguish the open terms. Use less disparate shapes.",
                         class = "BayesTools_R2_density_unavailable")
    }
    full <- A - active < min(core$unit_alpha) / 2
  }
  components <- lapply(seq_along(open$prob), function(i){
    factors <- list()
    total <- NULL
    if(remove && !full[[i]]){
      if(core$a == A){
        factors <- list(c(active[[i]], core$b))
      }else{
        total <- .bt_R2_total_state(core$a, core$b, active[[i]], A)
      }
    }else{
      factors <- list(c(shapes$a[[i]], shapes$b[[i]]))
    }
    if(open$A[[i]] > 0){
      factors <- c(factors, list(c(alpha, open$A[[i]]) * shapes$rescale[[i]]))
    }
    if(!is.null(key$share) && !is.prior.point(priors[[key$share]])){
      split <- unname(unlist(priors[[key$share]]$parameters[c("alpha", "beta")]))
      factors <- c(factors, list(if(key$part == "fixed") split else rev(split)))
    }
    if(!is.null(key$child)){
      alpha <- priors[[key$child]]$parameters[["alpha"]]
      factors <- c(factors, list(c(alpha[[key$index]], sum(alpha[-key$index]))))
    }
    .bt_R2_part_component(record, factors, total = total, scale = key$top)
  })
  mass <- open$prob
  spike <- !conditional && states$closed > 0
  if(spike){
    components <- c(list(prior("spike", list(0))), components)
    mass <- c(states$closed, mass)
  }
  if(!length(mass) || sum(mass) == 0){
    .bt_R2_unavailable("The requested term has no open configuration in this budget.")
  }
  .bt_R2_mixture(components, mass, c(if(spike) TRUE, rep(FALSE, length(open$prob))))
}

# A continuous component is a scaled product of independent Beta variables,
# optionally times a realized total for a partially open budget. Store the
# component on the existing R2 state route so regions and points use the
# same law and plots can defer construction of the display grid.
.bt_R2_part_component <- function(record, factors, total = NULL, scale = 1){

  if(!length(factors)){
    if(scale == 1) return(.bt_R2_total_state_prior(record, total))
    # A point split of the sole open term rescales the realized total.
    state <- list(a = total$a, b = total$b,
                  product = list(a = numeric(), b = numeric(), total = total, scale = scale))
    out <- .bt_R2_total_state_prior(record, state)
    out$truncation$upper <- scale
    return(out)
  }
  reduced <- .prior_beta_product_reduce(lapply(factors, function(ab){
    list(alpha = ab[[1L]], beta = ab[[2L]], scale = 1)
  }))
  a <- vapply(reduced, `[[`, numeric(1), "alpha")
  b <- vapply(reduced, `[[`, numeric(1), "beta")
  if(is.null(total) && length(a) == 1L && scale == 1){
    return(prior("beta", list(a[[1L]], b[[1L]])))
  }
  # The first Beta is a stochastic upper bound for quantile bracketing.
  state <- list(a = a[[1L]], b = b[[1L]], product = list(a = a, b = b, total = total, scale = scale))
  out <- .bt_R2_total_state_prior(record, state)
  out$truncation$upper <- scale
  out
}

# Write the product as scale * exp(-W). Convolution at w > 0 splits w
# into wu and w(1-u). A negative log Beta(a,b) has density proportional
# to w^(b-1) near zero. Gauss-Jacobi absorbs these endpoint powers, with
# one extra power at the right endpoint for the cumulative probability.
.bt_R2_part_integral <- function(product, w, density, n){

  a <- product$a
  b <- product$b
  total <- product$total
  integrate_factor <- function(w, j){
    if(j > length(a)){
      t <- exp(-w)
      if(density) return(exp(.bt_R2_total_state_log_pdf(total, t) - w))
      return(.bt_R2_total_state_cdf(total, t, lower.tail = FALSE))
    }
    if(j == length(a) && is.null(total)){
      if(!density) return(stats::pbeta(-expm1(-w), b[j], a[j]))
      return(exp(-a[j] * w + (b[j] - 1) * log(-expm1(-w)) - lbeta(a[j], b[j])))
    }
    right <- sum(b[seq_along(b) > j], total$b) + !density
    rule <- .prior_ordered_beta_rule(n, b[j], right)
    u <- rule$u
    left <- as.vector(outer(u, w))
    rest <- as.vector(outer(1 - u, w))
    log_weight <- log(rule$w) + lbeta(b[j], right) - lbeta(a[j], b[j]) -
      (b[j] - 1) * log(u) - (right - 1) * log1p(-u)
    log_kernel <- -a[j] * left + (b[j] - 1) * log(-expm1(-left))
    inner <- integrate_factor(rest, j + 1L)
    w * colSums(matrix(exp(log_kernel + log_weight) * inner, nrow = n))
  }
  integrate_factor(w, 1L)
}

.bt_R2_part_probability <- function(product, x, density = FALSE){

  w <- log(product$scale / x)
  previous <- NULL
  for(n in c(12L, 24L, 48L, 96L)){
    value <- .bt_R2_part_integral(product, w, density, n)
    if(is.finite(value) && value > 0 && (density || value <= 1) &&
       !is.null(previous) && isTRUE(abs(value - previous) <= 1e-7 * if(density) value else min(value, 1 - value))){
      return(if(density) log(value) - log(x) else value)
    }
    previous <- value
  }
  .bt_R2_unavailable(paste0("The prior of the allocated R-squared could not be resolved at ", format(x),
    ". Use a less extreme threshold or check the allocation shapes."), class = "BayesTools_R2_density_unavailable")
}

# At zero, a unique factor with shape 1 contributes its density there
# times the inverse moments of its peers. Ties at 1 give a log singularity.
.bt_R2_part_boundary <- function(product, upper){

  a <- product$a
  b <- product$b
  t <- product$total
  if(upper){
    power <- sum(b, t$b)
    if(power != 1) return(if(power < 1) Inf else -Inf)
    value <- sum(lgamma(b) - lbeta(a, b))
    if(!is.null(t)){
      value <- value + lgamma(t$b) - lbeta(t$a, t$b) +
        lbeta(t$open + t$b, t$A - t$open) - lbeta(t$open, t$A - t$open)
    }
  }else{
    shapes <- c(a, t$a, t$open)
    if(min(shapes) > 1) return(-Inf)
    if(min(shapes) < 1 || sum(shapes == 1) > 1L) return(Inf)
    value <- sum(log(b[a == 1])) + sum(log1p(b[a > 1] / (a[a > 1] - 1)))
    if(!is.null(t)){
      value <- value + if(min(t$a, t$open) == 1) .bt_R2_total_state_log_pdf(t, 0) else
        log1p(t$b / (t$a - 1) * (t$A - 1) / (t$open - 1))
    }
  }
  value - log(product$scale)
}

.bt_R2_part_log_pdf <- function(product, x){

  if(!length(product$a)){
    return(.bt_R2_total_state_log_pdf(product$total, x / product$scale) - log(product$scale))
  }
  out <- rep(NA_real_, length(x))
  out[!is.na(x) & (x < 0 | x > product$scale)] <- -Inf
  if(any(x == 0, na.rm = TRUE)) out[which(x == 0)] <- .bt_R2_part_boundary(product, FALSE)
  if(any(x == product$scale, na.rm = TRUE)) out[which(x == product$scale)] <- .bt_R2_part_boundary(product, TRUE)
  inner <- which(x > 0 & x < product$scale)
  out[inner] <- vapply(x[inner], function(y) .bt_R2_part_probability(product, y, TRUE), numeric(1))
  out
}

.bt_R2_part_cdf <- function(product, x, lower.tail){

  if(!length(product$a)){
    return(.bt_R2_total_state_cdf(product$total, x / product$scale, lower.tail))
  }
  out <- rep(NA_real_, length(x))
  out[which(x <= 0)] <- if(lower.tail) 0 else 1
  out[which(x >= product$scale)] <- if(lower.tail) 1 else 0
  inner <- which(x > 0 & x < product$scale)
  upper <- vapply(x[inner], function(y) .bt_R2_part_probability(product, y), numeric(1))
  out[inner] <- if(lower.tail) 1 - upper else upper
  out
}
