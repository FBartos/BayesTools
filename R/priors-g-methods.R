# Marginal law of one projection conditional on g: Normal(0, scale^2 * g).
# Point and inverse gamma mixing have ordinary scalar laws. For hyper-g,
# n*g is Beta-prime and the normal kernel of prior_R2() applies exactly.
.bt_g_marginal <- function(block, scale){

  g <- block$g
  if(!any(block$gated)){
    if(is.prior.point(g)){
      return(prior("normal", list(0, scale * sqrt(g$parameters$location))))
    }
    if(identical(g$distribution, "invgamma") && .is_prior_default_range(g)){
      return(prior("t", list(0, scale * sqrt(g$parameters$scale / g$parameters$shape), 2 * g$parameters$shape)))
    }
  }
  structure(list(distribution = "g_normal", parameters = list(scale = scale),
                 g = g, gated = any(block$gated), prior_weights = 1,
                 truncation = list(lower = -Inf, upper = Inf)),
            class = c("prior", "prior.simple"))
}

.bt_g_hyper_spec <- function(prior){
  .bt_R2_functional_spec("normal", 1, prior$g$parameters$a / 2 - 1,
                         scale = prior$parameters$scale / sqrt(prior$g$parameters$n))
}

.bt_g_mixture_stop <- function(){
  .bt_g_unavailable("The normal mixture over 'g' could not be evaluated at this scale. Check the prior on 'g' and the predictor units.")
}

.bt_g_mixture <- function(prior, x, density = TRUE, lower.tail = TRUE, log = FALSE){

  if(prior$gated) .bt_g_gate_stop("The coefficient prior density")
  g <- prior$g
  if(identical(g$distribution, "hyper_g")){
    spec <- .bt_g_hyper_spec(prior)
    if(density){
      return(if(log) .bt_R2_functional_log_pdf(spec, x) else .bt_R2_functional_pdf(spec, x))
    }
    out <- .bt_R2_functional_cdf(spec, x, lower.tail)
    return(if(log) log(out) else out)
  }
  scale <- prior$parameters$scale
  # Integrate over probability, so that bounded or tightly concentrated
  # mixing priors are represented over the entire interval. Split at the
  # median, or earlier at a mode close to the singular lower endpoint.
  # A split next to 1 could leave a panel too narrow to integrate.
  one <- function(value){
    if(is.na(value)) return(value)
    if(is.infinite(value)) return(if(density) 0 else as.numeric((value > 0) == lower.tail))
    if(value == 0){
      if(!density) return(0.5)
      if(g$truncation$lower == 0){
        shape <- switch(g$distribution, gamma = g$parameters$shape, beta = g$parameters$alpha)
        if(length(shape) && shape <= 0.5) return(Inf)
      }
    }
    f <- function(p){
      sd <- scale * sqrt(quant(g, p))
      if(density) stats::dnorm(value, 0, sd) else stats::pnorm(value, 0, sd, lower.tail = lower.tail)
    }
    cut <- min(.5, cdf(g, (value / scale)^2))
    piece <- function(lo, hi){
      if(lo == hi) return(0)
      fit <- tryCatch(stats::integrate(f, lo, hi, rel.tol = 1e-8, abs.tol = 0, subdivisions = 400L),
                      error = function(e) .bt_g_mixture_stop())
      fit$value
    }
    piece(0, cut) + piece(cut, 1)
  }
  out <- vapply(x, one, numeric(1), USE.NAMES = FALSE)
  if(log) log(out) else out
}

.bt_g_mixture_quantile <- function(prior, p){

  if(prior$gated) .bt_g_gate_stop("The coefficient prior density")
  if(identical(prior$g$distribution, "hyper_g")){
    return(.bt_R2_functional_quantile(.bt_g_hyper_spec(prior), p))
  }
  unit <- prior$parameters$scale * sqrt(quant(prior$g, 0.5))
  vapply(p, function(prob){
    if(is.na(prob)) return(prob)
    if(prob %in% c(0, 0.5, 1)) return(stats::qnorm(prob))
    target <- min(prob, 1 - prob)
    tail <- function(z) .bt_g_mixture(prior, unit * z, density = FALSE, lower.tail = FALSE) - target
    root <- tryCatch(stats::uniroot(tail, c(0, 1), extendInt = "downX", tol = 1e-10)$root,
                     error = function(e) .bt_g_mixture_stop())
    sign(prob - 0.5) * unit * root
  }, numeric(1), USE.NAMES = FALSE)
}

.bt_g_density <- function(prior, x, log){

  if(prior$distribution == "g_normal") return(.bt_g_mixture(prior, x, log = log))
  n <- prior$parameters$n
  b <- prior$parameters$a / 2 - 1
  value <- log(n) + log(b) - (b + 1) * log1p(n * pmax(0, x))
  value[!is.na(x) & x < 0] <- -Inf
  if(log) value else exp(value)
}

.bt_g_probability <- function(prior, q, lower.tail, log.p){

  if(prior$distribution == "g_normal") return(.bt_g_mixture(prior, q, FALSE, lower.tail, log.p))
  log_tail <- -(prior$parameters$a / 2 - 1) * log1p(prior$parameters$n * pmax(q, 0))
  if(!lower.tail) return(if(log.p) log_tail else exp(log_tail))
  value <- -expm1(log_tail)
  if(log.p) log(value) else value
}

.bt_g_quantile <- function(prior, p, lower.tail = TRUE, log.p = FALSE){

  if(prior$distribution == "g_normal"){
    q <- .bt_g_mixture_quantile(prior, if(log.p) exp(p) else p)
    return(if(lower.tail) q else -q)
  }
  log_tail <- if(lower.tail) log1p(-if(log.p) exp(p) else p) else if(log.p) p else log(p)
  expm1(-log_tail / (prior$parameters$a / 2 - 1)) / prior$parameters$n
}

.bt_g_moment <- function(prior, variance){

  if(prior$distribution == "hyper_g"){
    b <- prior$parameters$a / 2 - 1
    n <- prior$parameters$n
    if(variance) return(if(b > 2) b / ((b - 1)^2 * (b - 2) * n^2) else NaN)
    return(if(b > 1) 1 / ((b - 1) * n) else NaN)
  }
  if(prior$gated) .bt_g_gate_stop("The coefficient prior moment")
  if(variance) return(prior$parameters$scale^2 * mean(prior$g))
  # A symmetric normal mixture has mean zero iff E[sqrt(g)] is finite.
  g <- prior$g
  if(is.infinite(g$truncation$upper)){
    shape <- switch(g$distribution, hyper_g = g$parameters$a / 2 - 1, invgamma = g$parameters$shape,
                    t = g$parameters$df, invmoment = g$parameters$df)
    if(length(shape) && shape <= 0.5) return(NaN)
  }
  0
}

# A projection keeps the covariance of the joint normal and the common
# formula multiplier. The fitted index survives a caller renaming a term.
.bt_g_linear_plan <- function(prior_list, weights, source_transforms){

  active <- intersect(names(weights)[weights != 0], names(prior_list))
  groups <- vapply(prior_list[active], function(p){
    block <- attr(p, "g_term", exact = TRUE)
    if(is.null(block)) NA_character_ else block$owner
  }, character(1))
  terms <- names(groups)[!is.na(groups)]
  if(!length(terms)) return(NULL)
  scales <- vapply(prior_list[active], function(p){
    block <- attr(p, "g_owner", exact = TRUE)
    if(is.null(block)) NA_character_ else block$owner
  }, character(1))
  for(members in split(terms, groups[terms])){
    name <- members[[1L]]
    block <- attr(prior_list[[name]], "g_term", exact = TRUE)
    if(any(block$gated)) .bt_g_gate_stop("The coefficient prior density")
    if(block$owner %in% scales || any(!is.na(source_transforms[members]))){
      .bt_g_unavailable("The prior density of a transformation combining a shared g coefficient with its scale is unavailable. Use joint prior draws.")
    }
    if(length(members) == 1L) next
    m <- lapply(prior_list[members], attr, which = "multiply_by", exact = TRUE)
    if(length(unique(m)) > 1L){
      .bt_g_unavailable("The prior density of a shared g projection with different multipliers is unavailable. Use joint prior draws.")
    }
    index <- vapply(prior_list[members], attr, integer(1), which = "g_index", exact = TRUE)
    if(anyDuplicated(index) || !all(vapply(prior_list[members], function(p){
      identical(attr(p, "g_term", exact = TRUE), block)
    }, logical(1)))){
      .bt_g_unavailable("The shared g terms must refer to distinct coefficients of the same fitted group.")
    }
    a <- numeric(length(block$terms))
    a[index] <- weights[members]
    scale <- sqrt(sum(forwardsolve(t(block$chol), a)^2))
    projected <- .bt_g_marginal(block, scale)
    attr(projected, "multiply_by") <- m[[1L]]
    prior_list[[name]] <- projected
    weights[name] <- 1
    weights <- weights[!names(weights) %in% setdiff(members, name)]
  }
  list(prior_list = prior_list, weights = weights)
}
