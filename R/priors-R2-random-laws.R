# Densities of the leaf shares of a split R-squared budget ------------------
#
# With the other declarations held fixed, the standardized coefficient of
# a term with children has the extra independent factor sqrt(lambda).
# A child's SD has sqrt(1 - lambda) and sqrt(omega) instead. A point split
# is a change of scale. These are marginal laws: conditioning a scalar
# exact-law coefficient on its radius would leave only a fair sign.

.bt_R2_split_functional <- function(spec, fixed_share, random = FALSE, weight = NULL){

  factors <- list()
  if(!is.null(fixed_share)){
    if(is.prior.point(fixed_share)){
      p <- fixed_share$parameters[["location"]]
      spec$scale <- spec$scale * sqrt(if(random) 1 - p else p)
    }else{
      shapes <- c(fixed_share$parameters[["alpha"]], fixed_share$parameters[["beta"]])
      factors <- list(if(random) rev(shapes) else shapes)
    }
  }
  if(!is.null(weight)) factors <- c(factors, list(weight))
  if(length(factors)) spec$split_factors <- factors
  spec
}

# Collapse Beta(p,q) * Beta(p+q,s) and absorb any remaining matched
# share into W before counting integration levels.
.bt_R2_split_reduce <- function(factors, a){

  shares <- .prior_beta_product_reduce(lapply(factors, function(x){
    list(alpha = x[1L], beta = x[2L], scale = 1)
  }))
  repeat{
    index <- which(vapply(shares, function(x) x$alpha + x$beta == a, logical(1)))
    if(!length(index)) break
    a <- shares[[index[1L]]]$alpha
    shares <- shares[-index[1L]]
  }
  list(a = a, factors = lapply(shares, function(x) c(x$alpha, x$beta)))
}

# Quadrature over U = -log(prod(B_j)) for three or more independent Beta factors.
# The same log-product convolution as for r2(term) supplies the density of
# U. Near zero that density has power sum(b_j) - 1. On the other panels
# use Gauss-Legendre. Markov's inequality with E[exp(t U)] bounds the
# omitted probability by exp(-40). This is a per-evaluation rule, reused
# across a vector of values or a quantile search.
.bt_R2_split_rule <- function(factors, n){

  a <- vapply(factors, `[[`, numeric(1), 1L)
  b <- vapply(factors, `[[`, numeric(1), 2L)
  t <- min(a) * 0.75
  upper <- (40 + sum(lbeta(a - t, b) - lbeta(a, b))) / t
  if(!is.finite(upper) || upper <= 0 || upper > 1e5){
    .bt_R2_density_stop_unavailable("The log-shares of the split are outside the numerical range. Use less extreme Beta shapes.")
  }
  ends <- c(0, 2^seq_len(max(0, ceiling(log2(upper)) - 1L)), upper)
  points <- log_weights <- numeric()
  for(i in seq_len(length(ends) - 1L)){
    power <- if(i == 1L) sum(b) else 1
    rule <- .prior_ordered_beta_rule(n, power, 1)
    width <- ends[i + 1L] - ends[i]
    points <- c(points, ends[i] + rule$u * width)
    log_weights <- c(log_weights, log(rule$w * width / power) - (power - 1) * log(rule$u))
  }
  # Bound the largest temporary matrix for the inner Jacobi integrations.
  batch <- max(1L, min(64L, floor(1e6 / n^(length(factors) - 1L))))
  h <- unlist(lapply(split(points, ceiling(seq_along(points) / batch)), function(w){
    .bt_R2_part_integral(list(a = a, b = b), w, TRUE, n)
  }), use.names = FALSE)
  list(points = points, log_weights = log_weights + log(h))
}

.bt_R2_split_integrate <- function(base, factors, x, what, cache){

  if(!is.finite(x)) return(if(what == "central") 0 else -Inf)
  previous <- NULL
  for(n in c(10L, 20L, 40L, 80L)){
    name <- as.character(n)
    rule <- cache[[name]]
    if(is.null(rule)){
      rule <- .bt_R2_split_rule(factors, n)
      if(is.environment(cache)) cache[[name]] <- rule
    }
    if(!isTRUE(abs(.bt_R2_density_logsumexp(rule$log_weights)) <= .bt_R2_density_tolerance)) next
    half <- rule$points / 2
    kernel <- if(what == "pdf"){
      .bt_R2_density_log_betaprime_at(2 * log(x) + rule$points, base$a, base$b) - log(x)
    }else{
      .bt_R2_density_exact_base(base, x * exp(half), what)
    }
    value <- .bt_R2_density_logsumexp(rule$log_weights + kernel)
    if(!is.null(base$diagnostics)){
      stats <- base$diagnostics
      stats$pieces <- stats$pieces + 1L
      stats$evaluations <- stats$evaluations + length(kernel)
    }
    if(!is.null(previous) && isTRUE(abs(previous - value) <= .bt_R2_density_tolerance)){
      if(!is.null(base$diagnostics)) stats$relative <- max(stats$relative, abs(previous - value))
      return(value)
    }
    previous <- value
  }
  .bt_R2_density_stop_unavailable(paste0("The split R-squared prior could not be resolved at ", format(x),
    ". Use less extreme shapes or evaluate the distribution by prior draws."))
}

# SD and variance laws for a block owned by an R-squared budget.
# An SD on the original predictor scale is a scalar rescaling only when
# each row behind it reads just one fitted column and all rows give the
# same law from the same leaf. Otherwise the covariance, including its
# correlations, enters its law and this product argument cannot be used.
.bt_R2_sd_leaf <- function(object, term, key){

  record <- term$sd_binding$R2
  columns <- term$sd_binding$sd_component_index_by_column
  M <- .bt_parameter_prior_density_random_unscale_matrix(object, term, key$formula_parameter)
  unavailable <- function(){
    .bt_R2_density_stop_unavailable(paste0("The original-scale SD in block '", term$block_name,
      "' cannot be expressed as a rescaling of one budget leaf. Use 'transform_scaled = FALSE' or posterior draws."))
  }
  if(is.null(M)) unavailable()
  M <- M[columns == key$index, , drop = FALSE]
  if(!nrow(M) || any(rowSums(M != 0) != 1L)) unavailable()
  source <- max.col(abs(M), ties.method = "first")
  leaf <- unique(record$leaf_keys[columns[source]])
  scale <- abs(M[cbind(seq_len(nrow(M)), source)])
  if(length(leaf) != 1L || !isTRUE(all.equal(scale, rep(scale[1L], length(scale)), tolerance = 1e-12,
                                            check.attributes = FALSE))) unavailable()
  child <- record$block$children[[leaf]]
  list(child = child, scale = unname(scale[1L] / sqrt(record$second_moments[[leaf]])),
       weight = child$level_weight)
}

.bt_R2_sd_leaf_zero <- function(leaf){

  fixed <- leaf$child$fixed_share_prior
  !is.null(fixed) && is.prior.point(fixed) && fixed$parameters[["location"]] == 1
}

.bt_R2_random_sd_law <- function(object, key, conditional){

  if(!isTRUE(key$evaluator %in% c("sd", "sd_variance")) || !nzchar(key$random_block)) return(NULL)
  term <- .bt_parameter_catalog_find_random_term(object, key)
  if(!.bt_random_effect_is_R2_owned(term)) return(NULL)
  owned <- term$sd_binding$R2
  if(identical(owned$source$kind, "parameter")){
    .bt_R2_density_stop_unavailable(paste0("The SD law of block '", key$random_block,
      "' depends on the external scale '", owned$source$name, "'. Use posterior draws."))
  }
  leaf <- .bt_R2_sd_leaf(object, term, key)
  child <- leaf$child
  fixed <- child$fixed_share_prior
  if(.bt_R2_sd_leaf_zero(leaf)){
    return(prior("spike", list(0)))
  }
  priors <- attr(object, "prior_list", exact = TRUE)
  record <- .bt_R2_budget_records(priors)[[paste0(owned$parameter, "_", owned$budget)]]
  core <- record$core
  weight <- if(!is.null(child$children_name)){
    shapes <- priors[[child$children_name]]$parameters[["alpha"]]
    c(shapes[[child$child_index]], sum(shapes[-child$child_index]))
  }
  if(is.null(core)){
    total <- priors[[record$total_name]]
    shapes <- list(a = total$parameters[["alpha"]], b = total$parameters[["beta"]])
    if(record$n_units > 1L){
      alpha <- priors[[record$allocation_name]]$parameters[["alpha"]]
      shapes$alpha <- alpha[[child$unit]]
      shapes$A <- sum(alpha)
    }
    open <- list(weights = 1, atom = 0, A = shapes$A, units = record$n_units)
  }else{
    leaves <- core$split$leaves
    i <- which(leaves$unit == child$unit & leaves$child == child$child_index)
    if(!leaves$active[i]) return(prior("spike", list(0)))
    shapes <- list(a = core$a, b = core$b, alpha = core$unit_alpha[[child$unit]])
    if(.bt_R2_removes(core)){
      inclusion <- .bt_R2_core_term_inclusion(core, leaves$key[i])
      open <- list(weights = inclusion$open, atom = inclusion$closed,
                   A = sum(core$unit_alpha), units = record$n_units)
    }else{
      # Redistribution among entire units still has a Dirichlet law.
      # If any unit can be partially open, the denominator is a sum
      # of dependent products of shares and this route must refuse.
      flat <- .bt_R2_split_flat_core(core)
      open <- .bt_R2_term_states(list(core = flat, term = flat$unit_term[child$unit]))
    }
  }
  components <- lapply(seq_along(open$weights), function(i){
    spec <- .bt_R2_functional_spec("exact", shapes$a, shapes$b, n_units = open$units[i],
      alpha = shapes$alpha, A = open$A[i], scale = leaf$scale)
    spec <- .bt_R2_split_functional(spec, fixed, random = TRUE, weight = weight)
    if(!is.null(leaf$weight)) spec$split_factors <- c(spec$split_factors, list(leaf$weight))
    state <- list(leaf = spec, square = identical(key$evaluator, "sd_variance"))
    law <- .bt_R2_total_state_prior(record, state)
    law$truncation$upper <- Inf
    law
  })
  spike <- !conditional && open$atom > 0
  .bt_R2_mixture(c(if(spike) list(prior("spike", list(0))), components),
                 c(if(spike) open$atom, open$weights),
                 c(if(spike) TRUE, rep(FALSE, length(components))))
}

# For the symmetric signed functional X, SD = |X| and variance = X^2.
# The factors have left critical shapes 1/2 for SD and 1 for variance.
.bt_R2_sd_log_pdf <- function(state, x, cache = NULL){

  spec <- state$leaf
  x <- as.numeric(x)
  out <- rep(NA_real_, length(x))
  out[!is.na(x) & x < 0] <- -Inf
  rows <- which(x > 0)
  y <- if(state$square) sqrt(x[rows]) else x[rows]
  log_pdf <- if(is.environment(cache)){
    .bt_R2_spec_log_pdf_grid(spec, y, cache)
  }else .bt_R2_functional_log_pdf(spec, y)
  out[rows] <- log_pdf + if(state$square) -log(y) else log(2)
  if(any(x == 0, na.rm = TRUE)){
    out[which(x == 0)] <- if(state$square){
      log(.bt_R2_density_signal_zero(spec)) - 2 * log(spec$scale)
    }else log(2) + log(.bt_R2_density_zero(spec)) - log(spec$scale)
  }
  out
}

.bt_R2_sd_cdf <- function(state, x, lower.tail){

  spec <- state$leaf
  spec$split_cache <- new.env(parent = emptyenv())
  vapply(as.numeric(x), function(value){
    if(is.na(value)) return(NA_real_)
    if(value <= 0) return(if(lower.tail) 0 else 1)
    if(value == Inf) return(if(lower.tail) 1 else 0)
    y <- .bt_R2_density_standardize(if(state$square) sqrt(value) else value, spec$scale)
    if(lower.tail) exp(.bt_R2_density_log(spec, y, "central")) else
      2 * exp(.bt_R2_density_log(spec, y, "tail"))
  }, numeric(1))
}

# The convolution grid normalizes a rectangle sum for combining terms.
# On a standalone budget SD or variance the density is available directly,
# even next to an infinite left endpoint. Keep its evaluated heights and
# omit the endpoint itself if its ordinate is infinite.
.bt_R2_sd_display_grid <- function(dist, prior){

  if(is.null(dist$density)) return(dist)
  parts <- if(is.prior.mixture(prior)) unclass(prior) else list(prior)
  leaf <- vapply(parts, function(p) .bt_R2_is_total_state(p) && !is.null(p$total_state$leaf), logical(1))
  if(!any(leaf) || !all(leaf | vapply(parts, .posterior_atoms_is_zero_point, logical(1)))) return(dist)
  p <- if(is.prior.mixture(prior)) .prior_density_ordinate_mixture_weights(prior) else 1
  grid <- dist$density
  values <- lapply(which(leaf), function(i){
    p[i] * exp(.bt_R2_sd_log_pdf(parts[[i]]$total_state, grid$x, parts[[i]]$grid_interpolation))
  })
  y <- Reduce(`+`, values)
  keep <- !(grid$x == 0 & y == Inf)
  if(!all(is.finite(y[keep])) || !any(keep)){
    .bt_R2_density_stop_unavailable("The display range of the budget SD or variance has no finite grid.")
  }
  dist$density$x <- grid$x[keep]
  dist$density$y <- y[keep] / sum(p[leaf])
  attr(dist, "grid_normalization") <- NULL
  dist
}

.bt_R2_sd_method <- function(state, method, value, cache){

  spec <- state$leaf
  power <- if(state$square) 2 else 1
  moment <- function(k){
    s <- power * k / 2
    if(spec$b <= s) return(NaN)
    log_mean <- lbeta(spec$a + s, spec$b - s) - lbeta(spec$a, spec$b)
    for(factor in .bt_R2_density_factors(spec)){
      log_mean <- log_mean + lbeta(factor[1L] + s, factor[2L]) - lbeta(factor[1L], factor[2L])
    }
    exp(log_mean + 2 * s * log(spec$scale))
  }
  switch(method,
    rng = abs(.bt_R2_functional_rng(spec, value))^power,
    mean = moment(1),
    var = moment(2) - moment(1)^2,
    pdf = , mpdf = exp(.bt_R2_sd_log_pdf(state, value, cache)),
    lpdf = , mlpdf = .bt_R2_sd_log_pdf(state, value, cache),
    cdf = , mcdf = .bt_R2_sd_cdf(state, value, TRUE),
    ccdf = , mccdf = .bt_R2_sd_cdf(state, value, FALSE),
    quant = , mquant = vapply(as.numeric(value), function(p){
      if(is.na(p)) return(NA_real_)
      if(p < 0 || p > 1) .bt_R2_stop("Quantiles need probabilities in [0, 1].")
      if(p == 0) return(0)
      if(p == 1) return(Inf)
      (spec$scale * .bt_R2_density_root(spec, log1p(-p) - log(2)))^power
    }, numeric(1)),
    .bt_R2_density_stop_unavailable(paste0("The SD law has no '", method, "' method.")))
}
