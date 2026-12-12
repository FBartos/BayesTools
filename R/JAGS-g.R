# In a single model the scalar coefficient names are aliases for u, with
# identity Jacobian. In a product space they name D u and the ordinary
# spike-and-slab variable names hold u. Only those scalar aliases are
# monitored, so the bridge never includes redundant coordinates.
.bt_g_syntax <- function(prior, name){

  block <- .bt_g_block(prior)
  K <- length(block$terms)
  u <- paste0("prior_par_u_", block$owner)
  d <- paste0("prior_par_d_", block$owner)
  rate <- paste0("prior_par_rate_", block$owner)
  if(!identical(name, block$owner)){
    j <- match(name, block$terms)
    value <- if(K == 1L) u else paste0(u, "[", j, "]")
    if(!block$gated[j]) return(paste0(name, " <- ", value, "\n"))
    probability <- if(identical(block$law$type, "shared")) rate else
      .JAGS_prior_number(block$law$pi[match(j, which(block$gated))])
    return(paste0(name, "_inclusion <- ", probability, "\n",
                  name, "_indicator ~ dbern(", name, "_inclusion)\n",
                  name, "_variable <- ", value, "\n",
                  .bt_deterministic_node_emit(.bt_dnode_prior_mixture(name, prior)), "\n"))
  }

  # For inverse-gamma mixing the reciprocal is the Gamma precision in
  # the normal vector. Its inverse, g, remains the public bridge coordinate.
  precision <- paste0("(1 / ", name, ")")
  if(.bt_g_reciprocal(prior)){
    precision <- paste0("prior_par_inv_", name)
    syntax <- paste0(precision, " ~ dgamma(", .JAGS_prior_number(prior$parameters$shape), ", ",
                     .JAGS_prior_number(prior$parameters$scale), ")\n", name, " <- 1 / ", precision, "\n")
  }else if(identical(prior$distribution, "hyper_g")){
    # Sample the complement of the hyper-g shrinkage factor, Beta(a/2-1, 1).
    z <- paste0("prior_par_rest_", name)
    syntax <- paste0(z, " ~ dbeta(", .JAGS_prior_number(prior$parameters$a / 2 - 1), ", 1)\n",
                     name, " <- (1 - ", z, ") / (", prior$parameters$n, " * ", z, ")\n")
  }else{
    syntax <- .JAGS_prior.simple(prior, name, numeric_literals = TRUE)
  }
  if(identical(block$law$type, "shared")){
    syntax <- paste0(syntax, rate, " ~ dbeta(", .JAGS_prior_number(block$law$a), ", ",
                     .JAGS_prior_number(block$law$b), ")\n")
  }
  open <- ifelse(block$gated, paste0(block$terms, "_indicator"), "1")
  G <- block$gram_name
  if(K == 1L){
    return(paste0(syntax, u, " ~ dnorm(0, (", open, " * ", G, " + (1 - ", open, ")) * ", precision, ")\n"))
  }
  P <- paste0("prior_par_P_", name)
  zeros <- paste0("prior_par_zero_", name)
  paste0(syntax, paste0(d, "[", seq_len(K), "] <- ", open, "\n", collapse = ""),
         "for(i in 1:", K, "){\n  ", zeros, "[i] <- 0\n",
         "  for(j in 1:", K, "){\n    ", P, "[i,j] <- (", d, "[i] * ", d, "[j] * ", G,
         "[i,j] + (1 - ", d, "[i]) * equals(i, j)) * ", precision, "\n  }\n}\n",
         u, "[1:", K, "] ~ dmnorm(", zeros, "[], ", P, "[,])\n")
}

.bt_g_reciprocal <- function(prior){
  !is.null(attr(prior, "g_owner", exact = TRUE)) && identical(prior$distribution, "invgamma") &&
    .is_prior_default_range(prior)
}

.bt_g_gate_stop <- function(operation){
  .bt_g_unavailable(paste0(operation, " is unavailable for a shared g prior with inclusion gates. ",
                           "Fit a single model with 'inclusion = NULL'."))
}

.bt_g_bridge_check <- function(priors){

  for(prior in priors){
    block <- .bt_g_block(prior)
    if(!is.null(block) && any(block$gated)) .bt_g_gate_stop("Bridge sampling")
  }
  .bt_g_check_owners(priors)
}

# One normalized dmnorm contribution per group. The g prior is the scalar
# entry of its own name, with the usual bridge bounds and log density.
.bt_g_bridge_density <- function(prior, name){

  block <- attr(prior, "g_term", exact = TRUE)
  if(any(block$gated)) .bt_g_gate_stop("Bridge sampling")
  if(!identical(name, block$terms[[1L]])) return(function(samples) numeric(nrow(samples)))
  fixed <- is.prior.point(block$g)
  needed <- c(block$terms, if(!fixed) block$owner)
  K <- length(block$terms)
  constant <- sum(log(diag(block$chol))) - K / 2 * log(2 * pi)
  function(samples){
    if(!all(needed %in% colnames(samples))){
      .bt_JAGS_marglik_missing_columns("'samples' does not contain all shared g coefficients and their scale.")
    }
    g <- if(fixed) rep(block$g$parameters$location, nrow(samples)) else samples[, block$owner]
    valid <- is.finite(g) & g > 0
    out <- rep(-Inf, nrow(samples))
    if(any(valid)){
      U <- as.matrix(samples[valid, block$terms, drop = FALSE])
      quad <- rowSums((U %*% t(block$chol))^2)
      out[valid] <- constant - 0.5 * (K * log(g[valid]) + quad / g[valid])
    }
    out
  }
}

# One draw of every shared coordinate per row, including when a hypothesis
# requests only some of the coefficients. Solve on the open submatrix of
# the precision, never on a submatrix of its inverse.
.bt_g_draws <- function(block, n){

  g <- rng(block$g, n)
  if(any(!is.finite(g)) || any(g <= 0)) .bt_g_unavailable("A draw of 'g' is outside the positive finite range. Check the scale of its prior.")
  K <- length(block$terms)
  gates <- which(block$gated)
  rates <- matrix(1, n, K)
  active <- matrix(TRUE, n, K)
  if(length(gates)){
    if(identical(block$law$type, "shared")){
      rates[, gates] <- stats::rbeta(n, block$law$a, block$law$b)
    }else{
      rates[, gates] <- rep(block$law$pi, each = n)
    }
    active[, gates] <- stats::runif(n * length(gates)) < rates[, gates]
    if(length(block$fixed)){
      active[, match(names(block$fixed), block$terms)] <- rep(block$fixed, each = n)
    }
  }
  u <- matrix(stats::rnorm(n * K), nrow = n, ncol = K)
  groups <- if(length(gates)) split(seq_len(n), apply(active, 1L, paste0, collapse = "")) else list(seq_len(n))
  for(rows in groups){
    open <- which(active[rows[[1L]], ])
    if(!length(open)) next
    R <- if(length(open) == K) block$chol else chol(block$gram[open, open, drop = FALSE])
    u[rows, open] <- t(backsolve(R, t(u[rows, open, drop = FALSE])))
  }
  u <- u * sqrt(g)
  list(g = g, active = active, u = u, rates = rates)
}

.bt_g_sample_columns <- function(prior, name, n, registry){

  block <- .bt_g_block(prior)
  if(is.null(registry[[block$owner]])){
    registry[[block$owner]] <- .bt_g_draws(block, n)
  }
  samples <- registry[[block$owner]]
  j <- attr(prior, "g_index", exact = TRUE)
  if(!is.null(attr(prior, "g_owner", exact = TRUE))){
    out <- cbind(samples$g)
  }else if(is.prior.spike_and_slab(prior)){
    out <- cbind(samples$u[, j] * samples$active[, j], samples$active[, j],
                 samples$rates[, j], samples$u[, j])
  }else{
    out <- cbind(samples$u[, j] * samples$active[, j])
  }
  colnames(out) <- .bt_prior_sample_names(prior, name)
  out
}

# Conditioning on a pattern updates a shared Beta rate. AND needs only
# the all-open pattern. OR partitions the event by the first open gate,
# plus the all-closed case for a success in another family. The latter
# gates are integrated out, keeping even a long list of labels tractable.
.bt_g_condition_options <- function(prior_list, families, rule){

  out <- list(members = character(), options = list())
  groups <- vapply(names(families), function(name){
    prior <- prior_list[[name]]
    block <- attr(prior, "g_term", exact = TRUE)
    if(!is.null(block) && is.prior.spike_and_slab(prior)) block$owner else NA_character_
  }, character(1))
  for(owner in unique(groups[!is.na(groups)])){
    targets <- names(families)[groups %in% owner]
    out$members <- c(out$members, targets)
    block <- attr(prior_list[[targets[[1L]]]], "g_term", exact = TRUE)
    gates <- block$terms[block$gated]
    patterns <- if(identical(rule, "AND")){
      list(rep(TRUE, length(targets)))
    }else{
      c(lapply(seq_along(targets), function(i) c(rep(FALSE, i - 1L), TRUE)),
        list(rep(FALSE, length(targets))))
    }
    out$options[[owner]] <- lapply(patterns, function(pattern){
      names(pattern) <- targets[seq_along(pattern)]
      law <- block$law
      group <- block
      group$fixed <- pattern
      shared <- identical(law$type, "shared")
      if(shared){
        group$law$a <- law$a + sum(pattern)
        group$law$b <- law$b + sum(!pattern)
        mass <- lbeta(group$law$a, group$law$b) - lbeta(law$a, law$b)
      }else{
        index <- match(names(pattern), gates)
        mass <- sum(log(ifelse(pattern, law$pi[index], law$pi_closed[index])))
      }
      members <- intersect(c(owner, block$terms), names(prior_list))
      replacements <- prior_list[members]
      for(name in members){
        p <- replacements[[name]]
        if(name %in% names(pattern)){
          p <- if(pattern[[name]]) .get_spike_and_slab_variable(p) else prior("point", list(0))
        }else if(shared && name %in% gates){
          attr(p, "inclusion_prior") <- prior("beta", list(group$law$a, group$law$b))
        }
        attr(p, if(name == owner) "g_owner" else "g_term") <- group
        replacements[[name]] <- p
      }
      list(family = owner, prior = NULL, probability = exp(mass), log_probability = mass,
           values = pattern, replace = TRUE, replacements = replacements)
    })
  }
  out
}
