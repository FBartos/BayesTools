# Dilution without the full configuration table -----------------------------
#
# Both values of the independent budget indicator B use the *same* raw
# gates, with law proportional to q0(G) D(G)^omega (already restricted to
# nonempty G when a spike gates the whole budget). The common normalizer
# therefore cancels. All realized flags still equal B times the raw gates.
.bt_R2_large_dilution <- function(gates){
  identical(gates$dilution$mode, "active")
}

.bt_R2_dilution_needs_prior <- function(gates){
  .bt_R2_large_dilution(gates) && is.null(gates$dilution$groups)
}

# Even when the prior probability of an event is unavailable, the
# monitored event and its exact zero draws remain observable.
.bt_R2_posterior_gate <- function(indicator, null_atom = TRUE){
  list(kind = "R2_event", event_gates = indicator, event_rule = "AND", null_atom = null_atom)
}

.bt_R2_large_unavailable <- function(gates, reason){
  .bt_R2_unavailable(paste0(
    "The requested prior calculation for the diluted R-squared budget '", gates$dilution$name,
    "' is unavailable: ", reason, ". Use at most ", .bt_R2_dilution_max_gates,
    " gated terms, or use scalar terms with a common allocation concentration and 'dilution = 1'."),
    class = c("BayesTools_R2_dilution_prior_unavailable", "BayesTools_R2_density_unavailable"))
}

# The selected principal minor of the Gram matrix. An ungated block of
# a spiked budget belongs to every slab configuration: project it out
# *after* normalizing the blocks. Its constant determinant cancels. The
# residual blocks must not be normalized again.
.bt_R2_large_geometry <- function(budget, gates, design, X, parameter, omega, weights, geometry_only = FALSE){

  geometry <- .bt_R2_dilution_bases(X, design$compulsory_columns, design$blocks, budget$name,
                                    design$intercept, weights, keep_right = TRUE)
  bases <- geometry$bases
  refuse <- function(reason){
    .bt_R2_unavailable(paste0("The diluted R-squared budget '", budget$name,
      "' with ", gates$K, " gates cannot use the active Gram matrix: ", reason,
      ". Remove or combine dependent terms, or reduce 'dilution'."),
      class = "BayesTools_R2_dilution_ambiguous_rank")
  }
  unresolved <- vapply(bases, function(x) length(x$unresolved) > 0L, logical(1))
  if(any(unresolved)){
    refuse(paste0("the rank of term '", names(bases)[which(unresolved)[1L]], "' is unresolved"))
  }
  ranks <- vapply(bases, `[[`, numeric(1), "rank")
  p <- sum(ranks)
  if(p > geometry$n - geometry$rank_compulsory){
    refuse(paste0("the ", p, " selected columns exceed the residual dimension of ",
                  geometry$n - geometry$rank_compulsory))
  }
  owner <- rep(seq_along(bases), ranks)
  Q <- do.call(cbind, lapply(bases, `[[`, "Q"))
  # The full spectrum bounds every active submatrix by interlacing.
  # Use the same geometry allowance as the enumerator, adding dot-product
  # and Cholesky rounding on the reduced matrix (gate-sampling-notes.md).
  s <- svd(Q, nu = 0, nv = 0)$d
  unit <- .bt_R2_dilution_unit_error(p, geometry$p, geometry$depth)
  e <- unit * max(vapply(bases, function(x) x$kappa * x$loading, numeric(1))) +
    (unit * geometry$kappa_compulsory)^2
  gram_error <- .Machine$double.eps * (nrow(Q) * norm(abs(Q), "2")^2 + p * (p + 1))
  if(min(s) <= e || min(s)^2 <= gram_error){
    refuse(paste0("the full design is singular or unresolved (smallest singular value ",
                  format(min(s), digits = 4), ")"))
  }
  error <- -2 * sum(log1p(-e / s)) - sum(log1p(-gram_error / s^2))
  if(expm1(2 * omega * error) > .bt_R2_dilution_ambiguity_tolerance){
    refuse(paste0("the log weights are unresolved (estimated error ", format(omega * error, digits = 4),
                  ", smallest singular value ", format(min(s), digits = 4), ")"))
  }
  always <- owner > gates$K
  if(any(always)){
    fixed <- svd(Q[, always, drop = FALSE], nv = 0L)$u
    Q <- Q[, !always, drop = FALSE]
    Q <- Q - fixed %*% crossprod(fixed, Q)
    owner <- owner[!always]
  }
  gram <- unname(crossprod(Q))
  # For replay, express each block in its original column frame. U V'
  # is invariant to sign changes and rotations of tied singular vectors.
  frame <- do.call(cbind, lapply(seq_len(gates$K), function(i){
    tcrossprod(Q[, owner == i, drop = FALSE], bases[[i]]$V)
  }))
  # Resolve numerical zero off-block products only when their combined
  # perturbation cannot change any log tilt at the working precision.
  zero <- abs(gram) <= unit & outer(owner, owner, "!=")
  delta <- sqrt(sum(gram[zero]^2)) / min(s)^2
  if(delta < 1 && -omega * p * log1p(-delta) <= 1e-10) gram[zero] <- 0
  # All subsets of the stack have full rank. Appending a unit block
  # cannot increase a determinant, so the all-open weight is the least.
  factor <- tryCatch(chol(gram), error = function(e) refuse("the projected Gram matrix is singular"))
  log_min <- omega * 2 * sum(log(diag(factor)))
  if(!is.finite(log_min) || log_min < log(.Machine$double.xmin)){
    refuse(paste0("the all-open weight is outside the numerical range (log weight ", format(log_min), ")"))
  }
  table <- list(mode = "active", name = budget$name, omega = omega, gated = gates$gated,
                always_open = design$always_open, owner = owner, gram = gram, replay_gram = crossprod(frame),
                data_names = paste0(parameter, "_", budget$name, "_gate_", c("owner", "gram", "tilt")))
  if(geometry_only) return(table)
  table$groups <- .bt_R2_large_groups(table, gates)
  if(!is.null(table$groups)){
    gates$dilution <- table
    table$log_Z <- .bt_R2_log_sum(.bt_R2_large_sizes(gates)$log_mass)
    gates$dilution <- table
    table$marginals <- .bt_R2_large_marginals(gates, gates$gated)
  }
  table
}

# An auxiliary zero Poisson count gives exp(-1) D(G)^omega exactly. The
# constant shift keeps its rate positive even if log D rounds just above
# zero for orthogonal terms. It has no dependence on the budget indicator.
.bt_R2_large_syntax <- function(core){

  table <- core$gates$dilution
  names <- table$data_names
  paste0(names[[3L]], " ~ dpois(1 - ", .JAGS_prior_number(table$omega), " * bt_dilution_logdet(",
         core$total_name, "_gate[1:", core$gates$K, "], ", names[[1L]], "[], ", names[[2L]], "[,]))")
}

# Components of the projected Gram over whole terms. Small components
# keep their own table. For a larger scalar component at omega = 1 use
# the principal-minor expansion below. A missing provider does not
# affect fitting or posterior draws.
.bt_R2_large_groups <- function(table, gates){

  remaining <- seq_len(gates$K)
  owner <- table$owner
  groups <- list()
  while(length(remaining)){
    ids <- remaining[1L]
    repeat{
      linked <- unique(owner[rowSums(table$gram[, owner %in% ids, drop = FALSE] != 0) > 0L])
      if(length(linked) == length(ids)) break
      ids <- linked
    }
    remaining <- setdiff(remaining, ids)
    columns <- which(owner %in% ids)
    part <- list(ids = ids)
    if(length(ids) <= .bt_R2_dilution_max_gates){
      part$G <- .bt_R2_dilution_gate_matrix(length(ids))
      local <- match(owner[columns], ids)
      part$log_weight <- vapply(seq_len(nrow(part$G)), function(i){
        selected <- columns[part$G[i, local]]
        if(!length(selected)) return(0)
        table$omega * .bt_R2_large_log_det(table$gram[selected, selected, drop = FALSE])
      }, numeric(1))
      if(identical(gates$law$type, "fixed")){
        part$log_weight <- part$log_weight + as.numeric(part$G %*% .bt_R2_large_log_odds(gates)[ids])
      }
    }else if(length(columns) != length(ids) || table$omega != 1){
      return(NULL)
    }
    groups[[length(groups) + 1L]] <- part
  }
  groups
}

.bt_R2_large_log_det <- function(x){
  2 * sum(log(diag(chol(x))))
}

# With fixed gates, the product of closed probabilities is common to
# all configurations. With a shared rate, the Beta-binomial factor is
# applied to the global count only after combining the components.
.bt_R2_large_log_odds <- function(gates){

  if(identical(gates$law$type, "shared")) return(numeric(gates$K))
  log(gates$law$pi) - log(.bt_R2_gate_pi_closed(gates$law))
}

.bt_R2_large_count_weight <- function(gates){

  K <- gates$K
  out <- numeric(K + 1L)
  if(identical(gates$law$type, "shared")){
    # q0(s+1)/q0(s) for one configuration of each size, dropping q0(0).
    out[-1L] <- cumsum(log(gates$law$a + (0:(K - 1L))) -
                      log(gates$law$b + ((K - 1L):0)))
  }
  if(gates$truncated) out[1L] <- -Inf
  out
}

.bt_R2_large_convolve <- function(x, y){

  out <- rep(-Inf, length(x) + length(y) - 1L)
  for(j in which(is.finite(y))){
    i <- seq_along(x) + j - 1L
    out[i] <- .bt_R2_log_add(out[i], x + y[j])
  }
  out
}

# Fix required-open gates and remove required-closed ones. For a scalar
# component weight the remaining Schur complement by the gate odds. Its
# principal minors sum by size to the elementary symmetric polynomials
# of its eigenvalues: det(I + z L) = prod_j(1 + z lambda_j). The trailing
# block of the Cholesky factor after the forced columns is the factor of
# this complement. Its right singular vectors also serve exact draws.
.bt_R2_large_component <- function(gates, part, fixed, draws = FALSE){

  ids <- part$ids
  pin <- match(gates$gated[ids], names(fixed))
  flags <- fixed[pin]
  if(is.null(fixed)) flags <- rep(NA, length(ids))
  if(!is.null(part$G)){
    keep <- rep(TRUE, nrow(part$G))
    for(j in which(!is.na(flags))) keep <- keep & part$G[, j] == flags[j]
    part$G <- part$G[keep, , drop = FALSE]
    part$log_weight <- part$log_weight[keep]
    part$size <- rowSums(part$G)
    part$log_size <- vapply(0:length(ids), function(s){
      rows <- part$size == s
      if(any(rows)) .bt_R2_log_sum(part$log_weight[rows]) else -Inf
    }, numeric(1))
    return(part)
  }
  forced <- which(flags)
  free <- which(is.na(flags))
  selected <- ids[c(forced, free)]
  odds <- .bt_R2_large_log_odds(gates)
  part$forced <- forced
  part$free <- free
  part$log_size <- rep(-Inf, length(ids) + 1L)
  if(!length(selected)){
    part$log_size[1L] <- 0
    return(part)
  }
  columns <- match(selected, gates$dilution$owner)
  R <- chol(gates$dilution$gram[columns, columns, drop = FALSE])
  base <- sum(2 * log(diag(R)[seq_along(forced)]) + odds[ids[forced]])
  poly <- 0
  if(length(free)){
    cols <- length(forced) + seq_along(free)
    factor <- sweep(R[cols, cols, drop = FALSE], 2L, exp(odds[ids[free]] / 2), "*")
    eig <- svd(factor, nu = 0L, nv = if(draws) length(free) else 0L)
    if(any(!is.finite(eig$d) | eig$d <= 0)){
      .bt_R2_large_unavailable(gates, "the spectrum of the weighted design is unresolved")
    }
    part$vectors <- eig$v
    if(draws) part$prefix <- vector("list", length(free))
    part$log_lambda <- 2 * log(eig$d)
    for(j in seq_along(free)){
      if(draws) part$prefix[[j]] <- poly
      poly <- .bt_R2_log_add(c(poly, -Inf), c(-Inf, poly + part$log_lambda[j]))
    }
  }
  part$log_size[length(forced) + seq_along(poly)] <- base + poly
  part
}

.bt_R2_large_parts <- function(gates, fixed = NULL, draws = FALSE){

  groups <- gates$dilution$groups
  if(is.null(groups)){
    .bt_R2_large_unavailable(gates, "a correlated group has more than 12 gates and does not have scalar blocks with dilution one")
  }
  lapply(groups, function(part) .bt_R2_large_component(gates, part, fixed, draws))
}

# Unnormalized masses by number of open raw gates given the requested
# pattern. The same count convolution is used for the normalizer, the
# shared-rate law, gate probabilities and backward sampling.
.bt_R2_large_sizes <- function(gates, fixed = NULL, draws = FALSE){

  if(length(gates$dilution$pieces)) return(.bt_fi_sizes(gates, fixed, draws))
  parts <- .bt_R2_large_parts(gates, fixed, draws)
  counts <- 0
  for(i in seq_along(parts)){
    if(draws) parts[[i]]$previous <- counts
    counts <- .bt_R2_large_convolve(counts, parts[[i]]$log_size)
  }
  list(log_mass = counts + .bt_R2_large_count_weight(gates), parts = parts)
}

.bt_R2_large_configuration <- function(gates, open){

  table <- gates$dilution
  if(length(table$pieces)){
    return(vapply(seq_len(nrow(open)), function(i){
      mass <- .bt_fi_sizes(gates, stats::setNames(open[i, ], gates$gated))$log_mass
      exp(.bt_R2_log_sum(mass))
    }, numeric(1)))
  }
  if(is.null(table$groups)) .bt_R2_large_parts(gates)
  base <- as.numeric(open %*% .bt_R2_large_log_odds(gates)) + .bt_R2_large_count_weight(gates)[rowSums(open) + 1L]
  log_D <- vapply(seq_len(nrow(open)), function(i){
    active <- open[i, table$owner]
    if(any(active)) .bt_R2_large_log_det(table$gram[active, active, drop = FALSE]) else 0
  }, numeric(1))
  exp(base + table$omega * log_D - table$log_Z)
}

# A condition on the realized flags constrains raw gates only when B=1.
# With B=0 every term is closed, whatever the raw gate vector.
.bt_R2_large_pattern <- function(core, flags, total = NA, draws = FALSE){

  gates <- core$gates
  gated <- core$term_gate[names(flags)] > 0L
  slab <- .bt_R2_large_sizes(gates, flags[gated], draws)
  on <- if(is.null(gates$spike)) 1 else gates$spike$p
  slab$log_mass <- slab$log_mass + log(on) - gates$dilution$log_Z
  if(!all(flags[!gated])) slab$log_mass[] <- -Inf
  if(!is.na(total)){
    enabled <- (0:gates$K > 0L) | !gates$all_gated
    slab$log_mass[enabled != total] <- -Inf
  }
  off <- if(!any(flags) && !isTRUE(total)) log(.bt_R2_spike_off(gates)) else -Inf
  list(slab = slab, off = off, log_mass = .bt_R2_log_sum(c(slab$log_mass, off)))
}

.bt_R2_large_rate_weights <- function(core){

  gates <- core$gates
  pattern <- core$pattern
  all <- .bt_R2_large_sizes(gates)$log_mass - gates$dilution$log_Z
  if(length(gates$dilution$off_pieces)){
    off <- .bt_fi_sizes(gates, off = TRUE)$log_mass
    if(is.null(pattern)){
      return(exp(.bt_R2_log_add(log(gates$spike$p) + all, log(.bt_R2_spike_off(gates)) + off)))
    }
    all <- off
  }
  if(is.null(pattern)) return(exp(all))
  event <- .bt_R2_large_pattern(core, pattern$flags, pattern$total)
  exp(.bt_R2_log_add(event$slab$log_mass, event$off + all) - event$log_mass)
}

.bt_R2_large_marginals <- function(gates, budget_terms){

  table <- gates$dilution
  on <- if(is.null(gates$spike)) 1 else gates$spike$p
  off <- .bt_R2_spike_off(gates)
  open <- stats::setNames(rep(on, length(budget_terms)), budget_terms)
  closed <- stats::setNames(rep(off, length(budget_terms)), budget_terms)
  if(!is.null(table$marginals)){
    open[gates$gated] <- table$marginals$open
    closed[gates$gated] <- table$marginals$closed
    return(list(budget = table$marginals$budget, null = table$marginals$null,
                open = open, closed = closed))
  }
  for(term in gates$gated){
    mass <- vapply(c(TRUE, FALSE), function(flag){
      .bt_R2_log_sum(.bt_R2_large_sizes(gates, stats::setNames(flag, term))$log_mass)
    }, numeric(1))
    pair <- exp(mass - max(mass))
    pair <- pair / sum(pair)
    open[[term]] <- on * pair[1L]
    closed[[term]] <- off + on * pair[2L]
  }
  if(is.null(gates$spike) && gates$all_gated){
    sizes <- .bt_R2_large_sizes(gates)$log_mass
    mass <- c(.bt_R2_log_sum(sizes[-1L]), sizes[1L])
    pair <- exp(mass - max(mass))
    on <- pair[1L] / sum(pair)
    off <- pair[2L] / sum(pair)
  }
  list(budget = on, null = .bt_R2_closed_probability(on, off), open = open,
       closed = .bt_R2_closed_probability(open, closed))
}

# The component's log weights grouped by the raw-gate count and by the
# concentration of its open terms. Keep the existing cap on distinct
# concentration states. A spectral component gives size probabilities:
# a common concentration among its free terms is needed for an A query.
.bt_R2_large_merge <- function(states, gates){

  key <- paste(states$s, .bt_R2_exact_key(states$A), states$units)
  first <- !duplicated(key)
  if(sum(first) > .bt_R2_law_max_states){
    .bt_R2_large_unavailable(gates, "too many distinct sums of allocation concentrations")
  }
  group <- match(key, key[first])
  largest <- order(states$log_weight, decreasing = TRUE)
  largest <- largest[!duplicated(group[largest])]
  top <- states$log_weight[largest[order(group[largest])]]
  mass <- as.vector(rowsum(exp(states$log_weight - top[group]), group, reorder = FALSE))
  out <- lapply(states, `[`, first)
  out$log_weight <- top + log(mass)
  out
}

.bt_R2_large_states <- function(core, fixed, target, concentrations, allow, log_mass){

  gates <- core$gates
  if(length(gates$dilution$pieces)){
    return(.bt_fi_states(core, fixed, target, concentrations, allow, log_mass))
  }
  alpha <- vapply(core$terms, function(term){
    if(concentrations && !identical(term, target)) .bt_R2_core_term_alpha(core, term) else 0
  }, numeric(1))
  units <- vapply(core$terms, function(term) sum(core$unit_term == term), numeric(1))
  ungated <- core$terms[core$term_gate == 0L]
  states <- list(s = 0, A = sum(alpha[ungated]), units = min(2, sum(units[ungated])), log_weight = 0)
  alpha <- alpha[gates$gated]
  units <- units[gates$gated]
  for(part in .bt_R2_large_parts(gates, fixed)){
    ids <- part$ids
    if(!is.null(part$G)){
      local <- .bt_R2_large_merge(list(
        s = part$size, A = as.vector(part$G %*% alpha[ids]),
        units = pmin(2, as.vector(part$G %*% units[ids])), log_weight = part$log_weight
      ), gates)
    }else{
      keep <- which(is.finite(part$log_size))
      forced <- ids[part$forced]
      free <- ids[part$free]
      if(length(unique(alpha[free])) > 1L){
        .bt_R2_large_unavailable(gates, "the terms of a large scalar component have different allocation concentrations")
      }
      size <- keep - 1L
      local <- list(s = size, A = sum(alpha[forced]) +
          (size - length(forced)) * if(length(free)) alpha[free[1L]] else 0,
        units = pmin(2, size), log_weight = part$log_size[keep])
      # For a singleton the retained term can own several kernel
      # coordinates. Split that size by its one-by-one principal minors.
      if(any(units[ids] > 1L) && any(size == 1L)){
        single <- if(length(forced)) forced else free
        columns <- match(single, gates$dilution$owner)
        weight <- log(diag(gates$dilution$gram)[columns]) + .bt_R2_large_log_odds(gates)[single]
        extra <- list(s = rep(1, length(single)), A = alpha[single], units = pmin(2, units[single]),
                      log_weight = weight)
        local <- Map(c, lapply(local, `[`, size != 1L), extra)
      }
    }
    # Bound temporary storage even when two components both have many
    # distinct states. Merge before adding the next chunk.
    chunk <- max(1L, floor(.bt_R2_law_max_states / length(states$s)))
    combined <- NULL
    for(first in seq.int(1L, length(local$s), by = chunk)){
      rows <- first:min(first + chunk - 1L, length(local$s))
      both <- lapply(names(states), function(name){
        as.vector(outer(states[[name]], local[[name]][rows], "+"))
      })
      names(both) <- names(states)
      both$units <- pmin(2, both$units)
      if(!is.null(combined)) both <- Map(c, combined, both)
      combined <- .bt_R2_large_merge(both, gates)
    }
    states <- combined
  }
  on <- if(is.null(gates$spike)) 1 else gates$spike$p
  prob <- exp(states$log_weight + .bt_R2_large_count_weight(gates)[states$s + 1L] +
              log(on) - gates$dilution$log_Z - log_mass)
  terms <- pmin(2, states$s + length(ungated))
  keep <- allow[["on"]] & terms > 0 & prob > 0
  out <- list(s = states$s[keep], A = states$A[keep], units = states$units[keep],
              terms = terms[keep], prob = prob[keep])
  if(any(keep)) out <- .bt_R2_states_merge(out, identical(gates$law$type, "shared") ||
                                         isTRUE(gates$dilution$keep_size), core)
  out$empty <- if(allow[["empty"]]) sum(prob[terms == 0]) else 0
  out$off <- if(allow[["off"]]) exp(log(.bt_R2_spike_off(gates)) - log_mass) else 0
  out
}

# Exact subset draws ---------------------------------------------------------
#
# First draw the global count. Its shared-rate factor depends only on
# that count, so conditional on it we can sample component sizes backward
# through the same polynomial product. Each small component draws one
# size-matched row, each spectral component a fixed-size determinant sample.
.bt_R2_large_sample <- function(log_mass, n){

  if(!n) return(integer())
  if(!any(is.finite(log_mass))){
    .bt_R2_unavailable("The requested gate event has zero probability under the diluted prior.",
                       class = "BayesTools_R2_density_unavailable")
  }
  sample.int(length(log_mass), n, replace = TRUE, prob = exp(log_mass - max(log_mass)))
}

# Cauchy-Binet: at fixed size k choose k eigenvectors with probabilities
# proportional to products of their eigenvalues. In that projection, a
# row i is included with probability ||V[i,]||^2. Choose one included row
# uniformly, rotate its direction to the first coordinate and remove it.
# Expanding a selected minor along that row gives the projection law of
# the remaining rows. The rotation is a single Householder reflection.
.bt_R2_large_projection <- function(V){

  selected <- integer(ncol(V))
  for(i in seq_along(selected)){
    j <- sample.int(nrow(V), 1L, prob = rowSums(V^2))
    selected[i] <- j
    if(ncol(V) == 1L) break
    v <- V[j, ]
    v[1L] <- v[1L] + if(v[1L] >= 0) sqrt(sum(v^2)) else -sqrt(sum(v^2))
    V <- V[, -1L, drop = FALSE] - tcrossprod(as.vector(V %*% v), (2 / sum(v^2)) * v[-1L])
    V[j, ] <- 0
  }
  selected
}

.bt_R2_large_spectral_draws <- function(part, size){

  n <- length(size)
  result <- matrix(0, n, length(part$ids))
  result[, part$forced] <- 1
  remaining <- size - length(part$forced)
  selected <- matrix(FALSE, n, length(part$free))
  for(j in rev(seq_along(part$free))){
    take <- remaining == j
    rows <- which(remaining > 0L & !take)
    if(length(rows)){
      k <- remaining[rows]
      prefix <- part$prefix[[j]]
      log_yes <- prefix[k] + part$log_lambda[j]
      take[rows] <- stats::runif(length(rows)) < stats::plogis(log_yes - prefix[k + 1L])
    }
    selected[, j] <- take
    remaining <- remaining - take
  }
  for(i in which(size > length(part$forced))){
    chosen <- if(all(selected[i, ])) seq_along(part$free) else
      .bt_R2_large_projection(part$vectors[, selected[i, ], drop = FALSE])
    result[i, part$free[chosen]] <- 1
  }
  result
}

.bt_R2_large_raw_draws <- function(sizes, n){

  if(length(sizes$pieces)) return(.bt_fi_piece_draws(sizes, n))
  remaining <- .bt_R2_large_sample(sizes$log_mass, n) - 1L
  G <- matrix(0, n, length(sizes$log_mass) - 1L)
  for(part in rev(sizes$parts)){
    size <- integer(n)
    for(k in unique(remaining)){
      rows <- which(remaining == k)
      local <- 0:length(part$ids)
      previous <- k - local
      possible <- which(previous >= 0L & previous < length(part$previous))
      masses <- part$log_size[possible] + part$previous[previous[possible] + 1L]
      size[rows] <- local[possible[.bt_R2_large_sample(masses, length(rows))]]
    }
    if(is.null(part$G)){
      G[, part$ids] <- .bt_R2_large_spectral_draws(part, size)
    }else{
      for(k in unique(size)){
        rows <- which(size == k)
        candidates <- which(part$size == k)
        chosen <- candidates[.bt_R2_large_sample(part$log_weight[candidates], length(rows))]
        G[rows, part$ids] <- part$G[chosen, , drop = FALSE]
      }
    }
    remaining <- remaining - size
  }
  G
}

.bt_R2_large_draws <- function(core, n){

  gates <- core$gates
  spike <- gates$spike
  pattern <- core$pattern
  if(is.null(pattern)){
    sizes <- .bt_R2_large_sizes(gates, draws = TRUE)
    G <- .bt_R2_large_raw_draws(sizes, n)
    indicator <- if(is.null(spike)) rep(1, n) else stats::rbinom(n, 1, spike$p)
    if(length(gates$dilution$off_pieces) && any(!indicator)){
      G[!indicator, ] <- .bt_R2_large_raw_draws(.bt_fi_sizes(gates, draws = TRUE, off = TRUE), sum(!indicator))
    }
  }else{
    event <- .bt_R2_large_pattern(core, pattern$flags, pattern$total, draws = TRUE)
    indicator <- .bt_R2_large_sample(c(event$off, .bt_R2_log_sum(event$slab$log_mass)), n) - 1L
    G <- matrix(0, n, gates$K)
    on <- indicator == 1
    if(any(on)) G[on, ] <- .bt_R2_large_raw_draws(event$slab, sum(on))
    if(any(!on)){
      off <- if(length(gates$dilution$off_pieces)) .bt_fi_sizes(gates, draws = TRUE, off = TRUE) else
        .bt_R2_large_sizes(gates, draws = TRUE)
      G[!on, ] <- .bt_R2_large_raw_draws(off, sum(!on))
    }
  }
  out <- list()
  if(identical(spike$type, "beta")){
    out[[.bt_R2_core_nodes(core)$inclusion]] <- stats::rbeta(n, spike$a + indicator, spike$b + 1 - indicator)
  }
  list(g = G, indicator = indicator, out = out)
}

# The realized indicator (after the budget spike), not the raw gate.
# Consecutive draws at a chain boundary are never counted as a switch.
.bt_R2_dilution_diagnostics <- function(prior_list, chains){

  rows <- list()
  for(core in prior_list){
    info <- .bt_fi_info(core)
    if(!is.null(info) && is.null(info$budget) && info$joint$omega > 0){
      member <- info$joint$ordinary[[info$term]]
      nodes <- member$node
      terms <- info$term
      owner <- member$owner
    }else if(is.prior.R2_budget(core) && !is.null(core$gates$dilution)){
      member <- NULL
      nodes <- .bt_R2_core_nodes(core)$open
      terms <- core$gates$gated
      owner <- core$total_name
    }else next
    for(i in seq_along(chains)){
      chain <- chains[[i]]
      if(!all(nodes %in% colnames(chain))) next
      open <- as.matrix(chain)[, nodes, drop = FALSE]
      if(!is.null(member$presence)) open[, 1L] <- member$presence[open[, 1L]]
      rows[[length(rows) + 1L]] <- data.frame(
        budget = owner, term = .bt_inline_display(gsub("__xXx__", ":", terms, fixed = TRUE)),
        chain = i, occupancy = colMeans(open), transitions = colSums(open[-1L, , drop = FALSE] !=
          open[-nrow(open), , drop = FALSE]), row.names = NULL
      )
    }
  }
  if(length(rows)) do.call(rbind, rows)
}
