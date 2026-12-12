# Active-Gram formula laws -----------------------------------------------
# Within a protected stratum, a closed budget contributes an identity block
# for its auxiliary gates. Always-active slab columns contribute their own
# determinant as well as a Schur complement on the remaining columns.
.bt_fi_stratum <- function(layout, geometry, B){

  active <- stats::setNames(rep(TRUE, length(geometry$gated)), geometry$gated)
  log_spike <- 0
  for(name in names(B)){
    group <- layout$groups[[name]]
    active[group$terms] <- B[[name]]
    log_spike <- log_spike + log(if(B[[name]]) group$spike$p else .bt_R2_spike_off(group))
  }
  K <- length(layout$gated)
  raw <- geometry$owner <= K
  fixed <- !raw & active[geometry$owner]
  gram <- geometry$gram[raw, raw, drop = FALSE]
  log_weight <- 0
  if(any(fixed)){
    factor <- chol(geometry$gram[fixed, fixed, drop = FALSE])
    log_weight <- 2 * layout$omega * sum(log(diag(factor)))
    gram <- gram - crossprod(forwardsolve(t(factor), geometry$gram[fixed, raw, drop = FALSE]))
  }
  closed <- !active[geometry$owner[raw]]
  gram[closed, ] <- 0
  gram[, closed] <- 0
  diag(gram)[closed] <- 1
  list(B = B, log_spike = log_spike, log_weight = log_weight,
       table = list(name = layout$id, mode = "active", omega = layout$omega,
                    owner = geometry$owner[raw], gram = gram))
}

# A configuration probability is a polynomial of degree K in the rate
# shared by its K terms. The Gauss-Jacobi rule of order ceiling((K+1)/2)
# integrates it exactly. Integrate each owner's own rate independently.
# For nonempty restrictions partition by the first included gate, avoiding
# subtraction of the all-closed probability from a nearly equal determinant.
.bt_fi_cases <- function(layout, geometry){

  K <- length(layout$gated)
  J <- length(layout$protected)
  counts <- vapply(layout$groups, function(group){
    n <- if(identical(group$law$type, "shared")) ceiling((group$K + 1) / 2) else 1
    n * if(group$truncated) group$K else 1
  }, numeric(1))
  if(2^J * prod(counts) > .bt_R2_law_max_states) return(NULL)
  B <- .bt_R2_dilution_gate_matrix(J)
  colnames(B) <- layout$protected
  rates <- list(list(pi = stats::setNames(numeric(K), layout$gated), log_weight = 0))
  patterns <- list(logical())
  log_nonempty <- 0
  for(group in layout$groups){
    if(!group$K) next
    if(identical(group$law$type, "shared")){
      rule <- .prior_ordered_beta_rule(ceiling((group$K + 1) / 2), group$law$a, group$law$b)
      if(any(!is.finite(rule$u) | rule$u <= 0 | rule$u >= 1)) return(NULL)
      rates <- do.call(c, lapply(rates, function(rate){
        lapply(seq_along(rule$w), function(i){
          rate$pi[group$gated] <- rule$u[i]
          rate$log_weight <- rate$log_weight + log(rule$w[i])
          rate
        })
      }))
    }else{
      rates <- lapply(rates, function(rate){
        rate$pi[group$gated] <- group$law$pi
        rate
      })
    }
    if(group$truncated){
      log_nonempty <- log_nonempty + log(.bt_R2_gate_nonempty_probability(group))
      patterns <- do.call(c, lapply(patterns, function(mask){
        lapply(seq_len(group$K), function(j){
          c(mask, stats::setNames(seq_len(j) == j, group$gated[seq_len(j)]))
        })
      }))
    }
  }

  normalizers <- numeric(nrow(B))
  cases <- list()
  for(i in seq_len(nrow(B))){
    stratum <- .bt_fi_stratum(layout, geometry, B[i, ])
    local <- list()
    for(rate in rates){
      gates <- list(K = K, gated = layout$gated, truncated = FALSE,
                    law = list(type = "fixed", pi = rate$pi, pi_closed = 1 - rate$pi))
      table <- stratum$table
      table$groups <- .bt_R2_large_groups(table, gates)
      if(is.null(table$groups)) return(NULL)
      gates$dilution <- table
      base <- rate$log_weight + sum(log1p(-rate$pi)) - log_nonempty + stratum$log_weight
      for(mask in patterns){
        log_Z <- .bt_R2_log_sum(.bt_R2_large_sizes(gates, mask)$log_mass)
        local[[length(local) + 1L]] <- list(B = stratum$B, gates = gates, fixed = mask,
                                          log_Z = log_Z, log_prob = base + log_Z)
      }
    }
    normalizers[i] <- .bt_R2_log_sum(vapply(local, `[[`, numeric(1), "log_prob"))
    if(!is.finite(normalizers[i])) return(NULL)
    cases <- c(cases, lapply(local, function(case){
      case$log_prob <- case$log_prob - normalizers[i] + stratum$log_spike
      case
    }))
  }
  list(cases = cases, normalizers = normalizers)
}

.bt_fi_large <- function(layout, design, X, weights){

  terms <- names(design$blocks)
  geometry <- .bt_R2_large_geometry(list(name = "selection"), list(gated = terms, K = length(terms)),
    design, X, layout$id, layout$omega, weights, geometry_only = TRUE)
  layout$mode <- "active"
  layout$replay_gram <- geometry$replay_gram
  layout$owner <- geometry$owner
  provider <- .bt_fi_cases(layout, geometry)
  layout$cases <- provider$cases
  layout$normalizers <- provider$normalizers
  nodes <- geometry$data_names
  layout$data <- stats::setNames(list(geometry$owner, geometry$gram, 0), nodes)
  flags <- layout$raw
  offset <- "1"
  if(length(layout$protected)){
    if(is.null(provider)){
      .bt_fi_stop("Formula '", layout$id, "' needs exact normalizers for its protected budget spikes. ",
        "Use at most 12 combined gates and spikes, or scalar correlated blocks with dilution one ",
        "and fewer independent rates or nonempty restrictions.", unavailable = TRUE)
    }
    prefix <- character()
    for(name in layout$protected){
      group <- layout$groups[[name]]
      b <- group$nodes$indicator
      prefix <- c(prefix, b)
      if(group$K) flags[group$gated] <- paste0(b, " * ", flags[group$gated])
      for(term in setdiff(group$terms, group$gated)) flags[[term]] <- b
    }
    name <- paste0(layout$id, "_selection_gate_offset")
    layout$data[[name]] <- 1 + provider$normalizers - min(provider$normalizers)
    index <- paste0(.JAGS_prior_number(2^(seq_along(prefix) - 1L)), " * ", prefix, collapse = " + ")
    offset <- paste0(name, "[1 + ", index, "]")
  }
  # For y=0 the Poisson likelihood is exp(-offset) D^omega. Subtracting
  # the least log normalizer keeps the rate positive in every stratum.
  layout$tilt <- paste0(nodes[3L], " ~ dpois(", offset, " - ", .JAGS_prior_number(layout$omega),
    " * bt_dilution_logdet(c(", paste(flags[terms], collapse = ", "), "), ",
    nodes[1L], "[], ", nodes[2L], "[,]))\n")
  layout
}

.bt_fi_require_cases <- function(layout){

  if(!length(layout$cases)){
    .bt_fi_stop("The diluted prior of formula '", layout$id, "' has no exact probability provider for this ",
      "design or number of rate and nonempty states. Use scalar blocks with dilution one or fewer gates.",
      unavailable = TRUE)
  }
}

.bt_fi_large_draws <- function(layout, n){

  .bt_fi_require_cases(layout)
  which_case <- .bt_R2_large_sample(vapply(layout$cases, `[[`, numeric(1), "log_prob"), n)
  G <- matrix(0, n, length(layout$gated), dimnames = list(NULL, layout$gated))
  B <- matrix(0, n, length(layout$protected), dimnames = list(NULL, layout$protected))
  for(i in unique(which_case)){
    rows <- which_case == i
    case <- layout$cases[[i]]
    sizes <- .bt_R2_large_sizes(case$gates, case$fixed, draws = TRUE)
    G[rows, ] <- .bt_R2_large_raw_draws(sizes, sum(rows))
    if(ncol(B)) B[rows, ] <- rep(case$B, each = sum(rows))
  }
  list(G = G, B = B)
}

.bt_fi_pin <- function(case, flags){

  common <- intersect(names(case$fixed), names(flags))
  if(length(common) && any(case$fixed[common] != flags[common])) return(NULL)
  case$fixed[names(flags)] <- flags
  case
}

.bt_fi_reweight <- function(case){

  log_Z <- .bt_R2_log_sum(.bt_R2_large_sizes(case$gates, case$fixed)$log_mass)
  case$log_prob <- case$log_prob + log_Z - case$log_Z
  case$log_Z <- log_Z
  case
}

.bt_fi_large_probability <- function(layout, term){

  if(!length(layout$cases)) return(NA_real_)
  mass <- vapply(c(TRUE, FALSE), function(on){
    .bt_R2_log_sum(vapply(layout$cases, function(case){
      pinned <- .bt_fi_pin(case, stats::setNames(on, term))
      if(is.null(pinned)) -Inf else .bt_fi_reweight(pinned)$log_prob
    }, numeric(1)))
  }, numeric(1))
  pair <- exp(mass - max(mass))
  pair[1L] / sum(pair)
}
