# Project one independent-rate stratum onto a particular budget. Small
# components retain the weights of complete rows, summing over duplicate
# local patterns in the ordinary size calculation. For a scalar component
# det(L) is multilinear in each outside diagonal. Conditioning and summing
# over outside gates amounts to a Schur complement, adding closed/open
# odds on the diagonal of free outside gates and dropping closed ones.
.bt_fi_project <- function(case, group){

  full <- case$gates
  local <- match(group$gated, full$gated)
  rates <- unname(full$law$pi[local])
  K <- group$K
  gram <- diag(K)
  groups <- list()
  for(part in full$dilution$groups){
    ids <- part$ids
    inside <- intersect(ids, local)
    if(!length(inside)) next
    target <- match(inside, local)
    if(!is.null(part$G)){
      rows <- .bt_R2_large_component(full, part, case$fixed)
      block <- list(ids = target, G = rows$G[, match(inside, ids), drop = FALSE],
                    log_weight = rows$log_weight)
    }else{
      outside <- setdiff(ids, local)
      pin <- case$fixed[match(full$gated[outside], names(case$fixed))]
      outside <- outside[is.na(pin) | pin]
      cols <- match(inside, full$dilution$owner)
      matrix <- full$dilution$gram
      minor <- matrix[cols, cols, drop = FALSE]
      if(length(outside)){
        other <- match(outside, full$dilution$owner)
        residual <- matrix[other, other, drop = FALSE]
        odds <- exp(-.bt_R2_large_log_odds(full)[outside])
        odds[full$gated[outside] %in% names(case$fixed)] <- 0
        diag(residual) <- diag(residual) + odds
        minor <- minor - crossprod(forwardsolve(t(chol(residual)), matrix[other, cols, drop = FALSE]))
      }
      gram[target, target] <- minor
      block <- list(ids = target)
      if(length(target) <= .bt_R2_dilution_max_gates){
        block$G <- .bt_R2_dilution_gate_matrix(length(target))
        block$log_weight <- vapply(seq_len(nrow(block$G)), function(i){
          active <- block$G[i, ]
          if(!any(active)) return(0)
          .bt_R2_large_log_det(minor[active, active, drop = FALSE]) +
            sum(.bt_R2_large_log_odds(full)[inside[active]])
        }, numeric(1))
      }
    }
    groups[[length(groups) + 1L]] <- block
  }
  gates <- list(K = K, gated = group$gated, all_gated = group$all_gated, truncated = FALSE,
                law = list(type = "fixed", pi = rates, pi_closed = 1 - rates),
                dilution = list(mode = "active", name = full$dilution$name, omega = full$dilution$omega,
                                groups = groups, owner = seq_len(K), gram = gram, keep_size = TRUE))
  fixed <- case$fixed[intersect(group$gated, names(case$fixed))]
  gates$dilution$log_Z <- .bt_R2_log_sum(.bt_R2_large_sizes(gates, fixed)$log_mass)
  list(fixed = fixed, gates = gates, log_prob = case$log_prob)
}

.bt_fi_large_budget <- function(layout, name){

  table <- list(mode = "active", name = name, omega = layout$omega, log_Z = 0,
                multipliers = layout$multipliers)
  if(!length(layout$cases)) return(table)
  group <- layout$groups[[name]]
  slab <- vapply(layout$cases, function(case) is.null(group$spike) || case$B[[name]], logical(1))
  project <- function(cases){
    log_sum <- .bt_R2_log_sum(vapply(cases, `[[`, numeric(1), "log_prob"))
    lapply(cases, function(case){
      case$log_prob <- case$log_prob - log_sum
      .bt_fi_project(case, group)
    })
  }
  table$pieces <- project(layout$cases[slab])
  if(any(!slab)) table$off_pieces <- project(layout$cases[!slab])
  table$groups <- list()
  table
}

.bt_fi_sizes <- function(gates, fixed = NULL, draws = FALSE, off = FALSE){

  pieces <- if(off) gates$dilution$off_pieces else gates$dilution$pieces
  out <- list(log_mass = rep(-Inf, gates$K + 1L), pieces = list())
  for(piece in pieces){
    pinned <- .bt_fi_pin(piece, fixed)
    if(is.null(pinned)) next
    sizes <- .bt_R2_large_sizes(piece$gates, pinned$fixed, draws)
    sizes$log_mass <- sizes$log_mass + piece$log_prob - piece$gates$dilution$log_Z
    out$log_mass <- .bt_R2_log_add(out$log_mass, sizes$log_mass)
    if(draws) out$pieces[[length(out$pieces) + 1L]] <- sizes
  }
  out
}

.bt_fi_piece_draws <- function(sizes, n){

  # A further total event may have excluded the empty or nonempty sizes.
  pieces <- lapply(sizes$pieces, function(piece){
    piece$log_mass[!is.finite(sizes$log_mass)] <- -Inf
    piece
  })
  selected <- .bt_R2_large_sample(vapply(pieces, function(piece) .bt_R2_log_sum(piece$log_mass), numeric(1)), n)
  G <- matrix(0, n, length(sizes$log_mass) - 1L)
  for(i in unique(selected)){
    rows <- selected == i
    G[rows, ] <- .bt_R2_large_raw_draws(pieces[[i]], sum(rows))
  }
  G
}

.bt_fi_states <- function(core, fixed, target, concentrations, allow, log_mass){

  gates <- core$gates
  states <- list(s = numeric(), A = numeric(), units = numeric(), terms = numeric(), prob = numeric())
  empty <- 0
  for(piece in gates$dilution$pieces){
    pinned <- .bt_fi_pin(piece, fixed)
    if(is.null(pinned)) next
    local <- core
    local$gates <- piece$gates
    local$gates$spike <- gates$spike
    part <- .bt_R2_large_states(local, pinned$fixed, target, concentrations, allow, log_mass - piece$log_prob)
    empty <- empty + part$empty
    if(length(part$prob)){
      states <- .bt_R2_states_merge(Map(c, states, part[names(states)]),
                                    identical(gates$law$type, "shared"), core)
    }
  }
  states$empty <- empty
  states$off <- if(allow[["off"]]) exp(log(.bt_R2_spike_off(gates)) - log_mass) else 0
  states
}
