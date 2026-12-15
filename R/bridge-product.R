# Product-space active-coordinate mixture bridge sampling.
# Each discrete model state m = (gate events, active mixture choices, optional
# domain branch) defines its own active continuous subspace X_m (possibly 0-D
# for pure point states). Training draws fit per-state Gaussian proposals over
# the covered support S; uncovered held-out rows remain on the full unbroken
# chain timeline with g = 0 so the bridge identity and MCSE stay exact.

.bridge_validate_discrete <- function(discrete, n_rows) {
  if (is.null(discrete)) return(NULL)
  if (!is.list(discrete) || is.null(discrete$state) || is.null(discrete$log_prior)) {
    .bridge_error("A discrete product-space specification requires 'state' and 'log_prior'.")
  }
  state <- as.character(discrete$state)
  if (length(state) != n_rows || anyNA(state) || any(!nzchar(state))) {
    .bridge_error("Discrete state labels must align with all posterior draws.")
  }
  lp <- discrete$log_prior
  if (!is.numeric(lp) || !length(lp) || is.null(names(lp)) || anyNA(names(lp)) ||
      anyDuplicated(names(lp)) || any(!is.finite(lp) | lp > 1e-10)) {
    .bridge_error("Supply finite named log prior probabilities for every discrete state.")
  }
  peak <- max(lp)
  total <- exp(peak + log(sum(exp(lp - peak))))
  if (!is.finite(total) || abs(total - 1) > 1e-5) {
    .bridge_error("Discrete state prior probabilities must sum to one.")
  }
  if (!all(unique(state) %in% names(lp))) {
    .bridge_error("Observed discrete state is missing from declared log_prior.")
  }
  if (!is.null(discrete$extra) && !is.function(discrete$extra)) {
    .bridge_error("Discrete extra coordinate builder must be a function.")
  }
  list(state = state, log_prior = lp, extra = discrete$extra)
}

.bridge_discrete_partition <- function(fit, discrete) {
  model <- fit$model
  n <- nrow(fit$events)
  gate_names <- names(model$gates)
  mix_ids <- names(model$mixtures)

  gate_mat <- if (length(gate_names)) fit$events[, gate_names, drop = FALSE] else matrix(logical(0), n, 0L)
  inc <- if (length(gate_names)) model$inclusion[gate_names] else numeric(0)
  log_prior_gate <- numeric(n)
  for (j in seq_along(gate_names)) {
    on <- gate_mat[, j]
    log_prior_gate <- log_prior_gate + ifelse(on, log(inc[j]), log1p(-inc[j]))
  }

  mix_mat <- matrix(0L, n, length(mix_ids), dimnames = list(NULL, mix_ids))
  log_prior_mix <- numeric(n)
  for (j in seq_along(mix_ids)) {
    id <- mix_ids[j]
    grp <- model$groups[[id]]
    is_on <- fit$events[, grp]
    has_on <- "on" %in% names(model$mixtures[[id]])
    has_off <- "off" %in% names(model$mixtures[[id]])
    if (has_on) {
      use <- is_on
      if (any(use)) {
        ch <- fit$choices[[id]]$on[use]
        mix_mat[use, j] <- ch
        log_prior_mix[use] <- log_prior_mix[use] + log(model$priors[[id]]$probability[ch])
      }
    }
    if (has_off) {
      use <- !is_on
      if (any(use)) {
        ch <- fit$choices[[id]]$off[use]
        mix_mat[use, j] <- ch
        log_prior_mix[use] <- log_prior_mix[use] + log(model$nulls[[id]]$probability[ch])
      }
    }
  }

  dom_key <- if (!is.null(discrete)) discrete$state else rep("", n)
  log_prior_dom <- if (!is.null(discrete)) unname(discrete$log_prior[dom_key]) else numeric(n)

  gate_sig <- if (length(gate_names)) {
    apply(gate_mat, 1L, function(r) paste(as.integer(r), collapse = ","))
  } else rep("", n)
  mix_sig <- if (length(mix_ids)) {
    apply(mix_mat, 1L, function(r) paste(r, collapse = ","))
  } else rep("", n)
  keys <- paste(gate_sig, mix_sig, dom_key, sep = "|")
  total_lp <- log_prior_gate + log_prior_mix + log_prior_dom

  uniq <- unique(keys)
  first_row <- match(uniq, keys)
  descriptors <- setNames(lapply(seq_along(uniq), function(idx) {
    i <- first_row[idx]
    list(
      key = uniq[idx],
      gate_on = if (length(gate_names)) setNames(as.logical(gate_mat[i, ]), gate_names) else logical(0),
      mix_choice = if (length(mix_ids)) setNames(as.integer(mix_mat[i, ]), mix_ids) else integer(0),
      domain_key = dom_key[i],
      log_prior = total_lp[i]
    )
  }), uniq)

  list(keys = keys, descriptors = descriptors,
       gate_mat = gate_mat, mix_mat = mix_mat, dom_key = dom_key)
}

# Enumerate all declared discrete model states (gates x scalar mixtures x domain
# states) up to max_states so exact 0-D ensembles and unvisited-axis checks can
# inspect the complete declared state space.
.bridge_declared_states <- function(fit, discrete, max_states = 256L) {
  model <- fit$model
  gate_names <- names(model$gates)
  mix_ids <- names(model$mixtures)
  inc <- if (length(gate_names)) model$inclusion[gate_names] else numeric(0)
  dom_names <- if (!is.null(discrete)) names(discrete$log_prior) else ""
  dom_lp <- if (!is.null(discrete)) unname(discrete$log_prior) else 0

  # Compute exact total declared state count without blowing up memory.
  total <- length(dom_names)
  n_gate_combos <- if (length(gate_names) <= 20L) as.integer(2L^length(gate_names)) else NA_integer_
  if (is.na(n_gate_combos) || total * as.numeric(n_gate_combos) > max_states) {
    # Still compute exact total when feasible for reporting.
    approx_total <- if (length(gate_names) <= 30L) length(dom_names) * (2^length(gate_names)) else Inf
    return(list(total = approx_total, descriptors = NULL))
  }

  # Expand gates first.
  states <- list(list(gate_on = logical(0), mix_choice = integer(0), domain_key = "", log_prior = 0))
  for (g in gate_names) {
    p_on <- inc[[g]]
    next_states <- vector("list", 2L * length(states))
    idx <- 0L
    for (st in states) {
      for (val in c(FALSE, TRUE)) {
        idx <- idx + 1L
        ns <- st
        ns$gate_on <- c(st$gate_on, setNames(val, g))
        ns$log_prior <- st$log_prior + (if (val) log(p_on) else log1p(-p_on))
        next_states[[idx]] <- ns
      }
    }
    states <- next_states
    if (length(states) > max_states) return(list(total = Inf, descriptors = NULL))
  }

  # Expand active scalar mixtures conditional on each gate pattern.
  for (id in mix_ids) {
    grp <- model$groups[[id]]
    next_states <- list()
    for (st in states) {
      is_on <- if (grp %in% names(st$gate_on)) st$gate_on[[grp]] else TRUE
      raw_law <- if (is_on) model$priors[[id]] else model$nulls[[id]]
      if (inherits(raw_law, "bt_mixture")) {
        probs <- raw_law$probability
        for (ch in seq_along(probs)) {
          ns <- st
          ns$mix_choice <- c(st$mix_choice, setNames(as.integer(ch), id))
          ns$log_prior <- st$log_prior + log(probs[ch])
          next_states[[length(next_states) + 1L]] <- ns
        }
      } else {
        ns <- st
        ns$mix_choice <- c(st$mix_choice, setNames(0L, id))
        next_states[[length(next_states) + 1L]] <- ns
      }
      if (length(next_states) > max_states) return(list(total = Inf, descriptors = NULL))
    }
    states <- next_states
  }

  # Expand domain discrete states.
  if (length(dom_names) > 1L || nzchar(dom_names[1L])) {
    next_states <- vector("list", length(states) * length(dom_names))
    idx <- 0L
    for (st in states) {
      for (di in seq_along(dom_names)) {
        idx <- idx + 1L
        ns <- st
        ns$domain_key <- dom_names[di]
        ns$log_prior <- st$log_prior + dom_lp[di]
        next_states[[idx]] <- ns
      }
    }
    states <- next_states
    if (length(states) > max_states) return(list(total = length(states), descriptors = NULL))
  }

  keys <- vapply(states, function(st) {
    gs <- if (length(gate_names)) paste(as.integer(st$gate_on[gate_names]), collapse = ",") else ""
    ms <- if (length(mix_ids)) paste(as.integer(st$mix_choice[mix_ids]), collapse = ",") else ""
    paste(gs, ms, st$domain_key, sep = "|")
  }, character(1))
  for (i in seq_along(states)) states[[i]]$key <- keys[i]
  names(states) <- keys
  list(total = length(states), descriptors = states)
}

# O(P) structural check whether every declared state in the model is 0-D (pure
# point coordinates only, no continuous parameters or structured units).
.bridge_is_all_point_model <- function(fit, integrated_auxiliary, extra, discrete) {
  model <- fit$model
  if (length(model$structured$units)) return(FALSE)
  keep_aux <- setdiff(names(model$auxiliary), integrated_auxiliary)
  if (length(keep_aux)) return(FALSE)
  if (!is.null(extra) || (!is.null(discrete) && !is.null(discrete$extra))) return(FALSE)
  is_point_law <- function(law) {
    if (is.null(law)) return(TRUE)
    if (inherits(law, "bt_mixture")) return(all(vapply(law$laws, is_point_law, logical(1))))
    identical(law$distribution, "point")
  }
  base_ids <- setdiff(names(model$priors), names(model$aliases))
  for (id in base_ids) {
    if (!is_point_law(model$priors[[id]])) return(FALSE)
    if (id %in% names(model$nulls) && !is_point_law(model$nulls[[id]])) return(FALSE)
  }
  TRUE
}

# Inspect a declared state descriptor (possibly unvisited) and return its
# continuous dimension and binding for exact (0-D) or IS-probe (>0-D) evaluation.
.bridge_inspect_declared_state <- function(fit, desc, physical, chains_raw,
                                           integrated_auxiliary, extra_all, discrete) {
  model <- fit$model
  if (length(model$structured$units)) {
    active_units <- which(vapply(model$structured$units, function(u) {
      is_on <- if (u$term %in% names(desc$gate_on)) desc$gate_on[[u$term]] else TRUE
      isTRUE(u$null) == (!is_on)
    }, logical(1)))
    if (length(active_units)) return(list(dim = 1L, bind = NULL))
  }
  bind <- tryCatch(
    .bridge_state_binding(fit, desc, integer(0), physical, chains_raw,
                          integrated_auxiliary, extra_all, discrete),
    error = function(e) NULL
  )
  if (is.null(bind)) return(list(dim = NA_integer_, bind = NULL))
  list(dim = ncol(bind$block), bind = bind)
}

# Defensive importance-sampling probe for an unvisited positive-dimensional
# declared state: mixes exact prior draws with a truncated-Normal fit to visited
# posterior draws for shared coordinates, checking both estimated mass and ESS.
.bridge_probe_unvisited_state <- function(desc, bind, target_u, physical, n_draws = 64L) {
  ids <- bind$ids
  d <- length(ids)
  if (d == 0L || !is.null(bind$mapping)) return(list(resolved = FALSE, log_mass = NA_real_, ess = 0))
  logit_ids <- names(target_u$logits)

  # Build optional visited-posterior proposals for non-logit coordinates present in physical.
  q_vis_laws <- vector("list", d)
  names(q_vis_laws) <- ids
  has_vis <- FALSE
  for (id in ids) {
    if (id %in% logit_ids || !id %in% colnames(physical)) next
    lo <- bind$lower[[id]]
    hi <- bind$upper[[id]]
    v <- physical[, id]
    v <- v[is.finite(v) & v > lo & v < hi]
    if (length(v) >= 20L) {
      mu <- mean(v)
      s <- stats::sd(v)
      if (is.finite(mu) && is.finite(s) && s > 0) {
        q_law <- tryCatch(
          prior("normal", list(mu, 1.5 * s), list(lo, hi)),
          error = function(e) NULL
        )
        if (!is.null(q_law)) {
          q_vis_laws[[id]] <- q_law
          has_vis <- TRUE
        }
      }
    }
  }

  n_vis <- if (has_vis) as.integer(n_draws / 2L) else 0L
  n_pri <- as.integer(n_draws - n_vis)
  theta <- matrix(NA_real_, nrow = n_draws, ncol = d, dimnames = list(NULL, ids))

  draw_prior_col <- function(id, n) {
    law <- bind$laws[[id]]
    vals <- bt_rng(law, n)
    if (id %in% logit_ids) {
      eps <- 1e-12
      vals <- stats::qlogis(pmin(1 - eps, pmax(eps, vals)))
    }
    vals
  }

  for (id in ids) {
    theta[seq_len(n_pri), id] <- draw_prior_col(id, n_pri)
    if (n_vis > 0L) {
      q_law <- q_vis_laws[[id]]
      idx_v <- (n_pri + 1L):n_draws
      theta[idx_v, id] <- if (!is.null(q_law)) bt_rng(q_law, n_vis) else draw_prior_col(id, n_vis)
    }
  }
  if (any(!is.finite(theta))) return(list(resolved = FALSE, log_mass = NA_real_, ess = 0))

  ll <- tryCatch(
    .bridge_callback_values(.bridge_values(theta, target_u), target_u),
    error = function(e) rep(NA_real_, n_draws)
  )
  if (anyNA(ll) || any(is.nan(ll)) || any(ll == Inf)) {
    return(list(resolved = FALSE, log_mass = NA_real_, ess = 0))
  }
  if (all(ll == -Inf)) return(list(resolved = TRUE, log_mass = -Inf, ess = as.numeric(n_draws)))

  if (n_vis == 0L) {
    log_w <- ifelse(ll == -Inf, -Inf, desc$log_prior + ll)
  } else {
    log_p <- numeric(n_draws)
    for (id in logit_ids) {
      p <- target_u$logits[[id]]$parameters
      z <- theta[, id]
      log_p <- log_p + p$alpha * stats::plogis(z, log.p = TRUE) +
        p$beta * stats::plogis(-z, log.p = TRUE) - lbeta(p$alpha, p$beta)
    }
    for (blk in target_u$blocks) {
      vals <- as.numeric(theta[, blk$ids, drop = FALSE])
      log_p <- log_p + rowSums(matrix(.law_log_density(blk$context, vals), nrow = n_draws))
    }
    log_qv <- log_p
    for (id in ids) {
      q_law <- q_vis_laws[[id]]
      if (is.null(q_law)) next
      log_qv <- log_qv - bt_log_density(bind$laws[[id]], theta[, id]) + bt_log_density(q_law, theta[, id])
    }
    if (any(!is.finite(log_p)) || any(!is.finite(log_qv))) {
      return(list(resolved = FALSE, log_mass = NA_real_, ess = 0))
    }
    w_pri <- log(n_pri / n_draws) + log_p
    w_vis <- log(n_vis / n_draws) + log_qv
    log_q <- .law_logadd(w_pri, w_vis)
    log_w <- ifelse(ll == -Inf, -Inf, desc$log_prior + log_p + ll - log_q)
  }
  if (anyNA(log_w) || any(is.nan(log_w)) || any(log_w == Inf)) {
    return(list(resolved = FALSE, log_mass = NA_real_, ess = 0))
  }
  lw_max <- max(log_w)
  if (lw_max == -Inf) return(list(resolved = TRUE, log_mass = -Inf, ess = as.numeric(n_draws)))
  w_rel <- exp(log_w - lw_max)
  log_mass <- lw_max + log(mean(w_rel))
  ess <- (sum(w_rel)^2) / sum(w_rel^2)
  list(resolved = is.finite(log_mass) && is.finite(ess) && ess >= 8, log_mass = log_mass, ess = ess)
}

# Check discrete-state exploration across chains (all declared levels + marginal
# and joint occupancy Rhat/ESS + per-axis transitions).
.bridge_discrete_diagnostics <- function(part, split, fit, discrete) {
  model <- fit$model
  gate_names <- names(model$gates)
  mix_ids <- names(model$mixtures)
  unvisited_axes <- character()
  for (g in gate_names) {
    if (length(unique(part$gate_mat[, g])) < 2L) {
      unvisited_axes <- c(unvisited_axes, g)
    }
  }
  for (j in seq_along(mix_ids)) {
    id <- mix_ids[j]
    grp <- model$groups[[id]]
    on_mask <- if (grp %in% gate_names) part$gate_mat[, grp] else rep(TRUE, nrow(part$mix_mat))
    if ("on" %in% names(model$mixtures[[id]]) && any(on_mask)) {
      n_declared <- length(model$priors[[id]]$laws)
      if (length(unique(part$mix_mat[on_mask, j])) < n_declared) {
        unvisited_axes <- c(unvisited_axes, id)
      }
    }
    if ("off" %in% names(model$mixtures[[id]]) && any(!on_mask)) {
      n_declared <- length(model$nulls[[id]]$laws)
      if (length(unique(part$mix_mat[!on_mask, j])) < n_declared) {
        unvisited_axes <- c(unvisited_axes, paste0(id, " (null)"))
      }
    }
  }
  if (!is.null(discrete) && length(discrete$log_prior) >= 2L) {
    if (length(unique(part$dom_key)) < length(discrete$log_prior)) {
      unvisited_axes <- c(unvisited_axes, "discrete")
    }
  }

  held_idx <- split$held
  held_keys <- part$keys[held_idx]
  chain <- split$chain
  uniq_chains <- unique(chain)
  count_transitions <- function(seq_vals) {
    sum(vapply(uniq_chains, function(ch) {
      s <- seq_vals[chain == ch]
      if (length(s) < 2L) 0L else sum(s[-1L] != s[-length(s)])
    }, integer(1)))
  }
  n_transitions <- count_transitions(held_keys)

  visited_held <- unique(held_keys)
  max_rhat <- 1
  min_ess <- Inf
  chain_disagreement <- FALSE
  axis_stuck <- FALSE

  check_indicator <- function(ind) {
    if (length(uniq_chains) < 2L) return(invisible(NULL))
    by_ch <- lapply(uniq_chains, function(ch) ind[chain == ch])
    ch_means <- vapply(by_ch, mean, numeric(1))
    if (max(ch_means) >= 0.10 && min(ch_means) == 0) {
      chain_disagreement <<- TRUE
    }
    p_bar <- mean(ind)
    spread <- max(ch_means) - min(ch_means)
    if ((p_bar < 0.01 || p_bar > 0.99) && spread < 0.05) return(invisible(NULL))
    n_c <- mean(vapply(by_ch, length, numeric(1)))
    W <- mean(vapply(by_ch, stats::var, numeric(1)))
    B <- stats::var(ch_means) * n_c
    if (W == 0) {
      rhat <- if (B > 0) Inf else 1
    } else {
      v_hat <- ((n_c - 1) / n_c) * W + B / n_c
      rhat <- sqrt(v_hat / W)
    }
    if (rhat > max_rhat) max_rhat <<- rhat
    mcse <- tryCatch(bt_mean_mcse(ind, chain), error = function(e) NA_real_)
    v_ind <- stats::var(ind)
    ess <- if (is.finite(mcse) && mcse > 0 && v_ind > 0) v_ind / (mcse^2) else Inf
    if (ess < min_ess) min_ess <<- ess
    invisible(NULL)
  }

  # Marginal discrete axis checks (immune to joint-state dilution across neutral gates).
  for (g in gate_names) {
    vals <- as.integer(part$gate_mat[held_idx, g])
    if (length(unique(vals)) > 1L) {
      if (count_transitions(vals) == 0L) axis_stuck <- TRUE
      check_indicator(as.numeric(vals == 1L))
    }
  }
  for (j in seq_along(mix_ids)) {
    vals <- part$mix_mat[held_idx, j]
    u_vals <- unique(vals)
    if (length(u_vals) > 1L) {
      if (count_transitions(vals) == 0L) axis_stuck <- TRUE
      for (uv in u_vals) check_indicator(as.numeric(vals == uv))
    }
  }
  if (!is.null(discrete) && length(discrete$log_prior) >= 2L) {
    vals <- part$dom_key[held_idx]
    u_vals <- unique(vals)
    if (length(u_vals) > 1L) {
      if (count_transitions(vals) == 0L) axis_stuck <- TRUE
      for (uv in u_vals) check_indicator(as.numeric(vals == uv))
    }
  }

  # Joint state checks across chains.
  if (length(uniq_chains) >= 2L && length(visited_held) > 1L) {
    for (k in visited_held) {
      check_indicator(as.numeric(held_keys == k))
    }
  }

  state_mixing_adequate <- !chain_disagreement && !axis_stuck &&
    (is.finite(max_rhat) && max_rhat <= 1.15) &&
    (min_ess >= 10)
  if (length(visited_held) > 1L && n_transitions == 0L) {
    state_mixing_adequate <- FALSE
  }
  list(
    unvisited_axes = unique(unvisited_axes),
    n_transitions = as.integer(n_transitions),
    max_state_rhat = max_rhat,
    min_state_ess = if (is.finite(min_ess)) min_ess else NA_real_,
    state_mixing_adequate = state_mixing_adequate
  )
}

.bridge_state_binding <- function(fit, desc, rows, physical, chains_raw,
                                  integrated_auxiliary, extra_all, discrete) {
  model <- fit$model
  keep_aux <- !names(model$auxiliary) %in% integrated_auxiliary
  base_ids <- setdiff(names(model$priors), names(model$aliases))
  aux_ids <- names(model$auxiliary)[keep_aux]
  all_ids <- c(base_ids, aux_ids)

  if (!.valid_ids(all_ids) || !all(all_ids %in% colnames(physical))) {
    .bridge_error("Some prior coordinates have no unique source in the fitted population.")
  }

  laws <- vector("list", length(all_ids))
  names(laws) <- all_ids
  block <- physical[rows, all_ids, drop = FALSE]
  logits <- character()

  for (id in base_ids) {
    grp <- model$groups[[id]]
    is_on <- if (grp %in% names(desc$gate_on)) desc$gate_on[[grp]] else TRUE
    raw_law <- if (is_on) model$priors[[id]] else model$nulls[[id]]
    if (inherits(raw_law, "bt_mixture")) {
      ch <- desc$mix_choice[[id]]
      if (is.na(ch) || ch < 1L || ch > length(raw_law$laws)) {
        .bridge_error(paste("Unresolved mixture component for", id))
      }
      law <- raw_law$laws[[ch]]
      if (.sparse_beta(law)) {
        .bridge_error(paste0("Sparse Beta component inside scalar mixture '", id,
                             "' cannot be resolved without raw logit monitoring."))
      }
    } else {
      law <- raw_law
    }
    laws[[id]] <- law

    logit_node <- NULL
    if (is_on && id %in% names(model$logit_nodes)) {
      logit_node <- model$logit_nodes[[id]]
    } else if (id %in% names(model$branch_logits)) {
      side <- if (is_on) "on" else "off"
      logit_node <- model$branch_logits[[id]][[side]]
    }
    if (!is.null(logit_node)) {
      if (!logit_node %in% colnames(chains_raw)) {
        .bridge_error(paste("Missing monitored logit coordinate:", logit_node))
      }
      block[, id] <- chains_raw[rows, logit_node]
      logits <- c(logits, id)
    }
  }
  for (id in aux_ids) laws[[id]] <- model$auxiliary[[id]]

  extra_constants <- numeric(0)
  ext <- NULL
  if (!is.null(discrete) && !is.null(discrete$extra)) {
    ext <- discrete$extra(desc$domain_key, rows, physical)
  } else if (!is.null(extra_all)) {
    ext <- list(
      laws = extra_all$laws,
      values = extra_all$values[rows, , drop = FALSE],
      logits = extra_all$logits,
      constants = extra_all$constants
    )
  }
  if (!is.null(ext)) {
    if (!is.list(ext)) .bridge_error("Extra state builder must return a list or NULL.")
    if (length(ext$constants)) {
      if (!is.numeric(ext$constants) || !.valid_ids(names(ext$constants)) || any(!is.finite(ext$constants))) {
        .bridge_error("Extra state constants must be named finite numbers.")
      }
      extra_constants <- ext$constants
    }
    if (length(ext$laws)) {
      if (!.valid_ids(names(ext$laws)) || !is.matrix(ext$values) || !is.numeric(ext$values) ||
          nrow(ext$values) != length(rows) || !identical(colnames(ext$values), names(ext$laws)) ||
          any(names(ext$laws) %in% c(names(laws), names(model$aliases), integrated_auxiliary))) {
        .bridge_error("Extra state coordinates must align with state rows and use distinct IDs.")
      }
      if (length(ext$logits)) {
        if (!.valid_ids(ext$logits) || !all(ext$logits %in% names(ext$laws))) {
          .bridge_error("Declare state logit columns by their extra coordinate IDs.")
        }
        logits <- c(logits, ext$logits)
      }
      laws <- c(laws, ext$laws)
      block <- cbind(block, ext$values)
    }
  }

  if (!all(vapply(laws, inherits, logical(1), "bt_law"))) {
    .bridge_error("Supply one scalar law per active state coordinate.")
  }

  mapping <- NULL
  if (length(model$structured$units)) {
    active_units <- which(vapply(model$structured$units, function(u) {
      is_on <- if (u$term %in% names(desc$gate_on)) desc$gate_on[[u$term]] else TRUE
      isTRUE(u$null) == (!is_on)
    }, logical(1)))
    if (length(active_units)) {
      mapped <- .structured_bridge(model$structured, laws, block,
                                   physical[rows, , drop = FALSE],
                                   active_units = active_units)
      laws <- mapped$laws
      block <- mapped$block
      mapping <- mapped$mapping
      logits <- c(logits, mapped$logits)
    }
  }

  fixed <- vapply(laws, function(law) law$distribution == "point", logical(1))
  invisible(lapply(laws[fixed], .law_context))
  constants <- vapply(laws[fixed], function(law) law$parameters$location, numeric(1))
  for (id in names(constants)) {
    if (anyNA(block[, id]) || any(block[, id] != constants[id])) {
      .bridge_error(paste("The fitted coordinate differs from its fixed value:", id))
    }
  }
  if (length(extra_constants)) {
    if (any(names(extra_constants) %in% c(names(constants), names(laws)[!fixed]))) {
      .bridge_error("Extra state constants collide with model coordinates.")
    }
    constants <- c(constants, extra_constants)
    if (!is.null(mapping)) mapping$output <- c(mapping$output, names(extra_constants))
  }

  laws <- laws[!fixed]
  block <- block[, !fixed, drop = FALSE]
  lower <- vapply(laws, function(law) law$lower, numeric(1))
  upper <- vapply(laws, function(law) law$upper, numeric(1))
  logits <- intersect(logits, names(laws))
  for (id in logits) {
    law <- laws[[id]]
    if (!identical(law$distribution, "beta") || law$lower != 0 || law$upper != 1) {
      .bridge_error("Logit coordinates require an untruncated beta prior.")
    }
    lower[id] <- -Inf
    upper[id] <- Inf
  }
  groups <- list()
  for (id in names(laws)) {
    v <- block[, id]
    if (any(!is.finite(v) | v <= lower[id] | v >= upper[id])) {
      .bridge_error(paste("Draws cannot be transformed at the boundary of", id))
    }
    if (id %in% logits) next
    same <- which(vapply(groups, function(g) identical(laws[[g[1L]]], laws[[id]]), logical(1)))
    if (length(same)) groups[[same]] <- c(groups[[same]], id) else groups[[length(groups) + 1L]] <- id
  }
  list(block = block, lower = lower, upper = upper, constants = constants,
       laws = laws, groups = groups, mapping = mapping, logits = laws[logits],
       ids = names(laws), aliases = model$aliases, log_prior = desc$log_prior)
}

.bridge_product_estimate <- function(fit, log_likelihood, arguments, method, repetitions,
                                     maxiter, cores, silent, seed, extra,
                                     integrated_auxiliary, discrete) {
  if (!is.function(log_likelihood)) .bridge_error("Supply a joint log density function.")
  if (!is.character(method) || length(method) != 1L || !method %in% c("normal", "warp3")) {
    .bridge_error("Use the normal or warp3 proposal.")
  }
  if (!.draw_integer(repetitions, 1L) || !.draw_integer(maxiter, 1L) || !.draw_integer(cores, 1L) ||
      !(isTRUE(silent) || isFALSE(silent)) || (!is.null(seed) && !.draw_integer(seed))) {
    .bridge_error("Invalid bridge sampling controls.")
  }
  if (!is.character(integrated_auxiliary) || !is.null(dim(integrated_auxiliary)) ||
      anyDuplicated(integrated_auxiliary) || !all(integrated_auxiliary %in% names(fit$model$auxiliary))) {
    .bridge_error("Only declared auxiliary coordinates can be integrated in the likelihood.")
  }
  if (!is.null(seed)) {
    before <- get0(".Random.seed", envir = globalenv(), inherits = FALSE)
    kinds <- RNGkind()
    on.exit(.bridge_restore_rng(before, kinds), add = TRUE)
    set.seed(seed, kind = "Mersenne-Twister", normal.kind = "Inversion", sample.kind = "Rejection")
  }

  physical <- as.matrix(fit$population)
  chains_raw <- do.call(rbind, lapply(fit$execution$chains, as.matrix))
  discrete <- .bridge_validate_discrete(discrete, nrow(physical))
  extra_all <- NULL
  if (!is.null(extra)) {
    if (!is.function(extra)) .bridge_error("Supply a coordinate builder for extra bridge dimensions.")
    if (!is.null(discrete) && !is.null(discrete$extra)) {
      .bridge_error("Supply either top-level 'extra' or 'discrete$extra', not both.")
    }
    extra_all <- extra(physical)
  }

  part <- .bridge_discrete_partition(fit, discrete)
  all_point_model <- .bridge_is_all_point_model(fit, integrated_auxiliary, extra, discrete)
  enum_limit <- if (all_point_model) 4096L else 256L
  declared <- .bridge_declared_states(fit, discrete, max_states = enum_limit)
  chain <- bt_sample_info(fit$population)$chain
  split <- .bridge_split(chain)

  batch <- attr(log_likelihood, "bt_batch", exact = TRUE)
  if (!is.null(batch) && !is.function(batch)) .bridge_error("The batch likelihood must be a function.")
  cb <- .bind_bridge_callback(log_likelihood, arguments)
  batch_cb <- if (!is.null(batch)) .bind_bridge_callback(batch, arguments)

  make_target <- function(bind) {
    blocks <- lapply(bind$groups, function(ids) list(ids = ids, context = .law_context(bind$laws[[ids[1L]]])))
    list(callback = cb, batch = batch_cb, ids = bind$ids, blocks = blocks,
         constants = bind$constants, mapping = bind$mapping, logits = bind$logits,
         aliases = bind$aliases)
  }

  # When the entire declared discrete state space is small and 0-dimensional
  # (every state is a pure point model), evaluate the exact mixture evidence
  # directly over all declared states rather than relying on MCMC occupancy.
  if (!is.null(declared$descriptors) && length(declared$descriptors) > 0L) {
    inspected <- lapply(declared$descriptors, function(desc) {
      .bridge_inspect_declared_state(fit, desc, physical, chains_raw,
                                     integrated_auxiliary, extra_all, discrete)
    })
    dims <- vapply(inspected, `[[`, integer(1), "dim")
    if (!anyNA(dims) && all(dims == 0L)) {
      log_terms <- vapply(seq_along(declared$descriptors), function(idx) {
        desc <- declared$descriptors[[idx]]
        target_m <- make_target(inspected[[idx]]$bind)
        val <- .bridge_integrand(numeric(), target_m)
        if (is.na(val) || is.nan(val) || val == Inf) {
          .bridge_error("A 0-D discrete state has invalid target log density.")
        }
        if (val == -Inf) -Inf else desc$log_prior + val
      }, numeric(1))
      if (all(log_terms == -Inf)) {
        .bridge_error("Every declared 0-D discrete state has zero likelihood.")
      }
      peak <- max(log_terms)
      exact_logml <- peak + log(sum(exp(log_terms - peak)))
      return(list(
        logml = exact_logml, bridge = NULL, method = "exact", seed = seed,
        source = fit$source, integrated_auxiliary = integrated_auxiliary,
        product_space = TRUE, n_states_declared = length(declared$descriptors),
        n_states_visited = length(unique(part$keys)),
        n_states_covered = length(declared$descriptors),
        coverage_rate = 1, state_exploration_adequate = TRUE,
        success = TRUE, converged = TRUE, root_converged = TRUE,
        overlap_adequate = TRUE, sampling_adequate = TRUE,
        usable_evidence = TRUE, iteration_limit_exceeded = FALSE
      ))
    }
  }

  train_keys <- part$keys[split$training]
  train_groups <- split(split$training, train_keys)
  held_keys <- part$keys[split$held]
  held_groups <- split(seq_along(split$held), held_keys)

  state_fits <- list()
  omitted <- list()
  for (k in names(train_groups)) {
    tr_rows <- train_groups[[k]]
    desc <- part$descriptors[[k]]
    bind <- .bridge_state_binding(fit, desc, tr_rows, physical, chains_raw,
                                  integrated_auxiliary, extra_all, discrete)
    d_m <- ncol(bind$block)
    target_m <- make_target(bind)
    if (d_m == 0L) {
      val <- .bridge_integrand(numeric(), target_m)
      if (!is.finite(val)) .bridge_error("A 0-D discrete state has nonfinite target log density.")
      state_fits[[k]] <- list(dim = 0L, n_train = length(tr_rows), log_prior = desc$log_prior,
                              exact_log_target = val, bind = bind, target = target_m)
    } else if (length(tr_rows) < max(d_m + 2L, 4L)) {
      omitted[[k]] <- list(dim = d_m, n_train = length(tr_rows), reason = "insufficient_draws")
    } else {
      space_m <- tryCatch(
        .bridge_space(bind$block, bind$lower, bind$upper),
        bt_bridge_error = function(e) structure(list(error = e), class = "bt_omitted_state")
      )
      if (inherits(space_m, "bt_omitted_state")) {
        omitted[[k]] <- list(dim = d_m, n_train = length(tr_rows), reason = conditionMessage(space_m$error))
      } else {
        state_fits[[k]] <- list(dim = d_m, n_train = length(tr_rows), log_prior = desc$log_prior,
                                space = space_m, bind = bind, target = target_m)
      }
    }
  }

  if (!length(state_fits)) {
    stop(errorCondition(
      sprintf("No visited discrete state (%d in training) had sufficient full-rank draws to form a bridge proposal.",
              length(train_groups)),
      class = c("BayesTools_marglik_rank_deficiency", "BayesTools_marglik_input", "bt_bridge_error", "bt_error"),
      call = NULL, reason = "no_covered_state"
    ))
  }

  n_cov_train <- sum(vapply(state_fits, `[[`, integer(1), "n_train"))
  S_keys <- names(state_fits)
  r_vec <- vapply(state_fits, function(sf) sf$n_train / n_cov_train, numeric(1))
  for (i in seq_along(S_keys)) {
    state_fits[[S_keys[i]]]$r <- r_vec[i]
    state_fits[[S_keys[i]]]$log_r <- log(r_vec[i])
  }

  warp <- method == "warp3"
  workers <- .bridge_workers(as.integer(cores))
  if (!is.null(workers)) on.exit(parallel::stopCluster(workers), add = TRUE, after = FALSE)

  n_post <- length(split$held)
  post_scores <- numeric(n_post)
  post_covered <- logical(n_post)

  for (k in names(held_groups)) {
    pos <- held_groups[[k]]
    if (!k %in% S_keys) next
    sf <- state_fits[[k]]
    post_covered[pos] <- TRUE
    if (sf$dim == 0L) {
      post_scores[pos] <- sf$log_prior + sf$exact_log_target - sf$log_r
    } else {
      h_rows <- split$held[pos]
      desc <- part$descriptors[[k]]
      bind_h <- .bridge_state_binding(fit, desc, h_rows, physical, chains_raw,
                                      integrated_auxiliary, extra_all, discrete)
      if (!identical(bind_h$ids, sf$bind$ids)) {
        .bridge_error("Held-out state coordinates do not match training state layout.")
      }
      x_h <- bind_h$block
      z_h <- .bridge_forward(x_h, sf$space$lower, sf$space$upper)
      w_h <- .bridge_whiten(z_h, sf$space)
      sc <- .bridge_scores(w_h, z_h, x_h, sf$target, sf$space, warp, workers)
      post_scores[pos] <- sc + sf$log_prior - sf$log_r
    }
  }

  results <- lapply(seq_len(repetitions), function(rep_i) {
    if (!silent) message(sprintf("Product-space bridge sampling, repetition %d of %d.", rep_i, repetitions))
    chosen <- sample.int(length(S_keys), size = n_post, replace = TRUE, prob = r_vec)
    prop_scores <- numeric(n_post)
    for (s_idx in unique(chosen)) {
      pos <- which(chosen == s_idx)
      sf <- state_fits[[S_keys[s_idx]]]
      if (sf$dim == 0L) {
        prop_scores[pos] <- sf$log_prior + sf$exact_log_target - sf$log_r
      } else {
        ref <- matrix(stats::rnorm(length(pos) * sf$dim), nrow = length(pos), ncol = sf$dim)
        z_p <- .bridge_unwhiten(ref, sf$space)
        sc <- .bridge_scores(ref, z_p, NULL, sf$target, sf$space, warp, workers)
        prop_scores[pos] <- sc + sf$log_prior - sf$log_r
      }
    }
    .bridge_solve(post_scores, prop_scores, split$chain, method, maxiter, post_covered = post_covered)
  })

  all_keys <- union(names(train_groups), names(held_groups))
  state_summary <- data.frame(
    state = all_keys,
    dim = vapply(all_keys, function(k) {
      if (k %in% S_keys) state_fits[[k]]$dim else if (k %in% names(omitted)) omitted[[k]]$dim else NA_integer_
    }, integer(1)),
    n_train = vapply(all_keys, function(k) length(train_groups[[k]]), integer(1)),
    n_held = vapply(all_keys, function(k) length(held_groups[[k]]), integer(1)),
    covered = all_keys %in% S_keys,
    proposal_weight = vapply(all_keys, function(k) if (k %in% S_keys) state_fits[[k]]$r else 0, numeric(1)),
    log_prior = vapply(all_keys, function(k) part$descriptors[[k]]$log_prior, numeric(1)),
    row.names = NULL
  )

  columns <- lapply(names(results[[1L]]), function(field) {
    vapply(results, "[[", results[[1L]][[field]], field, USE.NAMES = FALSE)
  })
  names(columns) <- names(results[[1L]])
  info <- .bridge_repetitions(columns, repetitions, maxiter)

  # Discrete-state exploration, completeness audit over unvisited declared states,
  # and between-chain agreement diagnostics. Inspect EVERY unvisited declared
  # state (exact for 0-D; defensive IS probe + ESS check for >0-D) independently
  # of marginal axis traversal, and refuse certification if the declared state
  # space exceeds the audit budget while unvisited states remain.
  disc_diag <- .bridge_discrete_diagnostics(part, split, fit, discrete)
  est_med <- stats::median(columns$logml)
  unvisited_states_ok <- TRUE
  unvisited_reason <- NULL
  if (is.null(declared$descriptors)) {
    if (!is.finite(declared$total) || length(all_keys) < declared$total) {
      unvisited_states_ok <- FALSE
      unvisited_reason <- "budget"
    }
  } else {
    unvisited_keys <- setdiff(names(declared$descriptors), all_keys)
    if (length(unvisited_keys)) {
      inspected_u <- lapply(declared$descriptors[unvisited_keys], function(desc) {
        .bridge_inspect_declared_state(fit, desc, physical, chains_raw,
                                       integrated_auxiliary, extra_all, discrete)
      })
      u_log_masses <- numeric(length(unvisited_keys))
      for (idx in seq_along(unvisited_keys)) {
        desc <- declared$descriptors[[unvisited_keys[idx]]]
        info_u <- inspected_u[[idx]]
        if (is.na(info_u$dim) || is.null(info_u$bind)) {
          unvisited_states_ok <- FALSE
          unvisited_reason <- "unresolved"
          break
        }
        target_u <- make_target(info_u$bind)
        if (info_u$dim == 0L) {
          val <- tryCatch(.bridge_integrand(numeric(), target_u), error = function(e) NA_real_)
          if (is.na(val) || is.nan(val) || val == Inf) {
            unvisited_states_ok <- FALSE
            unvisited_reason <- "unresolved"
            break
          }
          u_log_masses[idx] <- if (val == -Inf) -Inf else desc$log_prior + val
        } else {
          probe <- .bridge_probe_unvisited_state(desc, info_u$bind, target_u, physical, n_draws = 64L)
          if (!isTRUE(probe$resolved)) {
            unvisited_states_ok <- FALSE
            unvisited_reason <- "unresolved"
            break
          }
          u_log_masses[idx] <- probe$log_mass
        }
      }
      if (unvisited_states_ok && any(u_log_masses > -Inf)) {
        u_peak <- max(u_log_masses)
        u_lse <- u_peak + log(sum(exp(u_log_masses - u_peak)))
        if (!is.finite(est_med) || (u_lse - est_med) >= log(1e-6)) {
          unvisited_states_ok <- FALSE
          unvisited_reason <- "mass"
        }
      }
    }
  }
  axis_exploration_adequate <- !length(disc_diag$unvisited_axes) || unvisited_states_ok
  state_exploration_adequate <- axis_exploration_adequate &&
    unvisited_states_ok &&
    isTRUE(disc_diag$state_mixing_adequate)
  if (!state_exploration_adequate) {
    columns$usable_evidence <- rep(FALSE, length(columns$usable_evidence))
    info$usable_evidence <- FALSE
    info$repetitions$usable_evidence <- rep(FALSE, nrow(info$repetitions))
    msg <- if (length(disc_diag$unvisited_axes) && !axis_exploration_adequate) {
      sprintf("Product-space bridge did not explore all levels of discrete axis: %s. Evidence marked unusable.",
              paste(disc_diag$unvisited_axes, collapse = ", "))
    } else if (identical(unvisited_reason, "budget")) {
      sprintf("Product-space bridge declared %s discrete states (%d visited), exceeding the completeness audit limit (%d). Evidence marked unusable.",
              format(declared$total, scientific = FALSE), length(all_keys), enum_limit)
    } else if (!unvisited_states_ok) {
      "Product-space bridge missed unvisited discrete state(s) carrying non-negligible or unresolved posterior mass. Evidence marked unusable."
    } else {
      "Product-space bridge chains did not mix adequately across discrete states. Evidence marked unusable."
    }
    warning(warningCondition(msg,
      class = c("BayesTools_marglik_unexplored_states", "BayesTools_marglik_sampling_adequacy",
                "bt_bridge_warning", "bt_warning"),
      call = NULL))
  }

  record <- c(columns, list(
    method = method,
    repetitions = as.integer(repetitions),
    diagnostics = info$repetitions,
    n_train = length(split$training),
    n_posterior = n_post,
    n_proposal = n_post,
    product_space = TRUE,
    n_states_declared = declared$total,
    n_states_visited = length(all_keys),
    n_states_covered = length(S_keys),
    n_state_transitions = disc_diag$n_transitions,
    unvisited_axes = disc_diag$unvisited_axes,
    max_state_rhat = disc_diag$max_state_rhat,
    min_state_ess = disc_diag$min_state_ess,
    state_exploration_adequate = state_exploration_adequate,
    coverage_rate = mean(post_covered),
    states = state_summary
  ))
  class(record) <- c("bt_bridge_result", if (repetitions == 1L) "bridge" else "bridge_list", "list")
  c(list(logml = stats::median(record$logml), bridge = record, method = method, seed = seed,
         source = fit$source, integrated_auxiliary = integrated_auxiliary,
         product_space = TRUE, n_states_declared = declared$total,
         n_states_visited = length(all_keys),
         n_states_covered = length(S_keys),
         n_state_transitions = disc_diag$n_transitions,
         unvisited_axes = disc_diag$unvisited_axes,
         state_exploration_adequate = state_exploration_adequate,
         coverage_rate = mean(post_covered),
         converged = all(record$converged), root_converged = all(record$root_converged),
         overlap_adequate = all(record$overlap_adequate)), info)
}
