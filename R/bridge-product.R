# Product-space active-coordinate mixture bridge sampling.
# Each discrete model state m = (gate events, active mixture choices, optional
# domain branch) defines its own active continuous subspace X_m (possibly 0-D
# for pure point states). Training draws fit per-state Gaussian proposals over
# the covered support S. Uncovered held-out rows contribute zero weight.
# Keep them in chain order for the first-order Monte Carlo error estimate
# conditional on the fitted proposal.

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

# Prior log probabilities of states of the events of a fit. They are the states
# of the gates, except that a closed total of a budget closes its terms.
# See bt_model_inclusion() and .gate_log_mass() for the model and derivation.
.event_log_mass <- function(model, open) {
  joint <- model$structured$budget$gate_prior
  if (is.null(joint$total)) return(.gate_log_mass(model, open))
  .gate_log_mass(model, open[, setdiff(colnames(open), joint$gates), drop = FALSE]) + log(bt_gate_probability(joint, open))
}

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Discrete prior mass of each visited model
#'
#' Groups posterior rows for `.bridge_product_estimate()`.
#'
#' @section Model and estimand of a model state:
#' A state \eqn{m=(g,c,d)} specifies the sampled gates, active mixture
#' choices and optional domain branch. For gate law \eqn{P_G}, independent
#' component choices conditional on gates and independent branch law \eqn{P_D},
#' \deqn{\pi_m=P_G(g)P_D(d)\prod_{j\in J(g)}P(C_j=c_j\mid g).}
#' Here \eqn{J(g)} indexes the mixtures selected on either side of the gates.
#'
#' @section Derivation:
#' 1. `.gate_log_mass()` supplies `log_prior_gate` at each distinct pattern,
#'    using joint gate probabilities where declared.
#' 2. Select the on or off component probability for `log_prior_mix`. Other
#'    branches integrate to one. Add `log_prior_dom` to obtain `total_lp`.
#' 3. Group identical triples by `keys` and retain one descriptor per triple.
#'
#' @section What must not change:
#' Use the declared prior even for seldom visited states. Inactive component
#' indices do not distinguish states. Keep sampled gate patterns before any
#' collapse for reporting.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' * `tests/testthat/test-product-space-bridge.R`
#' * `tests/testthat/test-gate-prior.R`
#'
#' @param fit Fitted product model and aligned event and choice rows.
#' @param discrete Domain states and their prior, if present.
#' @return Row keys, distinct descriptors and the three discrete coordinate arrays.
#' @noRd
.bridge_discrete_partition <- function(fit, discrete) {
  model <- fit$model
  n <- nrow(fit$events)
  gate_names <- names(model$gates)
  mix_ids <- names(model$mixtures)

  gate_mat <- if (length(gate_names)) fit$events[, gate_names, drop = FALSE] else matrix(logical(0), n, 0L)
  visited <- unique(gate_mat)
  code <- function(x) apply(x, 1L, function(r) paste(as.integer(r), collapse = ""))
  log_prior_gate <- if (length(gate_names)) .event_log_mass(model, visited)[match(code(gate_mat), code(visited))] else numeric(n)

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

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Size and support of the declared state space
#'
#' Counts positive-prior states for the completeness check in `.bridge_product_estimate()`.
#'
#' @section Model and estimand of the number of states:
#' With state law as in `.bridge_discrete_partition()`, let \eqn{K_j(g)}
#' count positive component choices for coordinate \eqn{j} at gate pattern
#' \eqn{g}, one for an ordinary law. For \eqn{D} domain levels the target is
#' \deqn{N=D\sum_{g:P_G(g)>0}\prod_j K_j(g).}
#'
#' @section Derivation:
#' 1. Multiply `exact_total` by ungated counts. For each gate form products
#'    \eqn{a_i,b_i} of the on and off counts (`gate_on_mult`, `gate_off_mult`).
#'    Independent gates contribute \eqn{a_i I(p_i>0)+b_i I(p_i<1)}.
#' 2. For a joint table sum only positive cells. With unit multiplicities
#'    `joint$size` counts patterns per cell. For individual configurations
#'    `.gate_sums()` implements
#'    \deqn{\prod_i b_i\exp\left[\sum_{i:g_i=1}\log(a_i/b_i)\right].}
#'    A separate total gate multiplies each half by its own branch count.
#'    With exchangeable gates and multiple choices the preliminary count
#'    uses independent reference probabilities and can include forbidden patterns.
#' 3. Within `max_states` expand gates, filter by the joint mass, then
#'    expand active components and domain levels. Return the actual length.
#'    Above budget the reported count and audit use the preliminary value.
#'
#' @section What must not change:
#' The count for a constrained law must exclude forbidden patterns. Training
#' frequencies cannot establish how many patterns the prior admits.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' * `tests/testthat/test-gate-prior.R`
#' * `tests/testthat/test-product-space-bridge.R`
#'
#' @param fit Fitted model with gate and mixture declarations.
#' @param discrete Optional domain specification.
#' @param max_states Enumeration limit.
#' @return The count and, within budget, the named state descriptors.
#' @noRd
.bridge_declared_states <- function(fit, discrete, max_states = 256L) {
  model <- fit$model
  gate_names <- names(model$gates)
  mix_ids <- names(model$mixtures)
  inc <- if (length(gate_names)) model$inclusion[gate_names] else numeric(0)
  dom_names <- if (!is.null(discrete)) names(discrete$log_prior) else ""
  dom_lp <- if (!is.null(discrete)) unname(discrete$log_prior) else 0
  dom_keep <- is.finite(dom_lp)
  dom_names <- dom_names[dom_keep]
  dom_lp <- dom_lp[dom_keep]

  # Preliminary count before applying joint constraints to eligible tables:
  #   |dom| * prod_{ungated mix} n_on(id) *
  #   prod_{g in gates} (I(p_on > 0) prod_{id on g} n_on(id) + I(p_on < 1) prod_{id on g} n_off(id)).
  exact_total <- as.numeric(length(dom_names))
  gate_on_mult <- setNames(rep(1, length(gate_names)), gate_names)
  gate_off_mult <- setNames(rep(1, length(gate_names)), gate_names)
  for (id in mix_ids) {
    grp <- model$groups[[id]]
    on_law <- model$priors[[id]]
    off_law <- if (id %in% names(model$nulls)) model$nulls[[id]] else NULL
    n_on <- if (inherits(on_law, "bt_mixture")) sum(on_law$probability > 0) else 1
    n_off <- if (inherits(off_law, "bt_mixture")) sum(off_law$probability > 0) else 1
    if (grp %in% gate_names) {
      gate_on_mult[[grp]] <- gate_on_mult[[grp]] * n_on
      gate_off_mult[[grp]] <- gate_off_mult[[grp]] * n_off
    } else {
      exact_total <- exact_total * n_on
    }
    if (!is.finite(exact_total) || exact_total > 2^53) exact_total <- Inf
  }
  # A joint prior can exclude configurations of its gates.
  joints <- Filter(function(joint) !is.null(joint$stride) && all(joint$gates %in% gate_names), .gate_priors(model))
  # A closed total of a budget closes its terms and leaves one state.
  budget <- model$structured$budget$gate_prior
  closes <- !is.null(budget$total)
  table <- character()
  for (joint in joints) if (is.finite(exact_total)) {
    multiple <- any(gate_on_mult[joint$gates] != 1 | gate_off_mult[joint$gates] != 1)
    if (!multiple || !joint$exchangeable) {
      table <- c(table, joint$gates)
      count <- if (!multiple) rep_len(joint$size, joint$cells) else {
        off <- unlist(gate_off_mult[joint$terms])
        exp(.gate_sums(log(unlist(gate_on_mult[joint$terms]) / off))) * prod(off)
      }
      if (closes && identical(joint, budget)) {
        exact_total <- exact_total * (gate_off_mult[[joint$total]] + gate_on_mult[[joint$total]] * sum(count[.gate_open_cells(joint) > 0]))
      } else {
        if (!is.null(joint$total)) count <- c(gate_off_mult[[joint$total]] * count, gate_on_mult[[joint$total]] * count)
        exact_total <- exact_total * sum(count[joint$probability > 0])
      }
    }
  }
  if (closes && !budget$total %in% table) {
    table <- c(table, budget$gates)
    exact_total <- exact_total * (gate_off_mult[[budget$total]] + gate_on_mult[[budget$total]] * prod(gate_on_mult[budget$terms] + gate_off_mult[budget$terms]))
  }
  if (is.finite(exact_total)) {
    for (g in setdiff(gate_names, table)) {
      p_on <- inc[[g]]
      g_mult <- (if (p_on > 0) gate_on_mult[[g]] else 0) +
        (if (p_on < 1) gate_off_mult[[g]] else 0)
      exact_total <- exact_total * g_mult
      if (!is.finite(exact_total) || exact_total > 2^53) {
        exact_total <- Inf
        break
      }
    }
  }
  if (!is.finite(exact_total) || exact_total > max_states) {
    return(list(total = exact_total, descriptors = NULL))
  }

  # Expand gates first.
  states <- list(list(gate_on = logical(0), mix_choice = integer(0), domain_key = "", log_prior = 0))
  for (g in gate_names) {
    p_on <- inc[[g]]
    vals <- c(if (p_on < 1) FALSE, if (p_on > 0) TRUE)
    next_states <- vector("list", length(vals) * length(states))
    idx <- 0L
    for (st in states) {
      for (val in vals) {
        idx <- idx + 1L
        ns <- st
        ns$gate_on <- c(st$gate_on, setNames(val, g))
        ns$log_prior <- st$log_prior + (if (val) log(p_on) else log1p(-p_on))
        next_states[[idx]] <- ns
      }
    }
    states <- next_states
  }
  if (length(joints) || closes) {
    mass <- .event_log_mass(model, do.call(rbind, lapply(states, `[[`, "gate_on")))
    states <- Map(function(st, value) { st$log_prior <- value; st }, states, mass)[is.finite(mass)]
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
        for (ch in which(probs > 0)) {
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
    }
    states <- next_states
  }

  # Expand domain discrete states.
  if (length(dom_names) > 1L || (length(dom_names) == 1L && nzchar(dom_names[1L]))) {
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
# See `.bridge_product_estimate()` for the model and derivation.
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

# Inspect a declared state for exact evaluation when a binding is available.
# See `.bridge_state_binding()` for the model and derivation.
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

# Check discrete-state exploration across chains (all declared levels + marginal
# and joint occupancy Rhat/ESS + per-axis transitions).
# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Exploration of discrete posterior states
#'
#' Checks the held-out chains for `.bridge_product_estimate()`.
#'
#' @section Model and estimand of state occupancy and mixing:
#' For posterior states \eqn{M_t} and a level or joint state event \eqn{E},
#' the occupancy is \eqn{P(M_t\in E\mid y)=E[I(M_t\in E)\mid y]}.
#' The target calibration of the mixing thresholds is Not stated.
#'
#' @section Derivation:
#' 1. Check visited levels on all draws. On held-out rows count changes
#'    between successive keys within each chain. Flag a varying axis with
#'    no within-chain changes. Inspect gate-on indicators, individual component
#'    codes, domain levels and full keys for varying states.
#' 2. For multiple chains compute indicator means \eqn{u_j}. Flag a zero
#'    against any mean at least 0.10. Skip the remaining checks for pooled
#'    occupancy outside \eqn{[0.01,0.99]} with range below 0.05.
#' 3. For equal chain length \eqn{n}, let \eqn{W} average the within-chain
#'    sample variances and \eqn{B=n\,\mathrm{var}(u_j)}. Compare estimated
#'    marginal and within-chain variances and match the mean error to iid draws.
#'    \deqn{\widehat R=\sqrt{[(n-1)W+B]/(nW)},\qquad \mathrm{ESS}=\mathrm{var}(I)/\mathrm{MCSE}(\bar I)^2.}
#'    Use `bt_mean_mcse()` on the full indicator timeline. Zero within
#'    variance gives infinity if means differ, one otherwise. Ignore
#'    unavailable or zero errors in the minimum.
#' 4. Require no disagreement or stuck axis, at least one transition if
#'    multiple keys occur, `max_rhat` at most 1.15 and `min_ess` at least 10.
#'    The maximum starts at one. An empty minimum passes and is reported as missing.
#'
#' @section What must not change:
#' Marginal checks remain necessary when joint keys are rare. The occupancy
#' ratio here differs from the corrected diagnostic in `bt_chain_stats()`.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' * `tests/testthat/test-astra-final-fixes.R`
#' * `tests/testthat/test-product-space-bridge.R`
#'
#' @param part Row partition.
#' @param split Held-out indices and chain labels.
#' @param fit,discrete Model and domain declarations.
#' @return Unvisited axes, transitions, worst occupancy diagnostics and mixing flag.
#' @noRd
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

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Integration measure within one state
#'
#' Selects the free coordinates used by `.bridge_log_target()` and the proposal.
#'
#' @section Model and estimand of conditional state evidence:
#' Given state \eqn{m}, let \eqn{x} contain its independent continuous
#' sources, \eqn{a_m} its point values and \eqn{h_m} the map to physical coefficients.
#' The conditional marginal likelihood is
#' \deqn{Z_m=\int L_m(y\mid h_m(x,a_m))\prod_j\pi_{jm}(x_j)\,dx.}
#' The likelihood includes the normalized integral over any removed auxiliaries.
#'
#' @section Derivation:
#' 1. Resolve each gate and mixture component before choosing its law. Bind
#'    non-aliased sources and retained auxiliaries to `block`. Append the
#'    domain coordinates and use the active structured units to recover
#'    independent primitives.
#' 2. Integrating a point law evaluates the integrand at its location.
#'    Move those columns into `constants`. Restore monitored beta logits
#'    from `chains_raw` and give them real bounds. Their densities include
#'    the logistic Jacobian in `.bridge_log_target()`. Logits require an
#'    untruncated beta law. Binding fails for a missing declared monitor
#'    or a sparse beta in a scalar mixture, which lacks the raw logit.
#' 3. Batch matching scalar laws in `groups` without changing the product.
#'    `.bridge_inspect_declared_state()` binds zero rows to count
#'    free columns. For active structured units it returns dimension one
#'    without a binding, which can hide a point state and prevents the
#'    audit from calling `state_log_evidence` for an unvisited state.
#'
#' @section What must not change:
#' Fixing a gate does not imply a point null. A continuous null still
#' needs its own density. Keep the discrete mass outside \eqn{Z_m}.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' * `tests/testthat/test-product-space-bridge.R`
#' * `tests/testthat/test-structured-bridge.R`
#'
#' @param fit,desc Fitted model and state descriptor.
#' @param rows Selected row indices.
#' @param physical,chains_raw Physical and monitored draw matrices.
#' @param integrated_auxiliary IDs marginalized by the callback.
#' @param extra_all,discrete Additional coordinates and optional domain specification.
#' @return State coordinates, laws, bounds, reconstruction rules and log state mass.
#' @noRd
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
  budget <- model$structured$budget
  present <- if (!is.null(budget)) .budget_open(budget, desc$gate_on)
  block <- physical[rows, all_ids, drop = FALSE]
  logits <- character()

  for (id in base_ids) {
    grp <- model$groups[[id]]
    is_on <- if (grp %in% names(desc$gate_on)) desc$gate_on[[grp]] else TRUE
    raw_law <- if (id %in% budget$ids && !present[[model$priors[[id]]$part]]) prior("point", list(0)) else
      if (is_on) model$priors[[id]] else model$nulls[[id]]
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
    if (id %in% logits || inherits(laws[[id]], "budget_law")) next
    same <- which(vapply(groups, function(g) identical(laws[[g[1L]]], laws[[id]]), logical(1)))
    if (length(same)) groups[[same]] <- c(groups[[same]], id) else groups[[length(groups) + 1L]] <- id
  }
  list(block = block, lower = lower, upper = upper, constants = constants,
       laws = laws, groups = groups, mapping = mapping, logits = laws[logits],
       ids = names(laws), aliases = model$aliases, log_prior = desc$log_prior,
       budget = .bridge_budget(model, desc$gate_on))
}

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Marginal likelihood over a union of model states
#'
#' Fits a mixture proposal for `bt_bridge()` or sums an entirely discrete model.
#'
#' @section Model and estimand of product-space evidence:
#' Let \eqn{\pi_m} be the mass from `.bridge_discrete_partition()` and
#' \eqn{f_m(x)=L_m(y\mid x)\pi(x\mid m)} the joint density within state
#' \eqn{m} on its active coordinates. Integrate with counting measure over
#' states and the appropriate volume measure within each state.
#' \deqn{Z=\sum_m\pi_m Z_m,\qquad Z_m=\int f_m(x)\,dx,\qquad p(m,x\mid y)=\pi_m f_m(x)/Z.}
#'
#' @section Derivation:
#' 1. If inspection binds every enumerated state with zero free columns,
#'    evaluate \eqn{Z_m} at its constants, including unvisited states.
#'    For \eqn{t_m=\log\pi_m+\log Z_m} and \eqn{a=\max_m t_m}, return
#'    \eqn{a+\log\sum_m e^{t_m-a}}. Zero likelihood contributes zero
#'    unless all likelihoods vanish, in which case evaluation fails.
#'    Fixed structured effects can miss this exact sum (see `.bridge_state_binding()`).
#' 2. Otherwise each training point state must have finite log likelihood.
#'    Keep these states and successful continuous fits from
#'    `.bridge_space()` with at least \eqn{\max(d_m+2,4)} rows
#'    in dimension \eqn{d_m}. For this set \eqn{S} use training counts
#'    \eqn{n_m} to form `r_vec` and proposal
#'    \deqn{r_m=n_m/\sum_{k\in S}n_k,\qquad q(m,w)=r_m\phi_{d_m}(w),\quad m\in S.}
#' 3. In both samples add \eqn{\log\pi_m-\log r_m} to `.bridge_scores()`.
#'    In zero dimensions use \eqn{\log Z_m} for the within-state score.
#'    Outside \eqn{S}, \eqn{q=0}. Keep those held-out rows with
#'    `post_covered` false. The common integral in `solve_bridge_core()`
#'    then cancels on the overlap while the posterior still normalizes by
#'    the full \eqn{Z}.
#' 4. Draw as many proposals as held-out rows per repetition. Reuse the
#'    posterior scores and take the median log estimate `est_med`.
#' 5. Audit states never visited in either split. Within the enumeration
#'    limit (4096 for recognized point models, 256 otherwise), sum their
#'    masses using point likelihoods or available exact conditional evidences.
#'    Require \eqn{\sum_{m\ \mathrm{unvisited}}\pi_m Z_m < 10^{-6}\exp(\mathrm{est\_med})}.
#'    Unresolved bindings fail. Above budget require a finite declared
#'    count matching the visited count. Also require adequate mixing from
#'    `.bridge_discrete_diagnostics()`.
#'
#' @section What must not change:
#' The audit can veto use. Its evidence terms are never added to the sampled
#' estimate. Training coverage, visitation and prior support are distinct.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' * `tests/testthat/test-product-space-bridge.R`
#' * `tests/testthat/test-gate-prior.R`
#' * `tests/testthat/test-astra-final-fixes.R`
#' * `tests/testthat/test-maths-evidence.R`
#'
#' @param fit Fitted posterior source.
#' @param log_likelihood,arguments Joint log likelihood and extra arguments.
#' @param method,repetitions,maxiter Proposal method, repetition count and root budget.
#' @param cores,silent,seed Evaluation workers, progress control and proposal seed.
#' @param extra,integrated_auxiliary Added coordinates and IDs already marginalized.
#' @param discrete Optional domain branch information.
#' @param state_log_evidence Optional exact log evidence conditional on an unvisited state.
#' @return Log evidence, bridge record if sampled, state counts and adequacy checks.
#' @noRd
.bridge_product_estimate <- function(fit, log_likelihood, arguments, method, repetitions,
                                     maxiter, cores, silent, seed, extra,
                                     integrated_auxiliary, discrete,
                                     state_log_evidence = NULL) {
  if (!is.function(log_likelihood)) .bridge_error("Supply a joint log density function.")
  if (!is.null(state_log_evidence) && !is.function(state_log_evidence)) {
    .bridge_error("Supply a function for 'state_log_evidence'.")
  }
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
         aliases = bind$aliases, budget = bind$budget)
  }

  # Sum exactly when inspection identifies every declared state as a point.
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

  # Audit unvisited states using their bindings and, for continuous states,
  # the exact evidence callback. Above budget compare visited and declared counts.
  disc_diag <- .bridge_discrete_diagnostics(part, split, fit, discrete)
  est_med <- stats::median(columns$logml)
  unvisited_states_ok <- TRUE
  unvisited_reason <- NULL
  if (is.null(declared$descriptors)) {
    if (!is.finite(declared$total) || length(all_keys) != declared$total) {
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
        if (info_u$dim > 0L) {
          val <- if (is.function(state_log_evidence)) {
            tryCatch(state_log_evidence(desc), error = function(e) NA_real_)
          } else NA_real_
          if (!is.numeric(val) || length(val) != 1L || is.na(val) || is.nan(val) || val == Inf) {
            unvisited_states_ok <- FALSE
            unvisited_reason <- "unvisited_continuous"
            break
          }
          u_log_masses[idx] <- if (val == -Inf) -Inf else desc$log_prior + val
          next
        }
        target_u <- make_target(info_u$bind)
        val <- tryCatch(.bridge_integrand(numeric(), target_u), error = function(e) NA_real_)
        if (is.na(val) || is.nan(val) || val == Inf) {
          unvisited_states_ok <- FALSE
          unvisited_reason <- "unresolved"
          break
        }
        u_log_masses[idx] <- if (val == -Inf) -Inf else desc$log_prior + val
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
    } else if (identical(unvisited_reason, "unvisited_continuous")) {
      "Product-space bridge did not visit one or more positive-dimensional discrete state(s), whose omitted evidence cannot be certified. Evidence marked unusable."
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
