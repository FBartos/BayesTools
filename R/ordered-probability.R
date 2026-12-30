.ordered_linear_probability <- function(model, states, plan, at, need = "all") {
  n_sc <- length(plan$scalar$weights)
  ids <- plan$ids
  ord_ids <- ids[seq.int(n_sc + 1L, length(ids))]
  component <- function(j) {
    on <- states$open[j, plan$groups[ids]]
    laws <- lapply(seq_along(ids), function(k) {
      if (on[k]) plan$priors[[ids[k]]] else plan$nulls[[ids[k]]]
    })
    sc_on <- if (n_sc > 0L) on[seq_len(n_sc)] else logical(0)
    eval_case <- function(case_laws) {
      sc_laws <- if (n_sc > 0L) case_laws[seq_len(n_sc)] else list()
      ord_laws <- setNames(case_laws[seq.int(n_sc + 1L, length(case_laws))], ord_ids)
      res <- .ordered_eval_component(plan, sc_laws, ord_laws, sc_on, at, need = need)$prob
      rbind(density = res$density, below = res$below, above = res$above, atom = res$atom)
    }
    Reduce(`+`, lapply(bt_components(laws), function(case) case$probability * eval_case(case$laws)))
  }
  out <- matrix(0, 4L, length(at), dimnames = list(c("density", "below", "above", "atom"), NULL))
  for (j in seq_len(nrow(states$open))) {
    out <- out + states$probability[j] * component(j)
  }
  if (length(at) == 1L) {
    as.list(out[, 1L])
  } else {
    list(density = unname(out["density", ]), below = unname(out["below", ]),
         above = unname(out["above", ]), atom = unname(out["atom", ]))
  }
}

.ordered_linear_partition <- function(model, states, plan, thresholds, separate_atoms = FALSE,
                                      eval_weights = NULL) {
  m <- length(thresholds)
  n_sc <- length(plan$scalar$weights)
  ids <- plan$ids
  ord_ids <- ids[seq.int(n_sc + 1L, length(ids))]
  mass <- numeric(2L * m + 1L)
  atoms <- list()
  leaf_plans <- if (!is.null(eval_weights)) {
    lapply(eval_weights, function(ew) {
      lp <- .linear_projection_plan(model, ew)
      if (!is.null(lp)) list(ordered = TRUE, plan = lp) else list(ordered = FALSE, chart = bt_linear_coordinates(model, ew))
    })
  }
  resolve_scalar_det <- function(cid, groups, priors, nulls, open_row, locs) {
    if (cid %in% names(locs)) return(locs[[cid]])
    g_id <- groups[[cid]]
    loc_c <- if (g_id %in% names(open_row)) {
      .deterministic_law_location(if (open_row[[g_id]]) priors[[cid]] else nulls[[cid]])
    } else if (!(g_id %in% names(model$gates))) {
      .deterministic_law_location(priors[[cid]])
    } else {
      l_on <- .deterministic_law_location(priors[[cid]])
      l_off <- .deterministic_law_location(nulls[[cid]])
      if (!is.null(l_on) && !is.null(l_off) && l_on == l_off) l_on else NULL
    }
    if (is.null(loc_c)) .ordinate_error("An eval_weights contrast is not deterministic at a reference atom.")
    loc_c
  }
  resolve_leaf_val <- function(lp, open_row, locs) {
    if (!lp$ordered) {
      lc <- lp$chart
      wi <- lc$weights
      active_wi <- wi[wi != 0]
      if (!length(active_wi)) return(0)
      vals <- vapply(names(active_wi), function(cid) {
        resolve_scalar_det(cid, lc$groups, lc$priors, lc$nulls, open_row, locs)
      }, numeric(1))
      return(.exact_dot_vec(active_wi, vals))
    }
    # Ordered leaf: deterministic only if every active ordered unit cancels or is zero.
    p2 <- lp$plan
    sc2 <- p2$scalar
    fixed_w <- numeric(0)
    fixed_x <- numeric(0)
    for (cid in names(sc2$weights)) {
      val <- resolve_scalar_det(cid, sc2$groups, sc2$priors, sc2$nulls, open_row, locs)
      fixed_w <- c(fixed_w, sc2$weights[[cid]])
      fixed_x <- c(fixed_x, val)
    }
    for (grp in p2$ordered_groups) {
      c_fix <- numeric(length(grp$alpha))
      for (e in grp$entries) {
        tid <- e$unit$total
        val <- if (tid %in% names(locs)) locs[[tid]] else {
          g_id <- e$unit$term
          loc_c <- if (g_id %in% names(open_row)) {
            .deterministic_law_location(if (open_row[[g_id]]) e$unit$law$total else model$nulls[[e$unit$ids[1L]]])
          } else if (!(g_id %in% names(model$gates))) {
            .deterministic_law_location(e$unit$law$total)
          } else {
            l_on <- .deterministic_law_location(e$unit$law$total)
            l_off <- .deterministic_law_location(model$nulls[[e$unit$ids[1L]]])
            if (!is.null(l_on) && !is.null(l_off) && l_on == l_off) l_on else NULL
          }
          if (is.null(loc_c)) .ordinate_error("An eval_weights contrast is not deterministic at a reference atom.")
          loc_c
        }
        if (val != 0) c_fix <- c_fix + val * e$c_vec
      }
      if (any(c_fix != c_fix[1L])) {
        .ordinate_error("An eval_weights contrast is not deterministic at a reference atom.")
      }
      if (c_fix[1L] != 0) {
        fixed_w <- c(fixed_w, 1)
        fixed_x <- c(fixed_x, c_fix[1L])
      }
    }
    .exact_dot_vec(fixed_w, fixed_x)
  }

  for (j in seq_len(nrow(states$open))) {
    open_row <- setNames(as.logical(states$open[j, ]), colnames(states$open))
    on <- open_row[plan$groups[ids]]
    sc_on <- if (n_sc > 0L) on[seq_len(n_sc)] else logical(0)
    laws <- lapply(seq_along(ids), function(k) {
      if (on[k]) plan$priors[[ids[k]]] else plan$nulls[[ids[k]]]
    })
    for (case in bt_components(laws)) {
      wt <- states$probability[j] * case$probability
      if (wt <= 0) next
      sc_laws <- if (n_sc > 0L) case$laws[seq_len(n_sc)] else list()
      ord_laws <- setNames(case$laws[seq.int(n_sc + 1L, length(case$laws))], ord_ids)
      res <- .ordered_eval_component(plan, sc_laws, ord_laws, sc_on, thresholds, need = "probability")
      if (res$point) {
        if (separate_atoms) {
          locs <- setNames(vapply(case$laws, function(l) l$parameters$location, numeric(1)), ids)
          entry <- list(probability = wt, locations = locs)
          if (!is.null(leaf_plans)) {
            entry$values <- vapply(leaf_plans, resolve_leaf_val, numeric(1),
                                   open_row = open_row, locs = locs)
          }
          atoms[[length(atoms) + 1L]] <- entry
        } else {
          offset <- bt_on_bounds(res$offset, thresholds)
          mass <- mass + wt * bt_partition_cells(
            as.numeric(offset < thresholds),
            as.numeric(offset > thresholds),
            as.numeric(offset == thresholds)
          )
        }
      } else if (m == 0L) {
        mass[1L] <- mass[1L] + wt
      } else {
        p <- res$prob
        mass <- mass + wt * bt_partition_cells(p$below, p$above, p$atom)
      }
    }
  }
  if (separate_atoms) return(list(continuous = mass, atoms = atoms))
  mass
}

# Public vectorized density/probability evaluator for plotting & diagnostics.
bt_linear_density <- function(model, weights, at, conditional = TRUE, event = NULL, tails = TRUE) {
  if (!is.numeric(at) || !length(at) || anyNA(at)) .ordinate_error("Expected finite numeric evaluation points.")
  if (length(.budget_ids(model, weights))) return(.budget_probability(model, weights, at, conditional, event, tails))
  states <- .linear_states(model, weights, conditional, event)
  plan <- .linear_projection_plan(model, states$weights)
  if (!is.null(plan)) {
    return(.ordered_linear_probability(model, states, plan, at, need = "all"))
  }
  if (length(at) == 1L) return(bt_linear_probability(model, weights, at, conditional, event))
  res <- vapply(at, function(x) unlist(bt_linear_probability(model, weights, x, conditional, event)), numeric(4))
  list(density = unname(res["density", ]), below = unname(res["below", ]),
       above = unname(res["above", ]), atom = unname(res["atom", ]))
}
