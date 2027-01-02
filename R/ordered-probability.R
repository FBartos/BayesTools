# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Average an ordered contrast over gates and mixture components
#'
#' Used by `bt_linear_density()` and `bt_linear_probability()`.
#'
#' @section Model and estimand of an ordered mixture:
#' For the prior contrast \eqn{L=M+\sum_j T_j c_j^\top W_{g(j)}}, each
#' \eqn{W_g} is a Dirichlet allocation shared by its group. Conditional
#' on the selected event \eqn{E}, find the continuous density, probability
#' below, probability above and mass at each \eqn{x}.
#'
#' @section Derivation:
#' 1. For gate row \eqn{j}, `on` selects the prior or null of each scalar
#'    and total. `bt_components()` expands their joint law into cases
#'    \eqn{k} of mass \eqn{p_{k|j}}.
#' 2. `.ordered_eval_component()` returns the four quantities \eqn{D_{jk}(x)}
#'    in one case. Total probability gives `out`,
#'    \deqn{D(x)=\sum_j P(j\mid E)\sum_k p_{k|j}D_{jk}(x).}
#'
#' @section What must not change:
#' Use the joint gate mass once and keep the original continuous mass
#' in the density.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-ordinates.R` and `tests/testthat/test-maths-contrasts.R`.
#'
#' @param model Declared model, already represented by the plan and states.
#' @param states Eligible gate rows and normalized probabilities.
#' @param plan Output of `.linear_projection_plan()`.
#' @param at Evaluation points.
#' @param need Select density, probability or all fields.
#' @return A list with `density`, `below`, `above` and `atom`, and with `error` and `tail_error` where
#'   these are integrated numerically.
#' @noRd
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
      none <- numeric(length(at))
      list(rbind(density = res$density, below = res$below, above = res$above, atom = res$atom),
           rbind(error = if (is.null(res$error)) none else res$error, tail_error = if (is.null(res$tail_error)) none else res$tail_error))
    }
    lapply(bt_components(laws), function(case) {
      own <- eval_case(case$laws)
      # A case without probability has no infinite density.
      p <- states$probability[j] * case$probability
      if (p > 0) list(p * own[[1L]], (p * own[[2L]])^2)
    })
  }
  parts <- Filter(Negate(is.null), unlist(lapply(seq_len(nrow(states$open)), component), recursive = FALSE))
  out <- Reduce(`+`, lapply(parts, `[[`, 1L))
  error <- sqrt(Reduce(`+`, lapply(parts, `[[`, 2L)))
  # Only integrals over several allocations have errors.
  if (any(error > 0)) out <- rbind(out, error)
  lapply(stats::setNames(nm = rownames(out)), function(field) unname(out[field, ]))
}

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Prior cells and point states of an ordered contrast
#'
#' Used by `bt_linear_partition()` for joint evaluation of contrasts at atoms.
#'
#' @section Model and estimand of a prior partition:
#' For the selected gate population and ordered contrast
#' \eqn{L=M+\sum_j T_j c_j^\top W_{g(j)}} with common Dirichlet shares
#' within each group, partition its law into open intervals separated by
#' thresholds \eqn{x_1<\cdots<x_m} and their singleton masses. Optionally
#' retain each deterministic state and its probability separately.
#'
#' @section Derivation:
#' 1. In each gate and mixture case let \eqn{B_i,A_i,R_i} denote probabilities
#'    below, at and above \eqn{x_i}. The outer cells are \eqn{B_1,R_m}.
#'    `bt_partition_cells()` uses the smaller tail for each inner interval,
#'    \deqn{P(x_i<L<x_{i+1})=B_{i+1}-B_i-A_i=R_i-R_{i+1}-A_{i+1}.}
#'    Without thresholds the single cell has probability one.
#' 2. A point case uses its offset aligned by `bt_on_bounds()`, or goes
#'    into `atoms` with the coordinate `locations`. For `eval_weights`
#'    sum the fixed contributions by owner. Since shares sum to one, a
#'    vector `c_fix` constant across all increments contributes its common
#'    entry. Refuse an unresolved random contribution.
#' 3. Multiply the cells or point state by `wt`, the gate probability
#'    times the case probability. Sum cells only after differencing.
#'
#' @section What must not change:
#' Separate atoms keep their joint coordinates. Removing them leaves
#' unconditional cell masses within the selected population.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-ordinates.R` and `tests/testthat/test-maths-contrasts.R`.
#'
#' @param model Declared model.
#' @param states Eligible gate rows and normalized probabilities.
#' @param plan Output of `.linear_projection_plan()`.
#' @param thresholds Ordered cut points.
#' @param separate_atoms Return point states separately.
#' @param eval_weights Optional named contrasts at each point state.
#' @return Alternating interval and singleton masses, or `continuous` and `atoms`.
#' @noRd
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
# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Prior density and probabilities of a linear contrast
#'
#' Evaluates one contrast at several thresholds for plots and inference.
#'
#' @section Model and estimand of a linear prior ordinate:
#' Let \eqn{L=\sum_i w_i\beta_i} under the declared joint prior on fitted
#' coefficients before effect multipliers. `.event_groups()` resolves aliases
#' and selects the requested groups or, by default, the contributors
#' after cancellation. Gated point alternatives count, ungated constants
#' do not. With conditioning, \eqn{E} requires at least one selected group
#' to be open. If none remain or conditioning is off, use the whole prior.
#' For each \eqn{x}, return
#' \deqn{f_{L,\mathrm{cont}\mid E}(x),\quad P(L<x\mid E),\quad P(L>x\mid E),\quad P(L=x\mid E).}
#' The integral of the first quantity is the continuous probability.
#'
#' @section Derivation:
#' 1. `.linear_states()` retains eligible gate configurations \eqn{j} with
#'    masses \eqn{p_j/\sum_{k\in E}p_k}. `.linear_projection_plan()`
#'    separates random ordered allocations from scalar coordinates.
#' 2. Average component densities and probabilities with
#'    `.ordered_linear_probability()` for a random allocation. Otherwise
#'    evaluate `bt_linear_probability()` at each threshold.
#' 3. `.simulate_budget_contrast()` gives the law of a contrast with coordinates
#'    of `bt_total_budget()`.
#'
#' @section What must not change:
#' A point contributes probability at its location and zero density.
#' Condition on declared inclusion, including point alternatives.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-ordinates.R` and `tests/testthat/test-maths-contrasts.R`.
#'
#' @param model Model with declared coefficient priors.
#' @param weights Named contrast weights.
#' @param at Evaluation points.
#' @param conditional Restrict the prior to the inclusion event.
#' @param event Optional groups defining the event.
#' @param tails Compute probabilities of a divided total.
#' @return Vectors `density`, `below`, `above` and `atom`.
#' @name bt_linear_density
#' @noRd
NULL
#' @rdname ordinates
#' @order 5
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
