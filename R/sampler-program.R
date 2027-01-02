# Stage B2 typed sampler declarations: bind model nodes cleanly at JAGS
# console initialization without injecting dbtplan markers into the graph.
.build_working_spec <- function(w) {
  if (is.null(w)) return(NULL)
  if (!is.list(w) || !is.matrix(w$X) || !is.numeric(w$y) ||
      nrow(w$X) != length(w$y) || length(w$weight) != length(w$y)) {
    .model_stop("Invalid gate chart.")
  }
  pred_mode <- if (!is.null(w$fixed_design)) 1L else 0L
  pred_expr <- NULL
  if (pred_mode == 0L) {
    if (!is.character(w$predictor) || length(w$predictor) != 1L ||
        is.na(w$predictor) || !nzchar(trimws(w$predictor))) {
      .model_stop("Invalid gate chart predictor.")
    }
    raw_pred <- trimws(w$predictor)
    pred_expr <- if (grepl("\\[", raw_pred)) raw_pred else paste0(raw_pred, "[]")
  } else {
    if (!is.list(w$fixed_design) || !is.matrix(w$fixed_design$X) || !is.numeric(w$fixed_design$X) ||
        !is.list(w$fixed_design$terms) || nrow(w$fixed_design$X) != length(w$y) ||
        ncol(w$fixed_design$X) != length(w$fixed_design$terms)) {
      .model_stop("Invalid fixed-design gate chart predictor.")
    }
  }
  if (!is.null(w$blocks) && !is.null(w$prec_blocks)) {
    .model_stop("Block covariance gate chart cannot also specify prec_blocks.")
  }
  if (!is.null(w$blocks) && !is.null(w$loading) &&
      (!is.null(w$eig2) || is.matrix(w$covariance) || isTRUE(w$cholesky))) {
    .model_stop("Cluster block covariance gate chart requires dynamic full covariance blocks.")
  }
  if ((!is.null(w$loading) || !is.null(w$prec_blocks)) && !is.null(w$se)) {
    .model_stop("Cluster gate chart cannot also specify scalar SE.")
  }
  base <- list(
    pred_mode = pred_mode,
    predictor = pred_expr,
    fixed_design_X = if (pred_mode == 1L) as.numeric(w$fixed_design$X) else NULL,
    fixed_design_terms = if (pred_mode == 1L) w$fixed_design$terms else NULL,
    weight = as.numeric(w$weight),
    rows = integer(0)
  )
  if (!is.null(w$blocks)) {
    rows <- unlist(w$blocks, use.names = FALSE)
    if (!identical(sort(as.integer(rows)), seq_along(w$y)) || any(w$weight != 1)) {
      .model_stop("Gaussian blocks must partition the observations without likelihood powers.")
    }
    base$y <- as.numeric(w$y[rows])
    base$X <- as.numeric(w$X[rows, , drop = FALSE])
    if (pred_mode == 1L) {
      base$fixed_design_X <- as.numeric(w$fixed_design$X[rows, , drop = FALSE])
    }
    base$rows <- as.integer(rows)
    if (!is.null(w$eig2)) {
      e2 <- w$eig2
      base$kind <- 7L
      base$block_sizes <- as.integer(lengths(w$blocks))
      base$eig_has_Q <- as.integer(e2$has_Q)
      base$eig_Q <- as.numeric(e2$Q)
      base$eig_lam <- as.numeric(e2$lam)
      base$eig_u <- as.numeric(e2$u)
      base$eig_a <- as.character(e2$a)
      base$eig_b <- as.character(e2$b)
    } else if (is.matrix(w$covariance)) {
      if (length(w$blocks) != 1L || nrow(w$covariance) != length(rows)) {
        .model_stop("Invalid fixed covariance.")
      }
      base$kind <- 5L
      base$fixed_chol <- c(-as.numeric(length(rows)), as.numeric(t(chol(w$covariance))))
    } else if (!is.null(w$loading)) {
      if (length(w$blocks) != length(w$covariance)) .model_stop("Missing covariance declaration.")
      if (is.null(w$membership) || length(w$membership) != length(w$y) ||
          !all(vapply(w$blocks, function(r) length(unique(w$membership[r])) == 1L, logical(1)))) {
        .model_stop("Cluster block covariance blocks must lie inside a single cluster.")
      }
      base$kind <- 9L
      base$covariance <- as.character(w$covariance)
      base$block_sizes <- as.integer(lengths(w$blocks))
      base$loading <- as.character(w$loading)
      base$membership <- as.numeric(w$membership[rows])
    } else {
      if (length(w$blocks) != length(w$covariance)) .model_stop("Missing covariance declaration.")
      base$kind <- if (isTRUE(w$cholesky)) 8L else 6L
      base$covariance <- as.character(w$covariance)
      base$block_sizes <- as.integer(lengths(w$blocks))
    }
    return(base)
  }
  base$y <- as.numeric(w$y)
  base$X <- as.numeric(w$X)
  if (!is.null(w$prec_blocks)) {
    base$kind <- 4L
    base$prec_blocks <- as.character(w$prec_blocks)
    base$loading <- as.character(w$loading)
    base$membership <- as.numeric(w$membership)
    return(base)
  }
  if (!is.null(w$loading)) {
    base$kind <- 3L
    base$prec <- "prec[]"
    base$loading <- as.character(w$loading)
    base$membership <- as.numeric(w$membership)
    return(base)
  }
  if (!is.null(w$se)) {
    base$kind <- 2L
    base$se <- as.numeric(w$se)
    if (is.character(w$spread)) {
      if (length(w$spread) != 1L || is.na(w$spread) || !nzchar(w$spread)) {
        .model_stop("Invalid gate chart spread node.")
      }
      base$spread <- unname(w$spread)
    } else {
      base$spread <- if (isTRUE(w$spread)) "spread[]" else FALSE
    }
    return(base)
  }
  base$kind <- 1L
  base$prec <- "prec[]"
  base
}

# Directions of the joint moves of sampled random effects. The effects of a
# block are the rows of L_K z L', with a constant factor L_K of its groups. Fixed
# effects X can move against the block along b when X b equals Z B in every
# group. The weights L_K^-1 B are the same in all iterations. The coefficients
# of one gate move together, along every such b.
.effect_block <- function(block, X, gate = integer(ncol(X)), controlled = integer()) {
  z <- block$innovations
  Z <- block$design
  group <- block$group
  if (!is.matrix(z) || !is.character(z) || !is.matrix(Z) || !is.numeric(Z) || ncol(Z) != ncol(z) ||
      nrow(Z) != nrow(X) || !setequal(group, seq_len(nrow(z))) || length(group) != nrow(Z)) {
    .model_stop("Invalid random effects of a joint move.")
  }
  X <- unname(X)
  Z <- unname(Z)
  p <- ncol(z)
  rows <- split(seq_along(group), group)
  factor <- block$group_factor
  if (is.null(factor)) factor <- rep(1, nrow(z))
  separate <- !is.matrix(factor)
  if (!is.numeric(factor) || any(!is.finite(factor)) ||
      !identical(if (separate) length(factor) else dim(factor), if (separate) nrow(z) else c(nrow(z), nrow(z)))) {
    .model_stop("Invalid group factor of a joint move.")
  }
  # Groups that share a factor see every coefficient.
  observed <- lapply(seq_along(rows), function(g) {
    which(if (separate) factor[g] != 0 & colSums(Z[rows[[g]], , drop = FALSE] != 0) > 0 else rep(TRUE, p))
  })
  size <- apply(abs(X), 2L, max, 0)
  size[size == 0] <- 1
  X <- sweep(X, 2L, size, "/")
  weights <- array(0, c(nrow(z), p, ncol(X)))
  outside <- X
  for (g in seq_along(rows)) {
    seen <- observed[[g]]
    if (!length(seen)) next
    s <- svd(Z[rows[[g]], seen, drop = FALSE])
    keep <- s$d > 1e-10 * max(s$d)
    u <- s$u[, keep, drop = FALSE]
    inner <- crossprod(u, X[rows[[g]], , drop = FALSE])
    outside[rows[[g]], ] <- X[rows[[g]], , drop = FALSE] - u %*% inner
    b <- s$v[, keep, drop = FALSE] %*% (inner / s$d[keep])
    weights[g, seen, ] <- if (separate) b / factor[g] else b
  }
  if (!separate) {
    b <- matrix(weights, nrow(z))
    solved <- qr.coef(qr(factor, tol = 1e-12), b)
    solved[is.na(solved)] <- 0
    # The group factor is solved to 1e-8, the design to 1e-10.
    outside <- rbind(outside, matrix(1e-2 * (factor %*% solved - b), ncol = ncol(X)))
    weights <- array(solved, dim(weights))
  }
  weights <- matrix(weights, ncol = ncol(X))
  units <- lapply(sort(unique(gate)), function(k) {
    own <- which(gate == k)
    e <- outside[, own, drop = FALSE]
    whole <- all(abs(e) <= 1e-10)
    # Combinations of the columns that stay inside the design
    turn <- if (whole) diag(size[own], length(own)) else {
      v <- svd(e, nu = 0L, nv = length(own))
      v$v[, c(v$d, numeric(length(own) - length(v$d))) <= 1e-10, drop = FALSE]
    }
    list(gate = k - 1L, whole = whole && k > 0L && length(own) == controlled[k], columns = own - 1L,
         combination = as.numeric(turn / size[own]), weights = as.numeric(weights[, own, drop = FALSE] %*% turn))
  })
  list(innovations = as.character(t(z)), size = p, loading = block$loading, factor = block$factor,
       covariance = as.character(block$covariance), observed = lapply(observed, function(k) k - 1L),
       leaf = if (is.null(block$leaf)) -1L else as.integer(block$leaf) - 1L,
       units = Filter(function(unit) length(unit$weights) > 0L, units))
}

# Shares of a total variance as a tree. The paths have a row for every variance
# component and a column for every share: 1 for the share, -1 for what remains,
# and 0 for a share of another branch. Every share splits one branch in two.
.variance_paths <- function(paths, shares) {
  splits <- function(rows, columns) {
    if (length(rows) == 1L) return(all(paths[rows, columns] == 0))
    k <- Filter(function(k) all(paths[rows, k] != 0), columns)[1L]
    if (is.na(k) || length(unique(paths[rows, k])) < 2L) return(FALSE)
    all(vapply(split(rows, paths[rows, k]), splits, TRUE, columns = setdiff(columns, k)))
  }
  if (!is.matrix(paths) || !identical(dim(paths), c(shares + 1L, shares)) || !all(paths %in% c(-1, 0, 1)) ||
      any(colSums(paths != 0) == 0) || !splits(seq_len(shares + 1L), seq_len(shares))) {
    .model_stop("Invalid shares of the variance components.")
  }
  as.integer(paths)
}

# Two random effects F z and G w, with the constant factors F and G of their
# groups, enter the data as r F z + s G w with the SDs r and s. A shift of both by
# opposite amounts leaves the data unchanged in every set of connected groups.
.effect_pair <- function(pair, blocks, scale, gate, hold) {
  if (!is.numeric(pair) || length(pair) != 2L || !all(pair %in% seq_along(blocks)) || pair[1L] == pair[2L] || is.null(scale)) {
    .model_stop("Invalid pair of random effects of a joint move.")
  }
  # The effects of independent groups come first, their factor is easy to invert.
  if (is.matrix(blocks[[pair[1L]]]$group_factor) && !is.matrix(blocks[[pair[2L]]]$group_factor)) pair <- rev(pair)
  own <- blocks[pair]
  if (ncol(own[[1L]]$innovations) != 1L || !is.null(own[[1L]]$factor) || !is.null(own[[2L]]$factor) ||
      !identical(unname(own[[1L]]$design), unname(own[[2L]]$design)) ||
      any(own[[1L]]$design == 0) || is.null(own[[1L]]$leaf) || is.null(own[[2L]]$leaf) || own[[1L]]$leaf == own[[2L]]$leaf) {
    .model_stop("A joint move of two random effects needs one effect of each in the same rows and their variances.")
  }
  # The connected groups, by the smallest group of the first effect
  sets <- list(seq_len(nrow(own[[1L]]$innovations)), NULL)
  repeat {
    sets[[2L]] <- as.integer(tapply(sets[[1L]][own[[1L]]$group], own[[2L]]$group, min))
    joined <- as.integer(tapply(sets[[2L]][own[[2L]]$group], own[[1L]]$group, min))
    if (identical(joined, sets[[1L]])) break
    sets[[1L]] <- joined
  }
  labels <- unique(sets[[1L]])
  list(blocks = pair, sets = lapply(sets, match, labels), same = all(own[[1L]]$group == own[[2L]]$group),
       factors = lapply(own, function(block) block$group_factor),
       gates = vapply(own, function(block) if (is.null(block$gate)) "" else gate(block$gate), ""),
       free = vapply(own, function(block) as.integer(!is.null(block$gate) && !gate(block$gate) %in% hold), 0L))
}

# Coordinates in which the two effects of a pair are independent between sets.
# They are not kept in the model because of their size.
# Same groups: the singular value decomposition F^-1 G = U D V'.
# Otherwise: H = F^-1 E and K = G^-1 E' for the indicators E and E' of the sets,
# and T with T'H'HT = I and T'K'KT diagonal.
.decompose_pairs <- function(plan) {
  solve_factor <- function(F, x) {
    if (is.null(F)) x else if (is.matrix(F)) forwardsolve(F, x) else x / F
  }
  regular <- function(F) {
    if (is.null(F)) return(TRUE)
    d <- abs(if (is.matrix(F)) diag(F) else F)
    min(d) > 1e-6 * max(d)
  }
  pairs <- lapply(plan$effects$pairs, function(pair) {
    # Effects that are fixed by those of other groups have no density of their own.
    if (!all(vapply(pair$factors, regular, TRUE))) return(NULL)
    indicators <- lapply(pair$sets, function(set) outer(set, seq_len(max(set)), "==") + 0)
    if (pair$same) {
      G <- pair$factors[[2L]]
      s <- svd(solve_factor(pair$factors[[1L]], if (is.matrix(G)) G else diag(if (is.null(G)) 1 else G, length(pair$sets[[1L]]))))
      if (!(min(s$d) > 1e-6 * max(s$d))) return(NULL)
      out <- list(left = s$u, size = s$d, right = s$v)
    } else {
      H <- Map(solve_factor, pair$factors, indicators)
      C <- chol(crossprod(H[[1L]]))
      e <- eigen(crossprod(t(backsolve(C, t(H[[2L]]), transpose = TRUE))), symmetric = TRUE)
      turn <- backsolve(C, e$vectors)
      out <- list(left = H[[1L]] %*% turn, size = e$values, right = H[[2L]] %*% turn)
      # What the shifts cannot reach
      if (!is.null(plan$effects$working)) out$rest <- lapply(1:2, function(side) {
        F <- pair$factors[[side]]
        M <- H[[side]]
        if (!is.matrix(F)) return(list(along = M[cbind(seq_len(nrow(M)), pair$sets[[side]])], set = pair$sets[[side]] - 1L))
        if (nrow(M) == ncol(M) || nrow(M) - ncol(M) > 256L) return(NULL)
        N <- qr.Q(qr(M), complete = TRUE)[, -seq_len(ncol(M)), drop = FALSE]
        list(basis = N, effect = F %*% N)
      })
    }
    c(pair[c("blocks", "same", "gates", "free")], out)
  })
  if (length(pairs)) plan$effects$pairs <- Filter(Negate(is.null), pairs)
  plan
}

# Coefficients and parameters enter by their identifiers. A gate can switch in
# a joint move only if the move contains every coefficient that it controls,
# and if it is not on hold for a probability readout.
.effect_plan <- function(effects, model) {
  if (!is.matrix(model$design$matrix) || length(model$modifiers) || length(model$aliases) || !is.null(model$gate_prior) ||
      !length(effects$blocks)) {
    .model_stop("Joint moves need a regression without multipliers, aliases or joint inclusion priors, and random effects.")
  }
  laws <- Filter(function(site) !is.null(site$law), model$sites)
  names(laws) <- vapply(laws, function(site) site$id, "")
  exact <- function(id) is.null(model$nulls[[id]]) || (model$nulls[[id]]$distribution == "point" && model$nulls[[id]]$lower == 0)
  normal <- vapply(model$design$ids, function(id) {
    law <- laws[[id]]$law
    !is.null(law) && law$distribution == "normal" && law$lower == -Inf && law$upper == Inf && exact(id)
  }, logical(1))
  ids <- model$design$ids[normal]
  own <- vapply(laws[ids], function(site) if (is.null(site$gate)) NA_character_ else unname(site$gate), "")
  gates <- unique(own[!is.na(own)])
  gate <- match(own, gates)
  gate[is.na(gate)] <- 0L
  controlled <- vapply(gates, function(g) sum(model$groups %in% names(model$gates)[model$gates == g]), 1L)
  controlled[gates %in% effects$hold] <- 0L
  # The coefficients and the total can be out of the model, the shares and the
  # covariance parameters cannot.
  open <- c(ids, effects$scale$root)
  node <- function(id) {
    if (is.null(laws[[id]]) || !exact(id) || (!id %in% open && !is.null(laws[[id]]$gate))) {
      .model_stop(paste0("A joint move needs ", id, " as a continuous parameter."))
    }
    unname(laws[[id]]$node)
  }
  gate_node <- function(id) {
    if (!id %in% names(model$gates) || !identical(model$priors[[id]]$distribution, "point") ||
        !isTRUE(model$priors[[id]]$parameters$location == 1) || is.null(model$nulls[[id]]) || !exact(id)) {
      .model_stop(paste0("A joint move needs ", id, " as the indicator of a random effect."))
    }
    unname(model$gates[[id]])
  }
  scale <- effects$scale
  # An indicator of several components cannot switch one of them.
  used <- c(scale$gates, unlist(lapply(effects$blocks, function(block) {
    if (!identical(unname(block$gate), unname(scale$gates[block$leaf]))) block$gate
  })))
  effects$hold <- c(effects$hold, vapply(unique(used[duplicated(used)]), gate_node, ""))
  if (!is.null(scale)) {
    if (!is.null(scale$gates) && length(scale$gates) != nrow(scale$paths)) .model_stop("Supply one indicator for every variance component.")
    scale <- list(gates = vapply(scale$gates, gate_node, "", USE.NAMES = FALSE),
                  free = vapply(scale$gates, function(id) as.integer(!gate_node(id) %in% effects$hold), 0L, USE.NAMES = FALSE),
                  root = node(scale$root), shares = vapply(scale$shares, node, "", USE.NAMES = FALSE),
                  paths = .variance_paths(scale$paths, length(scale$shares)), leaves = nrow(scale$paths))
  }
  X <- unname(model$design$matrix[, normal, drop = FALSE])
  blocks <- lapply(effects$blocks, function(block) {
    block$covariance <- vapply(as.character(block$covariance), node, "", USE.NAMES = FALSE)
    out <- .effect_block(block, X, gate, controlled)
    out$rows <- as.integer(block$group) - 1L
    if (ncol(block$design) == 1L) out$design <- as.numeric(block$design)
    if (is.null(block$group_factor)) block$group_factor <- rep(1, nrow(block$innovations))
    if (is.null(block$factor) && !is.matrix(block$group_factor)) out$group_factor <- as.numeric(block$group_factor)
    out
  })
  moving <- vapply(blocks, function(block) {
    length(block$units) || length(block$covariance) || (!is.null(scale) && block$leaf >= 0L)
  }, TRUE)
  if (!any(moving)) return(NULL)
  pairs <- lapply(effects$pairs, function(pair) {
    pair <- .effect_pair(pair, effects$blocks, scale, gate_node, effects$hold)
    pair$blocks <- match(pair$blocks, which(moving))
    pair
  })
  list(working = effects$working, pairs = pairs, coefficients = vapply(ids, node, "", USE.NAMES = FALSE),
       gates = as.character(gates), scale = scale, blocks = blocks[moving])
}

# The switches and parameters of a mixture of models among the declared sites.
# A switch is an indicator or a branch label. A parameter without a switch belongs
# to all models. One with a switch needs the levels that keep it in the model. A
# positive parameter is sometimes drawn from its prior, so an improper one
# prevents jumps.
# Innovations of clusters have their own proposal and are kept apart.
.jump_plan <- function(jumps, sites, claimed, model) {
  nodes <- if (is.list(jumps)) jumps[["nodes"]] else jumps
  if (!.valid_ids(nodes) || !all(nodes %in% names(sites))) {
    .model_stop("Jumps need distinct declared sites.")
  }
  cluster <- NULL
  if (is.list(jumps)) {
    cluster <- jumps[["cluster"]]
    if (!is.list(cluster)) .model_stop("Clustered jumps need a cluster declaration.")
    z <- cluster[["innovations"]]
    if (!length(z) || !.valid_ids(z) || !all(z %in% names(sites)) || any(z %in% nodes) ||
        !all(vapply(sites[z], function(s) identical(s$role, "innovation"), TRUE)) ||
        !is.character(cluster$branch) || length(cluster$branch) != 1L || !cluster$branch %in% nodes ||
        !identical(sites[[cluster$branch]]$role, "branch")) {
      .model_stop("Clustered jumps need a branch and distinct declared innovations outside the fitted parameters.")
    }
  }
  sites <- sites[nodes]
  finite <- vapply(sites, function(site) site$role %in% c("indicator", "branch"), logical(1))
  switches <- nodes[finite]
  sites <- sites[!finite]
  owned <- vapply(sites, function(site) !is.null(site$gate) && length(site$active) > 0L, logical(1))
  owners <- rep(-1L, length(sites))
  owners[owned] <- match(vapply(sites[owned], function(site) unname(site$gate), ""), switches) - 1L
  if (!length(switches) || !length(sites) || anyNA(owners) ||
      any(vapply(sites, function(site) !is.null(site$gate) && !length(site$active), logical(1)))) {
    .model_stop("Jumps need switches, parameters, and the switch of every parameter that can leave the model.")
  }
  # The sampler that JAGS chooses for a vector keeps its own copy of the values.
  if (!all(names(sites)[vapply(sites, function(site) !is.null(site$dimension) && site$dimension > 1L, logical(1))] %in% claimed)) {
    .model_stop("Jumps need a declared sampler for every vector of parameters.")
  }
  improper <- Filter(function(law) .law_improper(law) && law$lower > -Inf, c(model$priors, model$auxiliary))
  if (any(model$bindings[names(improper)] %in% nodes)) return(NULL)
  plan <- list(switches = switches, nodes = names(sites), owners = owners,
               scales = vapply(sites, function(site) as.numeric(site$scale), 0, USE.NAMES = FALSE),
               levels = unname(lapply(sites, function(site) as.integer(site$active))))
  plan$cluster <- cluster
  plan
}

# Known variances and the column of a slope let the joint Gaussian sampler
# evaluate the scale and the slope without the graph. Known variances replace
# the graph for all trial values, so no other parameter or indicator may then be
# in the group.
.check_gaussian_parts <- function(gaussian, sites) {
  roles <- vapply(sites, function(site) site$role, "")
  valid <- function(value, role) {
    sum(roles == role) == 1L && is.numeric(value) && length(value) == length(gaussian$y) && all(is.finite(value))
  }
  variance <- gaussian$variance
  known <- c("intercept", "coefficient", "indicator", "scale", if (!is.null(gaussian$slope)) "bias_slope")
  if (!is.null(variance) && (!valid(variance, "scale") || any(variance <= 0) || !all(roles %in% known) ||
                             sum(roles %in% known[1:2]) != length(gaussian$ids) ||
                             !all(names(sites)[roles == "indicator"] %in% unlist(lapply(sites, `[[`, "gate"))) ||
                             !(is.null(gaussian$offset) || identical(gaussian$offset, "0")))) {
    .model_stop("Known variances of the Gaussian sampler need one scale, no other parameter, independent rows and no other offset.")
  }
  if (!is.null(gaussian$slope) && (!valid(gaussian$slope, "bias_slope") || !is.null(sites[[which(roles == "bias_slope")]]$gate))) {
    .model_stop("The column of a slope in the Gaussian sampler needs one slope that is always in the model.")
  }
}

# The coefficients are integrated out with their own indicators. The compiled
# model must have the declared normal priors, and an indicator must switch a
# coefficient between its prior and zero and nothing else.
.check_gaussian_model <- function(gaussian, nodes, sites, model) {
  ids <- gaussian$ids
  laws <- model$priors[ids]
  own <- vapply(laws, function(law) {
    identical(law$distribution, "normal") && identical(law$lower, -Inf) && identical(law$upper, Inf)
  }, NA)
  if (!all(own) || length(model$modifiers) || length(model$aliases) ||
      !isTRUE(all.equal(as.numeric(gaussian$mean), vapply(laws, function(law) law$parameters$mean, 0, USE.NAMES = FALSE))) ||
      !isTRUE(all.equal(as.numeric(gaussian$sd), vapply(laws, function(law) law$parameters$sd, 0, USE.NAMES = FALSE)))) {
    .model_stop("The Gaussian sampler needs coefficients with the declared normal priors, without bounds, multipliers or aliases.")
  }
  p <- length(ids)
  group <- gaussian$group
  if (!is.numeric(group) || length(group) != p || !all(group %in% 0:(length(nodes) - p)) || !all(seq_len(max(group)) %in% group)) {
    .model_stop("Give every Gaussian coefficient the number of its indicator, or 0, and list these indicators first.")
  }
  for (j in seq_len(p)) {
    site <- sites[[gaussian$nodes[[j]]]]
    expected <- if (group[j] > 0) nodes[[p + group[j]]]
    null <- if (group[j] > 0) model$nulls[[ids[j]]]
    if (!identical(unname(site$gate), expected) || !(is.null(site$active) || identical(as.integer(site$active), 1L)) ||
        !(is.null(null) || identical(null$distribution, "point") && null$parameters$location == 0)) {
      .model_stop("Inconsistent indicator of a Gaussian coefficient.")
    }
  }
  if (any(model$groups[setdiff(names(model$groups), ids)] %in% model$groups[ids[group > 0]])) {
    .model_stop("The indicators of Gaussian coefficients must not control other parameters.")
  }
  joint <- unlist(lapply(.gate_priors(model), function(prior) if (!is.null(prior$stride)) prior$gates))
  if (any(model$gates[joint] %in% nodes)) {
    .model_stop("The Gaussian sampler needs indicators with independent priors.")
  }
}

# Resolve the location block against the compiled design and sites.
# Match each fitted column to its slab and switch, then append the sampled innovations.
.joint_gate_plan <- function(plan, model, sites) {
  if (!is.list(plan) || !is.list(plan$location)) .model_stop("Supply a joint gate declaration.")
  g <- plan$location
  p <- length(g$ids)
  if (p < 1L || p > 5L || !identical(g$ids, model$design$ids) ||
      !identical(g$group, seq_len(p)) || !is.null(model$gate_prior) ||
      !identical(g$groups, unname(model$groups[g$ids])) || !.valid_ids(g$groups) ||
      !.valid_ids(g$nodes) || !all(g$nodes %in% names(sites)) || length(g$nodes) != p ||
      !isTRUE(all(g$mean == 0)) || !isTRUE(all(model$inclusion[g$groups] == .5))) {
    .model_stop("Joint gates need one independent, equally likely switch per centred normal coefficient.")
  }
  gates <- unname(unlist(model$gates[g$groups], use.names = FALSE))
  if (!length(plan$innovations) || !.valid_ids(c(g$nodes, gates, plan$innovations)) ||
      !identical(model$data$X, unname(model$design$matrix)) ||
      length(plan$y) != nrow(model$data$X) || length(plan$se) != length(plan$y)) {
    .model_stop("Joint gates need the compiled design, one row per outcome and distinct innovations.")
  }
  .check_gaussian_model(g, c(g$nodes, gates), sites, model)
  plan$nodes <- c(g$nodes, gates, plan$innovations)
  plan$X <- as.numeric(model$design$matrix)
  plan$location <- plan$innovations <- NULL
  plan
}

# Bind the declared groups and sites to the unchanged model graph.
# Kernel::update() applies the requested likelihood correction.
bt_sampler_program <- function(model, groups, sites, gaussian = NULL, orbit = NULL, reduced = NULL,
                               namespace = NULL, modules = NULL,
                               inactive_likelihood_invariant = FALSE,
                               branches = 0L, grid = c(0, 0, 0),
                               rules = 3L, min_acceptance = 0, effects = NULL,
                               jumps = NULL, average = NULL, joint_gates = NULL) {
  if (!inherits(model, "bt_model") || length(model$sampler_plan)) {
    .model_stop("Supply an unmarked model.")
  }
  claimed <- unlist(lapply(groups, function(x) x$nodes), use.names = FALSE)
  if (!length(claimed) || anyDuplicated(claimed) || !all(claimed %in% names(sites))) {
    .model_stop("Every sampler needs distinct declared sites.")
  }
  if (!is.null(namespace) && (!is.character(namespace) || length(namespace) != 1L || is.na(namespace) ||
      !grepl("^[A-Za-z][A-Za-z0-9._]*$", namespace) || nchar(namespace, type = "bytes") > 32L)) {
    .model_stop("Supply a valid sampler namespace prefix of at most 32 ASCII bytes.")
  }
  if (!is.null(modules) && (!is.character(modules) || !is.null(dim(modules)) ||
      anyNA(modules) || any(!grepl("^[A-Za-z][A-Za-z0-9.]*$", modules)))) {
    .model_stop("Declare JAGS modules by their package names.")
  }
  if (!is.logical(inactive_likelihood_invariant) || length(inactive_likelihood_invariant) != 1L ||
      is.na(inactive_likelihood_invariant) ||
      !is.numeric(grid) || length(grid) != 3L || any(!is.finite(grid) | grid < 0) ||
      !.draw_integer(rules, 3L) || !.law_scalar(min_acceptance) ||
      min_acceptance < 0 || min_acceptance > 1) {
    .model_stop("Invalid sampler policy.")
  }
  for (group in groups) {
    if (identical(group$method, "R2Orbit")) {
      if (!is.list(orbit) || !identical(orbit, bt_r2_orbit(model, orbit$r2, orbit$amounts, orbit$gates)) ||
          !identical(group$nodes, unname(model$bindings[c(orbit$r2, orbit$amounts)]))) {
        .model_stop("Rebuild the orbit declaration from this model.")
      }
      for (j in seq_along(orbit$gates)) {
        expected <- if (!is.na(orbit$gates[j])) unname(model$gates[[orbit$gates[j]]])
        site <- sites[[group$nodes[j + 1L]]]
        if (!identical(site$gate, expected) || length(site$active)) {
          .model_stop("Inconsistent orbit gate.")
        }
      }
    }
    if (identical(group$method, "GaussianReduced")) {
      own <- .declared_sampler(reduced, group$nodes)
      if (is.null(own) || !identical(own, do.call(bt_gaussian_sampler, c(list(model), own$call)))) {
        .model_stop("Rebuild the declaration of the joint sampler from this model.")
      }
    }
    if (identical(group$method, "GaussianJoint")) {
      if (!is.list(gaussian) || !is.matrix(model$data$X) ||
          !identical(gaussian$X, model$data$X[, gaussian$index, drop = FALSE]) ||
          !identical(as.numeric(gaussian$y), as.numeric(model$data$y)) ||
          !identical(unname(group$nodes[seq_along(gaussian$ids)]), unname(gaussian$nodes))) {
        .model_stop("Invalid Gaussian sampling design.")
      }
      if (is.null(gaussian$group)) gaussian$group <- integer(length(gaussian$ids))
      .check_gaussian_model(gaussian, group$nodes, sites, model)
      .check_gaussian_parts(gaussian, sites[group$nodes])
    }
  }

  ns_prefix <- if (is.null(namespace)) "" else namespace
  fields <- as.list.environment(model, all.names = TRUE)
  methods <- c("GatedSlice", "FactorSlice", "CorrectedSlice", "CorrectedBlock", "GatedCorrectedBlock",
               "ScreenedFinite", "FiniteReadout", "GaussianJoint", "IndependentBiasJoint",
               "LocationBlock", "JointCluster", "LocationScale", "R2Orbit", "EllipticalSlice", "GaussianReduced",
               "VarianceComponents")
  roles <- c("intercept", "coefficient", "scale", "parameter", "indicator", "branch",
             "bias_slope", "weight", "innovation")

  entries <- list()
  plan_groups <- vector("list", length(groups))
  for (g in seq_along(groups)) {
    group <- groups[[g]]
    if (!isTRUE(group$method %in% methods)) .model_stop("Invalid sampler site or method.")
    if (identical(group$method, "FiniteReadout")) {
      if (length(group$nodes) != 1L) {
        .model_stop("FiniteReadout requires exactly one scalar finite target.")
      }
      s_ro <- sites[[group$nodes[[1L]]]]
      if (!isTRUE(s_ro$role %in% c("indicator", "branch"))) {
        .model_stop("FiniteReadout requires a finite indicator or branch target.")
      }
    }
    gauss <- identical(group$method, "GaussianJoint")
    n_gauss_coef <- if (gauss) length(gaussian$ids) else 0L
    n_gauss_gate <- if (gauss && length(gaussian$group)) max(as.integer(gaussian$group)) else 0L
    gauss_inclusion <- numeric(n_gauss_gate)
    group_entries <- vector("list", length(group$nodes))
    group_prior_probs <- numeric(0)

    for (k in seq_along(group$nodes)) {
      key <- group$nodes[[k]]
      s <- sites[[key]]
      if (!identical(unname(s$node), unname(key)) ||
          !isTRUE(s$role %in% roles) || !.law_scalar(s$scale) || s$scale <= 0) {
        .model_stop("Invalid sampler site or method.")
      }
      index <- length(entries) + 1L
      entries[[index]] <- s
      finite <- s$role %in% c("indicator", "branch")
      if (s$role == "branch") {
        if (!is.numeric(branches) || length(branches) != 1L || !is.finite(branches) ||
            branches < 2 || branches != floor(branches)) {
          .model_stop("Branch sampler requires a whole integer branch count of at least two.")
        }
      }
      levels <- if (!finite) 0L else if (s$role == "branch") as.integer(branches) else 2L

      if (identical(group$method, "FiniteReadout") && k == 1L) {
        if (s$role == "indicator" && !is.null(s$id) && s$id %in% names(model$inclusion)) {
          p_on <- model$inclusion[[s$id]]
          group_prior_probs <- c(1 - p_on, p_on)
        } else if (s$role == "branch" && !is.null(s$prior_probs)) {
          group_prior_probs <- as.numeric(s$prior_probs)
        }
      }

      if (gauss && k > n_gauss_coef && k <= n_gauss_coef + n_gauss_gate) {
        if (!finite) .model_stop("Invalid Gaussian indicator declaration.")
        gauss_inclusion[k - n_gauss_coef] <- model$inclusion[[s$id]]
      }

      transport_spec <- NULL
      if (!gauss && !is.null(s$transport)) {
        if (length(s$transport) != 3L || s$transport[2L] <= 0 || s$transport[3L] <= 0) {
          .model_stop("Invalid joint gate transport.")
        }
        transport_spec <- as.numeric(s$transport)
      }

      orbit_spec <- NULL
      if (identical(group$method, "R2Orbit")) {
        orbit_spec <- if (k == 1L) {
          list(is_root = TRUE, a = as.numeric(orbit$a), b = as.numeric(orbit$b))
        } else {
          list(is_root = FALSE, alpha = as.numeric(orbit$alpha[k - 1L]))
        }
      }

      working_spec <- NULL
      if (!is.null(s$working)) {
        if (!finite || !group$method %in% c("LocationBlock", "JointCluster", "IndependentBiasJoint")) {
          .model_stop("Invalid gate chart.")
        }
        working_spec <- .build_working_spec(s$working)
      }

      group_entries[[k]] <- list(
        node = unname(as.character(key)),
        gate = if (is.null(s$gate)) NULL else unname(as.character(s$gate)),
        active = if (is.null(s$active)) integer(0) else as.integer(s$active),
        site_id = as.integer(index),
        role_id = as.integer(match(s$role, roles)),
        levels = as.integer(levels),
        scale = as.numeric(s$scale),
        shift = as.numeric(if (is.null(s$shift)) 0 else s$shift),
        inactive_likelihood_invariant = isTRUE(inactive_likelihood_invariant),
        transport = transport_spec,
        orbit = orbit_spec,
        working = working_spec
      )
    }

    gauss_spec <- NULL
    if (gauss) {
      clustered <- length(gaussian$innovations) > 0L
      offset_node <- if (!is.null(gaussian$offset) && !identical(gaussian$offset, "0")) {
        as.character(gaussian$offset)
      } else NULL
      gauss_spec <- list(
        y = as.numeric(gaussian$y),
        X = as.numeric(gaussian$X),
        fixed_offset = as.numeric(gaussian$fixed_offset),
        mean = as.numeric(gaussian$mean),
        sd = as.numeric(gaussian$sd),
        group = as.integer(gaussian$group),
        inclusion = as.numeric(gauss_inclusion),
        prec = "prec[]",
        offset_node = offset_node,
        clustered = clustered,
        loading = if (clustered) as.character(gaussian$loading) else NULL,
        membership = if (clustered) as.numeric(gaussian$membership) else NULL,
        variance = if (!is.null(gaussian$variance)) as.numeric(gaussian$variance),
        slope = if (!is.null(gaussian$slope)) as.numeric(gaussian$slope)
      )
    }

    if (!is.null(group$exchange) &&
        (!is.logical(group$exchange) || length(group$exchange) != 1L || is.na(group$exchange) ||
         (group$exchange && !isTRUE(group$coarse)))) {
      .model_stop("Request exchange correction only for a group with a surrogate proposal.")
    }
    plan_groups[[g]] <- list(
      group_id = as.integer(g),
      method_id = as.integer(match(group$method, methods)),
      ns_prefix = ns_prefix,
      coarse = isTRUE(group$coarse),
      readout = identical(group$method, "FiniteReadout"),
      auto_split = isTRUE(group$auto_split),
      min_acceptance = as.numeric(min_acceptance),
      grid = as.numeric(grid),
      rules = as.integer(rules),
      scale_share_mode = as.integer(if (is.null(group$scale_share_mode)) -1L else group$scale_share_mode),
      prior_probs = as.numeric(group_prior_probs),
      entries = group_entries,
      gaussian = gauss_spec,
      reduced = if (identical(group$method, "GaussianReduced")) .declared_sampler(reduced, group$nodes)$plan,
      paths = if (identical(group$method, "VarianceComponents")) .variance_paths(group$paths, length(group$nodes) - 1L)
    )
    if (isTRUE(group$exchange)) plan_groups[[g]]$exchange <- TRUE
  }

  if (length(modules)) fields$modules <- unique(c(fields$modules, modules))
  fields$sampler_plan <- groups
  fields$sampler_sites <- entries
  fields$sampler_plan_spec <- list(
    version = 2L,
    binding = .engine_plan_binding(model$program, .engine_arrays(model$data, "data")),
    groups = plan_groups,
    effects = if (!is.null(effects)) .effect_plan(effects, model),
    jumps = if (!is.null(jumps)) .jump_plan(jumps, sites, claimed, model)
  )
  if (!is.null(average)) fields$sampler_plan_spec$average <- .gaussian_average_plan(average, model, sites, branches)
  if (!is.null(joint_gates)) fields$sampler_plan_spec$joint_gates <- .joint_gate_plan(joint_gates, model, sites)
  bt_record("bt_model", fields)
}

# One joint sampler, or a list with one for each predictor
.sampler_list <- function(reduced) if (is.null(reduced) || is.character(reduced$nodes)) list(reduced) else reduced
.declared_sampler <- function(reduced, nodes) {
  own <- Filter(function(x) identical(x$nodes, nodes), .sampler_list(reduced))
  if (length(own)) own[[1L]]
}

.bind_samplers <- function(model, control) {
  if (!is.list(control) || !.valid_ids(names(control)) ||
      !all(names(control) %in% c("gates", "blocks", "probabilities", "orbit", "gaussian"))) {
    .model_stop("Specify sampler controls by name.")
  }
  for (flag in intersect(names(control), c("gates", "blocks"))) {
    if (!isTRUE(control[[flag]]) && !isFALSE(control[[flag]])) .model_stop("Use logical sampler switches.")
  }
  groups <- sites <- list()
  for (s in model$sites) {
    if (is.null(s$law)) {
      s$role <- "indicator"
      s$scale <- 1
      s$term <- s$id
    } else {
      s$role <- "coefficient"
      s$term <- model$groups[[s$id]]
      s$scale <- bt_sampler_scale(s$law)
      if (!isTRUE(control$gates)) s$active <- NULL
    }
    sites[[s$node]] <- s
  }
  add <- function(method, nodes, auto_split = FALSE) {
    groups[[length(groups) + 1L]] <<- list(method = method, nodes = unname(nodes),
                                           coarse = FALSE, auto_split = auto_split)
  }
  if (!is.null(control$probabilities)) {
    ids <- control$probabilities
    if (!is.character(ids) || !.valid_ids(ids) || !all(ids %in% names(model$gates))) {
      .model_stop("Request conditional probabilities by inclusion group.")
    }
    for (gate in model$gates[ids]) {
      if (!gate %in% names(sites)) .model_stop("This group has no direct Bernoulli site.")
      add("FiniteReadout", gate)
    }
  }
  orbit <- control$orbit
  reduced <- control$gaussian
  if (!is.null(reduced) && !is.list(reduced)) .model_stop("Supply a declared joint sampler.")
  if (!is.null(orbit) && any(vapply(.sampler_list(reduced), function(x) !is.null(x$call$budget), NA))) .model_stop("Supply one sampler of the R-squared budget.")
  if (!is.null(orbit)) {
    if (!is.list(orbit) || !length(orbit$amounts)) .model_stop("Supply a declared R-squared budget.")
    nodes <- unname(model$bindings[c(orbit$r2, orbit$amounts)])
    for (j in seq_along(orbit$gates)) if (!is.na(orbit$gates[j])) {
      sites[[nodes[[j + 1L]]]]$gate <- unname(model$gates[[orbit$gates[j]]])
    }
    add("R2Orbit", nodes)
  }
  for (own in if (!is.null(reduced)) .sampler_list(reduced)) {
    if (!is.list(own) || !is.character(own$nodes)) .model_stop("Supply a declared joint sampler.")
    for (node in setdiff(own$nodes, names(sites))) {
      sites[[node]] <- list(id = node, node = node, role = "parameter", scale = 1, term = node)
    }
    add("GaussianReduced", own$nodes)
  }
  claimed <- unlist(lapply(groups, function(g) g$nodes), use.names = FALSE)
  remaining <- sites[setdiff(names(sites), claimed)]
  continuous <- Filter(function(s) s$role == "coefficient", remaining)
  if (isTRUE(control$blocks) && length(continuous)) {
    blocks <- split(names(continuous), vapply(continuous, function(s) s$term, ""))
    for (nodes in blocks) if (length(nodes) > 1L) {
      add("FactorSlice", nodes, auto_split = TRUE)
      continuous[nodes] <- NULL
    }
  }
  if (isTRUE(control$gates)) {
    for (site in continuous) if (!is.null(site$gate)) add("GatedSlice", site$node)
  }
  if (!length(groups)) return(model)
  bt_sampler_program(model, groups, sites, orbit = orbit, reduced = reduced)
}
