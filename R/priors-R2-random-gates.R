# Leaf gates of an R-squared budget with random effects --------------------
#
# A unit owns a share phi of the full-model signal. It can have a fixed
# leaf, random leaves (one per block), or both. Its leaves split phi by
# lambda and omega *before* any gate applies. The open mass S is summed
# over all leaves of the formula, even when there is just one unit.

# Parse the block qualifier separately from interactions in the term.
.bt_R2_split_key <- function(labels){

  vapply(labels, function(label){
    parts <- trimws(strsplit(label, "|", fixed = TRUE)[[1L]])
    if(length(parts) > 2L || any(!nzchar(parts)) || endsWith(trimws(label), "|")){
      .bt_R2_stop(paste0("Invalid inclusion label '", label, "'. Name a fixed term, '1 | block' or 'term | block'."))
    }
    paste(c(.bt_R2_term_key(parts[[1L]]), parts[-1L]), collapse = " | ")
  }, character(1), USE.NAMES = FALSE)
}

# Named probabilities can fix a leaf off. This retains the full tree and
# the whole correlation matrix for single-configuration bridge sampling.
.bt_R2_split_inclusion <- function(inclusion, terms){

  keys <- .bt_R2_split_key(names(inclusion))
  if(anyDuplicated(keys)){
    .bt_R2_stop(paste0("'inclusion' names the leaf '", keys[duplicated(keys)][[1L]], "' more than once."))
  }
  unknown <- keys[!grepl("|", keys, fixed = TRUE) & !keys %in% .bt_R2_term_key(terms)]
  if(!is.null(terms) && length(unknown)){
    .bt_R2_stop(paste0("'inclusion' names a fixed term outside the budget: '", unknown[[1L]], "'."))
  }
  laws <- lapply(seq_along(inclusion), function(i){
    p <- inclusion[[i]]
    if(is.prior.point(p) && isTRUE(p$parameters[["location"]] == 0)){
      return(list(type = "spike", p = 0, q = 1))
    }
    .bt_R2_probability_law(p, paste0("The inclusion prior of '", keys[[i]], "'"))
  })
  list(form = "terms", laws = stats::setNames(laws, keys))
}

# Position in the outer Dirichlet, then position among a unit's random
# children (zero denotes the fixed part). A structural zero is never counted
# as a possible open leaf, including for truncation to a nonempty model.
.bt_R2_split_leaves <- function(budget, records, budget_terms, declared, unit_term){

  rows <- list()
  for(i in seq_along(budget_terms)){
    rows[[length(rows) + 1L]] <- data.frame(
      key = budget_terms[[i]], label = unname(declared[[i]]), unit = match(budget_terms[[i]], unit_term),
      block = "", child = 0L, active = TRUE
    )
  }
  for(unit in records){
    fixed <- unit$fixed_share_prior
    point <- if(!is.null(fixed) && is.prior.point(fixed)) fixed$parameters[["location"]]
    if(isTRUE(point == 0)){
      rows[[unit$unit]]$active <- FALSE
    }
    for(j in seq_along(unit$children)){
      block <- unit$children[[j]]$block
      term <- if(identical(unit$kind, "intercept")) "1" else sub("^car\\((.*)\\)$", "\\1", unit$label)
      label <- paste(term, "|", block)
      rows[[length(rows) + 1L]] <- data.frame(
        key = label, label = label, unit = unit$unit, block = block, child = j,
        active = !isTRUE(point == 1)
      )
    }
  }
  leaves <- do.call(rbind, rows)
  leaves$disabled <- FALSE
  keys <- .bt_R2_split_key(leaves$label)
  laws <- budget$inclusion$laws
  if(length(laws)){
    unknown <- setdiff(names(laws), c(keys[leaves$active], .bt_R2_term_key(budget$terms)))
    if(length(unknown)){
      .bt_R2_stop(paste0("The R-squared budget '", budget$name, "' has no active leaf '",
        unknown[[1L]], "'. Name random leaves by the term and block, e.g. '1 | g' or 'x | g'."))
    }
    closed <- names(laws)[vapply(laws, function(law) law$p == 0, logical(1))]
    if(any(keys[!leaves$active] %in% setdiff(names(laws), closed))){
      .bt_R2_stop("An inclusion gate cannot apply to a leaf with a fixed share of zero.")
    }
    leaves$disabled <- leaves$active & keys %in% closed
    leaves$active[keys %in% closed] <- FALSE
  }
  leaves
}

.bt_R2_split_spec <- function(core, leaves, records, prior_list){

  nodes <- .bt_R2_core_nodes(core)
  leaves$gate <- match(leaves$key, core$gates$gated, nomatch = 0L)
  children_alpha <- lapply(records, function(unit){
    if(!is.null(unit$children_name)){
      entry <- substring(unit$children_name, nchar(core$parameter) + 2L)
      prior_list[[entry]]$parameters[["alpha"]]
    }
  })
  list(
    leaves = leaves, records = records, children_alpha = children_alpha, n_units = core$n_units,
    eta = if(core$n_units > 1L) nodes$eta else character(),
    variable = nodes$variable, gates = nodes$gates, open = nodes$open,
    indicator = if(!is.null(core$gates$spike)) nodes$indicator,
    remove = .bt_R2_removes(core),
    mass = .bt_dnode_prior_vector_names(paste0("prior_par_mass_", core$total_name), nrow(leaves)),
    retained = paste0("prior_par_kept_", core$total_name)
  )
}

.bt_R2_split_dependencies <- function(split){

  if(is.null(split)) return(character())
  c(split$eta, split$gates, split$indicator, unlist(lapply(split$records, function(unit){
    c(if(!is.null(unit$fixed_share_name) && !is.prior.point(unit$fixed_share_prior)) unit$fixed_share_name,
      if(!is.null(unit$children_name)) .bt_R2_random_children_eta(unit))
  }), use.names = FALSE))
}

# The leaf gate design, before multiplying by any continuous shares.
.bt_R2_split_open <- function(split, samples){

  leaves <- split$leaves
  open <- matrix(leaves$active, nrow(samples), nrow(leaves), byrow = TRUE, dimnames = list(NULL, leaves$key))
  for(i in which(leaves$gate > 0L)){
    open[, i] <- .bt_R2_event_draws(samples, split$gates[[leaves$gate[[i]]]]) == 1
  }
  if(!is.null(split$indicator)){
    open <- open & (.bt_R2_event_draws(samples, split$indicator) == 1)
  }
  open
}

# The primitive coordinates determine all the fractions, including at a
# bridge draw. Never read a monitored, possibly stale, normalized weight.
.bt_R2_split_values <- function(split, samples){

  .bt_R2_require_columns(samples, .bt_R2_split_dependencies(split))
  n <- nrow(samples)
  simplex <- function(names){
    eta <- samples[, names, drop = FALSE]
    total <- rowSums(eta)
    if(any(!is.finite(eta)) || any(eta < 0) || any(!is.finite(total)) || any(total <= 0)){
      .bt_R2_stop_state("R-squared budget allocation gamma coordinates must be finite and nonnegative with positive row sums.")
    }
    eta / total
  }
  phi <- if(split$n_units == 1L) matrix(1, n, 1L) else simplex(split$eta)
  leaves <- split$leaves
  open <- .bt_R2_split_open(split, samples)
  mass <- phi[, leaves$unit, drop = FALSE] * open
  colnames(mass) <- leaves$key
  for(unit in split$records){
    rows <- which(leaves$unit == unit$unit)
    fixed <- rows[leaves$child[rows] == 0L]
    random <- rows[leaves$child[rows] > 0L]
    if(!is.null(unit$fixed_share_name)){
      prior <- unit$fixed_share_prior
      lambda <- if(is.prior.point(prior)) prior$parameters[["location"]] else samples[, unit$fixed_share_name]
      if(any(!is.finite(lambda)) || any(lambda < 0 | lambda > 1)){
        .bt_R2_stop_state("R-squared budget fixed shares must lie in [0, 1].")
      }
      mass[, fixed] <- mass[, fixed] * lambda
      mass[, random] <- mass[, random, drop = FALSE] * (1 - lambda)
    }
    if(!is.null(unit$children_name)){
      mass[, random] <- mass[, random, drop = FALSE] * simplex(.bt_R2_random_children_eta(unit))
    }
  }
  S <- rowSums(mass)
  if(any(S == 0 & rowSums(open) > 0L)){
    .bt_R2_stop_state("The open leaves of a split R-squared budget must have positive combined mass.")
  }
  list(mass = mass, S = S, share = mass / (S + (S == 0)), open = open)
}

.bt_R2_split_total <- function(split, r, S){

  if(split$remove) r * S / (1 - r + r * S + (S == 0)) else r * (S > 0)
}

# The gate law has already generated g and the spike indicator. Draw the
# full tree before forming the open mass and the two reported totals.
.bt_R2_split_draws <- function(core, n, g, indicator, out){

  split <- core$split
  nodes <- .bt_R2_core_nodes(core)
  eta <- matrix(stats::rgamma(n * core$n_units, shape = rep(core$unit_alpha, each = n)), nrow = n)
  colnames(eta) <- nodes$eta
  r <- stats::rbeta(n, core$a, core$b)
  if(!is.null(nodes$indicator)){
    out[[nodes$indicator]] <- if(is.null(split$indicator)) as.numeric(rowSums(g) > 0) else indicator
  }
  for(i in seq_len(ncol(g))){
    out[[nodes$gates[i]]] <- g[, i]
    out[[nodes$open[i]]] <- g[, i] * indicator
  }
  if(!is.null(nodes$rate)){
    k <- rowSums(g)
    out[[nodes$rate]] <- stats::rbeta(n, core$gates$law$a + k, core$gates$law$b + ncol(g) - k)
  }
  out[[nodes$variable]] <- r
  if(split$remove) out[[nodes$full]] <- r * indicator
  draws <- cbind(do.call(cbind, out), eta, .bt_R2_random_registry_draws(NULL, core$total_name, n, split))
  values <- .bt_R2_split_values(split, draws)
  total <- .bt_R2_split_total(split, r, values$S)
  if(core$n_units > 1L){
    allocation <- .bt_R2_split_unit_sums(split, if(split$remove) values$mass else values$share)
    colnames(allocation) <- nodes$allocation
    draws <- cbind(draws, allocation)
  }
  cbind(matrix(total, ncol = 1L, dimnames = list(NULL, nodes$total)), draws)
}

.bt_R2_split_unit_sums <- function(split, values){

  sums <- matrix(0, nrow(values), split$n_units)
  for(i in seq_len(nrow(split$leaves))){
    u <- split$leaves$unit[[i]]
    sums[, u] <- sums[, u] + values[, i]
  }
  sums
}

# The catalog and inclusion tables use the same event names for random
# children and fixed parts. The term labels of shares remain unit labels.
.bt_R2_leaf_terms <- function(record){

  split <- record$core$split
  if(is.null(split)) return(record$terms)
  children <- split$leaves[split$leaves$child > 0L & split$leaves$active, , drop = FALSE]
  random <- lapply(seq_len(nrow(children)), function(i){
    list(key = children$key[i], label = children$label[i],
         parameter = paste0(record$total_name, "[", children$label[i], "]"), random = TRUE)
  })
  names(random) <- vapply(random, `[[`, character(1), "parameter")
  c(record$terms, random)
}

.bt_R2_share_dependencies <- function(record){

  if(!is.null(record$core$split)) return(.bt_R2_split_dependencies(record$core$split))
  c(record$gamma_coordinates, .bt_R2_record_gating(record))
}

.bt_R2_split_shares <- function(record, samples, terms){

  split <- record$core$split
  values <- .bt_R2_split_values(split, samples)
  share <- .bt_R2_split_unit_sums(split, values$share)
  opened <- .bt_R2_split_unit_sums(split, values$open)
  share[opened == 0] <- NA_real_
  units <- .bt_R2_share_units(record)[terms]
  positions <- vapply(units, function(unit) as.integer(unit$units), integer(1))
  share <- share[, positions, drop = FALSE]
  colnames(share) <- vapply(units, function(term) .bt_R2_share_name(record, term), character(1))
  share
}

# Collapse to the ordinary unit law only when every unit opens or closes
# whole. In general the retained fraction of a unit is a random fraction,
# and its contribution to S does not have the ordinary Dirichlet law.
.bt_R2_split_flat_core <- function(core){

  if(is.null(core$split)) return(core)
  leaves <- core$split$leaves
  for(u in seq_len(core$n_units)){
    rows <- which(leaves$unit == u)
    live <- rows[leaves$active[rows]]
    if(!length(live)){
      core$unit_term[u] <- paste0("(absent ", u, ")")
      next
    }
    if(any(leaves$disabled[rows]) ||
       (length(live) > 1L && any(leaves$gate[live] > 0L))){
      .bt_R2_unavailable(paste0("The prior law of the R-squared budget '", core$name,
        "' is unavailable for this quantity because a gate can close part of a split unit. ",
        "Use posterior draws or sample the joint prior."), class = "BayesTools_R2_density_unavailable")
    }
    core$unit_term[u] <- leaves$key[live[1L]]
  }
  core$terms <- intersect(core$terms, core$unit_term)
  core$term_gate <- core$term_gate[core$terms]
  core$split <- NULL
  core
}

# Which leaves can make an SD nonzero? The original-scale intercept, for
# example, can combine the fitted intercept and several random slopes.
.bt_R2_split_event <- function(fit, key, transform_scaled = TRUE){

  priors <- attr(fit, "prior_list", exact = TRUE)
  if(identical(key$type, "R2_part") && !is.null(key$leaves)){
    core <- priors[[key$total]]
    leaves <- core$split$leaves
    rows <- leaves$key %in% key$leaves
  }else if(identical(key$type, "R2_marginal")){
    core <- priors[[key$total]]
    if(is.null(core$split)) return(NULL)
    leaves <- core$split$leaves
    rows <- leaves$child == 0L
  }else if(identical(key$type, "random_summary") && key$evaluator %in% c("sd", "sd_variance")){
    term <- .bt_parameter_catalog_find_random_term(fit, key)
    record <- term$sd_binding$R2
    if(is.null(record)) return(NULL)
    if(is.null(record$split)){
      # Without gates a fixed share of one can still force an SD to zero.
      # This holds on the original scale only for a pure rescaling.
      if(any(vapply(record$block$children, function(child){
        !is.null(child$fixed_share_prior) && is.prior.point(child$fixed_share_prior) &&
          child$fixed_share_prior$parameters[["location"]] == 1
      }, logical(1)))){
        leaf <- tryCatch(.bt_R2_sd_leaf(fit, term, key), BayesTools_R2_density_unavailable = function(e) NULL)
        if(!is.null(leaf) && .bt_R2_sd_leaf_zero(leaf)){
          return(list(kind = "R2_leaves", event_gates = character(), event_rule = "OR", null = 1,
                      event_impossible = "the allocation fixes this SD at zero"))
        }
      }
      return(NULL)
    }
    core <- priors[[paste0(record$parameter, "_", record$budget)]]
    leaves <- core$split$leaves
    columns <- term$sd_binding$sd_component_index_by_column
    map <- if(transform_scaled){
      .bt_parameter_prior_density_random_unscale_matrix(fit, term, key$formula_parameter)
    }else diag(term$n_columns)
    if(is.null(map)) return(NULL)
    used <- unique(columns[colSums(map[columns == key$index, , drop = FALSE] != 0) > 0L])
    units <- vapply(record$block$children[record$leaf_keys[used]], `[[`, integer(1), "unit")
    rows <- leaves$block == key$random_block & leaves$unit %in% units
  }else{
    return(NULL)
  }
  active <- leaves$key[rows & leaves$active]
  if(!length(active)){
    return(list(kind = "R2_leaves", event_gates = character(), event_rule = "OR", null = 1,
                event_impossible = "the allocation fixes all contributing leaves at zero"))
  }
  gates <- lapply(active, function(k) .bt_R2_core_open_column(core, k))
  if(any(lengths(gates) == 0L)) return(NULL)
  null <- .bt_R2_pattern_mass(core, stats::setNames(rep(FALSE, length(active)), active))
  list(kind = "R2_leaves", event_gates = unique(unlist(gates)), event_rule = "OR", null = null)
}

.bt_R2_split_gate_states <- function(plan, samples, with_event = TRUE){

  on <- rep(FALSE, nrow(samples))
  for(column in plan$event_gates){
    on <- on | (.bt_R2_event_draws(samples, column) == 1)
  }
  list(atom = ifelse(on, NA_real_, 0), defined = rep(TRUE, nrow(samples)),
       event = if(with_event) on, known = TRUE)
}

# Syntax shared by the fixed and random leaves. The full-model variance
# ratio is evaluated only for an open leaf (also if the slab draw is one).
.bt_R2_split_variance_emit <- function(split, leaf){

  mass <- split$mass[[leaf]]
  ratio <- .bt_R2_variance_source_emit(.bt_R2_variance_source(split$variable), open = mass)
  paste0(ratio, " * ", mass,
    if(!split$remove) paste0(" / (", split$retained, " + ", .bt_R2_zero_guard_syntax(split$retained), ")"))
}

.bt_R2_split_variance_values <- function(split, leaf, lookup){

  if(!all(.bt_R2_split_dependencies(split) %in% colnames(lookup$draws))){
    return(NULL)
  }
  values <- .bt_R2_split_values(split, lookup$draws)
  ratio <- .bt_R2_variance_source_values(.bt_R2_variance_source(split$variable), lookup,
                                         open = values$open[, leaf, drop = FALSE])
  if(is.null(ratio)) return(NULL)
  ratio * (if(split$remove) values$mass else values$share)[, leaf]
}

# Syntax of the core after the indicators and Gamma coordinates have been
# declared. Each full-model fraction is formed once, then masked and summed.
.bt_R2_split_syntax <- function(core, nodes){

  split <- core$split
  leaves <- split$leaves
  num <- .JAGS_prior_number
  r <- nodes$variable
  S <- split$retained
  lines <- paste0(r, " ~ dbeta(", num(core$a), ", ", num(core$b), ")")
  phi <- if(core$n_units == 1L) "1" else{
    denominator <- paste0("sum(", .JAGS_prior_dirichlet_eta_name(core$allocation_name), "[])")
    paste0(nodes$eta, " / (", denominator, " + ", .bt_R2_zero_guard_syntax(denominator), ")")
  }
  mass <- phi[leaves$unit]
  for(unit in split$records){
    rows <- which(leaves$unit == unit$unit)
    fixed <- rows[leaves$child[rows] == 0L]
    random <- rows[leaves$child[rows] > 0L]
    if(!is.null(unit$fixed_share_name)){
      mass[fixed] <- paste0(mass[fixed], " * ", unit$fixed_share_name)
      mass[random] <- paste0(mass[random], " * (1 - ", unit$fixed_share_name, ")")
    }
    if(!is.null(unit$children_name)){
      mass[random] <- paste0(mass[random], " * ", unit$children_name, "[", leaves$child[random], "]")
    }
  }
  for(i in seq_len(nrow(leaves))){
    flag <- if(!leaves$active[i]) "0" else .bt_R2_core_open_column(core, leaves$key[i], nodes)
    lines <- c(lines, paste0(split$mass[i], " <- ", mass[i], if(!is.null(flag)) paste0(" * ", flag)))
  }
  lines <- c(lines, paste0(S, " <- ", paste(split$mass, collapse = " + ")))
  if(core$n_units > 1L){
    for(u in seq_len(core$n_units)){
      members <- split$mass[leaves$unit == u]
      fraction <- if(!length(members)) "0" else paste0("(", paste(members, collapse = " + "), ")")
      if(!split$remove) fraction <- paste0(fraction, " / (", S, " + ", .bt_R2_zero_guard_syntax(S), ")")
      lines <- c(lines, paste0(nodes$allocation[u], " <- ", fraction))
    }
  }
  if(split$remove){
    lines <- c(lines, paste0(nodes$full, " <- ", r, if(!is.null(split$indicator)) paste0(" * ", split$indicator)))
    realized <- paste0(r, " * ", S, " / (1 - ", r, " + ", r, " * ", S, " + ", .bt_R2_zero_guard_syntax(S), ")")
  }else{
    realized <- paste0(r, " * (1 - ", .bt_R2_zero_guard_syntax(S), ")")
  }
  c(lines, paste0(nodes$total, " <- ", realized))
}
