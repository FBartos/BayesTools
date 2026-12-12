# One common configuration per prior draw, including when a caller
# requests a subset of the owners. Conditional rates are drawn after
# the configuration, just as in the fitted graph.
.bt_fi_draws <- function(layout, n, registry = NULL){

  if(!is.null(registry)){
    saved <- attr(registry, "formula_inclusion", exact = TRUE)[[layout$id]]
    if(!is.null(saved)) return(saved)
  }
  if(identical(layout$mode, "table")){
    rows <- .bt_R2_large_sample(layout$log_prob, n)
    G <- layout$G[rows, , drop = FALSE]
    B <- layout$B[rows, , drop = FALSE]
  }else if(identical(layout$mode, "active")){
    drawn <- .bt_fi_large_draws(layout, n)
    G <- drawn$G
    B <- drawn$B
  }else{
    G <- matrix(0, n, length(layout$gated), dimnames = list(NULL, layout$gated))
    for(group in layout$groups){
      if(!is.null(group$total)) next
      p <- if(identical(group$law$type, "shared")){
        given <- layout$fixed[intersect(group$gated, names(layout$fixed))]
        rep(stats::rbeta(n, group$law$a + sum(given), group$law$b + length(given) - sum(given)), group$K)
      }else rep(group$law$pi, each = n)
      G[, group$gated] <- stats::rbinom(length(p), 1L, p)
    }
    for(name in names(layout$fixed)) G[, name] <- layout$fixed[[name]]
    B <- NULL
  }
  rates <- labels <- list()
  for(term in names(layout$ordinary)){
    member <- layout$ordinary[[term]]
    if(!is.null(member$presence)){
      labels[[term]] <- integer(n)
      for(state in c(FALSE, TRUE)){
        choices <- which(member$presence == state)
        selected <- G[, term] == state
        labels[[term]][selected] <- choices[sample.int(length(choices), sum(selected),
          replace = TRUE, prob = member$conditional[choices])]
      }
    }else if(identical(member$hyper$type, "beta")){
      group <- if(length(member$shared)) member$shared else term
      if(term == group[1L]){
        count <- rowSums(G[, group, drop = FALSE])
        rate <- stats::rbeta(n, member$hyper$a + count, member$hyper$b + length(group) - count)
        for(label in group) rates[[label]] <- rate
      }
    }else rates[[term]] <- rep(member$hyper$p, n)
  }
  out <- list(G = G, B = B, rates = rates, labels = labels)
  if(!is.null(registry)) attr(registry, "formula_inclusion")[[layout$id]] <- out
  out
}

.bt_fi_core_draws <- function(core, n, registry){

  info <- .bt_fi_info(core)
  joint <- .bt_fi_draws(info$joint, n, registry)
  indicator <- if(is.null(core$gates$spike)) rep(1, n) else as.numeric(joint$B[, info$budget])
  out <- list()
  spike <- core$gates$spike
  if(identical(spike$type, "beta")){
    out[[.bt_R2_core_nodes(core)$inclusion]] <- stats::rbeta(n, spike$a + indicator, spike$b + 1 - indicator)
  }
  .bt_R2_core_draws_given(core, n, joint$G[, core$gates$gated, drop = FALSE], indicator, out)
}

.bt_fi_draw_labels <- function(joint, info){

  labels <- joint$labels[[info$term]]
  if(length(info$source_labels)) labels <- match(labels, info$source_labels)
  labels
}

.bt_fi_prior_columns <- function(prior, name, n, registry){

  info <- .bt_fi_info(prior)
  term <- info$term
  joint <- .bt_fi_draws(info$joint, n, registry)
  draw <- function(slab, N){
    if(is.prior.factor(slab)){
      .generate_factor_prior_sample_matrix(slab, name, N)
    }else matrix(rng(slab, N), nrow = N)
  }
  if(is.prior.spike_and_slab(prior)){
    variable <- draw(.get_spike_and_slab_variable(prior), n)
    inclusion <- as.numeric(joint$G[, term])
    out <- cbind(variable * inclusion, inclusion, joint$rates[[term]], variable)
    colnames(out) <- .bt_prior_sample_names(prior, name)
    return(out)
  }
  labels <- .bt_fi_draw_labels(joint, info)
  columns <- .JAGS_prior_coefficient_names(name, prior[[1L]])
  out <- matrix(NA_real_, n, length(columns) + 1L,
                dimnames = list(NULL, c(columns, paste0(name, "_indicator"))))
  out[, ncol(out)] <- labels
  for(i in unique(labels)){
    rows <- labels == i
    out[rows, columns] <- draw(prior[[i]], sum(rows))
  }
  out
}
