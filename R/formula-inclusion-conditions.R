# Restrict a formula law before taking any owner's marginal. In particular
# closing a protected budget closes its realized flags irrespective of the
# auxiliary raw gates, and conditioning on an ordinary term can change the
# prior inclusion of another budget.
.bt_fi_event <- function(layout, prior, value){

  info <- .bt_fi_info(prior)
  if(!is.null(info$budget)){
    group <- layout$groups[[info$budget]]
    enabled <- if(is.null(group$spike)) rep(TRUE, nrow(layout$G)) else layout$B[, info$budget]
    if(is.prior.R2_budget(prior)){
      if(group$all_gated) enabled <- enabled & rowSums(layout$G[, group$gated, drop = FALSE]) > 0
    }else if(info$term %in% group$gated){
      enabled <- enabled & layout$G[, info$term]
    }
    return(as.numeric(enabled == value))
  }
  member <- layout$ordinary[[info$term]]
  open <- layout$G[, info$term]
  if(is.null(member$presence)) return(as.numeric(open == value))
  labels <- attr(prior, "components", exact = TRUE)
  if(!all(labels %in% c("null", "alternative"))){
    .bt_fi_stop("Conditional mixture quantities require null and alternative component labels.",
                unavailable = TRUE)
  }
  selected <- (labels == "alternative") == value
  ifelse(open, sum(member$conditional[selected & member$presence]),
               sum(member$conditional[selected & !member$presence]))
}

.bt_fi_condition <- function(layout, priors, flags){

  if(identical(layout$mode, "table")){
    log_prob <- layout$log_prob
    for(name in names(flags)){
      prior <- priors[[name]]
      log_prob <- log_prob + log(.bt_fi_event(layout, prior, flags[[name]]))
      term <- .bt_fi_info(prior)$term
      if(!is.null(term) && !is.null(layout$ordinary[[term]]$presence)){
        item <- layout$ordinary[[term]]
        take <- (attr(prior, "components", exact = TRUE) == "alternative") == flags[[name]]
        for(state in c(FALSE, TRUE)){
          rows <- item$presence == state
          if(any(rows & take)){
            item$conditional[rows & !take] <- 0
            item$conditional[rows] <- item$conditional[rows] / sum(item$conditional[rows])
          }
        }
        layout$ordinary[[term]] <- item
      }
    }
    layout$log_mass <- .bt_R2_log_sum(log_prob)
    if(is.finite(layout$log_mass)) layout$log_prob <- log_prob - layout$log_mass
    return(layout)
  }
  if(identical(layout$mode, "active")){
    return(.bt_fi_large_condition(layout, priors, flags))
  }
  fixed <- stats::setNames(flags, vapply(names(flags), function(name) .bt_fi_info(priors[[name]])$term, ""))
  layout$fixed <- fixed
  layout$log_mass <- 0
  for(group in layout$groups){
    selected <- intersect(group$gated, names(fixed))
    if(!length(selected)) next
    labels <- fixed[selected]
    if(identical(group$law$type, "shared")){
      # Marginalize a shared rate over the requested labels only.
      law <- group
      law$K <- length(labels)
      layout$log_mass <- layout$log_mass + .bt_R2_gate_log_configuration_probability(law, labels)
    }else{
      p <- group$law$pi[match(selected, group$gated)]
      layout$log_mass <- layout$log_mass + sum(ifelse(labels, log(p), log1p(-p)))
    }
  }
  layout
}

.bt_fi_member_prob <- function(layout, term){

  if(identical(layout$mode, "table")){
    open <- layout$G[, term]
    mass <- c(.bt_R2_log_sum(layout$log_prob[open]), .bt_R2_log_sum(layout$log_prob[!open]))
    pair <- exp(mass - max(mass))
    return(pair[[1L]] / sum(pair))
  }
  if(term %in% names(layout$fixed)) return(as.numeric(layout$fixed[[term]]))
  if(identical(layout$mode, "active")){
    return(.bt_fi_large_probability(layout, term))
  }
  member <- layout$ordinary[[term]]
  given <- layout$fixed[intersect(member$shared, names(layout$fixed))]
  if(!length(given)) return(member$prob)
  (member$hyper$a + sum(given)) / (member$hyper$a + member$hyper$b + length(given))
}

.bt_fi_conditioned_member <- function(prior, layout){

  info <- .bt_fi_info(prior)
  term <- info$term
  member <- layout$ordinary[[term]]
  prob <- .bt_fi_member_prob(layout, term)
  if(is.null(member$presence)){
    if(prob == 1) return(.get_spike_and_slab_variable(prior))
    if(prob == 0) return(prior[[which(attr(prior, "components") == "null")]])
  }else{
    weights <- member$conditional * ifelse(member$presence, prob, 1 - prob)
    positive <- which(weights > 0)
    if(length(positive) == 1L) return(prior[[positive]])
    if(any(weights == 0)){
      components <- attr(prior, "components")[positive]
      members <- lapply(positive, function(i) .set_prior_model_weight(prior[[i]], weights[i]))
      reduced <- prior_mixture(members, components = components)
      if(prob > 0 && prob < 1){
        # A label event can keep both an absent and a present branch.
        # Their gate is still dependent on the other owners.
        attr(reduced, "formula_inclusion") <- list(joint = layout, term = term, prob = prob,
                                                    source_labels = positive)
      }
      return(reduced)
    }
    attr(prior, "prior_weights") <- weights
  }
  attr(prior, "formula_inclusion") <- list(joint = layout, term = term, prob = prob)
  prior
}

.bt_fi_replacements <- function(priors, layout){

  out <- list()
  for(name in names(priors)){
    prior <- priors[[name]]
    info <- .bt_fi_info(prior)
    if(is.null(info) || !identical(info$joint$id, layout$id)) next
    if(is.null(info$budget)){
      out[[name]] <- .bt_fi_conditioned_member(prior, layout)
      next
    }
    core <- if(is.prior.R2_budget(prior)) prior else prior$core
    group <- layout$groups[[info$budget]]
    if(identical(layout$mode, "table")){
      active <- .bt_fi_event(layout, prior, TRUE) > 0
      if(!any(is.finite(layout$log_prob[active]))){
        out[[name]] <- if(is.prior.factor(prior)){
          prior_factor("spike", list(0), contrast = prior$budget$contrast)
        }else prior("spike", list(0))
        next
      }
      if(!is.null(group$spike)){
        slab <- layout$B[, info$budget]
        core$gates$spike$p <- sum(exp(layout$log_prob[slab]))
        core$gates$spike$q <- sum(exp(layout$log_prob[!slab]))
      }
      if(group$K > 0L) core$gates$dilution <- .bt_fi_budget_table(layout, info$budget)
    }else{
      active <- any(vapply(layout$cases, function(case){
        length(Filter(Negate(is.null), .bt_fi_event_pins(layout, case, prior, TRUE))) > 0L
      }, logical(1)))
      if(!active){
        out[[name]] <- if(is.prior.factor(prior)){
          prior_factor("spike", list(0), contrast = prior$budget$contrast)
        }else prior("spike", list(0))
        next
      }
      core <- .bt_fi_large_conditioned_core(core, layout, info$budget)
    }
    attr(core, "formula_inclusion") <- list(joint = layout, budget = info$budget)
    if(is.prior.R2_budget(prior)){
      out[[name]] <- core
    }else{
      prior$core <- core
      info$joint <- layout
      attr(prior, "formula_inclusion") <- info
      out[[name]] <- prior
    }
  }
  out
}

# One condition family per formula. Under OR, partition by the first
# satisfied label or none. Labels after it remain unconstrained.
.bt_fi_options <- function(priors, families, rule){

  out <- list(members = character(), options = list())
  ids <- vapply(names(families), function(name){
    id <- .bt_fi_info(priors[[name]])$joint$id
    if(is.null(id)) "" else id
  }, character(1))
  for(id in unique(ids[nzchar(ids)])){
    members <- names(ids)[ids == id]
    layout <- .bt_fi_info(priors[[members[1L]]])$joint
    masks <- if(identical(rule, "AND")){
      matrix(TRUE, 1, length(members))
    }else{
      masks <- diag(length(members)) == 1
      masks[upper.tri(masks)] <- NA
      rbind(masks, FALSE)
    }
    options <- list()
    for(i in seq_len(nrow(masks))){
      flags <- stats::setNames(masks[i, ], members)
      restricted <- .bt_fi_condition(layout, priors, flags[!is.na(flags)])
      if(!is.finite(restricted$log_mass)) next
      options[[length(options) + 1L]] <- list(
        family = id, probability = exp(restricted$log_mass), log_probability = restricted$log_mass,
        values = stats::setNames(flags %in% TRUE, members), replace = TRUE,
        replacements = .bt_fi_replacements(priors, restricted)
      )
    }
    out$members <- c(out$members, members)
    out$options[[paste0("formula:", id)]] <- options
  }
  out
}

# Condition complete strata on realized events. A budget-total event
# without a spike partitions by the first open gate; a mixture event can
# select labels in either structural class.
.bt_fi_event_pins <- function(layout, case, prior, value){

  info <- .bt_fi_info(prior)
  if(!is.null(info$budget)){
    group <- layout$groups[[info$budget]]
    if(!is.null(group$spike) && !case$B[[info$budget]]) return(if(!value) list(case))
    if(is.prior.R2_budget(prior)){
      if(!group$all_gated || group$truncated) return(if(value) list(case))
      if(!value) return(list(.bt_fi_pin(case, stats::setNames(rep(FALSE, group$K), group$gated))))
      return(lapply(seq_len(group$K), function(j){
        .bt_fi_pin(case, stats::setNames(seq_len(j) == j, group$gated[seq_len(j)]))
      }))
    }
    if(!info$term %in% group$gated) return(if(value) list(case))
  }else{
    member <- layout$ordinary[[info$term]]
    if(!is.null(member$presence)){
      labels <- attr(prior, "components", exact = TRUE)
      if(!all(labels %in% c("null", "alternative"))){
        .bt_fi_stop("Conditional mixture quantities require null and alternative component labels.",
                    unavailable = TRUE)
      }
      take <- (labels == "alternative") == value
      return(lapply(c(FALSE, TRUE), function(state){
        prob <- sum(member$conditional[take & member$presence == state])
        if(!prob) return(NULL)
        case$log_prob <- case$log_prob + log(prob)
        .bt_fi_pin(case, stats::setNames(state, info$term))
      }))
    }
  }
  list(.bt_fi_pin(case, stats::setNames(value, info$term)))
}

.bt_fi_large_condition <- function(layout, priors, flags){

  .bt_fi_require_cases(layout)
  cases <- layout$cases
  for(name in names(flags)){
    prior <- priors[[name]]
    cases <- Filter(Negate(is.null), do.call(c, lapply(cases, function(case){
      .bt_fi_event_pins(layout, case, prior, flags[[name]])
    })))
    if(!length(cases)){
      layout$log_mass <- -Inf
      return(layout)
    }
    if(length(cases) > .bt_R2_law_max_states){
      .bt_fi_stop("The joint formula condition exceeds the exact prior state limit.", unavailable = TRUE)
    }
    term <- .bt_fi_info(prior)$term
    if(!is.null(term) && !is.null(layout$ordinary[[term]]$presence)){
      item <- layout$ordinary[[term]]
      take <- (attr(prior, "components", exact = TRUE) == "alternative") == flags[[name]]
      for(state in c(FALSE, TRUE)){
        rows <- item$presence == state
        if(any(rows & take)){
          item$conditional[rows & !take] <- 0
          item$conditional[rows] <- item$conditional[rows] / sum(item$conditional[rows])
        }
      }
      layout$ordinary[[term]] <- item
    }
  }
  cases <- lapply(cases, .bt_fi_reweight)
  layout$log_mass <- .bt_R2_log_sum(vapply(cases, `[[`, numeric(1), "log_prob"))
  layout$cases <- lapply(cases, function(case){
    case$log_prob <- case$log_prob - layout$log_mass
    case
  })
  layout
}

.bt_fi_large_conditioned_core <- function(core, layout, name){

  if(!is.null(core$gates$spike)){
    on <- vapply(layout$cases, function(case) case$B[[name]], logical(1))
    prob <- exp(vapply(layout$cases, `[[`, numeric(1), "log_prob"))
    core$gates$spike$p <- sum(prob[on])
    core$gates$spike$q <- sum(prob[!on])
  }
  if(core$gates$K > 0L) core$gates$dilution <- .bt_fi_large_budget(layout, name)
  core
}
