#' Inclusion gates for ordinary formula terms
#'
#' @description A named declaration in the formula prior list of [JAGS_formula()]
#' or in a formula's list in `JAGS_fit(formula_prior_list = )`. Each selected
#' term keeps its coefficient prior as its slab. One gate controls all columns
#' of the term, including all contrasts of a factor or an interaction.
#'
#' @param terms Character vector of formula terms, excluding the intercept.
#' @param inclusion A point prior on an inclusion probability, an untruncated
#' Beta prior on one shared rate, or a named list of independent probability
#' priors for the listed terms, as in [prior_R2()].
#' @param dilution Nonnegative exponent of the design determinant. A supplied
#' value applies to all inclusion owners of this formula. Omit it to inherit
#' an explicit value on another declaration, or zero when none is given.
#' @return A `formula_inclusion` declaration. Its name must differ from the
#' names of the formula terms and the other prior declarations.
#' @examples
#' selection <- formula_inclusion(c("x", "z"), prior("beta", list(1, 1)), dilution = 1)
#' JAGS_formula(~ x + z, "mu", data.frame(x = 1:5, z = c(2, 1, 4, 3, 5)),
#'   list(intercept = prior("normal", list(0, 5)), x = prior("normal", list(0, 1)),
#'        z = prior("normal", list(0, 1)), selection = selection))
#' @export
formula_inclusion <- function(terms = NULL, inclusion = NULL, dilution = 0){

  given <- !missing(dilution)
  tryCatch({
    if(is.null(terms) != is.null(inclusion)){
      .bt_fi_stop("Supply 'terms' and 'inclusion' together in formula_inclusion().")
    }
    if(!is.null(terms)){
      terms <- .bt_R2_check_terms(terms)
      law <- .bt_R2_check_inclusion(inclusion, terms)
      if(identical(law$form, "terms") && length(law$laws) != length(terms)){
        .bt_fi_stop("Supply one inclusion probability prior for each term of formula_inclusion().")
      }
    }
    out <- list(terms = terms, inclusion = inclusion)
    if(given) out$dilution <- .bt_R2_check_dilution(dilution)
    structure(out, class = "formula_inclusion")
  }, error = function(e){
    if(inherits(e, "BayesTools_formula_inclusion_invalid")) stop(e)
    .bt_fi_stop(conditionMessage(e))
  })
}

#' @rdname formula_inclusion
#' @param x A formula inclusion declaration.
#' @param ... Additional arguments passed to the inclusion prior's print method.
#' @export
print.formula_inclusion <- function(x, ...){

  cat("Formula inclusion for ", if(length(x$terms)) paste(x$terms, collapse = ", ") else "existing gates", "\n", sep = "")
  if(is.prior(x$inclusion)){
    cat(if(is.prior.point(x$inclusion)) "Fixed probability " else "Shared rate ")
    print(x$inclusion, ...)
  }else{
    for(term in names(x$inclusion)){
      cat(term, " ")
      print(x$inclusion[[term]], ...)
    }
  }
  cat("Dilution exponent ", if(is.null(x$dilution)) "inherited" else format(x$dilution), "\n", sep = "")
  invisible(x)
}

.bt_fi_stop <- function(..., unavailable = FALSE){
  stop(errorCondition(paste0(...), class = if(unavailable)
    c("BayesTools_formula_inclusion_unavailable", "BayesTools_R2_unavailable") else
    c("BayesTools_formula_inclusion_invalid", "BayesTools_R2_invalid"), call = NULL))
}

.bt_fi_declarations <- function(prior_list){

  selected <- vapply(prior_list, inherits, logical(1), what = "formula_inclusion")
  if(!any(selected)) return(NULL)
  names <- names(prior_list)
  if(is.null(names) || anyNA(names[selected]) || any(!nzchar(names[selected])) ||
     any(names[selected] %in% names[duplicated(names)])){
    .bt_fi_stop("Give every formula_inclusion() declaration a distinct name in the formula prior list.")
  }
  declarations <- prior_list[selected]
  for(name in names(declarations)){
    tryCatch(.bt_check_jags_node_name(name, "name"), error = function(e) .bt_fi_stop(conditionMessage(e)))
    declarations[[name]] <- do.call(formula_inclusion, unclass(declarations[[name]]))
  }
  declarations
}

.bt_fi_exponent <- function(declarations, budgets){

  owners <- c(declarations, budgets)
  given <- vapply(owners, function(x) !is.null(x$dilution), logical(1))
  if(!any(given)) return(0)
  values <- vapply(owners[given], `[[`, numeric(1), "dilution")
  if(length(unique(values)) != 1L){
    .bt_fi_stop("The formula has conflicting dilution exponents in ",
                paste(paste0("'", names(values), "' (", values, ")"), collapse = ", "),
                ". Supply one common 'dilution' value or omit it on the other entries.")
  }
  unname(values[1L])
}

# The declaration owns inclusion only. Move the term multiplier onto
# the whole spike-and-slab prior, retaining the original slab's attributes.
.bt_fi_assign <- function(priors, declarations, model_terms, budgets){

  keys <- .bt_R2_term_key(model_terms)
  claimed <- list()
  for(name in names(declarations)){
    if(name %in% c(model_terms, names(budgets), .JAGS_formula_default_prior_names())){
      .bt_fi_stop("The formula_inclusion() name '", name, "' is already used by the formula.")
    }
    spec <- declarations[[name]]
    for(label in spec$terms){
      term <- model_terms[match(.bt_R2_term_key(label), keys)]
      if(is.na(term) || is.null(priors[[term]])){
        .bt_fi_stop("The term '", label, "' of formula_inclusion() '", name,
                    "' needs a formula term with its own coefficient prior.")
      }
      slab <- priors[[term]]
      previous <- if(!is.null(claimed[[term]])){
        paste0("formula_inclusion() '", claimed[[term]], "'")
      }else if(is.prior.R2(slab)){
        paste0("R-squared budget '", slab$budget$name, "'")
      }else if(is.prior.mixture(slab) || is.prior.spike_and_slab(slab)){
        "its own inclusion or mixture prior"
      }
      if(!is.null(previous)){
        .bt_fi_stop("The term '", label, "' is owned by both ", previous,
                    " and formula_inclusion() '", name, "'. Declare its inclusion only once.")
      }
      if(is.prior.ordered(slab) || .bt_has_regularized_term(slab) || .bt_R2_is_exclusion_prior(slab)){
        .bt_fi_stop("The term '", label, "' needs an ordinary nonzero slab for formula_inclusion().",
                    unavailable = TRUE)
      }
      inclusion <- if(is.prior(spec$inclusion)) spec$inclusion else
        spec$inclusion[[match(.bt_R2_term_key(label), .bt_R2_term_key(names(spec$inclusion)))]]
      multiplier <- attr(slab, "multiply_by", exact = TRUE)
      attr(slab, "multiply_by") <- NULL
      gated <- prior_spike_and_slab(slab, inclusion, prior_weights = .prior_model_weight(slab))
      attr(gated, "multiply_by") <- multiplier
      attr(gated, "inclusion_owner") <- name
      priors[[term]] <- gated
      claimed[[term]] <- name
    }
  }
  priors
}

# A formula owner records one raw gate per eligible term, keeping a
# separate index for an explicit budget spike. Never identify a gate by
# inspecting the sampled coefficient.
.bt_fi_info <- function(prior){
  attr(prior, "formula_inclusion", exact = TRUE)
}

.bt_fi_ordinary <- function(prior, name, law_of){

  if(is.prior.spike_and_slab(prior)){
    law <- tryCatch(.bt_R2_probability_law(.get_spike_and_slab_inclusion(prior), name),
                    error = function(e) .bt_fi_stop("The gate of '", name, "' is unavailable: ",
                      conditionMessage(e), unavailable = TRUE))
    return(list(prob = law$p, hyper = law, presence = NULL))
  }
  present <- vapply(prior, function(component){
    role <- .bt_R2_dilution_coefficient_law(component, law_of)$kind
    if(!role %in% c("zero", "constant", "varies")){
      .bt_fi_stop("The mixture of '", name, "' does not establish structural presence in each branch.",
                  unavailable = TRUE)
    }
    role != "zero"
  }, logical(1))
  weights <- attr(prior, "prior_weights", exact = TRUE)
  weights <- weights / sum(weights)
  prob <- sum(weights[present])
  if(!any(present) || all(present) || prob <= 0 || prob >= 1){
    .bt_fi_stop("The mixture of '", name, "' has no resolved presence gate.", unavailable = TRUE)
  }
  list(prob = prob, presence = present, weights = weights,
       conditional = weights / ifelse(present, prob, sum(weights[!present])))
}

.bt_fi_layout <- function(priors, declarations, parameter, model_terms, budgets, context, omega){

  terms <- setdiff(model_terms, "intercept")
  law_of <- .bt_R2_dilution_law_cache(context)
  ordinary <- list()
  groups <- list()
  common <- list()
  for(term in terms){
    prior <- priors[[term]]
    if(is.prior.R2(prior)) next
    owner <- attr(prior, "inclusion_owner", exact = TRUE)
    if(is.null(owner) && (omega == 0 || !is.prior.mixture(prior))) next
    name <- paste0(parameter, "_", term)
    role <- .bt_R2_dilution_prior_role(prior, context, name, law_of)
    if(!identical(as.vector(role), "owner")){
      if(is.null(owner)) next
      .bt_fi_stop("The declared gate of '", term, "' does not switch a nonzero slab on and off.")
    }
    info <- .bt_fi_ordinary(prior, name, law_of)
    info$node <- paste0(name, "_indicator")
    info$name <- name
    info$owner <- if(is.null(owner)) term else owner
    ordinary[[term]] <- info
    if(!is.null(owner) && is.prior(declarations[[owner]]$inclusion) &&
       identical(info$hyper$type, "beta")){
      common[[owner]] <- c(common[[owner]], term)
    }
  }
  for(id in names(common)){
    members <- common[[id]]
    hyper <- ordinary[[members[1L]]]$hyper
    groups[[id]] <- list(gated = members, K = length(members), truncated = FALSE,
      law = list(type = "shared", a = hyper$a, b = hyper$b, pi = rep(hyper$p, length(members))))
    for(term in members) ordinary[[term]]$shared <- members
  }
  independent <- setdiff(names(ordinary), unlist(common, use.names = FALSE))
  if(length(independent)){
    prob <- unname(vapply(ordinary[independent], `[[`, numeric(1), "prob"))
    groups[[".ordinary"]] <- list(gated = independent, K = length(independent), truncated = FALSE,
      law = list(type = "fixed", pi = prob, pi_closed = 1 - prob))
  }
  for(name in names(budgets)){
    core <- priors[[name]]
    if(!is.prior.R2_budget(core) || (core$gates$K == 0L && is.null(core$gates$spike))) next
    group <- core$gates
    group$terms <- core$terms
    group$total <- core$total_name
    group$nodes <- .bt_R2_core_nodes(core)
    groups[[name]] <- group
  }
  gated <- unlist(lapply(groups, `[[`, "gated"), use.names = FALSE)
  protected <- names(Filter(function(group) !is.null(group$spike), groups))
  raw <- stats::setNames(character(length(gated)), gated)
  for(term in names(ordinary)){
    info <- ordinary[[term]]
    raw[[term]] <- if(is.null(info$presence)) info$node else
      paste0("(", paste0("equals(", info$node, ", ", which(info$presence), ")", collapse = " + "), ")")
  }
  for(group in groups) if(!is.null(group$total) && group$K > 0L) raw[group$gated] <- group$nodes$gates
  list(id = parameter, omega = omega, groups = groups, ordinary = ordinary,
       protected = protected, gated = gated, raw = raw, declarations = declarations)
}

.bt_fi_log_base <- function(group, G){

  if(group$K == 0L) return(rep(0, nrow(G)))
  subset <- G[, group$gated, drop = FALSE]
  log_weight <- .bt_R2_gate_log_configuration_probability(group, subset)
  if(group$truncated){
    log_weight[rowSums(subset) == 0L] <- -Inf
    log_weight <- log_weight - .bt_R2_log_sum(log_weight)
  }
  log_weight
}

# One joint configuration law for the formula. Protected budget indicators
# are first in the lookup order. Every stratum gets its own normalizer,
# preserving the prior mass of each spike and avoiding an observed tilt in
# table-backed models. Off-budget rows keep their base raw-gate law.
.bt_fi_table <- function(layout, geometry){

  K <- length(layout$gated)
  J <- length(layout$protected)
  bits <- .bt_R2_dilution_gate_matrix(K + J)
  G <- bits[, J + seq_len(K), drop = FALSE]
  B <- bits[, seq_len(J), drop = FALSE]
  colnames(G) <- layout$gated
  colnames(B) <- layout$protected
  active <- G
  log_spikes <- rep(0, nrow(G))
  for(name in layout$protected){
    group <- layout$groups[[name]]
    on <- B[, name]
    log_spikes <- log_spikes + ifelse(on, log(group$spike$p), log(.bt_R2_spike_off(group)))
    active[!on, group$gated] <- FALSE
    for(term in setdiff(group$terms, group$gated)){
      active <- cbind(active, on)
      colnames(active)[ncol(active)] <- term
    }
  }
  base <- Reduce(`+`, lapply(layout$groups, .bt_fi_log_base, G = G))
  log_D <- rep(0, nrow(G))
  if(layout$omega > 0){
    det <- .bt_R2_dilution_log_determinants(geometry, K, integer(), masks = active)
    log_D <- det$log_D
  }
  strata <- rep(seq_len(2^J), times = 2^K)
  log_mass <- rep(-Inf, nrow(G))
  for(b in unique(strata)){
    rows <- which(strata == b & is.finite(base))
    supported <- rows[is.finite(log_D[rows])]
    if(!length(supported)){
      .bt_fi_stop("A positive-probability spike configuration of formula '", layout$id,
                  "' admits no linearly independent set of selected terms. Remove aliases or change the gates.")
    }
    shift <- max(log_D[supported])
    log_w <- base[supported] + layout$omega * (log_D[supported] - shift)
    log_Z <- .bt_R2_log_sum(log_w)
    if(layout$omega > 0){
      others <- setdiff(rows, supported)
      uncertain <- base[others] + layout$omega * (det$upper[others] - shift) - log_Z
      error <- log_w - log_Z + .bt_R2_log_expm1(layout$omega * det$error[supported])
      if(.bt_R2_log_sum(c(error, uncertain)) > log(.bt_R2_dilution_ambiguity_tolerance)){
        .bt_fi_stop("The rank of a selected design in formula '", layout$id,
                    "' leaves its dilution weights unresolved. Remove or combine collinear terms.", unavailable = TRUE)
      }
    }
    log_mass[supported] <- log_spikes[supported] + log_w - log_Z
  }
  # The spike prefix merely indexes the term conditionals. Its own
  # prior is emitted by each budget, not sampled from this table.
  prefix <- c(vapply(layout$groups[layout$protected], function(g) g$nodes$indicator, character(1)),
              layout$raw)
  lookup <- .bt_R2_dilution_conditionals(log_mass, ncol(bits), layout$id, names(prefix))
  constants <- list()
  syntax <- stats::setNames(character(K), layout$gated)
  for(i in seq_len(K)){
    j <- J + i
    if(j == 1L){
      syntax[i] <- .JAGS_prior_number(lookup[[j]])
    }else{
      name <- paste0(layout$id, "_selection_gate", i)
      earlier <- seq_len(j - 1L)
      index <- paste0(.JAGS_prior_number(2^(earlier - 1L)), " * ", prefix[earlier], collapse = " + ")
      constants[[name]] <- lookup[[j]]
      syntax[i] <- paste0(name, "[1 + ", index, "]")
    }
  }
  # Start in a supported maximal set in the all-slab stratum.
  rows <- which(rowSums(B) == J)
  starts <- .bt_R2_dilution_maximal_rows(G[rows, , drop = FALSE], which(is.finite(log_mass[rows])))
  layout$mode <- "table"
  layout$G <- G
  layout$B <- B
  layout$log_D <- log_D
  layout$log_prob <- log_mass
  layout$starts <- G[rows[starts], , drop = FALSE]
  layout$syntax <- syntax
  layout$data <- constants
  layout
}

# The complete term assignment is known here, including the factor
# contrasts, transformations and the independent R2 budget of each term.
.bt_fi_design <- function(layout, priors, budgets, columns, model_terms, context){

  always <- unlist(lapply(layout$groups[layout$protected], function(group){
    setdiff(group$terms, group$gated)
  }), use.names = FALSE)
  selected <- c(layout$gated, always)
  .bt_R2_dilution_design(
    budget = list(name = layout$id), gates = list(gated = layout$gated,
      spike = if(length(always)) TRUE), budget_terms = selected, prior_list = priors,
    budgets = budgets, terms_indexes = columns, model_terms = model_terms, context = context)
}

.bt_fi_bind <- function(priors, declarations, budgets, parameter, model_terms, columns,
                        matrix, weights, context, omega){

  layout <- .bt_fi_layout(priors, declarations, parameter, model_terms, budgets, context, omega)
  if(!length(layout$gated)){
    .bt_fi_stop("Formula '", parameter, "' has no optional coefficients for formula_inclusion().")
  }
  if(omega == 0){
    layout$mode <- "base"
    if(!length(layout$ordinary)) .bt_fi_stop("Specify at least one inclusion gate or a positive dilution exponent.")
  }else{
    design <- .bt_fi_design(layout, priors, budgets, columns, model_terms, context)
    X <- unclass(as.matrix(matrix))
    attr(X, "assign") <- NULL
    attr(X, "contrasts") <- NULL
    layout$multipliers <- design$multipliers
    if(length(layout$protected) + length(layout$gated) <= .bt_R2_dilution_max_gates){
      geometry <- .bt_R2_dilution_bases(X, design$compulsory_columns, design$blocks,
                                        parameter, design$intercept, weights)
      layout <- .bt_fi_table(layout, geometry)
    }else{
      layout <- .bt_fi_large(layout, design, X, weights)
    }
  }
  .bt_fi_attach(priors, layout)
}

.bt_fi_attach <- function(priors, layout){

  for(term in names(layout$ordinary)){
    info <- layout$ordinary[[term]]
    member <- list(joint = layout, term = term)
    member$prob <- .bt_fi_member_prob(layout, term)
    if(identical(layout$mode, "table")){
      if(member$prob <= 0 || member$prob >= 1){
        .bt_fi_stop("The gate of '", term, "' has a degenerate prior after dilution. ",
                    "Remove redundant terms or reduce dilution.", unavailable = TRUE)
      }
    }
    # The marginal label weights keep the relative probabilities within
    # each class. The joint record keeps the original declaration.
    if(!is.null(info$presence) && !is.na(member$prob)){
      attr(priors[[term]], "prior_weights") <- info$conditional * ifelse(info$presence, member$prob, 1 - member$prob)
    }
    attr(priors[[term]], "formula_inclusion") <- member
  }
  if(layout$omega > 0) for(name in names(layout$groups)){
    group <- layout$groups[[name]]
    if(is.null(group$total)) next
    core <- priors[[name]]
    if(group$K > 0L){
      core$gates$dilution <- if(identical(layout$mode, "table")){
        .bt_fi_budget_table(layout, name)
      }else .bt_fi_large_budget(layout, name)
    }
    attr(core, "formula_inclusion") <- list(joint = layout, budget = name)
    priors[[name]] <- core
    for(term in core$terms){
      priors[[term]]$core <- core
      attr(priors[[term]], "formula_inclusion") <- list(joint = layout, budget = name, term = term)
    }
  }
  priors
}

# Marginalize complete joint rows over the other owners only *after*
# tilting and normalizing within every protected spike configuration.
.bt_fi_budget_table <- function(layout, name){

  group <- layout$groups[[name]]
  K <- group$K
  local <- .bt_R2_dilution_gate_matrix(K)
  colnames(local) <- group$gated
  id <- as.vector(layout$G[, group$gated, drop = FALSE] %*% 2^(seq_len(K) - 1L)) + 1
  collapse <- function(keep){
    out <- rep(-Inf, nrow(local))
    indices <- which(keep & is.finite(layout$log_prob))
    if(length(indices)){
      rows <- split(indices, id[indices])
      out[as.integer(names(rows))] <- vapply(rows, function(i) .bt_R2_log_sum(layout$log_prob[i]), numeric(1))
      out <- out - .bt_R2_log_sum(out)
    }
    out
  }
  slab <- if(is.null(group$spike)) rep(TRUE, nrow(layout$G)) else layout$B[, name]
  log_slab <- collapse(slab)
  log_base <- if(is.null(group$spike)) log_slab else collapse(!slab)
  list(mode = "joint", omega = layout$omega, gated = group$gated, gates = local,
       log_slab = log_slab, log_base = log_base, log_D = layout$log_D,
       starts = .bt_R2_dilution_maximal_rows(local, which(is.finite(log_slab))),
       conditional = .bt_R2_dilution_conditionals(log_slab, K, name, group$gated),
       multipliers = layout$multipliers)
}

.bt_fi_constants <- function(priors){

  for(prior in priors){
    info <- .bt_fi_info(prior)
    if(!is.null(info)) return(info$joint$data)
  }
  NULL
}

.bt_fi_probability <- function(prior){

  info <- .bt_fi_info(prior)
  if(is.null(info) || !is.null(info$budget)){
    return(mean(.get_spike_and_slab_inclusion(prior)))
  }
  if(is.na(info$prob)) .bt_R2_large_unavailable(info$joint$gates, "the tilted configuration law has no exact provider")
  info$prob
}

.bt_fi_spike_syntax <- function(prior, parameter_name, variable, numeric_literals){

  info <- .bt_fi_info(prior)
  layout <- info$joint
  term <- info$term
  member <- layout$ordinary[[term]]
  inclusion <- paste0(parameter_name, "_inclusion")
  first <- if(is.null(member$shared)) term else member$shared[[1L]]
  law <- member$hyper
  rate <- if(!identical(first, term)){
    paste0(inclusion, " <- ", layout$ordinary[[first]]$name, "_inclusion")
  }else if(identical(law$type, "beta") && identical(layout$mode, "table")){
    terms <- if(is.null(member$shared)) term else member$shared
    count <- paste0("(", paste(layout$raw[terms], collapse = " + "), ")")
    paste0(inclusion, " ~ dbeta(", .JAGS_prior_number(law$a), " + ", count,
           ", ", .JAGS_prior_number(law$b), " + (", length(terms), " - ", count, "))")
  }else{
    .JAGS_add_priors.fun(stats::setNames(list(.get_spike_and_slab_inclusion(prior)), inclusion), numeric_literals)
  }
  probability <- if(identical(layout$mode, "table")) layout$syntax[[term]] else inclusion
  paste0(.JAGS_add_priors.fun(variable, numeric_literals), rate, "\n",
         member$node, " ~ dbern(", probability, ")\n",
         .bt_deterministic_node_emit(.bt_dnode_prior_mixture(parameter_name, prior)), "\n")
}

.bt_fi_mixture_weights <- function(prior){

  info <- .bt_fi_info(prior)
  member <- info$joint$ordinary[[info$term]]
  if(identical(info$joint$mode, "table")){
    p <- info$joint$syntax[[info$term]]
    return(paste0(.JAGS_prior_number(member$conditional), " * ",
                  ifelse(member$presence, p, paste0("(1 - ", p, ")"))))
  }
  .JAGS_prior_number(member$weights)
}

.bt_fi_initial <- function(priors, init, chain){

  for(name in names(priors)){
    prior <- priors[[name]]
    info <- .bt_fi_info(prior)
    if(is.null(info)) next
    layout <- info$joint
    if(!is.null(info$budget) && !is.prior.R2_budget(prior)) next
    start <- if(identical(layout$mode, "table")){
      layout$starts[(chain - 1L) %% nrow(layout$starts) + 1L, ]
    }else stats::setNames(rep(TRUE, length(layout$gated)), layout$gated)
    if(!is.null(info$budget)){
      terms <- prior$gates$gated
      if(length(terms)) init[[paste0(name, "_gate")]] <- as.numeric(start[terms])
    }else{
      term <- info$term
      member <- layout$ordinary[[term]]
      if(!is.null(member$shared) && member$shared[1L] != term) init[[paste0(name, "_inclusion")]] <- NULL
      if(identical(layout$mode, "base")) next
      init[[member$node]] <- if(is.null(member$presence)) as.numeric(start[[term]]) else
        which(member$presence == start[[term]])[1L]
    }
  }
  init
}
