# A group is a single owner of the joint law. A term prior carries the
# corresponding one-dimensional marginal and a reference to that same law.
.bt_g_assign_terms <- function(prior_list, model_terms, model_terms_type, random){

  group <- vapply(prior_list, inherits, logical(1), "BayesTools_g")
  if(!any(group)) return(prior_list)
  if(random){
    .bt_g_unavailable("Shared g priors are unavailable with random effects. Use a fixed-effects formula or separate coefficient priors.")
  }
  labels <- names(prior_list)
  if(is.null(labels) || anyNA(labels) || any(!nzchar(labels)) || anyDuplicated(labels)){
    .bt_g_stop("Give every shared g group a unique name in the formula prior list.")
  }
  groups <- prior_list[group]
  prior_list <- prior_list[!group]
  terms <- setdiff(model_terms, "intercept")
  keys <- .bt_R2_term_key(terms)
  if(any(names(groups) %in% c(model_terms, .JAGS_formula_default_prior_names()))){
    .bt_g_stop("Name each shared g group separately from formula terms and defaults.")
  }
  budgets <- Filter(is.R2_budget, prior_list)
  if(any(vapply(budgets, function(b) !is.null(.bt_R2_weights_name(b)), logical(1)))){
    .bt_g_unavailable("A shared g prior is unavailable in a formula with observation weights. Use an unweighted model or a weighted R-squared budget.")
  }
  regularized <- lapply(prior_list, function(p){
    if(is.prior.regularized(p)) p else attr(p, "regularized_spec", exact = TRUE)
  })
  regularized <- Filter(Negate(is.null), regularized[!names(regularized) %in% model_terms])
  others <- c(budgets, regularized)
  reserved <- .bt_R2_term_key(unlist(lapply(others, "[[", "terms"), use.names = FALSE))
  implicit <- vapply(groups, function(g) is.null(g$terms), logical(1))
  if(sum(implicit) > 1L || (any(implicit) && any(vapply(others, function(g) is.null(g$terms), logical(1))))){
    .bt_g_stop("When several groups supply priors, at most one may omit 'terms'.")
  }
  for(group in names(groups)[order(implicit)]){
    spec <- groups[[group]]
    .bt_g_validate(.bt_check_jags_node_name(group, "shared g group name"))
    if(any(endsWith(group, .bt_R2_generated_suffixes)) || grepl("intercept", group, fixed = TRUE)){
      .bt_g_stop(paste0("The shared g group name '", group, "' uses a reserved name or suffix. Rename the group."))
    }
    if(!is.null(attr(spec, "multiply_by", exact = TRUE))){
      .bt_g_stop("Use 'sigma' in 'prior_g()' to specify the multiplier of the coefficients.")
    }
    members <- if(is.null(spec$terms)){
      factor_default <- !is.null(prior_list[["__default_factor"]]) & model_terms_type[terms] == "factor"
      terms[!terms %in% names(prior_list) & !keys %in% reserved & !factor_default]
    }else{
      terms[match(.bt_R2_term_key(spec$terms), keys)]
    }
    if(!length(members) || anyNA(members) || any(members %in% names(prior_list)) ||
       any(.bt_R2_term_key(members) %in% reserved)){
      .bt_g_stop(paste0("The shared g group '", group,
        "' needs distinct non-intercept terms of the formula without another prior. Check 'terms'."))
    }
    bad <- members[model_terms_type[members] != "continuous"]
    if(length(bad)){
      .bt_g_stop(paste0("The shared g group '", group, "' needs one continuous column per term. Give '",
                         bad[[1L]], "' its own factor prior."))
    }
    spec$terms <- members
    spec$name <- group
    spec$inclusion <- .bt_g_validate(.bt_R2_check_inclusion(spec$inclusion, members))
    # Stubs only establish the coefficient shape and multiplier. Binding
    # replaces them once the design and any standardization are known.
    for(i in seq_along(members)){
      stub <- prior("normal", list(0, 1))
      attr(stub, "multiply_by") <- spec$sigma
      attr(stub, "g_declaration") <- spec
      prior_list[[members[i]]] <- stub
    }
  }
  prior_list
}

.bt_g_binding <- function(priors, parameter, model_matrix, terms_indexes, model_terms, data){

  declarations <- Filter(Negate(is.null), lapply(priors, attr, which = "g_declaration", exact = TRUE))
  if(!length(declarations)) return(list(priors = priors, data = data))
  groups <- vapply(declarations, "[[", "", "name")
  for(spec in declarations[!duplicated(groups)]){
    terms <- gsub(":", "__xXx__", spec$terms, fixed = TRUE)
    K <- length(terms)
    n <- nrow(model_matrix)
    columns <- match(match(terms, model_terms), terms_indexes)
    if(anyNA(columns)) .bt_g_stop("The shared g terms could not be matched to the fitted design.")
    X <- model_matrix[, columns, drop = FALSE]
    if(any(!is.finite(X)) || n <= K || any(vapply(seq_len(K), function(j) all(X[, j] == X[[1L, j]]), logical(1)))){
      .bt_g_invalid_design(spec$name)
    }
    G <- unname(.bt_R2_metric(X))
    if(any(!is.finite(G)) || any(diag(G) <= 0)) .bt_g_invalid_design(spec$name)
    # Check rank in dimensionless units. The actual precision keeps the
    # original column scales, including any formula_scale transformation.
    R <- tryCatch(chol(stats::cov2cor(G)), error = function(e) NULL)
    if(is.null(R) || min(diag(R)) <= sqrt(.Machine$double.eps)) .bt_g_invalid_design(spec$name)
    R <- sweep(R, 2L, sqrt(diag(G)), "*")
    g <- spec$g
    if(inherits(g, "BayesTools_hyper_g")){
      g <- structure(list(distribution = "hyper_g", parameters = list(a = g$a, n = n),
                          truncation = list(lower = 0, upper = Inf), prior_weights = 1),
                     class = c("prior", "prior.simple"))
    }
    owner <- paste0(parameter, "_", spec$name)
    coefficients <- paste0(parameter, "_", terms)
    gates <- .bt_g_validate(.bt_R2_gate_structure(spec, terms, spec$terms))
    gated <- terms %in% gates$gated
    gram_name <- paste0("prior_par_G_", owner)
    if(gram_name %in% names(data) || spec$name %in% names(priors) ||
       spec$sigma %in% c(owner, coefficients)){
      .bt_g_stop(paste0("A node of shared g group '", spec$name, "' conflicts with a term, multiplier or data column. Rename the group."))
    }
    data[[gram_name]] <- if(K == 1L) as.numeric(G) else G
    block <- list(owner = owner, name = spec$name, terms = coefficients, gram = G, chol = R, g = g,
                  sigma = spec$sigma,
                  gram_name = gram_name, gated = gated, law = gates$law)
    scales <- sqrt(diag(chol2inv(R)))
    if(any(!is.finite(scales)) || any(scales <= 0)) .bt_g_invalid_design(spec$name)
    for(j in seq_along(terms)){
      stub <- priors[[terms[j]]]
      term <- .bt_g_marginal(block, scales[[j]])
      if(gated[j]){
        inclusion <- if(identical(gates$law$type, "shared")){
          prior("beta", list(gates$law$a, gates$law$b))
        }else{
          prior("point", list(gates$law$pi[match(terms[j], gates$gated)]))
        }
        term <- prior_spike_and_slab(term, prior_inclusion = inclusion)
      }
      for(field in c("multiply_by", "interaction", "interaction_terms")){
        attr(term, field) <- attr(stub, field, exact = TRUE)
      }
      attr(term, "g_term") <- block
      attr(term, "g_index") <- j
      priors[[terms[j]]] <- term
    }
    attr(g, "g_owner") <- block
    priors[[spec$name]] <- g
  }
  list(priors = priors, data = data)
}

.bt_g_invalid_design <- function(group){
  .bt_g_stop(paste0("The centred design of shared g group '", group,
    "' must have a finite positive definite Gram matrix. Remove constant or collinear columns or rescale the predictors."))
}

.bt_g_block <- function(prior){
  group <- attr(prior, "g_owner", exact = TRUE)
  if(is.null(group)) group <- attr(prior, "g_term", exact = TRUE)
  group
}

# The catalog and the estimates table name each gate by the same term.
.bt_g_label_parts_list <- function(prior_list){

  labels <- list()
  for(name in names(prior_list)){
    owner <- attr(prior_list[[name]], "g_owner", exact = TRUE)
    if(is.null(owner)) next
    parameter <- .bt_label_formula_parameter(prior_list[[name]])
    labels[[name]] <- .bt_label_parts(components = paste0(owner$name, "{g}"),
      formula_parameter = parameter, selector = name)
    for(term in owner$terms[owner$gated]){
      label <- substring(term, nchar(parameter) + 2L)
      node <- paste0(term, "_indicator")
      labels[[node]] <- .bt_label_parts(
        components = paste0(gsub("__xXx__", ":", label, fixed = TRUE), " (inclusion)"),
        formula_parameter = parameter, selector = node)
    }
  }
  labels
}

.bt_g_check_owners <- function(priors){
  for(name in names(priors)){
    block <- .bt_g_block(priors[[name]])
    if(is.null(block)) next
    if(!identical(block, attr(priors[[block$owner]], "g_owner", exact = TRUE))){
      .bt_stop_refit_required("A coefficient lacks its shared g owner. Supply the complete fitted formula priors.")
    }
    if(!identical(name, block$owner)) next
    scale <- if(is.character(block$sigma)) priors[[block$sigma]]
    if(!is.null(scale) && !.is_prior_expression(scale) &&
       !(is.prior.improper(scale) && identical(.bt_improper_type(scale), "scale"))){
      .bt_g_validate(.validate_strictly_positive_prior(scale, block$sigma))
    }
    if(!identical(.bt_JAGS_bridge_prior_semantics(priors[[name]]), .bt_JAGS_bridge_prior_semantics(block$g)) ||
       !all(vapply(block$terms, function(term) identical(attr(priors[[term]], "g_term", exact = TRUE), block), logical(1)))){
      .bt_stop_refit_required("The shared g prior and its terms disagree. Supply the complete fitted formula priors.")
    }
  }
  invisible(TRUE)
}

.bt_g_check_fitted <- function(fit){

  priors <- attr(fit, "prior_list", exact = TRUE)
  .bt_g_check_owners(priors)
  for(design in attr(fit, "formula_design", exact = TRUE)){
    if(!is.list(design)) next
    for(name in names(design$prior_list)){
      compiled <- design$prior_list[[name]]
      owner <- .bt_g_block(compiled)
      if(!identical(owner, .bt_g_block(priors[[name]])) ||
         (!is.null(owner) && !identical(.bt_JAGS_bridge_prior_semantics(compiled),
                                       .bt_JAGS_bridge_prior_semantics(priors[[name]])))){
        .bt_stop_refit_required("The fitted shared g group differs from its stored formula. Refit the model with the intended prior.")
      }
    }
  }
  invisible(TRUE)
}
