# Declared root shapes mirror the prior emitters; coordinates of one array
# occupy one root. No generated syntax or posterior draws are inspected.
.bt_prior_emitted_roots <- function(prior, parameter){

  roots <- list()
  add <- function(name, shape = integer()){
    roots[[name]] <<- as.integer(shape)
  }
  append <- function(p, name){
    nested <- .bt_prior_emitted_roots(p, name)
    roots[names(nested)] <<- nested
  }
  if(is.null(prior) || is.prior.none(prior)) return(roots)
  if(is.prior.weightfunction(prior) || is_prior_phacking(prior) || is_prior_bias(prior) ||
     inherits(prior, "prior.bias_mixture")){
    branches <- lapply(.selection_normalize_priors(prior), .selection_branch_info)
    has_selection <- vapply(branches, function(x) !is.null(x$selection), logical(1))
    has_phacking <- vapply(branches, function(x) !is.null(x$phacking), logical(1))
    if(any(has_selection) || any(has_phacking)){
      spec <- .bt_dnode_omega_spec(prior)
      multiple <- spec$uses_indicator
      add("sel_vector_rule")
      if(multiple) add("bias_indicator")
      for(k in seq_along(branches)){
        component <- if(multiple) k else NULL
        selection <- branches[[k]]$selection
        if(!is.null(selection)){
          nodes <- .weightfunction_component_node_names(selection, component,
            spec$global_cuts, force_one_sided = TRUE)
          add(nodes$omega_local, nodes$n_bins)
          if(identical(selection$weights$type, "cumulative")){
            if(nodes$n_bins == 2L) add(nodes$omega_ratio) else{
              add(nodes$eta, nodes$n_bins)
              add(nodes$std_eta, nodes$n_bins)
            }
          }else if(identical(selection$weights$type, "independent") &&
                   identical(selection$weights$scale, "log_omega") && nodes$n_bins > 1L){
            add(nodes$log_omega, nodes$n_bins)
          }
          if(multiple || nodes$needs_mapping) add(nodes$omega_target, spec$n_bins)
        }else if(multiple || !is.null(branches[[k]]$phacking)){
          add(if(multiple) paste0("omega_component_", k) else "omega", spec$n_bins)
        }
        if(multiple || !is.null(branches[[k]]$phacking)){
          for(field in c("alpha", "phack_kind", "pi_null", "beta_null")){
            add(.selection_phacking_node_name(field, component))
          }
          for(field in c("phack_z_source", "phack_z_dest")){
            add(.selection_phacking_node_name(field, component), 2L)
          }
        }
      }
      if(multiple){
        add("omega", spec$n_bins)
        for(field in c("alpha", "phack_kind", "pi_null", "beta_null")) add(field)
        if(any(has_phacking)){
          add("phack_z_source", 2L)
          add("phack_z_dest", 2L)
        }
      }
    }else if(inherits(prior, "prior.bias_mixture")) add("bias_indicator")
    if(inherits(prior, "prior.bias_mixture")){
      for(field in c("PET", "PEESE")){
        predicate <- if(field == "PET") is.prior.PET else is.prior.PEESE
        if(any(vapply(prior, predicate, logical(1)))){
          add(paste0(field, "_1"))
          add(field)
        }
      }
    }
    return(roots)
  }
  if(is.prior.regularized_term(prior)){
    add(parameter, if(is.prior.factor(prior)) .get_prior_factor_levels(prior) else integer())
    primitives <- .bt_regularized_primitives(prior)
    for(name in names(primitives)) append(primitives[[name]], name)
  }else if(is.prior.PET(prior) || is.prior.PEESE(prior)){
    add(if(is.prior.PET(prior)) "PET" else "PEESE")
  }else if(is.prior.spike_and_slab(prior)){
    append(.get_spike_and_slab_variable(prior), paste0(parameter, "_variable"))
    append(.get_spike_and_slab_inclusion(prior), paste0(parameter, "_inclusion"))
    add(paste0(parameter, "_indicator"))
    # the parameter has the shape of its variable (a factor or vector prior)
    add(parameter, roots[[paste0(parameter, "_variable")]])
  }else if(is.prior.mixture(prior)){
    add(paste0(parameter, "_indicator"))
    for(k in seq_along(prior)) append(prior[[k]], paste0(parameter, "_component_", k))
    # the parameter has the shape of the largest of its components
    component_shapes <- lapply(seq_along(prior), function(k) roots[[paste0(parameter, "_component_", k)]])
    add(parameter, component_shapes[[which.max(lengths(component_shapes))]])
  }else if(is.prior.factor(prior) || is.prior.vector(prior)){
    K <- if(is.prior.factor(prior)) .get_prior_factor_levels(prior) else prior$parameters$K
    add(parameter, K)
    if(is.prior.factor(prior) && (is.prior.treatment(prior) || is.prior.independent(prior))) return(roots)
    if(identical(prior$distribution, "dirichlet")){
      add(.JAGS_prior_dirichlet_eta_name(parameter), K)
    }else if(prior$distribution %in% c("mnormal", "mt")){
      add(paste0("prior_par1_", parameter), K)
      add(paste0("prior_par2_", parameter), c(K, K))
      if(identical(prior$distribution, "mt")){
        add(paste0("prior_par_s_", parameter))
        add(paste0("prior_par_z_", parameter), K)
      }
    }
  }else if(is.prior.simple(prior)) add(parameter)
  roots
}

.bt_ordered_total_emitted_roots <- function(prior, parameter){

  metadata <- .prior_ordered_metadata(prior)
  total_name <- .prior_ordered_total_name(parameter)
  if(metadata$theta_dim == 1L) return(.bt_prior_emitted_roots(prior$total, total_name))
  roots <- list()
  roots[[total_name]] <- as.integer(metadata$theta_dim)
  if(is.prior.spike_and_slab(prior$total)){
    roots[[paste0(total_name, "_variable")]] <- as.integer(metadata$theta_dim)
    inclusion <- .bt_prior_emitted_roots(.get_spike_and_slab_inclusion(prior$total), paste0(total_name, "_inclusion"))
    roots[names(inclusion)] <- inclusion
    roots[[paste0(total_name, "_indicator")]] <- integer()
  }
  roots
}

# The declared prior that owns the node 'node' of a model (a name or an
# indexed element such as "tau[2]") among the priors of 'prior_list', named by
# the nodes they declare as the fit combines them (formula priors under their
# compiled names, "<formula>_<term>"). The node is the parameter of an entry,
# an element of the vector, factor or ordered parameter of an entry, or a node
# that the prior of an entry generates (.bt_prior_generated_node()). Returns
# list(owner = <the name of the entry>, prior = <the prior whose law the node
# has: the entry, a spike-and-slab slab or inclusion prior, a mixture
# component, or the total of an ordered prior; NULL when the law of a
# generated node is not a declared prior>, kind = "prior", "spike_indicator"
# (the 0/1 indicator of a spike-and-slab prior 'prior'), "mixture_indicator"
# (the 1..K indicator of a mixture prior 'prior'), "positive" (a generated
# node that is positive with probability one: the Gamma variables and
# allocations of a Dirichlet law), "law" (a generated node whose law the
# emitter of its prior determines, such as the gates and allocations of an
# R-squared budget: 'law' = list(zero = <whether the coordinate can be exactly
# zero: TRUE, FALSE or NA>, support = <its support, or NULL>), of
# .bt_node_coordinate_law()) or "generated" (another generated node, such
# as the nodes of a weight function), coordinate = <the element index, or NULL>), or NULL for a
# node that no declared prior owns (a node of the caller's model text, the
# output of a formula). A prior_none() entry writes no node of its name (in
# JAGS_fit()'s 'prior_list' the node, if any, is the caller's), so it owns
# none; a formula term's prior_none() is compiled to a point at zero. Nor
# does an entry whose prior writes its nodes under their canonical names
# (.bt_prior_emits_key()): with list(aux = prior_PET(...)), the node 'PET'
# has the law of that prior and 'aux' is the caller's.
.bt_prior_node_owner <- function(node, prior_list){

  if(!is.character(node) || length(node) != 1L || length(prior_list) == 0L){
    return(NULL)
  }
  node <- trimws(node)
  base <- .bt_jags_parameter_base(node)
  index <- .bt_jags_node_index(node)
  coordinate <- if(length(index) == 1L && !is.na(index)) index
  owned <- function(owner, prior, kind = "prior", law = NULL){
    list(owner = owner, prior = prior, kind = kind, coordinate = coordinate, law = law)
  }
  # (the core of an R-squared budget is the entry of its realized total, a
  # node with its own law among those of the core)
  declares <- function(prior) is.prior(prior) && !is.prior.none(prior)
  if(declares(prior_list[[node]]) && .bt_prior_emits_key(prior_list[[node]], node)){
    coordinate <- NULL
    return(owned(node, prior_list[[node]]))
  }
  if(declares(prior_list[[base]]) && .bt_prior_emits_key(prior_list[[base]], base)){
    return(owned(base, prior_list[[base]]))
  }
  owners <- names(prior_list)[vapply(prior_list, declares, logical(1))]
  # (the owners whose name prefixes the node first; the primitives of a
  # regularized prior have names of their group)
  for(owner in unique(c(owners[startsWith(base, paste0(owners, "_"))], owners))){
    generated <- .bt_prior_generated_node(prior_list[[owner]], owner, base, index)
    if(!is.null(generated)){
      return(owned(owner, generated$prior, generated$kind, generated$law))
    }
  }
  # any other node that a prior of the list emits (a Dirichlet allocation of
  # an ordered prior, the parameters of a multivariate prior, the nodes of a
  # weight function)
  for(owner in owners){
    roots <- .bt_prior_emitted_roots(prior_list[[owner]], owner)
    if(is.prior.ordered(prior_list[[owner]])){
      roots <- c(roots, .bt_ordered_generated_roots(prior_list[[owner]], owner))
    }
    if(base %in% names(roots)){
      return(owned(owner, NULL, "generated"))
    }
  }

  NULL
}

# Whether the prior 'prior' of the entry 'key' writes the node of that name:
# not an R-squared budget (its node is its realized total, among those of its
# core), a PET or PEESE prior under another key (it writes 'PET' or 'PEESE'),
# nor a weight-function, p-hacking, composed bias or publication-bias mixture
# prior (it writes the nodes of .bt_prior_emitted_roots(), none of its key).
.bt_prior_emits_key <- function(prior, key){

  if(is.prior.R2_budget(prior) || is.prior.weightfunction(prior) || is_prior_phacking(prior) ||
     is_prior_bias(prior) || inherits(prior, "prior.bias_mixture")){
    return(FALSE)
  }
  if(is.prior.PET(prior) || is.prior.PEESE(prior)){
    return(identical(key, if(is.prior.PET(prior)) "PET" else "PEESE"))
  }

  TRUE
}

# The law of the node 'base' that the prior 'prior' of the parameter
# 'parameter' generates (the slab "<parameter>_variable", the inclusion prior
# "<parameter>_inclusion" and the indicator "<parameter>_indicator" of a
# spike-and-slab prior; the components "<parameter>_component_<k>" and the
# indicator of a mixture prior; the total "<parameter>_ordered_total" of an
# ordered prior; the global, local, slab and variance scales of a regularized
# prior that its term emits, .bt_regularized_primitives(), each with its
# declared law), recursively, as list(prior = , kind = ) of
# .bt_prior_node_owner(); the Gamma variables of a Dirichlet prior and the
# Dirichlet allocations of an ordered prior (with their Gamma variables) are
# of kind "law", with their Gamma and Beta laws (zero-free in double
# precision unless a small concentration makes a Gamma variable underflow
# with probability above .bt_R2_tau, .bt_law_continuous()), for numeric
# positive concentrations; "generated" otherwise. The nodes of the core of an
# R-squared budget (.bt_R2_core_nodes(), its realized total among them) are of
# kind "law", with the law of the coordinate 'index' (.bt_jags_node_index())
# that the core emits (.bt_R2_core_node_laws()). NULL when 'prior' generates
# no such node.
.bt_prior_generated_node <- function(prior, parameter, base, index = NULL){

  nested <- function(sub_prior, sub_parameter){
    if(identical(base, sub_parameter)){
      return(list(prior = sub_prior, kind = "prior"))
    }
    # (the auxiliaries of a vector prior end with its name, such as
    # "prior_par1_<name>")
    if(startsWith(base, paste0(sub_parameter, "_")) || endsWith(base, paste0("_", sub_parameter)) ||
       is.prior.regularized_term(sub_prior)){
      .bt_prior_generated_node(sub_prior, sub_parameter, base, index)
    }
  }
  # (the Gamma variables eta[k] ~ Gamma(alpha_k, 1) and their ratios, Beta
  # marginals that can underflow; .bt_law_continuous())
  dirichlet <- function(alpha, ratio){
    positive <- is.numeric(alpha) && length(alpha) > 0L && all(is.finite(alpha)) && all(alpha > 0)
    if(!positive){
      return(list(prior = NULL, kind = "generated"))
    }
    dep <- parameter
    # (an upper bound on the probability that JAGS's Gamma sampler leaves a
    # Gamma variable's law by an underflow, .bt_R2_gamma_sampler_underflow(),
    # as for the allocation coordinates of an R-squared budget)
    extra <- sum(vapply(alpha, .bt_R2_gamma_sampler_underflow, numeric(1)))
    coordinates <- lapply(seq_along(alpha), function(k){
      if(ratio && length(alpha) > 1L){
        .bt_law_continuous(c(0, 1), prior("beta", list(alpha[[k]], sum(alpha) - alpha[[k]])), dep = dep,
                           ulps = length(alpha) + 2L, extra = extra)
      }else if(ratio){
        .bt_law_point(1)
      }else .bt_law_continuous(c(0, Inf), prior("gamma", list(alpha[[k]], 1)), dep = dep)
    })
    list(prior = NULL, kind = "law", law = .bt_node_coordinate_law(.bt_law_node(coordinates), index))
  }
  if(is.prior.R2_budget(prior)){
    law <- .bt_R2_core_node_laws(prior)[[base]]
    return(if(!is.null(law)) list(prior = NULL, kind = "law", law = .bt_node_coordinate_law(law, index)))
  }
  # the nodes whose law the emitter of a multivariate or selection prior
  # fixes (.bt_prior_generated_laws()), and the node "PET" or "PEESE" that a
  # PET or PEESE prior writes under any entry name
  law <- .bt_prior_generated_laws(prior, parameter)[[base]]
  if(!is.null(law)){
    return(list(prior = NULL, kind = "law", law = .bt_node_coordinate_law(law, index)))
  }
  if((is.prior.PET(prior) && identical(base, "PET")) || (is.prior.PEESE(prior) && identical(base, "PEESE"))){
    return(list(prior = prior, kind = "prior"))
  }
  if(is.prior.regularized_term(prior)){
    primitives <- .bt_regularized_primitives(prior)
    for(name in names(primitives)){
      found <- nested(primitives[[name]], name)
      if(!is.null(found)){
        return(found)
      }
    }
    return(NULL)
  }
  if(is.prior.ordered(prior)){
    found <- nested(prior$total, .prior_ordered_total_name(parameter))
    if(!is.null(found)){
      return(found)
    }
    for(record in attr(prior, "ordered_metadata", exact = TRUE)$allocations){
      if(identical(record$spec$type, "dirichlet") &&
         base %in% c(record$node, .JAGS_prior_dirichlet_eta_name(record$node))){
        return(dirichlet(record$spec$alpha, ratio = identical(base, record$node)))
      }
    }
    return(NULL)
  }
  if((is.prior.vector(prior) || is.prior.factor(prior)) && !is.prior.mixture(prior) &&
     identical(prior$distribution, "dirichlet") && identical(base, .JAGS_prior_dirichlet_eta_name(parameter))){
    return(dirichlet(prior$parameters[["alpha"]], ratio = FALSE))
  }
  if(is.prior.spike_and_slab(prior)){
    if(identical(base, paste0(parameter, "_indicator"))){
      return(list(prior = prior, kind = "spike_indicator"))
    }
    found <- nested(.get_spike_and_slab_variable(prior), paste0(parameter, "_variable"))
    if(is.null(found)){
      found <- nested(.get_spike_and_slab_inclusion(prior), paste0(parameter, "_inclusion"))
    }
    return(found)
  }
  if(is.prior.mixture(prior)){
    if(identical(base, paste0(parameter, "_indicator"))){
      return(list(prior = prior, kind = "mixture_indicator"))
    }
    for(k in seq_along(prior)){
      found <- nested(prior[[k]], paste0(parameter, "_component_", k))
      if(!is.null(found)){
        return(found)
      }
    }
  }

  NULL
}

# The nodes an ordered prior of the parameter 'parameter' generates besides
# its coefficients: those of its total (.bt_ordered_total_emitted_roots()) and
# its Dirichlet allocations; none before its metadata is bound.
.bt_ordered_generated_roots <- function(prior, parameter){

  metadata <- attr(prior, "ordered_metadata", exact = TRUE)
  if(is.null(metadata)){
    return(list())
  }
  roots <- .bt_ordered_total_emitted_roots(prior, parameter)
  for(record in metadata$allocations){
    if(identical(record$spec$type, "dirichlet")){
      roots[[record$node]] <- as.integer(record$dim)
      roots[[.JAGS_prior_dirichlet_eta_name(record$node)]] <- as.integer(record$dim)
    }
  }

  roots
}

# The index of the node 'node' ("tau[2]" gives 2, "prec[1, 2]" gives c(1, 2)):
# NULL for a node without an index, NA for an index that is not a list of
# positive integers (a range or an expression).
.bt_jags_node_index <- function(node){

  inner <- regmatches(node, regexec("^[^[]*\\[(.*)\\][[:space:]]*$", node))[[1L]]
  if(length(inner) != 2L){
    return(NULL)
  }
  parts <- trimws(strsplit(inner[[2L]], ",", fixed = TRUE)[[1L]])
  if(length(parts) == 0L || !all(grepl("^[0-9]+$", parts))){
    return(NA_integer_)
  }
  index <- as.integer(parts)
  if(anyNA(index) || any(index < 1L)) NA_integer_ else index
}

# The law of the coordinate 'index' (.bt_jags_node_index()) of a generated
# node whose coordinates have the laws 'law' = list(dim = <the dimensions of
# the node>, zero = <by coordinate in column-major order, whether it can be
# exactly zero: TRUE, FALSE or NA>, support = <the support of each
# coordinate, NULL where it is not established>, coordinates = <the
# coordinate laws, .bt_law_node()>), as list(zero = , support = ,
# continuous = , prior = , transform = , components = , choice = ): for one
# coordinate its law (with its exact components), for the whole node (no
# index) the union of its coordinates (continuous when all are); not
# established (NA, NULL) for an index that is not read or lies outside the
# node.
.bt_node_coordinate_law <- function(law, index = NULL){

  dim <- law$dim
  select <- if(is.null(index)){
    seq_along(law$zero)
  }else if(anyNA(index) || length(index) != length(dim) || any(index > dim)){
    integer()
  }else{
    1L + sum((index - 1L) * cumprod(c(1L, dim[-length(dim)])))
  }
  if(length(select) == 0L){
    return(list(zero = NA, support = NULL))
  }
  zero <- law$zero[select]
  supports <- law$support[select]
  coordinates <- law$coordinates[select]
  continuous <- length(coordinates) == length(select) &&
    all(vapply(coordinates, function(coordinate) isTRUE(coordinate$continuous), logical(1)))
  single <- if(length(select) == 1L && length(coordinates) == 1L) coordinates[[1L]]

  list(zero = if(any(zero %in% TRUE)) TRUE else if(anyNA(zero)) NA else FALSE,
       support = if(any(vapply(supports, is.null, logical(1)))) NULL else .posterior_support_union(supports),
       continuous = continuous, prior = single$prior, transform = single$transform,
       components = single$components, choice = single$choice)
}
