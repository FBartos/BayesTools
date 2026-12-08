# The laws of generated nodes, derived from their emitters.
#
# A prior emits nodes besides its parameter: the mean, precision, scale and
# latent coordinates of a multivariate normal or t prior
# (.JAGS_prior.vector()), the publication weights and their auxiliaries
# (.bt_dnode_omega_component_syntax(), .bt_dnode_omega_emit_branch()), the
# p-hacking severities and constants (.bt_dnode_phacking_branch_lines()), the
# PET and PEESE terms of a publication-bias mixture
# (.bt_dnode_prior_mixture_bias_term()) and its branch indicator. An SD
# multiplier or SD source may name any of them (.bt_prior_node_owner()). Each
# coordinate of such a node has the law that its emitter writes: a constant
# (a point), a declared prior, a continuous family, or a composition of these
# (a sum selected by the branch indicator, a product with a constant). A
# coordinate law is list(zero = <whether it can be exactly zero: TRUE, FALSE
# or NA>, support = <its support, NULL where it is not established>,
# continuous = <TRUE when it has no point mass>, prior = <a scalar prior with
# its law, when it has one>, transform = <"exp" or a number that scales the
# law of 'prior'>, components = <its exact law as expressions of leaves with
# declared laws, .bt_R2_component(), named by the branch of the indicator
# 'choice' that selects among them>), the components read by the R-squared
# dilution (.bt_R2_multiplier_node_law()); a node law
# (.bt_node_coordinate_law()) collects the laws of its coordinates in
# column-major order with its dimensions. As for the priors themselves
# (.bt_random_effect_multiplier_zero_mass()), a point at an expression can be
# zero and has no established support, since JAGS evaluates its text.
#
# A generated law claims to be zero-free only when the double-precision
# values its emitter computes are: the probability that a component is zero,
# subnormal or not finite in double precision (the underflow of a Gamma
# variable, of a ratio of them, of the exponential of a declared prior) is at
# most .bt_R2_tau (.bt_R2_components_zero()); a law that is zero-free in the
# reals but not established so in double precision has zero = NA.

# A constant coordinate: the number 'value', or the JAGS expression 'value'.
.bt_law_point <- function(value){

  if(!is.numeric(value) || length(value) != 1L || is.na(value)){
    return(list(zero = TRUE, support = NULL))
  }
  list(zero = value == 0, support = .posterior_support_point(value), components = list(.bt_R2_component(value)))
}

# A coordinate whose law is the declared prior 'prior', drawn independently
# of the other priors but 'dep' (.bt_R2_prior_node_law()).
.bt_law_prior <- function(prior, dep = NA_character_, node = NULL){

  continuous <- .bt_random_effect_continuous_prior(prior)
  law <- .bt_R2_prior_node_law(prior, dep, node = node)
  list(zero = .bt_random_effect_multiplier_zero_mass(prior), support = .posterior_support_from_prior(prior),
       continuous = continuous, prior = if(continuous) prior,
       components = if(identical(law$kind, "law")) law$components, choice = if(identical(law$kind, "law")) law$choice)
}

# A coordinate of a continuous law on 'bounds' (no point mass): the law of the
# scalar prior 'declared' when it is given (a leaf drawn independently of the
# other priors but 'dep', whose double is within 'ulps' units of its law
# except with probability 'extra'); whether its doubles can be zero is not
# established otherwise.
.bt_law_continuous <- function(bounds, declared = NULL, dep = NA_character_, ulps = 0L, extra = 0){

  if(is.null(declared)){
    return(list(zero = NA, support = .posterior_support_new(bounds), continuous = TRUE))
  }
  components <- list(.bt_R2_component(as.name("x"), list(x = .bt_R2_leaf(declared, dep = dep, ulps = ulps, extra = extra))))
  list(zero = .bt_R2_components_zero(components), support = .posterior_support_new(bounds), continuous = TRUE,
       prior = declared, components = components)
}

# The scalar prior of the family 'distribution' with the parameters
# 'parameters', or NULL when they are not finite numbers or the family
# refuses them.
.bt_law_family <- function(distribution, parameters){

  numeric <- vapply(parameters, function(x) is.numeric(x) && length(x) == 1L && is.finite(x), logical(1))
  if(!all(numeric)){
    return(NULL)
  }
  tryCatch(prior(distribution, parameters), error = function(e) NULL)
}

# The coordinate exp(X) of X with the declared prior 'declared' (a weight on
# the log scale, the node 'node', drawn independently of the other priors but
# 'dep'): positive in the reals, on the exponentials of the bounds of its
# support; zero-free in double precision when exp(X) underflows with
# probability at most .bt_R2_tau (.bt_R2_components_zero()).
.bt_law_exp_prior <- function(declared, dep = NA_character_, node = NULL){

  support <- .posterior_support_from_prior(declared)
  continuous <- .bt_random_effect_continuous_prior(declared)
  law <- .bt_R2_prior_node_law(declared, dep, node = node)
  components <- if(identical(law$kind, "law") && is.null(law$choice)){
    lapply(law$components, function(component) .bt_R2_component(call("exp", component$expr), component$leaves))
  }
  list(zero = .bt_R2_components_zero(components),
       support = if(!is.null(support)) .posterior_support_new(exp(support$bounds)),
       continuous = continuous, prior = if(continuous) declared, transform = if(continuous) "exp",
       components = components)
}

# The diagonal 1 / pow(scale, 2) of a precision matrix whose scale is the
# JAGS expression 'scale': positive on its domain (a model whose precision is
# not positive and finite does not run), with the law of that expression of
# the nodes of the model.
.bt_law_positive_expression <- function(scale){

  text <- .JAGS_parameter_to_precision(scale)
  expr <- tryCatch(.bt_R2_multiplier_parse(text), error = function(e) NULL)
  list(zero = FALSE, support = .posterior_support_new(c(0, Inf)), continuous = FALSE,
       components = if(!is.null(expr)) list(.bt_R2_component(expr)))
}

# A coordinate that is not established.
.bt_law_undecided <- function(){
  list(zero = NA, support = NULL)
}

# The coordinate that is one of the coordinates 'laws', which one being random
# (the branch 'branches' of the indicator 'choice' of a mixture): it can be
# zero when one of them can, its support is their union, and its components
# are theirs, named by branch, when each has its own.
.bt_law_union <- function(laws, choice = NULL, branches = NULL){

  zero <- vapply(laws, function(law) as.logical(law$zero), logical(1))
  supports <- lapply(laws, `[[`, "support")
  single <- vapply(laws, function(law) length(law$components) == 1L && is.null(law$choice), logical(1))
  components <- if(!is.null(choice) && all(single)){
    stats::setNames(lapply(laws, function(law) law$components[[1L]]), branches)
  }
  list(zero = if(any(zero %in% TRUE)) TRUE else if(anyNA(zero)) NA else FALSE,
       support = if(any(vapply(supports, is.null, logical(1)))) NULL else .posterior_support_union(supports),
       continuous = all(vapply(laws, function(law) isTRUE(law$continuous), logical(1))),
       components = components, choice = if(!is.null(components)) choice)
}

# The coordinate law 'law' of one branch of a node that the emitter writes as
# the sum of the draws of every branch times its indicator, with the laws of
# the other drawn coordinates 'others' as the siblings of its component
# (.bt_R2_mixture_siblings(), .bt_R2_siblings_charge(): a draw of another
# branch that is not finite makes the node NaN); numbers are finite and add
# nothing; its components are not established when those of another are not.
.bt_law_with_siblings <- function(law, others){

  number <- function(other) length(other$components) == 1L && is.null(other$choice) &&
    is.numeric(other$components[[1L]]$expr)
  others <- Filter(Negate(number), others)
  if(length(others) == 0L || length(law$components) != 1L || !is.null(law$choice)){
    return(law)
  }
  if(any(vapply(others, function(other) length(other$components) == 0L, logical(1)))){
    law$components <- NULL
    law$choice <- NULL
    return(law)
  }
  law$components[[1L]]$siblings <- lapply(others, function(other) .bt_R2_node_law(other$components, other$choice))

  law
}

# The coordinate law 'law' times the nonzero number 'factor'.
.bt_law_scale <- function(law, factor){

  if(factor == 0){
    return(.bt_law_point(0))
  }
  scaled <- !is.null(law$prior) && !identical(law$transform, "exp")
  list(zero = law$zero, support = if(!is.null(law$support)) .posterior_support_scale(law$support, factor),
       continuous = isTRUE(law$continuous), prior = if(scaled) law$prior,
       transform = if(scaled) factor * if(is.numeric(law$transform)) law$transform else 1,
       components = lapply(law$components, function(component){
         .bt_R2_component(call("*", factor, component$expr), component$leaves)
       }), choice = law$choice)
}

# A node law (.bt_node_coordinate_law()) of the coordinate laws 'laws' and the
# dimensions 'dim'.
.bt_law_node <- function(laws, dim = length(laws)){

  list(dim = as.integer(dim),
       zero = vapply(laws, function(law) as.logical(law$zero), logical(1)),
       support = lapply(laws, `[[`, "support"),
       coordinates = laws)
}

# The laws of the nodes that the prior 'prior' of the parameter 'parameter'
# generates and whose emitter fixes their law (named by node; NULL when it
# generates none): the nodes of a multivariate normal or t prior, and those of
# a weight-function, p-hacking, composed bias or publication-bias mixture
# prior.
.bt_prior_generated_laws <- function(prior, parameter){

  if(is.prior.weightfunction(prior) || is_prior_phacking(prior) || is_prior_bias(prior) ||
     inherits(prior, "prior.bias_mixture")){
    return(.bt_selection_node_laws(prior, parameter))
  }
  if((is.prior.vector(prior) || is.prior.factor(prior)) && !is.prior.mixture(prior) &&
     !is.prior.ordered(prior) && isTRUE(prior$distribution %in% c("mnormal", "mt")) &&
     !(is.prior.factor(prior) && (is.prior.treatment(prior) || is.prior.independent(prior)))){
    return(.bt_multivariate_node_laws(prior, parameter))
  }

  NULL
}

# The nodes of a multivariate normal or t prior (.JAGS_prior.vector()): the
# mean vector 'prior_par1_<parameter>' (the mean of a normal prior, zero for a
# t prior, whose location the parameter adds), the precision matrix
# 'prior_par2_<parameter>' (1 / scale^2 on the diagonal, the law of that
# expression of the nodes of the model when the scale is one; exact zeros
# elsewhere), and for a t prior the Gamma scale 'prior_par_s_<parameter>'
# (Gamma(df/2, df/2)) and the Normal latent coordinates
# 'prior_par_z_<parameter>' (Normal(0, scale)), each drawn independently. A
# factor prior whose levels are not yet bound (a formula compiled before its
# data) has no established dimension: its nodes have no law here.
.bt_multivariate_node_laws <- function(prior, parameter){

  K <- if(is.prior.factor(prior)) .get_prior_factor_levels(prior) else prior$parameters[["K"]]
  if(!is.numeric(K) || length(K) != 1L || is.na(K) || K < 1){
    return(NULL)
  }
  if(.is_prior_expression(prior)){
    prior <- .prior_expression_to_character(prior)
  }
  t_prior <- identical(prior$distribution, "mt")
  mean <- if(t_prior) 0 else prior$parameters[["mean"]]
  scale <- prior$parameters[[if(t_prior) "scale" else "sd"]]
  diagonal <- if(is.numeric(scale)){
    .bt_law_point(.JAGS_parameter_to_precision(scale, prior$distribution))
  }else .bt_law_positive_expression(scale)
  precision_laws <- lapply(seq_len(K * K), function(i){
    if((i - 1L) %% K == (i - 1L) %/% K) diagonal else .bt_law_point(0)
  })
  laws <- list()
  laws[[paste0("prior_par1_", parameter)]] <- .bt_law_node(rep(list(.bt_law_point(mean)), K))
  laws[[paste0("prior_par2_", parameter)]] <- .bt_law_node(precision_laws, c(K, K))
  if(t_prior){
    df <- prior$parameters[["df"]]
    scale_law <- if(is.numeric(df)) .bt_law_family("gamma", list(shape = df / 2, rate = df / 2))
    latent_law <- if(is.numeric(scale)) .bt_law_family("normal", list(mean = 0, sd = scale))
    laws[[paste0("prior_par_s_", parameter)]] <- .bt_law_node(list(
      .bt_law_continuous(c(0, Inf), scale_law, dep = paste0(parameter, ":s"))))
    laws[[paste0("prior_par_z_", parameter)]] <- .bt_law_node(lapply(seq_len(K), function(k){
      .bt_law_continuous(c(-Inf, Inf), latent_law, dep = paste0(parameter, ":z", k))
    }))
  }

  laws
}

# The law of the local weight of bin j of the weight function 'selection'
# (.weightfunction_marginal_components()): a constant, a Beta marginal of
# cumulative weights (drawn from the Gamma variables 'dep', with their
# rounding 'ulps' and underflow 'extra'), a declared prior on the omega scale,
# or the exponential of a declared prior on the log scale (the node 'node';
# positive, on the exponentials of its bounds), drawn independently as 'dep'.
.bt_selection_local_law <- function(component, dep, ulps = 0L, extra = 0, node = NULL){

  switch(
    component$type,
    point = .bt_law_point(component$location),
    beta  = .bt_law_continuous(c(0, 1), .bt_law_family("beta", list(alpha = component$alpha, beta = component$beta)),
                               dep = dep, ulps = ulps, extra = extra),
    prior = if(identical(component$scale, "omega")) .bt_law_prior(component$prior, dep) else
      .bt_law_exp_prior(component$prior, dep, node)
  )
}

# The laws of the local weights of the branch 'branch' of an opt-in nested
# layout 'plan' (.bt_nested_weights_local_syntax()) of the prior of
# 'parameter': the reference weight 1, and the weights a, a * v (and
# a + (1 - a) * u in the fine branch) of the independent Beta nodes
# a ~ Beta(1 + coarse + fine, 1 + fine), v ~ Beta(1, 1) and u ~ Beta(1, 1).
.bt_nested_local_laws <- function(plan, branch, parameter){

  fine <- branch == plan$fine
  coarse <- branch == plan$coarse
  leaves <- list(
    a = .bt_R2_leaf(prior("beta", list(1 + coarse + fine, 1 + fine)), dep = paste0(parameter, ":nested_a")),
    v = .bt_R2_leaf(prior("beta", list(1, 1)), dep = paste0(parameter, ":nested_v")),
    u = .bt_R2_leaf(prior("beta", list(1, 1)), dep = paste0(parameter, ":nested_u"))
  )
  weight <- function(expr){
    components <- list(.bt_R2_component(expr, leaves[intersect(names(leaves), all.vars(expr))]))
    list(zero = .bt_R2_components_zero(components), support = .posterior_support_new(c(0, 1)), continuous = TRUE,
         components = components)
  }
  expressions <- if(fine) list(quote(a + (1 - a) * u), quote(a), quote(a * v)) else list(quote(a), quote(a * v))

  c(list(.bt_law_point(1)), lapply(expressions, weight))
}

# The laws of the nodes of a weight-function, p-hacking, composed bias or
# publication-bias mixture prior of the parameter 'parameter', as
# .bt_prior_emitted_roots() names them. A branch k of a mixture writes its
# nodes with the suffix "_component_k", and a mixture composes the public
# nodes (omega, alpha, phack_kind, pi_null, beta_null, phack_z_source,
# phack_z_dest, sel_vector_rule, PET, PEESE) from the branches its indicator
# selects: their laws are the unions over the branches with positive prior
# weight, with the law of each branch as its component. The local weights of
# the branches of an opt-in nested layout (.bt_nested_weights_plan()) are
# written from shared Beta nodes (.bt_nested_local_laws()).
.bt_selection_node_laws <- function(prior, parameter = "bias"){

  priors <- .selection_normalize_priors(prior)
  branches <- lapply(priors, .selection_branch_info)
  multiple <- length(branches) > 1L
  reachable <- if(multiple) .posterior_support_positive_prior_indices(prior) else 1L
  has_selection <- vapply(branches, function(branch) !is.null(branch$selection), logical(1))
  has_phacking <- vapply(branches, function(branch) !is.null(branch$phacking), logical(1))
  choice <- paste0(parameter, ":indicator")
  branch_names <- paste0("branch", reachable)
  laws <- list()
  put <- function(name, coordinate_laws, dim = length(coordinate_laws)){
    laws[[name]] <<- .bt_law_node(coordinate_laws, dim)
  }
  # (the emitter writes a public node as sum_k <node>_component_k *
  # equals(bias_indicator, k), every branch drawn on every iteration: each
  # branch carries the draws of the others, .bt_law_with_siblings())
  union_over <- function(branch_laws){
    lapply(seq_along(branch_laws[[reachable[[1L]]]]), function(i){
      .bt_law_union(lapply(reachable, function(r){
        .bt_law_with_siblings(branch_laws[[r]][[i]], lapply(branch_laws[-r], `[[`, i))
      }), choice, branch_names)
    })
  }

  if(any(has_selection) || any(has_phacking)){
    spec <- .bt_dnode_omega_spec(prior)
    nested <- spec$nested
    phacking_spec <- .bt_dnode_phacking_spec(branches)
    omega_laws <- vector("list", length(branches))
    phacking_laws <- vector("list", length(branches))
    for(k in seq_along(branches)){
      component <- if(multiple) k else NULL
      selection <- branches[[k]]$selection
      dep <- paste0(parameter, ":", k)
      if(!is.null(selection)){
        nodes <- .weightfunction_component_node_names(selection, component, spec$global_cuts, force_one_sided = TRUE)
        J <- nodes$n_bins
        cumulative <- identical(selection$weights$type, "cumulative")
        alpha <- if(cumulative) selection$weights$alpha
        # (the cumulative weights of more than two bins are sums of ratios of
        # Gamma variables, which can underflow: an upper bound on the
        # probability that JAGS's Gamma sampler leaves their law,
        # .bt_R2_gamma_sampler_underflow())
        ratio_ulps <- if(cumulative && J > 2L) 2L * J + 2L else 0L
        ratio_extra <- if(cumulative && J > 2L) sum(vapply(alpha, .bt_R2_gamma_sampler_underflow, numeric(1))) else 0
        local <- if(!is.null(nested) && k %in% c(nested$coarse, nested$fine)){
          .bt_nested_local_laws(nested, k, parameter)
        }else{
          marginal <- .weightfunction_marginal_components(selection)
          lapply(seq_along(marginal), function(j){
            .bt_selection_local_law(marginal[[j]], if(identical(marginal[[j]]$type, "beta")) paste0(dep, ":eta") else
              paste0(dep, ":", j), ratio_ulps, ratio_extra, node = if(!is.null(nodes$log_omega))
                paste0(nodes$log_omega, "[", j, "]"))
          })
        }
        put(nodes$omega_local, local)
        if(is.null(nested) || !k %in% c(nested$coarse, nested$fine)){
          if(cumulative){
            if(J == 2L){
              ratio <- tryCatch(.weightfunction_alpha_marginal(alpha, 2L), error = function(e) NULL)
              put(nodes$omega_ratio, list(.bt_law_continuous(c(0, 1), .bt_law_family(
                "beta", list(alpha = ratio$alpha, beta = ratio$beta)), dep = paste0(dep, ":eta"))))
            }else{
              put(nodes$eta, lapply(seq_len(J), function(j){
                .bt_law_continuous(c(0, Inf), .bt_law_family("gamma", list(shape = alpha[[j]], rate = 1)),
                                   dep = paste0(dep, ":eta"))
              }))
              put(nodes$std_eta, lapply(seq_len(J), function(j){
                .bt_law_continuous(c(0, 1), .bt_law_family("beta", list(alpha = alpha[[j]], beta = sum(alpha) - alpha[[j]])),
                                   dep = paste0(dep, ":eta"), ulps = J + 2L, extra = ratio_extra)
              }))
            }
          }else if(identical(selection$weights$type, "independent") &&
                   identical(selection$weights$scale, "log_omega") && J > 1L){
            # (the first coordinate is not written)
            put(nodes$log_omega, c(list(.bt_law_undecided()), lapply(2:J, function(j){
              .bt_law_prior(selection$weights$prior, paste0(dep, ":", j))
            })))
          }
        }
        omega_laws[[k]] <- local[spec$global_index[[k]]]
        if(multiple || nodes$needs_mapping){
          put(nodes$omega_target, omega_laws[[k]])
        }
      }else{
        omega_laws[[k]] <- rep(list(.bt_law_point(1)), spec$n_bins)
        if(multiple || has_phacking[[k]]){
          put(if(multiple) paste0("omega_component_", k) else "omega", omega_laws[[k]])
        }
      }
      if(multiple || has_phacking[[k]]){
        constants <- phacking_spec$constants[[k]]
        alpha <- if(has_phacking[[k]]) .bt_law_prior(branches[[k]]$phacking$alpha, paste0(dep, ":alpha")) else
          .bt_law_point(0)
        phacking_laws[[k]] <- list(
          alpha          = list(alpha),
          phack_kind     = list(.bt_law_point(if(has_phacking[[k]]) constants$phack_kind else 0)),
          pi_null        = list(.bt_law_scale(alpha, if(has_phacking[[k]]) constants$pi_null_per_alpha else 0)),
          beta_null      = list(.bt_law_scale(alpha, if(has_phacking[[k]]) constants$beta_null_per_alpha else 0)),
          phack_z_source = lapply(if(has_phacking[[k]]) constants$z_source else c(0, 0), .bt_law_point),
          phack_z_dest   = lapply(if(has_phacking[[k]]) constants$z_destination else c(0, 0), .bt_law_point)
        )
        for(field in names(phacking_laws[[k]])){
          put(.selection_phacking_node_name(field, component), phacking_laws[[k]][[field]])
        }
      }
    }
    put("sel_vector_rule", list(.bt_law_union(lapply(phacking_spec$vector_rule[reachable], .bt_law_point),
                                              choice, branch_names)))
    if(multiple){
      put("omega", union_over(omega_laws))
      for(field in c("alpha", "phack_kind", "pi_null", "beta_null", if(any(has_phacking)) c("phack_z_source", "phack_z_dest"))){
        put(field, union_over(lapply(phacking_laws, `[[`, field)))
      }
    }
  }
  if(multiple){
    put("bias_indicator", list(list(zero = FALSE, support = .posterior_support_new(range(reachable), points = reachable,
                                                                                    type = "points"))))
  }
  if(inherits(prior, "prior.bias_mixture")){
    for(term in c("PET", "PEESE")){
      is_term <- vapply(priors, if(identical(term, "PET")) is.prior.PET else is.prior.PEESE, logical(1))
      if(!any(is_term)){
        next
      }
      source <- .bt_law_prior(priors[[which(is_term)]], paste0(parameter, ":", term))
      put(paste0(term, "_1"), list(source))
      # the term is its source in its own branch and zero in the others, its
      # source times equals(bias_indicator, k), drawn on every iteration
      put(term, list(.bt_law_union(lapply(reachable, function(k){
        if(k == which(is_term)) source else .bt_law_with_siblings(.bt_law_point(0), list(source))
      }), choice, branch_names)))
    }
  }

  laws
}
