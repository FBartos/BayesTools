# The public callers validate the transformation arguments and pass 'automatic_range'
# (.density.prior_automatic_range(), decided from the supplied ranges). Only direct
# internal calls use the default, which is therefore evaluated first: 'prior_list' and
# 'x_range' are reassigned below.
.plot_data_prior_list.simple         <- function(prior_list, x_seq, x_range, x_range_quant, n_points, n_samples, force_samples, individual,
                                                 transformation, transformation_arguments, transformation_settings,
                                                 automatic_range = .density.prior_automatic_range(prior_list, x_range, x_seq, individual)){

  force(automatic_range)
  # automatic limits are source coordinates, regardless of the explicit-setting flag
  if(automatic_range){
    transformation_settings <- FALSE
  }
  .plot_prior_list_check_ordered(prior_list)
  .plot_prior_list_check_simplex(prior_list)
  .model_probability_plot_check(prior_list)
  if(!is.prior(prior_list)) prior_list <- .model_probability_plot_priors(prior_list)
  if(is.prior.spike_and_slab(prior_list))
    prior_list <- list(prior_list)

  # dispatching for spike and slab priors
  if(length(prior_list) == 1 && is.prior.spike_and_slab(prior_list[[1]])){

    probability       <- .bt_fi_probability(prior_list[[1]])
    prior_variable    <- .get_spike_and_slab_variable(prior_list[[1]])

    if(probability < 1 && probability > 0){
      # create a dummy list for the simple mixture
      prior_null                        <- prior("spike", list(0), prior_weights = 1 - probability)
      prior_variable[["prior_weights"]] <- probability

      prior_list <- list(
        prior_variable,
        prior_null
      )
    }else if(probability >= 1){
      prior_list <- list(prior_variable)
    }else if(probability <= 0){
      prior_list <- list(prior("spike", list(0)))
    }
  }

  # a Bernoulli component is two atoms
  prior_list <- .plot_prior_list_bernoulli_atoms(prior_list)

  # join the same priors
  prior_list <- .simplify_prior_list(prior_list)

  # get common range to ascertain that all priors are aligned
  if(is.null(x_range)){
    if(!is.null(x_seq)){
      x_range <- range(x_seq)
    }else{
      x_range <- range(as.vector(do.call(rbind, lapply(prior_list, function(p) range(p, if(is.null(x_range_quant)) .range.prior_quantile_default(p) else x_range_quant)))))
    }
  }

  prior_weights  <- sapply(prior_list, .prior_model_weight)
  mixing_prop    <- prior_weights / sum(prior_weights)

  # The analytic route keeps every positive-weight component and atom and does
  # not use the sampling budget. Only sampled components need draws of their
  # own: a component below two draws is not drawn.
  keep_components <- is.finite(mixing_prop) & mixing_prop > 0
  if(force_samples){
    keep_components <- keep_components & round(n_samples * mixing_prop) > 1
  }
  if(!any(keep_components)){
    stop(if(force_samples){
      "No prior in 'prior_list' receives more than one draw: increase 'n_samples' or plot the analytic densities with 'force_samples = FALSE'."
    }else{
      "No prior in 'prior_list' has a positive prior weight."
    }, call. = FALSE)
  }
  prior_list       <- prior_list[keep_components]
  mixing_prop      <- mixing_prop[keep_components]

  # Correct the common source window only for components this plot will draw.
  if(automatic_range){
    x_range <- .density.prior_automatic_source_range(prior_list, x_range, x_range_quant,
                                                   transformation, transformation_arguments)
  }

  plot_data <- list()
  for(i in seq_along(prior_list)){
    plot_data[[i]] <- density(prior_list[[i]], x_seq = x_seq, x_range = x_range, x_range_quant = x_range_quant,
                              n_points = n_points, n_samples = if(force_samples) round(n_samples * mixing_prop[i]) else n_samples,
                              force_samples = force_samples,
                              transformation = transformation, transformation_arguments = transformation_arguments,
                              transformation_settings = transformation_settings, individual = individual, truncate_end = FALSE)
  }

  # Components share original knots, even when a transformed boundary drops
  # an ordinate in only one component. Bind only their common source indices.
  continuous_indices <- which(vapply(plot_data, function(component){
    !inherits(component, "density.prior.point") &&
      inherits(component, c("density.prior.simple", "density.prior.orthonormal",
                          "density.prior.meandif", "density.prior.PET", "density.prior.PEESE"))
  }, logical(1)))
  if(length(continuous_indices) > 0L){
    source_indices <- lapply(plot_data[continuous_indices], function(component){
      indices <- attr(component, "source_indices", exact = TRUE)
      if(is.null(indices)) indices <- seq_along(component$x)
      indices[is.finite(component$x) & is.finite(component$y)]
    })
    common_indices <- Reduce(intersect, source_indices)
    if(length(common_indices) == 0L){
      .bt_posterior_transformation_stop("domain", "the prior mixture has no common finite density knots")
    }
    for(k in seq_along(continuous_indices)){
      i <- continuous_indices[[k]]
      original_indices <- attr(plot_data[[i]], "source_indices", exact = TRUE)
      if(is.null(original_indices)) original_indices <- seq_along(plot_data[[i]]$x)
      keep <- match(common_indices, original_indices)
      plot_data[[i]]$x <- plot_data[[i]]$x[keep]
      plot_data[[i]]$y <- plot_data[[i]]$y[keep]
    }
  }

  # the complete samples are added to each output object
  x_sam    <- NULL
  x_points <- NULL
  y_points <- NULL
  x_den    <- NULL
  y_den    <- NULL

  for(i in seq_along(plot_data)){

    if(force_samples){
      x_sam <- c(x_sam, plot_data[[i]]$samples)
    }

    # align points and densities
    if(inherits(plot_data[[i]], "density.prior.point")){
      x_points <- c(x_points, plot_data[[i]]$x[plot_data[[i]]$y != 0])
      y_points <- c(y_points, mixing_prop[i])
    }else if(inherits(plot_data[[i]], "density.prior.simple") |
             inherits(plot_data[[i]], "density.prior.orthonormal") |
             inherits(plot_data[[i]], "density.prior.meandif") |
             inherits(plot_data[[i]], "density.prior.PET") |
             inherits(plot_data[[i]], "density.prior.PEESE")){
      x_den <- rbind(x_den, plot_data[[i]]$x)
      y_den <- rbind(y_den, plot_data[[i]]$y * mixing_prop[i])
    }
  }

  # deal with continuous densities
  if(!is.null(y_den)){
    y_den <- apply(y_den, 2, sum)
    if(any(vapply(seq_len(nrow(x_den)), function(i) !identical(x_den[1,], x_den[i,]), logical(1))))
      stop("non-matching x-coordinates")
    x_den <- x_den[1,]
    if(length(x_den) > 1L && all(diff(x_den) < 0)){
      x_den <- rev(x_den)
      y_den <- rev(y_den)
    }

    # set the endpoints to zero if they correspond to truncation
    prior_list_simple <- prior_list[!sapply(prior_list, is.prior.point)]
    prior_list_simple_lower <- min(sapply(prior_list_simple, function(p) p$truncation[["lower"]]))
    prior_list_simple_upper <- max(sapply(prior_list_simple, function(p) p$truncation[["upper"]]))
    if(!is.null(transformation)){
      prior_list_simple_lower   <- .density.prior_transformation_x(prior_list_simple_lower, transformation, transformation_arguments)
      prior_list_simple_upper   <- .density.prior_transformation_x(prior_list_simple_upper, transformation, transformation_arguments)
    }
    bounds <- sort(c(prior_list_simple_lower, prior_list_simple_upper))
    prior_list_simple_lower <- bounds[1L]
    prior_list_simple_upper <- bounds[2L]
    if(isTRUE(all.equal(prior_list_simple_lower, x_den[1])) | prior_list_simple_lower >= x_den[1]){
      y_den <- c(0, y_den)
      x_den <- c(x_den[1], x_den)
    }
    if(isTRUE(all.equal(prior_list_simple_upper, x_den[length(x_den)])) | prior_list_simple_upper <= x_den[length(x_den)]){
      y_den <- c(y_den, 0)
      x_den <- c(x_den, x_den[length(x_den)])
    }
  }


  # create the output object
  out <- list()

  # add continuous densities
  if(!is.null(y_den)){
    out_den    <- list(
      call    = call("density", "list priors"),
      bw      = NULL,
      n       = n_points,
      x       = x_den,
      y       = y_den,
      samples = x_sam
    )

    class(out_den) <- c("density", "density.prior", "density.prior.simple")
    attr(out_den, "x_range") <- if(transformation_settings && !is.null(transformation)) x_range else range(x_den)
    attr(out_den, "y_range") <- c(0, max(y_den))

    out[["density"]] <- out_den
  }

  # add spikes
  if(!is.null(y_points)){
    for(i in seq_along(y_points)){
      temp_points <- list(
        call    = call("density", paste0("point", i)),
        bw      = NULL,
        n       = n_points,
        x       = x_points[i],
        y       = y_points[i],
        samples = x_sam
      )

      class(temp_points) <- c("density", "density.prior", "density.prior.point")
      attr(temp_points, "x_range") <- if(transformation_settings && !is.null(transformation)) x_range else range(x_points)
      attr(temp_points, "y_range") <- c(0, max(y_points[i]))

      out[[paste0("points",i)]] <- temp_points
    }
  }

  return(out)
}

# Ordered priors have one density per level and no list density: the list
# helpers draw neither the levels nor their mixtures.
.plot_prior_list_check_ordered <- function(prior_list){

  priors <- if(is.prior(prior_list)) list(prior_list) else prior_list
  if(!any(vapply(priors, is.prior.ordered, logical(1)))){
    return(invisible(NULL))
  }

  stop("Prior-list plots do not support ordered priors (or mixtures of ordered priors)",
       if(length(priors) == 1L && !is.prior.mixture(priors[[1L]])) "; plot a single bound ordered prior with plot()",
       ".", call. = FALSE)
}
# Simplex (Dirichlet) priors have one marginal density per coordinate and no
# list density: the list helpers neither draw nor mix them.
.plot_prior_list_check_simplex <- function(prior_list){

  priors <- if(is.prior(prior_list)) list(prior_list) else prior_list
  if(!any(vapply(priors, is.prior.simplex, logical(1)))){
    return(invisible(NULL))
  }

  stop("Prior-list plots do not support vector priors (Dirichlet/simplex); plot a single vector prior with plot().",
       call. = FALSE)
}
# A Bernoulli prior is the discrete measure on {0, 1}: its list weight is split
# between the atoms at 0 and 1 by the prior's own (truncation-normalized) pmf,
# and equal locations of different components merge in .simplify_prior_list().
.plot_prior_list_bernoulli_atoms <- function(prior_list){

  if(is.prior.mixture(prior_list)){
    prior_list <- .plot_prior_mixture_components(prior_list)
  }else if(is.prior(prior_list)){
    prior_list <- list(prior_list)
  }

  is_bernoulli <- vapply(prior_list, function(p){
    is.prior.simple(p) && identical(p[["distribution"]], "bernoulli")
  }, logical(1))
  if(!any(is_bernoulli)){
    return(prior_list)
  }

  do.call(c, lapply(seq_along(prior_list), function(i){
    parent <- prior_list[[i]]
    if(!is_bernoulli[i]){
      return(list(parent))
    }
    mass  <- pdf(parent, c(0, 1))
    atoms <- list()
    for(location in c(0, 1)[mass > 0]){
      atoms[[length(atoms) + 1L]] <- .model_probability_split_prior(
        parent, prior("point", list(location)), mass[location + 1L])
    }
    atoms
  }))
}
.plot_prior_mixture_components <- function(prior){

  if(is.null(.bt_fi_info(prior))){
    class(prior) <- NULL
    return(prior)
  }
  if(is.prior.spike_and_slab(prior)) return(.plot_prior_spike_and_slab_components(prior))
  .bt_fi_require_marginal(prior)
  weights <- attr(prior, "prior_weights", exact = TRUE)
  lapply(seq_along(prior), function(i) .model_probability_split_prior(prior, prior[[i]], weights[i]))
}

.simplify_prior_list <- function(prior_list){

  # as_mixed_priors stores non-listed priors
  # (needs to be kept for marginal_ etc)
  if(is.prior.spike_and_slab(prior_list)){
    prior_list <- .plot_prior_spike_and_slab_components(prior_list)
  }else if(is.prior.mixture(prior_list)){
    prior_list <- .plot_prior_mixture_components(prior_list)
  } else if(is.prior(prior_list)){
    prior_list <- list(prior_list)
  }

  # spike-and-slab entries, terms of gated R-squared budgets and the totals of
  # their cores enter as their inclusion-weighted components
  if(any(vapply(prior_list, function(prior) is.prior.spike_and_slab(prior) || .plot_prior_is_R2_gated_term(prior) ||
                is.prior.R2_budget(prior), logical(1)))){
    prior_list <- do.call(c, lapply(prior_list, function(prior){
      if(is.prior.spike_and_slab(prior)){
        .plot_prior_spike_and_slab_components(prior)
      }else if(.plot_prior_is_R2_gated_term(prior)){
        .plot_prior_R2_gated_components(prior)
      }else if(is.prior.R2_budget(prior)){
        .plot_prior_R2_core_components(prior)
      }else{
        list(prior)
      }
    }))
  }


  prior_list <- .model_probability_reindex_priors(prior_list)
  # return the input with fewer than 2 priors
  if(length(prior_list) < 2){
    return(prior_list)
  }

  new_prior_list <- prior_list
  for(i in seq_along(new_prior_list)){
    new_prior_list[[i]][["prior_weights"]] <- NULL
  }

  # remove all attributes but names and class
  for(i in seq_along(new_prior_list)){
    attributes(new_prior_list[[i]])[!names(attributes(new_prior_list[[i]])) %in% c("names", "class")] <- NULL
  }

  # remove identical priors
  are_equal <- do.call(rbind, lapply(new_prior_list, function(p) sapply(new_prior_list, identical, y = p)))
  are_equal <- are_equal[!duplicated(are_equal) & apply(are_equal, 1, sum) > 1,,drop = FALSE]

  # return the input with no matches
  if(nrow(are_equal) == 0){
    return(prior_list)
  }

  # find the duplicates and collect prior odds
  prior_weights <- unname(sapply(prior_list, .prior_model_weight))
  prior_logs <- vapply(prior_list, .prior_model_log_weight, numeric(1))
  owners <- lapply(prior_list, attr, which = "model_probability_declaration", exact = TRUE)
  to_remove  <- NULL
  for(i in 1:nrow(are_equal)){
    this_ind    <- c(1:ncol(are_equal))[are_equal[i,]]
    this_unique <- this_ind[1]
    prior_weights[this_unique] <- sum(prior_weights[this_ind])
    prior_logs[this_unique] <- .model_probability_log_sum(prior_logs[this_ind])
    to_remove   <- c(to_remove, this_ind[-1])
  }

  # return prior odds
  for(i in seq_along(prior_list)){
    prior_list[[i]] <- if(is.null(owners[[i]])) .set_prior_model_weight(prior_list[[i]], prior_weights[i]) else{
      owner <- owners[[i]]
      owner$eta <- max(owner$eta, .model_probability_eta(prior_logs, prior_logs))
      .set_prior_model_probability(prior_list[[i]], prior_weights[i], prior_logs[i], owner)
    }
  }

  # remove the duplicates
  prior_list[to_remove] <- NULL

  return(prior_list)
}
.plot_prior_spike_and_slab_components <- function(prior){

  # The components of a spike-and-slab mixture carry unit weights; the
  # inclusion probability lives in the inclusion prior.
  inclusion <- .bt_fi_probability(prior)
  if(!is.finite(inclusion) || inclusion < 0 || inclusion > 1){
    stop("Spike-and-slab inclusion prior must have a finite mean in [0, 1].", call. = FALSE)
  }
  model_weight <- .prior_model_weight(prior)
  if(is.null(model_weight)){
    model_weight <- 1
  }

  components <- attr(prior, "components")
  variable   <- prior[[which(components == "alternative")]]
  null       <- prior[[which(components == "null")]]

  out <- list()
  if(inclusion > 0){
    out[[length(out) + 1L]] <- .model_probability_split_prior(prior, variable, inclusion)
  }
  if(inclusion < 1){
    out[[length(out) + 1L]] <- .model_probability_split_prior(prior, null, 1 - inclusion)
  }

  out
}
# A term of a gated R-squared budget (not yet its continuous part)
.plot_prior_is_R2_gated_term <- function(prior){

  is.prior.R2(prior) && .bt_R2_term_has_core(prior) && !isTRUE(prior$gated_slab)
}
# The continuous part of a gated R-squared term and the atom at zero of the
# closed term, as plot() of the term draws them, weighted by the term's model
# weight.
.plot_prior_R2_gated_components <- function(prior){

  components <- .bt_R2_gated_plot_components(prior)
  # the components' prior weights are the probabilities of the open and the
  # closed term
  fractions  <- vapply(components, `[[`, numeric(1), "prior_weights")

  out <- list()
  for(k in seq_along(components)[fractions > 0]){
    component <- components[[k]]
    attr(component, "model_prior_weights")           <- NULL
    attr(component, "model_log_prior_weights")       <- NULL
    attr(component, "model_probability_declaration") <- NULL
    out[[length(out) + 1L]] <- .model_probability_split_prior(prior, component, fractions[k])
  }

  out
}
# The realized total of a budget with a core, as plot() of the core draws it:
# the components of its prior law (.bt_R2_core_total_law(): the atom at zero,
# the Beta totals and, under "remove", the realized totals of the open sets)
# weighted by their probabilities and the core's model weight. Where the law
# is unavailable (more gate states than the law admits) the classed refusal
# of the law (BayesTools_R2_density_unavailable) is raised, as by plot() of
# the core.
.plot_prior_R2_core_components <- function(prior){

  law <- .bt_R2_core_total_law(prior)
  components <- if(is.prior.mixture(law)) unclass(law)[seq_along(law)] else list(law)
  fractions  <- if(is.prior.mixture(law)) vapply(components, `[[`, numeric(1), "prior_weights") else 1

  lapply(seq_along(components)[fractions > 0], function(k){
    .model_probability_split_prior(prior, components[[k]], fractions[k])
  })
}
