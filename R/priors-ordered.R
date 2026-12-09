.prior_ordered_contrast_values <- c("cumulative", "cumulative_levels")

.prior_ordered_contrast_name <- function(contrast){
  switch(
    contrast,
    cumulative        = "contr.ordered_cumulative",
    cumulative_levels = "contr.ordered_cumulative_levels"
  )
}

.prior_ordered_is_contrast_name <- function(contrast){
  contrast %in% c("contr.ordered_cumulative", "contr.ordered_cumulative_levels")
}

.prior_ordered_check_total <- function(total){
  if(!is.prior(total)){
    stop("'total' must be a prior object.", call. = FALSE)
  }

  total_is_scalar <- is.prior.simple(total) &&
    !is.prior.vector(total) &&
    !is.prior.factor(total) &&
    !is.prior.simplex(total) &&
    !is.prior.weightfunction(total) &&
    !is.prior.PET(total) &&
    !is.prior.PEESE(total) &&
    !is_prior_phacking(total) &&
    !is_prior_bias(total)

  total_is_mixture <- is.prior.mixture(total)
  if(total_is_mixture){
    components <- vapply(total, is.prior, logical(1))
    total_is_scalar <- all(vapply(total[components], function(component){
      is.prior.simple(component) &&
        !is.prior.vector(component) &&
        !is.prior.factor(component) &&
        !is.prior.simplex(component) &&
        !is.prior.weightfunction(component) &&
        !is.prior.PET(component) &&
        !is.prior.PEESE(component) &&
        !is_prior_phacking(component) &&
        !is_prior_bias(component)
    }, logical(1)))
  }

  if(!total_is_scalar){
    stop("'total' must be a scalar prior, scalar prior mixture, or scalar spike-and-slab prior.", call. = FALSE)
  }

  invisible(TRUE)
}

.prior_ordered_map_names_check <- function(x, name){

  map_names <- names(x)
  if(is.null(map_names) || anyNA(map_names) || any(!nzchar(map_names)) || anyDuplicated(map_names)){
    stop("The '", name, "' map must have unique, nonempty, non-NA names.", call. = FALSE)
  }
  invisible(TRUE)
}

.prior_ordered_allocation_spec <- function(allocation, name = "allocation"){

  if(is.null(allocation)){
    return(list(type = "default_dirichlet"))
  }

  if(is.prior(allocation)){
    if(!is.prior.simplex(allocation) || !identical(allocation[["distribution"]], "dirichlet")){
      stop(paste0("The '", name, "' prior must be a Dirichlet prior."), call. = FALSE)
    }
    if(is.expression(allocation$parameters[["alpha"]])){
      stop(paste0("The '", name, "' Dirichlet prior must have numeric concentrations; ",
                  "expressions cannot be bound to ordered allocations."), call. = FALSE)
    }
    return(list(
      type  = "dirichlet",
      alpha = allocation$parameters[["alpha"]],
      prior = allocation
    ))
  }

  if(is.list(allocation)){
    .prior_ordered_map_names_check(allocation, name)
    allocations <- lapply(seq_along(allocation), function(i){
      .prior_ordered_allocation_spec(allocation[[i]], paste0(name, "$", names(allocation)[i]))
    })
    names(allocations) <- names(allocation)
    return(list(type = "by_factor", allocations = allocations))
  }

  if(length(allocation) == 0L){
    stop(paste0("The '", name, "' fixed allocation must not be empty."), call. = FALSE)
  }
  check_real(allocation, name, check_length = 0, allow_NA = FALSE)
  if(any(!is.finite(allocation))){
    stop(paste0("The '", name, "' fixed allocation must be finite."), call. = FALSE)
  }
  if(any(allocation < 0)){
    stop(paste0("The '", name, "' fixed allocation must be non-negative."), call. = FALSE)
  }
  canonical <- .canonicalize_simplex(
    allocation,
    name = name,
    diagnostics = TRUE
  )

  list(
    type = "fixed",
    weights = canonical$values,
    canonicalization = canonical$diagnostics
  )
}

.prior_ordered_allocation_for_factor <- function(allocation, factor_term, n_ordered_factors){

  if(identical(allocation$type, "by_factor")){
    if(!factor_term %in% names(allocation$allocations)){
      stop(
        "The ordered allocation list is missing an entry for factor '",
        factor_term, "'.",
        call. = FALSE
      )
    }
    return(allocation$allocations[[factor_term]])
  }

  if(n_ordered_factors > 1L && !identical(allocation$type, "default_dirichlet")){
    stop(
      "Terms with multiple ordered factors require a named 'allocation' list.",
      call. = FALSE
    )
  }

  allocation
}

.prior_ordered_bind_allocation <- function(allocation, D, factor_term){

  if(D < 1L){
    stop("Ordered factors must have at least two ordered levels.", call. = FALSE)
  }

  if(identical(allocation$type, "default_dirichlet")){
    if(D == 1L){
      return(list(type = "fixed", weights = 1))
    }
    return(list(type = "dirichlet", alpha = rep(1, D), prior = NULL))
  }

  if(identical(allocation$type, "fixed")){
    if(!is.numeric(allocation$weights) || anyNA(allocation$weights) ||
       any(!is.finite(allocation$weights)) || any(allocation$weights < 0) ||
       abs(sum(allocation$weights) - 1) > .Machine$double.eps * max(8, length(allocation$weights))){
      stop("Fixed ordered allocations must be finite nonnegative simplex weights.", call. = FALSE)
    }
    if(length(allocation$weights) != D){
      stop(
        "The fixed allocation for ordered factor '", factor_term,
        "' has length ", length(allocation$weights), ", but ", D,
        " value(s) are required.",
        call. = FALSE
      )
    }
    return(allocation)
  }

  if(identical(allocation$type, "dirichlet")){
    if(length(allocation$alpha) != D){
      stop(
        "The Dirichlet allocation for ordered factor '", factor_term,
        "' has length ", length(allocation$alpha), ", but ", D,
        " value(s) are required.",
        call. = FALSE
      )
    }
    if(any(!is.finite(allocation$alpha)) || any(allocation$alpha < 0.01)){
      stop("Dirichlet allocation concentrations must be finite and at least 0.01.", call. = FALSE)
    }
    if(!is.null(allocation$prior) &&
       (!is.prior.simplex(allocation$prior) ||
        !identical(allocation$alpha, allocation$prior$parameters$alpha))){
      stop("Dirichlet allocation concentrations disagree with their declared prior.", call. = FALSE)
    }
    return(allocation)
  }

  stop("Unsupported ordered allocation specification.", call. = FALSE)
}

.prior_ordered_id_for_factor <- function(id, factor_term, ordered_terms){

  if(is.null(id)){
    return(NULL)
  }

  if(length(ordered_terms) == 1L && is.null(names(id))){
    return(id[[1]])
  }

  if(is.null(names(id)) || any(!nzchar(names(id)))){
    stop("For terms with multiple ordered factors, 'id' must be named by factor.", call. = FALSE)
  }
  if(!factor_term %in% names(id)){
    return(NULL)
  }

  id[[factor_term]]
}

.prior_ordered_jags_name <- function(x){
  x <- gsub("[^A-Za-z0-9_]", "_", x)
  x <- gsub("_+", "_", x)
  x <- gsub("^_|_$", "", x)
  if(!nzchar(x)){
    x <- "x"
  }
  if(grepl("^[0-9]", x)){
    x <- paste0("x_", x)
  }
  x
}

.prior_ordered_allocation_key <- function(parameter_name, factor_term, slice, id){

  if(!is.null(id)){
    return(paste0("id:", id, "|factor:", factor_term))
  }

  paste0("term:", parameter_name, "|factor:", factor_term, "|slice:", slice)
}

.prior_ordered_allocation_node <- function(parameter_name, factor_term, slice, id){

  if(!is.null(id)){
    return(paste0(
      "ordered_alloc_",
      .prior_ordered_jags_name(id),
      "_",
      .prior_ordered_jags_name(factor_term)
    ))
  }

  paste0(
    parameter_name,
    "_ordered_alloc_",
    .prior_ordered_jags_name(factor_term),
    "_",
    slice
  )
}

.prior_ordered_allocation_signature <- function(record){

  spec <- record$spec
  values <- switch(
    spec$type,
    fixed     = spec$weights,
    dirichlet = spec$alpha,
    stop("Unsupported ordered allocation specification.", call. = FALSE)
  )

  paste(
    c(
      "contrast", record$contrast,
      "dim", record$dim,
      "type", spec$type,
      format(values, digits = 17, scientific = TRUE, trim = TRUE)
    ),
    collapse = "|"
  )
}

.bt_validate_ordered_shared_allocations <- function(prior_list, bound_only = FALSE){

  ordered <- vapply(prior_list, is.prior.ordered, logical(1))
  bound <- ordered & vapply(prior_list, function(prior){
    !is.prior.mixture(prior) && !is.null(attr(prior, "ordered_metadata", exact = TRUE))
  }, logical(1))
  if(!bound_only && any(ordered)){
    for(parameter in names(prior_list)[ordered]){
      .bt_require_ordered_metadata(prior_list[[parameter]], parameter)
    }
  }
  if(bound_only){
    former_bound <- ordered & !bound & vapply(prior_list, function(prior){
      !is.prior.mixture(prior) && any(vapply(c("factor_design", "factor_terms", "coefficient_dim"), function(field){
        !is.null(attr(prior, field, exact = TRUE))
      }, logical(1)))
    }, logical(1))
    for(parameter in names(prior_list)[former_bound]){
      .bt_require_ordered_metadata(prior_list[[parameter]], parameter)
    }
  }
  if(!any(bound)) return(invisible(TRUE))
  for(parameter in names(prior_list)[bound]){
    .bt_require_ordered_metadata(prior_list[[parameter]], parameter)
  }

  registry <- list()
  allocations <- list()
  register <- function(root, shape, owner){
    previous <- registry[[root]]
    if(!is.null(previous) &&
       (!identical(previous$owner, owner) || !identical(previous$shape, shape))){
      stop("JAGS node '", root, "' conflicts between prior owners '",
        previous$owner, "' and '", owner,
        "'. Use identifiers that remain distinct after JAGS name normalization.",
        call. = FALSE)
    }
    registry[[root]] <<- list(owner = owner, shape = shape)
  }
  for(parameter in names(prior_list)){
    prior <- prior_list[[parameter]]
    owner <- paste0("parameter:", parameter)
    if(bound[[parameter]]){
      metadata <- .prior_ordered_metadata(prior)
      roots <- .bt_ordered_total_emitted_roots(prior, parameter)
      roots[[parameter]] <- as.integer(metadata$coefficient_dim)
      for(root in names(roots)) register(root, roots[[root]], owner)
      for(record in metadata$allocations){
        signature <- .prior_ordered_allocation_signature(record)
        previous <- allocations[[record$key]]
        if(!is.null(previous) && !identical(previous, signature)){
          stop("Shared ordered allocation key '", record$key,
            "' is used with incompatible allocation specifications.", call. = FALSE)
        }
        allocations[[record$key]] <- signature
        if(identical(record$spec$type, "dirichlet")){
          allocation_owner <- paste0("allocation:", record$key)
          register(record$node, as.integer(record$dim), allocation_owner)
          register(.JAGS_prior_dirichlet_eta_name(record$node), as.integer(record$dim), allocation_owner)
        }
      }
    }else if(!ordered[[parameter]]){
      roots <- .bt_prior_emitted_roots(prior, parameter)
      for(root in names(roots)) register(root, roots[[root]], owner)
    }
  }
  invisible(TRUE)
}

.prior_ordered_total_name <- function(parameter_name){
  paste0(parameter_name, "_ordered_total")
}

#' @title Name of the total node of an ordered prior
#'
#' @description Returns the name of the node that holds the total effect of an
#' ordered prior ([prior_ordered()]) for a parameter in the JAGS model:
#' \code{<parameter>_ordered_total}, without any index. When the total is a
#' mixture (for example a spike and slab), its inclusion indicator is named by
#' appending \code{_indicator} to this name.
#'
#' @param parameter_name a character vector of parameter names with at least
#' one element: non-missing and not empty.
#'
#' @return \code{prior_ordered_total_name()} returns a character vector with
#' \code{<parameter_name>_ordered_total} for each element of
#' \code{parameter_name}.
#'
#' @seealso [prior_ordered()]
#'
#' @examples
#' prior_ordered_total_name("mu_f")
#'
#' @export
prior_ordered_total_name <- function(parameter_name){

  check_char(parameter_name, "parameter_name", check_length = 0, allow_NA = FALSE)
  if(any(!nzchar(parameter_name))){
    stop("The 'parameter_name' argument cannot contain empty strings.", call. = FALSE)
  }

  .prior_ordered_total_name(parameter_name)
}

# The JAGS text of a finite numeric constant of ordered and regularized
# priors, also recorded in their metadata ('numeric_literals'): 17
# significant digits where they read back as the same double, otherwise the
# text of .JAGS_prior_number() (.JAGS_checked_number_text()).
.prior_ordered_format_number <- function(x){
  if(length(x) != 1L || is.na(x) || !is.finite(x)){
    stop("Fixed ordered allocation weights must be finite.", call. = FALSE)
  }
  .JAGS_checked_number_text(format(x, digits = 17, scientific = FALSE, trim = TRUE, decimal.mark = "."), x)
}

.bt_ordered_numeric_provenance <- function(total){

  if(is.prior.mixture(total)){
    return(lapply(total, .bt_ordered_numeric_provenance))
  }
  lapply(total$parameters, function(value){
    if(is.numeric(value)){
      vapply(value, function(x){
        if(is.finite(x)) .prior_ordered_format_number(x) else as.character(x)
      }, character(1))
    }else value
  })
}

.prior_ordered_component_contrast_dims <- function(prior){

  level_names <- .factor_level_list(prior)
  factor_terms <- attr(prior, "factor_terms", exact = TRUE)
  factor_contrasts <- attr(prior, "factor_contrasts", exact = TRUE)

  contrast_matrices <- lapply(factor_terms, function(factor_term){
    .factor_contrast_matrix(level_names[[factor_term]], factor_contrasts[[factor_term]])
  })
  names(contrast_matrices) <- factor_terms

  contrast_matrices
}

.bt_ordered_canonical_metadata <- function(prior, parameter_name){

  .prior_ordered_check_total(prior$total)
  check_char(prior$contrast, "contrast", allow_values = .prior_ordered_contrast_values)
  check_char(prior$id, "id", check_length = 0, allow_NULL = TRUE, allow_NA = FALSE)
  if(!is.null(prior$id) && (length(prior$id) == 0L ||
     any(!nzchar(trimws(prior$id))) || (is.null(names(prior$id)) && length(prior$id) != 1L))){
    stop("Ordered allocation identifiers are malformed.", call. = FALSE)
  }
  level_names <- .factor_level_list(prior)
  factor_terms <- attr(prior, "factor_terms", exact = TRUE)
  factor_contrasts <- attr(prior, "factor_contrasts", exact = TRUE)
  factor_design <- attr(prior, "factor_design", exact = TRUE)

  declared_levels <- attr(prior, "level_names", exact = TRUE)
  valid_names <- function(x) is.character(x) && !anyNA(x) && all(nzchar(x)) && !anyDuplicated(x)
  if(!is.character(parameter_name) || length(parameter_name) != 1L ||
     is.na(parameter_name) || !nzchar(parameter_name) ||
     !valid_names(factor_terms) || !length(factor_terms) ||
     is.null(declared_levels) ||
     (is.list(declared_levels) && !identical(names(declared_levels), factor_terms)) ||
     (!is.list(declared_levels) && length(factor_terms) != 1L) || !is.list(level_names) ||
     !identical(names(level_names), factor_terms) ||
     any(!vapply(level_names, function(x) valid_names(x) && length(x) > 0L, logical(1))) ||
     !is.character(factor_contrasts) || !identical(names(factor_contrasts), factor_terms) ||
     anyNA(factor_contrasts) || !is.matrix(factor_design) || !is.numeric(factor_design) ||
     any(!is.finite(factor_design))){
    stop("Ordered prior metadata are incomplete.", call. = FALSE)
  }
  if(!is.null(names(prior$id))) .prior_ordered_map_names_check(prior$id, "id")
  if(identical(prior$allocation$type, "by_factor")){
    .prior_ordered_map_names_check(prior$allocation$allocations, "allocation")
  }
  declared <- prior
  attr(declared, "factor_design") <- NULL
  design <- .factor_term_design_from_metadata(declared)$design
  if(!identical(unname(factor_design), unname(design)) ||
     !identical(attr(prior, "factor_cell_names", exact = TRUE), .factor_cell_labels(level_names))){
    stop("Ordered factor design is inconsistent with its declared contrasts.", call. = FALSE)
  }
  levels <- attr(prior, "levels", exact = TRUE)
  expected_levels <- if(.is_prior_interaction(prior)) ncol(factor_design) + 1L else length(level_names[[1L]])
  if(!is.numeric(levels) || length(levels) != 1L || is.na(levels) || levels != expected_levels){
    stop("Ordered factor levels are inconsistent with their declared design.", call. = FALSE)
  }

  ordered_terms <- factor_terms[
    vapply(factor_terms, function(factor_term){
      .prior_ordered_is_contrast_name(factor_contrasts[[factor_term]])
    }, logical(1))
  ]
  if(length(ordered_terms) == 0L){
    stop("A prior_ordered() term must contain at least one ordered factor.", call. = FALSE)
  }
  if(any(factor_contrasts[ordered_terms] != .prior_ordered_contrast_name(prior$contrast))){
    stop("Ordered contrasts disagree with the declared ordered prior.", call. = FALSE)
  }

  contrast_matrices <- .prior_ordered_component_contrast_dims(prior)
  coef_grid <- expand.grid(
    lapply(contrast_matrices, function(contrast_matrix) seq_len(ncol(contrast_matrix))),
    KEEP.OUT.ATTRS = FALSE
  )
  names(coef_grid) <- factor_terms

  ordinary_terms <- setdiff(factor_terms, ordered_terms)
  if(length(ordinary_terms) == 0L){
    slice_index <- rep(1L, nrow(coef_grid))
  }else{
    slice_index <- as.integer(interaction(coef_grid[ordinary_terms], drop = TRUE, lex.order = FALSE))
  }
  theta_dim <- max(slice_index)

  if(ncol(factor_design) != nrow(coef_grid)){
    stop(
      "The ordered factor design for '", parameter_name, "' has ", ncol(factor_design),
      " coefficient columns, but the ordered expansion implies ",
      nrow(coef_grid), ". This usually means that the formula expanded a ",
      "non-hierarchical factor interaction into full level indicators. Include ",
      "the lower-order ordinary factor terms so the contrast basis is preserved.",
      call. = FALSE
    )
  }

  allocation_records <- list()
  for(factor_term in ordered_terms){
    D <- ncol(contrast_matrices[[factor_term]])
    allocation <- .prior_ordered_allocation_for_factor(
      allocation = prior$allocation,
      factor_term = factor_term,
      n_ordered_factors = length(ordered_terms)
    )
    allocation <- .prior_ordered_bind_allocation(allocation, D, factor_term)
    id <- .prior_ordered_id_for_factor(prior$id, factor_term, ordered_terms)
    slices <- if(is.null(id)) seq_len(theta_dim) else 1L

    for(slice in slices){
      key <- .prior_ordered_allocation_key(parameter_name, factor_term, slice, id)
      allocation_records[[key]] <- list(
        key    = key,
        factor = factor_term,
        slice  = if(is.null(id)) slice else NA_integer_,
        id     = id,
        node   = .prior_ordered_allocation_node(parameter_name, factor_term, slice, id),
        contrast = factor_contrasts[[factor_term]],
        dim    = D,
        spec   = allocation
      )
    }
  }

  metadata <- list(
    parameter_name = parameter_name,
    factor_terms = factor_terms,
    ordered_terms = ordered_terms,
    ordinary_terms = ordinary_terms,
    factor_contrasts = factor_contrasts,
    coefficient_grid = coef_grid,
    slice_index = slice_index,
    theta_dim = theta_dim,
    coefficient_dim = nrow(coef_grid),
    allocations = allocation_records,
    numeric_literals = list(
      total = .bt_ordered_numeric_provenance(prior$total),
      allocations = lapply(allocation_records, function(record){
        values <- if(identical(record$spec$type, "fixed")) record$spec$weights else record$spec$alpha
        vapply(values, .prior_ordered_format_number, character(1))
      })
    )
  )

  attr(prior, "ordered_metadata") <- metadata
  attr(prior, "coefficient_dim") <- metadata$coefficient_dim
  total_node <- .bt_dnode_ordered_total(parameter_name,prior)
  metadata$numeric_literals$total_syntax <- .JAGS_prior.ordered_total(prior$total,
    .prior_ordered_total_name(parameter_name),metadata$theta_dim,total_node)
  metadata
}

.bt_bind_ordered_prior_metadata <- function(prior, parameter_name){

  if(!is.prior.ordered(prior)) return(prior)
  metadata <- .bt_ordered_canonical_metadata(prior, parameter_name)
  attr(prior, "ordered_metadata") <- metadata
  attr(prior, "coefficient_dim") <- metadata$coefficient_dim
  prior
}

.prior_ordered_metadata <- function(prior){

  metadata <- attr(prior, "ordered_metadata", exact = TRUE)
  if(is.null(metadata)){
    stop("prior_ordered() must be bound to formula metadata before this operation.", call. = FALSE)
  }

  metadata
}

.prior_ordered_allocation_for_coefficient <- function(metadata, factor_term, slice){

  for(record in metadata$allocations){
    if(!identical(record$factor, factor_term)){
      next
    }
    if(is.na(record$slice) || identical(record$slice, slice)){
      return(record)
    }
  }

  stop("Internal ordered allocation lookup failed.", call. = FALSE)
}

.prior_ordered_coefficient_expression <- function(prior, parameter_name, coefficient_i){

  .bt_require_ordered_metadata(prior, parameter_name)
  metadata <- .prior_ordered_metadata(prior)
  total_name <- .prior_ordered_total_name(parameter_name)
  slice <- metadata$slice_index[[coefficient_i]]

  expression <- if(metadata$theta_dim == 1L){
    total_name
  }else{
    paste0(total_name, "[", slice, "]")
  }

  for(factor_term in metadata$ordered_terms){
    allocation <- .prior_ordered_allocation_for_coefficient(metadata, factor_term, slice)
    increment <- metadata$coefficient_grid[[factor_term]][[coefficient_i]]
    term_expression <- if(identical(allocation$spec$type, "fixed")){
      .prior_ordered_format_number(allocation$spec$weights[[increment]])
    }else{
      paste0(allocation$node, "[", increment, "]")
    }
    expression <- paste0(expression, " * ", term_expression)
  }

  expression
}

.prior_ordered_dirichlet_records <- function(prior){
  metadata <- .prior_ordered_metadata(prior)
  records <- metadata$allocations[
    vapply(metadata$allocations, function(record){
      identical(record$spec$type, "dirichlet")
    }, logical(1))
  ]
  records
}

.prior_ordered_bridge_check <- function(prior){

  if(.is_prior_expression(prior$total)){
    stop(
      "Bridge sampling for prior_ordered() does not support parameter expressions in 'total'.",
      call. = FALSE
    )
  }
  if(is.prior.mixture(prior$total)){
    stop(
      "Bridge sampling for prior_ordered() is only available when 'total' is a simple scalar prior.",
      call. = FALSE
    )
  }
  if(!is.prior.simple(prior$total) || is.prior.vector(prior$total) ||
     is.prior.factor(prior$total) || is.prior.simplex(prior$total)){
    stop(
      "Bridge sampling for prior_ordered() requires a simple scalar 'total' prior.",
      call. = FALSE
    )
  }
  if(is.prior.discrete(prior$total)){
    stop(
      "Bridge sampling for prior_ordered() requires a continuous or point-valued 'total' prior.",
      call. = FALSE
    )
  }

  invisible(TRUE)
}

.prior_ordered_total_monitor_names <- function(prior, parameter_name){

  metadata <- .prior_ordered_metadata(prior)
  total_name <- .prior_ordered_total_name(parameter_name)

  if(metadata$theta_dim == 1L){
    return(total_name)
  }

  paste0(total_name, "[", seq_len(metadata$theta_dim), "]")
}

.prior_ordered_allocation_rng <- function(spec, n){

  if(identical(spec$type, "fixed")){
    return(matrix(rep(spec$weights, each = n), nrow = n))
  }

  if(identical(spec$type, "dirichlet")){
    prior <- prior("dirichlet", list(alpha = spec$alpha))
    return(rng(prior, n))
  }

  stop("Unsupported ordered allocation specification.", call. = FALSE)
}

.prior_ordered_total_range <- function(total, quantiles = NULL){

  if(is.prior.mixture(total)){
    component_ranges <- lapply(total, function(component){
      if(is.null(quantiles)){
        range(component)
      }else{
        range(component, quantiles = quantiles)
      }
    })
    return(range(unlist(component_ranges, use.names = FALSE), na.rm = TRUE))
  }

  if(is.null(quantiles)){
    range(total)
  }else{
    range(total, quantiles = quantiles)
  }
}

.prior_ordered_range <- function(prior, quantiles = NULL){

  range(c(0, .prior_ordered_total_range(prior$total, quantiles)), na.rm = TRUE)
}

# An ordered prior used outside a formula term has no named factors: its
# 'allocation' list, named by the factors of a term, cannot be matched to the
# placeholder factor that standalone binding uses.
.prior_ordered_check_standalone_allocation <- function(prior){

  if(identical(prior$allocation$type, "by_factor")){
    .bt_ordered_stop(paste0(
      "A standalone prior_ordered() prior with an 'allocation' list named by factor (",
      paste0("'", names(prior$allocation$allocations), "'", collapse = ", "),
      ") is unavailable: the entries belong to the factors of a 'JAGS_formula()' term, ",
      "and a prior outside a formula has no named factor. Use a single Dirichlet prior ",
      "or a fixed allocation vector, or bind the prior in 'JAGS_formula()'."
    ), "BayesTools_ordered_unavailable")
  }

  invisible(TRUE)
}

.prior_ordered_default_bound <- function(prior, parameter_name = ".ordered"){

  if(!is.null(attr(prior, "ordered_metadata", exact = TRUE))){
    return(prior)
  }
  .prior_ordered_check_standalone_allocation(prior)

  n_levels <- attr(prior, "levels", exact = TRUE)
  if(is.null(n_levels) || is.na(n_levels)){
    n_levels <- if(identical(prior$contrast, "cumulative")) 2L else 1L
    warning(
      "Number of ordered factor levels was not specified; assuming ",
      n_levels, " level(s).",
      call. = FALSE
    )
  }

  level_names <- attr(prior, "level_names", exact = TRUE)
  if(is.null(level_names)){
    level_names <- seq_len(n_levels)
  }
  attr(prior, "level_names") <- level_names
  attr(prior, "levels") <- length(level_names)
  attr(prior, "factor_terms") <- ".factor"
  attr(prior, "factor_contrasts") <- stats::setNames(
    .prior_ordered_contrast_name(prior$contrast),
    ".factor"
  )
  design_info <- .factor_term_design_from_metadata(prior)
  attr(prior, "factor_design") <- design_info$design
  attr(prior, "factor_cell_names") <- design_info$cell_names

  .bt_bind_ordered_prior_metadata(prior, parameter_name)
}

# Draws of an ordered prior in the random-number stream of rng(): the totals
# of the theta slices (one rng() stream of the total prior per slice, keeping
# the parts that stream draws), then the allocations and the coefficients
# that they give ('quantity' stops after the totals or the allocations). The
# slices of a spike-and-slab total share one inclusion probability and
# indicator per draw, as in the fitted model.
.prior_ordered_draws <- function(prior, n, quantity = "level", allocation_registry = NULL){

  prior <- .prior_ordered_default_bound(prior)
  metadata <- .prior_ordered_metadata(prior)
  .bt_require_ordered_metadata(prior, metadata$parameter_name)
  total <- if(is.prior.spike_and_slab(prior$total)){
    list(.prior_ordered_total_draw(prior$total, n, slices = metadata$theta_dim))
  }else{
    lapply(seq_len(metadata$theta_dim), function(slice){
      .prior_ordered_total_draw(prior$total, n)
    })
  }
  theta <- do.call(cbind, lapply(total, `[[`, "value"))
  out <- list(prior = prior, metadata = metadata, total = total, theta = theta)
  if(quantity == "total"){
    return(out)
  }

  allocation_samples <- list()
  for(record in metadata$allocations){
    if(record$key %in% names(allocation_samples)){
      next
    }
    allocation_samples[[record$key]] <- .prior_ordered_allocation_rng(record$spec, n)
    if(!is.null(allocation_registry)){
      signature <- .prior_ordered_allocation_signature(record)
      owned <- allocation_registry[[record$key]]
      if(is.null(owned)){
        allocation_registry[[record$key]] <- list(signature = signature,
          samples = allocation_samples[[record$key]])
      }else{
        if(!identical(signature, owned$signature)){
          stop("Shared ordered allocation key '", record$key,
            "' is used with incompatible allocation specifications.", call. = FALSE)
        }
        # Consume every per-prior stream before reusing the first owner's law.
        allocation_samples[[record$key]] <- owned$samples
      }
    }
  }
  out$allocation_samples <- allocation_samples
  if(quantity == "allocation"){
    return(out)
  }

  coefficients <- matrix(NA_real_, nrow = n, ncol = metadata$coefficient_dim)
  for(coefficient_i in seq_len(metadata$coefficient_dim)){
    slice <- metadata$slice_index[[coefficient_i]]
    value <- theta[, slice]
    for(factor_term in metadata$ordered_terms){
      record <- .prior_ordered_allocation_for_coefficient(metadata, factor_term, slice)
      increment <- metadata$coefficient_grid[[factor_term]][[coefficient_i]]
      value <- value * allocation_samples[[record$key]][, increment]
    }
    coefficients[, coefficient_i] <- value
  }
  out$coefficients <- coefficients
  out
}

# One random-number stream of an ordered prior's total with the parts it
# draws: the value, the component of each draw (an index into the total's
# component list), the fitted indicator of a spike-and-slab (1 = slab) or
# mixture total, and the inclusion probabilities and slab draws of a
# spike-and-slab total. A spike-and-slab total of several 'slices' has one
# inclusion probability and indicator per draw, shared by the slices as in
# the fitted model, and one slab draw per slice (matrices with a column per
# slice).
.prior_ordered_total_draw <- function(total, n, slices = 1L){

  if(is.prior.spike_and_slab(total)){
    # every slice runs the rng() stream of the total, and the slices keep the
    # inclusion probabilities and indicators of the first one; the slab draws
    # of the slices and the draws that follow keep their random numbers
    slice_parts <- lapply(seq_len(slices), function(slice){
      .rng_spike_and_slab_parts(total, n)
    })
    parts <- slice_parts[[1L]]
    variable <- matrix(
      unlist(lapply(slice_parts, function(slice) as.numeric(slice$variable)), use.names = FALSE),
      nrow = n, ncol = slices
    )
    return(list(
      value                 = variable * parts$inclusion,
      component             = .bt_component_from_indicator(total, parts$inclusion),
      indicator             = parts$inclusion,
      inclusion_probability = parts$inclusion_probability,
      variable              = variable
    ))
  }
  draws <- rng(total, n)
  components <- attr(draws, "components", exact = TRUE)
  list(value = as.numeric(draws), component = components, indicator = components)
}

# The fitted nodes of an ordered prior's total in its prior draws, named as
# their monitors: the total of every slice and, for a spike-and-slab total or
# a mixture total of one slice, the component indicator, and for a
# spike-and-slab total the inclusion probability (both shared by the slices)
# and the slab draws of every slice.
.prior_ordered_total_samples <- function(draws, parameter){

  total_name <- .prior_ordered_total_name(parameter)
  theta_dim <- draws$metadata$theta_dim
  slice_names <- function(name){
    if(theta_dim == 1L) name else paste0(name, "[", seq_len(theta_dim), "]")
  }
  if(length(draws$total) > 1L){
    # a total of several slices drawn slice by slice
    return(matrix(
      draws$theta, ncol = theta_dim,
      dimnames = list(NULL, slice_names(total_name))
    ))
  }
  total <- draws$total[[1L]]
  columns <- list(
    matrix(total$value, ncol = theta_dim, dimnames = list(NULL, slice_names(total_name))),
    if(!is.null(total$indicator)) matrix(total$indicator, ncol = 1L,
      dimnames = list(NULL, paste0(total_name, "_indicator"))),
    if(!is.null(total$inclusion_probability)) matrix(total$inclusion_probability, ncol = 1L,
      dimnames = list(NULL, paste0(total_name, "_inclusion"))),
    if(!is.null(total$variable)) matrix(total$variable, ncol = theta_dim,
      dimnames = list(NULL, slice_names(paste0(total_name, "_variable"))))
  )
  do.call(cbind, columns[!vapply(columns, is.null, logical(1))])
}

.prior_ordered_rng <- function(prior, n, transform_factor_samples = TRUE, quantity = "level"){

  check_char(quantity, "quantity", allow_values = c("level", "coefficient", "increment", "total", "allocation"))
  draws <- .prior_ordered_draws(prior, n, quantity)
  prior <- draws$prior
  metadata <- draws$metadata
  theta <- draws$theta
  # the component of the total drawn for each draw (an index into the total
  # prior's component list), from the spike-and-slab inclusion or the mixture
  # component of the total's draws
  total_components <- lapply(draws$total, `[[`, "component")
  attach_total_component_metadata <- function(out){
    if(all(vapply(total_components, function(x) !is.null(x), logical(1)))){
      component <- do.call(cbind, total_components)
      if(ncol(component) == 1L){
        component <- as.integer(component[, 1L])
      }
      out <- .bt_meta_set(out, "ordered_total_component", component)
    }
    out
  }

  if(quantity == "total"){
    colnames(theta) <- if(metadata$theta_dim == 1L) "total" else paste0("total[", seq_len(metadata$theta_dim), "]")
    return(attach_total_component_metadata(theta))
  }

  allocation_samples <- draws$allocation_samples
  if(quantity == "allocation"){
    out <- do.call(cbind, allocation_samples)
    colnames(out) <- unlist(lapply(names(allocation_samples), function(key){
      paste0(key, "[", seq_len(ncol(allocation_samples[[key]])), "]")
    }), use.names = FALSE)
    return(out)
  }

  coefficients <- draws$coefficients
  colnames(coefficients) <- .JAGS_prior_factor_names(metadata$parameter_name, prior)
  coefficients <- attach_total_component_metadata(coefficients)
  spec <- .bt_ordered_spec(metadata$parameter_name,prior)
  primitive_draws <- .prior_ordered_total_samples(draws,metadata$parameter_name)
  for(record in spec$allocations){
    allocation <- allocation_samples[[record$key]]
    colnames(allocation) <- record$coordinates
    primitive_draws <- cbind(primitive_draws,allocation)
  }
  source <- .bt_ordered_source_new(metadata$parameter_name,list(spec),
    list(.bt_ordered_source_rows(spec,primitive_draws,seq_len(n))),rep(1L,n),seq_len(n))
  coefficients <- .bt_meta_set(coefficients,"ordered_source",source)
  coefficients <- .bt_ordered_source_semantics(coefficients,diag(ncol(coefficients)),colnames(coefficients))

  if(quantity %in% c("coefficient", "increment") || !transform_factor_samples){
    return(coefficients)
  }

  .transform_factor_contrast_samples(
    coefficient_samples = coefficients,
    metadata            = prior,
    parameter           = metadata$parameter_name,
    transformed_class   = "mixed_posteriors.ordered_transformed"
  )
}
