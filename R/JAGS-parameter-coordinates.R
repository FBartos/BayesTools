# Concrete fitted-coordinate table used by the parameter map.

.bt_parameter_coordinates_columns <- c(
  "coordinate_name",
  "monitor_name",
  "formula_parameter",
  "role",
  "random_block",
  "random_name",
  "term",
  "column",
  "index",
  "dimensions",
  "fitted_scale",
  "monitor_status",
  "fixed_value",
  "display_label",
  "random_grouping",
  "random_structure",
  "internal",
  "convergence_role"
)

# Convergence roles of fitted coordinates, set at fit time from declared
# metadata (see .bt_parameter_coordinates_convergence_roles()).
.bt_convergence_roles <- c(
  "sampled",
  "indicator",
  "structural",
  "derived",
  "auxiliary"
)

.bt_parameter_coordinates_empty <- function(){

  out <- data.frame(
    coordinate_name = character(),
    monitor_name = character(),
    formula_parameter = character(),
    role = character(),
    random_block = character(),
    random_name = character(),
    term = character(),
    column = character(),
    index = character(),
    dimensions = character(),
    fitted_scale = character(),
    monitor_status = character(),
    fixed_value = numeric(),
    display_label = character(),
    random_grouping = character(),
    random_structure = character(),
    internal = logical(),
    convergence_role = character(),
    stringsAsFactors = FALSE
  )
  class(out) <- c("BayesTools_parameter_coordinates", "data.frame")
  out
}

.bt_validate_parameter_coordinates <- function(coordinates){

  if(!inherits(coordinates, "BayesTools_parameter_coordinates") ||
     !is.data.frame(coordinates)){
    .bt_stop_refit_required(
      "The fitted parameter-coordinate table is malformed. Refit the model with the current BayesTools version."
    )
  }
  if(!identical(names(coordinates), .bt_parameter_coordinates_columns)){
    missing <- setdiff(.bt_parameter_coordinates_columns, names(coordinates))
    if(length(missing) > 0L){
      .bt_stop_refit_required(
        "The fitted parameter-coordinate table is missing required field",
        if(length(missing) > 1L) "s " else " ",
        paste0("'", missing, "'", collapse = ", "),
        ". Refit the model with the current BayesTools version."
      )
    }
    .bt_stop_refit_required(
      "The fitted parameter-coordinate table is malformed. Refit the model with the current BayesTools version."
    )
  }
  character_columns <- setdiff(
    .bt_parameter_coordinates_columns,
    c("fixed_value", "internal")
  )
  if(!all(vapply(coordinates[character_columns], is.character, logical(1))) ||
     !is.numeric(coordinates$fixed_value) ||
     !is.logical(coordinates$internal) ||
     anyNA(coordinates[character_columns]) ||
     anyNA(coordinates$internal) ||
     any(!nzchar(coordinates$coordinate_name)) ||
     anyDuplicated(coordinates$coordinate_name)){
    .bt_stop_refit_required(
      "The fitted parameter-coordinate table must contain unique, non-missing coordinate names. ",
      "Refit the model with the current BayesTools version."
    )
  }
  if(any(!coordinates$monitor_status %in% c("sampled", "structural", "unavailable")) ||
     any(!is.na(coordinates$fixed_value[coordinates$monitor_status != "structural"])) ||
     any(!is.finite(coordinates$fixed_value[coordinates$monitor_status == "structural"]))){
    .bt_stop_refit_required(
      "The fitted parameter-coordinate table contains malformed structural fixed values. Refit the model with the current BayesTools version."
    )
  }
  if(any(!coordinates$convergence_role %in% .bt_convergence_roles)){
    .bt_stop_refit_required(
      "The fitted parameter-coordinate table contains unknown convergence roles. Refit the model with the current BayesTools version."
    )
  }

  invisible(TRUE)
}

.bt_parameter_coordinates_base <- function(x){

  sub("\\[.*$", "", x)
}

.bt_parameter_coordinates_index <- function(x){

  has_index <- grepl("\\[[^]]+\\]$", x)
  out <- rep("", length(x))
  out[has_index] <- sub("^.*\\[([^]]+)\\]$", "\\1", x[has_index])
  out
}

.bt_parameter_coordinates_dimensions <- function(columns){

  indices <- .bt_parameter_coordinates_index(columns)
  indices <- indices[nzchar(indices)]
  if(length(indices) == 0L){
    return("")
  }
  parsed <- strsplit(indices, ",", fixed = TRUE)
  n_dimensions <- unique(lengths(parsed))
  if(length(n_dimensions) != 1L){
    return("")
  }
  values <- suppressWarnings(lapply(parsed, as.integer))
  if(any(vapply(values, anyNA, logical(1)))){
    return("")
  }
  maxima <- vapply(seq_len(n_dimensions), function(i){
    max(vapply(values, `[[`, integer(1), i))
  }, integer(1))
  paste(maxima, collapse = "x")
}

.bt_parameter_coordinates_random_terms <- function(formula_design){

  random_design <- .bt_random_effect_summary_designs(formula_design)
  if(length(random_design) == 0L){
    return(list())
  }
  .bt_random_effect_summary_random_terms(random_design)
}

.bt_parameter_coordinates_name_map <- function(formula_design){

  if(is.null(formula_design) || length(formula_design) == 0L){
    return(.bt_formula_name_map_empty())
  }
  maps <- lapply(formula_design, function(design){
    map <- design$name_map
    .bt_validate_formula_name_map(map)
    map
  })
  out <- do.call(rbind, unname(maps))
  rownames(out) <- NULL
  class(out) <- c("BayesTools_formula_name_map", "data.frame")
  attr(out, "schema_version") <- .bt_formula_name_map_version
  if(anyDuplicated(out$jags_name)){
    .bt_stop_refit_required(
      "Formula name maps contain a duplicate JAGS base name. Refit the model after resolving the generated-name collision."
    )
  }
  .bt_validate_formula_name_map(out)
  out
}

.bt_parameter_coordinates_random_family <- function(random_term){

  stem <- random_term$parameter_stem
  if(is.null(stem) || length(stem) != 1L || is.na(stem) || !nzchar(stem)){
    return(data.frame(base = character(), role = character()))
  }
  family <- data.frame(
    base = paste0(
      stem,
      c(
        "_xRE_Zx",
        "_xRE_GROUP_Zx",
        "_xRE_UNIT_COEFx",
        "_xRE_COEFx",
        "_xRE_MEANx",
        "_xRE_LOCx",
        "_xRE_GCOEFx",
        "_xRE_ACOEFx",
        "_xRE_CORx_R",
        "_xRE_CORx_L",
        "_rho",
        "_rho_z",
        "_rho_logit"
      )
    ),
    role = c(
      "random_latent",
      "random_latent",
      "random_latent",
      "random_group_coefficient",
      "random_mean_coordinate",
      "random_mean_coordinate",
      "random_mean_coordinate",
      "random_mean_coordinate",
      "random_correlation",
      "random_correlation",
      "random_correlation",
      "random_correlation",
      "random_correlation"
    ),
    stringsAsFactors = FALSE
  )

  correlation <- random_term$correlation
  if(is.list(correlation) && identical(correlation$type, "lkj")){
    coordinate_names <- unique(c(
      correlation$primitive_names,
      correlation$cpc_names
    ))
    coordinate_bases <- unique(.bt_parameter_coordinates_base(
      coordinate_names
    ))
    coordinate_bases <- coordinate_bases[
      !is.na(coordinate_bases) & nzchar(coordinate_bases)
    ]
    if(length(coordinate_bases) > 0L){
      family <- rbind(
        family,
        data.frame(
          base = coordinate_bases,
          role = rep("random_correlation_coordinate", length(coordinate_bases)),
          stringsAsFactors = FALSE
        )
      )
    }
  }

  family
}

.bt_parameter_coordinates_prior_owner <- function(base_name, prior_list){

  if(length(prior_list) == 0L || is.null(names(prior_list))){
    return(NULL)
  }
  match <- which(names(prior_list) == base_name)
  if(length(match) == 0L){
    auxiliary_owners <-
      .bt_parameter_coordinates_random_prior_auxiliary_owners(prior_list)
    if(base_name %in% names(auxiliary_owners)){
      match <- match(auxiliary_owners[[base_name]], names(prior_list))
    }
  }
  if(length(match) == 0L){
    eta_names <- vapply(
      names(prior_list),
      .JAGS_prior_dirichlet_eta_name,
      character(1)
    )
    match <- which(eta_names == base_name)
  }
  if(length(match) != 1L){
    return(NULL)
  }
  prior_list[[match]]
}

.bt_parameter_coordinates_random_prior_auxiliary_owners <- function(prior_list){

  if(length(prior_list) == 0L || is.null(names(prior_list))){
    return(stats::setNames(character(), character()))
  }
  random_prior_names <- names(prior_list)[vapply(prior_list, function(prior){
    isTRUE(attr(prior, "random_allocation_sd", exact = TRUE))
  }, logical(1))]
  owners <- unlist(lapply(random_prior_names, function(parameter){
    stats::setNames(
      rep(parameter, 3L),
      paste0(parameter, c("_indicator", "_inclusion", "_variable"))
    )
  }), use.names = TRUE)

  owners
}

# Private implementation nodes of ordered-prior Dirichlet allocations and of
# weight functions, matching the nodes posterior extraction treats as
# auxiliary. They remain coordinate-only dependencies.
.bt_parameter_coordinates_private_auxiliaries <- function(prior_list){

  if(length(prior_list) == 0L){
    return(character())
  }
  unique(unlist(Map(function(prior, parameter_name){
    if(.bt_has_regularized_term(prior)){
      return(.bt_regularized_auxiliary_names(prior))
    }
    if(is.prior.R2(prior)){
      return(.bt_R2_direction_name(parameter_name))
    }
    if(is.prior.R2_budget(prior)){
      nodes <- .bt_R2_core_nodes(prior)
      return(c(sub("\\[.*$", "", nodes$eta[[1L]]), nodes$H, nodes$variable,
               nodes$inclusion, nodes$rate_u))
    }
    if(is.prior.ordered(prior)){
      return(vapply(
        .prior_ordered_dirichlet_records(prior),
        function(record) .JAGS_prior_dirichlet_eta_name(record$node),
        character(1)
      ))
    }
    if(is.prior.weightfunction(prior)){
      private <- .JAGS_monitor_private.weightfunction(prior)
      if(identical(prior$weights$type, "cumulative")){
        private <- c(private, "eta", "omega_ratio")
      }
      return(private)
    }
    character()
  }, prior_list, names(prior_list)), use.names = FALSE))
}

# A point prior whose location is an expression is a deterministic function
# of other nodes, so its coordinate is derived rather than a structural
# constant and has no fixed value.
.bt_parameter_coordinates_structural_point <- function(prior){

  !is.null(prior) && is.prior.point(prior) && !.is_prior_expression(prior)
}

.bt_parameter_coordinates_point_values <- function(parameter, prior){

  if(!.bt_parameter_coordinates_structural_point(prior)){
    return(stats::setNames(numeric(), character()))
  }
  parameter_names <- if(is.prior.vector(prior) || is.prior.factor(prior)){
    .JAGS_prior_factor_names(parameter, prior)
  }else{
    parameter
  }
  values <- rep(
    prior[["parameters"]][["location"]],
    length.out = length(parameter_names)
  )
  stats::setNames(as.numeric(values), parameter_names)
}

.bt_parameter_coordinates_term_owner <- function(base_name, random_terms){

  if(length(random_terms) == 0L){
    return(NULL)
  }

  # Resolve concrete random-effect parameters before generated auxiliary
  # suffixes. This preserves exact ownership when a legitimate SD parameter
  # itself ends in "_variable", "_indicator", or "_inclusion".
  for(random_term in random_terms){
    family <- .bt_parameter_coordinates_random_family(random_term)
    match <- match(base_name, family$base)
    if(!is.na(match)){
      return(list(
        random_term = random_term,
        role = family$role[match]
      ))
    }
    sd_names <- .bt_parameter_coordinates_random_sd_names(random_term)
    if(base_name %in% sd_names){
      return(list(random_term = random_term, role = "random_sd"))
    }
  }

  # The spike-and-slab and mixture nodes of an SD prior or of the scalar
  # correlation prior of a structured block; the slab variable of the
  # correlation is a correlation coordinate on the prior's sampling scale.
  auxiliary_roles <- c(
    "_indicator" = "random_inclusion_indicator",
    "_inclusion" = "random_inclusion_probability",
    "_variable" = "random_sd_variable"
  )
  for(suffix in names(auxiliary_roles)){
    if(!endsWith(base_name, suffix)){
      next
    }
    owner_name <- substr(base_name, 1L, nchar(base_name) - nchar(suffix))
    for(random_term in random_terms){
      sd_names <- .bt_parameter_coordinates_random_sd_names(random_term)
      if(owner_name %in% sd_names){
        return(list(
          random_term = random_term,
          role = unname(auxiliary_roles[[suffix]])
        ))
      }
      if(identical(owner_name, .bt_random_effect_summary_rho_prior_name(random_term))){
        return(list(
          random_term = random_term,
          role = if(identical(suffix, "_variable")){
            "random_correlation"
          }else{
            unname(auxiliary_roles[[suffix]])
          }
        ))
      }
    }
  }

  NULL
}

# The random-effect term owning a coordinate: the term whose generated family
# or SD parameters contain it (with the family role), otherwise the term named
# by the owning prior's random-effect block.
.bt_parameter_coordinates_random_owner <- function(base_name, prior,
                                                   random_terms){

  owner <- .bt_parameter_coordinates_term_owner(base_name, random_terms)
  if(!is.null(owner)){
    return(owner)
  }
  out <- list(random_term = NULL, role = NULL)
  if(is.null(prior)){
    return(out)
  }
  block <- .bt_random_effect_prior_effect(prior)
  if(nzchar(block)){
    matches <- vapply(random_terms, function(term){
      block %in% c(
        term$block_name,
        .bt_random_effect_public_name(term),
        term$group_label
      )
    }, logical(1))
    if(sum(matches) == 1L){
      out$random_term <- random_terms[[which(matches)]]
    }
  }

  out
}

.bt_parameter_coordinates_random_sd_names <- function(random_term){

  binding <- random_term$sd_binding
  if(!is.null(binding)){
    .bt_check_random_sd_binding(binding)
    if(.bt_random_sd_binding_has_external_source(binding) &&
       !isTRUE(binding$true_allocation)){
      return(character())
    }
  }

  sd_names <- unique(.bt_parameter_coordinates_base(
    random_term$sd_parameter_names
  ))
  sd_names[!is.na(sd_names) & nzchar(sd_names)]
}

.bt_parameter_coordinates_prior_role <- function(prior){

  if(is.null(prior)){
    return("parameter")
  }
  if(!is.null(attr(prior, "R2_budget", exact = TRUE))){
    return("parameter")
  }
  metadata <- .bt_random_effect_metadata(prior)
  if(nzchar(metadata$summary)){
    return("derived_summary")
  }
  if(isTRUE(metadata$allocation)){
    return("allocation")
  }
  if(isTRUE(metadata$raw_sd) || isTRUE(metadata$raw_allocation_sd)){
    return("random_sd")
  }
  if(isTRUE(metadata$raw_correlation)){
    return("random_correlation")
  }
  if(!is.null(attr(prior, "parameter", exact = TRUE))){
    return("fixed_coefficient")
  }
  "parameter"
}

.bt_parameter_coordinates_formula_parameter <- function(prior, random_term,
                                                      name_map_row = NULL){

  if(!is.null(name_map_row) && nrow(name_map_row) == 1L){
    return(name_map_row$formula_parameter)
  }

  if(!is.null(random_term) &&
     !is.null(random_term$parameter) &&
     length(random_term$parameter) == 1L){
    return(as.character(random_term$parameter))
  }
  if(!is.null(random_term) &&
     !is.null(random_term$parameter_stem)){
    stem <- as.character(random_term$parameter_stem)
    marker <- regexpr("__xREx__", stem, fixed = TRUE)
    if(marker[1L] > 1L){
      return(substr(stem, 1L, marker[1L] - 1L))
    }
  }
  parameter <- attr(prior, "parameter", exact = TRUE)
  if(is.null(parameter) || length(parameter) != 1L || is.na(parameter)){
    return("")
  }
  as.character(parameter)
}

.bt_parameter_coordinates_coordinate <- function(coordinate_name, random_term,
                                              role, name_map_row = NULL){

  out <- list(term = "", column = "")
  if(is.null(random_term)){
    if(identical(role, "fixed_coefficient")){
      out$term <- if(!is.null(name_map_row) && nrow(name_map_row) == 1L){
        name_map_row$term
      }else{
        .bt_parameter_coordinates_base(coordinate_name)
      }
      out$column <- coordinate_name
    }
    return(out)
  }
  index <- .bt_parameter_coordinates_index(coordinate_name)
  index <- if(nzchar(index)) suppressWarnings(as.integer(
    strsplit(index, ",", fixed = TRUE)[[1L]]
  )) else integer()

  column_names <- random_term$column_names
  if(!is.character(column_names)){
    column_names <- character()
  }
  if(role %in% c("random_latent", "random_group_coefficient", "random_mean_coordinate",
                 "random_correlation") &&
     length(index) >= 2L && !is.na(index[2L]) &&
     index[2L] >= 1L && index[2L] <= length(column_names)){
    out$column <- column_names[index[2L]]
  }
  if(role %in% c("random_sd", "random_sd_variable")){
    sd_names <- random_term$sd_parameter_names
    sd_name <- coordinate_name
    if(identical(role, "random_sd_variable")){
      sd_name <- sub("_variable(?=\\[|$)", "", sd_name, perl = TRUE)
    }
    sd_match <- match(sd_name, sd_names)
    if(is.na(sd_match)){
      sd_base <- .bt_parameter_coordinates_base(sd_name)
      base_matches <- which(
        .bt_parameter_coordinates_base(sd_names) == sd_base
      )
      if(length(base_matches) == 1L){
        sd_match <- base_matches
      }
    }
    if(!is.na(sd_match) && sd_match <= length(column_names)){
      out$column <- column_names[sd_match]
    }
  }
  if(nzchar(out$column)){
    out$term <- out$column
  }
  out
}

# The nodes a fixed coefficient prior declares besides the coefficient itself
# (the indicator, inclusion probability and slab of a spike-and-slab prior, the
# indicator of a mixture) mapped to the coefficient: they take its fitted scale.
# The owner comes from the prior's declared nodes, never from the node's name.
.bt_parameter_coordinates_coefficient_auxiliaries <- function(prior_list){

  owners <- stats::setNames(character(), character())
  for(parameter in names(prior_list)){
    if(!identical(
      .bt_parameter_coordinates_prior_role(prior_list[[parameter]]),
      "fixed_coefficient"
    )){
      next
    }
    declared <- setdiff(
      .bt_convergence_role_prior(parameter, prior_list[[parameter]])$name,
      parameter
    )
    owners[declared] <- parameter
  }

  owners
}

# A fixed coordinate is on the standardized scale only when its design involves
# a standardized predictor: the intercept of a formula with a standardized
# predictor (the model is centered) and a term with a standardized component.
# The other coefficients of a formula keep the plain fitted scale.
.bt_parameter_coordinates_standardized <- function(coordinate_name,
                                                   formula_parameter,
                                                   formula_scale){

  scaled_names <- names(formula_scale[[formula_parameter]])
  if(length(scaled_names) == 0L){
    return(FALSE)
  }
  scaled_variables <- .formula_scale_strip_prefix(
    scaled_names,
    formula_parameter
  )
  term <- .formula_scale_strip_prefix(
    .bt_parameter_coordinates_base(coordinate_name),
    formula_parameter
  )
  if(identical(term, "intercept")){
    return(TRUE)
  }

  length(.parse_unscale_term_structure(
    coordinate_name,
    formula_parameter,
    scaled_variables
  )$scaled) > 0L
}

.bt_parameter_coordinates_scale <- function(role, formula_parameter,
                                         formula_scale, coordinate_name = ""){

  if(identical(role, "random_latent")){
    return("unit_latent")
  }
  if(role %in% c("random_group_coefficient", "random_mean_coordinate")){
    return("fitted_standardized")
  }
  if(role %in% c("random_sd", "random_sd_variable",
                 "random_correlation")){
    return("fitted_covariance")
  }
  if(role %in% c("allocation", "random_inclusion_indicator",
                 "random_inclusion_probability")){
    return("unitless")
  }
  if(identical(role, "random_correlation_coordinate")){
    return("unitless")
  }
  if(nzchar(formula_parameter) &&
     !is.null(formula_scale) &&
     !is.null(formula_scale[[formula_parameter]]) &&
     .bt_parameter_coordinates_standardized(
       coordinate_name, formula_parameter, formula_scale
     )){
    return("fitted_standardized")
  }
  "fitted_original"
}

# Label parts of one fixed factor coordinate: its level cell when the
# coordinate structurally is one, otherwise contrast coefficient `{j}`. The
# per-prior parts are computed once per coordinate table through `cache`.
.bt_parameter_coordinates_factor_label_parts <- function(coordinate_name, prior,
                                                         formula_parameter,
                                                         term, cache){

  if(is.null(prior)){
    return(NULL)
  }
  base_name <- .bt_parameter_coordinates_base(coordinate_name)
  if(!exists(base_name, envir = cache, inherits = FALSE)){
    factor_prior <- .bt_parameter_catalog_factor_prior(base_name, prior)
    assign(
      base_name,
      if(is.null(factor_prior)){
        NULL
      }else{
        .bt_label_parts_factor(
          parameter         = base_name,
          prior             = factor_prior,
          formula_parameter = formula_parameter,
          term              = term
        )$coordinates
      },
      envir = cache
    )
  }
  coordinate_parts <- get(base_name, envir = cache, inherits = FALSE)
  if(is.null(coordinate_parts)){
    return(NULL)
  }
  index <- .bt_parameter_coordinates_index(coordinate_name)
  coefficient <- if(nzchar(index)){
    suppressWarnings(as.integer(index))
  }else{
    1L
  }
  if(is.na(coefficient) || coefficient < 1L ||
     coefficient > length(coordinate_parts)){
    .bt_stop_refit_required(
      "Fitted factor coordinate '", coordinate_name, "' does not match its ",
      "factor metadata. Refit the model with this version of BayesTools."
    )
  }
  coordinate_parts[[coefficient]]
}

# Label parts of one fitted coordinate, from its owning prior, random-effect
# term, and formula name-map row; never from the coordinate name's text.
# Coordinates without semantic structure keep their backend name.
.bt_parameter_coordinates_label_parts <- function(coordinate_name, prior,
                                                  random_term, role,
                                                  formula_parameter,
                                                  name_map_row = NULL,
                                                  factor_cache = new.env(parent = emptyenv()),
                                                  weight_bins = character(),
                                                  ordered_totals = list()){

  # a publication-weight bin is labelled by its p-value interval, as the
  # summaries print it
  if(coordinate_name %in% names(weight_bins)){
    return(.bt_label_parts(
      components = weight_bins[[coordinate_name]],
      selector   = coordinate_name
    ))
  }
  # the total of an ordered term (and the indicator of its mixture total) is
  # labelled by its term and the label grammar of ordered quantities
  if(coordinate_name %in% names(ordered_totals)){
    return(ordered_totals[[coordinate_name]])
  }

  verbatim <- function(label, parameter = formula_parameter){
    .bt_label_parts(
      components        = label,
      formula_parameter = parameter,
      selector          = coordinate_name
    )
  }
  if(!is.null(prior)){
    label <- attr(prior, "random_summary_label", exact = TRUE)
    if(!is.null(label) && length(label) == 1L && !is.na(label) && nzchar(label)){
      return(verbatim(label))
    }
  }
  map_row <- if(!is.null(name_map_row) && nrow(name_map_row) == 1L){
    name_map_row
  }else{
    NULL
  }
  if(is.null(random_term)){
    if(role %in% c("fixed_coefficient", "parameter")){
      factor_parts <- .bt_parameter_coordinates_factor_label_parts(
        coordinate_name   = coordinate_name,
        prior             = prior,
        formula_parameter = formula_parameter,
        term              = if(is.null(map_row)) "" else map_row$term,
        cache             = factor_cache
      )
      if(!is.null(factor_parts)){
        return(factor_parts)
      }
    }
    if(!is.null(map_row) && identical(map_row$kind, "fixed") &&
       nzchar(map_row$term)){
      components <- attr(prior, "interaction_terms", exact = TRUE)
      if(is.null(components) || length(components) == 0L){
        components <- map_row$term
      }
      return(.bt_label_parts(
        components        = components,
        formula_parameter = map_row$formula_parameter,
        selector          = coordinate_name
      ))
    }
    if(!is.null(map_row) && identical(map_row$kind, "fixed_auxiliary") &&
       nzchar(map_row$term)){
      # an auxiliary node of a term (e.g., the variable of a spike-and-slab
      # factor term) keeps the coordinate index of each of its coordinates
      index <- .bt_parameter_coordinates_index(coordinate_name)
      return(verbatim(
        paste0(map_row$term, map_row$role, if(nzchar(index)) paste0("[", index, "]")),
        map_row$formula_parameter
      ))
    }
    stem <- paste0(formula_parameter, "_")
    if(nzchar(formula_parameter) && startsWith(coordinate_name, stem) &&
       nchar(coordinate_name) > nchar(stem)){
      # a node of this formula parameter named by JAGS_parameter_names():
      # the formula parameter, then the term with interactions encoded
      term <- substring(coordinate_name, nchar(stem) + 1L)
      if(identical(role, "fixed_coefficient")){
        return(.bt_label_parts(
          components        = strsplit(term, "__xXx__", fixed = TRUE)[[1L]],
          formula_parameter = formula_parameter,
          selector          = coordinate_name
        ))
      }
      return(verbatim(term))
    }
    return(verbatim(coordinate_name, ""))
  }

  label <- coordinate_name
  if(identical(role, "random_sd")){
    label <- .bt_random_effect_summary_raw_sd_display_names(
      names = label,
      raw_names = coordinate_name,
      random_term = random_term,
      prefix = ""
    )
  }else if(identical(role, "random_correlation")){
    label <- .bt_random_effect_summary_raw_rho_display_names(
      names = label,
      raw_names = coordinate_name,
      random_term = random_term,
      prefix = ""
    )
    label <- .bt_random_effect_summary_raw_matrix_display_names(
      names = label,
      raw_names = coordinate_name,
      random_term = random_term,
      prefix = ""
    )
  }else if(role %in% c("random_latent", "random_group_coefficient")){
    label <- .bt_random_effect_summary_raw_matrix_display_names(
      names = label,
      raw_names = coordinate_name,
      random_term = random_term,
      prefix = ""
    )
  }else if(identical(role, "random_correlation_coordinate")){
    label <- .bt_random_effect_summary_raw_lkj_display_names(
      names = label,
      raw_names = coordinate_name,
      random_term = random_term,
      prefix = ""
    )
  }
  if(identical(label, coordinate_name)){
    # an implementation node without a semantic label keeps its backend name
    return(verbatim(coordinate_name, ""))
  }
  verbatim(label)
}

# Label parts of fitted coordinate-table rows, derived from the fitted metadata
# exactly as the coordinate builder derives their display labels.
.bt_parameter_coordinates_row_label_parts <- function(coordinates,
                                                      prior_list = NULL,
                                                      formula_design = NULL){

  if(is.null(prior_list)){
    prior_list <- list()
  }
  random_terms <- .bt_parameter_coordinates_random_terms(formula_design)
  name_map <- .bt_parameter_coordinates_name_map(formula_design)
  factor_cache <- new.env(parent = emptyenv())
  weight_bins <- .bt_weight_bin_interval_labels(prior_list)
  ordered_totals <- c(.bt_ordered_total_label_parts_list(prior_list),
                      .bt_R2_total_label_parts_list(prior_list))
  lapply(seq_len(nrow(coordinates)), function(i){
    coordinate_name <- coordinates$coordinate_name[i]
    base_name <- .bt_parameter_coordinates_base(coordinate_name)
    prior <- .bt_parameter_coordinates_prior_owner(base_name, prior_list)
    owner <- .bt_parameter_coordinates_random_owner(
      base_name,
      prior,
      random_terms
    )
    .bt_parameter_coordinates_label_parts(
      coordinate_name   = coordinate_name,
      prior             = prior,
      random_term       = owner$random_term,
      role              = coordinates$role[i],
      formula_parameter = coordinates$formula_parameter[i],
      name_map_row      = name_map[name_map$jags_name == base_name, , drop = FALSE],
      factor_cache      = factor_cache,
      weight_bins       = weight_bins,
      ordered_totals    = ordered_totals
    )
  })
}

# The p-value interval labels of the publication-weight bins of the selection
# priors in 'prior_list' (weight functions, composed bias priors, and
# publication-bias mixtures), named by their coordinates: bin k is
# `omega[<cut k>,<cut k + 1>]` on the cut grid the estimates tables name the
# bins by (one-sided for bias priors and mixtures).
.bt_weight_bin_interval_labels <- function(prior_list){

  labels <- character()
  for(prior in prior_list){
    selection_priors <- if(is.prior.weightfunction(prior)){
      list(prior)
    }else if(is_prior_bias(prior) || inherits(prior, "prior.bias_mixture")){
      .selection_prior_selection_priors(prior)
    }else{
      list()
    }
    if(length(selection_priors) == 0L){
      next
    }
    cuts <- if(is.prior.weightfunction(prior)){
      weightfunctions_mapping(selection_priors, cuts_only = TRUE)
    }else{
      weightfunctions_mapping(selection_priors, cuts_only = TRUE, one_sided = TRUE)
    }
    n_bins <- length(cuts) - 1L
    bins <- stats::setNames(
      paste0("omega[", cuts[-length(cuts)], ",", cuts[-1L], "]"),
      paste0("omega[", seq_len(n_bins), "]")
    )
    labels <- c(labels, bins[!names(bins) %in% names(labels)])
  }

  labels
}

.bt_parameter_coordinates_display <- function(coordinate_name, prior, random_term,
                                           role, formula_parameter,
                                           name_map_row = NULL,
                                           factor_cache = new.env(parent = emptyenv()),
                                           weight_bins = character(),
                                           ordered_totals = list()){

  .bt_label(
    .bt_parameter_coordinates_label_parts(
      coordinate_name   = coordinate_name,
      prior             = prior,
      random_term       = random_term,
      role              = role,
      formula_parameter = formula_parameter,
      name_map_row      = name_map_row,
      factor_cache      = factor_cache,
      weight_bins       = weight_bins,
      ordered_totals    = ordered_totals
    ),
    style = "table"
  )
}

.bt_build_parameter_coordinates <- function(columns, monitor_names = columns,
                                         prior_list = NULL,
                                         formula_design = NULL,
                                         formula_scale = NULL,
                                         backend_anchor = NULL,
                                         add_parameters = NULL,
                                         model_syntax = NULL,
                                         data_names = NULL){

  if(is.null(columns)){
    columns <- character()
  }
  columns <- unique(as.character(columns))
  monitor_names <- unique(as.character(monitor_names))
  prior_list <- if(is.null(prior_list)) list() else prior_list

  structural <- character()
  if(length(prior_list) > 0L){
    for(parameter in names(prior_list)){
      prior <- prior_list[[parameter]]
      if(.bt_parameter_coordinates_structural_point(prior)){
        structural <- c(
          structural,
          if(is.prior.factor(prior) || is.prior.vector(prior)){
            .JAGS_prior_factor_names(parameter, prior)
          }else{
            parameter
          }
        )
      }
    }
  }
  R2_nodes <- .bt_R2_declared_nodes(prior_list)
  coordinate_names <- unique(c(columns, structural, R2_nodes$coordinate))
  if(length(coordinate_names) == 0L){
    return(.bt_parameter_coordinates_empty())
  }

  random_terms <- .bt_parameter_coordinates_random_terms(formula_design)
  name_map <- .bt_parameter_coordinates_name_map(formula_design)
  allocation_indicators <-
    .bt_random_variance_allocation_inclusion_indicator_names(formula_design)
  random_prior_auxiliaries <- names(
    .bt_parameter_coordinates_random_prior_auxiliary_owners(prior_list)
  )
  weight_bins <- .bt_weight_bin_interval_labels(prior_list)
  ordered_totals <- c(.bt_ordered_total_label_parts_list(prior_list),
                      .bt_R2_total_label_parts_list(prior_list))
  coefficient_auxiliaries <-
    .bt_parameter_coordinates_coefficient_auxiliaries(prior_list)
  # the allocation of an R-squared budget is a backend coordinate: its public
  # quantities are the shares of its terms (see R/JAGS-R2-catalog.R)
  R2_allocations <- .bt_R2_allocation_names(prior_list)
  dirichlet_auxiliaries <- c(
    vapply(
      names(prior_list)[vapply(prior_list, is.prior.simplex, logical(1))],
      .JAGS_prior_dirichlet_eta_name,
      character(1)
    ),
    .bt_parameter_coordinates_private_auxiliaries(prior_list)
  )
  bases <- .bt_parameter_coordinates_base(coordinate_names)
  column_groups <- split(columns, bases[seq_along(columns)])
  base_dimensions <- vapply(
    column_groups, .bt_parameter_coordinates_dimensions, character(1)
  )
  dimensions <- unname(base_dimensions[match(bases, names(base_dimensions))])
  dimensions[is.na(dimensions)] <- ""
  coordinates <- .bt_parameter_coordinates_empty()
  coordinates <- coordinates[rep(NA_integer_, length(coordinate_names)), , drop = FALSE]
  factor_cache <- new.env(parent = emptyenv())

  for(i in seq_along(coordinate_names)){
    coordinate_name <- coordinate_names[i]
    base_name <- bases[i]
    name_map_row <- name_map[name_map$jags_name == base_name, , drop = FALSE]
    prior <- .bt_parameter_coordinates_prior_owner(base_name, prior_list)
    prior_metadata <- .bt_random_effect_metadata(prior)
    owner <- .bt_parameter_coordinates_random_owner(
      base_name,
      prior,
      random_terms
    )
    random_term <- owner$random_term
    role <- if(is.null(owner$role)){
      .bt_parameter_coordinates_prior_role(prior)
    }else{
      owner$role
    }
    if(coordinate_name %in% allocation_indicators){
      role <- "allocation"
    }
    random_prior_auxiliary <- base_name %in% random_prior_auxiliaries
    if(random_prior_auxiliary){
      role <- "allocation"
    }

    formula_parameter <- .bt_parameter_coordinates_formula_parameter(
      prior,
      random_term,
      name_map_row
    )
    if(!nzchar(formula_parameter)){
      r2_source <- match(coordinate_name, R2_nodes$coordinate)
      if(!is.na(r2_source)) formula_parameter <- R2_nodes$formula_parameter[r2_source]
    }
    coordinate <- .bt_parameter_coordinates_coordinate(
      coordinate_name,
      random_term,
      role,
      name_map_row
    )
    if(identical(role, "fixed_coefficient") && nzchar(formula_parameter) &&
       nrow(name_map_row) == 0L){
      formula_prefix <- paste0(formula_parameter, "_")
      if(startsWith(coordinate$term, formula_prefix)){
        coordinate$term <- substring(
          coordinate$term,
          nchar(formula_prefix) + 1L
        )
      }
    }
    requested <- monitor_names[
      monitor_names == coordinate_name |
        monitor_names == base_name
    ]
    monitor_name <- if(length(requested) > 0L) requested[1L] else base_name
    monitor_status <- if(.bt_parameter_coordinates_structural_point(prior)){
      "structural"
    }else if(coordinate_name %in% columns){
      "sampled"
    }else if(coordinate_name %in% structural){
      "structural"
    }else{
      "unavailable"
    }
    fixed_value <- NA_real_
    if(identical(monitor_status, "structural") && !is.null(prior)){
      prior_values <- .bt_parameter_coordinates_point_values(base_name, prior)
      value_match <- match(coordinate_name, names(prior_values))
      if(!is.na(value_match)){
        fixed_value <- unname(prior_values[value_match])
      }
    }
    if(!is.null(backend_anchor) && identical(coordinate_name, backend_anchor)){
      role <- "backend_anchor"
    }
    random_block <- if(is.null(random_term)){
      if(is.null(prior)) "" else .bt_random_effect_prior_effect(prior)
    }else{
      as.character(random_term$block_name)
    }
    random_name <- if(is.null(random_term)){
      if(is.null(prior)) "" else .bt_random_effect_prior_name(prior)
    }else{
      .bt_random_effect_public_name(random_term)
    }
    grouping <- if(is.null(random_term)){
      if(is.null(prior)) "" else .bt_random_effect_prior_grouping(prior)
    }else{
      .bt_random_effect_summary_group_label(random_term)
    }
    structure <- if(is.null(random_term)){
      if(is.null(prior)) "" else .bt_random_effect_prior_structure(prior)
    }else{
      .bt_random_effect_summary_term_structure(random_term)
    }

    coordinates[i, ] <- list(
      coordinate_name,
      monitor_name,
      formula_parameter,
      role,
      random_block,
      random_name,
      coordinate$term,
      coordinate$column,
      .bt_parameter_coordinates_index(coordinate_name),
      dimensions[i],
      # an auxiliary node of a coefficient is on the scale of the coefficient
      .bt_parameter_coordinates_scale(
        role, formula_parameter, formula_scale,
        if(base_name %in% names(coefficient_auxiliaries)){
          coefficient_auxiliaries[[base_name]]
        }else{
          coordinate_name
        }
      ),
      monitor_status,
      fixed_value,
      .bt_parameter_coordinates_display(
        coordinate_name   = coordinate_name,
        prior             = prior,
        random_term       = random_term,
        role              = role,
        formula_parameter = formula_parameter,
        name_map_row      = name_map_row,
        factor_cache      = factor_cache,
        weight_bins       = weight_bins,
        ordered_totals    = ordered_totals
      ),
      grouping,
      structure,
      role %in% c(
        "backend_anchor",
        "allocation",
        "random_latent",
        "random_group_coefficient",
        "random_mean_coordinate",
        "random_correlation",
        "random_correlation_coordinate",
        "random_inclusion_indicator",
        "random_inclusion_probability",
        "random_sd_variable"
      ) ||
        base_name %in% dirichlet_auxiliaries ||
        base_name %in% R2_allocations ||
        isTRUE(prior_metadata$allocation),
      NA_character_
    )
  }

  coordinates$convergence_role <- .bt_parameter_coordinates_convergence_roles(
    coordinates = coordinates,
    columns = columns,
    prior_list = prior_list,
    formula_design = formula_design,
    backend_anchor = backend_anchor,
    add_parameters = add_parameters,
    model_syntax = model_syntax,
    data_names = data_names
  )
  rownames(coordinates) <- NULL
  class(coordinates) <- c("BayesTools_parameter_coordinates", "data.frame")
  .bt_validate_parameter_coordinates(coordinates)
  coordinates
}


# Convergence roles ------------------------------------------------------------
#
# Every fitted coordinate gets one convergence role at fit time, derived from
# declared metadata and the parsed model syntax, never from the draws:
#
# - "sampled": a stochastic coordinate; checked by default.
# - "indicator": a declared model indicator (mixture component, spike and
#   slab, variance-allocation inclusion); checked with 'check_indicators'.
# - "structural": a declared constant (a point prior, a one-state indicator,
#   reference and fixed publication-weight bins, a p-hacking kind shared by
#   every branch, an ordered point total and the coefficients it fixes, unit
#   correlation diagonals and Cholesky constants) or a monitored deterministic
#   node whose ancestors in the model syntax are all constants.
# - "derived": a deterministic function of sampled nodes that BayesTools
#   generates for formulas (correlation matrices, Cholesky factors, derived
#   latent effects and SDs), a point prior with an expression location, or a
#   mirrored two-sided publication-weight bin; checked only on request.
# - "auxiliary": implementation nodes and hyperparameters (inclusion
#   probabilities, the latent slab draw of a spike-and-slab prior whose gate
#   can be closed and that the compiled model reads only through the gate,
#   the backend anchor, private weight-function nodes, Dirichlet gamma draws,
#   unreported p-hacking parameters); checked only on request.
# Mirrored bins and private implementation nodes are hidden from the summary
# tables and from the convergence targets, so they cannot be requested.
.bt_parameter_coordinates_convergence_roles <- function(coordinates, columns,
                                                        prior_list,
                                                        formula_design,
                                                        backend_anchor,
                                                        add_parameters,
                                                        model_syntax,
                                                        data_names){

  coordinate_names <- coordinates$coordinate_name
  bases <- .bt_parameter_coordinates_base(coordinate_names)
  roles <- rep(NA_character_, length(coordinate_names))
  assign_roles <- function(mask, values){
    mask <- mask & is.na(roles)
    mask[is.na(mask)] <- FALSE
    roles[mask] <<- rep_len(values, length(roles))[mask]
  }

  # The backend anchor only keeps an otherwise empty monitor non-empty.
  if(!is.null(backend_anchor)){
    assign_roles(coordinate_names == backend_anchor, "auxiliary")
  }

  # Implementation nodes that summaries do not show: private weight-function
  # nodes, mirrored two-sided bins, Dirichlet gamma draws, and unreported
  # p-hacking parameters.
  hidden <- setdiff(
    columns,
    .bt_convergence_visible_columns(columns, prior_list)$column
  )
  assign_roles(coordinate_names %in% hidden & bases == "omega", "derived")
  assign_roles(coordinate_names %in% hidden, "auxiliary")

  declarations <- .bt_convergence_role_gated_slabs(
    .bt_convergence_role_declarations(prior_list),
    model_syntax
  )
  exact <- declarations[declarations$exact, , drop = FALSE]
  assign_roles(
    coordinate_names %in% exact$name,
    exact$role[match(coordinate_names, exact$name)]
  )

  # Correlation matrices of random-effect blocks have an exact unit diagonal;
  # their Cholesky factors have an exact unit first diagonal element and a
  # zero upper triangle.
  cell <- strsplit(coordinates$index, ",", fixed = TRUE)
  cell_row <- suppressWarnings(vapply(cell, function(index){
    if(length(index) == 2L) as.integer(index[[1L]]) else NA_integer_
  }, integer(1)))
  cell_column <- suppressWarnings(vapply(cell, function(index){
    if(length(index) == 2L) as.integer(index[[2L]]) else NA_integer_
  }, integer(1)))
  correlation <- coordinates$role == "random_correlation"
  # An exchangeable unit of an LKJ block has exact zero within-unit
  # correlations; when it reorders the vine, the first diagonal element of the
  # design-order Cholesky factor is a row norm (1 up to rounding).
  unit_layout <- .bt_convergence_role_lkj_unit_cells(formula_design)
  assign_roles(coordinate_names %in% unit_layout$reordered, "derived")
  assign_roles(coordinate_names %in% unit_layout$structural, "structural")
  assign_roles(
    correlation & endsWith(bases, "_xRE_CORx_R") & cell_row == cell_column,
    "structural"
  )
  assign_roles(
    correlation & endsWith(bases, "_xRE_CORx_L") &
      (cell_column > cell_row | (cell_row == 1L & cell_column == 1L)),
    "structural"
  )

  # Variance-allocation inclusion indicators.
  allocation_indicators <- .bt_convergence_role_allocation_indicators(
    formula_design,
    prior_list
  )
  assign_roles(
    coordinate_names %in% names(allocation_indicators),
    unname(allocation_indicators[coordinate_names])
  )

  # Base-name declarations, including the spike-and-slab prior of a
  # random-effect SD, whose point inclusion at 0 or 1 fixes the indicator.
  base_declarations <- declarations[!declarations$exact, , drop = FALSE]
  assign_roles(
    bases %in% base_declarations$name,
    base_declarations$role[match(bases, base_declarations$name)]
  )

  # Spike-and-slab auxiliaries of random-effect SDs that no prior declares.
  assign_roles(coordinates$role == "random_inclusion_indicator", "indicator")
  assign_roles(coordinates$role == "random_inclusion_probability", "auxiliary")
  assign_roles(coordinates$role == "random_sd_variable", "sampled")

  # Nodes monitored through 'add_parameters' (user supplied or generated for
  # formulas) are classified from the model syntax.
  monitored <- is.na(roles) &
    bases %in% .bt_parameter_coordinates_base(add_parameters)
  if(any(monitored)){
    node_roles <- .bt_convergence_role_monitored_nodes(
      nodes = unique(bases[monitored]),
      prior_list = prior_list,
      declarations = declarations,
      formula_design = formula_design,
      model_syntax = model_syntax,
      data_names = data_names
    )
    assign_roles(monitored, unname(node_roles[bases]))
  }

  assign_roles(rep(TRUE, length(roles)), "sampled")
  roles
}

# Posterior columns that summaries and convergence checks show, and their
# labels: the prior list's private implementation nodes are removed and
# publication-weight bins are named by their p-value interval. The optional
# 'remove_parameters' are removed as in the summary tables.
.bt_convergence_visible_columns <- function(columns, prior_list,
                                            remove_parameters = NULL){

  columns <- as.character(columns)
  if(length(columns) == 0L){
    return(data.frame(
      label = character(),
      column = character(),
      stringsAsFactors = FALSE
    ))
  }
  positions <- matrix(
    seq_along(columns),
    nrow = 1L,
    dimnames = list(NULL, columns)
  )
  visible <- .remove_auxiliary_parameters(
    positions,
    if(is.null(prior_list)) list() else prior_list,
    remove_parameters
  )$model_samples
  labels <- colnames(visible)
  if(is.null(labels)){
    labels <- character()
  }
  data.frame(
    label = labels,
    column = columns[as.integer(visible[1L, seq_along(labels)])],
    stringsAsFactors = FALSE
  )
}

# Convergence roles that the priors declare for their monitored nodes: exact
# coordinate names (such as a reference publication-weight bin) and base
# names (all elements of a node).
.bt_convergence_role_declarations <- function(prior_list){

  declarations <- .bt_convergence_role_declaration(character(), character())
  prior_names <- names(prior_list)
  if(length(prior_list) == 0L || is.null(prior_names)){
    return(declarations)
  }
  for(i in seq_along(prior_list)){
    parameter <- prior_names[[i]]
    if(is.na(parameter) || !nzchar(parameter)){
      next
    }
    declarations <- rbind(
      declarations,
      .bt_convergence_role_prior(parameter, prior_list[[i]])
    )
  }
  rownames(declarations) <- NULL
  declarations
}

# 'gate' names the parameter whose generated gate definition is the only
# admissible reader of a latent slab draw (NA for every other node).
.bt_convergence_role_declaration <- function(name, role, exact = FALSE){

  data.frame(
    name = as.character(name),
    exact = rep(exact, length(name)),
    role = rep(as.character(role), length.out = length(name)),
    gate = rep(NA_character_, length(name)),
    stringsAsFactors = FALSE
  )
}

# The latent slab draw '<parameter>_variable' of a spike-and-slab prior whose
# gate can be closed is auxiliary when the compiled model reads it only in the
# generated gate definition of its parameter, which reads nothing but the draw
# and '<parameter>_indicator': while the gate is closed the draw then does not
# reach the likelihood. Any other reader (the user's model, a deterministic
# node, an expression prior, a 'multiply_by' reference, a sampler marker), or
# a model in which the gate is not found, leaves the role of its slab prior.
.bt_convergence_role_gated_slabs <- function(declarations, model_syntax){

  gated <- which(!is.na(declarations$gate))
  if(length(gated) == 0L){
    return(declarations)
  }
  graph <- .bt_jags_syntax_graph(model_syntax)
  definitions <- c(graph$deterministic, graph$stochastic_parents)
  for(i in gated){
    variable <- declarations$name[[i]]
    parameter <- declarations$gate[[i]]
    readers <- unique(names(definitions)[vapply(
      definitions, function(parents) variable %in% parents, logical(1)
    )])
    if(identical(readers, parameter) && setequal(
      graph$deterministic[[parameter]],
      c(variable, paste0(parameter, "_indicator"))
    )){
      declarations$role[[i]] <- "auxiliary"
    }
  }

  declarations
}

.bt_convergence_role_prior <- function(parameter, prior){

  declare <- .bt_convergence_role_declaration
  if(is.null(prior)){
    return(declare(character(), character()))
  }

  if(is.prior.R2_budget(prior)){
    nodes <- .bt_R2_core_nodes(prior)
    # A single gate conditioned on a nonempty slab is open even when the
    # budget is off. The realized term inclusion is its open flag.
    gate_role <- if(prior$gates$K == 1L && isTRUE(prior$gates$truncated)) "structural" else "indicator"
    if(!is.null(prior$gates$dilution)){
      # a diluted gate is structural when its joint law fixes it
      gate_role <- ifelse(.bt_R2_dilution_structural_gates(prior), "structural", "indicator")
    }
    return(rbind(
      declare(nodes$total, "sampled"),
      declare(nodes$gates, gate_role, exact = TRUE),
      declare(nodes$indicator, "indicator", exact = TRUE),
      declare(c(nodes$open, nodes$allocation), "derived", exact = TRUE),
      declare(c(nodes$rate, nodes$rate_u, nodes$inclusion, nodes$variable,
                nodes$eta, nodes$H), "auxiliary", exact = TRUE)
    ))
  }
  if(identical(attr(prior, "R2_budget", exact = TRUE)$role, "allocation")){
    # An ungated budget normalizes Gamma coordinates to its Dirichlet weights.
    return(declare(parameter, "derived"))
  }

  if(is.prior.weightfunction(prior)){
    # The first bin is the reference bin; fixed weights fix every bin.
    cuts <- weightfunctions_mapping(list(prior), cuts_only = TRUE)
    bins <- paste0("omega[", seq_len(max(length(cuts) - 1L, 1L)), "]")
    structural <- if(identical(prior$weights$type, "fixed")){
      bins
    }else{
      bins[[1L]]
    }
    return(rbind(
      declare(structural, "structural", exact = TRUE),
      declare("omega", "sampled")
    ))
  }

  if(is_prior_bias(prior) || is_prior_phacking(prior) ||
     inherits(prior, "prior.bias_mixture")){
    out <- rbind(
      declare(.bt_convergence_role_constant_bins(prior), "structural", exact = TRUE),
      declare(
        "phack_kind",
        if(.bt_convergence_role_constant_phacking_kind(prior)) "structural" else "sampled"
      ),
      declare("omega", "sampled")
    )
    if(inherits(prior, "prior.bias_mixture")){
      out <- rbind(out, declare(
        "bias_indicator",
        if(length(prior) == 1L) "structural" else "indicator"
      ))
    }
    return(out)
  }

  if(is.prior.PET(prior) || is.prior.PEESE(prior)){
    return(declare(
      unique(c(parameter, if(is.prior.PET(prior)) "PET" else "PEESE")),
      .bt_convergence_role_point(prior)
    ))
  }

  if(!is.null(attr(prior, "random_allocation_inclusion", exact = TRUE))){
    # A variance-allocation inclusion probability.
    return(declare(
      parameter,
      if(is.null(.bt_convergence_point_value(prior))) "auxiliary" else "structural"
    ))
  }

  if(is.prior.spike_and_slab(prior)){
    # An inclusion prior that allows one state (a point or a Bernoulli at 0
    # or 1) fixes the inclusion and the indicator. At 0 the effective
    # coordinate is the spike, a constant zero; at 1 it is the slab. The latent
    # slab draw keeps the role of its slab prior; when the gate can be closed
    # and the draw is not constant, it names its gated parameter, and
    # .bt_convergence_role_gated_slabs() makes it auxiliary if the compiled
    # model reads it only through that gate.
    inclusion <- .get_spike_and_slab_inclusion_state(prior)
    variable <- .bt_convergence_role_prior(
      paste0(parameter, "_variable"),
      .get_spike_and_slab_variable(prior)
    )
    if(is.null(inclusion) || inclusion != 1){
      variable$gate[variable$role != "structural"] <- parameter
    }
    return(rbind(
      declare(
        parameter,
        if(!is.null(inclusion) && inclusion == 0) "structural" else "sampled"
      ),
      declare(
        paste0(parameter, "_indicator"),
        if(!is.null(inclusion) && inclusion %in% c(0, 1)) "structural" else "indicator"
      ),
      # a point inclusion (at any probability) is a constant node
      declare(
        paste0(parameter, "_inclusion"),
        if(is.null(inclusion) && is.null(.bt_convergence_point_value(.get_spike_and_slab_inclusion(prior)))){
          "auxiliary"
        }else{
          "structural"
        }
      ),
      variable
    ))
  }

  if(is.prior.mixture(prior)){
    return(rbind(
      declare(
        parameter,
        if(length(prior) == 1L) .bt_convergence_role_point(prior[[1L]]) else "sampled"
      ),
      declare(
        paste0(parameter, "_indicator"),
        if(length(prior) == 1L) "structural" else "indicator"
      )
    ))
  }

  if(is.prior.factor(prior) && is.prior.ordered(prior)){
    # A point total fixes the level coefficients when it is zero or when every
    # allocation is fixed.
    total <- .bt_convergence_point_value(prior$total)
    metadata <- attr(prior, "ordered_metadata", exact = TRUE)
    fixed_allocation <- !is.null(metadata) &&
      all(vapply(metadata$allocations, function(record){
        identical(record$spec$type, "fixed")
      }, logical(1)))
    return(rbind(
      declare(
        parameter,
        if(!is.null(total) && (total == 0 || fixed_allocation)) "structural" else "sampled"
      ),
      .bt_convergence_role_prior(.prior_ordered_total_name(parameter), prior$total)
    ))
  }

  declare(parameter, .bt_convergence_role_point(prior))
}

# Role of a prior's own node: point priors are constants unless their location
# is an expression of other nodes.
.bt_convergence_role_point <- function(prior){

  if(!is.prior.point(prior)){
    return("sampled")
  }
  if(.is_prior_expression(prior)){
    return("derived")
  }
  "structural"
}

.bt_convergence_point_value <- function(prior){

  if(is.prior.mixture(prior) && length(prior) == 1L){
    return(.bt_convergence_point_value(prior[[1L]]))
  }
  if(!is.prior.point(prior) || .is_prior_expression(prior)){
    return(NULL)
  }

  location <- prior$parameters[["location"]]
  if(!is.numeric(location) || length(location) != 1L || !is.finite(location)){
    return(NULL)
  }

  location
}

# Composed bias priors, p-hacking priors, and publication-bias mixtures share
# one omega vector on the global one-sided cut grid of the selection backend.
# A global bin is constant by construction when every mixture branch fixes it
# to the same value: branches without a step selection contribute 1, the
# reference bin (local bin 1) of a selection is 1, and every bin of fixed
# weights is its declared weight. Mirrored two-sided bins map to their local
# bin through the component expansion. Returns the monitored coordinate names.
.bt_convergence_role_constant_bins <- function(prior){

  branch_info <- lapply(.selection_normalize_priors(prior), .selection_branch_info)
  has_selection <- vapply(branch_info, function(x) !is.null(x$selection), logical(1))
  has_phacking  <- vapply(branch_info, function(x) !is.null(x$phacking), logical(1))
  if(!any(has_selection) && !any(has_phacking)){
    return(character())
  }

  cuts <- if(any(has_selection)){
    weightfunctions_mapping(
      lapply(branch_info[has_selection], function(x) x$selection),
      cuts_only = TRUE,
      one_sided = TRUE
    )
  }else{
    c(0, 1)
  }
  n_bins <- length(cuts) - 1L

  branch_values <- vapply(branch_info, function(x){
    .bt_convergence_selection_bin_values(x$selection, cuts)
  }, numeric(n_bins))
  branch_values <- matrix(branch_values, nrow = n_bins)
  constant <- apply(branch_values, 1L, function(values){
    all(!is.na(values)) && all(values == values[[1L]])
  })

  bin_names <- if(n_bins == 1L){
    "omega"
  }else{
    paste0("omega[", seq_len(n_bins), "]")
  }

  bin_names[constant]
}

.bt_convergence_selection_bin_values <- function(selection, cuts){

  n_bins <- length(cuts) - 1L
  if(is.null(selection)){
    return(rep(1, n_bins))
  }

  expansion <- .weightfunction_mapping_expansion(selection, force_one_sided = TRUE)
  local_bins <- expansion$index[.weightfunction_global_bin_indices(cuts, expansion)]
  if(identical(selection$weights$type, "fixed")){
    return(as.numeric(selection$weights$omega[local_bins]))
  }

  ifelse(local_bins == 1L, 1, NA_real_)
}

# The monitored p-hacking kind is a declared constant of each mixture branch:
# the form code of a p-hacking branch and 0 for branches without p-hacking.
# It is structural when every branch declares the same code.
.bt_convergence_role_constant_phacking_kind <- function(prior){

  branch_info <- lapply(.selection_normalize_priors(prior), .selection_branch_info)
  has_phacking <- vapply(branch_info, function(x) !is.null(x$phacking), logical(1))
  if(!any(has_phacking)){
    return(FALSE)
  }
  kinds <- vapply(branch_info, function(x){
    if(is.null(x$phacking)) 0 else as.numeric(.phack_kind(x$phacking$form))
  }, numeric(1))

  all(kinds == kinds[[1L]])
}

# Variance-allocation inclusion indicators; an indicator whose inclusion
# probability is a point prior at 0 or 1 is a constant.
# The correlation cells of the LKJ blocks with an exchangeable unit
# (.bt_random_effect_lkj_layout()): the within-unit cells of the correlation
# matrix, the fixed within-unit primitives and, for a unit leading the design
# (an unreordered vine), the identity block of the Cholesky factor
# (`structural`), and the first
# Cholesky diagonal element of a block whose unit reorders the vine
# (`reordered`).
.bt_convergence_role_lkj_unit_cells <- function(formula_design){

  if(inherits(formula_design, "BayesTools_formula_design")){
    formula_design <- list(formula_design)
  }
  out <- list(structural = character(), reordered = character())
  if(!is.list(formula_design)){
    return(out)
  }
  for(design in formula_design){
    for(random_term in .bt_formula_design_random_effects(design)){
      correlation <- random_term$correlation
      if(!is.list(correlation) || !identical(correlation$type, "lkj") ||
         length(correlation$unit_columns) == 0L){
        next
      }
      layout <- .bt_random_effect_lkj_layout(random_term, context = "Convergence role metadata")
      cells <- expand.grid(row = layout$unit_columns, column = layout$unit_columns)
      cells <- cells[cells$row != cells$column, , drop = FALSE]
      stem <- random_term$parameter_stem
      out$structural <- c(
        out$structural,
        paste0(stem, "_xRE_CORx_R[", cells$row, ",", cells$column, "]"),
        paste0(stem, "_xRE_CORx_lkj_u[", layout$fixed_pairs, "]")
      )
      if(.bt_lkj_layout_identity_order(layout)){
        lower <- cells[cells$row > cells$column, , drop = FALSE]
        out$structural <- c(
          out$structural,
          paste0(stem, "_xRE_CORx_L[", lower$row, ",", lower$column, "]"),
          paste0(stem, "_xRE_CORx_L[", layout$unit_columns, ",", layout$unit_columns, "]")
        )
      }else{
        out$reordered <- c(out$reordered, paste0(stem, "_xRE_CORx_L[1,1]"))
      }
    }
  }

  out
}

.bt_convergence_role_allocation_indicators <- function(formula_design,
                                                       prior_list){

  indicators <- unique(
    .bt_random_variance_allocation_inclusion_indicator_names(formula_design)
  )
  roles <- stats::setNames(rep("indicator", length(indicators)), indicators)
  for(prior in prior_list){
    indicator <- attr(prior, "random_allocation_indicator", exact = TRUE)
    if(!is.character(indicator) || length(indicator) != 1L ||
       !indicator %in% indicators){
      next
    }
    probability <- .bt_convergence_point_value(prior)
    if(!is.null(probability) && probability %in% c(0, 1)){
      roles[[indicator]] <- "structural"
    }
  }

  roles
}

# Roles of monitored 'add_parameters' nodes from the model syntax. A stochastic
# node is sampled, unless it is fully observed data. A deterministic node is
# structural when none of its ancestors is stochastic; otherwise it is derived
# when BayesTools generated it for a formula and sampled when the user
# requested it. A node the syntax does not define is structural when it is
# fully observed data and sampled otherwise. The parents of a registered
# generated deterministic node are its declared dependencies
# (.bt_deterministic_nodes()); the parents of other nodes are read from the
# syntax.
.bt_convergence_role_monitored_nodes <- function(nodes, prior_list,
                                                 declarations, formula_design,
                                                 model_syntax, data_names){

  graph <- .bt_jags_syntax_graph(model_syntax)
  name_map <- .bt_parameter_coordinates_name_map(formula_design)
  generated <- name_map$jags_name[name_map$kind != "formula_output"]
  prior_bases <- declarations[!declarations$exact, , drop = FALSE]
  constants <- unique(c(
    data_names,
    prior_bases$name[prior_bases$role == "structural"]
  ))
  registered_parents <- .bt_deterministic_node_parent_bases(
    .bt_deterministic_nodes(
      prior_list = prior_list,
      formula_design = formula_design
    )
  )

  roles <- vapply(nodes, function(node){
    if(node %in% graph$data){
      return("structural")
    }
    if(node %in% graph$stochastic){
      return(if(node %in% data_names) "structural" else "sampled")
    }
    parents <- if(node %in% names(registered_parents)){
      registered_parents[[node]]
    }else if(node %in% names(graph$deterministic)){
      graph$deterministic[[node]]
    }else{
      return(if(node %in% data_names) "structural" else "sampled")
    }
    stochastic_parent <- .bt_jags_stochastic_ancestry(
      parents,
      graph = graph,
      constants = constants
    )
    if(!any(stochastic_parent)){
      return("structural")
    }
    if(node %in% generated) "derived" else "sampled"
  }, character(1))

  stats::setNames(roles, nodes)
}

# Whether each node is stochastic or depends on a stochastic node. Data and
# the supplied constants (fully observed data names, point priors) are not;
# nodes the syntax does not define are stochastic unless declared constant,
# which is the conservative reading of prior nodes and unknown names.
.bt_jags_stochastic_ancestry <- function(nodes, graph, constants){

  memo <- new.env(parent = emptyenv())
  visit <- function(node){
    known <- memo[[node]]
    if(!is.null(known)){
      return(known)
    }
    # A definition cycle is invalid JAGS; treat it conservatively.
    assign(node, TRUE, envir = memo)
    result <- if(node %in% graph$data){
      FALSE
    }else if(node %in% graph$stochastic){
      !node %in% constants
    }else if(node %in% names(graph$deterministic)){
      any(vapply(graph$deterministic[[node]], visit, logical(1)))
    }else{
      !node %in% constants
    }
    assign(node, result, envir = memo)
    result
  }

  vapply(as.character(nodes), visit, logical(1), USE.NAMES = FALSE)
}

# Dependency graph of a JAGS model: the nodes defined stochastically ('~')
# outside a data block and the names their definitions read (including
# truncation bounds), the nodes defined in a data block, and for each node
# defined deterministically ('<-' or '=') the names its definitions read.
# Statements are delimited by the grammar, not by lines, so definitions that
# span several lines are read whole. Loop indices and function, distribution,
# and link-function names are not nodes; a link function on the left-hand
# side defines its argument.
.bt_jags_syntax_graph <- function(model_syntax){

  graph <- list(
    stochastic = character(),
    stochastic_parents = list(),
    deterministic = list(),
    data = character(),
    calls = character()
  )
  tokens <- .bt_jags_syntax_tokens(model_syntax)
  n <- length(tokens)
  if(n == 0L){
    return(graph)
  }

  identifier <- grepl("^[A-Za-z]", tokens)
  next_token <- c(tokens[-1L], "")
  delta <- as.integer(tokens %in% c("(", "[")) -
    as.integer(tokens %in% c(")", "]"))
  level <- cumsum(delta) - delta
  call_name <- identifier & next_token == "("
  graph$calls <- unique(tokens[call_name & c("", tokens[-n]) != "~" & tokens != "for"])
  loop_variables <- unique(tokens[
    which(tokens == "for" & next_token == "(") + 2L
  ])

  in_data <- logical(n)
  for(start in which(tokens == "data" & next_token == "{" & level == 0L)){
    depth <- 0L
    for(k in seq.int(start + 1L, n)){
      if(tokens[[k]] == "{"){
        depth <- depth + 1L
      }else if(tokens[[k]] == "}"){
        depth <- depth - 1L
        if(depth == 0L){
          in_data[start:k] <- TRUE
          break
        }
      }
    }
  }

  relations <- which(tokens %in% c("<-", "~", "=") & level == 0L)
  if(length(relations) == 0L){
    return(graph)
  }
  lhs_start <- integer(length(relations))
  lhs_name <- rep(NA_character_, length(relations))
  for(r in seq_along(relations)){
    j <- relations[[r]] - 1L
    if(j >= 1L && tokens[[j]] == "]"){
      j <- .bt_jags_syntax_match_open(tokens, j) - 1L
    }
    if(j >= 1L && tokens[[j]] == ")"){
      open <- .bt_jags_syntax_match_open(tokens, j)
      lhs_start[[r]] <- max(open - 1L, 1L)
      if(open + 1L <= n && identifier[[open + 1L]]){
        lhs_name[[r]] <- tokens[[open + 1L]]
      }
    }else if(j >= 1L){
      lhs_start[[r]] <- j
      if(identifier[[j]]){
        lhs_name[[r]] <- tokens[[j]]
      }
    }else{
      lhs_start[[r]] <- relations[[r]]
    }
  }

  boundaries <- which(level == 0L & (
    tokens %in% c("{", "}", ";") | (tokens == "for" & next_token == "(")
  ))
  starts <- sort(unique(c(lhs_start, boundaries, n + 1L)))
  node_token <- identifier & !call_name &
    !tokens %in% c(loop_variables, "for", "in")

  for(r in seq_along(relations)){
    node <- lhs_name[[r]]
    if(is.na(node)){
      next
    }
    k <- relations[[r]]
    if(in_data[[k]]){
      graph$data <- union(graph$data, node)
      next
    }
    end <- starts[starts > k][[1L]] - 1L
    rhs <- if(end > k) seq.int(k + 1L, end) else integer()
    parents <- unique(tokens[rhs][node_token[rhs]])
    if(tokens[[k]] == "~"){
      graph$stochastic <- union(graph$stochastic, node)
      graph$stochastic_parents[[node]] <- unique(c(graph$stochastic_parents[[node]], parents))
      next
    }
    graph$deterministic[[node]] <- unique(c(graph$deterministic[[node]], parents))
  }

  graph
}

.bt_jags_syntax_tokens <- function(model_syntax){

  if(length(model_syntax) == 0L){
    return(character())
  }
  text <- .JAGS_mask_comments(paste(model_syntax, collapse = "\n"))
  # The two-character operators are single tokens, so only '<-', '~', and a
  # lone '=' are relations ('<=', '>=', '==', and '!=' are comparisons).
  pattern <- paste0(
    "[A-Za-z][A-Za-z0-9._]*|",
    "[0-9]*[.]?[0-9]+(?:[eE][-+]?[0-9]+)?|",
    "<-|<=|>=|==|!=|&&|[|][|]|[^[:space:]]"
  )
  tokens <- regmatches(text, gregexpr(pattern, text, perl = TRUE))[[1L]]
  tokens[nzchar(tokens)]
}

.bt_jags_syntax_match_open <- function(tokens, close){

  closer <- tokens[[close]]
  opener <- if(identical(closer, ")")) "(" else "["
  depth <- 0L
  for(k in seq.int(close, 1L)){
    if(tokens[[k]] == closer){
      depth <- depth + 1L
    }else if(tokens[[k]] == opener){
      depth <- depth - 1L
      if(depth == 0L){
        return(k)
      }
    }
  }

  1L
}

# The position of the bracket that closes the bracket at 'open' ('(', '[', or
# '{'), NA when it is not closed.
.bt_jags_syntax_match_close <- function(tokens, open){

  opener <- tokens[[open]]
  closer <- c("(" = ")", "[" = "]", "{" = "}")[[opener]]
  depth <- 0L
  for(k in seq.int(open, length(tokens))){
    if(tokens[[k]] == opener){
      depth <- depth + 1L
    }else if(tokens[[k]] == closer){
      depth <- depth - 1L
      if(depth == 0L){
        return(k)
      }
    }
  }

  NA_integer_
}

# The definitions of a JAGS syntax: one row per relation ('<-', '=', or '~',
# in the model or a data block) that may run, with the root of the node it
# defines ('node') and what of it the relation defines ('extent'). Whether a
# relation runs is read from its enclosing loops alone
# (.bt_jags_loop_iterations(), bounds read with the values of 'data'): a
# relation in a loop that runs no iteration defines nothing and has no row;
# one in a loop whose bounds are not known statically (or in a syntax whose
# loops cannot be read) may not run, and its extent is list(certain = FALSE).
# A relation that runs (outside every loop, or in loops that run) defines the
# whole node (extent NULL) without an index on the left-hand side, otherwise
# the coordinates of its index (list(coordinates = ),
# .bt_jags_definition_coordinates(), NULL where the index is not decided). A
# link function on the left-hand side defines its argument.
.bt_jags_syntax_definitions <- function(model_syntax, data = NULL){

  definitions <- data.frame(node = character(), stringsAsFactors = FALSE)
  definitions$extent <- list()
  tokens <- .bt_jags_syntax_tokens(model_syntax)
  n <- length(tokens)
  if(n == 0L){
    return(definitions)
  }
  identifier <- grepl("^[A-Za-z]", tokens)
  next_token <- c(tokens[-1L], "")
  delta <- as.integer(tokens %in% c("(", "[")) - as.integer(tokens %in% c(")", "]"))
  level <- cumsum(delta) - delta

  # the loops: their variable, the tokens of their range, and the tokens of
  # their body; a loop whose body is no braced block leaves the extents of
  # the syntax unknown
  loops <- list()
  loops_known <- TRUE
  for(start in which(tokens == "for" & next_token == "(")){
    close <- .bt_jags_syntax_match_close(tokens, start + 1L)
    body  <- if(!is.na(close) && close < n && tokens[[close + 1L]] == "{"){
      .bt_jags_syntax_match_close(tokens, close + 1L)
    }else{
      NA_integer_
    }
    if(is.na(body) || close - start < 5L || tokens[[start + 3L]] != "in"){
      loops_known <- FALSE
      next
    }
    loops[[length(loops) + 1L]] <- list(
      variable = tokens[[start + 2L]],
      range    = tokens[seq.int(start + 4L, close - 1L)],
      from     = close + 1L,
      to       = body
    )
  }

  env <- .bt_jags_index_environment(data)
  nodes   <- character()
  extents <- list()
  for(k in which(tokens %in% c("<-", "~", "=") & level == 0L)){
    j <- k - 1L
    index <- NULL
    node  <- NA_character_
    if(j >= 1L && tokens[[j]] == "]"){
      open  <- .bt_jags_syntax_match_open(tokens, j)
      index <- if(open + 1L <= j - 1L) tokens[seq.int(open + 1L, j - 1L)] else character()
      if(open >= 2L && identifier[[open - 1L]]){
        node <- tokens[[open - 1L]]
      }
    }else if(j >= 1L && tokens[[j]] == ")"){
      open <- .bt_jags_syntax_match_open(tokens, j)
      if(open + 1L < j && identifier[[open + 1L]]){
        node <- tokens[[open + 1L]]
        if(open + 2L < j && tokens[[open + 2L]] == "["){
          close <- .bt_jags_syntax_match_close(tokens, open + 2L)
          index <- if(!is.na(close) && close > open + 3L) tokens[seq.int(open + 3L, close - 1L)] else character()
        }
      }
    }else if(j >= 1L && identifier[[j]]){
      node <- tokens[[j]]
    }
    if(is.na(node)){
      next
    }
    enclosing  <- Filter(function(loop) loop$from < k && k < loop$to, loops)
    iterations <- if(loops_known) .bt_jags_loop_iterations(enclosing, env)
    if(is.null(iterations)){
      extent <- list(certain = FALSE)
    }else if(iterations$rows == 0L){
      next
    }else{
      extent <- if(!is.null(index)) list(coordinates = .bt_jags_definition_coordinates(index, iterations))
    }
    nodes <- c(nodes, node)
    extents[length(extents) + 1L] <- list(extent)
  }
  if(length(nodes) == 0L){
    return(definitions)
  }

  definitions <- data.frame(node = nodes, stringsAsFactors = FALSE)
  definitions$extent <- extents
  definitions
}

# The environment in which the loop bounds and indices of a syntax are
# evaluated: the unclassed (!is.object()) numeric, integer, and logical
# entries of 'data', whose R arithmetic is the arithmetic of the values JAGS
# receives, and the arithmetic that JAGS indices use, nothing else. A bound
# that uses another entry (a classed one, such as a bit64::integer64, whose
# R methods can compute another value than JAGS does) cannot be evaluated:
# JAGS decides whether its loop runs.
.bt_jags_index_environment <- function(data){

  operators <- new.env(parent = emptyenv())
  for(operator in c("+", "-", "*", "/", "(", "[")){
    assign(operator, get(operator, envir = baseenv()), envir = operators)
  }
  values <- new.env(parent = operators)
  for(name in names(data)){
    value <- data[[name]]
    if(nzchar(name) && !is.object(value) && (is.numeric(value) || is.logical(value))){
      assign(name, value, envir = values)
    }
  }
  values
}

# The tokens of an index or loop range split at the 'separator' (',' or ':')
# that are outside brackets.
.bt_jags_split_top <- function(tokens, separator){

  depth <- cumsum(tokens %in% c("(", "[")) - cumsum(tokens %in% c(")", "]"))
  at <- which(tokens == separator & depth == 0L)
  lapply(Map(c, c(0L, at) + 1L, c(at, length(tokens) + 1L) - 1L), function(bounds){
    if(bounds[[1L]] <= bounds[[2L]]) tokens[seq.int(bounds[[1L]], bounds[[2L]])] else character()
  })
}

# The iterations of the enclosing 'loops' (outermost first) of a relation as
# JAGS runs them: the number of combinations of the loop variables ('rows',
# 0 when a loop runs no iteration: its upper bound is below its lower bound)
# and the value of each variable in each combination ('values'). The bounds
# are evaluated in 'env' (the arithmetic of numbers, the unclassed numeric
# values of the model data, .bt_jags_index_environment(), and the variables
# of the outer loops; a range is split at its colon,
# as JAGS reads it: in JAGS '1:K+1' is 1 to K + 1). NULL when a bound cannot
# be evaluated, is no whole number, or the loops would run more than 'limit'
# iterations: whether and how often the relation runs is not known.
.bt_jags_loop_iterations <- function(loops, env, limit = 1e6){

  allowed <- function(tokens){
    all(grepl("^([A-Za-z][A-Za-z0-9._]*|[0-9]*[.]?[0-9]+([eE][-+]?[0-9]+)?|[-+*/(),]|\\[|\\])$", tokens))
  }
  # the values of an expression for each of 'rows' combinations of the loop
  # variables in 'scope', or NULL
  evaluate <- function(tokens, scope, rows){
    if(length(tokens) == 0L || !allowed(tokens)){
      return(NULL)
    }
    value <- tryCatch(eval(str2lang(paste(tokens, collapse = " ")), envir = scope), error = function(e) NULL)
    if(!is.numeric(value) || !length(value) %in% c(1L, rows) || anyNA(value) ||
       any(!is.finite(value)) || any(value != round(value))){
      return(NULL)
    }
    rep_len(as.numeric(value), rows)
  }
  bounds <- function(tokens, scope, rows){
    parts <- .bt_jags_split_top(tokens, ":")
    if(length(parts) != 2L){
      return(NULL)
    }
    from <- evaluate(parts[[1L]], scope, rows)
    to   <- evaluate(parts[[2L]], scope, rows)
    if(is.null(from) || is.null(to)) NULL else list(from = from, to = to)
  }

  # the combinations of the loop variables; once a loop runs no iteration, the
  # relation does not run, whatever the loops inside it
  scope  <- new.env(parent = env)
  values <- list()
  rows   <- 1L
  for(loop in loops){
    if(rows == 0L){
      break
    }
    range <- bounds(loop$range, scope, rows)
    if(is.null(range) || any(abs(c(range$from, range$to)) > .Machine$integer.max)){
      return(NULL)
    }
    lengths <- pmax(range$to - range$from + 1, 0)
    if(sum(lengths) > limit){
      return(NULL)
    }
    repeated <- rep(seq_len(rows), lengths)
    values   <- lapply(values, function(value) value[repeated])
    values[[loop$variable]] <- sequence(lengths, from = range$from)
    rows <- length(repeated)
    for(variable in names(values)){
      assign(variable, values[[variable]], envir = scope)
    }
  }

  list(rows = rows, values = values)
}

# The coordinates that the index of a relation defines in the 'iterations' of
# its enclosing loops (.bt_jags_loop_iterations(), loops that run): an
# integer matrix with a row per coordinate and a column per dimension, NA in
# the columns of empty dimensions ('x[i, ]', the whole dimension). Only an
# index whose every dimension is empty, a whole-number constant, the variable
# of an enclosing loop, or a range of those ('2:4', 'i:3') is decided; any
# other index (arithmetic such as 'i + 1', data such as 'K', 'idx[i]', or
# 'M[i, i]', a function), a coordinate below 1, a range that runs backwards,
# or more than 'limit' coordinates give NULL: JAGS decides such a definition.
.bt_jags_definition_coordinates <- function(index, iterations, limit = 1e6){

  rows <- iterations$rows
  # the values of a constant or loop variable in each combination, or NULL
  term <- function(tokens){
    if(length(tokens) != 1L){
      return(NULL)
    }
    if(tokens %in% names(iterations$values)){
      return(as.numeric(iterations$values[[tokens]]))
    }
    if(!grepl("^[0-9]*[.]?[0-9]+([eE][-+]?[0-9]+)?$", tokens)){
      return(NULL)
    }
    value <- as.numeric(tokens)
    if(!is.finite(value) || value != round(value) || value > .Machine$integer.max){
      return(NULL)
    }
    rep_len(value, rows)
  }

  # the coordinates, each with the combination ('row') it belongs to
  row <- seq_len(rows)
  coordinates <- matrix(integer(), nrow = rows, ncol = 0L)
  for(dimension in .bt_jags_split_top(index, ",")){
    if(length(dimension) == 0L){
      coordinates <- cbind(coordinates, rep(NA_integer_, length(row)))
      next
    }
    parts <- .bt_jags_split_top(dimension, ":")
    if(length(parts) > 2L){
      return(NULL)
    }
    from <- term(parts[[1L]])
    to   <- if(length(parts) == 2L) term(parts[[2L]]) else from
    if(is.null(from) || is.null(to)){
      return(NULL)
    }
    lengths <- (to - from + 1)[row]
    if(any(lengths < 1) || sum(lengths) > limit){
      return(NULL)
    }
    repeated <- rep(seq_along(row), lengths)
    coordinates <- cbind(coordinates[repeated, , drop = FALSE],
                         as.integer(sequence(lengths, from = from[row])))
    row <- row[repeated]
  }
  if(any(coordinates < 1L, na.rm = TRUE)){
    return(NULL)
  }

  unname(unique(coordinates))
}

# Whether two definitions of one node certainly overlap (extents of
# .bt_jags_syntax_definitions()). A definition that may not run
# (certain = FALSE) overlaps nothing, as JAGS decides; nor does one without
# coordinates (a 'data' entry without an observed element). A definition of
# the whole node (NULL extent) overlaps every other definition that runs, also
# one whose coordinates are not decided. Two indexed definitions overlap when
# they share a coordinate (an empty dimension, 'x[i, ]', covers the
# dimension); when the coordinates of either are not decided or their numbers
# of dimensions differ, JAGS decides, and they are taken not to overlap.
.bt_jags_definitions_overlap <- function(extent, other){

  if(isFALSE(extent$certain) || isFALSE(other$certain)){
    return(FALSE)
  }
  if(any(vapply(list(extent$coordinates, other$coordinates), function(coordinates){
    is.matrix(coordinates) && nrow(coordinates) == 0L
  }, logical(1)))){
    return(FALSE)
  }
  if(is.null(extent) || is.null(other)){
    return(TRUE)
  }
  a <- extent$coordinates
  b <- other$coordinates
  if(is.null(a) || is.null(b) || ncol(a) != ncol(b)){
    return(FALSE)
  }
  compared <- !(apply(is.na(a), 2L, any) | apply(is.na(b), 2L, any))
  if(!any(compared)){
    return(TRUE)
  }
  key <- function(coordinates){
    do.call(paste, c(lapply(which(compared), function(column) coordinates[, column]), sep = ","))
  }

  any(key(a) %in% key(b))
}
