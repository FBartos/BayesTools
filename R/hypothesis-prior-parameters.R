# Parse and resolve once. The result retains the same two-sided AST as the
# syntax-only parser, while prior owners follow the original input statements.
.bt_hypothesis_parse_fit <- function(hypothesis, fit, namespace, component,
                                     simplify_names, transform_scaled){

  catalog <- parameter_catalog(fit, transform_scaled = transform_scaled)
  parsed <- .hypothesis_parse(hypothesis, catalog, namespace, component, simplify_names, with_origin = TRUE)
  ast <- parsed$ast
  occurrences <- hypothesis_resolve(ast, catalog, namespace, component, simplify_names)$occurrences
  statement <- parsed$origin[occurrences$statement]
  quantities <- catalog$quantities
  rows <- match(occurrences$quantity_id, quantities$quantity_id)
  owners <- lapply(unique(rows), function(i){
    .bt_hypothesis_quantity_priors(fit, catalog, quantities[i, , drop = FALSE], transform_scaled)
  })
  occurrence <- match(rows, unique(rows))
  groups <- lapply(seq_along(hypothesis), function(i){
    unique(as.character(unlist(owners[occurrence[statement == i]], use.names = FALSE)))
  })
  attr(ast, "prior_parameters") <- stats::setNames(groups, hypothesis)
  ast
}

# Read the registered extraction key. For a scaled coefficient use the
# same nonzero fitted sources and uncancelled state multipliers as the
# joint-prior sampler. Its fallback of drawing unrelated priors when column
# layouts are unavailable is a sampling detail and does not change the law.
.bt_hypothesis_quantity_priors <- function(fit, catalog, quantity, transform_scaled, path = character()){

  priors <- attr(fit, "prior_list", exact = TRUE)
  designs <- attr(fit, "formula_design", exact = TRUE)
  key <- quantity$extraction_key[[1L]]
  columns <- key$dependencies
  states <- character()
  primitives <- character()
  if(identical(quantity$role, "fixed_coefficient") && transform_scaled && length(columns)){
    parameter <- quantity$formula_parameter
    reads <- .bt_formula_transform_needed_columns(
      columns, attr(fit, "formula_scale", exact = TRUE)[parameter], designs[parameter],
      separate_multipliers = TRUE)
    if(is.null(reads)){
      .bt_stop_refit_required("The coefficient transformation is missing. Refit the model to resolve its prior dependencies.")
    }
    columns <- reads$columns
    states <- reads$multipliers
  }
  if(identical(key$type, "random_summary")){
    reads <- .bt_hypothesis_random_reads(fit, quantity, key, transform_scaled)
    columns <- reads$columns
    states <- reads$multipliers
    primitives <- reads$primitives
  }
  if(identical(quantity$role, "parameter") && identical(key$type, "coordinate")){
    states <- columns
  }
  bases <- .bt_parameter_coordinates_base(columns)
  entries <- names(priors)
  dirichlet <- vapply(entries, .JAGS_prior_dirichlet_eta_name, character(1))
  owners <- c(bases, entries[dirichlet %in% bases],
              .bt_ordered_quantity_owner(quantity, priors))
  if(identical(quantity$owner_type, "r2_budget")){
    # Gates, full-model totals and the shared rate can have backend names
    # different from the one entry declaring their joint law.
    owners <- c(owners, key$total, paste0(quantity$formula_parameter, "_", quantity$owner_name))
  }
  owners <- intersect(entries, owners)
  pending <- union(owners, states)
  while(length(pending)){
    nodes <- unique(unlist(lapply(pending, function(node){
      if(.bt_formula_multiplier_is_expression(node)) setdiff(all.vars(str2lang(node)), "i") else node
    }), use.names = FALSE))
    bases <- .bt_parameter_coordinates_base(nodes)
    unknown <- nodes[!bases %in% entries]
    for(node in unknown){
      parents <- .bt_hypothesis_node_priors(fit, catalog, node, path)
      owners <- union(owners, parents)
    }
    declared <- intersect(entries, bases)
    owners <- union(owners, declared)
    # Point expressions and prior parameters may themselves read priors.
    parents <- unlist(lapply(priors[declared], function(prior){
      unlist(lapply(Filter(is.expression, prior$parameters), all.vars), use.names = FALSE)
    }), use.names = FALSE)
    pending <- setdiff(parents, owners)
  }
  primitives <- union(primitives, setdiff(owners, entries))
  owners <- .hypothesis_joint_prior_owners(priors, intersect(owners, entries))
  unique(c(entries[entries %in% owners], primitives))
}

# A monitored model-syntax node is not evidence that it is fixed. Follow
# the inputs the model builder registered for the node, on the fitted scale.
.bt_hypothesis_node_priors <- function(fit, catalog, node, path){

  if(node %in% names(.bt_apply_modifiers_constants(fit, NULL))) return(character())
  source <- .bt_relationship_source(catalog$quantities, node)
  edges <- catalog$relationships
  inputs <- edges[edges$consumer_type == source$type & edges$consumer_id == source$id &
                  edges$provider != "BayesTools", , drop = FALSE]
  if(!nrow(inputs) || node %in% path || any(inputs$source_type != "quantity")){
    .bt_parameter_catalog_stop(
      "BayesTools_hypothesis_prior_unavailable",
      paste0("Cannot resolve the prior inputs of '", node, "'. Declare its inputs with ",
             "register_parameter_relationships(), or supply parameter_catalog(fit) to parse syntax only."),
      node = node)
  }
  fitted <- parameter_catalog(fit, transform_scaled = FALSE)
  rows <- match(inputs$source_id, fitted$quantities$quantity_id)
  unlist(lapply(rows, function(i){
    .bt_hypothesis_quantity_priors(fit, fitted, fitted$quantities[i, , drop = FALSE],
                                   transform_scaled = FALSE, path = c(path, node))
  }), use.names = FALSE)
}

# Extraction can reconstruct a whole block at once. The declaration of an
# individual SD or correlation uses only the rows of its covariance map.
.bt_hypothesis_random_reads <- function(fit, quantity, key, transform_scaled){

  reads <- list(columns = key$dependencies, multipliers = character(), primitives = character())
  if(key$source_type %in% c("identity", "one_to_one_transform") && nzchar(key$source_prior)){
    reads$columns <- key$source_prior
    return(reads)
  }
  if(!nzchar(key$random_block) || !key$evaluator %in% c("sd", "sd_variance", "correlation")) return(reads)
  term <- .bt_parameter_catalog_find_random_term(fit, key)
  correlation <- identical(key$evaluator, "correlation")
  sd_names <- term$sd_parameter_names
  if(correlation){
    row <- .bt_random_effect_correlation_rows(term)[[key$index]]
    rows <- row$columns
  }else{
    leaf <- .bt_apply_modifiers_sd_leaf(term, key)
    rows <- which(sd_names %in% leaf)
  }
  map <- if(transform_scaled && is.null(key$observed_sd_scale)){
    if(correlation) leaf <- .bt_apply_modifiers_sd_leaf(term, list(index = 1L))
    .bt_apply_modifiers_unscale_map(fit, quantity$formula_parameter, term, leaf)
  }
  columns <- rows
  sd_columns <- if(correlation) integer() else rows
  if(!is.null(map)){
    M <- map$matrix
    active <- M[rows, , drop = FALSE] != 0
    columns <- which(colSums(active) > 0L)
    # Each side of a correlation loses its own common SD. A side that
    # mixes different SDs depends on their ratios.
    sd_columns <- if(correlation){
      mixed <- apply(active, 1L, function(used) length(unique(sd_names[used])) > 1L)
      which(colSums(active[mixed, , drop = FALSE]) > 0L)
    }else columns
    # A row whose inputs share its multiplier uses the declared covariance.
    # Otherwise its correlation reads the effective SDs of both rows.
    if(correlation && !all(.random_sd_multiplier_rows_certified(M, map$group$sd_multiply_by)[rows])){
      reads$multipliers <- unique(unlist(Filter(is.character, term$sd_multiply_by[columns]), use.names = FALSE))
    }
  }
  reads$columns <- setdiff(reads$columns, c(sd_names, .bt_random_effect_sd_multiplier_parameters(term)))
  reads$columns <- union(reads$columns, sd_names[sd_columns])
  if(identical(term$correlation$type, "lkj") && length(columns) > 1L){
    # The correlation of vine rows i < j reads the first i Cholesky
    # entries of both rows, hence no later partial correlation of row j.
    layout <- .bt_random_effect_lkj_layout(term)
    positions <- sort(layout$position[columns])
    pairs <- .bt_lkj_cholesky_cpc_pairs(layout$K)[layout$free_pairs, , drop = FALSE]
    used <- pairs$j %in% positions & pairs$i <= positions[length(positions) - 1L]
    reads$primitives <- term$correlation$primitive_names[used]
  }
  reads
}
