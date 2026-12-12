# Parse and resolve once. The result retains the same two-sided AST as the
# syntax-only parser, while prior owners follow the original input statements.
.bt_hypothesis_parse_fit <- function(hypothesis, fit, namespace, component,
                                     simplify_names, transform_scaled){

  catalog <- parameter_catalog(fit, transform_scaled = transform_scaled)
  ast <- .hypothesis_parse(hypothesis, catalog, namespace, component, simplify_names)
  occurrences <- hypothesis_resolve(ast, catalog, namespace, component, simplify_names)$occurrences
  statement <- occurrences$statement
  if(length(ast$statements) != length(hypothesis)){
    aliases <- .bt_hypothesis_catalog_aliases(hypothesis, catalog, namespace, component, simplify_names)
    split <- .hypothesis_multiway_split(hypothesis, function() aliases$names)
    counts <- lengths(split)
    counts[counts <= 2L] <- 1L
    statement <- rep(seq_along(hypothesis), counts)[statement]
  }
  quantities <- catalog$quantities
  rows <- match(occurrences$quantity_id, quantities$quantity_id)
  owners <- lapply(unique(rows), function(i){
    .bt_hypothesis_quantity_priors(fit, quantities[i, , drop = FALSE], transform_scaled)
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
.bt_hypothesis_quantity_priors <- function(fit, quantity, transform_scaled){

  priors <- attr(fit, "prior_list", exact = TRUE)
  designs <- attr(fit, "formula_design", exact = TRUE)
  key <- quantity$extraction_key[[1L]]
  columns <- key$dependencies
  primitives <- character()
  if(identical(quantity$role, "fixed_coefficient") && transform_scaled && length(columns)){
    parameter <- quantity$formula_parameter
    columns <- .bt_formula_transform_needed_columns(
      columns, attr(fit, "formula_scale", exact = TRUE)[parameter], designs[parameter])
    if(is.null(columns)){
      .bt_stop_refit_required("The coefficient transformation is missing. Refit the model to resolve its prior dependencies.")
    }
  }
  if(identical(key$type, "random_summary")){
    # A directly bound or rescaled SD reads its own prior, even when the
    # implementation extracts several coordinates of its block together.
    if(key$source_type %in% c("identity", "one_to_one_transform") && nzchar(key$source_prior)){
      columns <- key$source_prior
    }
    if(nzchar(key$random_block)){
      term <- .bt_parameter_catalog_alias_random_term(designs, key)
      if(identical(term$correlation$type, "lkj") &&
         any(columns %in% c(term$correlation$primitive_names, .bt_random_effect_cholesky_names(term, term$n_columns)))){
        primitives <- term$correlation$primitive_names
        if(identical(key$source_transform, "lkj2")) columns <- character()
      }
    }
  }
  # A state multiplier can be an expression over several named nodes.
  expressions <- columns[vapply(columns, .bt_formula_multiplier_is_expression, logical(1))]
  for(expr in expressions) columns <- union(columns, all.vars(str2lang(expr)))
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
  # Point expressions and prior parameters may themselves read priors.
  owners <- intersect(entries, owners)
  pending <- owners
  while(length(pending)){
    parents <- unlist(lapply(priors[pending], function(prior){
      unlist(lapply(Filter(is.expression, prior$parameters), all.vars), use.names = FALSE)
    }), use.names = FALSE)
    pending <- setdiff(intersect(entries, parents), owners)
    owners <- union(owners, pending)
  }
  owners <- .hypothesis_joint_prior_owners(priors, owners)
  unique(c(entries[entries %in% owners], primitives))
}
