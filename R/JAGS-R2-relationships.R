# Fitted provenance for R-squared formula budgets. The normalized weights of
# a kernel term may have several units, while an exact-law term owns one.
.bt_R2_relationships <- function(add, quantities, prior_list, formula_design = NULL){

  records <- .bt_R2_budget_records(prior_list)
  for(record in records){
    owned <- quantities[quantities$provider == "BayesTools" & quantities$owner_type == "r2_budget" &
                        quantities$formula_parameter == record$parameter & quantities$owner_name == record$name, , drop = FALSE]
    allocation <- .bt_relationship_vertex("r2_budget", record$parameter, record$name)
    edge <- function(source_type, source, consumer_type, consumer, relation, term = ""){
      add(source_type, source, consumer_type, consumer, relation,
          formula_parameter = record$parameter, allocation = record$name,
          component = term, normalization = record$law)
    }
    id <- function(kind) owned$quantity_id[owned$quantity == kind]
    total <- id("total")
    # the total: its quantity with the residual scale, or an SD parameter of
    # the model without a residual scale (R/priors-R2-source.R)
    if(.bt_R2_record_external(record)){
      source <- .bt_relationship_source(quantities, record$source$name)
      edge(source$type, source$id, "allocation", allocation, "budget_total")
    }else{
      edge("quantity", total, "allocation", allocation, "budget_total")
      scale <- record$sigma
      if(is.null(scale)){
        # (a budget without terms of the formula scales no coefficient)
      }else if(is.numeric(scale)){
        edge("constant", sprintf("%.17g", scale), "allocation", allocation, "residual_sd")
      }else{
        source <- .bt_relationship_source(quantities, scale)
        edge(source$type, source$id, "allocation", allocation, "residual_sd")
      }
    }
    # All Gamma draws and realized term gates participate in normalization.
    edge("coordinate", record$gamma_coordinates, "allocation", allocation, "simplex_source")
    nodes <- if(!is.null(record$core)) .bt_R2_core_nodes(record$core)
    edge("coordinate", .bt_R2_record_gating(record), "allocation", allocation, "active_set")
    edge("coordinate", nodes$variable, "quantity", total, "slab_total")
    # (the empty configuration is never on: its total is zero)
    edge("coordinate", if(!is.null(record$core)) .bt_R2_core_event_node(record$core), "quantity", total, "budget_gate")
    # the R-squared of the full model under "remove": the slab total, zero
    # where the spike is selected
    full <- id("full")
    edge("coordinate", nodes$variable, "quantity", full, "slab_total")
    if(!is.null(record$core$gates$spike)){
      edge("coordinate", nodes$indicator, "quantity", full, "budget_gate")
    }
    budget_event <- id("budget_inclusion")
    if(length(budget_event)){
      # Without a spike, the budget indicator is the OR of its primitive gates.
      event_sources <- if(is.null(record$core$gates$spike)) nodes$gates else nodes$indicator
      edge("coordinate", event_sources, "quantity", budget_event, "budget_inclusion")
      edge("coordinate", nodes$inclusion, "quantity", budget_event, "inclusion_probability")
    }
    rate <- id("inclusion_rate")
    # The collapsed gate law draws this rate conditional on the raw gates.
    edge("coordinate", nodes$rate_u, "quantity", rate, "rate_draw")
    edge("coordinate", nodes$gates, "quantity", rate, "conditions_rate")

    for(term in record$terms){
      component <- .bt_relationship_vertex("r2_budget", record$parameter, record$name, term$key)
      member <- owned[owned$term == term$label, , drop = FALSE]
      coefficient <- prior_list[[term$parameter]]
      edge("allocation", allocation, "allocation_component", component, "allocates", term$label)
      weights <- if(!is.null(record$allocation_name)){
        paste0(record$allocation_name, "[", term$units, "]")
      }
      edge("coordinate", weights, "allocation_component", component, "allocation_weight", term$label)
      edge("coordinate", .bt_R2_direction_coordinates(coefficient, term$parameter),
           "allocation_component", component, "coefficient_direction", term$label)
      gate <- if(!is.null(record$core)) .bt_R2_term_open_column(coefficient)
      edge("coordinate", gate, "allocation_component", component, "inclusion_gate", term$label)
      edge("allocation_component", component, "quantity", member$quantity_id[member$quantity == "coefficient"],
           "budget_coefficient", term$label)
      edge("allocation_component", component, "quantity", member$quantity_id[member$quantity == "share"],
           "share", term$label)
      event <- member$quantity_id[member$quantity == "term_inclusion"]
      edge("allocation_component", component, "quantity", event, "term_inclusion", term$label)
      if(length(event)){
        index <- record$core$term_gate[[term$key]]
        edge("coordinate", nodes$gates[[index]], "quantity", event, "raw_gate", term$label)
        if(!is.null(record$core$gates$spike)){
          edge("coordinate", nodes$indicator, "quantity", event, "budget_gate", term$label)
        }
      }
    }
    for(term in .bt_R2_leaf_terms(record)){
      if(!isTRUE(term$random) || record$core$term_gate[[term$key]] == 0L) next
      event <- owned$quantity_id[owned$quantity == "term_inclusion" & owned$term == term$label]
      index <- record$core$term_gate[[term$key]]
      edge("coordinate", nodes$gates[[index]], "quantity", event, "raw_gate", term$label)
      if(!is.null(record$core$gates$spike)){
        edge("coordinate", nodes$indicator, "quantity", event, "budget_gate", term$label)
      }
    }
  }
  .bt_R2_source_owned_relationships(add, quantities, records, formula_design)
  invisible(NULL)
}

# The total of a budget with an external total that has no prior-list entry
# (one random-intercept unit with one child, R/priors-R2-source.R), hence no
# budget record: its SD source, from the budget record of its owned blocks.
.bt_R2_source_owned_relationships <- function(add, quantities, records, formula_design){

  done <- names(records)
  for(design in .bt_random_effect_summary_designs(formula_design)){
    for(random_term in design$random_effects){
      split <- if(.bt_random_effect_is_R2_owned(random_term)) random_term$sd_binding$R2
      if(!identical(split$source$kind, "parameter")){
        next
      }
      key <- .bt_R2_source_budget_key(split$parameter, split$budget)
      if(key %in% done){
        next
      }
      done <- c(done, key)
      source <- .bt_relationship_source(quantities, split$source$name)
      # an external total has only the exact law (prior_R2())
      add(source$type, source$id, "allocation", .bt_relationship_vertex("r2_budget", split$parameter, split$budget),
          "budget_total", formula_parameter = split$parameter, allocation = split$budget, normalization = "exact")
    }
  }

  invisible(NULL)
}
