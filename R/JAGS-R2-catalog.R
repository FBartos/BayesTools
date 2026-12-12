# R-squared budget quantities of the parameter catalog -----------------------
#
# The total of a budget is the catalog quantity of its total coordinate
# (`<parameter>_<name>`), displayed as `<name>{total}`: it has the support and
# the prior density of its Beta prior in the model. Each retained term of a
# budget that retains two or more terms has a derived share quantity,
# `<parameter>_<name>_allocation[<term>]` displayed as `<name>[share: <term>]`:
# its share of the realized total under either gate_action, the gamma
# coordinates of the allocation summed over the term's allocation units (its
# coded coefficients under the kernel laws) over those of the open retained
# units, undefined where the term is closed, with the support [0, 1] and the
# Beta marginal of the Dirichlet allocation against the other open retained
# units. The coordinates of the allocation are backend coordinates. A budget
# that retains one term holds the whole realized total in it and has no share
# quantities.

# The budgets of a bound prior list: for every budget total, its name, the
# formula parameter, the total and allocation nodes, the gamma coordinates of
# the allocation, and the retained terms with their allocation units.
.bt_R2_budget_records <- function(prior_list){

  records <- list()
  if(length(prior_list) == 0L){
    return(records)
  }
  attributes <- lapply(prior_list, attr, which = "R2_budget", exact = TRUE)
  totals <- names(prior_list)[vapply(attributes, function(attribute){
    identical(attribute$role, "total")
  }, logical(1))]
  # the budgets with an external total (R/priors-R2-source.R): by their
  # anchors, and by their bound terms (a budget of one unit without a split)
  anchors <- Filter(function(attribute) isTRUE(attribute$anchor), attributes)
  anchor_keys <- vapply(anchors, `[[`, character(1), "total_name")
  term_keys <- unlist(lapply(prior_list, function(prior){
    if(is.prior.R2(prior) && isTRUE(prior$bound) && !is.null(prior$variance_source)) prior$total_name
  }), use.names = FALSE)
  for(total_name in unique(c(totals, anchor_keys, term_keys))){
    terms <- names(prior_list)[vapply(prior_list, function(prior){
      is.prior.R2(prior) && isTRUE(prior$bound) && identical(prior$total_name, total_name)
    }, logical(1))]
    # the random-effect split of a budget (R/priors-R2-random.R), whose random
    # units are allocation units without a term prior
    budget_attribute <- if(total_name %in% totals){
      attr(prior_list[[total_name]], "R2_budget", exact = TRUE)
    }else if(total_name %in% anchor_keys){
      anchors[[match(total_name, anchor_keys)]]
    }
    split <- budget_attribute$random
    # (a core without terms: the empty configuration of a budget under
    # "remove", every term absent from the formula)
    core <- if(is.prior.R2_budget(prior_list[[total_name]])) prior_list[[total_name]]
    if(length(terms) == 0L && is.null(split) && is.null(core)){
      next
    }
    if(length(terms) > 0L){
      first <- prior_list[[terms[[1L]]]]
      name <- first$budget$name
      parameter <- first$parameter
      allocation_name <- first$allocation_name
      n_units <- first$n_units
      law <- first$budget$law
      source <- .bt_R2_term_variance_source(first)
      sigma <- if(identical(source$kind, "R2_total")) first$budget$sigma
    }else{
      name <- budget_attribute$name
      # the anchor of an external total records its formula (its key is no
      # node name; R/priors-R2-source.R)
      parameter <- if(!is.null(budget_attribute$parameter)) budget_attribute$parameter else
        sub(paste0("_", name, "$"), "", total_name)
      allocation_name <- split$allocation_name
      n_units <- split$n_units
      law <- budget_attribute$law
      source <- if(is.null(budget_attribute$source)) .bt_R2_variance_source(total_name) else budget_attribute$source
      sigma <- split$sigma
      # a core without terms scales no coefficient (no residual SD)
      if(!is.null(core) && is.null(split)){
        allocation_name <- core$allocation_name
        n_units <- core$n_units
      }
    }
    # (a budget, its bound terms or its total entry without the field
    # redistributes)
    gate_action <- .bt_R2_gate_action(if(length(terms) > 0L) prior_list[[terms[[1L]]]]$budget else budget_attribute)
    record <- list(
      core              = if(is.prior.R2_budget(prior_list[[total_name]])) prior_list[[total_name]],
      name              = name,
      parameter         = parameter,
      total_name        = total_name,
      allocation_name   = if(is.na(allocation_name)) NULL else allocation_name,
      n_units           = n_units,
      gamma_coordinates = if(!is.na(allocation_name)){
        paste0(.JAGS_prior_dirichlet_eta_name(allocation_name), "[", seq_len(n_units), "]")
      },
      terms             = lapply(stats::setNames(terms, terms), function(term){
        list(
          parameter = term,
          key       = prior_list[[term]]$term,
          label     = gsub("__xXx__", ":", prior_list[[term]]$term, fixed = TRUE),
          units     = prior_list[[term]]$units
        )
      }),
      law               = law,
      sigma             = sigma,
      source            = source
    )
    # under gate_action = "remove" a budget without a core (no gates, no
    # spike, every term in the formula) has every unit open in every draw:
    # its full-model R-squared is its total, a catalog alias without a node
    if(is.null(record$core) && !.bt_R2_record_external(record) && identical(gate_action, "remove")){
      record$full_alias <- .bt_R2_full_alias_name(total_name)
    }
    if(!is.null(split)){
      record$random <- split
      random_units <- Filter(function(unit) !identical(unit$kind, "term"), split$records)
      record$random_units <- lapply(stats::setNames(random_units, vapply(random_units, `[[`, character(1), "label")),
        function(unit){
          list(parameter = unit$label, key = unit$key, label = unit$label, units = unit$unit, random = TRUE)
        })
    }
    records[[total_name]] <- record
  }

  records
}

# Whether the total of a budget record is an external SD (R/priors-R2-source.R).
.bt_R2_record_external <- function(record){
  identical(record$source$kind, "parameter")
}

# The catalog name of the full-model R-squared of a budget whose total is
# that R-squared (a budget under "remove" without a core): no JAGS node name,
# so that it reserves no name of the model (a core emits the node
# <total>_full instead).
.bt_R2_full_alias_name <- function(total_name){
  paste0(total_name, "{full}")
}

.bt_R2_full_alias_label_parts <- function(record){

  .bt_label_parts(
    components        = paste0(record$name, "{full}"),
    formula_parameter = record$parameter,
    selector          = record$full_alias
  )
}

.bt_parameter_catalog_valid_R2_full_key <- function(key){

  is.character(key$dependencies) && length(key$dependencies) == 1L && !is.na(key$dependencies) &&
    is.character(key$total) && identical(key$total, key$dependencies)
}

# The catalog quantity of the total that an alias {full} key reads (its
# draws, law and support).
.bt_R2_full_alias_total_quantity <- function(quantity){

  quantity$extraction_key[[1L]] <- list(type = "coordinate", dependencies = quantity$extraction_key[[1L]]$dependencies)
  quantity
}

# The quantity ID of the total of a budget record, the parent of its
# quantities ("" for a budget with an external total, which has none).
.bt_R2_record_total_id <- function(record){

  if(.bt_R2_record_external(record)){
    return("")
  }
  .bt_parameter_catalog_quantity_id(record$total_name, record$parameter, "parameter")
}

# The allocation units of a budget record that have share quantities: its
# terms, then the random units of its random-effect split.
.bt_R2_share_units <- function(record){

  c(record$terms, record$random_units)
}

# Fully indexed nodes monitored by a bound budget, keyed by their fitted names.
# A declared source absent from the samples can still be registered as unavailable.
.bt_R2_declared_nodes <- function(prior_list){

  rows <- list()
  add <- function(coordinates, role, term, parameter){
    if(length(coordinates)){
      rows[[length(rows) + 1L]] <<- data.frame(
        coordinate = unname(coordinates), role = role, term = term,
        formula_parameter = parameter, stringsAsFactors = FALSE
      )
    }
  }
  for(record in .bt_R2_budget_records(prior_list)){
    nodes <- if(is.null(record$core)){
      list(total = if(!.bt_R2_record_external(record)) record$total_name,
           allocation = if(!is.null(record$allocation_name)){
             paste0(record$allocation_name, "[", seq_len(record$n_units), "]")
           },
           eta = record$gamma_coordinates)
    }else{
      declared <- .bt_R2_core_nodes(record$core)
      monitors <- .bt_R2_core_monitor(record$core)
      lapply(declared, function(values){
        values[.bt_parameter_coordinates_base(values) %in% monitors]
      })
    }
    for(role in names(nodes)){
      add(nodes[[role]], role, record$name, record$parameter)
    }
    for(term in record$terms){
      prior <- prior_list[[term$parameter]]
      add(.bt_R2_coefficient_names(prior, term$parameter), "coefficient", term$label, record$parameter)
      add(.bt_R2_direction_coordinates(prior, term$parameter), "direction", term$label, record$parameter)
    }
    for(unit in .bt_R2_random_weight_records(record$random$records)){
      if(!is.null(unit$fixed_share_name)){
        add(unit$fixed_share_name, "fixed_share", unit$label, record$parameter)
      }
      if(!is.null(unit$children_name)){
        add(paste0(unit$children_name, "[", seq_len(unit$n_children), "]"), "children", unit$label, record$parameter)
        add(paste0(.JAGS_prior_dirichlet_eta_name(unit$children_name), "[", seq_len(unit$n_children), "]"),
            "children_eta", unit$label, record$parameter)
      }
    }
  }
  if(!length(rows)){
    return(data.frame(coordinate = character(), role = character(), term = character(),
                      formula_parameter = character(), stringsAsFactors = FALSE))
  }
  do.call(rbind, rows)
}

# The allocation nodes of the budgets of a bound prior list (backend
# coordinates), with the gates and, in the empty configuration of a budget
# (never on), the spike indicator of its total.
.bt_R2_allocation_names <- function(prior_list){

  c(names(prior_list)[vapply(prior_list, function(prior){
    isTRUE(attr(prior, "R2_budget", exact = TRUE)$role %in% c("allocation", "children"))
  }, logical(1))],
    unlist(lapply(prior_list[vapply(prior_list, is.prior.R2_budget, logical(1))], function(core){
      c(if(core$n_units > 1L) core$allocation_name, if(core$gates$K > 0L) paste0(core$total_name, c("_gate", "_open")),
        if(.bt_R2_core_empty(core)) .bt_R2_core_nodes(core)$indicator)
    }), use.names = FALSE))
}

# Label parts of the totals of the budgets of a bound prior list, named by
# their coordinates.
.bt_R2_total_label_parts_list <- function(prior_list){

  records <- .bt_R2_budget_records(prior_list)
  # a budget with an external total has no total quantity
  totals <- Filter(Negate(.bt_R2_record_external), records)
  parts <- stats::setNames(lapply(totals, function(record){
    .bt_label_parts(
      components        = paste0(record$name, "{total}"),
      formula_parameter = record$parameter,
      selector          = record$total_name
    )
  }), names(totals))
  # the budget indicator of a gated or spiked budget is the inclusion of its
  # total; a shared Beta rate of its gates is its inclusion rate
  for(record in records){
    nodes <- if(!is.null(record$core)) .bt_R2_core_nodes(record$core)
    # the R-squared of the full model under "remove"
    if(!is.null(nodes$full)){
      parts[[nodes$full]] <- .bt_label_parts(
        components        = paste0(record$name, "{full}"),
        formula_parameter = record$parameter,
        selector          = nodes$full
      )
    }
    if(!is.null(nodes$indicator) && identical(.bt_R2_core_event_node(record$core), nodes$indicator)){
      parts[[nodes$indicator]] <- .bt_label_parts(
        components        = paste0(record$name, "{total} (inclusion)"),
        formula_parameter = record$parameter,
        selector          = nodes$indicator
      )
    }
    if(!is.null(nodes$rate)){
      parts[[nodes$rate]] <- .bt_label_parts(
        components        = paste0(record$name, "{inclusion rate}"),
        formula_parameter = record$parameter,
        selector          = nodes$rate
      )
    }
    # the fixed shares of the terms with random children
    for(unit in record$random$records){
      if(!is.null(unit$fixed_share_name)){
        parts[[unit$fixed_share_name]] <- .bt_label_parts(
          components        = paste0(record$name, "[fixed share: ", unit$label, "]"),
          formula_parameter = record$parameter,
          selector          = unit$fixed_share_name
        )
      }
    }
  }

  parts
}

# Label parts of the prior-list entry 'parameter' when it is the total of a
# budget (NULL otherwise), as the catalog labels its quantity.
.bt_R2_total_prior_label_parts <- function(parameter, prior){

  budget <- attr(prior, "R2_budget", exact = TRUE)
  if(!identical(budget$role, "total") || is.null(budget$name)){
    return(NULL)
  }

  .bt_label_parts(
    components        = paste0(budget$name, "{total}"),
    formula_parameter = .bt_label_formula_parameter(prior),
    selector          = parameter
  )
}

# Canonical name and label parts of the share of 'term' in 'record'.
.bt_R2_share_name <- function(record, term){

  # a budget with an external total is keyed by its formula and name, and its
  # nodes keep the prefix of a total node (R/priors-R2-source.R)
  prefix <- if(.bt_R2_record_external(record)) .bt_R2_source_node_prefix(record$parameter, record$name) else record$total_name
  paste0(prefix, "_allocation[", term$label, "]")
}
.bt_R2_share_label_parts <- function(record, term){
  .bt_label_parts(
    components        = paste0(record$name, "[share: ", term$label, "]"),
    formula_parameter = record$parameter,
    selector          = .bt_R2_share_name(record, term)
  )
}

# Normalize the shared Gamma draws over the open retained allocation units:
# the share of a term is its share of the realized total under either
# gate_action. Tables and deferred extraction use the same measure, including
# NA for a closed term. The units of terms that the formula lacks ("remove")
# are never open: a core masks them with the closed units, and an external
# total (no core) sums over the retained units only.
.bt_R2_share_values <- function(record, samples, terms = names(.bt_R2_share_units(record)),
                                open = .bt_R2_record_open(record, samples)){

  if(!is.null(record$core$split)) return(.bt_R2_split_shares(record, samples, terms))
  .bt_R2_require_columns(samples, record$gamma_coordinates)
  eta <- samples[, record$gamma_coordinates, drop = FALSE]
  if(any(!is.finite(eta)) || any(eta < 0)){
    .bt_R2_unavailable(paste0("The Gamma weights of R-squared budget '",
      record$name, "' must be finite and nonnegative on every supplied draw."))
  }
  if(!is.null(record$core)){
    term_keys <- vapply(record$terms, `[[`, character(1), "key")
    position <- match(record$core$unit_term, term_keys)
    present <- !is.na(position)
    mask <- matrix(0, nrow(eta), ncol(eta))
    mask[, present] <- open[, names(record$terms)[position[present]], drop = FALSE]
    eta <- eta * mask
  }else{
    absent <- setdiff(seq_len(ncol(eta)), unlist(lapply(.bt_R2_share_units(record), `[[`, "units"), use.names = FALSE))
    eta[, absent] <- 0
  }
  total <- rowSums(eta)
  # the random units of a split are always open
  retained <- rowSums(open) > 0 | length(record$random_units) > 0L
  if(any(!is.finite(total[retained]) | total[retained] <= 0)){
    .bt_R2_unavailable(paste0("The open allocation units of R-squared budget '",
      record$name, "' require a positive finite sum of Gamma weights."))
  }
  units <- .bt_R2_share_units(record)
  shares <- matrix(NA_real_, nrow(samples), length(terms))
  for(i in seq_along(terms)){
    term <- units[[terms[[i]]]]
    included <- if(term$parameter %in% colnames(open)) open[, term$parameter] == 1 else rep(TRUE, nrow(samples))
    numerator <- rowSums(eta[included, term$units, drop = FALSE])
    shares[included, i] <- numerator / total[included]
  }
  colnames(shares) <- vapply(units[terms], function(term){
    .bt_R2_share_name(record, term)
  }, character(1))
  shares
}

# The catalog quantities of the shares of the budgets in 'prior_list'.
.bt_R2_share_quantities <- function(coordinates, prior_list){

  rows <- list()
  records <- .bt_R2_budget_records(prior_list)
  for(record in records){
    # the weights of the random children of a unit and the marginal
    # R-squared of a random-effect split (R/priors-R2-random.R)
    rows <- c(rows, .bt_R2_random_quantities(record, coordinates, prior_list))
    rows <- c(rows, .bt_R2_part_quantities(record, coordinates, prior_list))
    # (a single retained unit holds the whole realized total)
    if(length(.bt_R2_share_units(record)) < 2L){
      next
    }
    dependencies <- .bt_R2_share_dependencies(record)
    sources <- match(dependencies, coordinates$coordinate_name)
    status <- if(anyNA(sources) || any(coordinates$monitor_status[sources] == "unavailable")){
      "unavailable"
    }else{
      "derived"
    }
    for(term in .bt_R2_share_units(record)){
      rows[[length(rows) + 1L]] <- .bt_parameter_catalog_quantity(
        canonical_name    = .bt_R2_share_name(record, term),
        namespace         = record$parameter,
        role              = "parameter",
        formula_parameter = record$parameter,
        owner_type        = "r2_budget",
        owner_name        = record$name,
        quantity          = "share",
        term              = term$label,
        component         = term$label,
        arguments         = term$label,
        parent_quantity_id = .bt_R2_record_total_id(record),
        label_parts       = .bt_R2_share_label_parts(record, term),
        fitted_scale      = "unitless",
        display_scale     = "unitless",
        status            = status,
        source_type       = "composite",
        extraction_key    = list(
          type         = "R2_share",
          dependencies = dependencies,
          total        = record$total_name,
          term         = term$parameter,
          units        = as.integer(term$units)
        )
      )
    }
  }
  # the full-model R-squared of a budget under "remove" without a core: an
  # alias of its total (its draws and its law)
  for(record in records){
    if(is.null(record$full_alias)){
      next
    }
    source <- match(record$total_name, coordinates$coordinate_name)
    rows[[length(rows) + 1L]] <- .bt_parameter_catalog_quantity(
      canonical_name    = record$full_alias,
      namespace         = record$parameter,
      role              = "parameter",
      formula_parameter = record$parameter,
      owner_type        = "r2_budget",
      owner_name        = record$name,
      quantity          = "full",
      parent_quantity_id = .bt_R2_record_total_id(record),
      label_parts       = .bt_R2_full_alias_label_parts(record),
      fitted_scale      = "fitted_original",
      display_scale     = "fitted_original",
      status            = if(is.na(source) || coordinates$monitor_status[source] == "unavailable") "unavailable" else "derived",
      source_type       = "identity",
      extraction_key    = list(
        type         = "R2_full",
        dependencies = record$total_name,
        total        = record$total_name
      )
    )
  }
  # the inclusion of every gated term: its gate (times the budget indicator
  # of a spike-and-slab total)
  for(record in records){
    core <- record$core
    if(is.null(core) || core$gates$K == 0L){
      next
    }
    nodes <- .bt_R2_core_nodes(core)
    for(term in .bt_R2_leaf_terms(record)){
      if(!term$key %in% core$terms) next
      gate <- core$term_gate[[term$key]]
      if(gate == 0L){
        next
      }
      dependencies <- nodes$open[[gate]]
      position <- match(dependencies, coordinates$coordinate_name)
      open_name <- paste0(record$total_name, "_open[", term$label, "]")
      rows[[length(rows) + 1L]] <- .bt_parameter_catalog_quantity(
        canonical_name    = open_name,
        namespace         = record$parameter,
        role              = "parameter",
        formula_parameter = record$parameter,
        owner_type        = "r2_budget",
        owner_name        = record$name,
        quantity          = "term_inclusion",
        term              = term$label,
        component         = term$label,
        arguments         = term$label,
        parent_quantity_id = .bt_parameter_catalog_quantity_id(record$total_name, record$parameter, "parameter"),
        label_parts       = .bt_label_parts(
          components        = paste0(term$label, " (inclusion)"),
          formula_parameter = record$parameter,
          selector          = open_name
        ),
        fitted_scale      = "unitless",
        display_scale     = "unitless",
        status            = if(anyNA(position) || any(coordinates$monitor_status[position] == "unavailable")) "unavailable" else "derived",
        source_type       = "identity",
        extraction_key    = list(
          type         = "R2_open",
          dependencies = dependencies,
          total        = record$total_name,
          term         = term$parameter
        )
      )
    }
  }
  if(length(rows) == 0L){
    return(.bt_parameter_catalog_empty_quantities())
  }

  .bt_parameter_catalog_bind_quantities(rows)
}

# Add budget membership to the existing coordinate and factor-cell rows. The
# coefficient's public identity and factor coding belong to the formula.
.bt_R2_register_catalog_owners <- function(quantities, prior_list){

  for(record in .bt_R2_budget_records(prior_list)){
    formula_rows <- quantities$formula_parameter == record$parameter
    labels <- vapply(record$terms, `[[`, character(1), "label")
    coefficient_rows <- which(formula_rows & quantities$role == "fixed_coefficient" &
                              quantities$term %in% labels)
    # the fixed shares of a random-effect split are budget quantities
    for(unit in record$random$records){
      row <- if(!is.null(unit$fixed_share_name)) match(unit$fixed_share_name, quantities$canonical_name) else NA_integer_
      if(!is.na(row)){
        quantities$quantity[row] <- "fixed_share"
        quantities$term[row] <- unit$label
        quantities$component[row] <- unit$label
        quantities$owner_type[row] <- "r2_budget"
        quantities$owner_name[row] <- record$name
        quantities$parent_quantity_id[row] <- .bt_R2_record_total_id(record)
      }
    }
    # a budget with an external total has no total quantity: its coefficients
    # are its members without a parent (R/priors-R2-source.R)
    if(.bt_R2_record_external(record)){
      quantities$quantity[coefficient_rows] <- "coefficient"
      quantities$owner_type[coefficient_rows] <- "r2_budget"
      quantities$owner_name[coefficient_rows] <- record$name
      next
    }
    nodes <- if(!is.null(record$core)) .bt_R2_core_nodes(record$core)
    # (the spike indicator of the empty configuration is a backend coordinate:
    # that budget is never on)
    public_nodes <- c(total = record$total_name, full = nodes$full,
                      budget_inclusion = if(!is.null(record$core)) .bt_R2_core_event_node(record$core),
                      inclusion_rate = nodes$rate)
    rows <- match(unname(public_nodes), quantities$canonical_name)
    if(anyNA(rows) || !all(formula_rows[rows])){
      .bt_stop_refit_required("The fitted parameter map is missing declared R-squared budget quantities. Refit the model.")
    }
    quantities$quantity[rows] <- names(public_nodes)
    quantities$quantity[coefficient_rows] <- "coefficient"
    members <- c(rows, coefficient_rows)
    quantities$owner_type[members] <- "r2_budget"
    quantities$owner_name[members] <- record$name
    total_row <- rows[[1L]]
    quantities$parent_quantity_id[setdiff(members, total_row)] <- quantities$quantity_id[total_row]
  }
  quantities
}

# The budget record of a share key, recomputed from the prior list.
.bt_R2_share_record <- function(prior_list, key){

  record <- .bt_R2_budget_records(prior_list)[[key$total]]
  if(!is.null(key$simplex)){
    return(.bt_R2_weight_record(prior_list, record, key))
  }
  term <- if(!is.null(record)) .bt_R2_share_units(record)[[key$term]]
  if(is.null(term) || !identical(.bt_R2_share_dependencies(record), key$dependencies) ||
     !identical(as.integer(term$units), as.integer(key$units))){
    .bt_stop_refit_required(
      "The R-squared budget of the share quantity of '", key$term,
      "' is not part of the fitted prior list. Refit the model with this version of BayesTools.",
      class = "BayesTools_R2_unavailable"
    )
  }

  list(record = record, term = term,
       alpha = if(is.null(record$core)) prior_list[[record$allocation_name]]$parameters[["alpha"]])
}

# The prior law of a share, its share of the realized total given that its
# term is open (under either gate_action; the Gamma coordinates are
# independent of the gates): the Beta marginal of its units against the other
# retained units of the Dirichlet allocation (an external total under
# "remove" keeps the units of absent terms in its allocation, which hold no
# share), or for a core the mixture over the open configurations that contain
# the term. 'conditional' changes nothing: the share is undefined where its
# term is closed.
.bt_R2_share_prior_law <- function(found, conditional = FALSE){

  record <- found$record
  if(!is.null(record$core) && !isTRUE(found$weight)){
    core <- .bt_R2_split_flat_core(record$core)
    term <- core$unit_term[found$term$units[1L]]
    if(!term %in% core$terms){
      .bt_R2_unavailable("The prior law of the share is unavailable because its unit is always closed.",
                         class = "BayesTools_R2_density_unavailable")
    }
    return(.bt_R2_core_share_law(core, term))
  }
  alpha <- found$alpha
  others <- if(isTRUE(found$weight)) setdiff(seq_along(alpha), found$term$units) else
    setdiff(unlist(lapply(.bt_R2_share_units(record), `[[`, "units"), use.names = FALSE), found$term$units)
  # the complement is summed directly (no cancellation in sum(alpha) - share)
  prior("beta", list(alpha = sum(alpha[found$term$units]), beta = sum(alpha[others])))
}

.bt_parameter_catalog_valid_R2_open_key <- function(key){

  is.character(key$dependencies) && length(key$dependencies) %in% 1:2 &&
    is.character(key$total) && length(key$total) == 1L && !is.na(key$total) &&
    is.character(key$term) && length(key$term) == 1L && !is.na(key$term)
}

.bt_parameter_catalog_valid_R2_share_key <- function(key){

  is.character(key$dependencies) && length(key$dependencies) >= 2L &&
    is.character(key$total) && length(key$total) == 1L && !is.na(key$total) && nzchar(key$total) &&
    is.character(key$term) && length(key$term) == 1L && !is.na(key$term) && nzchar(key$term) &&
    is.numeric(key$units) && length(key$units) >= 1L && !anyNA(key$units) &&
    all(key$units >= 1L & key$units <= length(key$dependencies))
}

# The draws of a share.
.bt_parameter_draw_R2_share <- function(fit, key, model_samples){

  found <- .bt_R2_share_record(attr(fit, "prior_list", exact = TRUE), key)
  if(isTRUE(found$weight)){
    return(.bt_R2_weight_values(model_samples, key))
  }
  as.numeric(.bt_R2_share_values(found$record, model_samples, terms = key$term))
}

# The draws of the inclusion of a gated term.
.bt_parameter_draw_R2_open <- function(fit, key, model_samples){

  open <- rep(1, nrow(model_samples))
  for(column in key$dependencies){
    open <- open * .bt_R2_event_draws(model_samples, column)
  }
  open
}

# A realized open flag includes the budget spike. An ungated member of a
# spiked budget reads the budget indicator; an always-open member has no input.
.bt_R2_record_open_columns <- function(record){

  core <- record$core
  nodes <- if(!is.null(core)) .bt_R2_core_nodes(core)
  lapply(.bt_R2_leaf_terms(record), function(term) .bt_R2_core_open_column(core, term$key, nodes))
}

.bt_R2_record_gating <- function(record){

  unique(as.character(unlist(.bt_R2_record_open_columns(record), use.names = FALSE)))
}

# The prior density of a share: the Beta marginal of its units under the
# Dirichlet allocation of the model ('conditional': given the term's
# inclusion).
.bt_parameter_prior_density_R2_share <- function(object, quantity, key, n_grid, tail_prob, conditional = FALSE){

  prior_list <- attr(object, "prior_list", exact = TRUE)
  found <- .bt_R2_share_record(prior_list, key)
  source <- .bt_R2_share_prior_law(found, conditional = conditional)
  out <- .bt_parameter_prior_density_scalar(source, n_grid = n_grid, tail_prob = tail_prob)
  if(!is.null(out)){
    attr(out, "parameter_prior_density") <- c(
      list(quantity_id = quantity$quantity_id, source = "fitted_parameter_map"),
      if(isTRUE(conditional)) list(conditional = "inclusion")
    )
  }

  out
}

# Registered quantities whose hypotheses use the budget law: total, rate,
# share, the fixed share and weights of a random-effect split, gated scalar
# coefficient, or factor functional with fitted sources. The marginal
# R-squared of a split is listed only as a structural zero, which the
# hypothesis route refuses as a fixed quantity.
.bt_R2_quantity_rows <- function(quantities, prior_list){

  owned <- quantities$provider == "BayesTools" & quantities$owner_type == "r2_budget"
  selected <- owned & (quantities$quantity %in% c("total", "full", "share", "explained", "inclusion_rate", "fixed_share", "weight") |
                         (quantities$quantity == "marginal" & quantities$status == "structural"))
  for(i in which(owned & quantities$quantity == "coefficient")){
    key <- quantities$extraction_key[[i]]
    if(identical(key$type, "factor_level")){
      selected[i] <- length(key$dependencies) > 0L
    }else{
      prior <- prior_list[[quantities$canonical_name[i]]]
      selected[i] <- is.prior.R2(prior) && .bt_R2_term_has_core(prior)
    }
  }
  selected
}

# The root with which hypotheses name a budget quantity inside the engine:
# the canonical name of a total, and for a share the canonical name with its
# term in braces, so that the name is no level reference.
.bt_R2_hypothesis_root <- function(quantity){

  name <- quantity$canonical_name
  key <- quantity$extraction_key[[1L]]
  if(!identical(key$type, "R2_share")){
    return(name)
  }
  root <- sub("\\[([^][]*)\\]$", "{\\1}", name)
  if(!.bt_hypothesis_root_round_trips(root)){
    root <- paste0(sub("\\[([^][]*)\\]$", "", name), "{", gsub("[^A-Za-z0-9_.]", "_", key$term), "}")
  }

  root
}

.bt_R2_require_columns <- function(samples, columns){

  missing <- setdiff(columns, colnames(samples))
  if(length(missing)){
    .bt_R2_unavailable(paste0(
      "The supplied draws lack R-squared budget source coordinates ",
      paste0("'", missing, "'", collapse = ", "), ". Include the declared coordinates."
    ), class = "BayesTools_R2_coordinates_unavailable")
  }
}

.bt_R2_event_draws <- function(samples, column){

  .bt_R2_require_columns(samples, column)
  values <- as.numeric(samples[, column])
  if(any(!values %in% c(0, 1))){
    .bt_R2_unavailable(paste0("The R-squared budget indicator '", column,
      "' must be zero or one on every supplied draw."))
  }
  values
}

# A retained term's effective state is read from its registered open node.
# Request only the terms whose states enter the calculation.
.bt_R2_record_open <- function(record, samples, terms = names(record$terms),
                               sources = .bt_R2_record_open_columns(record)){

  open <- matrix(1, nrow(samples), length(terms), dimnames = list(NULL, terms))
  for(term in terms){
    source <- sources[[term]]
    if(!is.null(source)){
      open[, term] <- .bt_R2_event_draws(samples, source)
    }
  }
  open
}

# Whether the budget of 'record' can carry no signal (its null is a model):
# a spike-and-slab total or gates on every term, so that it has an inclusion
# event (.bt_R2_core_event_node(); not the empty configuration, which carries
# no signal in any draw).
.bt_R2_record_has_null <- function(record){

  !is.null(record$core) && !is.null(.bt_R2_core_event_node(record$core))
}

# The fitted catalog identifies the exact event displayed for a budget or one
# of its terms, independently of its rendering and backend coordinate name.
.bt_R2_event_quantity <- function(quantities, record, term = NULL){

  owner <- quantities$provider == "BayesTools" & quantities$owner_type == "r2_budget" &
    quantities$formula_parameter == record$parameter & quantities$owner_name == record$name
  event <- if(is.null(term)){
    quantities$quantity == "budget_inclusion"
  }else{
    quantities$quantity == "term_inclusion" & quantities$term == term$label
  }
  rows <- which(owner & event)
  if(length(rows) != 1L){
    .bt_stop_refit_required("The R-squared budget lacks a unique inclusion quantity in the fitted catalog. Refit the model.")
  }
  quantities[rows, , drop = FALSE]
}

# Estimates tables of R-squared budgets. The budget total is followed by the
# share of each retained term in place of the allocation coordinates (the
# budgets come from the complete fitted prior list 'prior_list' and the
# values from the unfiltered draws, so that the display filters act on the
# quantities: the shares follow their total, and backend coordinates are never
# shown). A share is undefined (NA) on the draws where its term is closed
# (under either gate_action).
# Gated and spiked budgets show inclusion rows in the style of spike-and-slab
# priors: '<term> (inclusion)' before every gated term and
# '<name>{total} (inclusion)' before a total that can be zero; with
# 'conditional', the coefficients of a gated term (and a total and its
# full-model R-squared) are summarized on the draws where the term (the
# budget) is open. The empty configuration of a budget is never on: no
# inclusion row, and no conditional summary of its total and {full}. Returns
# the samples, the label parts of the created columns, the inclusion columns
# and the warnings.
.bt_JAGS_estimates_R2_budgets <- function(fit, model_samples, raw_model_samples, prior_list,
                                          conditional = FALSE, remove_inclusion = FALSE,
                                          raw = FALSE){

  created <- list()
  inclusion_columns <- character()
  warnings <- character()
  insert <- function(samples, columns, position){
    cbind(
      if(position > 1L) samples[, seq_len(position - 1L), drop = FALSE],
      columns,
      if(position <= ncol(samples)) samples[, position:ncol(samples), drop = FALSE]
    )
  }
  for(record in .bt_R2_budget_records(prior_list)){
    core <- record$core
    nodes <- if(!is.null(core)) .bt_R2_core_nodes(core)
    allocation_columns <- if(!is.null(record$allocation_name)){
      paste0(record$allocation_name, "[", seq_len(record$n_units), "]")
    }
    # a budget with an external total has no total column: its shares and
    # weights take the place of its first backend column
    # (R/priors-R2-source.R)
    external <- .bt_R2_record_external(record)
    anchor_position <- NA_integer_
    if(!raw){
      backend <- c(allocation_columns, .bt_R2_random_children_columns(record),
                   nodes$gates, nodes$open, nodes$indicator, nodes$inclusion)
      model_samples <- model_samples[, !colnames(model_samples) %in% backend, drop = FALSE]
      if(external){
        # the backend columns may already be removed from the table: the rows
        # go before the first remaining column that the draws order after them
        raw_names <- colnames(raw_model_samples)
        anchor <- match(backend, raw_names)
        if(!all(is.na(anchor))){
          later <- which(match(colnames(model_samples), raw_names) > min(anchor, na.rm = TRUE))
          anchor_position <- if(length(later) > 0L) min(later) else ncol(model_samples) + 1L
        }
      }
    }
    total_present <- if(external) !is.na(anchor_position) else record$total_name %in% colnames(model_samples)
    show_shares <- !raw && total_present && length(.bt_R2_share_units(record)) >= 2L
    show_split <- !raw && total_present && !is.null(record$random)
    term_columns <- lapply(names(record$terms), function(term){
      intersect(.bt_R2_coefficient_names(prior_list[[term]], term), colnames(model_samples))
    })
    names(term_columns) <- names(record$terms)
    needed_terms <- if(show_shares){
      names(record$terms)
    }else if(conditional || !remove_inclusion){
      names(term_columns)[lengths(term_columns) > 0L]
    }else{
      character()
    }
    open_columns <- .bt_R2_record_open_columns(record)
    # the inclusion event of the budget (the budget on), shared by its total
    # and its full-model R-squared; the empty configuration has none (its
    # probability is zero)
    event_node <- if(!is.null(core)) .bt_R2_core_event_node(core)
    empty <- !is.null(core) && .bt_R2_core_empty(core)
    need_total_event <- total_present && !is.null(event_node) && (conditional || !remove_inclusion)
    # the R-squared of the full model under "remove" follows its total; with
    # a spike it is zero where the spike is selected
    full_present <- !raw && total_present && !is.null(nodes$full) && nodes$full %in% colnames(model_samples)
    if(!raw && !total_present && !is.null(nodes$full)){
      model_samples <- model_samples[, colnames(model_samples) != nodes$full, drop = FALSE]
    }
    need_full_event <- full_present && conditional && !is.null(event_node)
    sources <- unique(c(
      if(show_shares) .bt_R2_share_dependencies(record),
      if(show_split) .bt_R2_random_split_sources(record, prior_list),
      if(need_total_event || need_full_event) event_node,
      unlist(open_columns[needed_terms], use.names = FALSE)
    ))
    # Materialization honors the current draw view and gives its typed
    # missing-source diagnostic. It also supplies any structural coordinates.
    missing <- setdiff(sources, colnames(raw_model_samples))
    if(length(missing)){
      coordinates <- parameter_coordinates(fit)
      unavailable <- setdiff(missing, coordinates$coordinate_name[
        coordinates$monitor_status %in% c("sampled", "structural")
      ])
      if(length(unavailable)){
        .bt_stop_refit_required("The R-squared budget requires unmonitored coordinates ",
          paste0("'", unavailable, "'", collapse = ", "), ". Refit with these coordinates monitored.",
          class = "BayesTools_refit_monitoring")
      }
      raw_model_samples <- cbind(raw_model_samples, as.matrix(.bt_parameter_draw_dependencies(fit, missing)))
    }
    open <- .bt_R2_record_open(record, raw_model_samples, needed_terms, open_columns)
    if(need_total_event || need_full_event){
      budget_open <- .bt_R2_event_draws(raw_model_samples, event_node)
    }
    if(full_present){
      full_values <- model_samples[, nodes$full, drop = FALSE]
      model_samples <- model_samples[, colnames(model_samples) != nodes$full, drop = FALSE]
      model_samples <- insert(model_samples, full_values, match(record$total_name, colnames(model_samples)) + 1L)
    }
    # the alias {full} of a budget under "remove" without a core: its total
    if(!raw && total_present && !is.null(record$full_alias)){
      full_values <- model_samples[, record$total_name, drop = FALSE]
      colnames(full_values) <- record$full_alias
      model_samples <- insert(model_samples, full_values, match(record$total_name, colnames(model_samples)) + 1L)
      created[[record$full_alias]] <- .bt_R2_full_alias_label_parts(record)
      full_present <- TRUE
    }

    # Conditional summaries: a gated term on the draws where it is open, a
    # total that can be zero on the draws where the budget is on
    if(conditional && !is.null(core)){
      for(term in names(record$terms)){
        if(!record$terms[[term]]$key %in% core$terms) next
        if(core$term_gate[[record$terms[[term]]$key]] == 0L && is.null(core$gates$spike)){
          next
        }
        columns <- term_columns[[term]]
        if(length(columns)){
          model_samples[open[, term] == 0, columns] <- NA_real_
          warnings <- c(warnings, .runjags_conditional_warning(columns, sum(open[, term] == 1)))
        }
      }
      if(need_total_event){
        model_samples[budget_open == 0, record$total_name] <- NA_real_
        warnings <- c(warnings, .runjags_conditional_warning(record$total_name, sum(budget_open)))
      }
      if(need_full_event){
        model_samples[budget_open == 0, nodes$full] <- NA_real_
        warnings <- c(warnings, .runjags_conditional_warning(nodes$full, sum(budget_open)))
      }
      # no draw lies in the inclusion event of the empty configuration
      if(empty){
        columns <- intersect(c(record$total_name, nodes$full), colnames(model_samples))
        if(length(columns)){
          model_samples[, columns] <- NA_real_
          warnings <- c(warnings, .runjags_conditional_warning(columns, 0L))
        }
      }
    }

    # the shares after the total (or in place of the backend columns of an
    # external total)
    total_position <- function(){
      if(external) anchor_position - 1L else match(record$total_name, colnames(model_samples)) + full_present
    }
    if(show_shares){
      shares <- .bt_R2_share_values(record, raw_model_samples, open = open)
      model_samples <- insert(model_samples, shares, total_position() + 1L)
      for(term in .bt_R2_share_units(record)){
        created[[.bt_R2_share_name(record, term)]] <- .bt_R2_share_label_parts(record, term)
      }
    }
    # the marginal R-squared after the total, and the weights of the random
    # children after the shares (R/priors-R2-random.R)
    if(show_split){
      split_columns <- .bt_R2_random_estimate_columns(record, raw_model_samples, prior_list)
      position <- total_position()
      if(show_shares){
        position <- position + ncol(shares)
      }
      if(!is.null(split_columns$weights)){
        model_samples <- insert(model_samples, split_columns$weights, position + 1L)
      }
      if(!is.null(split_columns$marginal)){
        if(conditional && !is.null(core$split)){
          active <- core$split$leaves$child == 0L & core$split$leaves$active
          if(any(active) && (!is.null(core$split$indicator) || all(core$split$leaves$gate[active] > 0L))){
            fixed <- .bt_R2_split_open(core$split, raw_model_samples)[, active, drop = FALSE]
            included <- rowSums(fixed) > 0L
            split_columns$marginal[!included, ] <- NA_real_
            warnings <- c(warnings, .runjags_conditional_warning(.bt_R2_marginal_name(record), sum(included)))
          }
        }
        model_samples <- insert(model_samples, split_columns$marginal, total_position() + 1L)
      }
      created <- c(created, split_columns$created)
    }

    # The canonical event IDs and labels are shared with direct selections.
    if(!raw && !remove_inclusion && !is.null(core)){
      quantities <- parameter_catalog(fit, apply_modifiers = FALSE)$quantities
      if(need_total_event){
        event <- .bt_R2_event_quantity(quantities, record)
        column <- event$canonical_name
        model_samples <- insert(model_samples, matrix(budget_open, ncol = 1L,
          dimnames = list(NULL, column)), match(record$total_name, colnames(model_samples)))
        created[[column]] <- event$label_parts[[1L]]
        inclusion_columns <- c(inclusion_columns, column)
      }
      for(term in names(record$terms)){
        if(!record$terms[[term]]$key %in% core$terms) next
        if(core$term_gate[[record$terms[[term]]$key]] == 0L){
          next
        }
        present <- which(colnames(model_samples) %in% term_columns[[term]])
        if(length(present) == 0L){
          next
        }
        event <- .bt_R2_event_quantity(quantities, record, record$terms[[term]])
        column <- event$canonical_name
        model_samples <- insert(model_samples, matrix(open[, term], ncol = 1L, dimnames = list(NULL, column)), min(present))
        created[[column]] <- event$label_parts[[1L]]
        inclusion_columns <- c(inclusion_columns, column)
      }
      if(total_present && !is.null(core$split)){
        for(term in rev(.bt_R2_leaf_terms(record))){
          if(!isTRUE(term$random) || core$term_gate[[term$key]] == 0L) next
          event <- .bt_R2_event_quantity(quantities, record, term)
          column <- event$canonical_name
          values <- .bt_R2_event_draws(raw_model_samples, event$extraction_key[[1L]]$dependencies)
          model_samples <- insert(model_samples, matrix(values, ncol = 1L, dimnames = list(NULL, column)),
                                  total_position() + 1L)
          created[[column]] <- event$label_parts[[1L]]
          inclusion_columns <- c(inclusion_columns, column)
        }
      }
    }
  }

  list(model_samples = model_samples, created = created, inclusion_columns = inclusion_columns,
       warnings = warnings)
}

# The rows of runjags_inference_table() for the budgets of 'prior_list': the
# budget (when it can be zero) and every gated term, with the marginal prior
# inclusion probability, the posterior inclusion probability and the
# inclusion Bayes factor. Each row is list(parameter, label parts, prior,
# indicators per chain). The empty configuration of a budget has no row, as
# its absent terms have none (its inclusion probability is zero).
.bt_R2_inference_rows <- function(prior_list, model_samples_list, quantities){

  rows <- list()
  for(record in .bt_R2_budget_records(prior_list)){
    core <- record$core
    if(is.null(core)){
      next
    }
    marginals <- .bt_R2_gate_marginals(core$gates, core$terms)
    terms <- .bt_R2_leaf_terms(record)
    open_list <- lapply(model_samples_list, function(samples) .bt_R2_record_open(record, as.matrix(samples), names(terms)))
    if(.bt_R2_record_has_null(record)){
      event <- .bt_R2_event_quantity(quantities, record)
      indicator <- event$extraction_key[[1L]]$dependencies
      rows[[length(rows) + 1L]] <- list(
        parameter  = record$total_name,
        event_id   = event$quantity_id,
        role       = "r2_budget_inclusion",
        parts      = .bt_R2_total_label_parts_list(prior_list)[[record$total_name]],
        prior_prob = marginals$budget,
        prior_null = marginals$null,
        indicators = lapply(model_samples_list, .bt_R2_event_draws, column = indicator)
      )
    }
    for(term in names(terms)){
      key <- terms[[term]]$key
      if(!key %in% core$terms || core$term_gate[[key]] == 0L){
        next
      }
      event <- .bt_R2_event_quantity(quantities, record, terms[[term]])
      rows[[length(rows) + 1L]] <- list(
        parameter  = term,
        event_id   = event$quantity_id,
        role       = "r2_term_inclusion",
        parts      = if(isTRUE(terms[[term]]$random)){
          .bt_label_parts(components = terms[[term]]$label, formula_parameter = record$parameter,
                          selector = event$canonical_name)
        }else .bt_label_parts_inclusion_term(term, prior_list[[term]]),
        prior_prob = marginals$open[[key]],
        prior_null = marginals$closed[[key]],
        indicators = lapply(open_list, function(open) open[, term])
      )
    }
  }

  rows
}

# The prior law of a catalog quantity of a gated or spiked budget (NULL for
# other quantities): the realized total (atom at zero), the budget indicator
# and the inclusion of a gated term (Bernoulli of the marginal probability).
.bt_R2_quantity_law <- function(object, key, conditional = FALSE){

  if(identical(key$type, "random_summary")){
    return(.bt_R2_random_sd_law(object, key, conditional))
  }
  prior_list <- attr(object, "prior_list", exact = TRUE)
  if(identical(key$type, "R2_part")){
    return(.bt_R2_part_law(prior_list, key, conditional))
  }
  if(identical(key$type, "R2_open")){
    record <- .bt_R2_budget_records(prior_list)[[key$total]]
    core <- record$core
    marginals <- .bt_R2_gate_marginals(core$gates, core$terms)
    term_key <- .bt_R2_leaf_terms(record)[[key$term]]$key
    return(.bt_R2_bernoulli_law(marginals$open[[term_key]], marginals$closed[[term_key]]))
  }
  if(identical(key$type, "factor_level")){
    return(.bt_R2_level_law(prior_list, key, conditional))
  }
  if(!identical(key$type, "coordinate")){
    return(NULL)
  }
  if(length(key$dependencies) != 1L){
    return(.bt_R2_level_law(prior_list, key, conditional))
  }
  term <- prior_list[[key$dependencies]]
  if(is.prior.R2(term) && .bt_R2_fixed_zero(term)) return(prior("spike", list(0)))
  core <- .bt_R2_gated_total_core(prior_list, key$dependencies)
  if(!is.null(core)){
    return(.bt_R2_core_total_law(core, conditional = conditional))
  }
  core <- .bt_R2_indicator_core(prior_list, key$dependencies)
  if(!is.null(core)){
    # The spike indicator has its declared law even when the design
    # tilt has no exact prior provider for the individual term gates.
    if(!is.null(core$gates$spike)){
      return(.bt_R2_bernoulli_law(core$gates$spike$p, .bt_R2_spike_off(core$gates)))
    }
    marginals <- .bt_R2_gate_marginals(core$gates, core$terms)
    return(.bt_R2_bernoulli_law(marginals$budget, marginals$null))
  }
  core <- .bt_R2_rate_core(prior_list, key$dependencies)
  if(!is.null(core)){
    return(.bt_R2_core_rate_law(core))
  }
  core <- .bt_R2_full_core(prior_list, key$dependencies)
  if(!is.null(core)){
    return(.bt_R2_core_full_law(core, conditional = conditional))
  }

  .bt_R2_gated_coefficient_law(prior_list, key, conditional)
}

# The prior law of a factor level (or a coded coefficient of a factor) of an
# R2 term, gated or not (NULL for other quantities).
.bt_R2_level_law <- function(prior_list, key, conditional = FALSE){

  owner <- .bt_R2_term_owner(prior_list, key$dependencies)
  if(is.null(owner)){
    return(NULL)
  }
  if(.bt_R2_term_has_core(prior_list[[owner]])){
    return(.bt_R2_gated_coefficient_law(prior_list, key, conditional))
  }

  .bt_R2_functional_law(prior_list[[owner]], owner, key)
}

# The point plan of the realized total of a gated or spiked budget and of the
# full-model R-squared of a core under "remove" ({full}): both share the
# inclusion event of the budget (.bt_R2_core_event_node(), the budget being
# on), the total has an atom at zero off the event, and {full} where the spike
# of a spike-and-slab total is selected (with a spike the two coincide;
# without one {full} is continuous on both sides of the event). The empty
# configuration has no event (probability zero): its total is zero in every
# draw, and its {full} keeps the atom of the spike. NULL for other quantities
# and for a budget that is always on.
.bt_R2_total_point_plan <- function(fit, quantity){

  key <- quantity$extraction_key[[1L]]
  if(!identical(key$type, "coordinate") || length(key$dependencies) != 1L){
    return(NULL)
  }
  prior_list <- attr(fit, "prior_list", exact = TRUE)
  total_core <- .bt_R2_gated_total_core(prior_list, key$dependencies)
  core <- if(!is.null(total_core)) total_core else .bt_R2_full_core(prior_list, key$dependencies)
  if(is.null(core)){
    return(NULL)
  }
  nodes <- .bt_R2_core_nodes(core)
  spike <- !is.null(core$gates$spike)
  # the spike-and-slab form of a 0/1 node: 0 the null, 1 the slab; the null
  # is an atom at zero ('null_atom') or continuous. The probabilities of the
  # null ('off') and of the slab ('on') are the pair of the gate law, not 1
  # minus the other (a null below the rounding of 1 - on keeps its mass).
  plan <- function(indicator, on, off, null_atom, event){
    plan_prior <- prior_spike_and_slab(prior("beta", list(1, 1)), prior_inclusion = prior("spike", list(on)))
    components <- attr(plan_prior, "components")
    list(
      kind        = "point",
      origin      = "prior",
      owner       = core$total_name,
      prior       = plan_prior,
      locations   = stats::setNames(ifelse(components == "null" & null_atom, 0, NA_real_), components),
      prior_probabilities = ifelse(components == "null", off, on),
      indicator   = indicator,
      unknown     = FALSE,
      chain_gates = character(),
      event_components = if(event) components == "alternative",
      event_reason     = NULL,
      event_gates = if(event) indicator else character(),
      event_rule  = "AND"
    )
  }
  if(.bt_R2_core_empty(core)){
    out <- if(!is.null(total_core)){
      # zero in every draw (a prior with one branch)
      list(kind = "point", origin = "prior", owner = core$total_name, prior = prior("spike", list(0)),
           locations = 0, prior_probabilities = 1, indicator = NULL, unknown = FALSE,
           chain_gates = character(), event_components = NULL, event_reason = NULL,
           event_gates = character(), event_rule = "AND")
    }else if(spike){
      plan(nodes$indicator, core$gates$spike$p, .bt_R2_spike_off(core$gates), null_atom = TRUE, event = FALSE)
    }else{
      list(kind = "point", origin = "prior", owner = core$total_name, prior = prior("beta", list(core$a, core$b)),
           locations = NA_real_, prior_probabilities = 1, indicator = NULL, unknown = FALSE, atom_free = TRUE,
           chain_gates = character(), event_components = NULL, event_reason = NULL,
           event_gates = character(), event_rule = "AND")
    }
    out$event_impossible <- .bt_R2_core_empty_reason(core)
    return(out)
  }
  event <- .bt_R2_core_event_node(core)
  if(is.null(event)){
    return(NULL)
  }

  if(.bt_R2_dilution_needs_prior(core$gates)){
    if(spike) return(plan(event, core$gates$spike$p, .bt_R2_spike_off(core$gates), TRUE, TRUE))
    return(.bt_R2_posterior_gate(event, null_atom = !is.null(total_core)))
  }
  marginals <- .bt_R2_gate_marginals(core$gates, core$terms)
  plan(event, marginals$budget, marginals$null, null_atom = !is.null(total_core) || spike, event = TRUE)
}

# The factor by which the scale transformation of the predictors multiplies
# the coefficients 'dependencies' of an R2 term of the formula parameter
# 'formula_parameter': 1 when it leaves them unchanged, the weight of a pure
# rescaling of a single coefficient, and NULL when an original-scale
# coefficient combines several fitted coefficients.
.bt_R2_original_scale_factor <- function(fit, formula_parameter, dependencies){

  if(is.null(attr(fit, "formula_scale", exact = TRUE)[[formula_parameter]])){
    return(1)
  }
  routes <- lapply(dependencies, function(dependency){
    JAGS_formula_coefficient_route(fit, formula_parameter, dependency)
  })
  types <- vapply(routes, function(route) route[["type"]], character(1))
  if(all(types == "identity")){
    return(1)
  }
  # every coefficient multiplied by its own constant: a common constant
  # multiplies every combination of them
  factors <- vapply(seq_along(dependencies), function(i){
    if(identical(types[[i]], "identity")) return(1)
    weights <- routes[[i]][["weights"]]
    if(identical(types[[i]], "affine") && length(weights) == 1L && identical(names(weights), dependencies[[i]]) &&
       is.finite(weights) && weights != 0){
      return(unname(weights))
    }
    NA_real_
  }, numeric(1))
  if(anyNA(factors) || max(abs(factors - factors[[1L]])) > 1e-12 * abs(factors[[1L]])){
    return(NULL)
  }
  factors[[1L]]
}

# Convert an R2 coefficient to original predictor units. The fitted-coordinate
# projection and its selected (possibly conditioned) prior receive the same
# multiplier. The residual SD belongs to the formula contribution.
.bt_R2_original_scale_mixed_posterior <- function(values, factor){

  meta <- .bt_meta_container(values)
  quantities <- meta$quantities
  quantities$weights[[1L]] <- quantities$weights[[1L]] * factor

  density <- meta$prior_density
  if(!is.null(density)){
    origin <- attr(density, "parameter_prior_density", exact = TRUE)
    map <- .bt_posterior_transformation("lin", list(a = 0, b = factor))
    density <- .prior_density_output_transform(density, map)
    attr(density, "parameter_prior_density") <- origin
  }
  values[] <- as.numeric(values) * factor
  values <- .bt_meta_refresh(values)
  support <- meta$support
  if(!is.null(support)){
    support$bounds <- sort(support$bounds * factor)
    if(length(support$points)) support$points <- sort(support$points * factor)
  }
  atoms <- meta$atoms
  if(!is.null(atoms) && length(atoms$locations)){
    atoms$locations[] <- atoms$locations * factor
  }

  .bt_meta_assign(values, list(quantities = quantities, support = support, atoms = atoms, prior_density = density))
}

# The original-scale factor of the coefficient 'parameter' of the R2 term
# 'prior' from the declared predictor scales 'formula_scale' (1 when the
# scale transformation leaves it unchanged, the weight of a pure rescaling,
# NULL for a combination of several fitted coefficients).
.bt_R2_formula_scale_factor <- function(formula_scale, prior, parameter){

  prefix <- prior$parameter
  scale <- formula_scale[[prefix]]
  spec <- if(!is.null(scale)) .bt_formula_unscale_spec(scale)
  if(is.null(spec)){
    return(1)
  }
  transform <- .bt_formula_coefficient_transform(names(spec$multipliers), scale, prefix,
    log_intercept = isTRUE(attr(scale, "log_intercept", exact = TRUE)))
  recipe <- transform$prior_recipes[[parameter]]
  if(is.null(recipe) || !identical(recipe$type, "raw_affine")){
    return(NULL)
  }
  weights <- recipe$weights[recipe$weights != 0]
  if(length(weights) == 1L && identical(names(weights), parameter) && is.finite(weights)){
    return(unname(weights))
  }
  NULL
}

# The law of a coefficient multiplied by 'factor': its R2 components restricted
# to the multiplied combination, its atom at zero unchanged.
.bt_R2_scale_law <- function(law, factor){

  if(factor == 1){
    return(law)
  }
  scale_part <- function(part){
    if(is.prior.R2(part)){
      part$functional_L <- factor * (if(is.null(part$functional_L)) 1 else part$functional_L)
      class(part) <- c("prior", "prior.simple", "prior.R2")
    }
    part
  }
  if(!is.prior.mixture(law)){
    return(scale_part(law))
  }
  parts <- lapply(unclass(law), scale_part)
  weights <- vapply(parts, function(part) part$prior_weights, numeric(1))
  .bt_R2_mixture(parts, weights, vapply(parts, is.prior.point, logical(1)))
}

# The transformed prior densities of as_mixed_posteriors() with the scalar
# coefficients of R2 terms replaced by their own laws on the original scale
# (given the condition event), when the scale transformation rescales them;
# the other entries (and a coefficient combined with others) are kept.
.bt_R2_scaled_prior_densities <- function(prior_densities, prior_list, formula_scale, condition_event){

  for(parameter in names(prior_densities)){
    prior <- prior_list[[parameter]]
    if(!is.prior.R2(prior) || !isTRUE(prior$bound) || prior$d != 1L || is.prior.factor(prior)){
      next
    }
    factor <- .bt_R2_formula_scale_factor(formula_scale, prior, parameter)
    if(is.null(factor)){
      next
    }
    density <- tryCatch({
      law <- .bt_R2_conditioned_law(prior_list, condition_event, parameter)
      if(is.null(law)){
        key <- list(type = "coordinate", dependencies = parameter)
        law <- if(.bt_R2_term_has_core(prior)){
          .bt_R2_gated_coefficient_law(prior_list, key)
        }else{
          .bt_R2_functional_law(prior, parameter, key)
        }
      }
      law <- .bt_R2_scale_law(law, factor)
      .bt_parameter_prior_density_scalar(.bt_R2_grid_law(law), n_grid = .prior_linear_density_default_grid(),
        tail_prob = .prior_linear_density_tail_prob())
    }, BayesTools_R2_density_unavailable = function(condition) NULL)
    if(!is.null(density)){
      prior_densities[[parameter]] <- density
    }
  }

  prior_densities
}
