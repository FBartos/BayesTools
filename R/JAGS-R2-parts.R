# Explained variance by term. A share is undefined when the term is
# closed, but the amount of the realized R-squared assigned to it is zero.
.bt_R2_part_quantities <- function(record, coordinates, prior_list){

  if(.bt_R2_record_external(record)) return(list())
  units <- .bt_R2_share_units(record)
  rows <- list()
  common <- c(record$total_name, if(length(units) > 1L) c(record$gamma_coordinates, .bt_R2_record_gating(record)))
  for(i in seq_along(units)){
    term <- units[[i]]
    label <- term$label
    unit_key <- if(isTRUE(term$random)) term$key else .bt_R2_term_key(label)
    split <- record$random$records[[unit_key]]
    label <- .bt_inline_display(label)
    if(identical(split$kind, "intercept")) label <- "1"
    parts <- c("term", if(!is.null(split$fixed_share_name)) c("fixed", "random"),
               if(isTRUE(split$n_children > 1L)) rep("block", split$n_children))
    for(j in seq_along(parts)){
      part <- parts[[j]]
      index <- if(part == "block") j - match("block", parts) + 1L
      block <- if(part == "block") split$children[[index]]$block
      argument <- switch(part, term = label, block = paste(label, "|", block), paste0(label, ", ", part))
      aliases <- paste0("r2(", argument, ")")
      if(part == "term" && is.null(split$fixed_share_name)){
        aliases <- c(aliases, paste0("r2(", label, if(isTRUE(term$random)) ", random)" else ", fixed)"))
      }
      if(isTRUE(split$n_children == 1L) && (part == "random" || (part == "term" && isTRUE(term$random)))){
        block <- split$children[[1L]]$block
        aliases <- c(aliases, paste0("r2(", label, " | ", block, ")"))
      }
      share <- if(part != "term") split$fixed_share_name
      child <- if(part == "block") split$children_name
      deps <- c(common, if(!is.null(share) && !is.prior.point(prior_list[[share]])) share,
                if(!is.null(child)) .bt_R2_random_children_eta(split))
      selected <- NULL
      leaves <- record$core$split$leaves
      if(!is.null(leaves)){
        which_part <- switch(part, term = TRUE, fixed = leaves$child == 0L,
                             random = leaves$child > 0L, block = leaves$block == block)
        selected <- leaves$key[leaves$unit == term$units[[1L]] & which_part]
        deps <- c(record$total_name, .bt_R2_split_dependencies(record$core$split))
      }
      sources <- match(deps, coordinates$coordinate_name)
      top <- 1
      if(!is.null(share) && is.prior.point(prior_list[[share]])){
        p <- prior_list[[share]]$parameters[["location"]]
        top <- if(part == "fixed") p else 1 - p
      }
      if(!is.null(leaves)){
        if(!any(leaves$active & leaves$key %in% selected)){
          top <- 0
        }else if(top < 1){
          # A fixed split bounds this part unless its complement can close.
          other <- if(part == "fixed") leaves$child > 0L else leaves$child == 0L
          if(any(leaves$unit == term$units[[1L]] & other & (leaves$gate > 0L | leaves$disabled))) top <- 1
        }
      }
      canonical <- paste0(record$total_name, "_r2{", i, "_", j, "}")
      status <- if(top == 0) "structural" else if(anyNA(sources) ||
        any(coordinates$monitor_status[sources] == "unavailable")) "unavailable" else "derived"
      rows[[length(rows) + 1L]] <- .bt_parameter_catalog_quantity(
        canonical_name = canonical, namespace = record$parameter, role = "parameter",
        formula_parameter = record$parameter, owner_type = "r2_budget", owner_name = record$name,
        quantity = "explained", term = term$label, component = argument, arguments = argument,
        parent_quantity_id = .bt_R2_record_total_id(record),
        label_parts = .bt_label_parts(components = aliases[[1L]], formula_parameter = record$parameter,
                                     selector = canonical),
        fitted_scale = "unitless", status = status, fixed_value = if(top == 0) 0 else NA_real_,
        source_type = if(top == 0) "structural_zero" else "composite",
        extraction_key = list(type = "R2_part", total = record$total_name, term = term$parameter,
          part = part, share = share, child = child, index = index, top = top,
          unit_key = unit_key, block = block, label = label, leaves = selected,
          dependencies = deps, aliases = aliases)
      )
    }
  }
  rows
}

.bt_parameter_catalog_valid_R2_part_key <- function(key){

  is.character(key$dependencies) && length(key$dependencies) > 0L && !anyNA(key$dependencies) &&
    identical(key$total, key$dependencies[[1L]]) && is.character(key$term) && length(key$term) == 1L &&
    isTRUE(key$part %in% c("term", "fixed", "random", "block")) &&
    is.numeric(key$top) && length(key$top) == 1L && isTRUE(key$top >= 0 & key$top <= 1)
}

.bt_R2_part_aliases <- function(key, parameter, formula_design){

  aliases <- key$aliases
  if(!is.null(key$block)){
    term <- .bt_parameter_catalog_alias_random_term(formula_design,
      list(random_block = key$block, formula_parameter = parameter))
    if(!is.null(term$group_label)){
      aliases <- c(aliases, paste0("r2(", key$label, " | ", term$group_label, ")"))
    }
  }
  aliases <- unique(c(aliases, gsub(" ", "", aliases, fixed = TRUE)))
  c(aliases, paste0("(", parameter, ") ", aliases))
}

.bt_parameter_draw_R2_part <- function(fit, key, model_samples){

  priors <- attr(fit, "prior_list", exact = TRUE)
  record <- .bt_R2_budget_records(priors)[[key$total]]
  .bt_R2_require_columns(model_samples, key$dependencies)
  value <- as.numeric(model_samples[, key$total])
  if(!is.null(key$leaves)){
    shares <- .bt_R2_split_values(record$core$split, model_samples)$share
    return(value * rowSums(shares[, key$leaves, drop = FALSE]))
  }
  if(length(.bt_R2_share_units(record)) > 1L){
    share <- .bt_R2_share_values(record, model_samples, terms = key$term)[, 1L]
    value <- value * share
    value[is.na(share)] <- 0
  }
  if(!is.null(key$share)){
    if(is.prior.point(priors[[key$share]])){
      value <- value * key$top
    }else{
      fixed <- model_samples[, key$share]
      value <- value * if(key$part == "fixed") fixed else 1 - fixed
    }
  }
  if(!is.null(key$child)){
    unit <- record$random$records[[key$unit_key]]
    weights <- list(dependencies = .bt_R2_random_children_eta(unit), units = key$index)
    value <- value * .bt_R2_weight_values(model_samples, weights)
  }
  value
}
