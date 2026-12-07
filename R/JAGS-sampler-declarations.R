# Sampler declarations of JAGS_fit() ('sampler_gates', 'sampler_blocks').
#
# A declaration is an observed marker node with a degenerate distribution at
# zero, added to the final model text with data value 0:
#   BayesTools_gate_<k>  ~ dbt_gate(<node>, <active>)
#   BayesTools_block_<k> ~ dbt_block(<node>, <id>)
# The density of a marker is constant in its parents, so the posterior is the
# same with and without markers; the samplers of the BayesTools JAGS module
# (src/samplers/) read them. A gate lets 'BayesTools::GatedSlice' draw a
# switched-off leaf of a publication-bias mixture branch directly from its
# prior; a block lets 'BayesTools::FactorSlice' update the scalar leaves of the
# listed priors jointly. Branches, leaves, node names, and activity tests are
# read from the emitters' declared structure, never from node-name patterns.

.bt_sampler_gate_prefix  <- "BayesTools_gate_"
.bt_sampler_block_prefix <- "BayesTools_block_"
# the marker distributions of the BayesTools JAGS module (src/distributions/DBTSamplerMarker.h)
.bt_sampler_marker_distributions <- c("dbt_gate", "dbt_block")

.bt_sampler_declaration_stop <- function(...){

  stop(structure(
    class = c("BayesTools_sampler_declaration_error", "error", "condition"),
    list(message = paste0(...), call = NULL)
  ))
}

.bt_check_sampler_declaration_arguments <- function(sampler_gates, sampler_blocks){

  if(!is.logical(sampler_gates) || length(sampler_gates) != 1L || is.na(sampler_gates)){
    .bt_sampler_declaration_stop("The 'sampler_gates' argument must be TRUE or FALSE.")
  }
  if(is.null(sampler_blocks) || is.function(sampler_blocks)){
    return(invisible(TRUE))
  }
  if(!.bt_sampler_valid_blocks(sampler_blocks)){
    .bt_sampler_declaration_stop(
      "The 'sampler_blocks' argument must be NULL, a list of character vectors of prior names, ",
      "or a function of the combined prior list that returns such a list or NULL."
    )
  }

  invisible(TRUE)
}

.bt_sampler_valid_blocks <- function(sampler_blocks){

  valid_block <- function(block){
    is.character(block) && length(block) > 0L && !anyNA(block) && all(nzchar(block))
  }
  is.list(sampler_blocks) && !is.prior(sampler_blocks) && length(sampler_blocks) > 0L &&
    all(vapply(sampler_blocks, valid_block, logical(1)))
}

# The blocks of 'sampler_blocks': the list itself, or the value of the function
# called once with the combined prior list (formula priors under their final
# names, with their attributes), validated like a list given directly.
.bt_sampler_resolve_blocks <- function(sampler_blocks, prior_list){

  if(!is.function(sampler_blocks)){
    return(sampler_blocks)
  }
  blocks <- sampler_blocks(prior_list)
  if(!is.null(blocks) && !.bt_sampler_valid_blocks(blocks)){
    .bt_sampler_declaration_stop(
      "The 'sampler_blocks' function returned an invalid value; it must return NULL or a list of ",
      "character vectors of prior names."
    )
  }

  blocks
}

# The sampler declarations of a fit: the model text and data with the marker
# nodes, the record stored as attr(fit, "sampler_declarations"), and whether a
# marker was emitted (the fit then requires the BayesTools JAGS module). With
# both arguments at their defaults the text and data are returned unchanged.
.bt_sampler_declarations <- function(model_text, data, prior_list, add_parameters,
                                     sampler_gates = FALSE, sampler_blocks = NULL){

  .bt_check_sampler_declaration_arguments(sampler_gates, sampler_blocks)
  if(!isTRUE(sampler_gates) && is.null(sampler_blocks)){
    return(list(model = model_text, data = data, declarations = NULL, uses_module = FALSE))
  }
  .bt_sampler_check_reserved_names(model_text, data, prior_list, add_parameters)

  gates <- if(isTRUE(sampler_gates)){
    .bt_sampler_gate_declarations(model_text, prior_list)
  }else{
    list(declared = .bt_sampler_gate_table(), declined = .bt_sampler_declined_table())
  }
  blocks <- .bt_sampler_block_declarations(.bt_sampler_resolve_blocks(sampler_blocks, prior_list), prior_list)

  gate_markers <- if(nrow(gates$declared) > 0L) paste0(.bt_sampler_gate_prefix, seq_len(nrow(gates$declared))) else character()
  block_markers <- if(nrow(blocks$declared) > 0L) paste0(.bt_sampler_block_prefix, seq_len(nrow(blocks$declared))) else character()
  gates$declared$marker <- gate_markers
  blocks$declared$marker <- block_markers

  marker_lines <- c(
    paste0(gate_markers, " ~ dbt_gate(", gates$declared$node, ", ", gates$declared$active, ")", recycle0 = TRUE),
    paste0(block_markers, " ~ dbt_block(", blocks$declared$node, ", ", blocks$declared$block, ")", recycle0 = TRUE)
  )
  markers <- c(gate_markers, block_markers)
  if(length(markers) > 0L){
    model_text <- .bt_sampler_insert_markers(model_text, marker_lines)
    if(is.null(data)){
      data <- list()
    }
    data <- c(data, stats::setNames(as.list(rep(0, length(markers))), markers))
  }

  list(
    model = model_text,
    data = data,
    declarations = list(
      gates = gates$declared[, c("marker", "node", "active", "prior", "branch")],
      blocks = blocks$declared[, c("marker", "node", "block", "prior")],
      declined = rbind(gates$declined, blocks$declined)
    ),
    uses_module = length(markers) > 0L
  )
}

.bt_sampler_gate_table <- function(){

  data.frame(node = character(), active = character(), prior = character(),
             branch = integer(), stringsAsFactors = FALSE)
}

# Declined declarations: a gate row names its prior and branch, a block row its
# block (position in 'sampler_blocks') and its priors; 'nodes' lists the leaves.
.bt_sampler_declined_table <- function(){

  data.frame(kind = character(), prior = character(), branch = integer(), block = integer(),
             nodes = character(), reason = character(), stringsAsFactors = FALSE)
}

# Marker node names are reserved: no data, prior, monitored parameter, or node
# of the model may use them. The error also carries the class of the
# generated-node check (.bt_generated_node_name_stop()).
.bt_sampler_check_reserved_names <- function(model_text, data, prior_list, add_parameters){

  prefixes <- c(.bt_sampler_gate_prefix, .bt_sampler_block_prefix)
  sources <- list(
    data           = names(data),
    prior_list     = names(prior_list),
    add_parameters = add_parameters,
    syntax         = .bt_sampler_tokens(model_text)
  )
  names <- unique(unlist(sources, use.names = FALSE))
  reserved <- names[vapply(names, function(name) any(startsWith(name, prefixes)), logical(1))]
  if(length(reserved) > 0L){
    .bt_sampler_name_stop(
      paste0("The model uses reserved BayesTools sampler node name '", reserved[1L], "'."),
      reserved[1L], sources, owner = "the sampler declarations"
    )
  }

  invisible(TRUE)
}

# A sampler node name that a name of the model also uses stops with the
# sampler declaration error and the class and fields of the generated-node
# check (.bt_generated_node_name_stop()): the 'name', its source (the first
# of the named 'sources', each the names of the model from one source, that
# has it), and the 'owner' of the sampler node. A name that no source has
# stops with the sampler declaration error alone.
.bt_sampler_name_stop <- function(message, name, sources, owner){

  found <- names(sources)[vapply(sources, function(names) name %in% names, logical(1))]
  if(length(found) == 0L){
    .bt_sampler_declaration_stop(message)
  }
  .bt_generated_node_name_stop(message, name = name, source = found[[1L]], owner = owner,
                               class = "BayesTools_sampler_declaration_error")
}

# The JAGS identifiers of a syntax, comments excluded.
.bt_sampler_tokens <- function(syntax){

  syntax <- .JAGS_mask_comments(paste(syntax, collapse = "\n"))
  unlist(regmatches(
    syntax,
    gregexpr("(?<![A-Za-z0-9_.])[A-Za-z][A-Za-z0-9_.]*", syntax, perl = TRUE)
  ), use.names = FALSE)
}

.bt_sampler_lines <- function(syntax){

  lines <- trimws(unlist(strsplit(paste(syntax, collapse = "\n"), "\n", fixed = TRUE), use.names = FALSE))
  lines[nzchar(lines)]
}

# Inserts the marker statements before the closing brace of the model block,
# the last block of the syntax.
.bt_sampler_insert_markers <- function(model_text, marker_lines){

  closing <- max(gregexpr("}", .JAGS_mask_comments(model_text), fixed = TRUE)[[1L]])
  if(closing < 1L){
    stop("The JAGS model syntax has no closing brace.", call. = FALSE)
  }

  paste0(
    substr(model_text, 1L, closing - 1L),
    paste0("  ", marker_lines, "\n", collapse = ""),
    substr(model_text, closing, nchar(model_text))
  )
}


# Gates ---------------------------------------------------------------------------

# Whether a prior gives a sampled continuous node (the samplers take scalar
# continuous nodes only; a point prior gives a deterministic node).
.bt_sampler_continuous_prior <- function(prior){

  !is.prior.point(prior) && !is.prior.discrete(prior)
}

# The stochastic leaves of one weight-function component as its emitter writes
# them (.bt_dnode_omega_component_syntax()): the binary cumulative ratio, the
# cumulative Gamma auxiliaries, or the free independent weights when their prior
# is continuous.
.bt_sampler_weightfunction_leaves <- function(prior, component_id, global_cuts){

  node_names <- .weightfunction_component_node_names(
    prior = prior, component_id = component_id,
    global_cuts = global_cuts, force_one_sided = TRUE
  )
  J <- node_names$n_bins
  type <- prior$weights$type
  if(identical(type, "cumulative")){
    if(J == 2L){
      return(node_names$omega_ratio)
    }
    return(paste0(node_names$eta, "[", seq_len(J), "]"))
  }
  if(identical(type, "independent") && J > 1L && .bt_sampler_continuous_prior(prior$weights$prior)){
    name <- if(identical(prior$weights$scale, "log_omega")) node_names$log_omega else node_names$omega_local
    return(paste0(name, "[", 2:J, "]"))
  }

  character()
}

# The branches of a publication-bias mixture with gate candidates. Each branch
# lists its stochastic leaves, every node name it emits before the composition
# (leaves and deterministic intermediates), its own emitted statements, and the
# activity test the composition multiplies it by; 'composition' holds the
# composition statements of the mixture.
.bt_sampler_bias_branches <- function(prior, parameter){

  branch_info <- lapply(.selection_normalize_priors(prior), .selection_branch_info)
  has_selection <- vapply(branch_info, function(x) !is.null(x$selection), logical(1))
  has_phacking <- vapply(branch_info, function(x) !is.null(x$phacking), logical(1))
  branches <- lapply(seq_along(branch_info), function(k){
    list(branch = k, leaves = character(), names = character(), own = character(), active = NULL)
  })
  composition <- character()
  nested <- NULL

  if(any(has_selection) || any(has_phacking)){
    omega_spec <- .bt_dnode_omega_spec(prior)
    nested <- omega_spec$nested
    nested_branches <- if(!is.null(nested)) c(nested$coarse, nested$fine) else integer()
    phacking_spec <- .bt_dnode_phacking_spec(omega_spec$branches)
    composition <- c(
      .bt_dnode_phacking_emit_vector_rule(phacking_spec),
      .bt_dnode_omega_emit_composition(omega_spec),
      .bt_dnode_phacking_emit_composition(phacking_spec)
    )
    for(k in seq_along(branch_info)){
      branch <- branches[[k]]
      branch$active <- phacking_spec$indicator_terms[k]
      branch$own <- c(
        .bt_dnode_omega_emit_branch(omega_spec, k),
        .bt_dnode_phacking_emit_branch(phacking_spec, k)
      )
      selection <- branch_info[[k]]$selection
      if(!is.null(selection)){
        node_names <- .weightfunction_component_node_names(
          prior = selection, component_id = k,
          global_cuts = omega_spec$global_cuts, force_one_sided = TRUE
        )
        branch$names <- c(branch$names, unlist(node_names[c(
          "omega_local", "omega_target", "log_omega", "omega_ratio", "eta", "std_eta"
        )], use.names = FALSE))
        if(!k %in% nested_branches){
          branch$leaves <- c(branch$leaves, .bt_sampler_weightfunction_leaves(selection, k, omega_spec$global_cuts))
        }
      }
      phacking <- branch_info[[k]]$phacking
      if(!is.null(phacking)){
        branch$names <- c(branch$names, vapply(
          c("alpha", "phack_kind", "pi_null", "beta_null", "phack_z_source", "phack_z_dest"),
          .selection_phacking_node_name, character(1),
          component_id = k, names = phacking_spec$names
        ))
        if(.bt_sampler_continuous_prior(phacking$alpha)){
          branch$leaves <- c(branch$leaves, .selection_phacking_node_name("alpha", k, phacking_spec$names))
        }
      }
      branches[[k]] <- branch
    }
  }

  for(term in c("PET", "PEESE")){
    node <- .bt_dnode_prior_mixture_bias_term(parameter, prior, term)
    if(is.null(node)){
      next
    }
    k <- node$spec$branch
    branch <- branches[[k]]
    branch$active <- paste0("equals(", node$spec$indicator, ", ", k, ")")
    branch$own <- c(branch$own, .JAGS_prior.bias_term_source(prior, term))
    branch$names <- c(branch$names, node$spec$source)
    if(.bt_sampler_continuous_prior(prior[[k]])){
      branch$leaves <- c(branch$leaves, node$spec$source)
    }
    composition <- c(composition, .bt_deterministic_node_emit(node))
    branches[[k]] <- branch
  }

  shared <- NULL
  if(!is.null(nested)){
    activity <- .bt_nested_weights_activity(nested)
    names <- unique(c(nested$nodes,
      unlist(lapply(branches[nested_branches], `[[`, "names"), use.names = FALSE)))
    shared <- list(
      list(branch = NA_integer_, leaves = unname(nested$nodes[c("a", "v")]), names = names,
           active = paste(activity, collapse = " + "), nested = TRUE),
      list(branch = nested$fine, leaves = unname(nested$nodes[["u"]]), names = names,
           active = activity[["fine"]], nested = TRUE)
    )
  }
  list(branches = branches, shared = shared, composition = .bt_sampler_lines(composition))
}

# Whether every composition statement that names a node of the branch uses it
# only in a term '<node> * <active>' or '<node>[i] * <active>'.
.bt_sampler_composition_gated <- function(line, names, active){

  parts <- strsplit(line, " <- ", fixed = TRUE)[[1L]]
  if(length(parts) != 2L || any(.bt_sampler_tokens(parts[1L]) %in% names)){
    return(FALSE)
  }
  for(term in strsplit(parts[2L], " + ", fixed = TRUE)[[1L]]){
    if(!any(.bt_sampler_tokens(term) %in% names)){
      next
    }
    factors <- strsplit(term, " * ", fixed = TRUE)[[1L]]
    operand <- sub("\\[[^]]*\\]$", "", factors[1L])
    if(length(factors) != 2L || !operand %in% names || !identical(factors[2L], active)){
      return(FALSE)
    }
  }

  TRUE
}

# Gate declarations for the stochastic leaves of every branch of each
# publication-bias mixture (with more than one branch) in the prior list. A
# branch is gated only when its nodes occur in the final model text only in its
# own statements and, multiplied by its activity test, in the composition
# statements (condition G); otherwise its gates are declined with the reason.
.bt_sampler_gate_declarations <- function(model_text, prior_list){

  declared <- .bt_sampler_gate_table()
  declined <- .bt_sampler_declined_table()
  decline <- function(name, branch, reason){
    declined[nrow(declined) + 1L, ] <<- list(
      "gate", name, as.integer(branch$branch), NA_integer_, paste(branch$leaves, collapse = ", "), reason
    )
  }

  for(name in names(prior_list)){
    prior <- prior_list[[name]]
    if(!inherits(prior, "prior.bias_mixture") || length(prior) < 2L){
      next
    }
    structure <- .bt_sampler_bias_branches(prior, name)
    candidates <- c(Filter(function(branch) length(branch$leaves) > 0L, structure$branches), structure$shared)
    if(length(candidates) == 0L){
      next
    }

    # the mixture's statements as JAGS_add_priors() emits them, once in the text
    piece <- .JAGS_add_priors.fun(prior_list[name])
    occurrences <- gregexpr(piece, model_text, fixed = TRUE)[[1L]]
    if(length(occurrences) != 1L || occurrences[1L] < 1L){
      for(branch in candidates){
        decline(name, branch, "the emitted statements of the mixture were not found once in the model syntax")
      }
      next
    }
    remainder <- paste0(
      substr(model_text, 1L, occurrences[1L] - 1L), " ",
      substr(model_text, occurrences[1L] + nchar(piece), nchar(model_text))
    )
    remainder_tokens <- unique(.bt_sampler_tokens(remainder))
    piece_lines <- .bt_sampler_lines(piece)

    for(branch in candidates){
      outside <- intersect(branch$names, remainder_tokens)
      if(length(outside) > 0L){
        decline(name, branch, paste0("node '", outside[1L], "' occurs outside the statements of the mixture"))
        next
      }
      # A bound nested pair emits its private chart in the verified compiler
      # piece. Its two projected branches go through their respective masks.
      # The shared leaves have no route through any other branch in that piece.
      if(!isTRUE(branch$nested)){
        own <- .bt_sampler_lines(branch$own)
        gated <- TRUE
        for(line in piece_lines){
          if(!any(.bt_sampler_tokens(line) %in% branch$names) || line %in% own){
            next
          }
          if(!(line %in% structure$composition &&
               .bt_sampler_composition_gated(line, branch$names, branch$active))){
            gated <- FALSE
            decline(name, branch, paste0("statement '", line, "' uses the branch outside its gated composition term"))
            break
          }
        }
        if(!gated){
          next
        }
      }
      for(leaf in branch$leaves){
        declared[nrow(declared) + 1L, ] <- list(leaf, branch$active, name, as.integer(branch$branch))
      }
    }
  }

  list(declared = declared, declined = declined)
}

# Direct copies of a branch leaf can become the name JAGS reports for its
# sampler. These identities follow the same local and global bin mapping used
# to emit the weights. Transformed weights never identify their source node.
.bt_sampler_weight_aliases <- function(node, spec, branch){

  prior <- spec$branches[[branch]]$selection
  if(is.null(prior)){
    return(node)
  }
  names <- .weightfunction_component_node_names(
    prior, component_id = branch, global_cuts = spec$global_cuts, force_one_sided = TRUE
  )
  local <- paste0(names$omega_local, "[", seq_len(names$n_bins), "]")
  index <- if(prior$weights$type == "cumulative" && names$n_bins == 2L && node == names$omega_ratio){
    2L
  }else if(prior$weights$type == "independent" && identical(prior$weights$scale, "omega")){
    match(node, local)
  }else{
    NA_integer_
  }
  if(is.na(index)){
    return(node)
  }

  bin <- which(spec$global_index[[branch]] == index)
  unique(c(node, local[[index]], paste0(names$omega_target, "[", bin, "]", recycle0 = TRUE)))
}

.bt_sampler_gate_claims <- function(gates, prior_list, samplers){

  is_bias_branch <- gates$prior == "bias" & !is.na(gates$branch)
  omega_spec <- if(any(is_bias_branch)) .bt_dnode_omega_spec(prior_list[["bias"]])
  assignment <- vapply(seq_len(nrow(gates)), function(i){
    aliases <- gates$node[[i]]
    if(is_bias_branch[[i]]){
      aliases <- .bt_sampler_weight_aliases(aliases, omega_spec, gates$branch[[i]])
    }
    matches <- which(samplers$Node %in% aliases)
    if(length(matches) == 1L) matches else NA_integer_
  }, integer(1))
  sampler <- samplers$Sampler[assignment]

  data.frame(
    marker = gates$marker, node = gates$node, reported_node = samplers$Node[assignment],
    sampler = sampler, assignment = samplers$Index.No[assignment],
    status = ifelse(is.na(assignment), "unresolved", ifelse(sampler == "BayesTools::GatedSlice", "claimed", "other")),
    stringsAsFactors = FALSE
  )
}


# Blocks --------------------------------------------------------------------------

#' Resolve prior sources for JAGS sampler declarations
#'
#' @param prior_list Named list of priors with formula priors already bound.
#'   A `sampler_blocks` callback in [JAGS_fit()] receives this list.
#' @param priors Character vector of names in `prior_list`, in the desired
#'   order. Defaults to all priors.
#' @param kind Type of sampler declaration. Currently `"block"`.
#' @return A data frame with columns `prior`, `node`, `status` and `reason`.
#'   A status of `"eligible"` identifies an emitted scalar stochastic node
#'   of a supported prior. A status of `"empty"` identifies a supported prior
#'   with no such nodes, and `"declined"` identifies a prior that cannot
#'   join a block. In those two cases `node` is missing and `reason` explains
#'   the status. A `"declined"` row with a `node` identifies a node of a
#'   supported prior that the factor slice sampler cannot serve; it keeps its
#'   sampler. A bound R-squared term resolves to the Gamma allocation
#'   coordinates of its units and its direction coordinates, and an R-squared
#'   budget to its stochastic total node.
#' @details Sources are resolved before model compilation using the same
#'   rules as `sampler_blocks`. A source name is the emitted node name. The
#'   compiled graph determines the actual sampler and its reported node name.
#'   [parameter_coordinates()] describes retained backend coordinates and
#'   [parameter_catalog()] gives their scientific quantities and selectors
#'   after fitting. For example, a fitted R-squared coefficient can have
#'   retained draws although its emitted value is derived.
#' @export
JAGS_sampler_sources <- function(prior_list, priors = names(prior_list), kind = "block"){

  if(!identical(kind, "block")){
    .bt_sampler_declaration_stop("The 'kind' argument must be 'block'.")
  }
  if(!is.list(prior_list) || is.prior(prior_list) ||
     (length(prior_list) > 0L && (is.null(names(prior_list)) ||
      anyNA(names(prior_list)) || any(!nzchar(names(prior_list))) ||
      anyDuplicated(names(prior_list)) || !all(vapply(prior_list, is.prior, logical(1)))))){
    .bt_sampler_declaration_stop("The 'prior_list' argument must be a named list of priors with unique names.")
  }
  if(is.null(priors) && length(prior_list) == 0L){
    priors <- character()
  }
  if(!is.character(priors) || anyNA(priors) || anyDuplicated(priors) ||
     any(!priors %in% names(prior_list))){
    .bt_sampler_declaration_stop("The 'priors' argument must contain distinct names in 'prior_list'.")
  }

  if(length(priors) == 0L){
    return(data.frame(prior = character(), node = character(), status = character(), reason = character(),
                      stringsAsFactors = FALSE))
  }
  rows <- lapply(unname(priors), function(name){
    expansion <- .bt_sampler_block_leaves(prior_list[[name]], name)
    if(!is.null(expansion$reason)){
      return(data.frame(prior = name, node = NA_character_, status = "declined", reason = expansion$reason,
                        stringsAsFactors = FALSE))
    }
    # nodes of a supported prior that the factor slice kernel cannot serve
    declined <- expansion$declined
    declined <- if(NROW(declined) > 0L){
      data.frame(prior = name, node = declined$node, status = "declined", reason = declined$reason,
                 stringsAsFactors = FALSE)
    }
    if(length(expansion$leaves) == 0L && is.null(declined)){
      return(data.frame(prior = name, node = NA_character_, status = "empty",
                        reason = "it has no supported scalar stochastic nodes", stringsAsFactors = FALSE))
    }
    rbind(data.frame(prior = rep(name, length(expansion$leaves)), node = expansion$leaves,
                     status = rep("eligible", length(expansion$leaves)),
                     reason = rep(NA_character_, length(expansion$leaves)), stringsAsFactors = FALSE),
          declined)
  })
  do.call(rbind, rows)
}

#' Resolve the emitted sources of a JAGS mixture
#'
#' @param prior_list Named list of priors with formula priors already bound.
#' @param name Name of an ordinary mixture or a publication-bias mixture of
#'   at least two branches in `prior_list`.
#' @return A list with the emitted `gate` node name, the branch
#'   `probabilities`, `branches` in the order indexed by the gate, and
#'   `nested_weights`, which is true when the emitted bias mixture shares
#'   nested weight coordinates.
#'   Each branch contains its `prior`, `family`, `source`, `coordinates`,
#'   `stochastic`, `location`, and `omega`.
#' @details For ordinary mixtures the family identifies a `"point"`,
#'   `"scalar"`, `"vector"`, `"scalar_array"` (separately sampled factor
#'   coefficients), `"derived"` (such as a bound R-squared coefficient),
#'   or `"unsupported"` source. For publication-bias mixtures
#'   it identifies `"none"`, `"selection"`, `"PET"`, `"PEESE"`, `"phack"`,
#'   or `"combined"`. The `source` and ordered `coordinates` refer to the
#'   emitted component before applying the mixture gate. The source name is
#'   missing for bias branches without a raw slope. The `stochastic` field
#'   is true when the source is emitted as a single stochastic node, false
#'   for constant, aggregate and derived sources, and missing for unsupported
#'   sources.
#'   A literal point value appears in `location`; a prior expression has
#'   no literal location. For selection branches, `omega` gives the exact
#'   physical weight references in the order of the global bins from
#'   [selection_backend_spec()]. Other branches have no weight references.
#' @export
JAGS_mixture_sources <- function(prior_list, name){

  if(!is.list(prior_list) || !is.character(name) || length(name) != 1L ||
     is.na(name) || !name %in% names(prior_list)){
    .bt_sampler_declaration_stop("'name' must identify a prior in 'prior_list'.")
  }
  prior <- prior_list[[name]]
  if(!is.prior.mixture(prior) || is.prior.spike_and_slab(prior)){
    .bt_sampler_declaration_stop("Prior '", name, "' must be an ordinary or publication-bias mixture.")
  }
  is_bias <- inherits(prior, "prior.bias_mixture")
  if(is_bias && length(prior) < 2L){
    .bt_sampler_declaration_stop("Publication-bias mixture '", name, "' must have at least two branches.")
  }
  if(is_bias && name != "bias"){
    .bt_sampler_declaration_stop("A publication-bias mixture must be named 'bias' in the prior list.")
  }

  omega_spec <- if(is_bias) .bt_dnode_omega_spec(prior)
  # The selection backend takes the branch objects' current weights. The
  # direct categorical emitter for ordinary and non-selection bias mixtures
  # uses the weights stored on the mixture object.
  uses_selection_backend <- is_bias && any(vapply(omega_spec$branches, function(branch){
    !is.null(branch$selection) || !is.null(branch$phacking)
  }, logical(1)))
  weights <- if(uses_selection_backend){
    .selection_backend_prior_weights(.selection_normalize_priors(prior))
  }else{
    attr(prior, "prior_weights", exact = TRUE)
  }
  weights <- unname(weights)
  weights <- weights / max(weights)
  probabilities <- weights / sum(weights)
  if(is_bias){
    branches <- lapply(seq_along(prior), function(k){
      component <- prior[[k]]
      info <- omega_spec$branches[[k]]
      family <- if(info$type == "weightfunction") "selection" else info$type
      source <- NA_character_
      coordinates <- character()
      stochastic <- FALSE
      location <- NULL
      omega <- character()
      if(!is.null(info$selection)){
        names <- .weightfunction_component_node_names(
          info$selection, component_id = k, global_cuts = omega_spec$global_cuts, force_one_sided = TRUE
        )
        omega <- paste0(names$omega_target, "[", seq_len(omega_spec$n_bins), "]")
      }
      if(family %in% c("PET", "PEESE")){
        bias_term <- .bt_dnode_prior_mixture_bias_term(name, prior, family)
        if(!identical(unname(bias_term$spec$branch), k)){
          .bt_sampler_declaration_stop("Only one ", family, " style publication bias adjustment is allowed.")
        }
        source <- bias_term$spec$source
        coordinates <- source
        stochastic <- !is.prior.point(component)
        if(!stochastic && !.is_prior_expression(component)){
          location <- component$parameters[["location"]]
        }
      }
      list(prior = component, family = family, source = source, coordinates = coordinates,
           stochastic = stochastic, location = location, omega = omega)
    })
    # The bias emitter uses one fixed categorical node for all bias families.
    return(list(gate = "bias_indicator", probabilities = probabilities, branches = branches,
                nested_weights = !is.null(omega_spec$nested)))
  }

  spec <- .bt_dnode_prior_mixture(name, prior)$spec
  branches <- lapply(seq_along(prior), function(k){
    component <- spec$components[[k]]
    branch_prior <- prior[[k]]
    family <- .bt_sampler_mixture_family(branch_prior)
    stochastic <- if(family == "unsupported") NA else
      family %in% c("scalar", "vector") ||
      (family == "scalar_array" && length(component$coordinates) == 1L)
    list(prior = branch_prior, family = family, source = component$name,
         coordinates = component$coordinates, stochastic = stochastic,
         location = component$location, omega = character())
  })
  list(gate = spec$indicator, probabilities = probabilities, branches = branches,
       nested_weights = FALSE)
}

.bt_sampler_mixture_family <- function(prior){

  if(is.prior.R2(prior)){
    return(if(isTRUE(prior$bound)) "derived" else "unsupported")
  }
  if(is.prior.ordered(prior) || is.prior.spike_and_slab(prior)) return("derived")
  if(is.prior.point(prior)) return("point")
  if(is.prior.factor(prior) && (is.prior.treatment(prior) || is.prior.independent(prior))){
    return("scalar_array")
  }
  if(is.prior.vector(prior) && identical(prior$distribution, "mnormal")) return("vector")
  if(is.prior.simple(prior) && !is.prior.factor(prior) && !is.prior.vector(prior)) return("scalar")
  "unsupported"
}


# R-squared budgets in a block (measurement prototype). The coefficients, the
# shares and the realized total of a budget are deterministic; the sampled
# coordinates behind them join a block instead. Naming a budget contributes
# its stochastic total node: the Beta total ('<total>_variable' of a gated or
# spiked budget, its slab under a spike-and-slab total, or the plain Beta
# total of an ungated budget) or, under the linked convention, the Gamma
# coordinate 'prior_par_H_<total>'. Naming a bound term contributes the Gamma
# allocation coordinates of its units and its direction coordinates. The
# gates, the budget indicator, the spike inclusion rate and the shared-rate
# uniform stay with their samplers.
#
# What the factor slice kernel requires of a member: a scalar, continuous,
# full-rank stochastic node whose support does not depend on its parents,
# with lower < upper, and a current value strictly inside it; it slices on
# u = log(x - lower) (one finite bound) or on the log-odds of the interval
# (two), so a value on a bound (an exact zero of a Gamma or Beta coordinate)
# stops the fit, and only the doubles strictly inside the support can be
# proposed. Every coordinate family qualifies: Gamma coordinates dgamma(shape,
# 1) on (0, Inf) (gate-dependent shapes under fixed_total keep the support),
# normal and Laplace directions on the real line, Beta totals on (0, 1) (gate-
# dependent shapes under the conditioning convention keep the support). Their
# children (deterministic coefficients, shares and totals) reach the
# likelihood, which the block evaluates as a whole. A Gamma or Beta
# coordinate whose law puts more than double-precision mass below the
# smallest positive double is declined: initial values and the stock samplers
# reach an exact zero there, which the kernel cannot hold, and the kernel's
# draws would truncate that mass.
.bt_sampler_lower_tail_limit <- 2^-1074

.bt_sampler_lower_tail_held <- function(log_mass){
  all(log_mass <= log(.Machine$double.eps))
}

.bt_sampler_gamma_held <- function(shape){
  .bt_sampler_lower_tail_held(stats::pgamma(.bt_sampler_lower_tail_limit, shape = shape, log.p = TRUE))
}

.bt_sampler_beta_held <- function(a, b){
  .bt_sampler_lower_tail_held(stats::pbeta(.bt_sampler_lower_tail_limit, a, b, log.p = TRUE))
}

.bt_sampler_gamma_reason <- function(shape){
  paste0("its Gamma law (smallest shape ", format(signif(min(shape), 4)), ") puts more than double-precision ",
         "mass below the smallest positive double, which the factor slice sampler's log scale cannot hold")
}

# The leaves and coordinate-level declines of a block member: 'declined' is a
# data frame of nodes the kernel cannot serve, with their reasons.
.bt_sampler_leaves <- function(leaves, declined = NULL){

  if(is.null(declined)){
    declined <- data.frame(node = character(), reason = character(), stringsAsFactors = FALSE)
  }
  list(leaves = leaves, reason = NULL, declined = declined)
}

# The Gamma allocation coordinates of the units of a bound term and the
# smallest shape each can take: those of the core of a gated or spiked budget
# (rescaled per configuration under fixed_total), else those of the Dirichlet
# allocation of the budget (none for a budget of one unit).
.bt_sampler_R2_term_allocation <- function(prior){

  core <- prior$core
  if(!is.null(core)){
    alpha <- core$unit_alpha
    shape <- alpha
    if(identical(core$concentration, "fixed_total") && !.bt_R2_removes(core)){
      shape <- pmin(alpha, alpha * core$fixed_total / sum(alpha))
    }
    nodes <- .bt_R2_core_nodes(core)$eta
    return(list(nodes = nodes[prior$units], shape = shape[prior$units]))
  }
  if(prior$n_units > 1L){
    return(list(nodes = .bt_R2_allocation_eta_coordinates(prior)[prior$units], shape = prior$shapes$alpha[prior$units]))
  }
  list(nodes = character(), shape = numeric())
}

.bt_sampler_R2_term_leaves <- function(prior, name){

  allocation <- .bt_sampler_R2_term_allocation(prior)
  held <- vapply(allocation$shape, .bt_sampler_gamma_held, logical(1))
  declined <- data.frame(node = allocation$nodes[!held],
                         reason = vapply(allocation$shape[!held], .bt_sampler_gamma_reason, character(1)),
                         stringsAsFactors = FALSE)
  .bt_sampler_leaves(c(allocation$nodes[held], .bt_R2_direction_coordinates(prior, name)), declined)
}

# The stochastic total node of the core of a gated or spiked budget: the
# Gamma coordinate H of the linked convention, else the Beta total (its first
# shape per configuration under the conditioning convention).
.bt_sampler_R2_core_total_leaves <- function(core){

  nodes <- .bt_R2_core_nodes(core)
  if(!is.null(nodes$H)){
    if(!.bt_sampler_gamma_held(core$b)){
      return(.bt_sampler_leaves(character(), data.frame(node = nodes$H, reason = .bt_sampler_gamma_reason(core$b),
                                                        stringsAsFactors = FALSE)))
    }
    return(.bt_sampler_leaves(nodes$H))
  }
  a <- core$a
  b <- core$b
  if(identical(core$convention, "conditioning") && !identical(core$concentration, "fixed_total")){
    term_alpha <- vapply(core$terms, function(term) sum(core$unit_alpha[core$unit_term == term]), numeric(1))
    ungated <- setdiff(core$terms, core$gates$gated)
    A_min <- if(length(ungated) > 0L) sum(term_alpha[ungated]) else min(term_alpha[core$gates$gated])
    a <- c(a, core$a - (core$A_reference - A_min))
    b <- c(b, core$b + (core$A_reference - A_min))
  }
  if(!.bt_sampler_beta_held(a, b)){
    return(.bt_sampler_leaves(character(), data.frame(
      node = nodes$variable, stringsAsFactors = FALSE,
      reason = paste0("its Beta law (smallest first shape ", format(signif(min(a), 4)), ") puts more than ",
                      "double-precision mass below the smallest positive double, which the factor slice ",
                      "sampler's log scale cannot hold"))))
  }
  .bt_sampler_leaves(nodes$variable)
}

# The scalar stochastic leaves of a prior that may join a factor slice block,
# or the reason it may not. The class guards come first, because a prior keeps
# its class when it also carries random-effect metadata.
.bt_sampler_block_leaves <- function(prior, name){

  reason <- function(text) list(leaves = NULL, reason = text)
  if(is.prior.spike_and_slab(prior)) return(reason("it is a spike-and-slab prior"))
  if(is.prior.mixture(prior))        return(reason("it is a mixture prior"))
  if(is.prior.ordered(prior))        return(reason("it is an ordered prior"))
  if(is.prior.R2(prior)){
    if(!isTRUE(prior$bound)){
      return(reason("its R-squared term has not been bound to the formula"))
    }
    return(.bt_sampler_R2_term_leaves(prior, name))
  }
  if(is.prior.R2_budget(prior)){
    if(.bt_R2_core_empty(prior)){
      return(reason(.bt_R2_core_empty_reason(prior)))
    }
    return(.bt_sampler_R2_core_total_leaves(prior))
  }
  # the Beta total of an ungated budget is an ordinary Beta prior
  if(identical(attr(prior, "R2_budget", exact = TRUE)$role, "total") && !is.prior.point(prior) &&
     identical(prior[["distribution"]], "beta") &&
     !.bt_sampler_beta_held(prior$parameters[["alpha"]], prior$parameters[["beta"]])){
    return(.bt_sampler_leaves(character(), data.frame(
      node = name, stringsAsFactors = FALSE,
      reason = paste0("its Beta law (first shape ", format(signif(prior$parameters[["alpha"]], 4)), ") puts more ",
                      "than double-precision mass below the smallest positive double, which the factor slice ",
                      "sampler's log scale cannot hold"))))
  }
  if(is.prior.point(prior))          return(reason("it is a point prior"))
  if(is.prior.discrete(prior))       return(reason("it is a discrete prior"))
  if(!is.null(attr(prior, "random_allocation_inclusion", exact = TRUE))){
    return(reason("it is an inclusion prior"))
  }

  # plain allocation primitives of random-effect variance allocation
  if(isTRUE(attr(prior, "random_allocation_sd", exact = TRUE)) &&
     is.prior.simple(prior) && !is.prior.factor(prior) && !is.prior.vector(prior)){
    return(list(leaves = name, reason = NULL))
  }
  if(!is.null(attr(prior, "random_allocation", exact = TRUE)) &&
     !isTRUE(attr(prior, "random_allocation_sd", exact = TRUE)) &&
     is.prior.vector(prior) && identical(prior[["distribution"]], "dirichlet")){
    return(list(
      leaves = paste0(.JAGS_prior_dirichlet_eta_name(name), "[", seq_len(prior$parameters[["K"]]), "]"),
      reason = NULL
    ))
  }
  # a direct random-effect SD or a scalar structured correlation with a simple
  # continuous prior is a leaf under its own name (without a summary and
  # without allocation metadata nothing else carries random-effect metadata)
  if(.bt_is_random_effect_prior(prior)){
    metadata <- .bt_random_effect_metadata(prior)
    if(is.prior.simple(prior) && !is.prior.factor(prior) && !is.prior.vector(prior) &&
       identical(metadata$summary, "") && !metadata$allocation){
      return(list(leaves = name, reason = NULL))
    }
    return(reason(paste0(
      "it is a random-effect prior other than a simple continuous scalar prior, ",
      "a plain allocation SD or Dirichlet allocation weights"
    )))
  }
  if(is.prior.vector(prior)) return(reason("it is a vector prior"))

  if(is.prior.factor(prior) && (is.prior.treatment(prior) || is.prior.independent(prior))){
    return(list(leaves = paste0(name, "[", seq_len(.get_prior_factor_levels(prior)), "]"), reason = NULL))
  }
  if(is.prior.weightfunction(prior)){
    spec <- .bt_dnode_omega_spec(prior)
    return(list(leaves = .bt_sampler_weightfunction_leaves(prior, NULL, spec$global_cuts), reason = NULL))
  }
  if(is.prior.PET(prior))   return(list(leaves = "PET", reason = NULL))
  if(is.prior.PEESE(prior)) return(list(leaves = "PEESE", reason = NULL))
  if(is.prior.simple(prior) && !is.prior.factor(prior)){
    return(list(leaves = name, reason = NULL))
  }
  # an improper prior is one scalar node; the factor slice evaluates its kernel
  if(is.prior.improper(prior)){
    return(list(leaves = name, reason = NULL))
  }

  reason("its prior type is not supported in a block")
}

# Block declarations: block k lists prior names of the combined prior list,
# each expanded to its scalar stochastic leaves. A block of fewer than two
# leaves is not declared but recorded as declined (a caller cannot count the
# leaves of its priors); guarded priors, unknown names and a prior in two
# blocks are errors.
.bt_sampler_block_declarations <- function(sampler_blocks, prior_list){

  blocks <- data.frame(node = character(), block = integer(), prior = character(), stringsAsFactors = FALSE)
  declined <- .bt_sampler_declined_table()
  if(is.null(sampler_blocks)){
    return(list(declared = blocks, declined = declined))
  }

  listed <- unlist(sampler_blocks, use.names = FALSE)
  if(anyDuplicated(listed)){
    .bt_sampler_declaration_stop(
      "Prior '", listed[duplicated(listed)][1L], "' appears more than once in 'sampler_blocks'; a prior may be in one block only."
    )
  }
  missing <- setdiff(listed, names(prior_list))
  if(length(missing) > 0L){
    .bt_sampler_declaration_stop(
      "Prior '", missing[1L], "' in 'sampler_blocks' is not in the combined prior list of the model."
    )
  }
  sources <- JAGS_sampler_sources(prior_list, listed, kind = "block")
  for(k in seq_along(sampler_blocks)){
    members <- sources[sources$prior %in% sampler_blocks[[k]], , drop = FALSE]
    first_declined <- match(TRUE, members$status == "declined" & is.na(members$node))
    if(!is.na(first_declined)){
      .bt_sampler_declaration_stop(
        "Prior '", members$prior[first_declined], "' cannot join a block of 'sampler_blocks': ",
        members$reason[first_declined], "."
      )
    }
    # nodes that the kernel cannot serve keep their samplers and are recorded
    for(i in which(members$status == "declined")){
      declined[nrow(declined) + 1L, ] <- list(
        "block", members$prior[[i]], NA_integer_, as.integer(k), members$node[[i]], members$reason[[i]]
      )
    }
    members <- members[members$status == "eligible", , drop = FALSE]
    leaves <- members$node
    if(length(leaves) < 2L){
      declined[nrow(declined) + 1L, ] <- list(
        "block", paste(sampler_blocks[[k]], collapse = ", "), NA_integer_, as.integer(k),
        paste(leaves, collapse = ", "), "the block expands to fewer than two sampled nodes"
      )
      next
    }
    block <- data.frame(node = leaves, block = rep(k, length(leaves)), prior = members$prior, stringsAsFactors = FALSE)
    blocks <- rbind(blocks, block)
  }
  blocks$block <- as.integer(blocks$block)

  list(declared = blocks, declined = declined)
}
