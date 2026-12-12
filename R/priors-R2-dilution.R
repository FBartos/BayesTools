# Design-based dilution of the inclusion gates of an R-squared budget.
#
# With a table and 'dilution' = omega > 0 the raw gates G (in gates$gated
# order) keep their undiluted law q0 (independent probabilities or the
# beta-binomial law of a shared Beta rate, with the nonempty truncation of a
# spiked budget whose terms are all gated) under the spike B = 0, and follow
# the tilted law under the slab B = 1 (B = 1 always without a spike):
#
#   p(B = 0, G) = p(B = 0) q0(G),
#   p(B = 1, G) = p(B = 1) q0(G) D(G)^omega / Z,   Z = sum_A q0(A) D(A)^omega.
#
# D(G) = det(Q_S' Q_S) for the stacked orthonormal bases Q_t of the selected
# design blocks S, residualized on the compulsory directions C (present in
# every configuration of the joint prior, spike state included). Under the
# slab S holds the open gated terms and, with a spike, the ungated terms of
# the budget, which vanish under the spike and are therefore not compulsory.
# The spike probability is untouched and a shared rate keeps theta | G ~
# Beta(a + |G|, b + K - |G|) in both states. Binding enumerates the 2^K
# configurations into a table that is the single source of every
# probability of the budget: the sampler constants, the prior laws and the
# prior draws (research/dilution/proposal.md in BayesToolsVerse).
#
# This stage supports one budget that is the only inclusion owner of its
# formula. Above .bt_R2_dilution_max_gates, use the active Gram matrix
# (R/priors-R2-dilution-large.R).

# The largest number of gated terms of a diluted budget (2^K table rows).
.bt_R2_dilution_max_gates <- 12L

# The constant c of the working-precision error unit u(k) of the singular
# values and of the numerical ranks (.bt_R2_dilution_unit_error()).
.bt_R2_dilution_error_constant <- 4

# The working-precision error unit u(k) = c eps L max(p, k) of unit columns
# in a basis of k columns, after the reduction of the p joint columns to a
# small factor by a tree of depth L (.bt_R2_dilution_reduce()): the unit of
# one small factorization (a leaf of max(h0, 2 p) rows or a merge of two
# factors of at most p rows each), applied L times. It does not grow with
# the number of rows. The leaf height h0 bounds the systematic rounding of
# nearly constant columns (repeated values, sparse counts), whose error grows
# with the rows of one factorization. The unit is calibrated against exact
# rational references (the constant c and h0), not a proven bound: sparse
# counts, binary plus sparse counts, small, shifted (2^40 + small) and
# repeated non-dyadic values and factor dummies at n = 8 to 20000 (around
# the leaf boundaries), widths p = 3 to 48, with and without a free
# intercept, with exact aliases, near-aliases and well-conditioned pairs;
# lattice, multilevel-factor, integer and alias designs up to n = 1e6.
.bt_R2_dilution_unit_error <- function(k, p, depth){
  .bt_R2_dilution_error_constant * .Machine$double.eps * depth * max(p, k)
}

# The largest relative error of the normalized slab law that numerical rank
# decisions may leave undetermined before the law is refused.
.bt_R2_dilution_ambiguity_tolerance <- 1e-8

# The amplification of working-precision error (an inverse singular value, a
# condition number or a loading) above which an undetermined weight is
# attributed to the design rather than to the exponent.
.bt_R2_dilution_design_amplification <- 1e3

# The exponent of a budget: 0 when it was not supplied (budgets created
# without 'dilution' and saved budgets have no field; a supplied exponent is
# recorded, so that later stages can distinguish it from an omitted one).
.bt_R2_budget_dilution <- function(budget){
  if(is.null(budget$dilution)) 0 else budget$dilution
}

.bt_R2_check_dilution <- function(dilution){

  check_real(dilution, "dilution", lower = 0, allow_NA = FALSE)
  if(!is.finite(dilution)){
    stop("The 'dilution' argument must be finite.", call. = FALSE)
  }
  as.numeric(dilution)
}

# ---------------------------------------------------------------------------
# Roles of the formula terms in the geometry.

# The role of the prior of a formula term outside the diluted budget: "zero"
# (its contribution is structurally zero), "constant" (a known nonzero
# coefficient: an offset without an uncertain direction), "compulsory"
# (nonzero in every configuration and not constant: an uncertain direction),
# "owner" (structurally zero with a probability strictly between 0 and 1:
# another inclusion owner) or "undecided". The coefficient is the prior draw
# times the multiplier: the law of the draw (.bt_R2_dilution_coefficient_law())
# combines with the law of the multiplier (.bt_R2_dilution_multiplier_law(),
# in the compilation context 'context', resolved by 'law_of',
# .bt_R2_dilution_law_cache()): a nonzero constant keeps the role of the
# draw, a multiplier that is nonzero and not constant makes a constant
# coefficient compulsory, one that can be zero makes the term an inclusion
# owner, and zero closes it. A distinction that the laws leave open is
# refused only where it changes the role: a nonzero multiplier whose
# constancy is not established decides nothing for a varying draw, but leaves
# a constant one between an offset and an uncertain direction; a multiplier
# that is not constant keeps a varying draw varying when the two are
# independent, or when the prior is continuous given its parameters and the
# multiplier does not depend on the coefficient's node (normal(0, tau) times
# 'tau' varies; with the multiplier '1 / mu_q' the coefficient of a mixture
# of points q is 1). Such a role, and a draw whose law is not established, is
# "undecided" (with the attributes 'multiplier', 'location' or 'prior',
# 'reason' and 'question'), which the design refuses
# (.bt_R2_dilution_design()). 'entry' is the node of the term's coefficient
# ("<formula>_<term>"). A point coefficient at an expression location is the
# point 1 times the location folded into its multiplier
# (.bt_R2_dilution_point_fold()), so that their joint law decides. Without a
# context (the roles of nested priors) a character multiplier and an
# expression location keep the role of earlier versions: the coefficient is
# compulsory.
.bt_R2_dilution_prior_role <- function(prior, context = NULL, entry = NULL, law_of = NULL){

  if(is.null(law_of)){
    law_of <- .bt_R2_dilution_law_cache(context)
  }
  if(!is.null(context) && !isTRUE(context$legacy)){
    folded <- .bt_R2_dilution_point_fold(prior)
    if(!identical(folded, prior)){
      role <- .bt_R2_dilution_prior_role(folded, context, entry, law_of)
      if(identical(as.vector(role), "undecided")){
        # (named as written: the multiplier and the point location)
        attr(role, "multiplier") <- .bt_formula_multiplier_value(attr(prior, "multiply_by", exact = TRUE))
        attr(role, "location") <- .prior_expression_to_character(prior)$parameters[["location"]]
      }
      return(role)
    }
  }
  # (a multiplier written as the text of a number is that number)
  multiplier <- .bt_formula_multiplier_value(attr(prior, "multiply_by", exact = TRUE))
  law <- if(is.null(multiplier)){
    list(law = "none")
  }else if(is.numeric(multiplier)){
    list(law = if(length(multiplier) > 0L && all(multiplier == 0)) "zero" else "constant")
  }else{
    law_of(multiplier)
  }
  if(identical(law$law, "zero") || .bt_R2_is_exclusion_prior(prior)){
    return("zero")
  }
  attr(prior, "multiply_by") <- NULL
  coefficient <- .bt_R2_dilution_coefficient_law(prior, law_of)
  undecided <- function(reason, question = "zero"){
    structure("undecided", multiplier = multiplier, reason = reason, question = question)
  }
  if(identical(coefficient$kind, "unknown")){
    return(structure("undecided", location = coefficient$location, prior = coefficient$prior,
                     reason = coefficient$reason, question = "zero"))
  }
  role <- switch(coefficient$kind, zero = "zero", constant = "constant", varies = "compulsory", owner = "owner")
  if(identical(role, "zero")){
    return("zero")
  }
  if(law$law %in% c("uncertain", "nonzero") && identical(role, "compulsory")){
    # (the coefficient varies when the prior and the multiplier are
    # independent, or when the prior is continuous given its parameters and
    # the multiplier does not depend on the coefficient's node: given the
    # parameters and the multiplier, nonzero, the product is continuous; the
    # coefficient of an ordered prior also depends on its allocations)
    term_deps <- .bt_R2_multiplier_entry_deps(entry, prior)
    own <- c(entry, .bt_R2_ordered_allocation_deps(entry, prior))
    if(is.null(entry) || anyNA(law$deps) || any(own %in% law$deps) ||
       (anyNA(term_deps) && !.bt_random_effect_continuous_prior(prior))){
      return(undecided(paste0(
        "an expression that shares a node with the prior of the term's coefficient, or whose dependence on ",
        "that prior is not established"), question = "varies"))
    }
    return("compulsory")
  }
  switch(
    law$law,
    uncertain = ,
    legacy    = if(identical(role, "constant")) "compulsory" else role,
    nonzero   = if(identical(role, "constant")) undecided(paste0(
      "an expression whose value the laws of its nodes establish to be nonzero but not to be constant or to ",
      "vary"), question = "constant") else role,
    owner     = "owner",
    undecided = undecided(law$reason),
    role
  )
}

# The resolver of the laws of the character multipliers and point locations
# of one dilution design: function(text) giving the law of 'text' in the
# compilation context 'context' (.bt_R2_dilution_multiplier_law()), each
# text resolved once; "legacy" without a context. The laws resolved so far
# are environment(<resolver>)$laws.
.bt_R2_dilution_law_cache <- function(context){

  laws <- list()
  function(text){
    if(is.null(context)){
      return(list(law = "legacy"))
    }
    if(is.null(laws[[text]])){
      laws[[text]] <<- .bt_R2_dilution_multiplier_law(text, context)
    }
    laws[[text]]
  }
}

# The nodes of the Dirichlet allocations of the ordered prior 'prior' of the
# entry 'entry', as the model emits them (.bt_prior_generated_node()), on
# which its coefficients depend besides its total; none for another prior.
.bt_R2_ordered_allocation_deps <- function(entry, prior){

  if(is.null(entry) || !is.prior.ordered(prior) || is.null(attr(prior, "ordered_metadata", exact = TRUE))){
    return(character())
  }
  vapply(.prior_ordered_dirichlet_records(prior), function(record) as.character(record$node), character(1))
}

# The law of the coefficient of the prior 'prior' (its multiplier aside):
# list(kind = "zero" (zero on every draw), "constant" (one nonzero value,
# 'value': the coefficient vector), "varies" (nonzero with probability one
# and not constant), "owner" (zero with a probability strictly between 0
# and 1) or "unknown" (not established: 'reason', and the 'location' or the
# 'prior' as printed whose law is not established)). Each scalar law that
# the prior reaches is classified: the prior itself, the components of a
# mixture and the spike and the slab of a spike-and-slab prior that it
# reaches (.bt_random_effect_reached_components()), and the total of an
# ordered prior. A point is its numbers, a point at an expression location
# the law of that expression in the compilation context ('law_of',
# .bt_R2_dilution_law_cache(); varying without a context); a continuous
# prior (also a vector or factor prior of continuous elements and a
# Jeffreys prior) varies; a discrete prior with numeric parameters is
# classified by its support; a regularized coefficient varies unless the
# global scale of its group can be zero. The reached laws combine
# (.bt_R2_dilution_combine_laws()). The coefficients of an ordered prior are
# its total times its shares (.prior_ordered_coefficient_expression()):
# constant for a constant total and fixed allocations, varying for a varying
# total or a Dirichlet allocation with numeric concentrations.
.bt_R2_dilution_coefficient_law <- function(prior, law_of){

  constant <- function(value) if(all(value == 0)) list(kind = "zero") else list(kind = "constant", value = value)
  unknown <- function(reason) list(kind = "unknown", reason = reason, prior = .bt_R2_prior_text(prior))
  if(.bt_R2_is_exclusion_prior(prior)){
    return(list(kind = "zero"))
  }
  if(is.prior.ordered(prior)){
    total <- .bt_R2_dilution_coefficient_law(prior$total, law_of)
    metadata <- attr(prior, "ordered_metadata", exact = TRUE)
    if(!identical(total$kind, "constant")){
      return(total)
    }
    if(is.null(metadata)){
      return(unknown("an ordered prior whose allocation is not bound to its factor"))
    }
    types <- vapply(metadata$allocations, function(record) as.character(record$spec$type), character(1))
    if(all(types == "fixed")){
      shares <- vapply(seq_len(metadata$coefficient_dim), function(k){
        prod(vapply(metadata$ordered_terms, function(factor_term){
          allocation <- .prior_ordered_allocation_for_coefficient(metadata, factor_term, metadata$slice_index[[k]])
          allocation$spec$weights[[metadata$coefficient_grid[[factor_term]][[k]]]]
        }, numeric(1)))
      }, numeric(1))
      return(constant(total$value * shares))
    }
    dirichlet <- vapply(metadata$allocations, function(record){
      identical(record$spec$type, "fixed") || (identical(record$spec$type, "dirichlet") &&
        is.numeric(record$spec$alpha) && all(is.finite(record$spec$alpha) & record$spec$alpha > 0))
    }, logical(1))
    return(if(all(dirichlet)) list(kind = "varies") else unknown("an ordered prior whose allocation is not established"))
  }
  if(is.prior.mixture(prior) || is.prior.spike_and_slab(prior)){
    reached <- .bt_random_effect_reached_components(prior)
    if(length(reached) == 0L){
      return(unknown("a prior whose reached components are not established"))
    }
    return(.bt_R2_dilution_combine_laws(lapply(reached, .bt_R2_dilution_coefficient_law, law_of = law_of)))
  }
  if(is.prior.point(prior)){
    if(!.is_prior_expression(prior)){
      location <- prior$parameters[["location"]]
      return(if(is.numeric(location) && length(location) > 0L && all(is.finite(location))) constant(location) else
        unknown("a point prior whose location is not a finite number"))
    }
    location <- tryCatch(.prior_expression_to_character(prior)$parameters[["location"]], error = function(e) NULL)
    if(!is.character(location) || length(location) != 1L){
      return(unknown("a point prior whose location is not one expression"))
    }
    law <- law_of(location)
    return(switch(
      law$law,
      zero      = list(kind = "zero"),
      constant  = constant(law$value),
      uncertain = ,
      legacy    = list(kind = "varies"),
      owner     = list(kind = "owner"),
      list(kind = "unknown", location = location, reason = if(identical(law$law, "nonzero")) paste0(
        "an expression whose value the laws of its nodes establish to be nonzero but not to be constant or to ",
        "vary") else law$reason)
    ))
  }
  if(.bt_random_effect_continuous_prior(prior) || .bt_random_effect_continuous_element_prior(prior) ||
     (is.prior.improper(prior) && identical(prior$distribution, "jeffreys"))){
    return(list(kind = "varies"))
  }
  if(is.prior.discrete(prior) && all(vapply(prior$parameters, is.numeric, logical(1))) &&
     all(vapply(prior$truncation, is.numeric, logical(1)))){
    support <- .posterior_support_from_prior(prior)
    points <- unique(support$points)
    if(identical(support$type, "points") && length(points) > 0L && all(is.finite(points))){
      return(if(length(points) == 1L) constant(points) else list(kind = if(0 %in% points) "owner" else "varies"))
    }
  }
  if(is.prior.regularized_term(prior)){
    zero <- .bt_random_effect_multiplier_zero_mass(prior)
    if(!is.na(zero)){
      return(list(kind = if(zero) "owner" else "varies"))
    }
  }

  unknown("a prior whose law the dilution does not establish")
}

# The law of a coefficient whose reached laws (.bt_R2_dilution_coefficient_law())
# are 'laws': zero when all are zero; an inclusion owner when one is zero
# with positive probability or a zero law is beside a nonzero one; not
# established when one is not; the constant when all are the same constant
# (the same coefficient vector of a factor); otherwise, all nonzero with
# probability one, varying.
.bt_R2_dilution_combine_laws <- function(laws){

  kinds <- vapply(laws, `[[`, character(1), "kind")
  if(any(kinds == "owner")){
    return(list(kind = "owner"))
  }
  if(any(kinds == "unknown")){
    return(laws[[which(kinds == "unknown")[[1L]]]])
  }
  if(all(kinds == "zero")){
    return(list(kind = "zero"))
  }
  if(any(kinds == "zero")){
    return(list(kind = "owner"))
  }
  values <- unique(lapply(laws[kinds == "constant"], function(law) as.numeric(law$value)))
  if(all(kinds == "constant") && length(values) == 1L){
    return(laws[[1L]])
  }

  list(kind = "varies")
}

# The coefficient of the point prior 'prior' at an expression location (its
# 'multiply_by' multiplier m kept) as the point 1 with the multiplier
# "(m) * (location)", or the location alone without m or with a nonzero
# number m (which changes no role), the location written as the prior syntax
# writes it; 'prior' itself for any other prior.
.bt_R2_dilution_point_fold <- function(prior){

  if(!is.prior.point(prior) || !is.prior.simple(prior) || is.prior.mixture(prior) || !.is_prior_expression(prior)){
    return(prior)
  }
  location <- tryCatch(.prior_expression_to_character(prior)$parameters[["location"]], error = function(e) NULL)
  multiplier <- .bt_formula_multiplier_value(attr(prior, "multiply_by", exact = TRUE))
  if(!is.character(location) || length(location) != 1L || (is.numeric(multiplier) && all(multiplier == 0))){
    return(prior)
  }
  folded <- prior("point", list(1))
  attr(folded, "multiply_by") <- if(is.character(multiplier)) paste0("(", multiplier, ") * (", location, ")") else location

  folded
}

# The observed number at the index 'index' (.bt_jags_node_index(); NULL for
# the whole datum) of the model datum 'datum'; NULL when it is not one
# finite number (a missing value, an unread index, an index outside it).
.bt_jags_data_element <- function(datum, index){

  if(!is.numeric(datum) && !is.logical(datum)){
    return(NULL)
  }
  dims <- if(is.null(dim(datum))) length(datum) else dim(datum)
  value <- if(is.null(index)){
    if(length(datum) == 1L) datum[[1L]]
  }else if(!anyNA(index) && (length(index) == length(dims) || (length(index) == 1L && length(datum) == 1L)) &&
           all(index <= dims[seq_along(index)])){
    datum[matrix(index, nrow = 1L)]
  }
  value <- as.numeric(value)
  if(length(value) == 1L && is.finite(value)) value
}

# The compilation context of the multiplier laws of the formula 'parameter':
# the priors of the fit that can own a multiplier node ('prior_list'), the
# model data ('data', NULL when unknown: JAGS_formula() alone), and for a
# rebuild of a fitted design the laws recorded at the fit ('stored', or
# 'legacy' when the design recorded none).
.bt_R2_dilution_multiplier_context <- function(prior_list, data, rebuild = NULL, parameter = NULL){

  if(!is.null(rebuild)){
    stored <- rebuild$R2_dilution_multipliers
    return(list(stored = stored, legacy = is.null(stored), parameter = parameter))
  }
  # (the node of a formula term is the draw of its prior: its 'multiply_by'
  # scales the term in the linear predictor, not the node)
  prior_list <- lapply(prior_list, function(prior){
    if(is.prior(prior)) attr(prior, "multiply_by") <- NULL
    prior
  })

  list(prior_list = prior_list, data = data, parameter = parameter)
}

# The multiplier laws that the dilution tables of the bound prior list
# 'prior_list' (of a fitted design) recorded, as one list named by
# multiplier; NULL when a table recorded none (a design saved before they
# were recorded) or there is no diluted budget.
.bt_R2_dilution_recorded_multipliers <- function(prior_list){

  joint <- .bt_fi_record(prior_list)
  if(!is.null(joint)) return(joint$multipliers)
  tables <- lapply(Filter(is.prior.R2_budget, prior_list), function(core) core$gates$dilution)
  tables <- Filter(Negate(is.null), tables)
  if(length(tables) == 0L || !all(vapply(tables, function(table) "multipliers" %in% names(table), logical(1)))){
    return(NULL)
  }
  recorded <- list()
  for(table in tables){
    recorded[names(table$multipliers)] <- table$multipliers
  }

  recorded
}

# Whether the budget 'budget' owns inclusion events in a formula where it
# retains the terms 'terms' (prior-list names with their declared labels
# 'declared'): it has gates or a spike-and-slab total there.
.bt_R2_budget_owns_inclusion <- function(budget, terms, declared){
  length(terms) > 0L && !is.null(.bt_R2_gate_structure(budget, terms, declared))
}

# The design of the dilution of 'budget' (with the gate structure 'gates' and
# the retained terms 'budget_terms'): the compulsory columns, the gated blocks
# (in gate order) and the always-open blocks of a spiked budget, as column
# indices of the model matrix. Refuses another inclusion owner of the formula,
# and a term whose coefficient has no established law in the compilation
# context 'context' (.bt_R2_dilution_prior_role()); 'multipliers' records the laws
# of the character multipliers and point locations that decided a role, each
# resolved once (.bt_R2_dilution_law_cache()). Terms of another R-squared
# budget keep their structural role.
.bt_R2_dilution_design <- function(budget, gates, budget_terms, prior_list, budgets,
                                   terms_indexes, model_terms, context = NULL, compulsory = character()){

  spiked <- !is.null(gates$spike)
  label <- function(term) gsub("__xXx__", ":", term, fixed = TRUE)
  columns_of <- function(term) which(terms_indexes == match(term, model_terms))
  always_open <- character()
  intercept <- FALSE
  owners <- character()
  law_of <- .bt_R2_dilution_law_cache(context)
  replayed <- !is.null(context) && !isTRUE(context$legacy)
  entry_of <- function(term) if(!is.null(context$parameter)) paste0(context$parameter, "_", term)
  # (the multiplier that decided the role of the prior 'prior' of a term, a
  # point location folded in)
  decided_multiplier <- function(prior){
    .bt_formula_multiplier_value(attr(if(replayed) .bt_R2_dilution_point_fold(prior) else prior, "multiply_by",
                                      exact = TRUE))
  }
  refuse_undecided <- function(term, role){
    question <- switch(
      if(identical(term, "intercept")) "constant" else attr(role, "question"),
      constant = "is a constant offset",
      varies   = "has a coefficient that varies",
      "can be exactly zero"
    )
    multiplier <- attr(role, "multiplier")
    location <- attr(role, "location")
    printed <- attr(role, "prior", exact = TRUE)
    subject <- if(!is.null(printed)){
      paste0("its prior, ", printed, ",")
    }else if(is.null(location)){
      paste0("its multiplier '", multiplier, "' ('multiply_by')")
    }else if(is.null(multiplier)){
      paste0("its point prior's location '", location, "'")
    }else paste0("its multiplier '", multiplier, "' ('multiply_by') times its point prior's location '", location, "'")
    remedy <- if(!is.null(printed)){
      "Give the term another prior"
    }else if(is.null(multiplier)){
      paste0("Give the location as a number, or bind the formula through JAGS_fit() or JAGS_formula_draws() with ",
             "the priors and model data that declare it")
    }else "Give the multiplier as one number, as a parameter with a declared prior, or as model data of JAGS_fit()"
    .bt_R2_unavailable(paste0(
      "Dilution of the R-squared budget '", budget$name, "' needs to know whether the term '", label(term),
      "' ", question, ", but ", subject, " is ", attr(role, "reason"), ". ", remedy, "; or set 'dilution' = 0."))
  }
  for(term in model_terms){
    if(term %in% compulsory) next
    prior <- prior_list[[term]]
    if(identical(term, "intercept")){
      # a nondegenerate intercept (a spike-and-slab one included) is present in
      # every configuration; a known constant (a point prior at a number or at
      # an observed location) contributes no direction, a point prior at a
      # location that varies is a compulsory direction (an intercept prior has
      # no multiplier, so its role is that of its prior)
      role <- .bt_R2_dilution_prior_role(prior, context, entry = entry_of(term), law_of = law_of)
      if(identical(as.vector(role), "undecided")){
        refuse_undecided(term, role)
      }
      intercept <- !role %in% c("zero", "constant")
      next
    }
    if(term %in% budget_terms){
      if(!term %in% gates$gated){
        if(spiked) always_open <- c(always_open, term) else compulsory <- c(compulsory, term)
      }
      next
    }
    if(is.prior.R2(prior)){
      other <- budgets[[prior$budget$name]]
      other_terms <- names(prior_list)[vapply(prior_list, function(p){
        is.prior.R2(p) && identical(p$budget$name, other$name)
      }, logical(1))]
      other_declared <- vapply(other_terms, function(t) prior_list[[t]]$declared, character(1))
      if(.bt_R2_budget_owns_inclusion(other, other_terms, other_declared)){
        owners <- c(owners, paste0("the R-squared budget '", other$name, "'"))
      }else{
        compulsory <- c(compulsory, term)
      }
      next
    }
    role <- .bt_R2_dilution_prior_role(prior, context, entry = entry_of(term), law_of = law_of)
    if(identical(as.vector(role), "undecided")){
      refuse_undecided(term, role)
    }
    if(identical(role, "owner")){
      multiplier <- decided_multiplier(prior)
      law <- if(is.character(multiplier)) law_of(multiplier)
      owners <- c(owners, if(identical(law$law, "owner")){
        paste0("the multiplier '", multiplier, "' of the term '", label(term), "', which can be zero,")
      }else paste0("the prior of the term '", label(term), "'"))
    }else if(identical(role, "compulsory")){
      compulsory <- c(compulsory, term)
    }
  }
  owners <- unique(owners)
  if(length(owners) > 0L){
    .bt_R2_unavailable(paste0(
      "Dilution of the R-squared budget '", budget$name, "' is not yet available in a formula with another ",
      "inclusion owner: ", paste(owners, collapse = ", "), " can also exclude terms. ",
      "Set 'dilution' = 0, or remove the other inclusion."))
  }

  list(
    compulsory_terms   = compulsory,
    intercept          = intercept,
    compulsory_columns = c(if(intercept) which(terms_indexes == 0), unlist(lapply(compulsory, columns_of), use.names = FALSE)),
    blocks             = lapply(stats::setNames(c(gates$gated, always_open), c(gates$gated, always_open)), columns_of),
    always_open        = always_open,
    multipliers        = if(replayed) environment(law_of)$laws
  )
}

# ---------------------------------------------------------------------------
# Geometry and the configuration table.

# The leaf height h0 of the tree reduction: a leaf has max(h0, 2 p) rows.
.bt_R2_dilution_leaf_height <- 32L

# A factor F of the columns of M with F'F = M'M up to rounding and
# min(nrow(M), ncol(M)) rows, from a balanced tree of Householder QRs over
# row chunks: leaves of h = max(h0, 2 p) rows (h0 =
# .bt_R2_dilution_leaf_height), adjacent factors merged in pairs (an
# unpaired factor is carried forward). Every node undoes the column pivoting
# of its QR (the restored factor need not be triangular; only its Gram matrix
# matters), and the rank field of a QR is never used. The depth is the number
# of merge levels plus one (1 for a single node). Every node is a small
# factorization (a leaf, or two stacked factors of at most p rows each), so
# that the unit of .bt_R2_dilution_unit_error() covers the leaves as it covers
# the merges: the rounding of nearly constant columns (repeated values, sparse
# counts) is systematic within a factorization and grows with its rows, but
# it does not accumulate with the number of rows as in a single
# factorization of all rows.
.bt_R2_dilution_reduce <- function(M){

  factor_node <- function(a){
    q <- qr(a, LAPACK = TRUE)
    qr.R(q, complete = FALSE)[, order(q$pivot), drop = FALSE]
  }
  n <- nrow(M)
  height <- max(.bt_R2_dilution_leaf_height, 2L * ncol(M))
  starts <- seq.int(1L, n, by = height)
  factors <- lapply(starts, function(start) factor_node(M[start:min(n, start + height - 1L), , drop = FALSE]))
  depth <- 1L
  while(length(factors) > 1L){
    pairs <- split(seq_along(factors), (seq_along(factors) + 1L) %/% 2L)
    factors <- lapply(pairs, function(i){
      if(length(i) == 1L) factors[[i]] else factor_node(rbind(factors[[i[[1L]]]], factors[[i[[2L]]]]))
    })
    depth <- depth + 1L
  }

  list(factor = factors[[1L]], depth = depth)
}

# Orthonormal bases of the residual design blocks, in the row space of the
# reduced factor. Every column is prepared alone: a zero column carries no
# direction and is dropped; with a compulsory intercept ('center') a constant
# column is dropped too (rank_compulsory still counts the constant), and the
# constant is projected out of every column (compulsory and block) by
# centering, after an exact power-of-two prescaling that keeps the sums of
# the means finite; two-pass centering (the second pass removes most of the
# rounding error of the first mean) is accurate to working precision, not
# exact, and the condition of an uncentered predictor (|mean| / sd) does not
# enter the error unit. The columns are then scaled to unit Euclidean norm
# (by their largest absolute entry first, so that the norm neither overflows
# nor underflows), so that the geometry does not depend on their units.
#
# The joint matrix M = [compulsory | block 1 | ... | block T] (p columns) is
# reduced to its factor F (.bt_R2_dilution_reduce(), depth L), and every
# later step runs on the columns of F, with u(k) of
# .bt_R2_dilution_unit_error(). The compulsory columns keep their singular
# directions with d > u(p_C) d_1; directions at or below this cut are treated
# as exactly dependent, the standard numerical-rank convention: always-included
# columns that agree to working precision are one column (a regression would
# alias them). kappa_C = d_1 / min(retained d) (1 without compulsory columns)
# is a diagnostic. The amplification A_t of a block is its loading on the
# weak compulsory directions, max(1, max_q sqrt(sum_j ((d_1 / d_j) u_j'q)^2))
# over its unit columns q: a working-precision error tilts the retained
# direction u_j by about eps d_1 / d_j, which changes the residual of q in
# proportion to u_j'q (the change inside the compulsory span is second
# order). A block is residualized on the compulsory directions (projected
# twice, which keeps the residual orthogonal to working precision), and the
# singular values d of its residual have three outcomes: d > u(k_t) A_t is a
# kept direction (kappa_t = 1 / min(kept d)); d <= u(k_t) agrees with the
# compulsory terms to working precision and is treated as part of them, the
# numerical-rank convention of the always-included columns (a regression
# would alias it), so the block keeps only its remaining directions (the
# reduced residual subspace of a partly absorbed block) and an alias with
# another block through such a direction is not detected; and a value in
# between is unresolved: whether the term has that direction outside the
# compulsory terms is not determined at working precision, and the
# configurations that stack the block with another one are undetermined
# (.bt_R2_dilution_log_determinants()). (Whether a block with a dropped
# direction should be refused instead is an open decision; this is its one
# place.) kappa_own = d_1 / min(d) of the block's own unit columns in the
# factor, before the projection (directions at or below the cut excluded),
# tells a block whose columns are nearly dependent among themselves from one
# that the compulsory terms nearly absorb (a large kappa_t either way).
#
# With row weights w (.bt_R2_formula_weights()) the geometry is that of the
# weighted inner product sum_i w_i a_i b_i: the constant is projected out by
# weighted two-pass centering, and every row is then multiplied by sqrt(w_i),
# so that the Euclidean geometry of the scaled columns is the weighted one
# (with integer weights, that of the rows repeated w_i times). The scaled
# matrix is factorized as an unweighted one: the columnwise backward error of
# Householder QR does not depend on the scaling of the rows. 'n' stays the
# number of rows, which bounds the rank of the weighted design.
.bt_R2_dilution_bases <- function(X, compulsory, blocks, budget_name, center, weights = NULL,
                                  keep_right = FALSE){

  n <- nrow(X)
  unit_columns <- function(columns){
    M <- X[, columns, drop = FALSE]
    top <- vapply(seq_len(ncol(M)), function(j) max(abs(M[, j])), numeric(1))
    keep <- top > 0
    if(center){
      keep <- keep & vapply(seq_len(ncol(M)), function(j) any(M[, j] != M[[1L, j]]), logical(1))
    }
    M <- M[, keep, drop = FALSE]
    if(ncol(M) == 0L){
      return(M)
    }
    if(center){
      # an exact power-of-two scaling keeps the sums of the means finite
      power <- floor(log2(top[keep]))
      half <- ceiling(power / 2)
      M <- sweep(sweep(M, 2L, 2^-half, "*"), 2L, 2^(half - power), "*")
      if(is.null(weights)){
        M <- sweep(M, 2L, colMeans(M))
        M <- sweep(M, 2L, colMeans(M))
      }else{
        M <- sweep(M, 2L, colSums(M * weights) / sum(weights))
        M <- sweep(M, 2L, colSums(M * weights) / sum(weights))
      }
    }
    if(!is.null(weights)){
      M <- M * sqrt(weights)
    }
    M <- sweep(M, 2L, apply(abs(M), 2L, max), "/")
    sweep(M, 2L, sqrt(colSums(M^2)), "/")
  }
  parts <- c(list(unit_columns(compulsory)), lapply(blocks, unit_columns))
  for(t in which(vapply(parts[-1L], ncol, integer(1)) == 0L)){
    .bt_R2_dilution_absorbed(names(blocks)[[t]], budget_name)
  }
  owner <- rep(seq_along(parts) - 1L, vapply(parts, ncol, integer(1)))
  reduced <- .bt_R2_dilution_reduce(do.call(cbind, parts))
  reduced_columns <- reduced$factor
  p <- length(owner)
  unit <- function(k) .bt_R2_dilution_unit_error(k, p, reduced$depth)

  C <- matrix(0, nrow(reduced_columns), 0L)
  kappa_C <- 1
  if(any(owner == 0L)){
    s <- svd(reduced_columns[, owner == 0L, drop = FALSE], nu = min(nrow(reduced_columns), sum(owner == 0L)), nv = 0L)
    keep <- s$d > unit(sum(owner == 0L)) * s$d[[1L]]
    C <- s$u[, keep, drop = FALSE]
    kappa_C <- s$d[[1L]] / min(s$d[keep])
    # the inverse relative singular values d_1 / d_j of the retained directions
    weak <- s$d[[1L]] / s$d[keep]
  }
  project_out <- function(M){
    if(ncol(C) == 0L) return(M)
    M <- M - C %*% crossprod(C, M)
    M - C %*% crossprod(C, M)
  }
  bases <- lapply(seq_along(blocks), function(t){
    M <- reduced_columns[, owner == t, drop = FALSE]
    loading <- if(ncol(C) > 0L) max(1, sqrt(colSums((weak * crossprod(C, M))^2))) else 1
    cut <- unit(ncol(M))
    # the condition of the block's own unit columns before the compulsory
    # directions are projected out (directions at or below the cut excluded):
    # a diagnostic that separates dependence within the block from absorption
    own <- svd(M, nu = 0L, nv = 0L)$d
    own <- own[own > cut * own[[1L]]]
    s <- svd(project_out(M), nu = min(dim(M)), nv = if(keep_right) min(dim(M)) else 0L)
    kept <- s$d > cut * loading
    unresolved <- !kept & s$d > cut
    if(!any(kept | unresolved)){
      .bt_R2_dilution_absorbed(names(blocks)[[t]], budget_name)
    }
    list(Q = s$u[, kept, drop = FALSE], V = if(keep_right) s$v[, kept, drop = FALSE],
         rank = sum(kept), kappa = if(any(kept)) 1 / min(s$d[kept]) else NA_real_,
         kappa_own = own[[1L]] / own[[length(own)]], loading = loading, unresolved = s$d[unresolved], cut = cut)
  })
  names(bases) <- names(blocks)

  list(bases = bases, rank_compulsory = ncol(C) + as.integer(center), kappa_compulsory = kappa_C, n = n,
       p = p, depth = reduced$depth)
}

# The refusal of a block without a design direction outside the compulsory
# terms.
.bt_R2_dilution_absorbed <- function(term, budget_name){

  .bt_R2_stop(paste0("The term '", gsub("__xXx__", ":", term, fixed = TRUE), "' of the R-squared budget '",
    budget_name, "' has no design direction outside the compulsory terms (the intercept and the terms ",
    "present in every model), so 'dilution' cannot weigh its inclusion. Remove the term, or the compulsory ",
    "term that duplicates it."))
}

# log D(S) of every configuration of the K gated blocks (gate 1 the lowest bit
# of the row code) with the always-open blocks 'always', from the singular
# values sigma of the stacked bases Q_S: log D = 2 sum(log(sigma)). The
# absolute error of sigma is taken as e_S = u(k_S) max_{t in S}(kappa_t A_t)
# + (u(k_S) kappa_C)^2, the working-precision unit of the reduced columns
# amplified by the residual blocks and their loadings on the weak compulsory
# directions, with the second-order effect of the compulsory condition
# (.bt_R2_dilution_bases()); sigma_min <= e_S is singular at working
# precision (D := 0, with the upper bound min(1, prod((sigma + e_S)^2)) of D
# kept for the ambiguity check), and otherwise log D has the error
# r_S = -2 sum(log(1 - e_S / sigma)). More open residual columns than
# n - rank(C) are structurally singular. A configuration that stacks a block
# with an unresolved direction with another block is unresolved (D := 0, with
# the upper bound D <= 1). One block has D = 1 exactly (an orthonormal basis)
# and no block D = 1. Each row keeps, for the diagnostics, the block with the
# largest kappa_t A_t (or its first unresolved block), its kappa_t and A_t
# and the unit u(k_S).
.bt_R2_dilution_log_determinants <- function(geometry, K, always, masks = NULL){

  bases <- geometry$bases
  ranks <- vapply(bases, `[[`, numeric(1), "rank")
  kappa <- vapply(bases, `[[`, numeric(1), "kappa")
  loading <- vapply(bases, `[[`, numeric(1), "loading")
  unresolved <- vapply(bases, function(basis) length(basis$unresolved) > 0L, logical(1))
  room <- geometry$n - geometry$rank_compulsory
  G <- if(is.null(masks)) .bt_R2_dilution_gate_matrix(K) else masks
  # (no connectivity refusal is needed for this support: the gate
  # probabilities lie strictly in (0, 1); without a spike a configuration with
  # D > 0 keeps D > 0 when any gate closes (principal minors of a positive
  # definite Gram matrix), so every supported configuration reaches the empty
  # one by single-gate moves, and with a spike the base law under B = 0
  # connects all raw gate states)
  rows <- vapply(seq_len(nrow(G)), function(r){
    S <- c(which(G[r, ]), always)
    k <- sum(ranks[S])
    unit <- .bt_R2_dilution_unit_error(k, geometry$p, geometry$depth)
    if(length(S) <= 1L){
      return(c(log_D = 0, status = 1, upper = 0, error = 0, sigma_min = 1, kappa = 1, loading = 1, block = 0, unit = unit))
    }
    if(k > room){
      return(c(log_D = -Inf, status = 3, upper = -Inf, error = 0, sigma_min = 0, kappa = NA, loading = NA, block = 0,
               unit = unit))
    }
    if(any(unresolved[S])){
      first <- S[unresolved[S]][[1L]]
      return(c(log_D = -Inf, status = 4, upper = 0, error = 0, sigma_min = NA, kappa = kappa[[first]],
               loading = loading[[first]], block = first, unit = unit))
    }
    widest <- S[[which.max(kappa[S] * loading[S])]]
    sigma <- La.svd(do.call(cbind, lapply(bases[S], `[[`, "Q")), nu = 0L, nv = 0L)$d
    e_S <- unit * kappa[[widest]] * loading[[widest]] + (unit * geometry$kappa_compulsory)^2
    diagnostics <- c(sigma_min = min(sigma), kappa = kappa[[widest]], loading = loading[[widest]], block = widest,
                     unit = unit)
    if(min(sigma) <= e_S){
      return(c(log_D = -Inf, status = 2, upper = min(0, 2 * sum(log(sigma + e_S))), error = 0, diagnostics))
    }
    # (second order: resolved configurations have min(sigma) > e_S)
    c(log_D = 2 * sum(log(sigma)), status = 1, upper = 0, error = -2 * sum(log1p(-e_S / sigma)), diagnostics)
  }, c(log_D = 0, status = 0, upper = 0, error = 0, sigma_min = 0, kappa = 0, loading = 0, block = 0, unit = 0))

  list(
    gates     = G,
    log_D     = rows["log_D", ],
    status    = c("resolved", "singular", "structural", "unresolved")[rows["status", ]],
    upper     = rows["upper", ],
    error     = rows["error", ],
    sigma_min = rows["sigma_min", ],
    kappa     = rows["kappa", ],
    loading   = rows["loading", ],
    block     = rows["block", ],
    unit      = rows["unit", ]
  )
}

# The 2^K configurations of K gates: row r has the code r - 1, gate j its bit
# j - 1 (gate 1 the lowest bit).
.bt_R2_dilution_gate_matrix <- function(K){

  codes <- seq_len(2^K) - 1
  G <- vapply(seq_len(K), function(j) (codes %/% 2^(j - 1)) %% 2 == 1, logical(length(codes)))
  matrix(G, nrow = length(codes), ncol = K)
}

# log(exp(a) + exp(b)) elementwise, with -Inf for two zero masses.
.bt_R2_log_add <- function(a, b){

  top <- pmax(a, b)
  out <- top + log1p(exp(pmin(a, b) - top))
  out[!is.finite(top)] <- top[!is.finite(top)]
  out
}

.bt_R2_log_sum <- function(x){

  top <- max(x)
  if(!is.finite(top)) return(top)
  top + log(sum(exp(x - top)))
}

# log(exp(x) - 1) for x >= 0: x for large x, log(x) for small x (Inf at Inf).
.bt_R2_log_expm1 <- function(x){

  ifelse(x > log(2), x + log1p(-exp(-x)), log(expm1(x)))
}

# The refusal of a slab law that numerical rank decisions leave undetermined
# (relative error 'ambiguity'), named by the cause in its worst configuration
# 'worst': an unresolved direction of a block; otherwise the dominant
# amplification of working-precision error, the condition number kappa_C of
# the compulsory basis when its second-order term dominates e_S, else the
# largest of the inverse smallest stacked singular value (resolved rows
# only), kappa_t and the loading A_t of the widest block; when none of them
# exceeds .bt_R2_dilution_design_amplification, a resolved row owes its
# uncertainty to the exponent and a singular row to an alias at a small
# exponent. A large kappa_t is attributed to the block's own columns when
# their condition kappa_own also exceeds that amplification, otherwise to
# near absorption by the compulsory terms.
.bt_R2_dilution_ambiguous <- function(budget, design, geometry, determinants, worst, open_terms, omega, ambiguity){

  label <- function(term) gsub("__xXx__", ":", term, fixed = TRUE)
  terms <- paste0("'", open_terms(worst), "'", collapse = ", ")
  compulsory <- paste0("(", paste0("'", label(design$compulsory_terms), "'", collapse = ", "), ")")
  block <- determinants$block[[worst]]
  term <- if(block > 0) label(names(geometry$bases)[[block]])
  undetermined <- paste0("under 'dilution' = ", format(omega), " is not determined (a relative error up to ",
                         format(ambiguity, digits = 3), " of the model prior)")
  status <- determinants$status[[worst]]
  if(identical(status, "unresolved")){
    cause <- "unresolved"
  }else{
    unit <- determinants$unit[[worst]]
    first <- determinants$kappa[[worst]] * determinants$loading[[worst]]
    amplification <- c(stacked = if(identical(status, "resolved")) 1 / determinants$sigma_min[[worst]] else 1,
                       block = determinants$kappa[[worst]], loading = determinants$loading[[worst]],
                       compulsory = if(unit * geometry$kappa_compulsory^2 > first) geometry$kappa_compulsory else 1)
    cause <- if(max(amplification) > .bt_R2_dilution_design_amplification) names(which.max(amplification)) else
      if(identical(status, "resolved")) "exponent" else "stacked"
  }
  centering <- "center a variable before forming its powers or products"
  message <- switch(cause,
    unresolved = {
      basis <- geometry$bases[[block]]
      paste0("the direction of the term '", term, "' outside the terms present in every model ", compulsory,
        " is not determined at working precision (singular value ", format(max(basis$unresolved), digits = 3),
        ", below the cut ", format(basis$cut * basis$loading, digits = 3), " that resolves it), so the weight of the terms ",
        terms, " ", undetermined, ". Remove the term or the always-included term it nearly duplicates, or ",
        centering, ".")
    },
    exponent   = paste0("the design of the terms ", terms, " is well conditioned (no amplification of working-precision ",
      "error above ", format(.bt_R2_dilution_design_amplification), "), but the exponent amplifies that error in ",
      "the weight D^dilution, so the weight ", undetermined, ". Reduce 'dilution'."),
    stacked    = paste0("the design of the terms ", terms, " has the smallest singular value ",
      format(determinants$sigma_min[[worst]], digits = 3), " at working precision, so its weight ", undetermined,
      ". Remove or combine the aliased terms."),
    block      = if(geometry$bases[[block]]$kappa_own > .bt_R2_dilution_design_amplification){
      # the residual block is poorly conditioned because its own columns are
      # nearly dependent, not because the compulsory terms nearly absorb it
      paste0("the columns of the term '", term, "' are nearly linearly dependent among themselves (condition number ",
        format(geometry$bases[[block]]$kappa_own, digits = 3), "), so the weight of the terms ", terms, " ", undetermined,
        ". Recode or remove the term (for an interaction, center its predictor).")
    }else{
      paste0("the term '", term, "' is nearly a combination of the terms present in every model (condition number ",
        format(determinants$kappa[[worst]], digits = 3), "), so the weight of the terms ", terms, " ", undetermined,
        ". Remove the term, or the always-included term that nearly duplicates it.")
    },
    loading    = paste0("the term '", term, "' loads on nearly collinear directions of the terms present in every model ",
      compulsory, " (amplification ", format(determinants$loading[[worst]], digits = 3), "), so the weight of the terms ",
      terms, " ", undetermined, ". Remove or combine the nearly collinear terms that are always included, or ",
      centering, "."),
    compulsory = paste0("the terms present in every model ", compulsory, " are nearly collinear (condition number ",
      format(geometry$kappa_compulsory, digits = 3), "), so the weight of the terms ", terms, " ", undetermined,
      ". Remove or combine the nearly collinear terms that are always included, or ", centering, "."))
  stop(structure(list(message = paste0("The diluted inclusion prior of the R-squared budget '", budget$name,
    "' was rejected by diagnostics: ", message), call = NULL),
    class = c("BayesTools_R2_dilution_ambiguous_rank", "BayesTools_R2_condition", "error", "condition")))
}

# Every gated term needs slab inclusion that double probabilities represent.
# Each side is summed directly in log space from the normalized slab law
# 'log_slab' (never as a complement): an open mass of exactly zero (every
# configuration that includes the term is linearly dependent) is invalid; a
# closed mass of exactly zero is a structurally open gate (the single gate of
# a spiked budget whose terms are all gated). A positive mass below eps is a
# representability limit: the inclusion summaries use complements, which
# cannot represent it, so it is refused as unavailable. The consumers form
# complements of the realized inclusion b s_open (b the probability that the
# spike is on, 1 without a spike), which is held to the same resolution.
.bt_R2_dilution_check_inclusion <- function(budget, gates, design, G, log_slab){

  label <- function(term) gsub("__xXx__", ":", term, fixed = TRUE)
  resolution <- log(.Machine$double.eps)
  log_on <- if(is.null(gates$spike)) 0 else log(gates$spike$p)
  for(j in seq_len(gates$K)){
    term <- label(gates$gated[[j]])
    mass <- c(open = .bt_R2_log_sum(log_slab[G[, j]]), closed = .bt_R2_log_sum(log_slab[!G[, j]]))
    if(mass[["open"]] == -Inf){
      always <- if(length(design$always_open) > 0L){
        paste0(" with the terms included in every slab configuration (",
               paste0("'", label(design$always_open), "'", collapse = ", "), ")")
      }
      .bt_R2_stop(paste0("The term '", term, "' of the diluted R-squared budget '", budget$name, "' cannot be ",
        "included under the slab: every configuration that includes it is linearly dependent", always,
        ". Remove the term, or the term that duplicates it."))
    }
    for(side in names(mass)[is.finite(mass) & mass < resolution]){
      .bt_R2_unavailable(paste0("The diluted inclusion prior of the R-squared budget '", budget$name, "' is unavailable: ",
        "the term '", term, "' is ", if(side == "open") "included" else "excluded", " under the slab with probability 10^",
        format(mass[[side]] / log(10), digits = 4), ", below the resolution of double-precision probabilities, so its ",
        "inclusion summaries (which use complements) cannot represent it. ",
        if(side == "open") "Reduce 'dilution', remove the nearly aliased term, or use a less extreme inclusion probability." else
          "Use less extreme inclusion probabilities, or declare the term without a gate."))
    }
    realized <- log_on + mass[["open"]]
    if(realized < resolution){
      .bt_R2_unavailable(paste0("The diluted inclusion prior of the R-squared budget '", budget$name, "' is unavailable: ",
        "the term '", term, "' is included with probability 10^", format(realized / log(10), digits = 4), ", below the ",
        "resolution of double-precision probabilities, so its inclusion summaries (which use complements) cannot ",
        "represent it. Reduce 'dilution', remove the nearly aliased term, use a less extreme inclusion probability, ",
        "or raise the prior probability of the budget."))
    }
  }

  invisible(TRUE)
}

# P(gate t open | gates 1..t-1) under the normalized log masses 'log_mass' of
# the 2^K configurations (in code order), from prefix sums in log space: a
# vector of length 2^(t - 1) per gate, indexed by 1 + the code of the earlier
# gates. The smaller branch is computed directly (no cancellation), so a
# small conditional keeps its value; an unreachable prefix gets the harmless
# placeholder 0. A conditional that the double range cannot represent (a
# positive branch that would round to probability 0 or 1) is refused: the
# sampler would give that branch no mass. 'labels' are the term labels of the
# gates.
.bt_R2_dilution_conditionals <- function(log_mass, K, budget_name, labels){

  out <- vector("list", K)
  mass <- log_mass
  for(t in rev(seq_len(K))){
    half <- 2^(t - 1)
    closed <- mass[seq_len(half)]
    open <- mass[half + seq_len(half)]
    prefix <- .bt_R2_log_add(closed, open)
    log_open <- open - prefix
    log_closed <- closed - prefix
    p <- ifelse(log_open < log(1 / 2), exp(log_open), -expm1(log_closed))
    reachable <- is.finite(prefix)
    p[!reachable] <- 0
    lost_open <- reachable & is.finite(log_open) & p <= 0
    lost <- lost_open | (reachable & is.finite(log_closed) & p >= 1)
    if(any(lost)){
      branch <- ifelse(lost_open, log_open, log_closed)
      worst <- which(lost)[[which.min(branch[lost])]]
      earlier <- if(t > 1L){
        bits <- (worst - 1) %/% 2^(seq_len(t - 1L) - 1) %% 2 == 1
        paste0(" given the earlier gates (", paste0("'", labels[seq_len(t - 1L)], "' ", ifelse(bits, "open", "closed"),
                                                     collapse = ", "), ")")
      }
      .bt_R2_unavailable(paste0("The diluted inclusion prior of the R-squared budget '", budget_name, "' is unavailable: ",
        "the gate of the term '", labels[[t]], "' is ", if(lost_open[[worst]]) "open" else "closed",
        " under the slab with the conditional probability 10^", format(branch[[worst]] / log(10), digits = 4), earlier,
        ", which a double probability of the sampler cannot represent. ",
        "Reduce 'dilution' or use less extreme inclusion probabilities."))
    }
    out[[t]] <- p
    mass <- prefix
  }

  out
}

# The starting rows of the chains (.bt_R2_core_inits()): the supported rows
# 'supported' (positive slab mass) whose open gates no other supported row
# contains, ordered by the number of open gates (largest first) and then by
# row code. A design whose full configuration is supported has this row
# alone; aliased terms give one row per maximal nonsingular set of them, so
# that chains spread over these rows show in the diagnostics whether they
# move between interchangeable configurations.
.bt_R2_dilution_maximal_rows <- function(G, supported){

  candidates <- supported[order(-rowSums(G)[supported], supported)]
  maximal <- integer()
  for(r in candidates){
    # (a row inside a larger supported row is inside a maximal one, which
    # this order finds first; row r has the code r - 1)
    if(!any(bitwAnd(r - 1L, maximal - 1L) == r - 1L)){
      maximal <- c(maximal, r)
    }
  }

  maximal
}

# The configuration table of a diluted budget: the K-column raw-gate matrix
# (gate 1 the lowest bit, gates in gates$gated order), log D, the log base
# law q0 (normalized, with the nonempty truncation of a spiked budget whose
# terms are all gated), the normalized log slab law, the conditional gate
# probabilities of the sampler, the starting rows of the chains and the
# provenance of the geometry. Refuses a law that numerical rank decisions leave
# undetermined (BayesTools_R2_dilution_ambiguous_rank; also a slab whose only
# supported configurations besides the singular ones are unresolved), a slab
# without a nonsingular configuration, a gated term that the slab never
# includes, and inclusion probabilities below the resolution of double
# probabilities. The reported ambiguity bounds the effect of the numerical
# rank decisions and of the determinant errors; the ordinary rounding of the
# normalization (about 1e-15) is not part of it.
.bt_R2_dilution_table <- function(budget, gates, design, X, omega, weights = NULL){

  K <- gates$K
  label <- function(term) gsub("__xXx__", ":", term, fixed = TRUE)
  geometry <- .bt_R2_dilution_bases(X, design$compulsory_columns, design$blocks, budget$name, design$intercept,
                                    weights)
  always <- K + seq_along(design$always_open)
  determinants <- .bt_R2_dilution_log_determinants(geometry, K, always)
  G <- determinants$gates
  colnames(G) <- gates$gated

  log_base <- .bt_R2_gate_log_configuration_probability(gates, G)
  if(gates$truncated){
    # normalized by the sum of the nonempty rows in log space: no row exceeds
    # probability 1 (1 - P(empty) can round below the largest row)
    log_base[rowSums(G) == 0] <- -Inf
    log_base <- log_base - .bt_R2_log_sum(log_base[rowSums(G) > 0])
  }
  resolved <- determinants$status == "resolved"
  open_terms <- function(r) label(c(gates$gated[G[r, ]], design$always_open))
  # log D is shifted by the largest one of the supported rows before the
  # exponent multiplies it (a common factor cancels; omega log D alone can
  # overflow); a positive row whose weight the doubles cannot carry is refused
  supported <- resolved & is.finite(log_base)
  shift <- if(any(supported)) max(determinants$log_D[supported]) else 0
  log_weight <- ifelse(resolved, log_base + omega * (determinants$log_D - shift), -Inf)
  lost <- which(supported & !is.finite(log_weight))
  if(length(lost) > 0L){
    .bt_R2_unavailable(paste0("The diluted inclusion prior of the R-squared budget '", budget$name, "' is unavailable: ",
      "the configuration with the terms ", paste0("'", open_terms(lost[[1L]]), "'", collapse = ", "), " has the ",
      "positive weight D^dilution with log D = ", format(determinants$log_D[[lost[[1L]]]] - shift, digits = 4),
      " (relative to the largest configuration) and 'dilution' = ", format(omega), ", which overflows the range of ",
      "double-precision numbers. Reduce 'dilution'."))
  }
  if(!any(is.finite(log_weight))){
    singular <- which(is.finite(log_base))
    unresolved <- singular[determinants$status[singular] == "unresolved"]
    if(length(unresolved) > 0L){
      # no resolved configuration carries mass, so the weights of the
      # unresolved ones are the whole law: not determined (ambiguity 1)
      .bt_R2_dilution_ambiguous(budget, design, geometry, determinants, unresolved[[which.max(log_base[unresolved])]],
                                open_terms, omega, 1)
    }
    .bt_R2_stop(paste0("The diluted inclusion prior of the R-squared budget '", budget$name, "' has no configuration ",
      "whose design blocks are linearly independent under its slab (e.g., ",
      paste0("'", open_terms(singular[[1L]]), "'", collapse = ", "), "). Remove or combine the aliased terms."))
  }
  log_Z <- .bt_R2_log_sum(log_weight[is.finite(log_weight)])
  log_slab <- log_weight - log_Z

  # the weights that numerical rank decisions leave undetermined, relative to
  # the resolved slab mass: a singular or unresolved configuration set to
  # D = 0 could have weight q0 * D_upper^omega (D_upper = 1 when unresolved),
  # and a resolved one has the error w (exp(omega r) - 1); in log space, so
  # that a large exponent gives a finite or infinite bound
  singular <- determinants$status %in% c("singular", "unresolved") & is.finite(log_base)
  erroneous <- resolved & is.finite(log_slab) & determinants$error > 0
  log_ambiguity <- rep(-Inf, length(log_slab))
  log_ambiguity[singular] <- log_base[singular] + omega * (determinants$upper[singular] - shift) - log_Z
  log_ambiguity[erroneous] <- log_slab[erroneous] + .bt_R2_log_expm1(omega * determinants$error[erroneous])
  ambiguity <- exp(.bt_R2_log_sum(log_ambiguity))
  if(ambiguity > .bt_R2_dilution_ambiguity_tolerance){
    .bt_R2_dilution_ambiguous(budget, design, geometry, determinants, which.max(log_ambiguity),
                              open_terms, omega, ambiguity)
  }
  .bt_R2_dilution_check_inclusion(budget, gates, design, G, log_slab)

  supported <- which(is.finite(log_slab))
  bases <- geometry$bases

  list(
    omega       = omega,
    gated       = gates$gated,
    always_open = design$always_open,
    gates       = G,
    log_D       = determinants$log_D,
    status      = determinants$status,
    error       = determinants$error,
    log_base    = log_base,
    log_slab    = log_slab,
    conditional = .bt_R2_dilution_conditionals(log_slab, K, budget$name, label(gates$gated)),
    starts      = .bt_R2_dilution_maximal_rows(G, supported),
    data_names  = rep(NA_character_, K),
    ambiguity   = ambiguity,
    geometry    = list(
      n                  = geometry$n,
      depth              = geometry$depth,
      compulsory_terms   = label(design$compulsory_terms),
      intercept          = design$intercept,
      compulsory_columns = colnames(X)[design$compulsory_columns],
      rank_compulsory    = geometry$rank_compulsory,
      kappa_compulsory   = geometry$kappa_compulsory,
      blocks             = data.frame(
        term    = label(names(bases)),
        columns = vapply(design$blocks, length, integer(1)),
        rank    = vapply(bases, `[[`, numeric(1), "rank"),
        kappa   = vapply(bases, `[[`, numeric(1), "kappa"),
        kappa_own = vapply(bases, `[[`, numeric(1), "kappa_own"),
        loading = vapply(bases, `[[`, numeric(1), "loading"),
        unresolved = vapply(bases, function(basis) length(basis$unresolved), integer(1)),
        open    = rep(c("gated", "always"), c(K, length(design$always_open))),
        row.names = NULL, stringsAsFactors = FALSE
      )
    )
  )
}

# The dilution of a budget at binding: the gate structure 'gates' with its
# configuration table (gates$dilution). Called by .bt_R2_bind_formula() for a
# budget with a positive exponent, with the row weights 'weights' of the
# budget (NULL for unweighted rows).
.bt_R2_dilution_bind <- function(budget, gates, budget_terms, prior_list, budgets, parameter,
                                 model_matrix, terms_indexes, model_terms, multiplier_context = NULL,
                                 weights = NULL){

  omega <- .bt_R2_budget_dilution(budget)
  if(is.null(gates) || gates$K == 0L){
    .bt_R2_stop(paste0("The R-squared budget '", budget$name, "' has 'dilution' = ", format(omega),
      " but no gated term in this formula, so there is nothing to dilute. Give the budget 'inclusion' gates ",
      "or set 'dilution' = 0."))
  }
  design <- .bt_R2_dilution_design(budget, gates, budget_terms, prior_list, budgets, terms_indexes, model_terms,
                                   multiplier_context)
  X <- unclass(as.matrix(model_matrix))
  attr(X, "assign") <- NULL
  attr(X, "contrasts") <- NULL
  large <- gates$K > .bt_R2_dilution_max_gates
  table <- if(large){
    .bt_R2_large_geometry(budget, gates, design, X, parameter, omega, weights)
  }else{
    .bt_R2_dilution_table(budget, gates, design, X, omega, weights)
  }
  # (the laws of the character multipliers, which a rebuild of the fitted
  # design replays: .bt_R2_dilution_multiplier_context())
  if(!is.null(design$multipliers)){
    table$multipliers <- design$multipliers
  }
  if(!large && gates$K > 1L){
    table$data_names[-1L] <- paste0(parameter, "_", budget$name, "_gate_slab", seq_len(gates$K)[-1L])
  }
  gates$dilution <- table

  gates
}

# The names of the generated constants of the diluted budgets of a bound
# prior list (named by their budget), which the fit-wide node clash check
# owns with the formula parameter.
.bt_R2_dilution_constant_names <- function(prior_list){

  names <- lapply(prior_list[vapply(prior_list, is.prior.R2_budget, logical(1))], function(core){
    table <- core$gates$dilution
    if(is.null(table) || core$gates$K < 2L || !is.null(.bt_fi_info(core))) return(character())
    if(.bt_R2_large_dilution(core$gates)){
      return(stats::setNames(table$data_names, rep(core$name, length(table$data_names))))
    }
    stats::setNames(table$data_names[-1L], rep(core$name, core$gates$K - 1L))
  })
  constants <- names(.bt_fi_constants(prior_list))
  c(character(), unlist(unname(names)),
    if(length(constants)) stats::setNames(constants, rep("formula inclusion", length(constants))))
}

# The JAGS data of the diluted budgets of a bound prior list (names without
# the parameter prefix): the conditional gate probabilities under the slab,
# one vector per gate after the first, added to the formula data 'data'
# (their names must be free).
.bt_R2_dilution_jags_data <- function(data, prior_list, parameter){

  taken <- c(names(data), paste0(parameter, "_", names(prior_list)))
  for(core in prior_list[vapply(prior_list, is.prior.R2_budget, logical(1))]){
    table <- core$gates$dilution
    if(is.null(table)){
      next
    }
    large <- .bt_R2_large_dilution(core$gates)
    if(large) constants <- list(table$owner, table$gram, 0)
    for(t in if(large) seq_along(constants) else seq_len(core$gates$K)[-1L]){
      name <- table$data_names[[t]]
      if(name %in% taken){
        .bt_R2_stop(paste0("The constants of the diluted R-squared budget '", core$name, "' would be named '", name,
          "', which the formula already uses; rename the budget."))
      }
      data[[name]] <- if(large) constants[[t]] else table$conditional[[t]]
    }
  }
  data
}

# The generated constants of the diluted budgets of the formulas of a fit
# ('formula_output' of JAGS_fit(), named by formula parameter) must name
# nothing else that the compiled model defines or reads: the output (linear
# predictor) or the data of another formula, the model 'data', the node of
# an entry of the model's 'prior_list' (the root of its name: an entry
# 'name[1]' is emitted as an element of the node 'name'), or an identifier of
# the user's 'model_syntax' (its data and model blocks, before the formula
# syntax is added). Otherwise JAGS merges an identical datum silently,
# observes a node of the user's model at the constants, lets the model read
# them, or fails at compilation. (.bt_R2_dilution_jags_data() checks the
# formula's own data and prior names, and .bt_check_formula_node_clashes()
# the coefficient nodes of the formulas and the unindexed 'prior_list'
# names.) A clash with a name of the user (the model 'data', a 'prior_list'
# entry, the model syntax) also carries the class of the generated-node check
# (.bt_generated_node_name_stop()).
.bt_R2_dilution_check_fit_names <- function(formula_output, data, model_syntax, prior_list = NULL){

  syntax_names <- unique(.bt_sampler_tokens(model_syntax))
  prior_names  <- names(prior_list)
  prior_roots  <- trimws(.bt_jags_parameter_base(prior_names))
  for(parameter in names(formula_output)){
    constants <- .bt_R2_dilution_constant_names(formula_output[[parameter]][["prior_list"]])
    others <- setdiff(names(formula_output), parameter)
    for(i in seq_along(constants)){
      name <- constants[[i]]
      data_owner <- others[vapply(others, function(other) name %in% names(formula_output[[other]][["data"]]), logical(1))]
      prior_owner <- prior_names[prior_roots == name]
      user <- NULL
      collision <- if(name %in% others){
        paste0("is the output of the formula '", name, "'")
      }else if(length(data_owner) > 0L){
        paste0("the data of the formula '", data_owner[[1L]], "' already use")
      }else if(name %in% names(data)){
        user <- list(name = name, source = "data")
        "the model 'data' already use"
      }else if(length(prior_owner) > 0L){
        user <- list(name = prior_owner[[1L]], source = "prior_list")
        paste0("the 'prior_list' entry '", prior_owner[[1L]], "' already defines")
      }else if(name %in% syntax_names){
        user <- list(name = name, source = "syntax")
        "the model syntax already defines or reads"
      }
      if(!is.null(collision)){
        message <- paste0("The constants of the diluted R-squared budget '", names(constants)[[i]], "' of the formula '",
          parameter, "' would be named '", name, "', which ", collision, "; rename the budget.")
        if(is.null(user)){
          .bt_R2_stop(message)
        }
        .bt_generated_node_name_stop(message, name = user$name, source = user$source,
          owner = paste0("the diluted R-squared budget '", names(constants)[[i]], "' of the formula '", parameter,
                         "' (its constants)"),
          class = c("BayesTools_R2_invalid", "BayesTools_R2_condition"))
      }
    }
  }

  invisible(TRUE)
}

# ---------------------------------------------------------------------------
# The sampler and the prior laws of a diluted core.

# The probability of gate t of a diluted core in JAGS: under the slab its
# conditional given the earlier gates (a constant for gate 1, otherwise the
# data vector indexed by 1 + the code of the earlier gates); under the spike
# the existing expression 'base' of the undiluted law.
.bt_R2_dilution_gate_syntax <- function(core, nodes, t, base){

  table <- core$gates$dilution
  slab <- if(t == 1L){
    .JAGS_prior_number(table$conditional[[1L]])
  }else{
    earlier <- seq_len(t - 1L)
    index <- paste0(ifelse(earlier == 1L, "", paste0(.JAGS_prior_number(2^(earlier - 1)), " * ")), nodes$gates[earlier])
    paste0(table$data_names[[t]], "[1 + ", paste(index, collapse = " + "), "]")
  }
  if(is.null(core$gates$spike)){
    return(slab)
  }

  paste0(nodes$indicator, " * ", slab, " + (1 - ", nodes$indicator, ") * (", base, ")")
}

# The joint rows (B, G) of a diluted core with their log probabilities and
# probabilities and the realized open flags of the terms (B times the gate; B
# for an ungated term). A row has positive mass when its log probability is
# finite (its probability can underflow under a tiny spike-on probability).
.bt_R2_dilution_joint_rows <- function(core){

  table <- core$gates$dilution
  on <- if(is.null(core$gates$spike)) 1 else core$gates$spike$p
  G <- table$gates
  B <- rep(1, nrow(G))
  log_prob <- log(on) + table$log_slab
  if(!is.null(core$gates$spike)){
    B <- c(rep(0, nrow(G)), B)
    # (the closed side of the spike law as its own closed form)
    log_prob <- c(.bt_R2_log_closed(on, .bt_R2_spike_off(core$gates)) + table$log_base, log_prob)
    G <- rbind(G, G)
  }
  open <- vapply(core$terms, function(term){
    gate <- core$term_gate[[term]]
    B * (if(gate > 0L) G[, gate] else 1)
  }, numeric(nrow(G)))

  list(B = B, G = G, log_prob = log_prob, prob = exp(log_prob),
       open = matrix(open, nrow = nrow(G), dimnames = list(NULL, core$terms)))
}

# The joint rows (of .bt_R2_dilution_joint_rows()) in the pattern 'flags'
# (open flags of core terms) and 'total' (the budget-on flag, NA when it is
# not labelled).
.bt_R2_dilution_pattern_rows <- function(rows, flags, total = NA){

  keep <- rep(TRUE, length(rows$log_prob))
  for(term in names(flags)){
    keep <- keep & rows$open[, term] == as.numeric(flags[[term]])
  }
  if(!is.na(total)){
    keep <- keep & (rowSums(rows$open) > 0) == total
  }
  keep
}

# The log probability of a pattern of a diluted core, summed over its joint
# rows in log space (-Inf for an impossible pattern).
.bt_R2_dilution_pattern_log_mass <- function(core, flags, total = NA){

  if(.bt_R2_large_dilution(core$gates)){
    return(.bt_R2_large_pattern(core, flags, total)$log_mass)
  }
  rows <- .bt_R2_dilution_joint_rows(core)
  log_prob <- rows$log_prob[.bt_R2_dilution_pattern_rows(rows, flags, total)]
  if(length(log_prob) == 0L) -Inf else .bt_R2_log_sum(log_prob)
}

# The states of .bt_R2_core_states() from the configuration table: every
# slab configuration (restricted by 'fixed' and the condition pattern) is
# weighted by its tilted probability before the states are aggregated by the
# key of .bt_R2_states_merge(). The spike-off and slab-empty masses stay
# separate, and the rows are normalized by the log probability 'log_mass' of
# the pattern (0 without one) in log space before they are exponentiated: a
# subnormal or underflowing pattern probability with a finite logarithm keeps
# finite normalized states.
.bt_R2_dilution_core_states <- function(core, fixed, target, concentrations, allow, log_mass){

  if(.bt_R2_large_dilution(core$gates)){
    return(.bt_R2_large_states(core, fixed, target, concentrations, allow, log_mass))
  }
  gates <- core$gates
  table <- gates$dilution
  shared <- identical(gates$law$type, "shared")
  on <- if(is.null(gates$spike)) 1 else gates$spike$p
  G <- table$gates
  keep <- rep(TRUE, nrow(G))
  # (as in the forward pass, 'fixed' restricts the gated terms only)
  for(term in names(fixed)[core$term_gate[names(fixed)] > 0L]){
    keep <- keep & G[, core$term_gate[[term]]] == fixed[[term]]
  }
  term_alpha <- vapply(core$terms, function(term){
    if(concentrations && !identical(term, target)) .bt_R2_core_term_alpha(core, term) else 0
  }, numeric(1))
  term_units <- vapply(core$terms, function(term) sum(core$unit_term == term), numeric(1))
  open <- vapply(core$terms, function(term){
    gate <- core$term_gate[[term]]
    if(gate > 0L) as.numeric(G[, gate]) else rep(1, nrow(G))
  }, numeric(nrow(G)))
  open <- matrix(open, nrow = nrow(G))[keep, , drop = FALSE]
  prob <- exp(log(on) + table$log_slab[keep] - log_mass)
  states <- list(
    s     = if(shared) rowSums(G[keep, , drop = FALSE]) else rep(0, sum(keep)),
    A     = as.vector(open %*% term_alpha),
    units = pmin(2, as.vector(open %*% term_units)),
    terms = pmin(2, rowSums(open)),
    prob  = prob
  )
  empty <- states$terms == 0
  empty_mass <- sum(prob[empty])
  states <- .bt_R2_states_merge(lapply(states, function(x) x[!empty & prob > 0]), shared, core)
  keep <- rep(allow[["on"]], length(states$prob))

  list(
    A     = states$A[keep],
    units = states$units[keep],
    terms = states$terms[keep],
    s     = states$s[keep],
    prob  = states$prob[keep],
    empty = if(allow[["empty"]]) empty_mass else 0,
    off   = if(allow[["off"]]) exp(.bt_R2_log_closed(on, .bt_R2_spike_off(gates)) - log_mass) else 0
  )
}

# Prior draws of the budget indicator and the raw gates of a diluted core,
# in the order of its sampler: the spike first, then each gate given the
# earlier ones with the slab conditional (or the base law under the spike).
.bt_R2_dilution_gate_draws <- function(core, n){

  if(.bt_R2_large_dilution(core$gates)) return(.bt_R2_large_draws(core, n))
  gates <- core$gates
  nodes <- .bt_R2_core_nodes(core)
  out <- list()
  indicator <- rep(1, n)
  if(!is.null(gates$spike)){
    inclusion <- if(identical(gates$spike$type, "beta")) stats::rbeta(n, gates$spike$a, gates$spike$b) else rep(gates$spike$p, n)
    indicator <- stats::rbinom(n, 1, inclusion)
    if(!is.null(nodes$inclusion)) out[[nodes$inclusion]] <- inclusion
  }
  g <- matrix(0, n, gates$K)
  code <- rep(0, n)
  for(t in seq_len(gates$K)){
    s <- if(t == 1L) rep(0, n) else rowSums(g[, seq_len(t - 1L), drop = FALSE])
    g[, t] <- stats::rbinom(n, 1, .bt_R2_gate_probability(gates, t, s, prefix = code, indicator = indicator))
    code <- code + g[, t] * 2^(t - 1)
  }

  list(g = g, indicator = indicator, out = out)
}

# Prior draws of a diluted core conditioned on its pattern: the joint rows
# of the pattern sampled directly with their probabilities (a Beta inclusion
# of the spike drawn given the indicator).
.bt_R2_dilution_pattern_draws <- function(core, n){

  if(.bt_R2_large_dilution(core$gates)){
    state <- .bt_R2_large_draws(core, n)
    return(.bt_R2_core_draws_given(core, n, state$g, state$indicator, state$out))
  }
  pattern <- core$pattern
  free <- core
  free$pattern <- NULL
  rows <- .bt_R2_dilution_joint_rows(free)
  keep <- .bt_R2_dilution_pattern_rows(rows, pattern$flags, pattern$total)
  candidates <- which(keep & is.finite(rows$log_prob))
  if(length(candidates) == 0L){
    .bt_R2_unavailable("The condition event of the R-squared budget has prior probability zero; it has no draws.",
      class = "BayesTools_R2_density_unavailable")
  }
  # the candidate rows normalized in log space (a tiny spike-on probability
  # must not underflow a well-defined conditional)
  weights <- exp(rows$log_prob[candidates] - max(rows$log_prob[candidates]))
  picked <- candidates[sample.int(length(candidates), n, replace = TRUE, prob = weights)]
  indicator <- rows$B[picked]
  out <- list()
  spike <- free$gates$spike
  if(identical(spike$type, "beta")){
    out[[.bt_R2_core_nodes(free)$inclusion]] <- stats::rbeta(n, spike$a + indicator, spike$b + 1 - indicator)
  }

  .bt_R2_core_draws_given(free, n, matrix(as.numeric(rows$G[picked, , drop = FALSE]), nrow = n), indicator, out)
}

# The prior law of the shared inclusion rate of a diluted core: the mixture
# over the joint rows of Beta(a + |G|, b + K - |G|), the base size law with
# the weight of the spike and the tilted one with the weight of the slab.
.bt_R2_dilution_rate_law <- function(core){

  law <- core$gates$law
  K <- core$gates$K
  weights <- if(.bt_R2_large_dilution(core$gates)){
    .bt_R2_large_rate_weights(core)
  }else{
    rows <- .bt_R2_dilution_joint_rows(core)
    size <- rowSums(rows$G)
    vapply(0:K, function(k) sum(rows$prob[size == k]), numeric(1))
  }
  .bt_R2_mixture(lapply(0:K, function(k) prior("beta", list(alpha = law$a + k, beta = law$b + K - k))),
                 weights, rep(FALSE, K + 1L))
}

# Marginal probabilities of a diluted core (as .bt_R2_gate_marginals()).
.bt_R2_dilution_marginals <- function(gates, budget_terms){

  if(.bt_R2_large_dilution(gates)) return(.bt_R2_large_marginals(gates, budget_terms))
  table <- gates$dilution
  on <- if(is.null(gates$spike)) 1 else gates$spike$p
  off <- .bt_R2_spike_off(gates)
  slab <- exp(table$log_slab)
  # (each side summed from the configuration table, never as a complement,
  # and divided by the sum of both sides: the rounded sum of the normalized
  # rows can exceed 1, the pair cannot)
  open <- stats::setNames(rep(on, length(budget_terms)), budget_terms)
  closed <- stats::setNames(rep(off, length(budget_terms)), budget_terms)
  open_slab <- colSums(table$gates * slab)
  closed_slab <- colSums((1 - table$gates) * slab)
  open[gates$gated] <- on * (open_slab / (open_slab + closed_slab))
  closed[gates$gated] <- off + on * (closed_slab / (open_slab + closed_slab))
  empty <- rowSums(table$gates) == 0
  if(gates$all_gated && is.null(gates$spike)){
    nonempty <- sum(slab[!empty])
    budget <- nonempty / (nonempty + sum(slab[empty]))
    null <- sum(slab[empty]) / (nonempty + sum(slab[empty]))
  }else{
    budget <- on
    null <- off
  }

  list(budget = budget, null = .bt_R2_closed_probability(budget, null), open = open,
       closed = .bt_R2_closed_probability(open, closed))
}

# Whether the term 'term' of a diluted core can be the only open term, and
# whether it can be open with another term (the share's atom at one and its
# continuous part), from the supported configurations.
.bt_R2_dilution_share_support <- function(core, term){

  states <- .bt_R2_core_term_states(core, term)$open
  list(alone = any(states$terms == 1 & states$prob > 0), shared = any(states$terms > 1 & states$prob > 0))
}

# The prior mean of a term of a diluted core: zero when the second Beta shape
# of the total exceeds 1/2 in every supported configuration where the term is
# open (NaN otherwise; zero for a term that is never open).
.bt_R2_dilution_term_mean <- function(prior){

  core <- prior$core
  states <- .bt_R2_core_term_states(core, prior$term)$open
  supported <- states$prob > 0
  if(!any(supported)){
    return(0)
  }
  b <- .bt_R2_core_state_shapes(core, states$A[supported] + .bt_R2_core_term_alpha(core, prior$term))$b
  if(all(b > 1 / 2)) 0 else NaN
}

# Whether a gate of a diluted core is structurally constant: the joint rows
# with positive probability all have it open or all have it closed.
.bt_R2_dilution_structural_gates <- function(core){

  if(.bt_R2_large_dilution(core$gates)) return(rep(FALSE, core$gates$K))
  rows <- .bt_R2_dilution_joint_rows(core)
  G <- rows$G[is.finite(rows$log_prob), , drop = FALSE]
  apply(G, 2L, all) | !apply(G, 2L, any)
}
