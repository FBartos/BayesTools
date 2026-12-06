# Design-based dilution of the inclusion gates of an R-squared budget.
#
# With 'dilution' = omega > 0 the raw gates G of a budget (in gates$gated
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
# formula, with at most .bt_R2_dilution_max_gates gated terms.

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
# (present in every configuration with an uncertain coefficient) or "owner"
# (structurally zero with a probability strictly between 0 and 1: another
# inclusion owner). Presence follows the structural components: an all-zero
# point, a zero multiplier or a spike-and-slab whose slab is zero closes the
# term, nonzero components keep it present. The role of the coefficient is
# combined with the law of its multiplier (.bt_R2_dilution_multiplier_law(),
# in the compilation context 'context'): a number or a constant node keeps
# it, an uncertain nonzero multiplier makes a constant coefficient
# compulsory, a multiplier that can be zero makes the term an inclusion
# owner. A multiplier whose law is not established leaves the role
# "undecided" (with the attributes 'multiplier' and 'reason'), which the
# design refuses (.bt_R2_dilution_design()). Without a context (the roles of
# nested priors) a character multiplier keeps the role of earlier versions.
.bt_R2_dilution_prior_role <- function(prior, context = NULL){

  # (a multiplier written as the text of a number is that number)
  multiplier <- .bt_formula_multiplier_value(attr(prior, "multiply_by", exact = TRUE))
  law <- if(is.null(multiplier)){
    list(law = "none")
  }else if(is.numeric(multiplier)){
    list(law = if(length(multiplier) > 0L && all(multiplier == 0)) "zero" else "constant")
  }else if(is.null(context)){
    list(law = "legacy")
  }else{
    .bt_R2_dilution_multiplier_law(multiplier, context)
  }
  if(identical(law$law, "zero") || .bt_R2_is_exclusion_prior(prior)){
    return("zero")
  }
  attr(prior, "multiply_by") <- NULL
  role <- .bt_R2_dilution_coefficient_role(prior)
  switch(
    law$law,
    uncertain = ,
    legacy    = if(identical(role, "constant")) "compulsory" else role,
    owner     = if(identical(role, "zero")) "zero" else "owner",
    undecided = if(identical(role, "zero")) "zero" else
      structure("undecided", multiplier = multiplier, reason = law$reason),
    role
  )
}

# The role of the coefficient of a prior without a multiplier (.bt_R2_dilution_prior_role()).
.bt_R2_dilution_coefficient_role <- function(prior){

  if(.bt_R2_is_exclusion_prior(prior)){
    return("zero")
  }
  if(is.prior.ordered(prior)){
    # the total of an ordered factor carries its structural zero
    total <- .bt_R2_dilution_coefficient_role(prior$total)
    return(if(total %in% c("zero", "owner")) total else "compulsory")
  }
  if(is.prior.spike_and_slab(prior)){
    p <- .get_spike_and_slab_inclusion_state(prior)
    if(isTRUE(p == 0)){
      return("zero")
    }
    slab <- .bt_R2_dilution_coefficient_role(.get_spike_and_slab_variable(prior))
    # a structurally zero slab is zero in either state
    return(if(isTRUE(p == 1) || identical(slab, "zero")) slab else "owner")
  }
  if(is.prior.mixture(prior)){
    components <- lapply(.posterior_support_positive_prior_indices(prior), function(i) prior[[i]])
    zero <- vapply(components, .bt_R2_is_exclusion_prior, logical(1))
    if(all(zero)){
      return("zero")
    }
    # a mixture of nonzero components is uncertain and always present
    return(if(any(zero)) "owner" else "compulsory")
  }
  if(is.prior.point(prior)){
    # an expression location makes the coefficient uncertain
    return(if(.is_prior_expression(prior)) "compulsory" else "constant")
  }

  "compulsory"
}

# The law of the character multiplier 'multiplier' of a formula term in the
# compilation context 'context' (.bt_R2_dilution_multiplier_context()), which
# decides the role of the term (.bt_R2_dilution_prior_role()):
# list(law = "zero", "constant", "uncertain" (zero with probability zero),
# "owner" (zero with positive probability), "undecided" or "legacy", value =
# <the constant>, reason = <why it is undecided>), from the law of its value
# (.bt_R2_multiplier_state()). A node that a declared prior of the fit owns
# has the law of that prior or of the node it generates; a node that is an
# observed scalar of the model data is that number; an expression has the law
# that its operations establish from those of its nodes. Undecided: a node
# that is neither declared nor data, a datum that is not one observed number
# (a missing value is a parameter in JAGS), a node whose prior does not
# establish whether it can be zero, an expression whose law is not
# established (as "max(0, sigma - 1)"), and in JAGS_formula() alone, which
# knows neither the model data nor the priors of the fit, a node that its
# formula does not declare. A rebuild of a fitted design replays the laws its
# dilution tables recorded ('stored'); a rebuild of a design saved before they
# were recorded keeps the role of the earlier versions ("legacy").
.bt_R2_dilution_multiplier_law <- function(multiplier, context){

  if(isTRUE(context$legacy)){
    return(list(law = "legacy"))
  }
  if(!is.null(context$stored)){
    stored <- context$stored[[multiplier]]
    return(if(!is.null(stored)) stored else list(law = "undecided", reason = "not a multiplier of the fitted model"))
  }
  node <- !.bt_formula_multiplier_is_expression(multiplier)
  state <- if(node){
    .bt_R2_multiplier_node_state(trimws(multiplier), context)
  }else{
    .bt_R2_multiplier_state(str2lang(multiplier), context)
  }
  if(!is.null(state$value)){
    return(if(state$value == 0) list(law = "zero", value = 0) else list(law = "constant", value = state$value))
  }
  if(isFALSE(state$zero)){
    return(list(law = "uncertain"))
  }
  if(isTRUE(state$zero)){
    return(list(law = "owner"))
  }
  reason <- if(node){
    state$undecided[[1L]]
  }else if(length(state$undecided) > 0L){
    paste0("an expression of ", paste0("'", names(state$undecided), "', which is ", state$undecided,
                                      collapse = ", and of "))
  }else{
    "an expression whose value the laws of its nodes do not establish to be nonzero or to be zero"
  }

  list(law = "undecided", reason = reason)
}

# The law of the value of the parsed multiplier expression 'expr' in the
# compilation context 'context', as list(value = <the number when it is
# constant>, bounds = <a closed interval that holds every value>, zero =
# <whether it is zero with positive probability: TRUE, FALSE, or NA when not
# established>, atomless = <TRUE when it has no point mass at any value>,
# undecided = <why the law of a node is not established, named by the node>).
# Numbers and nodes have the laws of .bt_R2_multiplier_node_state(); the
# operations combine them by rules that hold whatever the dependence between
# their operands: a product is zero exactly when a factor is, a quotient has
# the zero mass of its numerator (its denominator must not be zero), a sum is
# not zero when its bounds exclude zero or when it adds a nonzero constant to
# an atom-free value, exp() is positive, and sqrt(), abs() and powers with a
# constant exponent are zero exactly where their operand is. Any other
# operation, and one outside the domain where these rules hold, is not
# established.
.bt_R2_multiplier_state <- function(expr, context){

  unknown <- function(undecided = character()){
    list(value = NULL, bounds = c(-Inf, Inf), zero = NA, atomless = NA, undecided = undecided)
  }
  if(is.numeric(expr) && length(expr) == 1L){
    return(.bt_R2_multiplier_constant(expr))
  }
  if(is.symbol(expr) || (is.call(expr) && identical(expr[[1L]], as.name("[")))){
    return(.bt_R2_multiplier_node_state(gsub("[[:space:]]", "", paste(deparse(expr), collapse = "")), context))
  }
  if(!is.call(expr) || !is.symbol(expr[[1L]])){
    return(unknown())
  }
  operation <- as.character(expr[[1L]])
  args <- lapply(as.list(expr)[-1L], .bt_R2_multiplier_state, context = context)
  undecided <- unlist(lapply(args, `[[`, "undecided"))
  undecided <- undecided[!duplicated(names(undecided))]
  arity <- c("(" = 1L, "exp" = 1L, "sqrt" = 1L, "abs" = 1L, "*" = 2L, "/" = 2L, "^" = 2L, "pow" = 2L,
             "+" = 2L, "-" = 2L)
  if(operation %in% c("+", "-") && length(args) == 1L){
    arity[[operation]] <- 1L
  }
  if(!operation %in% names(arity) || length(args) != arity[[operation]]){
    return(unknown(undecided))
  }
  if(operation == "pow"){
    operation <- "^"
  }
  values <- lapply(args, `[[`, "value")
  if(operation != "(" && !any(vapply(values, is.null, logical(1)))){
    # (an operation of constants is their constant)
    return(.bt_R2_multiplier_constant(do.call(operation, values)))
  }
  a <- args[[1L]]
  b <- if(length(args) == 2L) args[[2L]]
  state <- switch(
    operation,
    "(" = a,
    "+" = if(is.null(b)) a else .bt_R2_multiplier_sum(a, b),
    "-" = if(is.null(b)) .bt_R2_multiplier_negate(a) else .bt_R2_multiplier_sum(a, .bt_R2_multiplier_negate(b)),
    "*" = .bt_R2_multiplier_product(a, b),
    "/" = if(isFALSE(b$zero)) .bt_R2_multiplier_product(a, .bt_R2_multiplier_reciprocal(b)),
    "exp" = list(value = NULL, bounds = exp(a$bounds), zero = FALSE, atomless = a$atomless),
    "sqrt" = if(a$bounds[[1L]] >= 0) list(value = NULL, bounds = sqrt(a$bounds), zero = a$zero, atomless = a$atomless),
    "abs" = list(value = NULL, zero = a$zero, atomless = a$atomless,
                 bounds = if(a$bounds[[1L]] <= 0 && a$bounds[[2L]] >= 0) c(0, max(abs(a$bounds))) else sort(abs(a$bounds))),
    "^" = .bt_R2_multiplier_power(a, b)
  )
  if(is.null(state)){
    return(unknown(undecided))
  }
  state$undecided <- undecided

  state
}

# The law of the number 'value' (.bt_R2_multiplier_state()); one that is not
# finite is not established.
.bt_R2_multiplier_constant <- function(value){

  if(length(value) == 1L && is.finite(value)){
    list(value = as.numeric(value), bounds = c(value, value), zero = value == 0, atomless = FALSE,
         undecided = character())
  }else{
    list(value = NULL, bounds = c(-Inf, Inf), zero = NA, atomless = NA, undecided = character())
  }
}

# The law of the node 'node' of a multiplier (.bt_R2_multiplier_state()): of
# the declared prior of the fit that owns it or of the node that prior
# generates (.bt_prior_node_owner(); atom-free when it is a continuous scalar
# prior, .bt_random_effect_continuous_prior()), or the observed number of the
# model data; undecided otherwise, with why.
.bt_R2_multiplier_node_state <- function(node, context){

  undecided <- function(reason){
    list(value = NULL, bounds = c(-Inf, Inf), zero = NA, atomless = NA, undecided = stats::setNames(reason, node))
  }
  owner <- .bt_prior_node_owner(node, context$prior_list)
  if(!is.null(owner)){
    support <- .bt_prior_node_support(owner)
    if(!is.null(support) && identical(support$type, "points") && length(support$points) == 1L){
      return(.bt_R2_multiplier_constant(support$points))
    }
    zero <- .bt_random_effect_node_zero_mass(owner)
    if(is.na(zero)){
      return(undecided("a node whose prior does not establish whether it can be zero"))
    }
    atomless <- identical(owner$kind, "prior") && .bt_random_effect_continuous_prior(owner$prior)
    return(list(value = NULL, bounds = if(is.null(support)) c(-Inf, Inf) else support$bounds, zero = zero,
                atomless = if(atomless) TRUE else NA, undecided = character()))
  }
  if(is.null(context$data)){
    return(undecided(paste0("not declared by this formula, and JAGS_formula() alone does not know the model ",
                            "data and priors of the fit")))
  }
  base <- .bt_jags_parameter_base(node)
  if(!base %in% names(context$data)){
    return(undecided("neither a parameter with a declared prior nor model data"))
  }
  value <- .bt_jags_data_element(context$data[[base]], .bt_jags_node_index(node))
  if(is.null(value)){
    return(undecided("model data that is not one observed number"))
  }

  .bt_R2_multiplier_constant(value)
}

.bt_R2_multiplier_negate <- function(a){

  a$value <- if(!is.null(a$value)) -a$value
  a$bounds <- rev(-a$bounds)
  a
}

.bt_R2_multiplier_sum <- function(a, b){

  bounds <- a$bounds + b$bounds
  bounds[is.nan(bounds)] <- c(-Inf, Inf)[is.nan(bounds)]
  excludes_zero <- bounds[[1L]] > 0 || bounds[[2L]] < 0
  # (a constant shifts the other term: zero where it is, atom-free when it is)
  shifted <- if(!is.null(a$value)) list(constant = a$value, other = b) else
    if(!is.null(b$value)) list(constant = b$value, other = a)
  zero <- if(excludes_zero){
    FALSE
  }else if(!is.null(shifted) && shifted$constant == 0){
    shifted$other$zero
  }else if(!is.null(shifted) && isTRUE(shifted$other$atomless)){
    FALSE
  }else NA

  list(value = NULL, bounds = bounds, zero = zero, atomless = if(!is.null(shifted)) shifted$other$atomless else NA)
}

.bt_R2_multiplier_product <- function(a, b){

  if(isTRUE(a$value == 0) || isTRUE(b$value == 0)){
    return(.bt_R2_multiplier_constant(0))
  }
  ends <- c(a$bounds[[1L]] * b$bounds, a$bounds[[2L]] * b$bounds)
  ends[is.nan(ends)] <- 0
  zero <- if(isTRUE(a$zero) || isTRUE(b$zero)) TRUE else if(isFALSE(a$zero) && isFALSE(b$zero)) FALSE else NA
  # (a nonzero constant factor keeps the other factor atom-free)
  atomless <- if(!is.null(a$value)) b$atomless else if(!is.null(b$value)) a$atomless else NA

  list(value = NULL, bounds = range(ends), zero = zero, atomless = atomless)
}

# The reciprocal of a value that is zero with probability zero.
.bt_R2_multiplier_reciprocal <- function(a){

  list(value = if(!is.null(a$value)) 1 / a$value, zero = FALSE, atomless = a$atomless,
       bounds = if(a$bounds[[1L]] > 0 || a$bounds[[2L]] < 0) sort(1 / a$bounds) else c(-Inf, Inf))
}

# A power with a constant exponent, or of a positive constant; NULL outside
# the domain where its law is established (a negative base with a fractional
# exponent, a negative exponent of a value that can be zero).
.bt_R2_multiplier_power <- function(a, b){

  if(is.null(b$value)){
    # (a positive constant to an uncertain power is positive)
    return(if(!is.null(a$value) && a$value > 0){
      list(value = NULL, bounds = sort(a$value^b$bounds), zero = FALSE, atomless = if(a$value != 1) b$atomless else NA)
    })
  }
  p <- b$value
  if(p == 0){
    return(.bt_R2_multiplier_constant(1))
  }
  integer <- p == round(p)
  if((!integer && a$bounds[[1L]] < 0) || (p < 0 && !isFALSE(a$zero))){
    return(NULL)
  }
  around_zero <- a$bounds[[1L]] < 0 && a$bounds[[2L]] > 0
  ends <- a$bounds^p
  bounds <- if(around_zero && p > 0 && p %% 2 == 0){
    c(0, max(ends))
  }else if(around_zero && p < 0){
    if(p %% 2 == 0) c(0, Inf) else c(-Inf, Inf)
  }else sort(ends)

  list(value = NULL, bounds = bounds, zero = if(p > 0) a$zero else FALSE, atomless = a$atomless)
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

# The compilation context of the multiplier laws of a formula: the priors of
# the fit that can own a multiplier node ('prior_list'), the model data
# ('data', NULL when unknown: JAGS_formula() alone), and for a rebuild of a
# fitted design the laws recorded at the fit ('stored', or 'legacy' when the
# design recorded none).
.bt_R2_dilution_multiplier_context <- function(prior_list, data, rebuild = NULL){

  if(!is.null(rebuild)){
    stored <- rebuild$R2_dilution_multipliers
    return(list(stored = stored, legacy = is.null(stored)))
  }

  list(prior_list = prior_list, data = data)
}

# The multiplier laws that the dilution tables of the bound prior list
# 'prior_list' (of a fitted design) recorded, as one list named by
# multiplier; NULL when a table recorded none (a design saved before they
# were recorded) or there is no diluted budget.
.bt_R2_dilution_recorded_multipliers <- function(prior_list){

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
# indices of the model matrix. Refuses another inclusion owner of the formula
# and a term whose multiplier has no established law in the compilation
# context 'context' (.bt_R2_dilution_prior_role()); 'multipliers' records the
# laws of the character multipliers that decided a role.
.bt_R2_dilution_design <- function(budget, gates, budget_terms, prior_list, budgets,
                                   terms_indexes, model_terms, context = NULL){

  spiked <- !is.null(gates$spike)
  label <- function(term) gsub("__xXx__", ":", term, fixed = TRUE)
  columns_of <- function(term) which(terms_indexes == match(term, model_terms))
  compulsory <- character()
  always_open <- character()
  intercept <- FALSE
  owners <- character()
  multipliers <- list()
  for(term in model_terms){
    prior <- prior_list[[term]]
    if(identical(term, "intercept")){
      # a nondegenerate intercept (a spike-and-slab one included) is present in
      # every configuration; a known constant contributes no direction
      intercept <- !.bt_R2_dilution_prior_role(prior) %in% c("zero", "constant")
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
    role <- .bt_R2_dilution_prior_role(prior, context)
    multiplier <- .bt_formula_multiplier_value(attr(prior, "multiply_by", exact = TRUE))
    if(identical(as.vector(role), "undecided")){
      .bt_R2_unavailable(paste0(
        "Dilution of the R-squared budget '", budget$name, "' needs to know whether the term '", label(term),
        "' can be exactly zero, but its multiplier '", attr(role, "multiplier"), "' ('multiply_by') is ",
        attr(role, "reason"), ". Give the multiplier as one number, as a parameter with a declared prior, or as ",
        "model data of JAGS_fit(); or set 'dilution' = 0."))
    }
    law <- NULL
    if(is.character(multiplier) && !is.null(context) && !isTRUE(context$legacy)){
      law <- multipliers[[multiplier]] <- .bt_R2_dilution_multiplier_law(multiplier, context)
    }
    if(identical(role, "owner")){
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
    multipliers        = if(!is.null(context) && !isTRUE(context$legacy)) multipliers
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
.bt_R2_dilution_bases <- function(X, compulsory, blocks, budget_name, center){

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
      M <- sweep(M, 2L, colMeans(M))
      M <- sweep(M, 2L, colMeans(M))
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
    s <- svd(project_out(M), nu = min(dim(M)), nv = 0L)
    kept <- s$d > cut * loading
    unresolved <- !kept & s$d > cut
    if(!any(kept | unresolved)){
      .bt_R2_dilution_absorbed(names(blocks)[[t]], budget_name)
    }
    list(Q = s$u[, kept, drop = FALSE], rank = sum(kept), kappa = if(any(kept)) 1 / min(s$d[kept]) else NA_real_,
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
.bt_R2_dilution_log_determinants <- function(geometry, K, always){

  bases <- geometry$bases
  ranks <- vapply(bases, `[[`, numeric(1), "rank")
  kappa <- vapply(bases, `[[`, numeric(1), "kappa")
  loading <- vapply(bases, `[[`, numeric(1), "loading")
  unresolved <- vapply(bases, function(basis) length(basis$unresolved) > 0L, logical(1))
  room <- geometry$n - geometry$rank_compulsory
  G <- .bt_R2_dilution_gate_matrix(K)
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
.bt_R2_dilution_table <- function(budget, gates, design, X, omega){

  K <- gates$K
  label <- function(term) gsub("__xXx__", ":", term, fixed = TRUE)
  geometry <- .bt_R2_dilution_bases(X, design$compulsory_columns, design$blocks, budget$name, design$intercept)
  always <- K + seq_along(design$always_open)
  determinants <- .bt_R2_dilution_log_determinants(geometry, K, always)
  G <- determinants$gates
  colnames(G) <- gates$gated

  log_base <- .bt_R2_gate_log_configuration_probability(gates, G)
  if(gates$truncated){
    log_base[rowSums(G) == 0] <- -Inf
    log_base <- log_base - log(.bt_R2_gate_nonempty_probability(gates))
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
# budget with a positive exponent.
.bt_R2_dilution_bind <- function(budget, gates, budget_terms, prior_list, budgets, parameter,
                                 model_matrix, terms_indexes, model_terms, multiplier_context = NULL){

  omega <- .bt_R2_budget_dilution(budget)
  if(is.null(gates) || gates$K == 0L){
    .bt_R2_stop(paste0("The R-squared budget '", budget$name, "' has 'dilution' = ", format(omega),
      " but no gated term in this formula, so there is nothing to dilute. Give the budget 'inclusion' gates ",
      "or set 'dilution' = 0."))
  }
  design <- .bt_R2_dilution_design(budget, gates, budget_terms, prior_list, budgets, terms_indexes, model_terms,
                                   multiplier_context)
  if(gates$K > .bt_R2_dilution_max_gates){
    .bt_R2_unavailable(paste0("Dilution of the R-squared budget '", budget$name, "' is unavailable for ", gates$K,
      " gated terms: its exact configuration table supports at most ", .bt_R2_dilution_max_gates,
      " gated terms. Gate fewer terms or set 'dilution' = 0."))
  }
  X <- unclass(as.matrix(model_matrix))
  attr(X, "assign") <- NULL
  attr(X, "contrasts") <- NULL
  table <- .bt_R2_dilution_table(budget, gates, design, X, omega)
  # (the laws of the character multipliers, which a rebuild of the fitted
  # design replays: .bt_R2_dilution_multiplier_context())
  if(!is.null(design$multipliers)){
    table$multipliers <- design$multipliers
  }
  if(gates$K > 1L){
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
    if(is.null(table) || core$gates$K < 2L) return(character())
    stats::setNames(table$data_names[-1L], rep(core$name, core$gates$K - 1L))
  })
  c(character(), unlist(unname(names)))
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
    for(t in seq_len(core$gates$K)[-1L]){
      name <- table$data_names[[t]]
      if(name %in% taken){
        .bt_R2_stop(paste0("The constants of the diluted R-squared budget '", core$name, "' would be named '", name,
          "', which the formula already uses; rename the budget."))
      }
      data[[name]] <- table$conditional[[t]]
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
    log_prob <- c(log1p(-on) + table$log_base, log_prob)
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
    off   = if(allow[["off"]]) exp(log1p(-on) - log_mass) else 0
  )
}

# Prior draws of the budget indicator and the raw gates of a diluted core,
# in the order of its sampler: the spike first, then each gate given the
# earlier ones with the slab conditional (or the base law under the spike).
.bt_R2_dilution_gate_draws <- function(core, n){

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
  rows <- .bt_R2_dilution_joint_rows(core)
  size <- rowSums(rows$G)
  weights <- vapply(0:K, function(k) sum(rows$prob[size == k]), numeric(1))
  .bt_R2_mixture(lapply(0:K, function(k) prior("beta", list(alpha = law$a + k, beta = law$b + K - k))),
                 weights, rep(FALSE, K + 1L))
}

# Marginal probabilities of a diluted core (as .bt_R2_gate_marginals()).
.bt_R2_dilution_marginals <- function(gates, budget_terms){

  table <- gates$dilution
  on <- if(is.null(gates$spike)) 1 else gates$spike$p
  slab <- exp(table$log_slab)
  open <- stats::setNames(rep(on, length(budget_terms)), budget_terms)
  open[gates$gated] <- on * colSums(table$gates * slab)
  budget <- if(gates$all_gated && is.null(gates$spike)) sum(slab[rowSums(table$gates) > 0]) else on

  list(budget = budget, open = open)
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

  rows <- .bt_R2_dilution_joint_rows(core)
  G <- rows$G[is.finite(rows$log_prob), , drop = FALSE]
  apply(G, 2L, all) | !apply(G, 2L, any)
}
