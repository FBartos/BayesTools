#' Mixed posterior of one catalog quantity
#'
#' @description `parameter_mixed_posterior()` returns the posterior draws of one
#' semantic quantity of the [parameter_catalog()] as a mixed posterior (the
#' element form returned by [as_mixed_posteriors()]) together with the draw
#' metadata that inference and plots need ([posterior_metadata()]):
#' \describe{
#'   \item{`support`}{the exact support declared by the catalog.}
#'   \item{`components`}{ordinary mixture/spike component indices and declared
#'   supports decoded from the same original fitted indicator rows before
#'   public coordinate filtering. Conditioned draws keep their original row
#'   identities; component supports never come from observed draw ranges.}
#'   \item{`prior_density`}{the canonical prior density,
#'   [parameter_prior_density()] (conditional on the inclusion event with
#'   `conditional = TRUE`).}
#'   \item{`atoms`}{the declared posterior point masses, from the structure
#'   of the quantity, never inferred from the draw values: the atoms on which
#'   the per-draw states of its inclusion gates and point components put it
#'   ([parameter_gate_states()]: the gates of a variance allocation, the
#'   mixture indicator of a scale prior with a point component, or the
#'   component indicator of a mixture or spike-and-slab prior of its fitted
#'   coordinates), with masses the shares of those draws and locations that
#'   match the point masses of the prior density when it is available. A
#'   quantity whose prior density has no point mass declares no atoms, and so
#'   does a quantity without a prior density none of whose fitted coordinates
#'   can take a point mass: each is owned by a continuous prior (including the
#'   Dirichlet weights of a variance allocation), is a continuous generated
#'   primitive (e.g. the correlations of an LKJ block), or is a generated
#'   random-effect SD or correlation node ([JAGS_deterministic_nodes()]) all
#'   of whose dependencies are such coordinates (e.g. the SDs of a variance
#'   allocation without inclusion gates whose scale prior has no point
#'   component, so the original-scale correlations of an allocated `us()`
#'   block declare no atoms). A random-effect correlation is scale-invariant,
#'   so a coordinate that enters its block only as a common factor of every
#'   SD (the scale source of the allocation that splits the block into its
#'   SDs, or an inclusion gate of the whole block, also with point masses)
#'   puts no atom on it: where the factor is 0, every SD is 0 and the
#'   correlation is undefined. The original-scale correlations of a block
#'   allocated from a gated or spike-and-slab scale therefore declare no atoms
#'   on their defined draws. Atoms remain undeclared (and posterior plots and
#'   Savage-Dickey ratios stop) when the point states are not in the draws (an
#'   unmonitored component indicator), when the quantity combines several
#'   coordinates of which some can take a point mass (e.g. original-scale
#'   random-effect SDs of a block with spike-and-slab SD priors, and
#'   original-scale correlations of a block whose SDs have their own
#'   spike-and-slab priors or inclusion gates, which can be -1 or 1 where one
#'   SD is 0), and when the point structure of a fitted coordinate is not
#'   classified: coordinates of priors that are neither continuous, point,
#'   mixture, spike-and-slab, nor selection priors, and coordinates without a
#'   prior other than LKJ primitives, standardized random effects, generated
#'   random-effect SD and correlation nodes, and selection coordinates (e.g.
#'   `add_parameters`, such as a formula's linear predictor, which is constant
#'   on rows whose design is zero, and the `_indicator`, `_inclusion`, and
#'   `_variable` coordinates of mixture priors). The coordinates of a
#'   weight-function, publication-bias, or publication-bias mixture prior (the
#'   weights `omega`, `PET`, `PEESE`, and the p-hacking `alpha`, `pi_null`,
#'   `beta_null`, and `phack_kind`) are declared from the value each branch of
#'   the prior gives them: a constant weight (the reference bin, fixed
#'   weights, or 1 in a branch without a selection), 0 for `PET` and `PEESE`
#'   in branches without them and for the p-hacking parameters in branches
#'   without p-hacking, and the form code of `phack_kind`, with masses the
#'   shares of the draws whose branch (the `bias_indicator` of a mixture)
#'   gives the constant.}
#'   \item{`undefined_draws`}{for quantities that are undefined on some
#'   fitted draws (the catalog `definedness`, e.g. variance proportions when
#'   no allocation component is active), the reason; those draws are omitted,
#'   and the prior density and atom masses are conditional on definedness.
#'   For an R-squared term share (its share of the realized total under
#'   either `gate_action` of [prior_R2()]) the reason is `term_included` and
#'   `omitted_undefined_draws` gives the number of closed draws.
#'   For a within-block mean-variance share, `positive_block_variance` omits
#'   draws where the block variance is zero. Its `omitted_undefined_draws`
#'   count is taken among rows eligible under the requested inclusion event.
#'   If no fitted draw defines the selected posterior or satisfies its
#'   requested inclusion condition, the function signals
#'   `BayesTools_no_defined_posterior_draws`. A requested inclusion event of
#'   an allocation-derived quantity with prior probability zero (a gate of
#'   its conjunction, or every gate of its disjunction, never opens) signals
#'   `BayesTools_inclusion_event_unavailable`, which also inherits
#'   `BayesTools_no_defined_posterior_draws`.}
#'   \item{`condition`}{the conditioning of the draws: unconditional
#'   (`averaged = TRUE`), or the inclusion event of the quantity.}
#'   \item{`quantities`}{the catalog quantity of the draws: its id and label
#'   parts, from which [parameter_labels()] and the summaries render its
#'   labels.}
#' }
#'
#' @param fit a model fitted with [JAGS_fit()].
#' @param selection a selection of one catalog quantity, created with
#'   [parameter_catalog_resolve()] from the catalog of the fit
#'   ([parameter_catalog()]) or, with `transform_scaled = FALSE`, from the
#'   catalog of the fitted scale (`parameter_catalog(fit, transform_scaled =
#'   FALSE)`); a selection of the latter with `transform_scaled = TRUE` stops
#'   when the fit declares scaled predictors. On a fit without scaled
#'   predictors, either selection gives the same posterior.
#' @param conditional whether to condition on the inclusion event of the
#'   quantity. For a within-block mean-variance share, the event is the
#'   conjunction of its parent inclusion gates and the declared alternative
#'   components of its common scale prior, when present. Definedness always
#'   requires positive block variance. For other quantities the event is
#'   the gates of its allocation chain on for an allocation-derived
#'   component SD or variance, and its own inclusion gate on for a variance
#'   proportion; for a quantity of the fitted coordinates of one mixture or
#'   spike-and-slab prior (a coefficient, a factor
#'   level, a random-effect SD or variance, or the scalar correlation of a
#'   structured block on any `cor_scale`), the component indicator of that
#'   prior selecting an alternative (the `"alternative"` components of
#'   a prior whose components are `"null"` and `"alternative"`, the event of
#'   `JAGS_estimates_table(conditional = TRUE)` and of
#'   `as_mixed_posteriors(conditional = <parameter>)`). An allocation total
#'   (`sd_total`, `var_total`) is conditioned
#'   on its parent-allocation (binding-factor) gates on when some component
#'   has no inclusion gate (some component is then always active), and on at
#'   least one component active when every component has an inclusion gate
#'   and the total has no parent gates. A total whose components all have
#'   inclusion gates and which also has parent gates combines the two kinds of
#'   gates, which are not one conjunction or disjunction, and is refused
#'   ("combines parent-allocation and component inclusion gates"). Only the
#'   draws in the
#'   event are kept, and the prior density is
#'   restricted to the event and renormalized (point masses inside the event,
#'   for example a variance proportion of one, keep their renormalized masses).
#'   A mixture alternative can include point, Bernoulli, and continuous members.
#'   Its conditional draws and prior retain the atoms of the included members
#'   on the selected scale. A JAGS expression in the prior for an inclusion
#'   probability leaves its marginal weight unavailable. The monitored
#'   indicator still selects the conditional draws. A numeric slab retains
#'   its conditional prior when the continuous inclusion prior depends only on
#'   separately declared numeric scalar priors; an unverified dependence
#'   leaves the conditional prior law unavailable. The declared `condition` names the gates
#'   (the component indicator) of the event, and the declared `support` is
#'   that of the event: the catalog support under the restricted prior for a
#'   point-component quantity, and the catalog support without the points the
#'   event excludes (the atom at 0 of a gate that is off) for a gated
#'   allocation quantity. Quantities without an inclusion
#'   gate cannot be conditioned, nor can a total of an allocation without
#'   parent gates that has an ungated component, the coordinates of a
#'   selection prior (weight function, PET/PEESE, p-hacking), the inclusion
#'   indicator of a component, a quantity whose prior has other components
#'   than `"null"` and `"alternative"`,
#'   one whose component indicator is not monitored, and a quantity that
#'   combines several coordinates of which some can take a point mass (e.g.
#'   original-scale SDs of a block with spike-and-slab SD priors); each stops
#'   with a message naming the reason.
#' @param transform_scaled whether the random-effect quantities (SDs,
#'   variances, and correlations) of a fit with scaled predictors are reported
#'   on the original scale (`TRUE`, the default) or on the fitted scale of the
#'   standardized predictors (`FALSE`), as for [JAGS_estimates_table()]. The
#'   draws, the declared support and atoms, and the prior density share the
#'   scale. Fits without scaled predictors, and quantities that the scaling
#'   does not affect, are unchanged.
#' @param apply_modifiers whether the quantity has the formula modifiers of
#'   its prior (`multiply_by`) applied (see [parameter_catalog()]). Either
#'   `TRUE` or a selection of an applied quantity requests the applied
#'   posterior. Its prior density is attached where the law is available.
#'   An extracted stochastic product lacks the declared posterior for a
#'   nested point at zero and the paired SD for a variance point. Use
#'   [hypothesis_BF()] on the fit for those tests. Other point tests of
#'   such an extracted product require an explicit `density_method = "KDE"`.
#'   A fit without modifiers gives the declared result. The draw
#'   metadata record the value (`apply_modifiers`), and that the fit declares
#'   a modifier (`declared_modifiers`).
#'
#' @return A numeric vector of class `mixed_posteriors`,
#'   `mixed_posteriors.simple`, `marginal_posterior.simple`, and
#'   `marginal_posterior` (attribute `parameter`: the canonical name) with the
#'   draw metadata described above.
#'
#' @seealso [parameter_catalog()], [parameter_prior_density()],
#'   [posterior_metadata()], [posterior_atoms_free()]
#' @export
parameter_mixed_posterior <- function(fit, selection, conditional = FALSE,
                                      transform_scaled = TRUE, apply_modifiers = TRUE){

  if(!inherits(fit, "BayesTools_fit")){
    stop("'fit' must be a 'BayesTools_fit' object.", call. = FALSE)
  }
  check_bool(conditional, "conditional", allow_NA = FALSE)
  check_bool(transform_scaled, "transform_scaled", allow_NA = FALSE)
  apply_modifiers <- .bt_apply_modifiers_resolve(apply_modifiers, "parameter_mixed_posterior()", fit)
  view <- .bt_applied_selection(fit, selection, transform_scaled, apply_modifiers)
  selection <- view$selection
  if(nrow(selection$quantities) != 1L){
    stop("'selection' must contain exactly one parameter quantity.",
         call. = FALSE)
  }
  if(!transform_scaled) fit <- .bt_parameter_fitted_fit(fit)

  .bt_apply_modifiers_mark_source(.bt_meta_set(.bt_parameter_mixed_posterior(
    fit         = fit,
    selection   = selection,
    conditional = conditional
  ), "apply_modifiers", view$applied), fit)
}

#' Per-draw gate and point states of a catalog quantity
#'
#' @description `parameter_gate_states()` returns, for each draw, the state
#' of the structural gates and point components that put one catalog quantity
#' on its atoms: the inclusion gates of random-effect variance allocations
#' (allocated SDs and variances, allocation totals, variance proportions, and
#' inclusion indicators), and the component indicator of a mixture or
#' spike-and-slab prior with point components (coefficients, factor levels,
#' and random-effect SDs and variances of such priors). These are the states
#' from which [parameter_mixed_posterior()] declares the posterior atoms.
#'
#' @param fit a model fitted with [JAGS_fit()].
#' @param selection a selection of one catalog quantity, created with
#'   [parameter_catalog_resolve()].
#' @param draws optional draws of the fitted coordinates to read the states
#'   from: a numeric matrix with one column per coordinate and one row per
#'   draw, an `mcmc` or `mcmc.list` object, or a named numeric vector holding
#'   one draw (as for [JAGS_evaluate_deterministic()]). It must contain the
#'   gate and indicator coordinates of the quantity. Supply the fitted value
#'   coordinate(s) to identify the atom of a Bernoulli branch in each draw.
#'   For a one-increment ordered SD this is the ordered total coordinate.
#'   Omitting these values leaves those atom locations unknown and preserves
#'   inclusion membership from the supplied indicator. A supplied gate or value
#'   coordinate is usable on these rows even if the original fit did not monitor
#'   it. Defaults to the posterior
#'   draws of `fit`.
#'
#' @return `NULL` for a quantity without inclusion gates or point components.
#'   Otherwise a list with the per-draw elements
#'   \describe{
#'     \item{`atom`}{the atom of the quantity in the draw, `NA` where the
#'     quantity is on its continuous part or undefined. When `known` is
#'     `FALSE`, the known locations are retained.}
#'     \item{`continuous`}{whether the quantity is on its continuous part
#'     (defined and not on an atom; `NA` where that is not determined).}
#'     \item{`defined`}{whether the quantity is defined in the draw (a
#'     variance proportion is undefined without an active component).}
#'     \item{`event`}{whether the draw is in the inclusion event of the
#'     quantity (see [parameter_mixed_posterior()]), or `NULL` when the
#'     quantity has no such event or its membership is unavailable.}
#'   }
#'   and the elements
#'   \describe{
#'     \item{`known`}{a scalar: `FALSE` when the atom states are not
#'     determined for every draw, for example when the required component
#'     indicator or Bernoulli value coordinate is unavailable.}
#'     \item{`prior_atoms`}{for supported point and Bernoulli sources,
#'     including components of mixture, spike-and-slab, and selection priors, a data
#'     frame with the atom locations `x` and their prior masses `mass` from
#'     the prior's component weights (inclusion probabilities of
#'     spike-and-slab priors). A positive-probability branch with unknown
#'     atom locations or masses makes the table unavailable (`NULL`).
#'     It is also `NULL` for the inclusion gates of variance
#'     allocations, whose prior masses are the point masses of
#'     [parameter_prior_density()].}
#'   }
#'
#' @seealso [parameter_mixed_posterior()], [parameter_catalog()]
#' @export
parameter_gate_states <- function(fit, selection, draws = NULL){

  if(!inherits(fit, "BayesTools_fit")){
    stop("'fit' must be a 'BayesTools_fit' object.", call. = FALSE)
  }
  if(identical(.bt_parameter_selection_modifiers(selection), "applied")){
    # the states of an applied quantity: those of the declared quantity where
    # its multiplier keeps them (.bt_apply_modifiers_gate_states())
    .bt_parameter_selection_scale(fit, selection)
    if(nrow(selection$quantities) != 1L){
      stop("'selection' must contain exactly one parameter quantity.",
           call. = FALSE)
    }
    states <- parameter_gate_states(fit, .bt_apply_modifiers_declared_rows(fit, selection), draws)
    quantity <- selection$quantities[1L, , drop = FALSE]
    modifier <- quantity$extraction_key[[1L]]$modifier
    if(!is.null(modifier) && .bt_apply_modifiers_certified_nonzero(modifier)){
      if(!is.null(draws)) draws <- .bt_deterministic_draws_matrix(draws)
      return(.bt_applied_atom_states(fit, quantity, states, draws, gate_states = TRUE))
    }
    return(.bt_apply_modifiers_gate_states(quantity, states))
  }
  fit <- .bt_parameter_selection_fit(fit, selection)
  if(nrow(selection$quantities) != 1L){
    stop("'selection' must contain exactly one parameter quantity.",
         call. = FALSE)
  }
  quantity <- selection$quantities[1L, , drop = FALSE]
  if(!is.null(draws)) draws <- .bt_deterministic_draws_matrix(draws)
  plan <- .bt_parameter_gate_plan(fit, quantity, supplied = colnames(draws))
  if(is.null(plan) || (isTRUE(plan$atom_free) && is.null(plan$event_components))){
    return(NULL)
  }
  if(is.null(draws)){
    n <- nrow(as.matrix(.fit_to_posterior(fit)))
    states <- .bt_parameter_gate_states(fit, plan, n, with_event = TRUE)
  }else{
    states <- .bt_parameter_gate_states(fit, plan, nrow(draws), model_samples = draws, with_event = TRUE)
  }

  continuous <- states$defined & is.na(states$atom)
  if(!is.null(states$unavailable)){
    continuous[states$unavailable] <- NA
  }else if(!isTRUE(states$known)){
    # a draw off the gate atoms may lie on an unmonitored point component
    continuous[continuous] <- NA
  }

  list(
    atom        = states$atom,
    continuous  = continuous,
    defined     = states$defined,
    event       = states$event,
    known       = states$known,
    prior_atoms = .bt_parameter_plan_prior_atoms(plan, fit, selection)
  )
}

# The prior masses of the atoms of a point plan: the prior probabilities of
# the components summed per location (components with a continuous value
# excluded); NULL for gate plans.
.bt_parameter_plan_prior_atoms <- function(plan, fit, selection){

  if(identical(plan$kind, "R2_leaves")) return(data.frame(x = 0, mass = plan$null))
  if(!identical(plan$kind, "point") || is.null(plan$prior_probabilities) ||
     any(!is.finite(plan$prior_probabilities))){
    return(NULL)
  }
  # A positive mixture weight may round to zero during normalization.
  positive <- if(length(plan$unresolved) && is.prior.mixture(plan$prior) && !is.prior.spike_and_slab(plan$prior)){
    attr(plan$prior, "prior_weights", exact = TRUE) > 0
  }else plan$prior_probabilities > 0
  if(any(positive[plan$unresolved])) return(NULL)
  if(any(plan$bernoulli & positive)){
    # A Bernoulli branch has two possible points. The scalar prior measure
    # supplies their probabilities on the selected scale.
    if(any(!positive)){
      # Drop zero-weight branches before constructing the measure. Their
      # expression-valued parameters require no R-side prior law.
      priors <- attr(fit, "prior_list", exact = TRUE)
      owner <- priors[[plan$owner]]
      if(identical(plan$origin, "ordered_total")) owner <- owner$total
      members <- unclass(owner)[positive]
      retained <- if(length(members) == 1L) members[[1L]] else
        prior_mixture(members, components = attr(owner, "components", exact = TRUE)[positive])
      fit <- .bt_parameter_with_restricted_source(fit, plan, retained)
    }
    law <- .bt_parameter_prior_density_quantity(fit, selection,
      n_grid = .prior_linear_density_default_grid(), tail_prob = .prior_linear_density_tail_prob())
    if(is.null(law)) return(NULL)
    return(data.frame(x = law$points$x, mass = law$points$p))
  }
  point <- !is.na(plan$locations) & plan$prior_probabilities > 0
  locations <- sort(unique(plan$locations[point]))
  data.frame(
    x    = locations,
    mass = vapply(locations, function(location){
      sum(plan$prior_probabilities[point & plan$locations == location])
    }, numeric(1))
  )
}

# The prior probability of each component of a mixture or spike-and-slab
# prior (in the order of its component list; NA when not defined).
.bt_prior_component_probabilities <- function(prior){

  if(isTRUE(is.na(.bt_fi_info(prior)$prob))) return(rep(NA_real_, length(prior)))
  components <- attr(prior, "components", exact = TRUE)
  if(is.prior.spike_and_slab(prior)){
    return(vapply(components, function(component){
      .bt_prior_component_probability(prior, component)
    }, numeric(1), USE.NAMES = FALSE))
  }
  weights <- attr(prior, "prior_weights", exact = TRUE)
  if(!is.numeric(weights) || length(weights) != length(prior) ||
     any(!is.finite(weights)) || any(weights < 0) || !any(weights > 0)){
    return(rep(NA_real_, length(prior)))
  }
  # the stabilized normalization of the model probabilities: weights near the
  # double maximum overflow an unscaled sum
  .model_probability_prior(weights, stage = "component")$probabilities
}

#' Declared support of one catalog quantity
#'
#' @description Resolve the support on the selection's scale. With
#' \code{conditional = TRUE}, restrict the law to the same inclusion event as
#' [parameter_gate_states()]. This uses the declared components, including
#' those absent from the sample.
#' @param fit A fitted model.
#' @param selection A single quantity from [parameter_catalog_resolve()].
#' @param conditional Whether to require the quantity's inclusion event.
#' @return A [posterior_support_attribute()] record, or \code{NULL} for unknown
#' support. Only use the bounds for boundary correction when \code{exact} is true.
#' @export
parameter_support <- function(fit, selection, conditional = FALSE) {
  check_bool(conditional, "conditional", allow_NA = FALSE)
  # An applied catalog can include an unmodified quantity. Resolve that
  # quantity on the same scale and under the same law as the posterior.
  original <- identical(selection[["predictor_scale"]], "original")
  selection <- .bt_applied_selection(fit, selection, original, apply_modifiers = FALSE)$selection
  if (nrow(selection$quantities) != 1L) {
    .bt_parameter_selection_stop("'selection' must contain exactly one parameter quantity.")
  }
  quantity <- selection$quantities
  if (!conditional) return(quantity$support[[1L]])
  if (!original) fit <- .bt_parameter_fitted_fit(fit)
  plan <- .bt_parameter_request_plan(fit, quantity, conditional)
  .bt_parameter_inclusion_check(fit, quantity$canonical_name, plan)
  applied <- identical(.bt_parameter_selection_modifiers(selection), "applied")
  # Only some allocation laws need the prior density to identify surviving
  # atoms. Keep that argument lazy for ordinary coordinates and factor cells.
  .bt_parameter_request_support(
    fit, quantity, conditional, plan, applied,
    .bt_parameter_request_prior(fit, selection, conditional, applied)
  )
}

.bt_parameter_request_plan <- function(fit, quantity, conditional) {
  name <- quantity$canonical_name
  plan <- .bt_parameter_gate_plan(fit, quantity)
  if(isTRUE(conditional) && !is.null(plan$event_impossible)){
    # an inclusion event of prior probability zero in this model
    .bt_parameter_impossible_event_stop(name, plan$event_impossible)
  }
  if(isTRUE(conditional) && identical(plan$kind, "point")){
    # a point plan is conditioned on its own terms (or refused naming its source)
    .bt_parameter_point_event_check(name, plan)
  }
  plan
}

# The structural checks apply to both support and draw selection. A caller
# selecting rows must additionally be able to read the event on those draws.
.bt_parameter_inclusion_check <- function(fit, name, plan, states) {
  if(is.null(plan) || length(plan$event_gates) == 0L){
    # (classed: a caller that conditions by default takes the unconditional
    # posterior of such a quantity, which is the same distribution)
    stop(errorCondition(paste0(
      "The inclusion event of '", name, "' is unavailable: the quantity has ",
      "no inclusion gate. Use 'conditional = FALSE'."
    ), class = "BayesTools_no_inclusion_event", call = NULL))
  }
  if(!missing(states) && is.null(states$event)){
    if(identical(plan$kind, "ordered_share")) .bt_ordered_stop(states$event_reason)
    if(identical(plan$kind, "within_block_share")) stop(errorCondition(
      paste0("The inclusion event of '", name, "' is unavailable: ", states$event_reason, "."),
      class = "BayesTools_inclusion_event_unavailable", call = NULL))
  }
  # The total requires (any component open) AND (all parents open).
  # Support queries have no sampled gate states, but need the same refusal.
  combined <- identical(plan$kind, "total") && isTRUE(plan$all_gated) &&
    length(plan$parent_gates) > 0L
  if (combined || (!missing(states) && is.null(states$event))) {
    stop(errorCondition(paste0(
      "The inclusion event of '", name, "' is unavailable: it combines ",
      "parent-allocation and component inclusion gates. Use ",
      "'conditional = FALSE'."
    ), class = "BayesTools_inclusion_event_unavailable", call = NULL))
  }
  if(isTRUE(plan$kind %in% c("component", "total", "var_prop"))){
    .bt_parameter_gate_event_check(fit, name, plan)
  }
  invisible(NULL)
}

.bt_parameter_request_prior <- function(fit, selection, conditional, applied,
                                        n_grid = .prior_linear_density_default_grid(),
                                        tail_prob = .prior_linear_density_tail_prob()) {
  tryCatch(.bt_parameter_prior_density_quantity(
    object      = fit,
    selection   = selection,
    n_grid      = n_grid,
    tail_prob   = tail_prob,
    conditional = conditional
  ), BayesTools_formula_measure_unavailable = function(e){
    # the posterior of a quantity whose prior is improper has no prior law
    if(!applied && !e$reason %in% c("positive_block_variance_prior_unavailable", "improper_prior")) stop(e)
    e
  })
}

.bt_parameter_request_support <- function(fit, quantity, conditional, plan, applied, prior_density) {
  support <- quantity$support[[1L]]
  if (!conditional) return(support)
  if (applied || plan$kind %in% c("R2_leaves", "component", "total", "var_prop")) {
    if (!length(support$points)) return(support)
    if (inherits(prior_density, "condition")) prior_density <- NULL
    return(.bt_parameter_gate_conditioned_support(support, prior_density))
  }
  if (identical(plan$kind, "point")) {
    return(.bt_parameter_point_conditioned_support(fit, plan, quantity))
  }
  if (identical(plan$kind, "ordered_projection")) {
    return(.bt_ordered_conditioned_support(fit, plan, quantity))
  }
  support
}

.bt_parameter_mixed_posterior <- function(fit, selection, conditional = FALSE,
                                          n_grid = .prior_linear_density_default_grid(),
                                          tail_prob = .prior_linear_density_tail_prob(),
                                          simplify_label = FALSE){

  quantity <- selection$quantities[1L, , drop = FALSE]
  name <- quantity$canonical_name
  original_sources <- as.matrix(.fit_to_posterior(fit))
  applied <- identical(.bt_parameter_selection_modifiers(selection), "applied")
  draws <- .bt_parameter_draws_from_quantities(fit, quantity, model_samples = original_sources,
                                               apply_modifiers = applied)
  values <- unname(as.numeric(as.matrix(draws)[, 1L]))
  plan <- .bt_parameter_request_plan(fit, quantity, conditional)
  states <- .bt_parameter_gate_states(
    fit, plan, length(values), model_samples = original_sources,
    with_event = isTRUE(conditional)
  )
  if(!is.null(states$reason)) stop(states$reason)

  keep <- !is.na(values)
  if(identical(quantity$definedness, "always") && !all(keep)){
    # a quantity defined at every draw has no undefined draws: its missing
    # values are not dropped by value (the declaration comes from the catalog)
    missing <- which(!keep)
    stop(
      .bt_missing_draws_message(
        name,
        paste0(
          ", and '", name, "' is defined at every draw: ", length(missing),
          " of ", length(values), " draws are missing (the first is draw ",
          missing[1L], "). Supply complete draws of '", name,
          "' (see the 'draws' argument of 'JAGS_with_draws()')."
        )
      ),
      call. = FALSE
    )
  }
  if(isTRUE(conditional)){
    .bt_parameter_inclusion_check(fit, name, plan, states)
    keep <- keep & states$event
  }
  if(!any(keep)){
    stop(errorCondition(paste0(
      "The posterior of '", name, "' is unavailable: no posterior draw ",
      if(isTRUE(conditional)) "lies in its inclusion event" else "defines the quantity", "."
    ), class = "BayesTools_no_defined_posterior_draws", call = NULL))
  }

  prior_density <- .bt_parameter_request_prior(fit, selection, conditional, applied, n_grid, tail_prob)
  prior_failure <- if(inherits(prior_density, "condition")) prior_density
  if(!is.null(prior_failure)) prior_density <- NULL
  if(applied){
    states <- .bt_applied_atom_states(fit, quantity, states, original_sources)
  }
  atoms <- .bt_parameter_mixed_posterior_atoms(
    fit           = fit,
    quantity      = quantity,
    prior_density = prior_density,
    plan          = plan,
    states        = states,
    keep          = keep,
    draws         = values[keep]
  )
  components <- if(!applied) .bt_parameter_mixed_posterior_components(fit, quantity, original_sources, keep, plan)

  if(!applied && !is.null(plan) && identical(plan$kind,"ordered_projection") && length(plan$specs)==1L){
    spec <- plan$specs[[1L]]
    retained <- .bt_ordered_source_new(spec$parameter,list(spec),
      list(.bt_ordered_source_rows(spec,original_sources,seq_len(nrow(original_sources)))),
      rep(1L,length(values)),seq_along(values))
    retained$projection_design <- matrix(plan$weights,nrow=1L,
      dimnames=list(name,names(plan$weights)))
    values <- .bt_meta_set(values,"ordered_source",retained)
    values <- .bt_meta_set(values,"draw_index",seq_along(values))
    out <- .bt_draws_subset_rows(values,keep)
  }else out <- values[keep]
  attr(out, "parameter")  <- name
  attr(out, "prior_list") <- prior_none()
  key <- quantity$extraction_key[[1L]]
  if(!applied && identical(key$type, "coordinate") && length(key$dependencies) == 1L &&
     key$dependencies %in% names(attr(fit, "prior_list", exact = TRUE))){
    attr(out, "prior_list") <- .bt_prior_without_multiply_by(
      attr(fit, "prior_list", exact = TRUE)[[key$dependencies]])
  }
  support <- .bt_parameter_request_support(fit, quantity, conditional, plan, applied, prior_density)
  out <- .posterior_support_set(out, support)
  if(!is.null(prior_density)){
    out <- .bt_meta_set(out, "prior_density", prior_density)
  }else if(!is.null(prior_failure)){
    # the parameters with improper priors that the refusal names
    sources <- if(identical(prior_failure$reason, "improper_prior")) .bt_hypothesis_improper_parameters(prior_failure)
    out <- .bt_formula_measure_mark(out, name, "prior_density", prior_failure$detail, cause = prior_failure$reason,
      sources = if(length(sources)) sources)
  }
  if(!is.null(atoms)){
    out <- .posterior_atoms_set(out, atoms)
  }
  if(!is.null(components)) out <- .posterior_components_set(out, components)
  out <- .bt_meta_set(out, "draw_index", which(keep))
  if(!identical(quantity$definedness, "always")){
    out <- .bt_meta_set(out, "undefined_draws", stats::setNames(quantity$definedness, name))
    if(identical(quantity$definedness, "term_included")){
      out <- .bt_meta_set(out, "omitted_undefined_draws", sum(!keep))
    }else if(identical(quantity$definedness, "positive_block_variance")){
      eligible <- if(conditional) states$event else rep(TRUE, length(keep))
      out <- .bt_meta_set(out, "omitted_undefined_draws", sum(eligible & !states$defined))
    }
  }
  if(is.character(quantity$formula_parameter) &&
     !is.na(quantity$formula_parameter) &&
     nzchar(quantity$formula_parameter)){
    out <- .bt_meta_set(out, "formula_parameter", quantity$formula_parameter)
  }
  out <- .bt_meta_set(out, "condition", .bt_parameter_mixed_posterior_condition(
    plan, conditional,
    probability = if(isTRUE(conditional) && is.logical(states$event)) mean(states$event)
  ))
  # the draws are the catalog quantity: its id and label parts
  quantities <- .bt_catalog_quantity_table(
    quantity,
    column   = name,
    simplify = simplify_label
  )
  if(!is.null(quantities)){
    out <- .bt_meta_set(out, "quantities", quantities)
  }
  if(applied) attr(out, "modifier_label") <- key$modifier$label
  class(out) <- c(
    "mixed_posteriors",
    "mixed_posteriors.simple",
    "marginal_posterior.simple",
    "marginal_posterior"
  )
  out
}

.bt_scalar_mixture_components <- function(prior, indicator, sources, keep, transform = NULL){

  if(!.posterior_components_is_mixture(prior) || is.null(indicator) || !indicator %in% colnames(sources)){
    return(NULL)
  }

  .posterior_components_new(
    index    = .bt_component_from_indicator(prior, sources[keep, indicator]),
    supports = lapply(seq_along(prior), function(component){
      support <- .posterior_support_from_prior(.posterior_components_component_prior(prior, component))
      if(is.null(transform) || is.null(support)) support else .bt_parameter_catalog_transform_support(support, transform)
    })
  )
}

# The semantic numeric columns are filtered public values. Component support
# decoding instead reads the selected owners' original indicator rows before
# that filtering, using the ordinary marginal producer's existing machinery.
.bt_parameter_mixed_posterior_components <- function(fit, quantity, sources, keep, plan = NULL){

  if(isFALSE(plan$independent_expression_inclusion)) return(NULL)
  key <- quantity$extraction_key[[1L]]
  if(isTRUE(plan$scalar)){
    return(.bt_scalar_mixture_components(plan$prior, plan$indicator, sources, keep, plan$transform))
  }
  if(!key$type %in% c("coordinate", "factor_level") || !length(key$dependencies)) return(NULL)
  ordered <- .bt_ordered_total_mixture_components(fit, key, sources, keep)
  if(!is.null(ordered)) return(ordered)
  priors <- .marginal_posterior_strip_multiply_by(attr(fit, "prior_list", exact = TRUE))
  owners <- names(priors)[vapply(names(priors), function(owner){
    any(key$dependencies %in% .prior_linear_prior_columns(owner, priors[[owner]]))
  }, logical(1))]
  if(!length(owners) || !any(vapply(priors[owners], .posterior_components_is_mixture, logical(1)))) return(NULL)
  columns <- unique(unlist(lapply(owners, function(owner){
    .prior_linear_prior_columns(owner, priors[[owner]])
  }), use.names = FALSE))
  weights <- stats::setNames(rep(0, length(columns)), columns)
  weights[key$dependencies] <- if(identical(key$type, "coordinate")) 1 else key$weights
  context <- .prior_density_context(priors[owners], columns)
  source_children <- list()
  for(owner in owners){
    owner_prior <- priors[[owner]]
    owner_columns <- intersect(.prior_linear_prior_columns(owner, owner_prior), colnames(sources))
    if(!length(owner_columns)) return(NULL)
    child <- as.numeric(sources[, owner_columns[[1L]]])
    if(.posterior_components_is_mixture(owner_prior)){
      indicator <- paste0(owner, "_indicator")
      if(!indicator %in% colnames(sources)) return(NULL)
      child <- .bt_draws_set_component(child,
        .bt_component_from_indicator(owner_prior, sources[, indicator]),
        if(is.prior.spike_and_slab(owner_prior)) "spike_and_slab" else "mixture")
    }
    source_children[[owner]] <- child
  }
  components <- .marginal_posterior_indicator_components(context, weights, source_children,
    n_values = nrow(sources))
  if(is.null(components)) return(NULL)
  .posterior_components_new(components$index[keep], components$supports, components$keys)
}

# The 'condition' metadata of a catalog mixed posterior: unconditional, or
# the inclusion event of the quantity over its gate indicators (all gates of a
# component chain or a proportion's own gate: "AND"; any component of a
# total: "OR").
.bt_parameter_mixed_posterior_condition <- function(plan, conditional,
                                                    probability = NULL){

  if(!isTRUE(conditional)){
    return(list(
      conditional      = character(),
      conditional_rule = "AND",
      condition_key    = .condition_event_key(character()),
      averaged         = TRUE
    ))
  }

  condition <- list(
    conditional      = plan$event_gates,
    conditional_rule = plan$event_rule,
    condition_key    = .condition_event_key(plan$event_gates, plan$event_rule),
    averaged         = FALSE,
    # the share of the posterior draws of the fit in the inclusion event
    probability      = probability
  )
  condition[!vapply(condition, is.null, logical(1))]
}

# Declared posterior atoms of a catalog quantity, from its structure:
# - a structural quantity is its fixed value;
# - a quantity with inclusion gates or point components (a gate plan) has
#   the atoms its per-draw gate and indicator states put it on, with masses
#   the shares of those draws (checked against the point masses of the prior
#   density when it is available);
# - a quantity whose prior density has no point mass, or, without a prior
#   density, none of whose fitted coordinates can take a point mass
#   (.bt_parameter_point_free(), through the node registry for generated
#   deterministic coordinates, and up to the common factors of every SD of
#   the block of a correlation), has none;
# - otherwise (the point states are not in the draws, or a composite of
#   coordinates with point masses, e.g. an original-scale correlation of a
#   block whose SDs have their own inclusion gates) the atom status is
#   undeclared (NULL).
.bt_parameter_mixed_posterior_atoms <- function(fit, quantity, prior_density,
                                                plan, states, keep,
                                                draws = NULL){

  name <- quantity$canonical_name
  if(identical(quantity$status, "structural") &&
     is.numeric(quantity$fixed_value) && length(quantity$fixed_value) == 1L &&
     is.finite(quantity$fixed_value)){
    return(.posterior_atoms_new(
      locations = matrix(quantity$fixed_value, ncol = 1L),
      mass      = 1,
      source    = "parameter_structure"
    ))
  }
  # a Bernoulli coordinate takes only the states its prior declares: those are
  # its atoms, with the draw frequencies as masses (as for as_mixed_posteriors())
  key <- quantity$extraction_key[[1L]]
  if(is.null(key$modifier) && identical(key$type, "coordinate") && length(key$dependencies) == 1L &&
     key$dependencies %in% names(attr(fit, "prior_list", exact = TRUE))){
    coordinate_prior <- .bt_prior_without_multiply_by(
      attr(fit, "prior_list", exact = TRUE)[[key$dependencies]]
    )
    if(.posterior_atoms_is_bernoulli(coordinate_prior) && !is.null(draws)){
      return(.posterior_atoms_bernoulli_from_draws(
        coordinate_prior, draws, column_names = name, source = "posterior_draws"
      ))
    }
  }
  prior_atoms <- NULL
  if(!is.null(prior_density)){
    points <- prior_density$points
    prior_atoms <- if(is.data.frame(points) && nrow(points) > 0L){
      points$x[points$p > 0]
    }else{
      numeric()
    }
    if(length(prior_atoms) == 0L){
      return(.posterior_atoms_new(source = "parameter_structure"))
    }
  }
  if(is.null(plan) && is.null(states)){
    if(is.null(prior_density) && .bt_parameter_point_free(fit, quantity)){
      return(.posterior_atoms_new(source = "parameter_structure"))
    }
    return(NULL)
  }
  if(is.null(states) || (!isTRUE(states$known) &&
      (is.null(states$unavailable) || any(states$unavailable[keep])))){
    return(NULL)
  }

  locations <- states$atom[keep]
  on_atom <- !is.na(locations)
  if(!is.null(prior_atoms)){
    # An exact match wins; the tolerance applies only when it identifies one
    # atom (point components at 0 and 1e-13 are different atoms).
    matched <- vapply(locations[on_atom], function(location){
      exact <- which(prior_atoms == location)
      if(length(exact) > 0L) return(prior_atoms[[exact[[1L]]]])
      distance <- abs(prior_atoms - location)
      index <- which(distance <= 1e-12 * pmax(1, abs(prior_atoms)))
      if(length(index) == 1L) prior_atoms[[index]] else NA_real_
    }, numeric(1))
    if(anyNA(matched)){
      stop(
        "The inclusion-gate atoms of '", name, "' do not match the point ",
        "masses of its prior density.",
        call. = FALSE
      )
    }
    locations[on_atom] <- matched
  }
  atom_locations <- sort(unique(locations[on_atom]))
  if(length(atom_locations) == 0L){
    return(.posterior_atoms_new(source = "parameter_gate_states"))
  }

  .posterior_atoms_new(
    locations = matrix(atom_locations, ncol = 1L),
    continuous_rows = !on_atom,
    mass      = vapply(atom_locations, function(location){
      mean(on_atom & locations == location)
    }, numeric(1)),
    source    = "parameter_gate_states"
  )
}

# Whether none of the fitted coordinates a catalog quantity is computed from
# (the dependencies of its extraction key) can take a point mass
# (.bt_parameter_coordinate_point_free()). The common factors of every SD of
# the block of a random-effect correlation put no point mass on it
# (.bt_parameter_correlation_common_factors()) and count as point-free.
.bt_parameter_point_free <- function(fit, quantity){

  dependencies <- quantity$extraction_key[[1L]]$dependencies
  if(length(dependencies) == 0L){
    return(FALSE)
  }
  context <- .bt_parameter_point_free_context(fit)
  for(common in .bt_parameter_correlation_common_factors(context, quantity)){
    context$status[[common]] <- TRUE
  }
  for(dependency in dependencies){
    if(!.bt_parameter_coordinate_point_free(context, dependency)){
      return(FALSE)
    }
  }

  TRUE
}

# The coordinates that enter the block of a random-effect correlation
# quantity only as a common factor of every SD of the block. A correlation is
# scale-invariant, cor(c S) = cor(S) for every c > 0 when c multiplies every
# SD of the block: where such a factor is positive, the correlation equals
# the correlation with the factor set to 1, and where it is 0, every SD of the
# block is 0 and the correlation is undefined (the draw is dropped, catalog
# definedness "correlation"). Such a factor therefore puts no point mass on
# the correlation, also when it is an inclusion gate or has a point
# component. From the registry structure of the block, when all its SDs are
# allocated SD nodes ("random_sd": a source times a chain of allocation
# factors): the source shared by every node, and the inclusion gates of the
# factors shared by every chain (e.g. the gate of a gate-only allocation
# whose component a child 'sd_component' allocation splits into the SDs of
# the block), unless the gate also enters a factor not shared by every chain.
# The Dirichlet weights of shared factors are point-free anyway. Gates and
# point components that act on only some SDs of the block are not common
# factors (original-scale correlations can then have atoms at -1 and 1).
# Empty for other quantities and blocks.
.bt_parameter_correlation_common_factors <- function(context, quantity){

  key <- quantity$extraction_key[[1L]]
  if(!identical(key$type, "random_summary") ||
     !identical(key$evaluator, "correlation") ||
     !is.character(key$random_block) || !nzchar(key$random_block)){
    return(character())
  }
  random_term <- .bt_parameter_catalog_find_random_term(context$fit, key)
  sd_names <- unique(as.character(random_term$sd_parameter_names))
  if(length(sd_names) == 0L || anyNA(sd_names) || any(!nzchar(sd_names))){
    return(character())
  }
  nodes <- lapply(sd_names, function(name){
    .bt_parameter_coordinate_node(context, name)
  })
  if(!all(vapply(nodes, function(node){
    !is.null(node) && identical(node$family, "random_sd")
  }, logical(1)))){
    return(character())
  }
  sources <- unique(vapply(nodes, function(node) node$spec$source_name, character(1)))
  common <- if(length(sources) == 1L) sources else character()
  factor_key <- function(factor){
    paste(
      if(is.null(factor$weight_name)) "" else factor$weight_name,
      if(is.null(factor$index)) "" else factor$index,
      if(is.null(factor$inclusion_name)) "" else factor$inclusion_name,
      sep = "\r"
    )
  }
  chain_keys <- lapply(nodes, function(node){
    vapply(node$spec$factors, factor_key, character(1))
  })
  shared <- Reduce(intersect, chain_keys)
  # the gates a factor reads (with the other components' gates of a
  # redistributing level, which change only the shared positive factor)
  gates <- function(keep){
    unique(unlist(lapply(nodes, function(node){
      lapply(node$spec$factors, function(factor){
        if(keep(factor_key(factor) %in% shared)){
          .bt_random_variance_allocation_factor_gate_names(factor)
        }
      })
    }), use.names = FALSE))
  }
  common_gates <- setdiff(gates(isTRUE), gates(isFALSE))

  unique(c(common, common_gates))
}

# The structure .bt_parameter_coordinate_point_free() reads: the fit, its
# coordinates and prior list, and the statuses decided so far (the node
# registry is resolved on first use).
.bt_parameter_point_free_context <- function(fit){

  context <- new.env(parent = emptyenv())
  context$fit         <- fit
  context$coordinates <- parameter_coordinates(fit)
  context$prior_list  <- attr(fit, "prior_list", exact = TRUE)
  context$status      <- list()
  context
}

# Whether a fitted coordinate cannot take a point mass, from the structure of
# the fit:
# - a coordinate owned by a prior-list entry cannot when the prior has no
#   point component (continuous priors, the Dirichlet weights of a variance
#   allocation);
# - a coordinate of a generated deterministic node of the registry
#   (.bt_deterministic_nodes(), e.g. the allocated SDs of a variance
#   allocation) of a family in .bt_parameter_point_free_node_families cannot
#   when none of the node's dependencies can: an inclusion gate, a component
#   indicator, or a scale source with a point component among them propagates
#   its point states to the node;
# - a generated continuous primitive without a prior-list entry (the Beta
#   primitives of an LKJ correlation and standardized random effects) cannot.
# Indicator, structural, and auxiliary coordinates, coordinates missing from
# the fitted coordinates, nodes of other families, and coordinates with none
# of these structures can.
# 'context' is a .bt_parameter_point_free_context().
.bt_parameter_coordinate_point_free <- function(context, coordinate){

  status <- context$status[[coordinate]]
  if(!is.null(status)){
    # NA: the coordinate is on the dependency path being decided (a cycle)
    return(isTRUE(status))
  }
  context$status[[coordinate]] <- NA
  status <- .bt_parameter_coordinate_point_free_structure(context, coordinate)
  context$status[[coordinate]] <- status

  status
}

.bt_parameter_coordinate_point_free_structure <- function(context, coordinate){

  coordinates <- context$coordinates
  row <- match(coordinate, coordinates$coordinate_name)
  if(is.na(row) ||
     !coordinates$convergence_role[row] %in% c("sampled", "derived")){
    return(FALSE)
  }
  owner <- .bt_parameter_coordinate_owner(context$prior_list, coordinate)
  if(!is.null(owner)){
    return(isFALSE(.bt_prior_has_point_component(context$prior_list[[owner]])))
  }
  node <- .bt_parameter_coordinate_node(context, coordinate)
  if(!is.null(node)){
    if(!node$family %in% .bt_parameter_point_free_node_families){
      return(FALSE)
    }
    if(length(node$dependencies) == 0L){
      # a node without dependencies is a constant
      return(FALSE)
    }
    for(dependency in node$dependencies){
      if(!.bt_parameter_coordinate_point_free(context, dependency)){
        return(FALSE)
      }
    }
    return(TRUE)
  }

  coordinates$role[row] %in% c("random_correlation_coordinate", "random_latent") &&
    identical(coordinates$convergence_role[row], "sampled")
}

# Registry families whose coordinates cannot take a point mass when none of
# their dependencies can: allocated SDs (a source times positive allocation
# multipliers and 0/1 gates), Fisher-z and logit correlations (strictly
# monotone maps), and LKJ Cholesky factors and correlation matrices (their
# constant cells are structural coordinates). A formula's linear predictor is
# not among them: it is constant on a row whose design is zero for every
# coefficient without a point prior, and its expression() terms are arbitrary
# functions of their parameters.
.bt_parameter_point_free_node_families <- c("random_sd", "random_rho", "lkj")

# The generated deterministic node of the fit that defines 'coordinate' (NULL
# when none does).
.bt_parameter_coordinate_node <- function(context, coordinate){

  if(is.null(context$nodes)){
    nodes <- unname(.bt_deterministic_nodes_fit(context$fit))
    context$nodes <- nodes
    context$node_index <- stats::setNames(
      rep(seq_along(nodes), vapply(nodes, function(node){
        length(node$coordinates)
      }, integer(1))),
      unlist(lapply(nodes, function(node) node$coordinates), use.names = FALSE)
    )
  }
  index <- context$node_index[coordinate]
  if(is.na(index)){
    return(NULL)
  }

  context$nodes[[index]]
}

# The prior-list entry whose fitted coordinates include 'coordinate' (NULL
# when none does).
.bt_parameter_coordinate_owner <- function(prior_list, coordinate){

  for(parameter in names(prior_list)){
    prior <- prior_list[[parameter]]
    if(is.prior(prior) &&
       coordinate %in% .prior_linear_prior_columns(parameter, prior)){
      return(parameter)
    }
  }

  NULL
}

# Whether a prior puts point mass somewhere: TRUE for point priors, the spike
# of spike-and-slab priors, mixtures with such a component, and ordered
# priors with a zero total; FALSE for continuous priors; NA when the prior's
# structure is not classified here.
.bt_prior_has_point_component <- function(prior){

  if(!is.prior(prior)){
    return(NA)
  }
  if(is.prior.point(prior) || is.prior.spike_and_slab(prior)){
    return(TRUE)
  }
  if(is.prior.mixture(prior)){
    components <- vapply(seq_along(prior), function(i){
      .bt_prior_has_point_component(prior[[i]])
    }, logical(1))
    if(any(components %in% TRUE)){
      return(TRUE)
    }
    return(if(anyNA(components)) NA else FALSE)
  }
  if(is.prior.ordered(prior)){
    if(is.prior.point(prior$total) && .is_prior_expression(prior$total)) return(NA)
    metadata <- .prior_ordered_metadata(prior)
    fixed_zero <- any(vapply(metadata$allocations,function(record){
      identical(record$spec$type,"fixed") && any(record$spec$weights==0)
    },logical(1)))
    return(fixed_zero || is.prior.discrete(prior$total) || isTRUE(.bt_prior_has_point_component(prior$total)))
  }
  if(is.prior.simple(prior) || is.prior.vector(prior) || is.prior.factor(prior)){
    return(FALSE)
  }

  NA
}

# The gate structure of a catalog quantity (NULL for quantities without
# inclusion gates or point components): what puts the quantity on an atom in
# a draw, and its inclusion event.
#   inclusion: an allocation inclusion indicator, on its own atom (0 or 1).
#   component: an allocation-derived component SD (or variance), zero when a
#     gate of its chain is off; 'degenerate' when every factor of the chain
#     is a gate without Dirichlet weights (a gate-only allocation).
#   total: an allocation total (sd_total, var_total, or the common SD and
#     variance), zero without an active component or with a parent gate off.
#   var_prop: a gated total-variance proportion, 0 when its component is
#     inactive while another is active and 1 when it is the only active one.
#   point (selection): a coordinate of a weight-function, publication-bias,
#     or publication-bias mixture prior, on the constant its branch gives it.
#   point: a quantity of the fitted coordinates of one mixture or
#     spike-and-slab prior with point components (a coefficient, a factor
#     level, a random-effect SD or its variance, or the scalar correlation of
#     a structured block), on the image of a point component in the draws
#     whose component indicator selects it; and the inclusion indicator of a
#     component of such an SD prior, on 1 where the component indicator
#     selects the component and on 0 otherwise.
#   Every point plan names its source in 'origin': "prior" (the first of
#   these, the only one with an inclusion event: the draws whose monitored
#   indicator selects an alternative component, 'event_gates', with the owning
#   prior in 'owner'), "selection" (the coordinates of the selection prior),
#   and "indicator" (the inclusion indicator of a component).
.bt_parameter_gate_plan <- function(fit, quantity, supplied = NULL){

  key <- quantity$extraction_key[[1L]]
  ordered <- .bt_ordered_quantity_plan(fit,quantity)
  if(!is.null(ordered)) return(ordered)
  R2_total <- .bt_R2_total_point_plan(fit, quantity)
  if(!is.null(R2_total)) return(R2_total)
  R2_plan <- .bt_R2_gate_plan(fit, quantity)
  if(!is.null(R2_plan)) return(R2_plan)
  if(identical(key$type, "ordered_allocation")){
    return(.bt_ordered_share_plan(fit, key))
  }
  if(!identical(key$type, "random_summary")){
    plan <- .bt_parameter_point_plan(fit, quantity, supplied)
    if(is.null(plan)){
      plan <- .bt_parameter_selection_plan(fit, quantity, supplied)
    }
    return(plan)
  }
  gate_names <- function(records, field){
    names <- unlist(lapply(records, function(record) record[[field]]),
                    use.names = FALSE)
    names[!is.na(names) & nzchar(names)]
  }

  if(identical(key$evaluator, "inclusion")){
    return(.bt_parameter_indicator_plan(fit, quantity, supplied))
  }
  if(identical(key$evaluator, "allocation_inclusion")){
    # the indicator is its own gate state
    return(list(
      kind        = "inclusion",
      chain_gates = key$source_parameter,
      event_gates = character(),
      event_rule  = "AND"
    ))
  }
  if(key$evaluator %in% c("sd", "sd_variance") &&
     (isTRUE(key$allocation_derived) ||
        .bt_parameter_prior_density_gate_only_sd(fit, key))){
    chain <- .bt_parameter_prior_density_component_chain(fit, key)
    if(is.null(chain)){
      return(NULL)
    }
    # the own gates of the chain define the inclusion event; the gates of the
    # other components of a redistributing level only change the multiplier
    # the events do not depend on the scale c of a rescaled SD; its atoms are
    # c times those of the fitted SD (.bt_parameter_gate_states())
    gates <- gate_names(chain$factors, "inclusion_name")
    return(list(
      kind        = "component",
      key         = key,
      square      = identical(key$evaluator, "sd_variance"),
      scale       = chain$scale,
      source      = chain$allocation$source,
      factors     = chain$factors,
      chain_gates = gates,
      peer_gates  = setdiff(.bt_parameter_factor_gate_names(chain$factors), gates),
      event_gates = gates,
      event_rule  = "AND"
    ))
  }

  if(!key$evaluator %in% c("allocation_sd", "allocation_var") &&
     !(identical(key$evaluator, "allocation") &&
       identical(quantity$quantity, "var_prop"))){
    return(.bt_parameter_point_plan(fit, quantity, supplied))
  }
  random_term <- if(nzchar(key$random_block)){
    .bt_parameter_catalog_find_random_term(fit, key)
  }else{
    NULL
  }
  allocation <- .bt_parameter_catalog_find_allocation(fit, key, random_term)
  if(identical(quantity$quantity, "var_prop") && identical(allocation$scale, "mean_variance") &&
     identical(allocation$target, "sd_component")){
    # the event labels of the declared scale prior, not the law of T (which
    # cancels in the share): .bt_allocation_declared_scale_prior()
    prior_list <- attr(fit, "prior_list", exact = TRUE)
    root <- .bt_allocation_declared_scale_prior(allocation$source, prior_list)
    parent_gates <- gate_names(allocation$parent_factors, "inclusion_name")
    components <- if(is.prior.mixture(root)) attr(root, "components", exact = TRUE)
    source_indicator <- if(length(components) && all(components %in% c("null", "alternative")) &&
                           any(components == "alternative")) paste0(allocation$source$name, "_indicator")
    return(list(kind = "within_block_share", allocation = allocation, column = key$index,
      dependencies = key$dependencies, source_prior = root, source_indicator = source_indicator,
      chain_gates = parent_gates, event_gates = c(parent_gates, source_indicator), event_rule = "AND"))
  }
  total_variance <- identical(.bt_random_effect_allocation_scale_metadata(
    allocation,
    context = "Random-effect allocation metadata"
  ), "total_variance")
  component_gates <- if(total_variance){
    gate_names(allocation$inclusion, "indicator_name")
  }else{
    character()
  }
  parent_gates <- gate_names(allocation$parent_factors, "inclusion_name")

  if(identical(key$evaluator, "allocation")){
    if(length(component_gates) == 0L && length(parent_gates) == 0L){
      return(NULL)
    }
    own <- Filter(function(record){
      isTRUE(record$index == key$index)
    }, allocation$inclusion)
    own_gate <- gate_names(own, "indicator_name")
    return(list(
      kind            = "var_prop",
      allocation      = allocation,
      index           = as.integer(key$index),
      component_gates = component_gates,
      parent_gates    = parent_gates,
      event_gates     = own_gate,
      event_rule      = "AND"
    ))
  }

  # the event "some component active" is uncertain only when every
  # component has an inclusion gate; with an ungated component it is certain
  # and only the parent gates condition the total
  gated_indices <- unlist(lapply(allocation$inclusion, `[[`, "index"), use.names = FALSE)
  all_gated <- length(component_gates) > 0L && (
    isTRUE(allocation$gate_only) ||
      setequal(gated_indices, seq_len(allocation$n_targets))
  )
  list(
    kind              = "total",
    square            = identical(key$evaluator, "allocation_var"),
    source            = allocation$source,
    allocation        = allocation,
    total_variance    = total_variance,
    component_gates   = component_gates,
    parent_gates      = parent_gates,
    peer_gates        = setdiff(
      .bt_parameter_factor_gate_names(allocation$parent_factors),
      c(parent_gates, component_gates)
    ),
    all_gated         = all_gated,
    event_gates       = c(if(all_gated) component_gates, parent_gates),
    event_rule        = if(all_gated && length(parent_gates) == 0L) "OR" else "AND"
  )
}

# The Dirichlet weights whose active weight the states of a gate plan read: the
# allocation of a variance proportion and the redistributing levels of an SD
# or a total.
.bt_parameter_gate_plan_weight_names <- function(plan){

  redistributing <- function(factors){
    unlist(lapply(Filter(.bt_random_variance_allocation_factor_redistributes, factors),
                  `[[`, "weight_name"), use.names = FALSE)
  }
  if(!is.character(plan$kind) || length(plan$kind) != 1L){
    return(character())
  }
  names <- switch(
    plan$kind,
    "var_prop"  = plan$allocation$weight_name,
    "component" = redistributing(plan$factors),
    "total"     = c(redistributing(plan$allocation$parent_factors),
                    if(.bt_random_variance_allocation_redistributes(plan$allocation)) plan$allocation$weight_name),
    NULL
  )

  unique(as.character(names))
}

# The fitted coordinates of the Dirichlet weights 'weight_names': the
# simplex, or else its Gamma representation (as the catalog selects them,
# .bt_parameter_catalog_allocation_weights()); none for a weight node with
# neither available (its states then read no weights). Availability is that
# of the draws that are read: a structural coordinate, or a sampled one among
# the columns of the fit's draws (those of a derived-draw view, which may omit
# coordinates the original fit monitored).
.bt_parameter_gate_plan_weight_columns <- function(fit, weight_names){

  if(length(weight_names) == 0L){
    return(character())
  }
  coordinates <- parameter_coordinates(fit)
  columns <- coda::varnames(.extract_posterior_samples(fit, as_list = TRUE))
  monitored <- coordinates$coordinate_name[
    coordinates$monitor_status == "structural" |
      (coordinates$monitor_status == "sampled" & coordinates$coordinate_name %in% columns)
  ]
  prior_list <- attr(fit, "prior_list", exact = TRUE)

  unlist(lapply(weight_names, function(node){
    suffix <- paste0("[", seq_len(prior_list[[node]]$parameters$K), "]")
    primary <- paste0(node, suffix)
    eta <- paste0(.JAGS_prior_dirichlet_eta_name(node), suffix)
    if(all(primary %in% monitored)) primary else if(all(eta %in% monitored)) eta else character()
  }), use.names = FALSE)
}

# An allocation inclusion event of prior probability zero (an AND of gates
# with a gate that never opens, or an OR of gates none of which opens) is
# diagnosed before it is conditioned on: within it the prior is undefined.
# The decision reads each gate's probability, never their product, which
# underflows for positive probabilities such as 1e-200. The condition also
# carries the class of an event without posterior draws, which this situation
# signalled before the check. Events whose gate probabilities are not
# declared are left to the prior density routes.
.bt_parameter_gate_event_check <- function(fit, name, plan){

  probability <- .bt_random_variance_allocation_gate_probabilities(
    plan$event_gates, attr(fit, "prior_list", exact = TRUE)
  )
  if(length(probability) == 0L || anyNA(probability)){
    return(invisible(NULL))
  }
  impossible <- if(identical(plan$event_rule, "OR")){
    all(probability <= 0)
  }else{
    any(probability <= 0)
  }
  if(impossible){
    stop(errorCondition(paste0(
      "The inclusion event of '", name, "' is unavailable: it has prior ",
      "probability zero. Use 'conditional = FALSE'."
    ), class = c("BayesTools_inclusion_event_unavailable",
                 "BayesTools_no_defined_posterior_draws"), call = NULL))
  }

  invisible(NULL)
}

# The gates the multipliers of a chain of allocation factors read (their own
# gates and the gates of the other components of a redistributing level).
.bt_parameter_factor_gate_names <- function(factors){

  unique(unlist(lapply(factors, .bt_random_variance_allocation_factor_gate_names),
                use.names = FALSE))
}

# Per-draw state of the multiplier of one allocation factor: 0 (closed), 1 (an
# identity: an open gate-only factor, or the only open component of a
# redistributing allocation) or NA (a continuous share). The states come from
# the gate indicators ('gate_on', a function of a gate name), never from a
# weight that happens to equal an endpoint: the closed atom is the own gate
# off. An open redistributing factor whose allocation has zero active weight
# (its open components all have weight exactly 0, an event of prior
# probability zero) is 0 by the law but belongs to the continuous state, as
# an open zero-weight component under removal; it is read from the weights
# ('weights', draws x K, or NULL when they are not available).
.bt_parameter_factor_states <- function(factor, gate_on, n, weights = NULL){

  own <- if(is.null(factor$inclusion_name)) rep(TRUE, n) else gate_on(factor$inclusion_name)
  if(is.null(factor$weight_name)){
    return(ifelse(own, 1, 0))
  }
  if(!.bt_random_variance_allocation_factor_redistributes(factor)){
    return(ifelse(own, NA_real_, 0))
  }
  others <- rep(FALSE, n)
  open <- matrix(TRUE, nrow = n, ncol = length(factor$peer_inclusion_names))
  for(k in seq_along(factor$peer_inclusion_names)){
    name <- factor$peer_inclusion_names[[k]]
    if(!is.na(name)) open[, k] <- gate_on(name)
    if(k != factor$index) others <- others | open[, k]
  }
  continuous <- others
  if(!is.null(weights)){
    continuous <- continuous | rowSums(weights * open) <= 0
  }

  ifelse(!own, 0, ifelse(continuous, NA_real_, 1))
}

# Per-draw state of a product of multipliers: 0 when one is 0, 1 when every
# one is 1, NA (continuous) otherwise.
.bt_parameter_product_states <- function(states, n){

  zero <- continuous <- rep(FALSE, n)
  for(state in states){
    zero <- zero | (!is.na(state) & state == 0)
    continuous <- continuous | is.na(state)
  }

  ifelse(zero, 0, ifelse(continuous, NA_real_, 1))
}

# Per-draw states of a gate plan: 'atom' is the atom location of the quantity
# in each draw (NA on its continuous part and where it is undefined),
# 'defined' whether the quantity is defined in the draw (a variance
# proportion needs an active component), 'event' its inclusion event (NULL
# when unavailable), and 'known' whether the atom states are determined (the
# mixture indicator of a prior with a point component is monitored). The
# states are read from the posterior draws of 'fit', or from 'model_samples'
# (a matrix of fitted coordinates with one row per draw). With 'with_event',
# a point plan of a mixture or spike-and-slab prior gives the same monitored
# alternative-component membership as parameter_mixed_posterior(conditional = TRUE).
.bt_parameter_gate_states <- function(fit, plan, n, model_samples = NULL,
                                      with_event = FALSE){

  if(is.null(plan)){
    return(NULL)
  }
  if(identical(plan$kind,"ordered_projection")){
    if(is.null(model_samples)) model_samples <- as.matrix(.fit_to_posterior(fit))
    projection <- .bt_ordered_projection(plan$specs,plan$weights,model_samples,plan$prior_list)
    event <- if(length(plan$event_gates)) .condition_event_posterior_mask(
      .condition_event(plan$prior_list,plan$event_gates,"AND"),plan$prior_list,model_samples) else NULL
    return(list(atom=projection$atom,defined=rep(TRUE,n),event=event,known=!any(projection$state=="unavailable"),reason=projection$reason))
  }
  if(identical(plan$kind, "ordered_share")){
    if(is.null(model_samples)) model_samples <- as.matrix(.fit_to_posterior(fit))
    return(.bt_ordered_share_states(plan, n, model_samples, with_event))
  }
  if(identical(plan$kind, "R2_event")){
    if(is.null(model_samples)) model_samples <- as.matrix(.bt_parameter_draw_dependencies(fit, plan$event_gates))
    event <- .bt_R2_event_draws(model_samples, plan$event_gates) == 1
    return(list(atom = ifelse(!event & plan$null_atom, 0, NA_real_),
                defined = rep(TRUE, n), event = event, known = TRUE))
  }
  if(identical(plan$kind, "R2_share")){
    if(is.null(model_samples)) model_samples <- as.matrix(.fit_to_posterior(fit))
    return(.bt_R2_share_states(plan, model_samples))
  }
  if(identical(plan$kind, "R2_leaves")){
    if(is.null(model_samples)) model_samples <- as.matrix(.fit_to_posterior(fit))
    return(.bt_R2_split_gate_states(plan, model_samples, with_event))
  }
  if(identical(plan$kind, "within_block_share")){
    if(is.null(model_samples)){
      indicator <- intersect(plan$source_indicator, colnames(as.matrix(.fit_to_posterior(fit))))
      model_samples <- as.matrix(.bt_variance_share_dependencies(fit, plan$allocation$source,
        unique(c(plan$dependencies, indicator))))
    }
    shares <- random_allocation_variance_shares(plan$allocation, model_samples, attr(fit, "prior_list", exact = TRUE))
    defined <- !is.na(shares[,plan$column])
    event <- if(with_event && length(plan$event_gates) && all(plan$event_gates %in% colnames(model_samples))){
      included <- rep(TRUE, n)
      for(gate in plan$chain_gates){
        included <- included & .bt_random_effect_allocation_gate_draws(gate, model_samples) == 1
      }
      if(!is.null(plan$source_indicator)){
        component <- .bt_component_from_indicator(plan$source_prior, model_samples[,plan$source_indicator])
        included <- included & attr(plan$source_prior, "components", exact = TRUE)[component] == "alternative"
      }
      included
    }
    return(list(atom = rep(NA_real_, n), defined = defined, event = event, known = TRUE,
      event_reason = if(is.null(event) && with_event && length(plan$event_gates))
        "the required block inclusion indicator is unavailable in the supplied draws"))
  }
  gate_columns <- unique(c(
    plan$chain_gates, plan$component_gates, plan$parent_gates, plan$peer_gates
  ))
  source <- if(plan$kind %in% c("component", "total")){
    .bt_parameter_source_point_plan(fit, plan$source, supplied = colnames(model_samples))
  }else{
    NULL
  }
  gate_columns <- unique(c(gate_columns, source$indicator, plan$indicator))
  # the active weights of the allocations whose states read them (a variance
  # proportion, or a redistributing level of an SD or total)
  weight_names <- .bt_parameter_gate_plan_weight_names(plan)
  columns <- unique(c(gate_columns, plan$value_coordinates,
                      if(is.null(model_samples)) .bt_parameter_gate_plan_weight_columns(fit, weight_names)))
  if(is.null(model_samples)){
    model_samples <- if(length(columns) > 0L){
      as.matrix(.bt_parameter_draw_dependencies(fit, columns))
    }else{
      matrix(numeric(), nrow = n, ncol = 0L)
    }
  }else{
    missing <- setdiff(gate_columns, colnames(model_samples))
    if(length(missing) > 0L){
      stop(
        "The draws do not contain the inclusion indicators ",
        paste0("'", missing, "'", collapse = ", "), " of the quantity.",
        call. = FALSE
      )
    }
  }
  if(nrow(model_samples) != n){
    stop("Random-effect inclusion draws do not align with the quantity draws.",
         call. = FALSE)
  }
  defined <- rep(TRUE, n)
  gate_on <- function(name){
    gate <- .bt_random_effect_allocation_gate_draws(
      parameter_name = name,
      posterior = model_samples
    )
    if(is.null(gate)){
      stop(
        "Random-effect allocation inclusion samples are missing Bernoulli indicator '",
        name, "'.",
        call. = FALSE
      )
    }
    gate == 1
  }
  all_on <- function(names){
    out <- rep(TRUE, n)
    for(name in names){
      out <- out & gate_on(name)
    }
    out
  }
  weights_of <- function(weight_name){
    if(is.null(weight_name) || !weight_name %in% weight_names) return(NULL)
    .bt_random_effect_dirichlet_draws(weight_name, model_samples,
                                      attr(fit, "prior_list", exact = TRUE))
  }
  factor_states <- function(factors){
    lapply(factors, function(factor){
      .bt_parameter_factor_states(factor, gate_on, n, weights_of(factor$weight_name))
    })
  }

  if(identical(plan$kind, "inclusion")){
    return(list(
      atom    = as.numeric(gate_on(plan$chain_gates)),
      defined = defined,
      event   = NULL,
      known   = TRUE
    ))
  }
  if(identical(plan$kind, "point")){
    if(isTRUE(plan$unknown) || (isTRUE(plan$atom_free) && is.null(plan$indicator))){
      return(list(atom = rep(NA_real_, n), defined = defined, event = NULL,
                  known = isTRUE(plan$atom_free)))
    }
    component <- if(is.null(plan$indicator)){
      # a prior with one branch
      rep(1L, n)
    }else{
      .bt_component_from_indicator(plan$prior, model_samples[, plan$indicator])
    }
    atom <- plan$locations[component]
    unavailable <- rep(FALSE, n)
    if(length(plan$unresolved)){
      unavailable <- plan$unresolved[component]
      members <- if(is.prior.mixture(plan$prior)) plan$prior else list(plan$prior)
      for(k in which(plan$bernoulli)){
        rows <- which(component == k)
        if(!length(rows)) next
        if(!length(plan$value_coordinates) || !all(plan$value_coordinates %in% colnames(model_samples))){
          unavailable[rows] <- TRUE
          next
        }
        values <- model_samples[rows, plan$value_coordinates, drop = FALSE]
        branch <- members[[k]]
        if(is.prior.factor(branch)) branch <- .bt_random_factor_sd_scalar_prior(branch)
        valid <- if(is.null(branch)) NA else .bt_bernoulli_draws_valid(branch, values)
        if(is.na(valid)){
          unavailable[rows] <- TRUE
        }else if(!valid){
          if(identical(plan$origin, "ordered_total")){
            .bt_ordered_stop("Ordered discrete total draws do not belong to the declared support.", "BayesTools_ordered_invalid_state")
          }
          stop("Bernoulli draws of '", plan$owner, "' do not belong to the declared support.", call. = FALSE)
        }else{
          projected <- as.numeric(values %*% plan$value_weights)
          atom[rows] <- if(is.null(plan$transform)) projected else parameter_transform_forward(projected, plan$transform)
        }
      }
    }
    return(list(
      atom    = atom,
      defined = defined,
      event   = if(isTRUE(with_event) && !is.null(plan$event_components)){
        plan$event_components[component]
      },
      unavailable = unavailable,
      known   = !any(unavailable)
    ))
  }
  if(identical(plan$kind, "var_prop")){
    gates <- .bt_random_effect_summary_allocation_component_gates(
      allocation    = plan$allocation,
      K             = plan$allocation$n_targets,
      model_samples = model_samples
    )
    active <- gates$component_gates == 1 & gates$parent_active
    own <- active[, plan$index]
    others <- rowSums(active[, -plan$index, drop = FALSE]) > 0L
    defined <- own | others
    # the share is defined where the active weight is positive, as its values:
    # an open component of zero weight with every other closed has none
    weights <- weights_of(plan$allocation$weight_name)
    if(!is.null(weights)){
      defined <- defined & rowSums(weights * active) > 0
    }
    return(list(
      atom    = ifelse(defined & !own & others, 0,
                       ifelse(defined & own & !others, 1, NA_real_)),
      defined = defined,
      event   = if(length(plan$event_gates) > 0L) all_on(plan$event_gates),
      known   = TRUE
    ))
  }

  point <- .bt_parameter_source_point_draws(source, model_samples, n)
  if(identical(plan$kind, "component")){
    multiplier <- .bt_parameter_product_states(factor_states(plan$factors), n)
    event <- if(length(plan$chain_gates) > 0L) all_on(plan$chain_gates)
  }else{
    parent_active <- all_on(plan$parent_gates)
    any_on <- rep(TRUE, n)
    own <- rep(1, n)
    if(length(plan$component_gates) > 0L){
      if(isTRUE(plan$allocation$gate_only)){
        # a gate-only total is the source times its gates
        any_on <- all_on(plan$component_gates)
        own <- ifelse(any_on, 1, 0)
      }else{
        # components without a gate are always active
        states <- .bt_random_effect_summary_allocation_component_gates(
          allocation    = plan$allocation,
          K             = plan$allocation$n_targets,
          model_samples = model_samples
        )$component_gates == 1
        any_on <- rowSums(states) > 0L
        own <- if(.bt_random_variance_allocation_redistributes(plan$allocation)){
          # the open components share the incoming variance; with zero active
          # weight (an event of prior probability zero) the total is 0 by the
          # law but continuous, as the closed atom is every gate off
          weights <- weights_of(plan$allocation$weight_name)
          positive <- if(is.null(weights)) any_on else rowSums(weights * states) > 0
          ifelse(!any_on, 0, ifelse(positive, 1, NA_real_))
        }else{
          # the retained fraction sum_{j in A} w_j: 1 for the full set
          ifelse(!any_on, 0, ifelse(rowSums(!states) == 0L, 1, NA_real_))
        }
      }
    }
    multiplier <- .bt_parameter_product_states(
      c(factor_states(plan$allocation$parent_factors), list(own)), n
    )
    # the declared event: the component gates (OR) when every component is
    # gated, the parent gates (AND) otherwise; both kinds together are not
    # one conjunction or disjunction of gates
    event <- if(!isTRUE(plan$all_gated)){
      parent_active
    }else if(length(plan$parent_gates) == 0L){
      any_on
    }
  }
  # a positive source point is an atom of the quantity only where every
  # multiplier of its path is an identity; a zero source point stays 0
  closed <- !is.na(multiplier) & multiplier == 0
  identity <- !is.na(multiplier) & multiplier == 1
  atom <- if(is.null(point)){
    ifelse(closed, 0, NA_real_)
  }else{
    ifelse(closed | (!is.na(point) & point == 0), 0,
           ifelse(!is.na(point) & identity, point, NA_real_))
  }
  fitted_atom <- atom
  if(identical(plan$kind, "component")){
    # a rescaled SD (the original-scale SD c times the fitted SD of a scaled
    # block) puts a point of its scale prior at c times the point
    atom <- atom * plan$scale
  }
  if(isTRUE(plan$square)){
    atom <- atom^2
  }
  if(identical(plan$kind, "component") && plan$scale != 1){
    # an atom of a positive point that leaves the double range is refused
    lost <- !is.na(fitted_atom) & fitted_atom > 0 & (!is.finite(atom) | atom == 0)
    if(any(lost)){
      location <- format(fitted_atom[which(lost)[1L]], digits = 15L)
      .bt_parameter_prior_density_scale_unavailable(
        plan$key, plan$scale,
        if(isTRUE(plan$square)){
          paste0("its atom (c * ", location, ")^2")
        }else{
          paste0("its atom c * ", location)
        }
      )
    }
  }

  list(atom = atom, defined = defined, event = event, known = !is.null(point))
}

# The point plan of the inclusion indicator of a component of a
# spike-and-slab or mixture SD prior (the 'inclusion' random summary): every
# draw is on the atom 1 when the prior's component indicator selects the
# component and on 0 otherwise.
.bt_parameter_indicator_plan <- function(fit, quantity, supplied){

  key <- quantity$extraction_key[[1L]]
  prior <- attr(fit, "prior_list", exact = TRUE)[[key$source_prior]]
  if(!.posterior_components_is_mixture(prior)){
    return(NULL)
  }
  components <- attr(prior, "components", exact = TRUE)
  if(!quantity$component %in% components){
    return(NULL)
  }
  known <- key$source_parameter %in% .bt_parameter_gate_coordinates(fit, supplied)

  list(
    kind        = "point",
    origin      = "indicator",
    prior       = prior,
    locations   = as.numeric(components == quantity$component),
    prior_probabilities = .bt_prior_component_probabilities(prior),
    indicator   = if(known) key$source_parameter,
    unknown     = !known,
    chain_gates = character(),
    event_gates = character(),
    event_rule  = "AND"
  )
}

# The point plan of a quantity of the fitted coordinates of one mixture or
# spike-and-slab prior with point components (a coefficient or a factor level,
# the weighted sum of its coordinates, or a random-effect SD and its one-to-one
# transformations): the image of each component (NA for continuous
# components) and the monitored component indicator of the prior. NULL for
# other quantities.
.bt_parameter_point_plan <- function(fit, quantity, supplied){

  key <- quantity$extraction_key[[1L]]
  random <- identical(key$type, "random_summary")
  if(random){
    source <- .bt_random_scalar_source(fit, key)
    if(is.null(source)) return(NULL)
    prior <- source$prior
    owner <- source$owner
    indicator <- source$indicator
    transform <- .bt_parameter_transform_from_quantity(fit, quantity)
    columns <- dependencies <- source$coordinate
    weights <- 1
  }else if(key$type %in% c("coordinate", "factor_level")){
    dependencies <- key$dependencies
    if(!length(dependencies)) return(NULL)
    prior_list <- attr(fit, "prior_list", exact = TRUE)
    owner <- unique(vapply(dependencies, function(column){
      name <- .bt_parameter_coordinate_owner(prior_list, column)
      if(is.null(name)) NA_character_ else name
    }, character(1)))
    if(length(owner) != 1L || is.na(owner)) return(NULL)
    prior <- prior_list[[owner]]
    indicator <- paste0(owner, "_indicator")
    columns <- .prior_linear_prior_columns(owner, prior)
    weights <- if(identical(key$type, "coordinate")) rep(1, length(dependencies)) else key$weights
    transform <- NULL
  }else return(NULL)

  mixture <- .posterior_components_is_mixture(prior)
  if(!mixture && !is.prior.point(prior) && !is.prior.discrete(prior)) return(NULL)
  members <- if(mixture) prior else list(prior)
  positions <- match(dependencies, columns)
  locations <- vapply(members, function(member){
    location <- .posterior_atoms_point_location(member, length(columns))
    if(is.null(location)) NA_real_ else sum(weights * location[positions])
  }, numeric(1), USE.NAMES = FALSE)
  if(!is.null(transform) && any(!is.na(locations))){
    locations[!is.na(locations)] <- parameter_transform_forward(locations[!is.na(locations)], transform)
  }
  bernoulli <- vapply(members, .posterior_atoms_is_bernoulli, logical(1))
  continuous <- vapply(members, function(member){
    !is.prior.discrete(member) && isFALSE(.bt_prior_has_point_component(member))
  }, logical(1))
  unresolved <- is.na(locations) & !bernoulli & !continuous
  atom_free <- all(is.na(locations)) && !any(bernoulli | unresolved)
  available <- .bt_parameter_gate_coordinates(fit, supplied)
  indicator_known <- !mixture || indicator %in% available
  event <- if(mixture){
    .bt_parameter_point_event_components(prior)
  }else{
    what <- if(random && source$ordered_total) "its ordered total" else "its prior"
    list(components = NULL, reason = paste(what, if(is.prior.point(prior)) "is fixed" else "has no inclusion gate"))
  }
  if(mixture && !indicator_known && is.null(event$reason)){
    event$reason <- "the component indicator of its prior is not monitored"
  }
  independent_expression_inclusion <- if(is.prior.spike_and_slab(prior)){
    inclusion <- .get_spike_and_slab_inclusion(prior)
    if(.is_prior_expression(inclusion)){
      .bt_parameter_independent_inclusion(fit, prior, inclusion)
    }
  }

  list(
    kind        = "point",
    origin      = if(random && source$ordered_total) "ordered_total" else "prior",
    owner       = owner,
    prior       = prior,
    independent_expression_inclusion = independent_expression_inclusion,
    locations   = locations,
    prior_probabilities = if(mixture) .bt_prior_component_probabilities(prior) else 1,
    indicator   = if(mixture && indicator_known) indicator,
    scalar      = random,
    bernoulli   = bernoulli,
    unresolved  = unresolved,
    value_coordinates = if(any(bernoulli) && all(dependencies[weights != 0] %in% available)) dependencies[weights != 0],
    value_weights = weights[weights != 0],
    transform   = transform,
    unknown     = !indicator_known && !atom_free,
    atom_free   = atom_free,
    chain_gates = character(),
    event_components = event$components,
    event_reason     = event$reason,
    event_gates = if(mixture && indicator_known && is.null(event$reason)) indicator else character(),
    event_rule  = "AND"
  )
}

# A continuous probability prior on [0,1] gives a positive inclusion chance.
# Its unknown marginal probability cancels given inclusion when its symbolic
# parameters are separate, declared primitive priors and the slab is autonomous.
.bt_parameter_independent_inclusion <- function(fit, prior, inclusion){

  if(is.prior.point(inclusion) || is.prior.discrete(inclusion) ||
     .bt_prior_has_expression(.get_spike_and_slab_variable(prior))) return(FALSE)
  priors <- attr(fit, "prior_list", exact = TRUE)
  for(parameter in Filter(is.expression, inclusion$parameters)){
    if(length(parameter) != 1L || !is.symbol(parameter[[1L]])) return(FALSE)
    hyperprior <- priors[[as.character(parameter[[1L]])]]
    if(!is.prior.simple(hyperprior) || is.prior.factor(hyperprior) ||
       is.prior.regularized_term(hyperprior) || .bt_prior_has_expression(hyperprior)) return(FALSE)
  }
  TRUE
}

# The inclusion event of a mixture or spike-and-slab prior with point
# components, as the conditional summaries and as_mixed_posteriors() condition
# it (.bt_random_effect_summary_prior_event(), .condition_event_label_posterior_mask()):
# the 'alternative' components of a prior whose components are 'null' and
# 'alternative'. Each included component retains its own continuous or discrete
# law. 'components' is the logical per component of the prior; 'reason'
# states why the prior has no such event.
.bt_parameter_point_event_components <- function(prior){

  components <- attr(prior, "components", exact = TRUE)
  if(!is.character(components) || length(components) != length(prior) ||
     !all(components %in% c("null", "alternative"))){
    return(list(
      components = NULL,
      reason = paste0(
        "its prior has components other than 'null' and 'alternative', which ",
        "define no single inclusion event"
      )
    ))
  }
  event <- components == "alternative"
  if(!any(event)){
    return(list(
      components = NULL,
      reason = "its prior has no 'alternative' component"
    ))
  }

  list(components = event, reason = NULL)
}

# Stops when the point plan of a quantity has no inclusion event for
# parameter_mixed_posterior(conditional = TRUE), naming the source of the plan:
# the point components of a mixture or spike-and-slab prior of the fitted
# coordinates are conditioned on their declared alternatives; the branches of a
# selection prior and the inclusion indicator of a component are not.
.bt_parameter_point_event_check <- function(name, plan){

  refuse <- function(reason){
    stop(
      "The inclusion event of '", name, "' is unavailable: ", reason,
      ". Use 'conditional = FALSE'.",
      call. = FALSE
    )
  }
  if(identical(plan$origin, "selection")){
    refuse(paste0(
      "it is a coordinate of the selection prior of the fit (weight function, ",
      "PET/PEESE, or p-hacking), which has no inclusion event for its coordinates"
    ))
  }
  if(identical(plan$origin, "indicator")){
    refuse("it is the inclusion indicator of a component of its prior")
  }
  if(isTRUE(plan$unknown) && !identical(plan$origin, "ordered_total")){
    refuse(paste0(
      "the component indicator of its prior is not monitored (the point ",
      "components are not in the draws)"
    ))
  }
  if(!is.null(plan$event_reason)){
    refuse(plan$event_reason)
  }

  invisible(NULL)
}

# The fit with the prior of a point plan restricted to its inclusion event: the
# mixture of its 'alternative' components with their prior
# probabilities renormalized to 1 (the component itself when there is one), as
# .condition_event_model_options() builds the models of
# as_mixed_posteriors(conditional = ). The prior density routes then give the
# density of the quantity within the event, as for any prior of that kind.
.bt_parameter_point_conditioned_fit <- function(fit, plan, name){

  if(isFALSE(plan$independent_expression_inclusion)) return(NULL)
  prior_list <- attr(fit, "prior_list", exact = TRUE)
  owner <- prior_list[[plan$owner]]
  if(identical(plan$origin, "ordered_total")){
    total <- if(isTRUE(plan$independent_expression_inclusion)) .get_spike_and_slab_variable(owner$total) else
      .bt_ordered_total_conditioned(prior_list, plan$owner, name)
    return(.bt_parameter_with_restricted_source(fit, plan, total))
  }
  if(isTRUE(plan$independent_expression_inclusion)){
    return(.bt_parameter_with_restricted_source(fit, plan, .get_spike_and_slab_variable(owner)))
  }
  options <- .condition_event_model_options(
    prior_list,
    .condition_event(prior_list, plan$owner, "AND")
  )
  restricted <- lapply(options$prior_lists, `[[`, plan$owner)
  if(length(restricted) == 0L){
    .bt_parameter_impossible_event_stop(name)
  }
  prior <- if(length(restricted) == 1L){
    restricted[[1L]]
  }else{
    prior_mixture(restricted, is_null = rep(FALSE, length(restricted)))
  }
  .bt_parameter_with_restricted_source(fit, plan, prior)
}

# Refuses conditioning on an inclusion event of prior probability zero in this
# model ('reason': why, when known): no draw and no prior mass lies in it. The
# condition carries 'event_probability = 0', so that a caller that conditions
# by default does not take it for a quantity without an inclusion event (whose
# conditional posterior is its unconditional one).
.bt_parameter_impossible_event_stop <- function(name, reason = NULL){

  stop(errorCondition(paste0(
    "The inclusion event of '", name, "' is unavailable: it has prior probability zero in this model",
    if(!is.null(reason)) paste0(" (", reason, ")"), ". Use 'conditional = FALSE'."
  ), class = "BayesTools_no_inclusion_event", call = NULL, event_probability = 0))
}

# Retain the owner's fitted coordinate binding when selecting a subset of its
# mixture. For an ordered SD this changes the total inside the ordered source.
.bt_parameter_with_restricted_source <- function(fit, plan, prior){

  priors <- attr(fit, "prior_list", exact = TRUE)
  owner <- priors[[plan$owner]]
  ordered <- identical(plan$origin, "ordered_total")
  prior <- .prior_density_copy_parent_attributes(prior, if(ordered) owner$total else owner)
  priors[[plan$owner]] <- if(ordered) .bt_ordered_localize_total(owner, prior) else prior
  attr(fit, "prior_list") <- priors
  fit
}

# The declared support of a gated allocation quantity within its inclusion
# event: the catalog support without the points the event excludes (the atom at
# 0 of a gate that is off), and with the points the event can still take (a
# variance proportion of 1). The points of the event are those of the prior
# density restricted to it, so the bounds and their exactness stay the
# catalog's; without a prior density the event's points are not declared and
# the catalog support stays.
.bt_parameter_gate_conditioned_support <- function(support, prior_density){

  if(is.null(support) || length(support$points) == 0L || is.null(prior_density)){
    return(support)
  }
  points <- prior_density$points
  possible <- if(is.data.frame(points) && nrow(points) > 0L) points$x[points$p > 0] else numeric()
  kept <- support$points[vapply(support$points, function(point){
    any(abs(possible - point) <= 1e-12 * max(1, abs(point)))
  }, logical(1))]
  if(length(kept) == length(support$points)){
    return(support)
  }

  .posterior_support_new(
    bounds = support$bounds,
    points = kept,
    exact  = support$exact,
    source = support$source,
    type   = if(length(kept) > 0L) "mixed" else "interval"
  )
}

# The declared support of a point-plan quantity within its inclusion event: the
# catalog support of the quantity under the prior restricted to the event
# (.bt_parameter_point_conditioned_fit()), from the machinery that declares the
# unconditional support (the union of the included components' supports on
# the scale of the quantity, exact where the catalog declares it exact for that
# prior, and without the points of the point components that the event leaves
# out). The unconditional support of the catalog would keep the bounds and
# point of the point components and so misdeclare the support of the draws.
.bt_parameter_point_conditioned_support <- function(fit, plan, quantity){

  if(identical(quantity$extraction_key[[1L]]$type, "R2_part")){
    return(.posterior_support_new(quantity$support[[1L]]$bounds, source = "catalog", type = "interval"))
  }
  restricted <- .bt_parameter_point_conditioned_fit(fit, plan, quantity$canonical_name)
  if(is.null(restricted)) return(NULL)
  .bt_parameter_catalog_quantity_support(
    object   = restricted,
    quantity = quantity
  )
}

# The point plan of a coordinate of the selection prior of the fit (a
# weight-function, publication-bias, or publication-bias mixture prior): the
# value each branch of the prior gives the coordinate, NA where it is
# continuous (JAGS-deterministic-nodes-selection.R and
# JAGS-deterministic-nodes-phacking.R), and the monitored branch indicator of a
# mixture. NULL for other quantities and when a branch value is not
# classified (e.g. a weight or p-hacking prior with its own point mass).
.bt_parameter_selection_plan <- function(fit, quantity, supplied){

  key <- quantity$extraction_key[[1L]]
  if(!identical(key$type, "coordinate") || length(key$dependencies) != 1L){
    return(NULL)
  }
  coordinate <- key$dependencies[[1L]]
  prior_list <- attr(fit, "prior_list", exact = TRUE)
  selection_priors <- Filter(function(prior){
    is.prior(prior) && (is.prior.weightfunction(prior) || is_prior_bias(prior) ||
                          is_prior_phacking(prior) || inherits(prior, "prior.bias_mixture"))
  }, prior_list)
  if(length(selection_priors) != 1L){
    return(NULL)
  }
  prior <- selection_priors[[1L]]
  branches <- lapply(.selection_normalize_priors(prior), .selection_branch_info)

  continuous <- function(parameter_prior){
    if(isFALSE(.bt_prior_has_point_component(parameter_prior))) NA_real_ else NULL
  }
  spec <- .bt_dnode_omega_spec(prior)
  bins <- if(spec$n_bins == 1L) "omega" else paste0("omega[", seq_len(spec$n_bins), "]")
  value_of <- if(coordinate %in% bins){
    bin <- match(coordinate, bins)
    function(branch){
      selection <- branch$selection
      if(!is.null(selection) && identical(selection$weights$type, "independent") &&
         !isFALSE(.bt_prior_has_point_component(selection$weights$prior))){
        return(NULL)
      }
      .bt_convergence_selection_bin_values(selection, spec$global_cuts)[[bin]]
    }
  }else if(coordinate %in% c("PET", "PEESE")){
    function(branch){
      if(!identical(branch$type, coordinate)){
        return(0)
      }
      NULL
    }
  }else if(coordinate %in% c("alpha", "pi_null", "beta_null", "phack_kind")){
    function(branch){
      phacking <- branch$phacking
      if(is.null(phacking)){
        return(0)
      }
      if(identical(coordinate, "phack_kind")){
        return(as.numeric(.phack_kind(phacking$form)))
      }
      if(identical(coordinate, "alpha")){
        return(continuous(phacking$alpha))
      }
      constants <- phack_backend_constants(
        phacking$form, phacking$source, phacking$destination, target = phacking$target
      )
      per_alpha <- constants[[paste0(coordinate, "_per_alpha")]]
      if(isTRUE(per_alpha == 0)){
        return(0)
      }
      continuous(phacking$alpha)
    }
  }else{
    return(NULL)
  }
  # the PET and PEESE branch values are those of their own component priors
  component_priors <- .selection_normalize_priors(prior)
  locations <- vapply(seq_along(branches), function(i){
    value <- value_of(branches[[i]])
    if(is.null(value) && coordinate %in% c("PET", "PEESE")){
      value <- continuous(component_priors[[i]])
    }
    if(is.null(value)) Inf else as.numeric(value)
  }, numeric(1))
  if(any(is.infinite(locations))){
    return(NULL)
  }

  indicator <- NULL
  known <- TRUE
  if(length(branches) > 1L){
    indicator <- "bias_indicator"
    known <- indicator %in% .bt_parameter_gate_coordinates(fit, supplied)
  }

  list(
    kind        = "point",
    origin      = "selection",
    prior       = prior,
    locations   = locations,
    prior_probabilities = if(length(branches) > 1L){
      .bt_prior_component_probabilities(prior)
    }else{
      1
    },
    indicator   = if(known) indicator,
    unknown     = !known,
    chain_gates = character(),
    event_gates = character(),
    event_rule  = "AND"
  )
}

# How the point components of a scale prior enter the draws: the location of
# each component that is a point prior (NA for continuous components) and the
# name of the monitored mixture indicator (<source>_indicator, the indicator
# JAGS monitors for a mixture prior of that name); NULL for sources without a
# scale prior (.bt_allocation_scale_prior()).
.bt_parameter_source_point_plan <- function(fit, source, supplied){

  prior <- .bt_allocation_scale_prior(source, attr(fit, "prior_list", exact = TRUE))
  if(!is.prior(prior)){
    return(NULL)
  }
  if(is.prior.point(prior)){
    return(list(locations = prior$parameters[["location"]], indicator = NULL,
                prior = prior))
  }
  if(is.prior.simple(prior)){
    return(list(locations = NA_real_, indicator = NULL, prior = prior))
  }
  if(!is.prior.mixture(prior) && !is.prior.spike_and_slab(prior)){
    return(NULL)
  }
  locations <- vapply(seq_along(prior), function(i){
    component <- prior[[i]]
    if(is.prior.point(component)) component$parameters[["location"]] else NA_real_
  }, numeric(1))
  indicator <- paste0(.bt_random_sd_binding_source_name(source), "_indicator")
  if(all(is.na(locations))){
    return(list(locations = NA_real_, indicator = NULL, prior = prior))
  }
  if(!indicator %in% .bt_parameter_gate_coordinates(fit, supplied)){
    # the atom states of the source are not in the draws
    return(list(locations = locations, indicator = NULL, prior = prior,
                unknown = TRUE))
  }

  list(locations = locations, indicator = indicator, prior = prior)
}

# The fit supplies sampled or structural coordinates. An explicit draw matrix
# may additionally carry declared sources that were not monitored during fitting.
.bt_parameter_gate_coordinates <- function(fit, supplied){

  coordinates <- parameter_coordinates(fit)
  c(coordinates$coordinate_name[coordinates$monitor_status %in% c("sampled", "structural")], supplied)
}

# Per-draw point location of the scale source (NA on its continuous
# components), or NULL when the atom states of the source are unknown.
.bt_parameter_source_point_draws <- function(source_plan, model_samples, n){

  if(is.null(source_plan) || isTRUE(source_plan$unknown)){
    return(NULL)
  }
  if(is.null(source_plan$indicator)){
    return(rep(source_plan$locations[[1L]], n))
  }
  component <- .bt_component_from_indicator(
    source_plan$prior,
    model_samples[, source_plan$indicator]
  )

  source_plan$locations[component]
}
