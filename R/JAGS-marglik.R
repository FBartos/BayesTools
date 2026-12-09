#' @title Compute marginal likelihood of a 'JAGS' model
#'
#' @description A wrapper around
#' \link[bridgesampling]{bridge_sampler} that automatically
#' computes likelihood part dependent on the prior distribution
#' and prepares parameter samples. \code{log_posterior} must
#' specify a function that takes a named parameter list, the data, and any
#' additional arguments, and returns the log likelihood of the model part.
#'
#' @param fit model fitted with [JAGS_fit()], posterior
#' samples obtained with \link[rjags]{rjags-package}, or a fit of the
#' \pkg{runjags} package (its stored chains are read as they are, without
#' \pkg{runjags}; a fit with a \code{mutate} function is refused, pass
#' \code{coda::as.mcmc.list(fit)} and its priors as \code{prior_list} instead).
#' Derived-draw views are refused with
#' \code{BayesTools_draws_view_inference_unavailable} (also
#' \code{BayesTools_draws_view_unavailable}); use \code{fit$original_fit}.
#' Draws of applied quantities (draw metadata \code{apply_modifiers = TRUE},
#' [parameter_draws()]) are refused with
#' \code{BayesTools_apply_modifiers_supplied}.
#' @param log_posterior function that takes a named list of samples, the data,
#' and additional list of parameters passed as \code{...} as input and
#' returns the log of the unnormalized posterior density of the model part
#' @param data list containing data to fit the model (not including data for the formulas)
#' @param prior_list named list of prior distributions
#' (names correspond to the parameter names) of parameters not specified within the
#' \code{formula_list}. For \code{BayesTools_fit} objects, stored non-formula
#' priors are used when \code{prior_list = NULL}; a supplied prior must specify
#' the same prior as the stored prior of the same name (distribution,
#' parameters, truncation, \code{multiply_by}, and mixture components and
#' weights; an error of class \code{BayesTools_refit_required} otherwise),
#' while stored priors omitted from \code{prior_list} stay allowed. Formula
#' priors are taken from
#' the stored formula metadata: a formula prior supplied here is ignored when
#' it specifies the same prior as the fitted formula prior (distribution,
#' parameters, truncation, contrast, \code{multiply_by}, and mixture
#' components and weights) and is an error otherwise.
#' @param formula_list named list of formulas to be added to the model
#' (names correspond to the parameter name created by each of the formula). For
#' \code{BayesTools_fit} objects with stored formula-design metadata, formula
#' inputs can be omitted; if supplied, they are rebuilt only to check exact
#' consistency with the fitted design and never replace fitted replay metadata.
#' Fits without versioned formula-design metadata must be refitted: they stop
#' with an error of class `BayesTools_refit_required` (see
#' [JAGS_validate_fit_contract()]).
#' @param formula_data_list named list of data frames containing data for each formula
#' (names of the lists correspond to the parameter name created by each
#' formula). When supplied for a fitted formula, these data must exactly match
#' the fitted original-scale formula source snapshot.
#' @param formula_prior_list named list of named lists of prior distributions
#' (names of the lists correspond to the parameter name created by each of the formula and
#' the names of the prior distribution correspond to the parameter names) of parameters specified
#' within the \code{formula}
#' @param formula_scale_list named list of named lists for standardizing continuous predictors
#' (names of the lists correspond to the parameter name created by each of the formula).
#' Each entry should be a named list where continuous predictors with \code{TRUE} values will
#' be standardized. Defaults to stored fit metadata when available and to
#' \code{NULL} (no standardization) otherwise.
#' @param add_parameters character vector of additional monitored posterior
#' parameter names to include in the bridge-sampling state and in the
#' `parameters` object passed to `log_posterior`. These are for free stochastic
#' JAGS nodes that are not owned by `prior_list`, such as special likelihood
#' parameters, and `log_posterior` must add their prior density. Deterministic
#' nodes computed from other parameters are not valid bridge coordinates;
#' reconstruct them inside `log_posterior` or, for row-shaped external SD
#' sources, with a `parameter_source(values = ...)` callback. Linearly
#' dependent bridge coordinate draws are rejected. The `parameters` object is a named superset of
#' prior-owned and additional values; user code should index it by name, for
#' example `parameters[["tau"]]`. Parameters already covered by `prior_list`
#' must not be listed here. For Dirichlet priors generated through BayesTools,
#' add the monitored auxiliary `prior_par_eta_*` coordinates when needed, not
#' the normalized simplex coordinates owned by the prior.
#' @param add_bounds list with two named numeric vectors, \code{"lb"} and
#' \code{"ub"}, containing lower and upper bounds for every
#' \code{add_parameters} entry. The vectors are named by the
#' \code{add_parameters} entries (every entry, no others), contain no
#' \code{NA}, and satisfy \code{lb < ub}; \code{-Inf} and \code{Inf} are
#' allowed. Must be supplied whenever \code{add_parameters} is non-empty.
#' Bounds of the coordinates BayesTools adds for formula random effects are
#' inferred; a supplied bound for such a coordinate must agree with the
#' inferred one.
#' @param bridge_context whether the \code{log_posterior} callback receives a
#' read-only \code{bridge_context} argument. Defaults to \code{FALSE}, preserving
#' the historical \code{log_posterior(parameters, data, ...)} call. \code{TRUE}
#' supplies the complete context. \code{"nodes"} supplies a lightweight context
#' containing only its exact flat named \code{nodes} vector.
#' \code{"marginal"} supplies those nodes plus exact observation-level
#' covariance contributions for bridge-marginalized Gaussian random effects.
#' A context contains
#' the current independent bridge state and BayesTools-resolved deterministic
#' formula/random-effect nodes; it is not necessarily an original MCMC
#' posterior row. For a formula block fitted with
#' \code{random_effects_compile(marginalized = ...)}, the SD coordinates and
#' priors stay in the bridge target, but without a context
#' (\code{FALSE}, the default) the callback receives neither the SD values nor
#' the covariance: it must reconstruct them from primitive coordinates
#' (\code{add_parameters} or its own evaluator) or request \code{"marginal"}
#' or \code{"full"} (\code{TRUE}); the evidence of a callback that ignores the
#' fitted random-effect covariance is the evidence of a model without it.
#' @param bridge_context_node_names optional character vector selecting an exact
#' subset of the complete context's named `nodes` vector for
#' `bridge_context = "nodes"` or `"marginal"`. The default, `NULL`, retains
#' every node. The complete context cannot be subset. Missing requested names
#' are errors.
#' @param formula_random_prior_list optional named list of `prior_random()`
#' objects for random effects in `formula_list`. Bridge sampling for formula
#' random effects requires the `prior_random()` interface because the
#' stochastic bridge coordinates are the standardized latent effects and
#' correlation primitives; a fit without their posterior samples
#' (`random_monitor(latent = TRUE)`) stops with an error of class
#' `BayesTools_refit_monitoring` (also `BayesTools_refit_required`). For \code{BayesTools_fit} objects with stored
#' formula-design metadata, this can be omitted unless formula inputs are being
#' supplied for a strict consistency check. Supplied callbacks never replace
#' callbacks stored in the fitted formula design.
#' @param formula_random_effects_compile_list optional named list of
#' `random_effects_compile()` objects. When formula inputs are supplied for
#' bridge-sampling rebuild/validation, this must match the fitted
#' random-effect compilation policy; otherwise a fitted marginalized model would
#' not be rebuilt as the same model.
#' @param formula_random_effects_marginalize_list optional named list
#' identifying fitted formula random-effect blocks whose covariance is required
#' by the bridge target. Selected sampled blocks are integrated analytically
#' only in the bridge target; blocks already fitted as marginalized expose the
#' same covariance contract without changing the fitted model. Each
#' formula-parameter entry can be
#' a character vector of block names, which requests a dense covariance, or a
#' named list with `blocks` and optional `row_blocks`. `row_blocks` must
#' partition the formula rows and may not separate any structurally nonzero
#' selected random-effect covariance; it requests the exact factorized block
#' representation described below. With `row_blocks`, `factor_state = TRUE`
#' additionally requests a compact exact contract that separates invariant
#' factor plans from draw-varying coefficient factors and row scales. Every
#' selected sampled Gaussian latent block is removed from the bridge coordinates
#' and formula predictor. Already-marginalized blocks have no latent coordinates
#' to remove. All SD,
#' allocation, correlation, and other covariance parameters and their priors
#' remain in the target. This requires `bridge_context = "marginal"` or the full
#' context. The likelihood callback is responsible for adding the supplied
#' covariance to its observation covariance.
#' @param maxiter maximum number of iterations for the
#' \link[bridgesampling]{bridge_sampler}
#' @param repetitions number of independent bridge-sampling repetitions.
#' @param method bridge transformation passed to
#' \link[bridgesampling]{bridge_sampler}; either `"normal"` or `"warp3"`.
#' @param cores number of cores used by \link[bridgesampling]{bridge_sampler}.
#' Defaults to one. Parallel workers must be able to load every package used by
#' \code{log_posterior}; these can be supplied through the upstream
#' \code{packages} argument in \code{...}.
#' @param seed optional integer seed for the random bridge-sampling proposal
#' draws. The caller's random-number state (`.Random.seed` and `RNGkind()`) is
#' restored afterwards. The default, `NULL`, draws from the caller's
#' random-number stream, so the estimate depends on that stream.
#' @param silent whether the bridge-sampling progress output is suppressed,
#' defaults to \code{TRUE}. Known iteration counts exceeding \code{maxiter}
#' always signal a diagnostic warning, independently of progress output.
#' @param nonfinite handling of non-finite repetition-level log marginal
#' likelihoods. The default, `"error"`, aborts with an error of class
#' `BayesTools_marglik_repetition_failure` that names the cause of every failed
#' repetition. `"drop"` aggregates only the remaining finite repetitions, emits
#' a warning, and records every excluded repetition in the returned
#' diagnostics; it stops with the same error class when no repetition is
#' finite.
#' @param ... additional argument to the \link[bridgesampling]{bridge_sampler}
#' and \code{log_posterior} function. The upstream-only `use_neff` logical
#' control defaults to `TRUE`; an explicitly supplied value is passed to the
#' sampler. The upstream-only controls `packages`, `use_neff`, `varlist`,
#' `envir`, `rcppFile`, `param_types`, and `verbose` are not forwarded to
#' `log_posterior`, including for exact zero-dimensional evaluation. Warnings
#' signaled in the calling R process while evaluating callback arguments or the
#' callback body are recorded in `diagnostics$upstream_warnings` and muffled on
#' both the exact and sampler routes. Callback warnings from parallel worker
#' processes are not relayed to this diagnostic field. Errors retain the
#' `Bridge sampling failed:` context.
#'
#' @details Row-shaped external random-effect SD sources, such as
#' `random_sd_source("tau", shape = "row")`, must be reconstructable during
#' bridge sampling. A source computed from other parameters, for example
#' `tau[i] <- s * tau_data[i]`, is deterministic and must be supplied as
#' `parameter_source("tau", shape = "row", values = function(parameters,
#' data, n_rows) ..., inputs = ...)`. The `values` function is evaluated from
#' the parameters it declares in `inputs` and the original-scale formula data
#' stored at fit time; it must return finite, non-negative row values on the
#' support of the model.
#' Any callback data must therefore be included in `formula_data_list` when
#' fitting. Data supplied only to `JAGS_bridgesampling()` do not extend or
#' replace the fitted source snapshot. Posterior columns named `tau[1]`, ...,
#' `tau[n]` with non-negative lower bounds in `add_bounds` are valid only when
#' every `tau[i]` is a free stochastic node whose prior density `log_posterior`
#' adds. Supplying deterministic nodes as bridge coordinates makes the target
#' improper; such rank-deficient bridge coordinate draws are rejected with an
#' error. Rank is checked both on the supplied coordinates before bound
#' transformations and on the transformed coordinates used by the proposal.
#' Each rank check rescales a local diagnostic copy of finite, nonzero columns
#' before standardization to avoid variance overflow or underflow. Supplied
#' coordinates and sampler bounds retain their original values.
#' Constant columns retain their existing sampler handling.
#'
#' If every bridge coordinate is fixed by a point prior,
#' `JAGS_bridgesampling()` evaluates `log_posterior` once at the reconstructed
#' fixed parameter values. The returned marginal likelihood is exact and uses
#' the aggregation rule `"exact_zero_dimensional"`; no bridge repetitions are
#' performed. A target that declares no coordinate at all (no non-formula
#' prior, formula prior, or `add_parameters` entry, for example raw draws with
#' `prior_list` omitted) is an error of class `BayesTools_marglik_input`, not
#' an exact evaluation.
#'
#' `use_neff` is passed to \link[bridgesampling]{bridge_sampler} as the logical
#' flag that upstream defines. \pkg{bridgesampling} computes the effective
#' sample size itself, from the merged integrand matrix, and accepts no
#' caller-supplied value: a numeric `use_neff` is a length-`>1` condition
#' upstream and aborts the sampler. Per-chain effective sample sizes therefore
#' cannot be injected here; the merged-chain ESS is conservative, because
#' concatenating chains that have not mixed inflates the estimated
#' autocorrelation and so lowers the ESS.
#'
#' When `bridge_context = TRUE`, the callback receives an object of class
#' `BayesTools_bridge_context` with fields `state`, `state_matrix`, `nodes`,
#' `prior_parameters`, `formula_prior_parameters`, `formula_parameters`,
#' `add_parameters`, `random`, `marginalized_random`, `node_info`, and
#' `metadata`. The `state` field
#' contains the independent bridge coordinates and the completed fixed-zero
#' random-effect latents (latent coordinates of fixed-zero blocks, which are not
#' bridge dimensions). The `add_parameters` field contains only the
#' `add_parameters` supplied by the caller: the coordinates BayesTools adds for
#' formula random effects (standardized latent effects and correlation
#' primitives) are not additional parameters, so a callback that adds densities
#' for additional parameters does not count them twice. They are part of `state`
#' and `nodes`, and `node_info` labels them `source = "random_latent"`,
#' `owner = "formula"`, `role = "random_latent"`. The `nodes` field is a flat
#' named numeric vector that also includes deterministic BayesTools-resolved
#' nodes such as normalized Dirichlet allocation weights reconstructed from
#' `prior_par_eta_*` coordinates. The `node_info` field records the owner and
#' role of each exposed node. The `random` field contains structured
#' random-effect block state including resolved SDs, allocation weights,
#' correlations, Cholesky factors, covariance matrices where row-invariant, and
#' row-indexed SD source values where applicable. Each random block is keyed by
#' formula parameter and block name, and contains `block_name`, `compile_mode`,
#' `dimensions`, `levels`, `scale`, `allocation`, `correlation`, `covariance`,
#' `latent`, and `nodes` fields. The `scale$column_sd` and `covariance` of a
#' block are those of its random effects: an SD prior with a `multiply_by`
#' multiplier (see [prior_random()]) contributes the multiplier times its SD
#' parameter, whose own value the `nodes` hold.
#'
#' When `bridge_context = "nodes"`, the callback receives an object inheriting
#' from `BayesTools_bridge_context` with only the `nodes` field. Its values and
#' names are identical to the `nodes` field in the complete context for the
#' same bridge state. Random-effect replay metadata that is invariant across
#' states is compiled once before bridge sampling.
#'
#' When `bridge_context = "marginal"`, the callback receives the same exact
#' `nodes` vector plus `marginalized_random`. If `bridge_context_node_names` is
#' supplied, `nodes` is the requested exact subset in the requested order. The latter is keyed by formula
#' parameter and contains `representation`, `blocks`, `structures`, `row_names`,
#' and `dimension`. Without `row_blocks`, `representation = "dense"` and the
#' `covariance` field equals the sum of \eqn{ZGZ'} over exactly the requested
#' random-effect blocks. With validated `row_blocks`,
#' `representation = "factor"`; `row_blocks` gives the exact observation
#' partition and `factors` contains dense, ordinary grouped
#' \eqn{Z_b G_b Z_b'}, or known-group covariance factors. This avoids
#' materializing zero cross-block entries. For requests with
#' `factor_state = TRUE`, the marginal context instead reports
#' `representation = "factor_state"`, with invariant `factor_plans` and
#' draw-varying `factor_states`; the complete context and direct covariance
#' evaluator retain the full representation. All representations define the
#' same covariance without approximation.
#'
#' @examples \dontrun{
#' # simulate data
#' set.seed(1)
#' data <- list(
#'   x = rnorm(10),
#'   N = 10
#' )
#' data$x
#'
#' # define priors
#' priors_list <- list(mu = prior("normal", list(0, 1)))
#'
#' # define likelihood for the data
#' model_syntax <-
#'   "model{
#'     for(i in 1:N){
#'       x[i] ~ dnorm(mu, 1)
#'     }
#'   }"
#'
#' # fit the models
#' fit <- JAGS_fit(model_syntax, data, priors_list, seed = 1)
#'
#' # define log posterior for bridge sampling
#' log_posterior <- function(parameters, data){
#'   sum(dnorm(data$x, parameters$mu, 1, log = TRUE))
#' }
#'
#' # get marginal likelihoods
#' marglik <- JAGS_bridgesampling(
#'   fit, log_posterior, data, priors_list, seed = 1
#' )
#' }
#' @return A `BayesTools_marglik` object that also has the class `bridge` of
#' released versions, so that `bridgesampling::bf()`, `post_prob()` and
#' `logml()` apply to it. For a single repetition, `niter` and `method` of the
#' upstream result are kept at the top level, and the result prints as that
#' object did (one line added when `maxiter` was exceeded). Failed, manual,
#' exact and repeated results print a BayesTools summary.
#' `summary()` and `bridgesampling::error_measures()` of a result forward to the
#' sampler result stored in `diagnostics$upstream` (the `bridge` summary and
#' error measures of one repetition, the `bridge_list` ones of repetitions); a
#' failed, manual or exact result stores none and stops with an error of class
#' `BayesTools_marglik_sampler_result_unavailable` (parent
#' `BayesTools_marglik_unavailable`). `logml` is one scalar natural-log
#' marginal likelihood, aggregated as the median of finite repetition-level
#' log marginal likelihoods. `repetitions` contains one diagnostic row per
#' bridge repetition, `aggregation` records the aggregation and failure policy,
#' and `diagnostics$upstream` retains the original `bridgesampling` result.
#' Top-level `success` records estimate availability. The separate logical
#' `iteration_limit_exceeded` is `TRUE` when any known repetition count exceeds
#' `maxiter`, `FALSE` when all counts are known and none exceeds it, and `NA`
#' when counts are unavailable or partly unknown without a known excess.
#' Manual/imported and exact zero-dimensional results have `NA`; historical
#' schema-1 objects may omit the field, meaning unavailable telemetry.
#' This flag does not assert convergence: counts can include upstream retries,
#' including a successful retry whose total count exceeds `maxiter`.
#'
#' A model with improper priors ([prior_jeffreys()]) enters through their
#' unnormalized kernels, so its marginal likelihood is defined only up to the
#' constant they share. The result then has the field `improper_priors`, a
#' character vector of `"location"` and `"scale"` named by the model
#' parameters (formula intercepts by their nodes, e.g. `mu_intercept`) and
#' sorted by name, and its print and summary add a line that lists them; the
#' field is absent without improper priors. The record is the union of the
#' improper priors of the prior lists and of the fit's own prior list: a fit
#' drawn under an improper prior carries it whatever `log_posterior`
#' evaluates (also when its kernel is moved into the callback). Compare such a value only with
#' models that carry the same improper priors: [ensemble_inference()],
#' [models_inference()] and [mix_posteriors()] refuse other sets, whereas
#' `bridgesampling::bf()` and `post_prob()` do not check it.
#'
#' The columns of `repetitions` are `repetition`, `logml`, `niter` (iterations
#' used), `mcse` (Monte Carlo standard error of `logml`), `finite` (whether
#' `logml` is finite), `within_maxiter` (whether `niter` did not exceed
#' `maxiter`; `TRUE` when the iteration count is unknown), `success` (`finite`
#' and `within_maxiter`), `warning` and `error` (the description of an
#' exceeded iteration limit or of a non-finite estimate, `NA` otherwise),
#' `method`, `n_chains`, and `n_draws`. Only non-finite repetitions are
#' excluded from the aggregate, so `aggregation$n_included` counts the finite
#' repetitions: a finite repetition that exceeded `maxiter` has
#' `success = FALSE` and is still aggregated.
#' Known excess counts always warn with class `BayesTools_marglik_iteration_limit`
#' (parent `BayesTools_marglik_diagnostic`; fields `repetitions`, the affected
#' diagnostic rows, `maxiter`, and `upstream_warnings`). A flagged result also
#' prints a visible iteration-count diagnostic. Finite aggregation and top-level
#' success availability are unchanged; legacy repetition `success` and
#' `within_maxiter` retain their unknown-count convention.
#'
#' Rank refusals have class `BayesTools_marglik_rank_deficiency` (parent
#' `BayesTools_marglik_input`), with fields `reason`, `rank`, `n_coordinates`,
#' `n_draws`, and `dependent_coordinates`. These describe the finite, varying
#' diagnostic sample checked by the existing QR tolerance. The reason
#' `"insufficient_draws"` means that `n_draws <= n_coordinates` prevents full
#' centered rank; `"dependent_coordinates"` means observed numerical rank loss
#' despite a sufficient raw row count. These observations are nonexclusive and
#' neither certifies a structural cause or a guaranteed remedy. Duplicate rows
#' remain counted. Coordinate names are the complete, basis-dependent QR-pivot
#' tail when available, otherwise `character(0)`; they do not identify uniquely
#' faulty or deterministic nodes.
#'
#' Priors with parameters given as expressions (such as the point prior of a
#' formula coefficient whose location is an `expression()`, also as a
#' component of a mixture or spike-and-slab prior) have no prior density that
#' R evaluates, so bridge sampling is unavailable for them: after the checks
#' of `fit`, of the names in `prior_list`, and of `add_parameters` and
#' `add_bounds`, and after the refusal of discrete priors, and before any
#' prior density or `log_posterior` is evaluated, the call stops with an
#' error of class
#' `BayesTools_marglik_prior_expression` (parent `BayesTools_marglik_input`).
#' Its field `parameters` holds the names of those priors as declared, named
#' by the formula parameter for the priors of a formula (an empty name for
#' the priors of `prior_list`).
#'
#' Condition classes: a non-finite repetition under `nonfinite = "error"`, and
#' the absence of any finite repetition under `"drop"`, stop with an error of
#' class `BayesTools_marglik_repetition_failure` (fields `repetitions`, the
#' failed rows, and `upstream_warnings`). Errors of the likelihood callback
#' keep their own classes and fields, with the `Bridge sampling failed:`
#' context in the message and the muffled warnings in `upstream_warnings`.
#' A state outside the support of the model (for example an out-of-support
#' row-indexed random-effect SD source value) signals an error of class
#' `BayesTools_marglik_out_of_support` while the parameters are reconstructed;
#' the bridge target treats it as zero density, and the direct reconstruction
#' functions (such as [JAGS_marglik_parameters_formula()]) let it escape. The
#' two classes belong to no shared parent class; callers match the class, not
#' the message.
#'
#' A `NA` returned by `log_posterior` on the sampler route is no density. At a
#' posterior draw the model cannot be evaluated where it was sampled: the call
#' stops with an error of class `BayesTools_marglik_callback_na` (parent class
#' `BayesTools_marglik_input`; field `n_posterior_na`, the number of affected
#' posterior draws, and `upstream_warnings`). At a proposal draw the `NA` is
#' evaluated as `-Inf` (zero density) and the call signals a warning of the same
#' classes that reports the share of proposal draws (fields `n_proposal_na` and
#' `n_proposal`); the estimate and its `success` are not otherwise affected. The
#' counts are those that \pkg{bridgesampling} reports for the replaced
#' evaluations. The exact zero-dimensional evaluation and `NA` priors keep their
#' own errors.
#'
#' This policy is defined for `method = "normal"`; `method = "warp3"` is
#' outside it. `bridgesampling` evaluates the callback at warped draws and
#' takes their exponentials in extended-range arithmetic, which stops on an `NA`
#' with the unclassed upstream error "Bridge sampling failed: NAs are not
#' allowed in subscripted assignments" (no `BayesTools_marglik_callback_na`),
#' and the warnings that it words for `warp3` evaluations are not classified
#' either. A callback used with `warp3` must not return `NA`.
#'
#' @export
JAGS_bridgesampling <- function(fit, log_posterior, data = NULL, prior_list = NULL, formula_list = NULL, formula_data_list = NULL, formula_prior_list = NULL, formula_scale_list = NULL,
                                add_parameters = NULL, add_bounds = NULL, maxiter = 10000, silent = TRUE,
                                formula_random_prior_list = NULL,
                                formula_random_effects_compile_list = NULL,
                                formula_random_effects_marginalize_list = NULL,
                                bridge_context = FALSE,
                                bridge_context_node_names = NULL,
                                repetitions = 1L,
                                method = c("normal", "warp3"),
                                nonfinite = c("error", "drop"), cores = 1,
                                seed = NULL, ...){

  if(inherits(fit, "BayesTools_draws_view")){
    stop(.bt_draws_view_condition(
      "BayesTools_draws_view_inference_unavailable",
      "Bridge sampling is unavailable for a derived-draw view. Use 'JAGS_bridgesampling()' on 'fit$original_fit'.",
      operation = "bridge"
    ))
  }
  # The bridge callback may capture this frame and be sent to workers.
  attr(fit, "runtime_state") <- NULL
  # A seeded call leaves the caller's random-number state as it found it.
  if(!is.null(seed)){
    rng_state <- .bt_rng_state()
    on.exit(.bt_rng_restore(rng_state), add = TRUE)
  }
  ### check input
  bridge_context <- .bt_JAGS_bridge_context_mode(bridge_context)
  if(!is.null(bridge_context_node_names)){
    if(!is.character(bridge_context_node_names) ||
       anyNA(bridge_context_node_names) ||
       any(!nzchar(bridge_context_node_names)) ||
       anyDuplicated(bridge_context_node_names)){
      stop("'bridge_context_node_names' must be NULL or a unique character vector.",
           call. = FALSE)
    }
    if(!bridge_context %in% c("nodes", "marginal")){
      stop(
        "'bridge_context_node_names' requires bridge_context = 'nodes' or 'marginal'.",
        call. = FALSE
      )
    }
  }
  check_int(repetitions, "repetitions", lower = 1)
  method <- match.arg(method)
  check_bool(silent, "silent")
  check_int(maxiter, "maxiter", lower = 1)
  check_int(cores, "cores", lower = 1)
  check_int(seed, "seed", lower = -.Machine$integer.max, upper = .Machine$integer.max,
            allow_NULL = TRUE, allow_NA = FALSE)
  nonfinite <- match.arg(nonfinite)
  if(!is.function(log_posterior)){
    stop("'log_posterior' must be a function.", call. = FALSE)
  }
  if(inherits(fit, "error")){
    # JAGS_fit() returns the backend condition when fitting fails.
    fitting_error <- sub("[.[:space:]]+$", "", conditionMessage(fit))
    stop(
      "Bridge sampling is unavailable because the model fit failed: ",
      fitting_error, ".",
      call. = FALSE
    )
  }
  if(inherits(fit, "BayesTools_fit")){
    parameter_coordinates(fit)
  }

  formula_context <- .bt_JAGS_bridge_formula_context(
    fit = fit,
    formula_list = formula_list,
    formula_data_list = formula_data_list,
    formula_prior_list = formula_prior_list,
    formula_scale_list = formula_scale_list,
    formula_random_prior_list = formula_random_prior_list,
    formula_random_effects_compile_list = formula_random_effects_compile_list
  )
  formula_design_list <- formula_context$formula_design_list
  formula_list <- formula_context$formula_list
  formula_data_list <- formula_context$formula_data_list
  formula_prior_list <- formula_context$formula_prior_list
  .bt_JAGS_bridge_check_no_allocation_inclusion(formula_design_list)
  marginal_random_spec <- .bt_JAGS_bridge_marginal_random_spec(
    formula_design_list = formula_design_list,
    formula_random_effects_marginalize_list = formula_random_effects_marginalize_list,
    bridge_context = bridge_context
  )
  bridge_formula_design_list <- .bt_JAGS_bridge_marginal_random_design_list(
    formula_design_list = formula_design_list,
    marginal_random_spec = marginal_random_spec
  )

  if(is.null(prior_list)){
    prior_list <- .bt_JAGS_bridge_prior_list_from_fit(
      fit = fit,
      formula_design_list = formula_design_list
    )
  }else{
    prior_list <- .bt_JAGS_bridge_non_formula_prior_list(
      prior_list = prior_list,
      formula_design_list = formula_design_list,
      check_duplicates = TRUE
    )
    .bt_JAGS_bridge_check_supplied_priors(prior_list, fit, formula_design_list)
  }
  if(is.null(prior_list)){
    prior_list <- list()
  }

  # extract the posterior distribution (of the fitted coordinates: draws of
  # applied quantities are refused before the chains are merged)
  .bt_apply_modifiers_supplied_check(fit, "fit")
  posterior <- .fit_to_posterior(fit)
  chain_metadata <- .bt_JAGS_bridge_chain_metadata(fit, posterior)

  if(length(formula_prior_list) > 0L){
    all_prior_list <- c(prior_list, do.call(c, unname(formula_prior_list)))
  }else{
    all_prior_list <- prior_list
  }

  if(length(all_prior_list) > 0L && any(sapply(all_prior_list, is.prior.discrete)))
    stop("Discrete or spike and slab priors are not supported with bridgesampling.", call. = FALSE)

  ### extract relevant variables and upper and lower bound
  random_bridge_parameters <- .bt_JAGS_formula_random_bridge_parameters(
    formula_design_list = formula_design_list,
    marginal_random_spec = marginal_random_spec
  )
  if(length(random_bridge_parameters$parameters) > 0L){
    bridge_add <- .bt_JAGS_bridge_merge_add_parameters(
      add_parameters = add_parameters,
      add_bounds = add_bounds,
      bridge_parameters = random_bridge_parameters$parameters,
      bridge_bounds = random_bridge_parameters$bounds
    )
    add_parameters <- bridge_add$add_parameters
    add_bounds <- bridge_add$add_bounds
  }
  .bt_JAGS_bridge_validate_add_parameters_not_formula(
    add_parameters = add_parameters,
    formula_design_list = formula_design_list,
    formula_prior_list = formula_prior_list
  )
  if(length(all_prior_list) == 0L && length(add_parameters) == 0L){
    .bt_JAGS_marglik_input_error(paste0(
      "Bridge sampling cannot proceed without any declared parameter: no prior, ",
      "formula prior, or additional parameter specifies a coordinate of the bridge ",
      "target. Supply 'prior_list', or a BayesTools fit that stores its priors."
    ))
  }
  # priors with parameter expressions are refused after the checks of 'fit'
  # and 'add_parameters' above and the add_bounds and prior_list name checks
  # of JAGS_bridgesampling_posterior(), called here first, and before any
  # prior density or 'log_posterior' is evaluated
  if(length(add_parameters) > 0L){
    .bt_JAGS_bridge_validate_add_bounds(add_parameters, add_bounds)
  }
  .check_prior_list_unique_names(all_prior_list)
  .bt_JAGS_bridge_check_no_prior_expressions(prior_list, formula_prior_list)
  # a fixed term whose 'multiply_by' is an expression has no R evaluator
  for(parameter in names(formula_prior_list)){
    .bt_formula_multiplier_expressions_refuse(formula_prior_list[[parameter]], parameter, "Bridge sampling")
  }
  posterior <- .bt_JAGS_bridge_normalize_singleton_coordinates(
    posterior, random_bridge_parameters$parameters
  )
  .bt_JAGS_bridge_check_random_posterior(posterior, random_bridge_parameters$parameters)
  bridgesampling_posterior <- JAGS_bridgesampling_posterior(posterior = posterior, prior_list = all_prior_list, add_parameters = add_parameters, add_bounds = add_bounds)
  bridgesampling_posterior <- .bt_JAGS_bridge_apply_random_scalar_rho_bounds(
    bridgesampling_posterior = bridgesampling_posterior,
    formula_design_list = formula_design_list
  )
  .bt_JAGS_bridge_check_row_indexed_external_sd_sources(
    formula_design_list = formula_design_list,
    bridgesampling_posterior = bridgesampling_posterior
  )
  bridge_prior_evaluators <- .bt_JAGS_bridge_compile_model_prior_evaluators(
    prior_list = prior_list,
    formula_prior_list = formula_prior_list
  )
  bridge_prior_evaluator <- bridge_prior_evaluators$prior
  bridge_formula_prior_evaluator <- bridge_prior_evaluators$formula
  bridge_formula_random_prior_evaluator <- .bt_JAGS_bridge_compile_formula_random_prior_evaluator(
    formula_design_list = formula_design_list,
    omitted_latent = random_bridge_parameters$omitted_latent
  )
  bridge_formula_parameter_evaluator <- .bt_JAGS_bridge_compile_formula_parameter_evaluator(
    formula_list = formula_list,
    formula_data_list = formula_data_list,
    formula_prior_list = formula_prior_list,
    formula_design_list = bridge_formula_design_list,
    model_data = data
  )
  marginal_random_evaluator <- .bt_JAGS_bridge_compile_marginal_random_evaluator(
    formula_design_list = formula_design_list,
    marginal_random_spec = marginal_random_spec,
    formula_data_list = formula_data_list,
    formula_prior_list = formula_prior_list,
    model_data = data,
    posterior_names = colnames(bridgesampling_posterior)
  )
  bridge_context_evaluator <- .bt_JAGS_bridge_compile_context_evaluator(
    mode = bridge_context,
    add_parameters = add_parameters,
    formula_design_list = bridge_formula_design_list,
    formula_data_list = formula_data_list,
    formula_prior_list = formula_prior_list,
    model_data = data,
    marginal_random_evaluator = marginal_random_evaluator,
    node_names = bridge_context_node_names,
    latent_parameters = random_bridge_parameters$parameters
  )


  ### define the marglik function
  full_log_posterior <- function(samples.row, data,
                                 bridge_prior_evaluator,
                                 bridge_formula_prior_evaluator,
                                 bridge_formula_random_prior_evaluator,
                                 bridge_formula_parameter_evaluator,
                                 add_parameters,
                                 fixed_random_latent,
                                 bridge_context,
                                 bridge_context_evaluator,
                                 ...){

    samples.row <- .bt_JAGS_bridge_complete_fixed_random_latent(
      samples = samples.row,
      fixed_latent = fixed_random_latent
    )
    samples.row <- .bt_JAGS_bridge_cache_posterior_row(
      samples.row,
      bridge_formula_random_prior_evaluator$uses_posterior_row
    )

    # Check prior support before reconstructing formula parameters. Bridge
    # proposals can hit bounded-prior edges where random-effect correlations
    # are intentionally invalid and should contribute zero density.
    marglik <- bridge_prior_evaluator$log_prior(samples.row)
    marglik <- marglik + bridge_formula_prior_evaluator$log_prior(samples.row)
    marglik <- marglik + bridge_formula_random_prior_evaluator$log_prior(samples.row)
    if(is.na(marglik)){
      stop("Bridge log prior evaluated to NA or NaN. Check the prior specification and monitored posterior samples.", call. = FALSE)
    }
    if(!is.finite(marglik)){
      return(marglik)
    }

    # prepare object for holding the parameters, later accessible to the user specified 'log_posterior'
    evaluated <- tryCatch({
      prior_parameters <- bridge_prior_evaluator$parameters(samples.row)
      formula_prior_parameters <- bridge_formula_prior_evaluator$parameters(samples.row)
      formula_parameters <- bridge_formula_parameter_evaluator$parameters(
        samples.row,
        prior_parameters,
        formula_prior_parameters
      )
      parameters <- c(prior_parameters, formula_parameters)
      if(length(add_parameters) > 0){
        parameters <- c(parameters, samples.row[add_parameters])
      }
      context <- NULL
      if(!identical(bridge_context, "none")){
        context <- bridge_context_evaluator$context(
          samples = samples.row,
          prior_parameters = prior_parameters,
          formula_prior_parameters = formula_prior_parameters,
          formula_parameters = formula_parameters
        )
      }
      list(parameters = parameters, context = context)
    }, BayesTools_marglik_out_of_support = function(e)e)
    if(inherits(evaluated, "BayesTools_marglik_out_of_support")){
      return(-Inf)
    }

    marglik <- marglik + .bt_JAGS_bridge_call_log_posterior(
      log_posterior = log_posterior,
      parameters = evaluated$parameters,
      data = data,
      context = evaluated$context,
      bridge_context = bridge_context,
      ...
    )

    return(marglik)
  }

  ordinary_bridge <- identical(bridge_context, "none") &&
    length(formula_design_list) == 0L &&
    length(formula_prior_list) == 0L &&
    length(random_bridge_parameters$fixed_latent) == 0L &&
    length(add_parameters) == 0L
  if(ordinary_bridge){
    # Non-formula models do not need formula reconstruction, random-effect
    # replay, or bridge-context construction. Keep their original parameter
    # target and evaluate only the compiled ordinary priors and likelihood.
    full_log_posterior <- function(samples.row, data,
                                   bridge_prior_evaluator,
                                   bridge_formula_prior_evaluator,
                                   bridge_formula_random_prior_evaluator,
                                   bridge_formula_parameter_evaluator,
                                   add_parameters,
                                   fixed_random_latent,
                                   bridge_context,
                                   bridge_context_evaluator,
                                   ...){

      marglik <- bridge_prior_evaluator$log_prior(samples.row)
      if(is.na(marglik)){
        stop("Bridge log prior evaluated to NA or NaN. Check the prior specification and monitored posterior samples.", call. = FALSE)
      }
      if(!is.finite(marglik)){
        return(marglik)
      }

      parameters <- bridge_prior_evaluator$parameters(samples.row)
      marglik <- marglik + log_posterior(
        parameters = parameters,
        data = data,
        ...
      )

      marglik
    }
  }

  upstream_warnings <- character()
  evaluate_bridge <- function(expr){

    value <- tryCatch(withCallingHandlers(expr, warning = function(w){
      upstream_warnings <<- c(upstream_warnings, conditionMessage(w))
      invokeRestart("muffleWarning")
    }), error = function(e)e)
    if(inherits(value, "error")){
      # Keep the classes and fields of a classed callback condition; add the
      # bridge context and the upstream warnings muffled before the error.
      value[["message"]] <- paste0("Bridge sampling failed: ", conditionMessage(value))
      value[["call"]] <- NULL
      value[["upstream_warnings"]] <- unique(upstream_warnings)
      stop(value)
    }
    value
  }

  if(ncol(bridgesampling_posterior) == 0L){
    logml <- evaluate_bridge({
      callback_dots <- list(...)
      callback_dots[c("packages", "use_neff", "varlist", "envir", "rcppFile",
                      "param_types", "verbose")] <- NULL
      do.call(
        full_log_posterior,
        c(
          list(
            samples.row = numeric(),
            data = data,
            bridge_prior_evaluator = bridge_prior_evaluator,
            bridge_formula_prior_evaluator = bridge_formula_prior_evaluator,
            bridge_formula_random_prior_evaluator = bridge_formula_random_prior_evaluator,
            bridge_formula_parameter_evaluator = bridge_formula_parameter_evaluator,
            add_parameters = add_parameters,
            fixed_random_latent = random_bridge_parameters$fixed_latent,
            bridge_context = bridge_context,
            bridge_context_evaluator = bridge_context_evaluator
          ),
          callback_dots
        )
      )
    })
    result <- .bt_marglik_exact_result(logml, chain_metadata)
    result[["diagnostics"]][["upstream_warnings"]] <- unique(upstream_warnings)
    result <- .bt_marglik_set_improper(result, .bt_JAGS_bridge_improper_signature(all_prior_list, fit))
    return(result)
  }


  .bt_JAGS_bridge_check_coordinate_rank(bridgesampling_posterior)

  ### perform bridgesampling
  if(!is.null(seed)){
    set.seed(seed)
  }
  marglik <- evaluate_bridge({
    bridge_arguments <- c(list(
      samples            = bridgesampling_posterior,
      data               = data,
      log_posterior      = full_log_posterior,
      bridge_prior_evaluator = bridge_prior_evaluator,
      bridge_formula_prior_evaluator = bridge_formula_prior_evaluator,
      bridge_formula_random_prior_evaluator = bridge_formula_random_prior_evaluator,
      bridge_formula_parameter_evaluator = bridge_formula_parameter_evaluator,
      lb                 = attr(bridgesampling_posterior, "lb"),
      ub                 = attr(bridgesampling_posterior, "ub"),
      repetitions        = repetitions,
      method             = method,
      silent             = silent,
      maxiter            = maxiter,
      cores              = cores,
      add_parameters     = add_parameters,
      fixed_random_latent = random_bridge_parameters$fixed_latent,
      bridge_context     = bridge_context,
      bridge_context_evaluator = bridge_context_evaluator
    ), list(...))
    if(!"use_neff" %in% names(bridge_arguments)){
      bridge_arguments$use_neff <- TRUE
    }
    do.call(bridgesampling::bridge_sampler, bridge_arguments)
  })

  .bt_JAGS_bridge_signal_callback_na(
    upstream_warnings = upstream_warnings,
    n_posterior = nrow(bridgesampling_posterior) - round(nrow(bridgesampling_posterior) / 2),
    repetitions = repetitions
  )

  result <- .bt_marglik_from_upstream(
    upstream = marglik,
    maxiter = maxiter,
    nonfinite = nonfinite,
    chain_metadata = chain_metadata,
    upstream_warnings = upstream_warnings
  )
  # the improper priors the value is defined under (absent without them)
  result <- .bt_marglik_set_improper(result, .bt_JAGS_bridge_improper_signature(all_prior_list, fit))

  return(result)
}

# bridgesampling replaces an NA of the callback by -Inf (zero density) and only
# warns of the number of replaced evaluations on the posterior draws it
# evaluates (the second half of the supplied draws) and, per repetition, on
# its proposal draws. An NA at a posterior draw means that the model cannot be
# evaluated where it was sampled and no estimate is returned; an NA at a
# proposal draw is a state of zero density and is reported with its share. The
# conditions are of class BayesTools_marglik_callback_na (parent
# BayesTools_marglik_input); callers match the class, never the message.
.bt_JAGS_bridge_signal_callback_na <- function(upstream_warnings, n_posterior, repetitions){

  pattern <- "^([0-9]+) evaluation\\(s\\) of log_prob\\(\\) on the (posterior|proposal) draws produced NA"
  matched <- regmatches(upstream_warnings, regexec(pattern, upstream_warnings))
  matched <- matched[lengths(matched) == 3L]
  draws   <- vapply(matched, function(x) x[[3L]], character(1))
  counts  <- vapply(matched, function(x) as.numeric(x[[2L]]), numeric(1))

  posterior_na <- sum(counts[draws == "posterior"])
  proposal_na  <- sum(counts[draws == "proposal"])
  classes      <- c("BayesTools_marglik_callback_na", "BayesTools_marglik_input")

  if(posterior_na > 0){
    stop(errorCondition(
      message = paste0(
        "The bridge-sampling target was rejected by diagnostics: the 'log_posterior' ",
        "callback returned NA at ", posterior_na, " of ", n_posterior, " posterior draws. ",
        "The model cannot be evaluated where it was sampled; make the callback return ",
        "a finite log density, or -Inf for a state of zero density, at every posterior draw."
      ),
      call = NULL,
      class = classes,
      n_posterior_na = posterior_na,
      upstream_warnings = unique(upstream_warnings)
    ))
  }
  if(proposal_na > 0){
    n_proposal <- n_posterior * repetitions
    warning(warningCondition(
      message = paste0(
        "The 'log_posterior' callback returned NA at ", proposal_na, " of ", n_proposal,
        " bridge-sampling proposal draws (", format(100 * proposal_na / n_proposal, digits = 2),
        "%); they were evaluated as -Inf (zero density). Return -Inf instead of NA for ",
        "states outside the support of the model."
      ),
      call = NULL,
      class = classes,
      n_proposal_na = proposal_na,
      n_proposal = n_proposal
    ))
  }

  invisible(TRUE)
}

# Bridge sampling places a proposal on the unconstrained bridge coordinates
# (log for one-sided and probit for two-sided bounds, as in bridgesampling).
# A deterministic node supplied as a coordinate makes these draws linearly
# dependent: the target is then improper, and the estimate is meaningless.
# Coordinates with constant draws carry no dependence information and are
# left to the sampler's own checks.
.bt_JAGS_bridge_check_coordinate_rank <- function(bridgesampling_posterior){

  if(!is.matrix(bridgesampling_posterior) ||
     ncol(bridgesampling_posterior) < 2L ||
     nrow(bridgesampling_posterior) < 2L){
    return(invisible(TRUE))
  }

  .bt_JAGS_bridge_check_matrix_rank(bridgesampling_posterior)
  lb <- attr(bridgesampling_posterior, "lb")
  ub <- attr(bridgesampling_posterior, "ub")
  coordinates <- colnames(bridgesampling_posterior)
  transformed <- vapply(seq_along(coordinates), function(i){
    x <- as.numeric(bridgesampling_posterior[, i])
    lower <- if(is.null(lb)) -Inf else unname(lb[[coordinates[[i]]]])
    upper <- if(is.null(ub)) Inf else unname(ub[[coordinates[[i]]]])
    if(is.finite(lower) && is.finite(upper)){
      stats::qnorm((x - lower) / (upper - lower))
    }else if(is.finite(lower)){
      log(x - lower)
    }else if(is.finite(upper)){
      log(upper - x)
    }else{
      x
    }
  }, numeric(nrow(bridgesampling_posterior)))
  transformed <- matrix(transformed, nrow = nrow(bridgesampling_posterior))
  colnames(transformed) <- coordinates

  .bt_JAGS_bridge_check_matrix_rank(transformed)
}

.bt_JAGS_bridge_check_matrix_rank <- function(coordinates){

  # Positive column rescaling preserves standardized coordinates while keeping
  # the variance calculation away from overflow and underflow.
  for(i in seq_len(ncol(coordinates))){
    x <- coordinates[, i]
    if(all(is.finite(x)) && any(x != 0)){
      magnitude <- max(abs(x))
      coordinates[, i] <- x / magnitude
    }
  }

  informative <- apply(coordinates, 2L, function(x){
    all(is.finite(x)) && stats::sd(x) > 0
  })
  coordinates <- coordinates[, informative, drop = FALSE]
  if(ncol(coordinates) < 2L){
    return(invisible(TRUE))
  }

  standardized <- scale(coordinates)
  decomposition <- qr(standardized, tol = 1e-7)
  if(decomposition$rank == ncol(standardized)){
    return(invisible(TRUE))
  }

  dependent <- as.character(colnames(standardized)[
    decomposition$pivot[seq.int(decomposition$rank + 1L, ncol(standardized))]
  ])

  # Centered draws span at most one dimension fewer than their number, so
  # too few draws are rank-deficient whether or not coordinates are dependent.
  if(nrow(standardized) <= ncol(standardized)){
    stop(errorCondition(
      message = paste0("The bridge-sampling target was rejected by diagnostics: ",
      nrow(standardized), " posterior draws span only rank ",
      decomposition$rank, " of ", ncol(standardized),
      " varying bridge coordinates. Increase the number of posterior ",
      "draws, for example with a larger 'sample' in JAGS_fit() or with ",
      "JAGS_extend()."),
      call = NULL,
      class = c("BayesTools_marglik_rank_deficiency", "BayesTools_marglik_input"),
      reason = "insufficient_draws",
      rank = decomposition$rank,
      n_coordinates = ncol(standardized),
      n_draws = nrow(standardized),
      dependent_coordinates = dependent
    ))
  }

  stop(errorCondition(
    message = paste0("The bridge-sampling target was rejected by diagnostics: the posterior ",
    "draws of the bridge coordinates are rank-deficient (rank ",
    decomposition$rank, " of ", ncol(standardized),
    " varying coordinates; linearly dependent coordinate(s): ",
    paste0("'", utils::head(dependent, 3L), "'", collapse = ", "),
    if(length(dependent) > 3L) ", ..." else "",
    "). Only free stochastic nodes whose prior density 'log_posterior' adds ",
    "can be supplied through 'add_parameters'; reconstruct deterministic ",
    "nodes, such as row-shaped SD sources computed from other parameters, ",
    "with parameter_source(values = ..., inputs = ...) or inside 'log_posterior'."),
    call = NULL,
    class = c("BayesTools_marglik_rank_deficiency", "BayesTools_marglik_input"),
    reason = "dependent_coordinates",
    rank = decomposition$rank,
    n_coordinates = ncol(standardized),
    n_draws = nrow(standardized),
    dependent_coordinates = dependent
  ))
}
