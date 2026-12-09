#' Random-effect prior specification
#'
#' @description
#' `prior_random()` defines priors and policies for formula random effects.
#' Random-effect formulas own the grouping variables, slopes, intercepts, and
#' covariance structure. `prior_random()` supplies priors and monitoring policy
#' for the already parsed random-effect blocks.
#' Random-effect grouping expressions must be grouping variables, explicit `:`
#' interactions, or explicit `/` nesting. Derived grouping variables should be
#' materialized as columns in `data` before they are referenced by a formula.
#'
#' @details
#' Formula random effects in [JAGS_formula()] and [JAGS_fit()] require an
#' explicit `prior_random()` object. The top-level arguments are defaults used
#' by every random-effect block unless a named `random_block()` override is
#' supplied in `...`. A top-level `cor` prior applies only to blocks whose
#' resolved structure and dimension have a correlation parameter; it is not
#' applied to `id()`, `diag()`, or single-column blocks. A block override
#' with no covariance subcall inherits the shared covariance. A supplied
#' `random_covariance()` or `cor` shorthand replaces the whole covariance
#' object and uses its constructor defaults for omitted fields. In particular,
#' `random_covariance(cor = NULL)` resets its correlation prior and scale to
#' the formula defaults. A replacement also removes any shared covariance SD;
#' if that was the only SD, supply a local or top-level SD prior. A block SD supplied through either `sd` or
#' `covariance = random_covariance(sd = ...)` replaces the top-level SD
#' supplied through either argument.
#'
#' Each override name must match a stable random-effect block label generated
#' from the formula parser or supplied by the user through named random terms.
#' This keeps prior specification separate from formula syntax. For example,
#' if the formula contains a block named `"study"`, then
#' `prior_random(study = random_block(...))` overrides only that block.
#'
#' A `prior_random()` object addresses blocks by name through its named
#' `random_block()` overrides and the `terms` of its
#' `random_variance_allocation()` specifications. A single allocation without
#' `terms` allocates across every block; it addresses blocks by name only
#' through the names of its `inclusion` gates, which are then block names. Its
#' shared settings (`sd`, `covariance`, `cor`, `monitor`, `new_levels`, and
#' `parameterization`) address none. Several random-effect terms without
#' `name` on one grouping factor, such as `(1 | g) + (0 + x | g)`, are named automatically (`g`,
#' `g_1`, ..., see [JAGS_formula()]) only when the `prior_random()` object
#' addresses no block by name. When it addresses any block by name, such
#' terms must be named (`us(1 | g, name = "g_intercept")`); the formula is
#' refused otherwise (class `BayesTools_random_effect_block_names`, also
#' `BayesTools_random_effects_error` and `simpleError`), so that block-specific
#' priors never attach to automatically chosen names.
#'
#' @section Standard-deviation priors:
#' `sd` must be a BayesTools prior object with nonnegative support, such as a
#' truncated normal, gamma, point prior at zero, or mixture prior. When a
#' structure needs multiple marginal standard deviations, a single `sd` prior is
#' replicated over those SD components unless `random_block(terms = ...)`
#' overrides the prior of individual terms; `sd` remains the default for the
#' terms that are not overridden. A block with one SD per term (DIAG, US/UN,
#' HCS, and HAR) may omit `sd`, both in the block and at the top level, when
#' `terms` supplies a prior for every resolved term: the coefficient columns
#' such as `"intercept"` or a slope label, or the index term whose per-level
#' SDs HCS and HAR share one prior. Coverage is checked when the formula is
#' resolved, and uncovered terms are named in the error. Structures with one
#' shared SD (ID, `diag(..., hom = TRUE)`, CS, AR1, and CAR) take no term overrides
#' and always require `sd`.
#' Non-point multivariate (vector) SD priors are unsupported; use
#' nonnegative scalar SD priors. Deterministic nonnegative point vectors and
#' supported independent factor priors retain their usual behavior.
#'
#' An SD prior can be stated in units of another quantity with a
#' `"multiply_by"` attribute `m`, as the prior of a fixed-effect term (see
#' [JAGS_formula()]): a positive number or the name of a parameter of the
#' model, such as `"sigma"` for SDs in residual-SD units. The random effects
#' then have the SD `m * sd`, where `sd` is the SD parameter with the declared
#' prior: the SD parameter is sampled, monitored, summarized, and labelled on
#' its declared scale, and the multiplier scales the block's contribution to
#' the linear predictor (its latent effects, coefficients, covariances, and
#' predictions). The attribute applies to the shared `sd` of `prior_random()`
#' and `random_block()`, the per-term SDs of `random_block(terms = )` (random
#' intercepts, slopes, factor terms, and the one SD of an exchangeable unit),
#' the SDs of every covariance structure, a spike-and-slab or mixture SD prior
#' (set on the prior itself; on a component it is an error, as for fixed
#' terms), an ordered SD prior (every SD it produces), and the total `sd` of a
#' variance allocation: every SD derived from the total is multiplied by `m`,
#' so the variances derived from its variance `sd^2` are multiplied by
#' `m^2`, while the reported `sd_total`, `var_total`, component SDs, and
#' variance proportions keep their declared scale. The SDs of one block can
#' have different multipliers; positive multipliers leave the fitted-scale
#' correlations unaffected, and the original-scale correlations of a block
#' with standardized predictors are those of its effective covariance (the
#' SDs times their multipliers). A `"multiply_by"`
#' attribute on a correlation prior, the weights or inclusion priors of an
#' allocation, the inclusion prior of a spike-and-slab prior, or a component
#' of a mixture, spike-and-slab, or ordered prior stops the formula with an
#' error of class `BayesTools_random_effects_multiply_by` (also
#' `BayesTools_random_effects_error` and `simpleError`), as does a multiplier
#' that is not a positive number or the name of one scalar node (such as
#' `"sigma"` or `"tau[2]"`; an expression such as `"sigma + 1"` is refused).
#' Priors the formula does not use are not checked. A parameter multiplier
#' should be positive; a name that is not a node of the model fails when the
#' model is compiled, as for fixed terms. Quantities that are not defined on
#' the declared scale with multipliers refuse with a classed condition:
#' original-scale SDs of a block whose rescaled coefficients combine columns
#' with different multipliers, and the original-scale correlations of such
#' columns when the draws lack a named multiplier (reason
#' `"random_sd_multiplier"`; a selected quantity is refused only when it is
#' one of them), and the plans of [random_effects_marginal_update_plan()].
#'
#' BayesTools 0.5.0 ignored the attribute where it did not refuse it (for
#' example, on a random intercept). Its fits record no applied multipliers
#' and keep replaying without them from their inputs, with or without the
#' attribute, in bridge sampling and in [JAGS_formula_draws()] of draws that
#' carry the fitted design (such as draws returned by [JAGS_formula_draws()]);
#' a fit that applies its multipliers replays only with them. Raw draws
#' without a design, such as `fit$mcmc`, are compiled as a new formula and
#' apply the attribute.
#'
#' For ordinary estimation, use continuous positive SD priors. Use point or
#' mixture priors at zero only when a random-effect component is intentionally
#' fixed or model-averaged.
#'
#' @section Covariance structures:
#' `random_covariance()` stores structure-specific covariance settings.
#' The formula owns the structure and its design. ID, DIAG, and US/UN operate
#' on generated random-coefficient columns; CS/HCS, AR1/HAR, and CAR operate on
#' structure-owned indices. Supported structure labels are:
#'
#' * `"ID"`: independent columns with one shared SD.
#' * `"DIAG"`: independent columns with one SD per generated column (one per
#'   exchangeable unit of a mean-difference or orthonormal factor term).
#' * `"CS"` / `"HCS"`: compound symmetry over one or more index variables,
#'   with one scalar correlation; `"HCS"` has one SD per index level.
#'   Multiple index variables in `cs(index1 + index2 | group)` are combined
#'   with `interaction(..., drop = TRUE)`.
#' * `"AR"` / `"AR1"` / `"HAR"`: discrete autoregressive structure over a
#'   single ordered index variable, with one scalar correlation; `"HAR"`
#'   has one SD per index level.
#' * `"CAR"`: continuous-time AR(1), currently for `car(time | group)`,
#'   using `cor ^ abs(t_i - t_j)` with `0 <= cor < 1`.
#' * `"UN"` / `"US"`: unstructured covariance with SD priors and `prior_lkj()`.
#'
#' ID/DIAG/US formulas use random-intercept controls on their left side. Factor
#' coding is resolved separately, one contrast per factor in all terms of the
#' block, and can be set explicitly with `random_block(contrasts = ...)`; the
#' formula's coding mode decides how terms without their lower-order terms are
#' coded (see [JAGS_formula()]). The structured index families reject that
#' contrast override and reject explicit `1`, `0`, or `-1` terms. HCS is not an
#' alias for US: HCS has one common pairwise correlation, whereas US estimates
#' an unrestricted correlation matrix among coefficient columns.
#'
#' A mean-difference or orthonormal factor term (also `f:x`, and `f:g` when
#' every factor is so coded) is one exchangeable unit in a DIAG or US/UN block:
#' its contrast columns form an arbitrary basis of the level deviations, so they
#' share one SD (reported as `sd(f)`, with one scalar prior) and are
#' uncorrelated, which makes the model of the level deviations independent of
#' the basis. A term that crosses such a factor with a treatment, independent,
#' or ordered factor has one unit per column of that partner (e.g.,
#' `sd(f:h[b])`). Under US/UN a unit keeps its correlations with the other
#' columns: the LKJ prior is restricted to an identity unit block (density
#' `det(R)^(eta - 1)`), and the summaries report the correlation with each
#' level of the factor, `cor(x, f[a])`, and the multiple correlation with the
#' whole term, `cor_total(x, f)`, instead of correlations of contrast columns.
#' A US/UN block with more than one such unit of two or more columns is
#' refused (class `BayesTools_random_effects_exchangeable_units_unavailable`,
#' reason `"several_correlated_units"`), as is a factor or vector SD prior on a
#' unit (reason `"unit_sd_prior"`); a US/UN block that is one such term is its
#' diagonal block, and a two-level factor has one column and is an ordinary
#' column of the LKJ prior. When the units come from several terms, place them
#' in separate blocks, use structure DIAG, or use treatment or independent
#' contrasts. When they come from one term (`us(1 + f:h | id)` with a
#' mean-difference `f` of three or more levels and a treatment `h`), use
#' structure DIAG or another block contrast: treatment or independent for `f`,
#' or a mean-difference or orthonormal contrast for every factor of the term
#' (the error names only the contrasts and codings that leave the block at
#' most one such unit: in `us(1 + h + f:h | id)` with `h` of three or more
#' levels, a mean-difference `h` also makes `h` a unit).
#' With declared coding, the units of a term without its lower-order term are
#' those of its contrast columns: `us(1 + f + f:x | id)` or `us(1 + f:h | id)`
#' with a mean-difference `f` of three or more levels, which BayesTools 0.5.0
#' accepted by coding `f:x` or `f:h` by level cells, is refused; R coding
#' (`attr(formula, "coding") <- "R"`) codes such a block with an intercept as
#' BayesTools 0.5.0 did. Use treatment or independent contrasts for one SD per
#' level.
#'
#' The formula parser owns the actual structure used by a block. Supplying a
#' conflicting `structure` in `random_covariance()` is rejected when the formula
#' is resolved.
#'
#' @section Correlation priors:
#' Use `prior_lkj(eta = ...)` for full unstructured correlation matrices. When
#' `cor` is omitted, an unstructured block receives `prior_lkj(eta = 1)` after
#' its dimension is known. LKJ priors use the BayesTools compiled JAGS module.
#'
#' Use an ordinary scalar prior in `cor` for scalar-correlation structures
#' (`"CS"`, `"HCS"`, `"AR"`, `"HAR"`, and `"CAR"`). When `cor` is omitted,
#' BayesTools places a uniform
#' prior directly on the complete valid raw-correlation interval:
#' `(-1 / (K - 1), 1)` for CS/HCS, `(-1, 1)` for AR/HAR, and `[0, 1)` for CAR.
#' Here `K` is the resolved number of index levels. The CS/HCS lower bound
#' `-1/(K-1)` is a singular kernel point and is open; the stored default
#' Uniform parameters name the closed JAGS `dunif` hull. Uniform as a family
#' is not an open-interval distribution. User-supplied Uniforms that include
#' the CS bound are retained, and density there remains `-Inf` / a native
#' error. AR/HAR `|rho| = 1` is likewise a kernel singularity, not a Uniform
#' policy. CAR includes `rho = 0`. Thus the default does not
#' silently exclude negative correlations wherever the structure permits them.
#' `cor_scale` controls the scale of an explicitly supplied scalar `cor` prior:
#'
#' * `"fisher_z"` places the prior on `atanh(cor)` and is the default for an
#'   explicit scalar `cor` prior. A point prior at zero corresponds to independence.
#'   For one-sided structures such as `"CAR"`, the Fisher-z prior is truncated
#'   to the valid raw-correlation interval.
#' * `"logit"` places the prior on a logit transform of the valid raw-correlation
#'   interval.
#' * `"cor"` places the prior directly on the raw correlation; the prior is truncated to
#'   the structure-specific valid interval.
#'
#' In double precision, Fisher-z coordinates beyond about 19 in absolute value
#' (logit coordinates beyond about 36.7) map to a correlation of exactly
#' \eqn{\pm 1}. A scalar correlation prior with mass there gives draws on the
#' boundary of the support: centered fits stop in JAGS with "Invalid parent
#' values" and noncentered draws are refused when the correlation is
#' reconstructed. A `"CAR"` correlation prior whose whole support lies there
#' is refused when the model is built. A prior with less mass beyond these
#' coordinates avoids the problem.
#'
#' @section Variance allocation:
#' `random_variance_allocation()` expresses one aggregate SD source plus a Dirichlet
#' prior over variance proportions. A one-component block allocation is also
#' supported when it supplies only an `inclusion` gate; this multiplies the
#' component SD by the Bernoulli indicator without creating an artificial
#' allocation weight. Root allocations must specify exactly one of
#' a prior-owned `sd` prior or `sd_source = random_sd_source(...)`.
#' `sd_source` can reference an already-defined JAGS node such as scalar `tau`
#' or row-shaped `tau` without creating a prior for that node. Multiple named
#' allocations can be supplied in
#' `prior_random()`; child allocations can inherit one component of an earlier
#' allocation through `parent = allocation_ref(...)`.
#'
#' With `scale = "total_variance"`, the ungated allocation preserves summed
#' component variance. Optional independent component gates \eqn{I_j} close
#' components; `gate_action` decides what happens to the variance of a closed
#' component. With the active weight \eqn{s = \sum_k I_k w_k}, the default
#' `gate_action = "remove"` drops it and keeps the preallocated variances of
#' the open components:
#' \deqn{\sigma_j = I_j\sigma_{\mathrm{slab}}\sqrt{w_j}, \quad
#'       \sigma_{\mathrm{total}}^2 = \sigma_{\mathrm{slab}}^2 s, \quad
#'       w \sim \mathrm{Dirichlet}(\alpha).}
#' `gate_action = "redistribute"` divides the incoming variance among the open
#' components in proportion to their weights:
#' \deqn{\sigma_j = I_j\sigma_{\mathrm{slab}}\sqrt{w_j / s}, \quad
#'       \sigma_{\mathrm{total}}^2 = \sigma_{\mathrm{slab}}^2 1[s > 0],}
#' with every component 0 when all are closed. For example, with incoming
#' variance 10, weights (0.6, 0.4) and the second component closed, removal
#' gives the variances (6, 0) and redistribution (10, 0). The gate
#' probabilities do not depend on the action, and the actions coincide when
#' every gate is open, without gates, and for a gate-only allocation. A
#' nested allocation acts on the SD its parent component actually passes down.
#' The public aggregate names `sd_total` and `var_total` refer to the
#' realized gated total of the allocation (the incoming variance times
#' \eqn{s} or \eqn{1[s > 0]}). `var_prop(j)` is the realized share
#' \eqn{I_j w_j / s} under either action, conditional on positive active
#' weight; it describes the relative gated weights and is defined also when
#' the incoming scale is zero. It is undefined on all-off draws, which are
#' omitted when the variance proportions are summarized. The positive slab
#' scale and raw Dirichlet weights remain internal coordinates.
#'
#' With `scale = "mean_variance"`, the aggregate SD preserves mean component
#' variance:
#' \deqn{\sigma_j = \sigma_{\mathrm{common}}\sqrt{K w_j}, \quad
#'       w \sim \mathrm{Dirichlet}(\alpha).}
#' Its public aggregate names are `sd_common` and `var_common`, and its
#' components are exposed as `var_mult(...)` and `sd_mult(...)`, where
#' `var_mult(j) = K * w[j]` and `sd_mult(j) = sqrt(K * w[j])`. Thus
#' `sd_common` is the shared variance-scale anchor before the component
#' multipliers are applied; it is not a sum of SDs.
#'
#' The fitted [parameter_map()] links concrete [parameter_coordinates()] to the
#' public random-effect quantities in [parameter_catalog()]. Canonical names use
#' `(formula) owner: quantity(arguments)`, with `owner: ` omitted for exactly one
#' random block and retained when multiple blocks require disambiguation.
#' Parentheses contain coefficient or parameter names and square brackets
#' contain factor or index levels. Public correlations use `cor`; compact scalar
#' `rho` and LKJ construction coordinates remain internal backend dependencies.
#' Downstream packages can opt into centrally generated simplified aliases. A
#' sole `intercept` argument is then omitted (`sd(intercept)` becomes `sd`), and
#' an owner-free shorthand is accepted only when it resolves uniquely. A
#' non-intercept argument such as `sd(x)` is retained.
#'
#' Allocation `name` is a required stable backend identifier. `display_name`
#' independently controls an allocation-specific public owner, and
#' `component_names` controls the public component arguments. An unnamed local
#' SD-component allocation inherits its enclosing block's public owner under
#' the same one-block/multiple-block rule. Total-variance allocations expose
#' realized `sd_total`, `var_total`, and `var_prop(...)`;
#' mean-variance allocations expose `sd_common`, `var_common`,
#' `var_prop(...)`, `var_mult(...)`, and `sd_mult(...)`. Compact summaries
#' show `var_mult(...)` when the common variance supplies the SDs of marginal
#' levels. For coefficient allocations they show `var_prop(...)`.
#'
#' This is useful for nested or crossed random intercepts when the prior should
#' control total heterogeneity separately from how that heterogeneity is
#' allocated across components. The allocation targets named random-effect
#' blocks through `terms`. If `terms = NULL`, a single root block allocation
#' targets all random-effect blocks at resolution time and must resolve to at
#' least two blocks. Generated JAGS
#' syntax supports allocated blocks with one SD component (such as a block that
#' is one mean-difference or orthonormal factor term, an exchangeable unit with
#' one SD), homogeneous structures where one SD controls the block, and explicit
#' `target = "sd_component"` allocations that split the resolved SD components
#' of one heterogeneous block. Row-shaped external sources are applied inside
#' the observation-level random-effect contribution, including child
#' allocations and SD-component allocations; they do not create scalar SD
#' summary parameters. Prediction and bridge-sampling reconstruction for these
#' sources require standardized latent random-effect monitors, row-source values
#' from either posterior columns or a `parameter_source(..., values = ...)`
#' callback, and any required Dirichlet allocation coordinates.
#' Use `scale = "total_variance"` to preserve summed variance and
#' `scale = "mean_variance"` to preserve average variance inside a
#' heterogeneous block.
#'
#' @section Monitoring and prediction:
#' `random_monitor()` controls which random-effect quantities are saved from
#' JAGS. The default monitors standardized latent random effects because they
#' are required for bridge sampling and for reconstructing group-level
#' coefficients in prediction. Turning `latent = FALSE` can reduce memory use,
#' but bridge sampling and conditional prediction may require refitting.
#'
#' `random_new_levels()` controls prediction for grouping levels that were not
#' observed when the model was fitted. The default `method = "error"` disallows
#' new levels. `method = "zero"` assigns zero random-effect contribution to new
#' levels and `method = "sample"` draws new group-level coefficients from the
#' fitted random-effect distribution during draw-valued prediction or integrates
#' them through the block covariance for covariance-valued prediction.
#' A level declared in a single grouping factor (for example, an unused factor
#' level) but without rows in the fitting data remains a fitted group whose
#' coefficients are informed only by the random-effect distribution; prediction
#' treats it as a new level. Blocks with a known group covariance
#' ([random_group_covariance()]) are the exception: the kernel links declared
#' levels to the observed ones, so their declared levels are predicted from
#' the fitted coefficients, and new levels are unsupported.
#' Groupings of several variables contain only observed combinations.
#'
#' @section Parameterization:
#' `parameterization` controls how sampled random-effect blocks are represented
#' by the computational backend. `"noncentered"` retains standardized latent
#' effects, `"centered"` samples realized group-level coefficients, and
#' `"auto"` lets the backend choose a supported representation from the
#' resolved block design. Its deterministic heuristic uses within-group
#' replication and design conditioning; it does not inspect outcome-specific
#' likelihood curvature. The resolved choice, reason, and tuning thresholds are
#' stored in fitted random-effect metadata; those thresholds are computational
#' tuning defaults, not statistical assumptions. The choice does not change the
#' SD, allocation, or correlation priors. Block-specific values supplied through `random_block()`
#' override the top-level value. A top-level value that is not supplied
#' (`NULL`) means `"noncentered"` unless the `sampler_policy` of
#' [JAGS_fit()] fills it or a rebuild reads it from a fitted design (see the
#' `parameterization` argument). Explicit `"centered"` compilation requires
#' strictly positive backend-owned SD coordinates and therefore rejects
#' point-mass-at-zero scales, inclusion-gated variance allocations, and external
#' or row-indexed SD sources. A centered CAR block additionally requires one
#' block-owned SD prior whose support is bounded away from zero and infinity,
#' and a known between-group covariance with several random-effect columns is
#' compiled only noncentered. `"auto"` falls back to `"noncentered"` when those
#' contracts or its design-information checks do not support centering.
#'
#' `"mean_centered"` samples the group effects of a sampled block around the
#' compiled contribution of the fixed terms the block absorbs, preserving the
#' original effect, SD, allocation, and correlation priors (hierarchical
#' centering).
#' A block absorbs every fixed term whose design columns its random-effect
#' design spans (such as the intercept and the slope of `x` for `(1 + x | g)`,
#' or the intercept and a factor term for `us(0 + f | g)`), every term
#' constant within its groups when it has a random intercept (such as a
#' group-level moderator), and the group locations of a mean-centered block
#' whose groups contain its groups (nested blocks, such as `(1 | g/h)` with
#' both blocks mean-centered). Each term is absorbed by the first block that
#' can absorb it, coarser groupings first; other terms, including terms only
#' partly spanned by a block design, remain in the predictor. The fixed
#' effects need not have Normal priors; multipliers and a compiled
#' `log(intercept)` contribution are also supported. A block that would
#' absorb nothing and a rank-deficient block design are rejected. This mode requires the
#' positive-SD contract above and excludes known between-group covariance
#' and CAR structures. The contract extends to what multiplies the SDs. The
#' prior of a `multiply_by` parameter is the declared prior that owns its
#' node in [JAGS_fit()]: a prior of `prior_list` (also for a coordinate such
#' as `tau[2]` of a vector, factor or ordered prior on `tau`), the compiled
#' prior of a coefficient of any of its formulas, the block's own formula
#' included (such as `eta_intercept` or `mu_x`; `prior_none()` there is a point
#' at zero), or the component that a node a prior generates has (the slab
#' `tau_variable` of a spike and slab, the component `tau_component_2` of a
#' mixture, the total `eta_f_ordered_total` of an ordered prior, a global or
#' local scale of a regularized prior; the Gamma variables of a Dirichlet law
#' are positive), or the law that the prior writes for a node it generates,
#' by coordinate (the gates, inclusion indicators, allocations and totals of
#' an R-squared budget, such as `eta_R2_gate`; the scale `prior_par_s_tau`,
#' mean and precision coordinates of a multivariate prior, where an
#' off-diagonal precision is the constant zero; the publication weights
#' `omega` and the p-hacking severity `alpha` of a selection prior). Its zero
#' mass is decided from that declared prior only. It certainly has no mass at
#' zero when it is a continuous prior family with numeric truncation
#' (whatever its parameters, numbers or expressions), an element of a
#' continuous vector, factor or Dirichlet prior, a point at
#' nonzero numbers, a discrete prior whose states exclude zero, a mixture or
#' spike and slab whose every reachable component is such a prior, or a
#' coordinate of an ordered prior whose total has no mass at zero and whose
#' shares are positive fixed weights or Dirichlet elements, or a coefficient
#' or scale of a regularized prior. It certainly has
#' positive mass at zero when it is a point at 0, a discrete prior with zero
#' among its states, a spike and slab whose inclusion can exclude the slab, a
#' coordinate of an ordered prior whose total has mass at zero or whose fixed
#' share is zero, or when, after unwrapping mixtures (their components of
#' positive weight) and spike-and-slab priors (the spike and the slab that the
#' inclusion can select), any component is a point at zero, a point whose
#' location is an expression (which JAGS evaluates and is not evaluated
#' here), or a Bernoulli prior with zero in its support. Anything else is not
#' established, such as a discrete prior with expression parameters, a prior
#' with its own `multiply_by` (a point at 0.8 multiplied by another
#' parameter), or a generated node whose law the prior does not fix (a local
#' weight of an opt-in nested weight function). An explicit
#' request is refused before JAGS when the declared prior has mass at zero or
#' its zero mass is not established (class
#' `BayesTools_random_effects_mean_centered_unavailable`; fields `block`,
#' `source` and `reason`). Only a multiplier that no declared prior owns (a
#' node of the model syntax, or any node outside the formula for
#' [JAGS_formula()] alone) is not decided: an explicit request proceeds, and
#' that its SDs cannot be zero is the caller's responsibility. A continuous SD or
#' multiplier prior can still draw values that JAGS represents as exactly
#' zero, or so close to zero that their precision is infinite (such as a
#' Gamma with a very small shape), and a mean-centered block with such SDs
#' cannot start: the error of [JAGS_fit()] names the block (field `block`).
#' The external total of a
#' [prior_R2()] budget that owns the SDs and whose prior is a point at zero is
#' refused (class `BayesTools_R2_random_unavailable`). The top-level default
#' compiles the blocks of both cases noncentered (see below). A total whose prior has
#' another point mass (a spike and slab, or a mixture or discrete prior with
#' a point) is unavailable with any parameterization and refused earlier
#' (class `BayesTools_R2_source_unavailable`). Selection-model callers must additionally require that
#' the translated block is retained in the selection normalizer. Semantic
#' random coefficients remain zero-mean deviations; prediction and bridge
#' sampling retain their existing coefficient and standardized-latent
#' conventions. Mean centering usually mixes better when the data inform the
#' group effects well, and noncentering when they do not.
#'
#' A `random_block()` that requests `"mean_centered"` is refused when the
#' block cannot be mean-centered. The top-level
#' `prior_random(parameterization = "mean_centered")` names no block, so the
#' automatic block names remain available: it mean-centers the sampled blocks
#' without their own `parameterization` that can be mean-centered and
#' compiles the others noncentered (a marginalized block stays marginalized),
#' including the blocks whose SDs or SD multipliers can be zero and those with
#' a `multiply_by` parameter that is not established to be nonzero, also one
#' that no declared prior owns (see above). It also compiles the structured
#' blocks `cs()`, `hcs()`, `ar1()`, and `har()` noncentered, which usually mix
#' better that way; their own
#' `random_block(parameterization = "mean_centered")` mean-centers them.
#' Blocks are translated coarser groupings first (a block before the blocks
#' nested in it), then in formula order. Once the SDs and structure of each
#' block are checked, the first block in this order that has nothing left to
#' absorb or a rank-deficient design is compiled noncentered and the others
#' are translated again without it, until every remaining block can be
#' mean-centered. A block's own `random_block(parameterization =
#' "mean_centered")` request outranks the top-level default: when a block that
#' requests it has nothing left to absorb and no parent, the blocks left to
#' the default that come before it in this order are tried one at a time,
#' each by translating all blocks again without that block alone, and the
#' first whose leaving out lets every such request be met is compiled
#' noncentered, with a reason that names the block whose request it yields
#' to (`~ x + (1 | k) + ar1(t | h)` with a request on `h` compiles `k`
#' noncentered and mean-centers `h` around the intercept); when no single
#' block does, the request is refused. The model is then the one of a
#' `random_block(parameterization = "noncentered")` request on that block,
#' unless the step below adds it back. Then a block left out for having
#' nothing to absorb is added back, the first in this order first (a block
#' left out for a request last), whenever every block can be
#' mean-centered with it (it may, for example, become the parent of a
#' remaining nested block), until none can be added; the model is then the
#' one of noncentered requests on the blocks that stay out. No block that was left
#' out can then be added on its own, but there is no joint search: left-out
#' blocks that could only be mean-centered together stay noncentered, while
#' `random_block()` requests of them all may compile. Ties go by this order:
#' where blocks compete for a fixed term, the first takes it, and a parent
#' links one child, the first (`~ x + (1 | g) + (1 | g:h) + (1 | g:j)`
#' mean-centers `g` and `g_h`, and the reason recorded for `g_j` is that its
#' parent block is already linked). The resulting blocks are
#' mean-centered exactly as `random_block(parameterization = "mean_centered")`
#' requests of their own would mean-center them, so the two specifications
#' compile the same model. The noncentered default of structured blocks
#' yields to these requests: when the steps above refuse a request, they are
#' run once more with the structured blocks left to the default treated like
#' the other blocks, and that result is used when it refuses no request; a
#' structured block it mean-centers records the block it yields to
#' (`~ x + ar1(t | g) + (1 | k) + (1 | q) + ar1(t | h)`, with `h` nested in
#' `g` and a request on `h`, mean-centers `g` around the intercept as the
#' parent of `h`). The fitted random-effect
#' metadata records `"mean_centered"` as requested for every such block, its
#' resolved parameterization, that the request came from the top-level
#' default (`parameterization_origin = "default"`; `"explicit"` for other
#' requests), and, for a block compiled noncentered, the
#' reason (for example, that a later crossed block has no fixed term left to
#' absorb). These choices are made once, by [JAGS_fit()] (or [JAGS_formula()]):
#' [JAGS_formula_draws()] on draws that carry the fitted design, and
#' [JAGS_bridgesampling()] with formula inputs, compile each block that the
#' supplied `prior_random()` leaves to the top-level default with the
#' resolution and reason the fit recorded for it, as if that resolution were
#' requested explicitly, when the fitted record's origin is `"default"` (a
#' record without an origin is explicit). The supplied inputs are still checked against the
#' fit; for example, a block's own `parameterization` that differs from the
#' fitted request is refused by the bridge.
#'
#' @param ... named `random_block()` specifications and, optionally,
#'   top-level `random_variance_allocation()` specifications.
#' @param sd prior distribution for random-effect standard deviations. In
#'   `random_block()`, it is the default for the terms that `terms` does not
#'   override, and may be omitted when `terms` covers every SD of the block
#'   (see the standard-deviation priors section).
#' @param covariance optional `random_covariance()` specification.
#' @param cor optional correlation prior. Use `prior_lkj()` for unstructured
#'   correlation matrices and an ordinary scalar prior for structured
#'   correlation models.
#' @param monitor `random_monitor()` object.
#' @param new_levels `random_new_levels()` object controlling prediction for
#'   previously unseen grouping levels.
#' @param parameterization requested sampled random-effect parameterization:
#'   `"noncentered"`, `"centered"`, `"mean_centered"`, or `"auto"`. The
#'   top-level value is inherited by blocks without an explicit
#'   `random_block()` override; a top-level `"mean_centered"` compiles the
#'   blocks that cannot be mean-centered, and the structured blocks `cs()`,
#'   `hcs()`, `ar1()`, and `har()`, noncentered, while a block's own
#'   `"mean_centered"` is refused for the former and mean-centers the latter
#'   (see the parameterization section).
#'   The top-level default `NULL` declares no parameterization: the blocks
#'   are compiled noncentered, as under `"noncentered"`, unless a sampler
#'   policy of [JAGS_fit()] (`sampler_policy`) fills it, which an explicit
#'   value prevents. A rebuild against a fitted design ([JAGS_bridgesampling()]
#'   with formula inputs, [JAGS_formula_draws()] on draws that carry the
#'   design) reads `NULL` from that design: `"mean_centered"` when one of its
#'   blocks took its parameterization from the top-level default,
#'   `"noncentered"` otherwise. In `random_block()`, `NULL` inherits the
#'   top-level value.
#' @param allocation optional `random_variance_allocation()` specification, or
#'   a list of such specifications, defining aggregate-SD plus Dirichlet variance
#'   allocation across named random-effect blocks.
#' @param sd_source for `random_block()`, optional external random-effect SD
#'   source created with `random_sd_source()`. A block-local `sd_source`
#'   replaces inherited top-level SD priors and inherited covariance SD priors,
#'   but conflicts with block-local `sd`, block-local `covariance$sd`, and
#'   term-specific SD overrides. For `random_variance_allocation()`, root
#'   allocations must specify exactly one of `sd` or `sd_source`; child
#'   allocations inherit their SD budget from `parent`.
#'
#' @return A list-like S3 object describing random-effect priors, covariance
#'   settings, allocation settings, and monitoring policy.
#'
#' @examples
#' sd_prior <- prior(
#'   "normal", list(mean = 0, sd = 0.5),
#'   truncation = list(lower = 0, upper = Inf)
#' )
#' cor_prior <- prior("normal", list(mean = 0, sd = 0.5))
#'
#' # One SD prior used for every random-effect block.
#' prior_random(sd = sd_prior)
#'
#' # Override a named block while keeping a global default.
#' prior_random(
#'   sd = sd_prior,
#'   study = random_block(sd = prior("gamma", list(shape = 2, rate = 2)))
#' )
#'
#' # Unstructured covariance: omitted correlation resolves to LKJ(1).
#' prior_random(
#'   study = random_block(sd = sd_prior)
#' )
#'
#' # Scalar-correlation structure with a Fisher-z prior.
#' prior_random(
#'   study_time = random_block(
#'     covariance = random_covariance(
#'       structure = "AR",
#'       sd = sd_prior,
#'       cor = cor_prior,
#'       cor_scale = "fisher_z"
#'     )
#'   )
#' )
#'
#' # Total heterogeneity plus Dirichlet variance allocation. The allocation
#' # has an internal name but no redundant public owner: sd_total,
#' # var_prop(study), and var_prop(outcome).
#' prior_random(
#'   random_variance_allocation(
#'     name = "heterogeneity",
#'     display_name = "",
#'     terms = c(study = "study", outcome = "outcome"),
#'     sd = sd_prior,
#'     weights = prior("dirichlet", list(alpha = c(1, 1)))
#'   )
#' )
#'
#' # Allocate a block SD across its coefficient components. This exposes
#' # study_components: sd_common, study_components: var_mult(intercept), and
#' # study_components: sd_mult(intercept), with analogous names for slopes.
#' prior_random(
#'   random_variance_allocation(
#'     name = "study_components",
#'     terms = "study",
#'     target = "sd_component",
#'     scale = "mean_variance",
#'     sd = sd_prior,
#'     weights = prior("dirichlet", list(alpha = c(1, 1)))
#'   )
#' )
#'
#' # A child allocation can split one inherited variance budget.
#' prior_random(
#'   random_variance_allocation(
#'     name = "total_re",
#'     terms = c(nested = "nested", simple = "study"),
#'     sd = sd_prior,
#'     weights = prior("dirichlet", list(alpha = c(1, 1)))
#'   ),
#'   random_variance_allocation(
#'     name = "nested_split",
#'     parent = allocation_ref("total_re", "nested"),
#'     terms = c("paper", "country"),
#'     weights = prior("dirichlet", list(alpha = c(3, 1)))
#'   )
#' )
#' @export
prior_random <- function(..., sd = NULL, covariance = NULL, cor = NULL,
                         monitor = random_monitor(),
                         new_levels = random_new_levels(),
                         allocation = NULL,
                         parameterization = NULL){

  blocks <- list(...)
  dot_allocations <- vapply(blocks, inherits, logical(1), what = "random_variance_allocation")
  if(any(dot_allocations)){
    if(!is.null(allocation)){
      stop("Variance allocation priors must be supplied either in '...' or in 'allocation', not both.", call. = FALSE)
    }
    allocation <- blocks[dot_allocations]
    blocks <- blocks[!dot_allocations]
    if(length(allocation) == 1L &&
       (is.null(names(allocation)) || !nzchar(names(allocation)))){
      allocation <- allocation[[1L]]
    }
  }
  .bt_check_random_prior_blocks(blocks)
  .bt_check_random_sd_prior(sd, allow_NULL = TRUE)

  if(is.null(covariance)){
    covariance <- random_covariance(cor = cor)
  }else{
    .bt_check_random_covariance(covariance)
    if(!is.null(cor)){
      stop("'cor' cannot be supplied together with 'covariance'.", call. = FALSE)
    }
  }

  .bt_check_random_monitor(monitor)
  .bt_check_random_new_levels(new_levels)
  .bt_check_random_parameterization(parameterization, allow_NULL = TRUE)
  .bt_check_random_allocation(allocation)

  out <- list(
    sd         = sd,
    covariance = covariance,
    monitor    = monitor,
    new_levels = new_levels,
    parameterization = parameterization,
    allocation = allocation,
    blocks     = blocks
  )
  class(out) <- c("prior_random", "list")

  out
}

#' @rdname prior_random
#' @param terms for `random_block()`, an optional named list of term-specific
#'   SD overrides. Each entry must be either a prior object or
#'   `random_block(sd = ...)`, and names must match resolved model terms such
#'   as `"intercept"` or a slope term label (the index term for HCS and HAR).
#'   Terms not listed use `sd`; when every term is listed, `sd` may be
#'   omitted. For
#'   `random_variance_allocation()`, optional random-effect block names targeted
#'   by the shared allocation. If `NULL`, the allocation targets all remaining
#'   unallocated random-effect blocks at resolution time.
#' @param contrasts for `random_block()`, an optional named character vector
#'   mapping factor predictors in that block to contrast families. Accepted
#'   values are `"treatment"` (also spelled `"dummy"`), `"independent"`,
#'   `"orthonormal"`, `"meandif"`, `"cumulative"`, and `"cumulative_levels"`
#'   (with or without the `contr.` prefix). Random-block contrasts are resolved independently of
#'   the fixed-effect design. The block codes the factor by this contrast in
#'   all its terms; with the formula's default declared coding, an
#'   `"independent"` contrast is how a block gets one random coefficient per
#'   level, also in a term whose lower-order term or block intercept is
#'   omitted (see [JAGS_formula()]). Correlation structures with a
#'   structure-defined level basis do not accept this argument.
#' @export
random_block <- function(sd = NULL, covariance = NULL, cor = NULL,
                         monitor = NULL, new_levels = NULL, terms = NULL,
                         contrasts = NULL,
                         sd_source = NULL,
                         parameterization = NULL){

  .bt_check_random_sd_prior(sd, allow_NULL = TRUE)
  .bt_check_random_sd_source(sd_source, allow_NULL = TRUE)
  .bt_check_random_block_terms(terms)
  contrasts <- .bt_random_contrasts_normalize(contrasts)

  if(is.null(covariance)){
    covariance <- if(is.null(cor)){
      NULL
    }else{
      random_covariance(cor = cor)
    }
  }else{
    .bt_check_random_covariance(covariance)
    if(!is.null(cor)){
      stop("'cor' cannot be supplied together with 'covariance'.", call. = FALSE)
    }
  }
  covariance_sd <- if(!is.null(covariance)) covariance$sd else NULL
  if(!is.null(sd) && !is.null(covariance_sd)){
    stop(
      "Random-effect SD prior was supplied both as 'sd' and 'covariance = random_covariance(sd = ...)'. Supply it in only one place.",
      call. = FALSE
    )
  }
  if(!is.null(sd_source)){
    if(!is.null(sd)){
      stop("'sd_source' cannot be supplied together with block-local 'sd'.", call. = FALSE)
    }
    if(!is.null(covariance_sd)){
      stop("'sd_source' cannot be supplied together with block-local 'covariance$sd'.", call. = FALSE)
    }
    if(!is.null(terms)){
      stop("'sd_source' cannot be supplied together with term-specific SD overrides in 'terms'.", call. = FALSE)
    }
  }
  if(!is.null(monitor)){
    .bt_check_random_monitor(monitor)
  }
  if(!is.null(new_levels)){
    .bt_check_random_new_levels(new_levels)
  }
  .bt_check_random_parameterization(parameterization, allow_NULL = TRUE)

  out <- list(
    sd         = sd,
    covariance = covariance,
    monitor    = monitor,
    new_levels = new_levels,
    parameterization = parameterization,
    terms      = terms,
    contrasts  = contrasts,
    sd_source  = sd_source
  )
  class(out) <- c("random_block", "list")

  out
}

#' @rdname prior_random
#' @param name required stable allocation identifier used by the backend and
#'   by [allocation_ref()].
#' @param display_name public semantic owner used as the parameter-name prefix.
#'   It defaults to `name`; use `""` when a single model component needs no
#'   disambiguating prefix.
#' @param component_names optional public names for the allocation components,
#'   in the same order as `terms`. Internal component identifiers remain the
#'   (sanitized) names of `terms`. A sole `""` suppresses the redundant public
#'   component argument for a one-component allocation.
#' @param parent optional `allocation_ref()` object selecting a component of an
#'   earlier named allocation. Child allocations inherit that component's SD
#'   budget and must not specify `sd` or `sd_source`.
#' @param target allocation target type. `"block"` allocates across named
#'   random-effect blocks or symbolic intermediate components.
#'   `"sd_component"` expands one selected heterogeneous block to its resolved
#'   SD components (one per exchangeable unit of a mean-difference or
#'   orthonormal factor term).
#' @param scale variance normalization. `"total_variance"` uses
#'   `sd_child = sd_parent * sqrt(w)`. `"mean_variance"` uses
#'   `sd_child = sd_parent * sqrt(K * w)` and is intended for
#'   `target = "sd_component"` heterogeneity tests.
#'   Summaries report the realized, gate-adjusted variance proportion for
#'   `"total_variance"` and `K * w` as a variance multiplier to the average
#'   SD-component variance for `"mean_variance"`.
#' @param weights optional Dirichlet simplex prior over allocation weights.
#' @param inclusion optional named list of scalar probability priors, keyed by
#'   allocation component label. For `target = "block"`, each listed component
#'   receives an independent Bernoulli gate and its SD contribution is multiplied
#'   by that gate. Public total-variance aggregates include these zero branches,
#'   while variance proportions condition on at least one active component.
#'   Gate names must match resolved allocation component labels.
#'   A block allocation with exactly one term is permitted only as a gate-only
#'   allocation: `weights` must be `NULL` and `inclusion` must name that term.
#'   Conditioning a gated total on presence uses the binding-factor (parent)
#'   gates that define a positive realized source, not every nested component
#'   gate; a total whose components all have inclusion gates and which also has
#'   parent gates cannot be conditioned (see [parameter_mixed_posterior()]).
#'   `inclusion` is not supported with `target = "sd_component"`.
#' @param gate_action what happens to the variance of a component whose
#'   inclusion gate closes (see the variance allocation section).
#'   `"remove"` drops it: the open components keep their preallocated
#'   variances. `"redistribute"` divides the incoming variance among the open
#'   components in proportion to their weights. Both actions have the same gate
#'   probabilities and variance proportions, and coincide without gates or
#'   when every gate is open. `"redistribute"` requires `target = "block"`.
#' @export
random_variance_allocation <- function(name, terms = NULL, sd = NULL,
                                       weights = NULL,
                                       parent = NULL,
                                       target = c("block", "sd_component"),
                                       scale = c("total_variance", "mean_variance"),
                                       sd_source = NULL,
                                       inclusion = NULL,
                                       gate_action = c("remove", "redistribute"),
                                       display_name = name,
                                       component_names = NULL){

  check_char(terms, "terms", check_length = 0, allow_NULL = TRUE, allow_NA = FALSE)
  if(!is.null(terms) && anyDuplicated(terms)){
    stop("'terms' in random_variance_allocation() must be unique.", call. = FALSE)
  }
  .bt_check_random_allocation_term_labels(terms)
  target <- match.arg(target)
  scale <- match.arg(scale)
  gate_action <- match.arg(gate_action)
  if(identical(scale, "mean_variance") && !identical(target, "sd_component")){
    stop("'scale = \"mean_variance\"' is supported only with target = \"sd_component\".", call. = FALSE)
  }
  .bt_check_random_allocation_gate_action(gate_action, target)
  .bt_check_random_allocation_ref(parent, allow_NULL = TRUE)
  if(is.null(parent)){
    if(is.null(sd) && is.null(sd_source)){
      stop("Root variance allocations must specify exactly one of 'sd' or 'sd_source'.", call. = FALSE)
    }
    if(!is.null(sd) && !is.null(sd_source)){
      stop("Root variance allocations must specify exactly one of 'sd' or 'sd_source', not both.", call. = FALSE)
    }
    .bt_check_random_sd_prior(sd, allow_NULL = TRUE)
    .bt_check_random_sd_source(sd_source, allow_NULL = TRUE)
  }else{
    if(!is.null(sd)){
      stop("Child variance allocations inherit their SD budget from 'parent' and must not specify 'sd'.", call. = FALSE)
    }
    if(!is.null(sd_source)){
      stop("Child variance allocations inherit their SD budget from 'parent' and must not specify 'sd_source'.", call. = FALSE)
    }
  }
  if(identical(target, "sd_component") && (is.null(terms) || length(terms) != 1L)){
    stop("'target = \"sd_component\"' requires exactly one random-effect block in 'terms'.", call. = FALSE)
  }
  if(identical(target, "sd_component") && !is.null(inclusion)){
    stop(
      "Variance allocation inclusion currently supports target = \"block\".",
      call. = FALSE
    )
  }
  gate_only <- identical(target, "block") && !is.null(terms) &&
    length(terms) == 1L && is.null(weights) && !is.null(inclusion)
  if(gate_only){
    .bt_check_random_allocation_inclusion(inclusion)
    component_labels <- .bt_random_variance_allocation_component_labels(terms)
    if(!identical(sort(names(inclusion)), sort(unname(component_labels)))){
      stop(
        "A one-component block allocation requires 'inclusion' to name its sole resolved component.",
        call. = FALSE
      )
    }
  }
  if(identical(target, "block") && !is.null(terms) && length(terms) < 2L &&
     !gate_only){
    stop(
      "Block variance allocation requires at least two resolved random-effect blocks, ",
      "unless one block is supplied with a sole 'inclusion' gate and no 'weights'.",
      call. = FALSE
    )
  }
  if(is.null(weights)){
    if(identical(target, "block") && !is.null(terms) && length(terms) >= 2L){
      weights <- prior("dirichlet", list(alpha = rep(1, length(terms))))
    }
  }else{
    .bt_check_random_allocation_prior(weights)
  }
  .bt_check_random_allocation_inclusion(inclusion)
  check_char(name, "name", allow_NA = FALSE)
  .bt_validate_random_effect_reserved_name(
    name,
    context = "variance allocation labels"
  )
  if(!grepl("^[A-Za-z][A-Za-z0-9_]*$", name)){
    stop("'name' must start with a letter and contain only letters, numbers, and underscores.", call. = FALSE)
  }
  check_char(display_name, "display_name", allow_NA = FALSE)
  check_char(component_names, "component_names", check_length = 0,
             allow_NULL = TRUE, allow_NA = FALSE)
  if(!is.null(component_names)){
    if(is.null(terms) || length(component_names) != length(terms)){
      stop("'component_names' must have one public name for each entry in 'terms'.", call. = FALSE)
    }
    hidden_single_component <- length(component_names) == 1L &&
      identical(component_names, "")
    if((any(!nzchar(component_names)) && !hidden_single_component) ||
       anyDuplicated(component_names)){
      stop(
        "'component_names' must be unique and non-empty, except that a sole empty name may suppress a redundant public component argument.",
        call. = FALSE
      )
    }
  }

  if(identical(target, "block") && !is.null(terms) &&
     !is.null(weights) && length(terms) != weights$parameters[["K"]]){
    stop(
      "The Dirichlet allocation dimension must match the number of targeted random-effect terms.",
      call. = FALSE
    )
  }

  out <- list(
    terms      = terms,
    sd         = sd,
    sd_source  = sd_source,
    weights    = weights,
    inclusion  = inclusion,
    name       = name,
    display_name = display_name,
    component_names = component_names,
    parent     = parent,
    target     = target,
    scale      = scale,
    gate_action = gate_action
  )
  class(out) <- c("random_variance_allocation", "list")

  out
}

#' @rdname prior_random
#' @param allocation_name allocation name referenced by `allocation_ref()`.
#' @param component component label inside the referenced allocation. Named
#'   `terms` supply component labels; unnamed `terms` use sanitized term names.
#' @export
allocation_ref <- function(allocation_name, component){

  check_char(allocation_name, "allocation_name", allow_NA = FALSE)
  check_char(component, "component", allow_NA = FALSE)
  .bt_validate_random_effect_reserved_name(
    c(allocation_name, component),
    context = "variance allocation references"
  )
  if(!grepl("^[A-Za-z][A-Za-z0-9_]*$", allocation_name)){
    stop("'allocation_name' must start with a letter and contain only letters, numbers, and underscores.", call. = FALSE)
  }
  if(!grepl("^[A-Za-z][A-Za-z0-9_]*$", component)){
    stop("'component' must start with a letter and contain only letters, numbers, and underscores.", call. = FALSE)
  }

  out <- list(
    allocation = allocation_name,
    component  = component
  )
  class(out) <- c("random_allocation_ref", "list")

  out
}

#' @rdname prior_random
#' @param structure covariance structure label. Accepted labels are `"ID"`,
#'   `"DIAG"`, `"CS"`, `"HCS"`, `"AR"` / `"AR1"`, `"HAR"`, `"CAR"`, and
#'   `"UN"` / `"US"`; matching is case-insensitive.
#' @param eta LKJ concentration parameter used when `cor` is omitted for
#'   unstructured covariance. Values above one regularize correlations toward
#'   zero; `eta = 1` is uniform over correlation matrices.
#' @param cor_scale scale for an explicitly supplied scalar correlation prior.
#'   `"fisher_z"` is the default, `"logit"` uses a logit transform of the valid
#'   raw-correlation interval, and `"cor"` uses the raw correlation parameter.
#'   Coordinates beyond about 19 (Fisher-z) or 36.7 (logit) in absolute value
#'   map to a correlation of exactly +-1 in double precision (see
#'   [prior_random()]).
#'   For multi-column scalar-correlation structures, omitted `cor` resolves to
#'   a uniform prior on the raw correlation scale; explicitly requesting another
#'   scale without supplying `cor` is an error. US/UN structures use an LKJ prior
#'   instead. ID/DIAG structures and single-column blocks have no applicable
#'   scalar correlation.
#' @export
random_covariance <- function(structure = NULL, sd = NULL, cor = NULL,
                              eta = NULL,
                              cor_scale = c("fisher_z", "cor", "logit")){

  explicit_fields <- character()
  if(!missing(structure)) explicit_fields <- c(explicit_fields, "structure")
  if(!missing(sd)) explicit_fields <- c(explicit_fields, "sd")
  if(!missing(cor)) explicit_fields <- c(explicit_fields, "cor")
  if(!missing(cor_scale)) explicit_fields <- c(explicit_fields, "cor_scale")
  if(!missing(eta) && !is.null(eta)) explicit_fields <- c(explicit_fields, "cor")

  cor_scale <- match.arg(cor_scale)
  .bt_check_random_sd_prior(sd, allow_NULL = TRUE)

  if(!is.null(eta)){
    if(!is.null(cor)){
      stop("'eta' cannot be supplied together with explicit 'cor'.", call. = FALSE)
    }
    check_real(eta, "eta", lower = 0, allow_bound = FALSE, allow_NA = FALSE)
    if(!is.finite(eta)){
      stop("'eta' must be finite.", call. = FALSE)
    }
    if(is.null(cor)){
      cor <- prior_lkj(eta = eta)
    }
  }
  if(!is.null(cor)){
    .bt_check_random_correlation_prior(cor)
    if(inherits(cor, "prior_lkj") && "cor_scale" %in% explicit_fields){
      stop("'cor_scale' applies only to scalar correlation priors.", call. = FALSE)
    }
  }
  if(!is.null(structure)){
    check_char(structure, "structure", allow_NA = FALSE)
    structure <- .bt_random_covariance_normalize(structure)
  }

  out <- list(
    structure = structure,
    sd        = sd,
    cor       = cor,
    cor_scale = cor_scale
  )
  class(out) <- c("random_covariance", "list")
  attr(out, "explicit_fields") <- unique(explicit_fields)

  if(!is.null(structure)){
    .bt_validate_random_covariance_for_structure(
      out,
      structure = tolower(structure),
      label = "random_covariance()"
    )
  }

  out
}

#' @rdname prior_random
#' @param include_correlation whether to monitor the correlation matrix for
#'   `prior_lkj()`.
#' @param include_primitives whether to retain LKJ primitive beta coordinates
#'   for backend inspection. They remain internal and are not added to the
#'   public semantic parameter catalog.
#' @export
prior_lkj <- function(eta = 1, include_correlation = TRUE,
                      include_primitives = FALSE){

  check_real(eta, "eta", lower = 0, allow_bound = FALSE, allow_NA = FALSE)
  if(!is.finite(eta)){
    stop("'eta' must be finite.", call. = FALSE)
  }
  check_bool(include_correlation, "include_correlation")
  check_bool(include_primitives, "include_primitives")

  out <- list(
    eta = eta,
    include_correlation = include_correlation,
    include_primitives = include_primitives
  )
  class(out) <- c("prior_lkj", "list")

  out
}

#' @rdname prior_random
#' @param latent whether to monitor standardized latent random effects.
#'   Required for bridge sampling and coefficient reconstruction.
#' @param coefficients whether to monitor realized group-level coefficients.
#'   This is convenient for inspection but can be memory intensive.
#' @param correlation whether correlation matrices are part of the semantic
#'   monitored output. Scalar CS/HCS/AR1/HAR/CAR backends retain only an
#'   internal `rho` coordinate during sampling and derive the requested matrix
#'   afterward; this avoids a quadratic JAGS graph without changing the public
#'   `cor` target.
#' @param lkj_primitives whether to retain LKJ primitive beta coordinates for
#'   backend inspection. They remain internal rather than semantic catalog
#'   quantities. For formula `us` random effects, raw LKJ primitive `u`
#'   coordinates are always retained internally because bridge sampling
#'   evaluates the LKJ prior on those coordinates.
#' @export
random_monitor <- function(latent = TRUE, coefficients = FALSE,
                           correlation = TRUE, lkj_primitives = FALSE){

  check_bool(latent, "latent")
  check_bool(coefficients, "coefficients")
  check_bool(correlation, "correlation")
  check_bool(lkj_primitives, "lkj_primitives")

  out <- list(
    latent = latent,
    coefficients = coefficients,
    correlation = correlation,
    lkj_primitives = lkj_primitives
  )
  class(out) <- c("random_monitor", "list")

  out
}

#' @rdname prior_random
#' @param method new-level prediction method: `"error"` disallows new levels,
#'   `"zero"` fixes their random-effect contribution at zero, and `"sample"`
#'   treats them as draws from the fitted random-effect distribution.
#' @export
random_new_levels <- function(method = c("error", "zero", "sample")){

  method <- match.arg(method)

  out <- list(
    method = method,
    allow = !identical(method, "error")
  )
  class(out) <- c("random_new_levels", "list")

  out
}

.bt_random_new_levels_resolve <- function(new_levels){

  if(is.null(new_levels)){
    return(random_new_levels())
  }
  if(is.character(new_levels) && length(new_levels) == 1L &&
     !is.na(new_levels)){
    if(new_levels %in% c("error", "zero", "sample")){
      return(random_new_levels(method = new_levels))
    }
  }
  .bt_check_random_new_levels(new_levels)
  new_levels
}

.bt_random_effect_new_levels_policy <- function(random_term,
                                                override = NULL){

  if(!is.null(override)){
    return(.bt_random_new_levels_resolve(override))
  }
  new_levels <- random_term$new_levels
  if(is.null(new_levels)){
    return(random_new_levels())
  }

  .bt_random_new_levels_resolve(new_levels)
}

is.prior_random <- function(x){
  inherits(x, "prior_random")
}

.bt_check_prior_random <- function(x, allow_NULL = FALSE){

  if(is.null(x) && isTRUE(allow_NULL)){
    return(invisible(TRUE))
  }
  if(!is.prior_random(x)){
    stop("'prior_random' must be created with prior_random().", call. = FALSE)
  }
  .bt_refuse_random_improper(x, "prior_random")
  # an undeclared top-level parameterization (NULL) is resolved by the
  # compiler (.bt_prior_random_resolve())
  .bt_check_random_parameterization(x$parameterization, allow_NULL = TRUE)
  .bt_check_random_prior_blocks(x$blocks)

  invisible(TRUE)
}

.bt_check_random_prior_blocks <- function(blocks){

  if(length(blocks) == 0L){
    return(invisible(TRUE))
  }
  if(is.null(names(blocks)) || any(!nzchar(names(blocks)))){
    stop("Random-effect block overrides in '...' must be named.", call. = FALSE)
  }
  if(anyDuplicated(names(blocks))){
    stop("Random-effect block override names must be unique.", call. = FALSE)
  }
  for(i in seq_along(blocks)){
    if(!inherits(blocks[[i]], "random_block")){
      stop("Random-effect block override '", names(blocks)[i], "' must be created with random_block().", call. = FALSE)
    }
    .bt_check_random_block_terms(blocks[[i]]$terms)
    .bt_random_contrasts_normalize(blocks[[i]]$contrasts)
    .bt_check_random_parameterization(
      blocks[[i]]$parameterization,
      allow_NULL = TRUE
    )
  }

  invisible(TRUE)
}

.bt_check_random_block_terms <- function(terms){

  if(is.null(terms)){
    return(invisible(TRUE))
  }
  if(!is.list(terms)){
    stop("Random-effect term overrides in 'terms' must be a named list.", call. = FALSE)
  }
  term_names <- names(terms)
  if(is.null(term_names) || any(is.na(term_names)) || any(!nzchar(term_names))){
    stop("Random-effect term overrides in 'terms' must be named.", call. = FALSE)
  }
  if(anyDuplicated(term_names)){
    stop("Random-effect term override names must be unique.", call. = FALSE)
  }
  for(term in term_names){
    override <- terms[[term]]
    if(is.prior(override)){
      .bt_check_random_sd_prior(override)
      next
    }
    if(inherits(override, "random_block") && !is.null(override$sd)){
      .bt_check_random_sd_prior(override$sd)
      next
    }
    stop(
      "Random-effect term override '", term,
      "' must be a prior or random_block(sd = ...).",
      call. = FALSE
    )
  }

  invisible(TRUE)
}

.bt_random_contrasts_normalize <- function(contrasts){

  if(is.null(contrasts)){
    return(NULL)
  }
  check_char(
    contrasts,
    "contrasts",
    check_length = 0,
    allow_NA = FALSE
  )
  contrast_names <- names(contrasts)
  if(is.null(contrast_names) || any(!nzchar(contrast_names))){
    stop("Random-block 'contrasts' must be a named character vector.", call. = FALSE)
  }
  if(anyDuplicated(contrast_names)){
    stop("Random-block contrast predictor names must be unique.", call. = FALSE)
  }
  supported <- c(
    treatment = "contr.treatment",
    dummy = "contr.treatment",
    independent = "contr.independent",
    orthonormal = "contr.orthonormal",
    meandif = "contr.meandif",
    cumulative = "contr.ordered_cumulative",
    cumulative_levels = "contr.ordered_cumulative_levels",
    "contr.treatment" = "contr.treatment",
    "contr.dummy" = "contr.treatment",
    "contr.independent" = "contr.independent",
    "contr.orthonormal" = "contr.orthonormal",
    "contr.meandif" = "contr.meandif",
    "contr.cumulative" = "contr.ordered_cumulative",
    "contr.cumulative_levels" = "contr.ordered_cumulative_levels",
    "contr.ordered_cumulative" = "contr.ordered_cumulative",
    "contr.ordered_cumulative_levels" = "contr.ordered_cumulative_levels"
  )
  unknown <- unique(contrasts[!contrasts %in% names(supported)])
  if(length(unknown) > 0L){
    stop(
      "Unknown random-block contrast value(s): ",
      paste0("'", unknown, "'", collapse = ", "),
      ".",
      call. = FALSE
    )
  }

  stats::setNames(unname(supported[contrasts]), contrast_names)
}

.bt_check_random_sd_prior <- function(x, allow_NULL = FALSE){

  if(is.null(x) && isTRUE(allow_NULL)){
    return(invisible(TRUE))
  }
  if(!is.prior(x)){
    stop("Random-effect SD specifications must be prior objects.", call. = FALSE)
  }
  .bt_refuse_random_improper(x, "sd")
  .bt_check_random_sd_prior_support(x)

  invisible(TRUE)
}

# Standard deviations are nonnegative, so their priors must be too. The check
# runs at construction; the backend must never receive a prior it would have to
# silently truncate.
.bt_check_random_sd_prior_support <- function(x){

  if(is.prior.ordered(x)){
    .bt_check_random_sd_prior_support(x$total)
    return(invisible(TRUE))
  }

  if(is.prior.spike_and_slab(x) || is.prior.mixture(x)){
    for(i in seq_along(x)){
      .bt_check_random_sd_prior_support(x[[i]])
    }
    return(invisible(TRUE))
  }

  .bt_check_random_sd_vector_prior(x)
  # Factor and simplex families carry their support in the structure
  # the backend resolves, not in a scalar truncation; leave those to it.
  if(is.prior.none(x) || !is.prior.simple(x)){
    return(invisible(TRUE))
  }

  if(is.prior.point(x)){
    location <- x$parameters[["location"]]
    if(is.expression(location)){
      stop(
        "The 'sd' prior cannot be an expression point: a point SD must be a ",
        "nonnegative number. Use a numeric point or a prior distribution.",
        call. = FALSE
      )
    }
    if(length(location) == 0L || anyNA(location) || any(location < 0)){
      stop("The 'sd' prior must have nonnegative support.", call. = FALSE)
    }
    return(invisible(TRUE))
  }

  lower <- x$truncation[["lower"]]
  if(!is.null(lower) && length(lower) == 1L && !is.na(lower) && lower < 0){
    stop("The 'sd' prior must have nonnegative support.", call. = FALSE)
  }

  invisible(TRUE)
}

.bt_check_random_sd_vector_prior <- function(x){

  if(is.prior.vector(x) && !is.prior.point(x)){
    stop("Unsupported multivariate random-effect SD prior. Use nonnegative scalar SD priors.",
         call. = FALSE)
  }
  invisible(TRUE)
}

# Whether 'x' would be accepted unchanged as the owned SD prior of a variance
# allocation (random_variance_allocation(sd = x)): a prior of one coordinate,
# of a scalar family, whose parameters are numbers (prior() already refuses
# expression truncation bounds), and that passes the construction and compiler
# checks of its nonnegative support (.bt_check_random_sd_prior_support(),
# .bt_random_effect_force_nonnegative_prior()). A predicate: nothing is
# truncated or repaired.
.bt_random_sd_prior_accepted <- function(x){

  if(!is.prior(x) || is.prior.none(x) || is.prior.ordered(x) ||
     !identical(.prior_linear_prior_dimension(x), 1L) ||
     .bt_random_prior_has_non_scalar_family(x) ||
     .bt_prior_has_expression(x)){
    return(FALSE)
  }

  isTRUE(tryCatch({
    .bt_check_random_sd_prior_support(x)
    .bt_random_effect_force_nonnegative_prior(x, "scale")
    TRUE
  }, error = function(condition) FALSE))
}

# A 'multiply_by' attribute m on a random-effect SD prior states the prior in
# units of m: the SD parameter keeps its declared prior and scale, and the
# block's effective SD (the per-column vector '<stem>_xRE_STDx' that scales
# its latent effects) is m times it. The attribute is accepted on the prior
# of an SD as a whole: the shared, block, and per-term SD priors (also of an
# exchangeable unit, of every covariance structure, and an ordered prior,
# whose SDs it all scales), a mixture or spike-and-slab container, and the
# total SD of a variance allocation (every SD derived from it). It is refused
# (.bt_random_multiply_by_stop()) on a correlation prior, the weights and
# gates of an allocation, the inclusion prior of a spike-and-slab prior, a
# component of a mixture, spike-and-slab, or ordered prior (like a component
# of a fixed-term prior), and is checked on the priors each block of the
# formula compiles (.bt_check_random_block_multiply_by()) and on its variance
# allocations (.bt_check_random_allocation_multiply_by()). Priors of
# 'prior_random' that the formula does not use are not checked.
# A formula recompiled for a design saved without applied multipliers (the
# rebuild state of .bt_formula_rebuild_state() with 'random_sd_multipliers'
# FALSE: BayesTools 0.5.0, and the fits #131 rebuilt) skips these checks and
# applies no multiplier, as such a design was fitted. The multipliers 0.5.0
# refused (on the SD prior of a slope or factor term,
# .bt_random_effect_sd_term_spec()) cannot be in such a design and stay
# refused there.
.bt_random_multiply_by_stop <- function(){

  # a simpleError in BayesTools 0.5.0, which refused it only for slopes
  stop(errorCondition(
    "'multiply_by' attribute is inadmissible for random effects",
    class = c("BayesTools_random_effects_multiply_by",
              "BayesTools_random_effects_error", "simpleError"),
    call = NULL
  ))
}

# The multiplier of a random-effect SD prior ('prior', the SD prior a block
# compiles, or the total SD prior of a variance allocation): NULL, a positive
# number, or the name of a model parameter, as a fixed term's 'multiply_by'.
# A name is emitted into the JAGS syntax as it is, so it must reference one
# scalar node: a JAGS name, or an indexed element such as "tau[2]" (which
# the evaluators read by its coordinate name, as for a fixed term); an
# expression such as "sigma + 1" is refused. 'label' names the prior in the
# refusal of an invalid value.
.bt_random_sd_prior_multiply_by <- function(prior, label = "random-effect SD"){

  multiply_by <- attr(prior, "multiply_by", exact = TRUE)
  if(is.null(multiply_by)){
    return(NULL)
  }
  valid <- if(is.numeric(multiply_by)){
    length(multiply_by) == 1L && is.null(dim(multiply_by)) && is.finite(multiply_by) && multiply_by > 0
  }else{
    is.character(multiply_by) && length(multiply_by) == 1L && !is.na(multiply_by) &&
      grepl("^[A-Za-z][A-Za-z0-9._]*(\\[[1-9][0-9]*(,[1-9][0-9]*)*\\])?$", multiply_by)
  }
  if(!valid){
    stop(errorCondition(
      paste0(
        "The 'multiply_by' attribute of the ", label, " prior must be one ",
        "positive number or the name of a model parameter."
      ),
      class = c("BayesTools_random_effects_multiply_by",
                "BayesTools_random_effects_error", "simpleError"),
      call = NULL
    ))
  }
  if(is.numeric(multiply_by)) as.numeric(multiply_by) else multiply_by
}

# A multiplier on a part of an SD prior (a component of a mixture or
# spike-and-slab prior or its inclusion prior, the total or an allocation of
# an ordered prior) or on a prior that is not an SD is refused; the SD prior
# itself may carry one (.bt_random_sd_prior_multiply_by()).
.bt_check_random_sd_prior_multiply_by <- function(prior, label = "random-effect SD"){

  if(is.null(prior)){
    return(invisible(NULL))
  }
  if(.bt_prior_components_have_multiply_by(prior)){
    .bt_random_multiply_by_stop()
  }

  invisible(.bt_random_sd_prior_multiply_by(prior, label = label))
}

# 'sd_priors': the priors of the SDs a block compiles
# (.bt_random_effect_sd_spec(), after its term overrides and any allocation
# binding; the Dirichlet weights of an SD-component allocation are not an SD);
# 'cor': its correlation prior after .bt_random_block_resolve_correlation(),
# or NULL.
.bt_check_random_block_multiply_by <- function(sd_priors, cor){

  if(.bt_prior_has_multiply_by(cor)){
    .bt_random_multiply_by_stop()
  }
  for(sd_prior in unname(sd_priors)){
    if(is.prior.simplex(sd_prior)){
      if(.bt_prior_has_multiply_by(sd_prior)){
        .bt_random_multiply_by_stop()
      }
      next
    }
    .bt_check_random_sd_prior_multiply_by(sd_prior)
  }

  invisible(TRUE)
}

# The variance allocations of 'prior_random', which a formula with random
# effects uses (.bt_random_sd_binding_context()): the total SD prior may carry
# a multiplier, its weights and gates may not.
.bt_check_random_allocation_multiply_by <- function(prior_random){

  for(allocation in .bt_random_allocation_list(prior_random$allocation)){
    others <- c(list(allocation$weights), unname(as.list(allocation$inclusion)))
    if(any(vapply(others, .bt_prior_has_multiply_by, logical(1)))){
      .bt_random_multiply_by_stop()
    }
    .bt_check_random_sd_prior_multiply_by(allocation$sd, label = "variance allocation total SD")
  }

  invisible(TRUE)
}

# Whether a component of a prior (of a mixture or spike-and-slab prior, and
# the inclusion prior of a spike-and-slab prior; the total and allocation
# priors of an ordered prior) carries a 'multiply_by' attribute
# (.bt_prior_has_multiply_by() also checks the prior itself).
.bt_prior_components_have_multiply_by <- function(x){

  if(is.null(x)){
    return(FALSE)
  }
  attr(x, "multiply_by") <- NULL
  .bt_prior_has_multiply_by(x)
}

# Whether a prior, or a component of it (of a mixture or spike-and-slab
# prior, and the inclusion prior of a spike-and-slab prior; the total and
# allocation priors of an ordered prior, only those bound to its term's
# ordered factors once it is bound), carries a 'multiply_by' attribute.
.bt_prior_has_multiply_by <- function(x){

  if(is.null(x)){
    return(FALSE)
  }
  if(!is.null(attr(x, "multiply_by", exact = TRUE))){
    return(TRUE)
  }
  components <- if(is.prior.ordered(x)){
    ordered_metadata <- attr(x, "ordered_metadata", exact = TRUE)
    c(list(x$total), if(is.null(ordered_metadata)){
      .bt_prior_ordered_allocation_priors(x$allocation)
    }else{
      lapply(unname(ordered_metadata$allocations), function(record) record$spec$prior)
    })
  }else if(is.prior.spike_and_slab(x)){
    c(unclass(x), list(.get_spike_and_slab_inclusion(x)))
  }else if(is.prior.mixture(x)){
    unclass(x)
  }
  any(vapply(components, .bt_prior_has_multiply_by, logical(1)))
}

.bt_prior_ordered_allocation_priors <- function(spec){

  if(identical(spec$type, "by_factor")){
    return(unlist(lapply(spec$allocations, .bt_prior_ordered_allocation_priors), recursive = FALSE))
  }
  list(spec$prior)
}

.bt_check_random_covariance <- function(x){

  if(!inherits(x, "random_covariance")){
    stop("'covariance' must be created with random_covariance().", call. = FALSE)
  }

  invisible(TRUE)
}

.bt_check_random_correlation_prior <- function(x){

  .bt_refuse_random_improper(x, "cor")
  if(inherits(x, "prior_lkj")){
    return(invisible(TRUE))
  }

  if(!is.prior(x)){
    stop("'cor' must be a scalar prior or prior_lkj().", call. = FALSE)
  }
  if(is.prior.none(x)){
    stop("Scalar correlation priors cannot use prior_none().", call. = FALSE)
  }
  if(.bt_random_prior_has_non_scalar_family(x)){
    stop("Scalar correlation priors must be ordinary scalar prior objects.", call. = FALSE)
  }

  invisible(TRUE)
}

.bt_random_prior_has_non_scalar_family <- function(x){

  if(.bt_prior_is_factor_family(x) ||
     is.prior.simplex(x) ||
     is.prior.vector(x) ||
     (is.prior.discrete(x) && !is.prior.point(x)) ||
     is.prior.PET(x) ||
     is.prior.PEESE(x) ||
     is.prior.weightfunction(x) ||
     inherits(x, "prior.bias_mixture")){
    return(TRUE)
  }
  if(is.prior.spike_and_slab(x) || is.prior.mixture(x)){
    return(any(vapply(x, .bt_random_prior_has_non_scalar_family, logical(1))))
  }

  FALSE
}

.bt_check_random_monitor <- function(x){

  if(!inherits(x, "random_monitor")){
    stop("'monitor' must be created with random_monitor().", call. = FALSE)
  }

  invisible(TRUE)
}

.bt_check_random_new_levels <- function(x, allow_NULL = FALSE){

  if(is.null(x) && isTRUE(allow_NULL)){
    return(invisible(TRUE))
  }
  if(!inherits(x, "random_new_levels")){
    stop("'new_levels' must be created with random_new_levels().", call. = FALSE)
  }
  if(!is.character(x$method) || length(x$method) != 1L ||
     is.na(x$method) || !x$method %in% c("error", "zero", "sample")){
    stop(
      "'new_levels$method' must be 'error', 'zero', or 'sample'.",
      call. = FALSE
    )
  }
  check_bool(x$allow, "new_levels$allow", allow_NA = FALSE)
  if(!identical(x$allow, !identical(x$method, "error"))){
    stop(
      "'new_levels$allow' must match 'new_levels$method'.",
      call. = FALSE
    )
  }

  invisible(TRUE)
}

.bt_check_random_parameterization <- function(x, allow_NULL = FALSE){

  check_char(
    x,
    "parameterization",
    allow_values = c("noncentered", "centered", "mean_centered", "auto"),
    allow_NULL = allow_NULL,
    allow_NA = FALSE
  )

  invisible(TRUE)
}

.bt_check_random_allocation <- function(x){

  if(is.null(x)){
    return(invisible(TRUE))
  }

  allocations <- .bt_random_allocation_list(x)
  allocation_names <- names(allocations)
  if(!is.null(allocation_names) && any(nzchar(allocation_names))){
    if(any(!nzchar(allocation_names))){
      stop("Variance allocation list names must be either all named or all unnamed.", call. = FALSE)
    }
    if(anyDuplicated(allocation_names)){
      stop("Variance allocation list names must be unique.", call. = FALSE)
    }
    .bt_validate_random_effect_reserved_name(
      allocation_names,
      context = "variance allocation list names"
    )
    bad <- !grepl("^[A-Za-z][A-Za-z0-9_]*$", allocation_names)
    if(any(bad)){
      stop("Variance allocation list names must start with a letter and contain only letters, numbers, and underscores.", call. = FALSE)
    }
  }
  if(length(allocations) == 0L){
    stop("'allocation' must contain at least one random_variance_allocation() object.", call. = FALSE)
  }
  for(i in seq_along(allocations)){
    allocation_error <- tryCatch(
      {
        .bt_check_random_allocation_entry(allocations[[i]])
        NULL
      },
      error = function(e)e
    )
    if(inherits(allocation_error, "error")){
      stop(
        "Variance allocation ", .bt_random_allocation_display_label(allocations, i),
        " is invalid: ", conditionMessage(allocation_error),
        call. = FALSE
      )
    }
  }

  invisible(TRUE)
}

# The allocation's own `name` is the identifier everything else uses; the name
# of the list entry is only a fallback for an object without one.
.bt_random_allocation_display_label <- function(allocations, i){

  allocation <- allocations[[i]]
  if(inherits(allocation, "random_variance_allocation") &&
     !is.null(allocation$name) && length(allocation$name) == 1L &&
     !is.na(allocation$name) && nzchar(allocation$name)){
    return(paste0("'", allocation$name, "'"))
  }

  allocation_names <- names(allocations)
  if(!is.null(allocation_names) && length(allocation_names) >= i &&
     !is.na(allocation_names[[i]]) && nzchar(allocation_names[[i]])){
    return(paste0("'", allocation_names[[i]], "'"))
  }

  paste0("#", i)
}

.bt_check_random_allocation_entry <- function(allocation){

  if(!inherits(allocation, "random_variance_allocation")){
    stop("'allocation' entries must be created with random_variance_allocation().", call. = FALSE)
  }
  check_char(allocation$name, "name", allow_NA = FALSE)
  .bt_validate_random_effect_reserved_name(
    allocation$name,
    context = "variance allocation labels"
  )
  if(!grepl("^[A-Za-z][A-Za-z0-9_]*$", allocation$name)){
    stop("'name' must start with a letter and contain only letters, numbers, and underscores.", call. = FALSE)
  }
  check_char(allocation$display_name, "display_name", allow_NA = FALSE)
  check_char(allocation$component_names, "component_names", check_length = 0,
             allow_NULL = TRUE, allow_NA = FALSE)
  if(!is.null(allocation$component_names)){
    if(is.null(allocation$terms) ||
       length(allocation$component_names) != length(allocation$terms)){
      stop("'component_names' must have one public name for each entry in 'terms'.", call. = FALSE)
    }
    hidden_single_component <- length(allocation$component_names) == 1L &&
      identical(allocation$component_names, "")
    if((any(!nzchar(allocation$component_names)) &&
        !hidden_single_component) ||
       anyDuplicated(allocation$component_names)){
      stop(
        "'component_names' must be unique and non-empty, except that a sole empty name may suppress a redundant public component argument.",
        call. = FALSE
      )
    }
  }
  target <- allocation$target
  scale <- allocation$scale
  check_char(target, "target", allow_values = c("block", "sd_component"), allow_NA = FALSE)
  check_char(scale, "scale", allow_values = c("total_variance", "mean_variance"), allow_NA = FALSE)
  if(identical(scale, "mean_variance") && !identical(target, "sd_component")){
    stop("'scale = \"mean_variance\"' is supported only with target = \"sd_component\".", call. = FALSE)
  }
  .bt_check_random_allocation_gate_action(
    .bt_random_variance_allocation_gate_action(allocation),
    target
  )
  .bt_check_random_allocation_term_labels(allocation$terms)
  .bt_check_random_allocation_ref(allocation$parent, allow_NULL = TRUE)
  if(is.null(allocation$parent)){
    if(is.null(allocation$sd) && is.null(allocation$sd_source)){
      stop("Root variance allocations must specify exactly one of 'sd' or 'sd_source'.", call. = FALSE)
    }
    if(!is.null(allocation$sd) && !is.null(allocation$sd_source)){
      stop("Root variance allocations must specify exactly one of 'sd' or 'sd_source', not both.", call. = FALSE)
    }
    .bt_check_random_sd_prior(allocation$sd, allow_NULL = TRUE)
    .bt_check_random_sd_source(allocation$sd_source, allow_NULL = TRUE)
  }else{
    if(!is.null(allocation$sd)){
      stop("Child variance allocations inherit their SD budget from 'parent' and must not specify 'sd'.", call. = FALSE)
    }
    if(!is.null(allocation$sd_source)){
      stop("Child variance allocations inherit their SD budget from 'parent' and must not specify 'sd_source'.", call. = FALSE)
    }
  }
  if(!is.null(allocation$weights)){
    .bt_check_random_allocation_prior(allocation$weights)
  }
  .bt_check_random_allocation_inclusion(allocation$inclusion)
  if(identical(target, "sd_component") &&
     (is.null(allocation$terms) || length(allocation$terms) != 1L)){
    stop("'target = \"sd_component\"' requires exactly one random-effect block in 'terms'.", call. = FALSE)
  }
  if(identical(target, "block") &&
     !is.null(allocation$terms) &&
     !is.null(allocation$weights) &&
     length(allocation$terms) != allocation$weights$parameters[["K"]]){
    stop(
      "The Dirichlet allocation dimension must match the number of targeted random-effect terms.",
      call. = FALSE
    )
  }

  invisible(TRUE)
}

.bt_check_random_allocation_gate_action <- function(gate_action, target){

  check_char(gate_action, "gate_action",
             allow_values = c("remove", "redistribute"), allow_NA = FALSE)
  if(identical(gate_action, "redistribute") && !identical(target, "block")){
    stop("'gate_action = \"redistribute\"' is supported only with target = \"block\".", call. = FALSE)
  }

  invisible(TRUE)
}

.bt_check_random_allocation_inclusion <- function(inclusion,
                                                  component_labels = NULL,
                                                  allocation_label = NULL){

  if(is.null(inclusion)){
    return(invisible(TRUE))
  }
  .bt_refuse_nested_improper(inclusion, "inclusion", "a variance allocation")
  if(inherits(inclusion, "prior") || !is.list(inclusion)){
    stop("'inclusion' must be a named list of scalar probability priors.", call. = FALSE)
  }
  if(length(inclusion) == 0L){
    stop("'inclusion' must contain at least one component prior.", call. = FALSE)
  }
  inclusion_names <- names(inclusion)
  if(is.null(inclusion_names) || any(!nzchar(inclusion_names))){
    stop("'inclusion' must be a fully named list.", call. = FALSE)
  }
  if(anyDuplicated(inclusion_names)){
    stop("Variance allocation inclusion labels must be unique.", call. = FALSE)
  }
  .bt_validate_random_effect_reserved_name(
    inclusion_names,
    context = "variance allocation inclusion labels"
  )
  bad <- !grepl("^[A-Za-z][A-Za-z0-9_]*$", inclusion_names)
  if(any(bad)){
    stop("Variance allocation inclusion labels must start with a letter and contain only letters, numbers, and underscores.", call. = FALSE)
  }

  for(i in seq_along(inclusion)){
    .bt_check_random_allocation_inclusion_prior(
      inclusion[[i]],
      inclusion_names[[i]]
    )
  }

  if(!is.null(component_labels)){
    unknown <- setdiff(inclusion_names, component_labels)
    if(length(unknown) > 0L){
      label <- if(is.null(allocation_label) || !nzchar(allocation_label)){
        ""
      }else{
        paste0(" in allocation '", allocation_label, "'")
      }
      stop(
        "Variance allocation inclusion", label,
        " references unknown component label(s): ",
        paste(unknown, collapse = ", "),
        ".",
        call. = FALSE
      )
    }
  }

  invisible(TRUE)
}

.bt_check_random_allocation_inclusion_prior <- function(prior_inclusion,
                                                        component_label){

  if(!is.prior(prior_inclusion)){
    stop(
      "Variance allocation inclusion prior for component '",
      component_label,
      "' must be a prior object.",
      call. = FALSE
    )
  }
  probability_error <- tryCatch(
    {
      .check_spike_and_slab_inclusion_prior(prior_inclusion)
      NULL
    },
    error = function(e)e
  )
  if(inherits(probability_error, "error")){
    stop(
      "Variance allocation inclusion prior for component '",
      component_label,
      "' must be a scalar probability prior.",
      call. = FALSE
    )
  }

  if(is.prior.point(prior_inclusion)){
    location <- prior_inclusion$parameters[["location"]]
    if(!is.numeric(location) || length(location) != 1L ||
       is.na(location) || location < 0 || location > 1){
      stop(
        "Variance allocation inclusion prior for component '",
        component_label,
        "' must be bounded within 0 and 1.",
        call. = FALSE
      )
    }
    return(invisible(TRUE))
  }

  lower <- prior_inclusion$truncation[["lower"]]
  upper <- prior_inclusion$truncation[["upper"]]
  if(!is.numeric(lower) || length(lower) != 1L ||
     !is.numeric(upper) || length(upper) != 1L ||
     is.na(lower) || is.na(upper) || lower < 0 || upper > 1){
    stop(
      "Variance allocation inclusion prior for component '",
      component_label,
      "' must be bounded within 0 and 1.",
      call. = FALSE
    )
  }

  invisible(TRUE)
}

.bt_check_random_allocation_ref <- function(x, allow_NULL = FALSE){

  if(is.null(x) && isTRUE(allow_NULL)){
    return(invisible(TRUE))
  }
  if(!inherits(x, "random_allocation_ref")){
    stop("'parent' must be created with allocation_ref().", call. = FALSE)
  }
  check_char(x$allocation, "allocation", allow_NA = FALSE)
  check_char(x$component, "component", allow_NA = FALSE)
  .bt_validate_random_effect_reserved_name(
    c(x$allocation, x$component),
    context = "variance allocation references"
  )
  if(!grepl("^[A-Za-z][A-Za-z0-9_]*$", x$allocation)){
    stop("'allocation' must start with a letter and contain only letters, numbers, and underscores.", call. = FALSE)
  }
  if(!grepl("^[A-Za-z][A-Za-z0-9_]*$", x$component)){
    stop("'component' must start with a letter and contain only letters, numbers, and underscores.", call. = FALSE)
  }

  invisible(TRUE)
}

.bt_check_random_allocation_term_labels <- function(terms){

  if(is.null(terms)){
    return(invisible(TRUE))
  }
  labels <- names(terms)
  if(is.null(labels) || all(!nzchar(labels))){
    return(invisible(TRUE))
  }
  if(any(!nzchar(labels))){
    stop("Variance allocation 'terms' must be either all named or all unnamed.", call. = FALSE)
  }
  if(anyDuplicated(labels)){
    stop("Variance allocation term labels must be unique.", call. = FALSE)
  }
  .bt_validate_random_effect_reserved_name(
    labels,
    context = "variance allocation component labels"
  )
  bad <- !grepl("^[A-Za-z][A-Za-z0-9_]*$", labels)
  if(any(bad)){
    stop("Variance allocation term labels must start with a letter and contain only letters, numbers, and underscores.", call. = FALSE)
  }

  invisible(TRUE)
}

.bt_check_random_allocation_prior <- function(x){

  .bt_refuse_nested_improper(x, "weights", "a variance allocation")
  if(!is.prior.simplex(x) || !identical(x$distribution, "dirichlet")){
    stop(
      "Variance allocation priors must be Dirichlet simplex priors created with prior('dirichlet', list(alpha = ...)).",
      call. = FALSE
    )
  }
  K <- x$parameters[["K"]]
  if(!is.numeric(K) || length(K) != 1L || is.na(K) || K < 2L){
    stop(
      "Variance allocation Dirichlet priors must have at least two dimensions.",
      call. = FALSE
    )
  }

  invisible(TRUE)
}

.bt_random_allocation_list <- function(x){

  if(is.null(x)){
    return(list())
  }
  if(inherits(x, "random_variance_allocation")){
    return(list(x))
  }
  if(!is.list(x)){
    stop("'allocation' must be a random_variance_allocation() object or a list of them.", call. = FALSE)
  }

  x
}

.bt_random_covariance_normalize <- function(x){

  x <- toupper(x)
  aliases <- c(
    US = "US",
    UN = "US",
    DIAG = "DIAG",
    ID = "ID",
    CS = "CS",
    HCS = "HCS",
    AR = "AR1",
    AR1 = "AR1",
    CAR = "CAR",
    HAR = "HAR"
  )
  if(!x %in% names(aliases)){
    stop("Unknown random-effect covariance structure '", x, "'.", call. = FALSE)
  }

  unname(aliases[[x]])
}

.bt_random_prior_block_names <- function(prior_random){

  .bt_check_prior_random(prior_random)
  names(prior_random$blocks)
}

# The names by which a prior_random() object addresses blocks: the names of
# its random_block() overrides and the 'terms' of its variance allocations
# (block names, or the components of a nested allocation). A single root
# allocation without 'terms' takes every block, and the names of its
# 'inclusion' gates are then block names; its other fields name no block
# ('weights' are positional, and 'component_names' and a 'parent' require
# 'terms'). The shared settings (sd, covariance, cor, monitor, new_levels,
# parameterization) address none.
.bt_random_prior_addressed_names <- function(prior_random){

  if(is.null(prior_random)){
    return(character())
  }
  allocation_names <- lapply(
    .bt_random_allocation_list(prior_random$allocation),
    function(allocation){
      if(is.null(allocation$terms)) names(allocation$inclusion) else unname(allocation$terms)
    }
  )

  unique(as.character(c(names(prior_random$blocks), unlist(allocation_names))))
}

.bt_random_prior_for_block <- function(prior_random, block_name){

  .bt_check_prior_random(prior_random)
  check_char(block_name, "block_name", allow_NA = FALSE)

  block <- list(
    sd         = prior_random$sd,
    covariance = prior_random$covariance,
    monitor    = prior_random$monitor,
    new_levels = prior_random$new_levels,
    parameterization = prior_random$parameterization,
    terms      = NULL,
    contrasts  = NULL,
    sd_source  = NULL
  )
  # A top-level correlation prior is a default: it is resolved against the
  # block's structure and dimension by .bt_random_block_resolve_correlation().
  inherited_cor <- !is.null(block$covariance$cor)

  if(block_name %in% names(prior_random$blocks)){
    override <- prior_random$blocks[[block_name]]
    if(!is.null(override$covariance)){
      .bt_check_random_covariance(override$covariance)
      inherited_cor <- FALSE
    }
    for(field in names(override)){
      if(!is.null(override[[field]])){
        if(identical(field, "covariance")){
          block[[field]] <- override[[field]]
          attr(block[[field]], "inherited_cor") <- NULL
        }else if(identical(field, "contrasts")){
          block[[field]] <- .bt_random_contrasts_normalize(override[[field]])
        }else if(identical(field, "sd_source")){
          block[[field]] <- override[[field]]
          # Keep an explicit NULL entry: after dropping the element, `block$sd`
          # would partially match `sd_source`.
          block["sd"] <- list(NULL)
          if(!is.null(block$covariance)){
            block$covariance$sd <- NULL
          }
        }else{
          block[[field]] <- override[[field]]
        }
      }
    }
    # A block SD supplied through either documented slot replaces the SD
    # inherited through the other slot; only a block supplying both conflicts.
    override_covariance_sd <- if(!is.null(override$covariance)){
      override$covariance$sd
    }else{
      NULL
    }
    if(!is.null(override$sd) && is.null(override_covariance_sd) &&
       !is.null(block$covariance)){
      block$covariance["sd"] <- list(NULL)
    }
    if(is.null(override$sd) && !is.null(override_covariance_sd)){
      block["sd"] <- list(NULL)
    }
  }
  if(inherited_cor && !is.null(block$covariance$cor)){
    attr(block$covariance, "inherited_cor") <- TRUE
  }
  .bt_check_random_covariance(block$covariance)

  class(block) <- c("random_block", "list")
  block
}

.bt_random_block_has_inherited_correlation <- function(block){

  !is.null(block$covariance) && !is.null(block$covariance$cor) &&
    isTRUE(attr(block$covariance, "inherited_cor", exact = TRUE))
}

# Applies an inherited top-level correlation prior only to a block whose
# resolved structure and dimension have a correlation parameter. Blocks
# without one drop the inherited default; a block-explicit correlation prior
# is kept and rejected where it does not apply.
.bt_random_block_resolve_correlation <- function(block, structure, n_columns,
                                                 block_name = NULL){

  if(!inherits(block, "random_block")){
    stop("'block' must be a random_block object.", call. = FALSE)
  }
  check_char(structure, "structure", allow_NA = FALSE)
  check_int(n_columns, "n_columns", lower = 1L, allow_NA = FALSE)
  if(!.bt_random_block_has_inherited_correlation(block)){
    return(block)
  }

  structure <- tolower(.bt_random_covariance_normalize(structure))
  covariance <- block$covariance
  attr(covariance, "inherited_cor") <- NULL
  if(.bt_random_structure_uses_no_correlation(structure) || n_columns == 1L){
    covariance["cor"] <- list(NULL)
  }else{
    label <- "random-effect block"
    if(!is.null(block_name) && nzchar(block_name)){
      label <- paste0("random-effect block '", block_name, "'")
    }
    .bt_validate_random_covariance_for_structure(
      covariance,
      structure = structure,
      label = label
    )
  }
  block$covariance <- covariance

  block
}

.bt_random_block_lkj_prior <- function(block){

  if(is.null(block$covariance)){
    block$covariance <- random_covariance()
  }
  .bt_check_random_covariance(block$covariance)
  cor_prior <- block$covariance$cor
  if(is.null(cor_prior)){
    cor_prior <- prior_lkj(eta = 1)
  }
  if(!inherits(cor_prior, "prior_lkj")){
    stop("Unstructured random effects require 'cor = prior_lkj(...)'.", call. = FALSE)
  }

  cor_prior
}

.bt_random_covariance_explicit_fields <- function(x){

  fields <- attr(x, "explicit_fields")
  if(is.null(fields)){
    fields <- setdiff(names(x)[!vapply(x, is.null, logical(1))], "cor_scale")
    if(!is.null(x$cor) && !inherits(x$cor, "prior_lkj")){
      fields <- c(fields, "cor_scale")
    }
  }

  unique(fields)
}

.bt_random_structure_uses_lkj <- function(structure){

  structure %in% c("us")
}

.bt_random_structure_uses_scalar_rho <- function(structure){

  structure %in% c("cs", "hcs", "ar1", "car", "har")
}

.bt_random_structure_uses_no_correlation <- function(structure){

  structure %in% c("diag", "id")
}

.bt_validate_random_covariance_for_structure <- function(covariance, structure,
                                                         label = "random-effect covariance"){

  .bt_check_random_covariance(covariance)
  check_char(structure, "structure", allow_NA = FALSE)
  structure <- tolower(.bt_random_covariance_normalize(structure))

  if(.bt_random_structure_uses_no_correlation(structure)){
    if(!is.null(covariance$cor)){
      stop(
        label, " supplies a correlation prior, but structure '",
        structure, "' has no correlation parameter.",
        call. = FALSE
      )
    }
  }else if(.bt_random_structure_uses_lkj(structure)){
    if(!is.null(covariance$cor) && !inherits(covariance$cor, "prior_lkj")){
      stop(
        label, " supplies a scalar correlation prior, but structure '",
        structure, "' uses an LKJ correlation prior.",
        call. = FALSE
      )
    }
  }else if(.bt_random_structure_uses_scalar_rho(structure)){
    if(!is.null(covariance$cor) && inherits(covariance$cor, "prior_lkj")){
      stop(
        label, " supplies an LKJ correlation prior, but structure '",
        structure, "' uses a scalar correlation prior.",
        call. = FALSE
      )
    }
  }else{
    stop("Unsupported random-effect covariance structure '", structure, "'.", call. = FALSE)
  }

  invisible(TRUE)
}

.bt_validate_random_block_for_structure <- function(block, structure,
                                                    block_name = NULL){

  if(!inherits(block, "random_block")){
    stop("'block' must be a random_block object.", call. = FALSE)
  }
  label <- "random-effect block"
  if(!is.null(block_name) && nzchar(block_name)){
    label <- paste0("random-effect block '", block_name, "'")
  }

  covariance <- block$covariance
  if(.bt_random_block_has_inherited_correlation(block)){
    # Whether an inherited top-level correlation prior applies depends on the
    # block dimension; .bt_random_block_resolve_correlation() validates it.
    covariance["cor"] <- list(NULL)
  }
  .bt_validate_random_covariance_for_structure(
    covariance,
    structure = structure,
    label = label
  )
  .bt_check_random_block_terms(block$terms)
  .bt_check_random_new_levels(block$new_levels, allow_NULL = TRUE)
  # NULL: inherited from a top-level prior_random() that declares none,
  # which means "noncentered" without a sampler policy
  .bt_check_random_parameterization(block$parameterization, allow_NULL = TRUE)

  invisible(TRUE)
}
