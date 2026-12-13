# Metadata-only semantic parameter catalog and deferred draw extraction.

# (version 3: selections record their formula modifiers, 'modifiers'; a
# selection of version 2 has the declared ones)
.bt_parameter_selection_version <- 3L

.bt_parameter_catalog_quantity_columns <- c(
  "quantity_id", "canonical_name", "provider", "namespace", "role",
  "formula_parameter", "owner_type", "owner_name", "quantity", "scale_role",
  "parent_quantity_id", "arguments",
  "term", "component", "display_label",
  "fitted_scale", "display_scale", "status", "fixed_value", "internal",
  "source_type", "support", "definedness", "label_parts", "extraction_key"
)
.bt_parameter_catalog_alias_columns <- c(
  "alias", "quantity_id", "namespace", "component", "simplified", "label_parts"
)

#' Semantic parameter catalogs and deferred draw extraction
#'
#' @description
#' `parameter_catalog()` returns the semantic quantities and aliases from the
#' fitted object's versioned [parameter_map()]. The catalog contains only
#' metadata: selectable quantities, exact aliases, and serializable extraction
#' keys. Square brackets after a factor term always hold a level label, never a
#' coordinate position. Fixed factor terms, including ordinary factor priors
#' whose levels are labelled `1, ..., K`, expose every level or interaction cell
#' as a quantity named `<parameter>[<level>]`, so `term[level]`,
#' `<parameter>[level]`, and `term` plus `component = "level"` all select the
#' level with that label. Treatment and independent cells and the first ordered
#' coordinate are structurally the fitted coordinate; reference cells are
#' structural zeroes; and the remaining cells are reconstructed from the
#' persisted term-only design matrix. A coordinate that is not a level cell (a
#' mean-difference or orthonormal coefficient, or a later ordered increment) is
#' coefficient `j` of the contrast coding, named `<parameter>{j}` and displayed
#' as `term{j}`. The total of an ordered term ([prior_ordered()]) is the
#' quantity `<parameter>_ordered_total` displayed as `term{total}` (`term{total}:g{1}`
#' for the slice of an ordinary factor; the inclusion indicator of a mixture
#' total is displayed as `term{total} (inclusion)`), and the labels of earlier
#' versions (`term_ordered_total`) remain aliases. Each share of a random
#' allocation of an ordered term is a derived quantity,
#' `<parameter>_ordered_allocation[<level>]` displayed as `term[share: level]`
#' (support \[0, 1\], the Beta marginal of the Dirichlet prior); its earlier
#' labels (`term_ordered_allocation[level]`) are aliases. The total of an
#' R-squared budget ([prior_R2()]) is the quantity of its total coordinate
#' `<parameter>_<name>` displayed as `<name>{total}` (support \[0, 1\], the
#' Beta prior of the model; under `gate_action = "remove"` the realized
#' R-squared of the open units, whose prior law [prior_R2()] describes), and
#' each retained term of a budget that retains
#' two or more terms has a derived share quantity
#' `<parameter>_<name>_allocation[<term>]` displayed as `<name>[share: <term>]`
#' (support \[0, 1\]): its share of the realized total under either
#' `gate_action`, the Dirichlet allocation summed over the term's allocation
#' units relative to the open retained units; the allocation coordinates of a budget are
#' backend coordinates. For a budget with inclusion gates or a spike-and-slab
#' total, the total has an atom at zero (the budget null) and the inclusion
#' event of the budget indicator, displayed `<name>{total} (inclusion)`;
#' every gated term has a realized inclusion quantity `<parameter>_<name>_open[<term>]`
#' displayed as `<term> (inclusion)`, with the Bernoulli prior of its marginal
#' inclusion probability. The earlier selector `<parameter>_<name>_gate[<term>]`
#' remains an alias of that realized event. A share is undefined (`"term_included"`) on
#' the draws where its term is closed, with the prior of the share given that
#' the term is open (under either `gate_action`). The scalar coefficients of a gated term have an atom at
#' zero (the term closed) and are tested on these quantities; the levels and
#' coded coefficients of an exact-law factor have a catalog prior law, including
#' under gating. For the normal and Laplace kernels, a level that combines
#' several coded coefficients has no supported marginal prior law.
#'
#' The quantity `r2(x)` is the realized total times the normalized share of
#' term `x` among open terms. It is zero when closed. In a split budget,
#' `r2(x, fixed)` and `r2(x, random)` give the two parts, `r2(x | g)` the
#' random slope in block `g`, and `r2(1)` and `r2(1 | g)` the random
#' intercepts together or in that block. These are allocated contributions,
#' which need not equal empirical variances when predictors are correlated.
#' A budget allocating an external SD has no R-squared total or contributions.
#' [hypothesis_BF()] accepts these names for regions and interior points,
#' conditioning on term inclusion by default. Use `conditional = FALSE`
#' for the model-averaged distribution, including any atom at zero.
#'
#' R-squared quantities record
#' `owner_type = "r2_budget"`, the declared budget in `owner_name`, and their
#' `quantity` (total, share, explained, term or budget inclusion, inclusion rate, or
#' coefficient). The budget total is the parent of its members. The level names of transformed summaries,
#' `<parameter>[dif: level]`, and the row labels those summaries display,
#' `(formula) term[dif: level]` and `term[dif: level]`, are aliases of the
#' level quantity. JAGS
#' coordinate names such as `mu_g[1]` remain backend columns, used by
#' [JAGS_materialize_draws()], and do not select factor quantities. Ordinary
#' level labels remain unchanged; syntax-sensitive characters (including curly
#' braces) are percent-escaped and ambiguous interaction tokens are quoted so
#' that every component remains hypothesis-safe and injective. These are
#' coefficient-level quantities, distinct from estimated marginal means based
#' on full predictions.
#' Continuous coefficients retain their ordinary, canonical and fitted backend
#' selectors; their backend names are not factor-level labels, so selectors such
#' as `x[mu_x]` and `intercept[mu_intercept]` are unavailable. Parameter-map
#' schema 10 requires refitting older maps rather than retaining their aliases.
#' [parameter_coordinates()] is the linked concrete posterior-coordinate view;
#' the catalog is the semantic view of the same fitted map. Random-effect
#' canonical names follow `(formula) owner: quantity(arguments)`, with `owner: `
#' omitted for a bare or unnamed one-entry random formula, retained for an
#' explicitly named one-entry list, and required when multiple blocks need
#' disambiguation. Parentheses contain parameter or
#' coefficient names, while square brackets inside an argument contain its
#' factor or index level. Examples include `(mu) study: sd(intercept)`,
#' `(mu) study: cor(group[sensitivity],group[specificity])`, and
#' `(mu) var_prop(study)`. A mean-difference or orthonormal factor term of a
#' block is one exchangeable unit (see [prior_random()]) with one SD quantity,
#' `sd(f)`; its correlations are reported by level, `cor(x,f[a])`, together
#' with the multiple correlation `cor_total(x,f)` (support `[0, 1]`), and its
#' coefficient coordinates `f{j}` appear only in raw tables: a selector such
#' as `sd(f{1})` stops with class `BayesTools_selector_unavailable`, naming the
#' unit's quantity. Formula-prefix omission is accepted as an alias.
#' Additional aliases are limited to genuine semantic equivalences, such as a
#' CS/HCS pairwise correlation referring to its shared `cor`.
#' A random coefficient can be selected by its grouping factor, for example
#' \code{sd(1 | g)}, \code{sd(x | g)} or \code{cor(1, x | g)}, where
#' \code{1} denotes the intercept. The block name can replace the group.
#' A group alias shared by several blocks is ambiguous.
#' Random-effect quantities also carry centrally generated simplified aliases.
#' These remove a sole intercept argument and may omit a redundant owner, but
#' are considered by resolvers only when `simplify_names = TRUE`.
#' For a log-intercept formula, `exp(intercept)` is an alias of the fitted
#' coefficient quantity. Selecting that alias does not itself unscale the
#' coefficient. RoBMA's `standardized_coefficients` setting selects the display
#' scale independently of the alias.
#'
#' Identity random-effect summaries reuse their sampled or structural
#' coordinate. Summaries requiring a scale or covariance transformation expose
#' only the transformed quantity; their fitted-scale inputs and all other
#' private implementation coordinates remain dependencies rather than public
#' catalog rows. A public coordinate that a variance allocation reads through
#' `random_sd_source()` (a model parameter such as `tau`) is not a private
#' coordinate of the allocation: it stays its own catalog quantity. Raw
#' estimates tables
#' (`JAGS_estimates_table(random_effects_summary = "raw")`) show these backend
#' coordinates for inspection; their row labels are not catalog aliases.
#' Each random extraction key records whether its source mapping
#' is an identity, one-to-one transform, or composite, together with the source
#' coordinate, prior, and transform when those are defined.
#' Constructing or resolving the catalog never accesses posterior draws.
#'
#' `parameter_catalog_extend()` adds plain-data quantities and aliases owned by
#' another provider; the `"BayesTools"` provider name is reserved for native
#' quantities. `parameter_catalog_resolve()` applies optional namespace
#' and component filters and returns a versioned selection only when the match
#' is unique. Otherwise it stops with an error of class
#' `BayesTools_parameter_not_found` or `BayesTools_parameter_ambiguous` (both
#' also `BayesTools_parameter_resolution_error`; the condition names the
#' matching quantities). A rendered label that is also the label of another
#' quantity (e.g. the transformed label `g[dif: b]` of level `b` and the label of
#' a level named `dif: b`) is ambiguous, while a rendered label never replaces
#' the canonical name of another quantity. A contrast-coefficient
#' selector `term{j}` whose coordinate is a level (the coordinates of treatment
#' and independent contrasts and the first ordered coordinate have no
#' coefficient quantity) stops with class `BayesTools_selector_unavailable`
#' (also `BayesTools_hypothesis_target` and
#' `BayesTools_parameter_resolution_error`), whose message and field `level`
#' name the level in the same form, e.g. `g[10]` for `g{1}` of a treatment
#' factor with levels 5, 10, and 20. A `selection` that is malformed, stale, or
#' does not belong to the catalog it is used with (for example one resolved
#' from another fit) stops with an error of class
#' `BayesTools_parameter_resolution_error`; resolve the parameter again from
#' the fit's catalog.
#'
#' `parameter_catalog(fit, transform_scaled = FALSE)` is the catalog of the
#' fitted scale of the predictors. It has the quantities, identifiers, names,
#' and aliases of the default catalog (`transform_scaled = TRUE`), with the
#' fitted-coordinate `support`, `status`, `fixed_value`, `source_type`, and
#' `extraction_key` of the random-effect SDs, variances, and correlations of
#' blocks with scaled predictors (a bounded SD prior keeps its bounds, an SD
#' that the original scale combines from several fitted coefficients is the
#' fitted coefficient itself, and an SD fixed on the fitted scale is
#' structural). Catalogs and resolved selections record their `predictor_scale`
#' (`"original"` or `"fitted"`), including when both views contain identical
#' rows. Rebuild an older catalog from the fit and resolve its selections
#' again to supply this scale. A selection resolved from
#' either catalog is accepted by `parameter_draws()`, `parameter_prior_density()`,
#' `parameter_transform()`, `parameter_gate_states()`,
#' `random_effects_marginal_update_plan()`, and [parameter_mixed_posterior()],
#' which use the matching scale: a selection of the fitted-scale catalog is
#' extracted from the fit without its predictor scales, a selection of the
#' default catalog from the fit as it is (so blanking the `formula_scale` of the
#' fit is not needed to extract the fitted scale). A selection that belongs to
#' neither catalog stops as described above, and
#' [parameter_mixed_posterior()] stops for a selection of the fitted-scale
#' catalog with `transform_scaled = TRUE` when the fit has scaled predictors.
#' For a fit without scaled predictors either view yields the same draws.
#'
#' `parameter_draws()` is the deferred extraction boundary. The BayesTools fit
#' method reads only the coordinates declared by the selected
#' extraction key; a quantity whose source coordinates were not monitored
#' (catalog status `"unavailable"`) stops with an error of class
#' `BayesTools_refit_monitoring` (also `BayesTools_refit_required`).
#' Downstream packages can provide methods for package-owned
#' derived quantities. For gated total-variance allocations, realized
#' `sd_total` and `var_total` draws include the all-off zero branch.
#' `var_prop(...)` draws are normalized over active components and are `NA` on
#' draws where its parent gate is closed or no local component is active. The
#' normalized allocation weights can remain defined when a separate external
#' scale is zero and all realized component variances are zero. Within a
#' mean-variance SD-component allocation, `var_prop(...)` is the weight on
#' draws with positive realized block variance and `NA` on other draws.
#' Its `var_mult(...)` and `sd_mult(...)` quantities retain their declared
#' multiplier units even at zero scale. Random-effect
#' correlations (`cor(...)` of LKJ blocks; original-scale correlations in a
#' block with scaled columns) are `NA` on draws where the correlation is
#' undefined, i.e. where one of the SDs of its pair is zero; a correlation
#' whose SD draws are not available (a row-indexed or unmonitored external SD
#' source) cannot be masked and keeps its fitted draws.
#' Each catalog quantity declares its `definedness` (`"always"`, or the reason
#' of possibly undefined draws: `"correlation"`, `"multiple_correlation"` for a
#' `cor_total`, or `"allocation_active"` for the variance shares of gated
#' total-variance allocations, or `"positive_block_variance"` for the shares
#' of mean-variance SD-component allocations) and its exact
#' `support` from the prior provenance of its source coordinates (`NULL` when
#' it is not derivable). A quantity with point masses in its prior density
#' (an SD, variance, total, or variance share of an allocation with inclusion
#' gates, or whose scale prior has a point component) lists exactly the
#' locations of those atoms as the `points` of a `"mixed"` support; where the
#' atoms cannot be derived (an external SD source without an accepted scale
#' prior, see `parameter_prior_density()` below; a composite SD outside its
#' allocation component), its hull is declared inexact
#' (`exact = FALSE`). The
#' `mcmc.list` returned by `parameter_draws()`
#' carries these as draw metadata ([posterior_metadata()]): `support`, keyed by
#' canonical name, and `undefined_draws`, a character vector named by the
#' canonical names of the possibly undefined quantities with their reasons.
#' Summaries such as [ensemble_estimates_table()] accept missing draws only for
#' columns carrying this declaration: callers that extract a numeric vector
#' keep it by copying the element with
#' `posterior_metadata(x, "undefined_draws") <- `.
#'
#' `parameter_prior_density()` constructs a deterministic
#' `prior_linear_density` for supported map-defined quantities: fitted
#' coordinates and factor levels (weighted sums of their fitted coordinates
#' with `multiply_by` applied by default, or in the prior's units with
#' `apply_modifiers = FALSE`), one-to-one transformations, Dirichlet allocation marginals, and
#' allocation-derived component SDs. Variance proportions are conditional on
#' an active allocation. They describe the relative gated weights, so their
#' prior law is the same under every accepted scale prior, owned or external,
#' including a point at zero (whose SDs, variances and totals are the point 0).
#' A shared parent inclusion gate cancels from
#' that conditional law, leaving the Dirichlet marginal
#' `Beta(alpha_i, sum(alpha) - alpha_i)`. Independently gated components keep the mixed measure
#' over the realized active set: atoms at 0 and 1, and a Beta mixture over
#' nonempty sets of other active components. It returns
#' `NULL` when the fitted map does
#' not declare a supported deterministic prior composition; for fitted
#' coordinates and factor levels, only when no fitted prior owns their
#' coordinates (an owning prior-list entry that is not a BayesTools prior
#' stops) or when an owning prior has parameters given as `expression()`s
#' (JAGS-only support: the prior has no R-side law, and
#' [parameter_mixed_posterior()] returns the draws and atoms without a prior
#' density). The density records
#' the source prior and transform it was built from, so its heights and region
#' probabilities are evaluated on that prior's structural route (bounded-logit
#' correlations on the refined numerical grid). Its stored grid
#' (`density$x`, `density$y` and `density$mass`) is a display representation
#' normalized to the continuous mass, not a table of heights: read heights with
#' [prior_density_ordinate()]. An allocated SD, total or variance whose terms
#' have at most two independent allocation shares stores the heights of its
#' structural route instead: `density$y * density$mass` is the density at
#' `density$x`, equal to the exact ordinate where that is exact, without a
#' rescaling over the grid. Values at which the density is infinite (e.g. a
#' variance at 0, where the grid starts just above 0) are left out of the
#' grid, as are values whose ordinate is refused without a display estimate;
#' a refused ordinate with a display estimate stores that estimate, as plotted
#' curves draw it. The exception is an allocated SD, total or
#' variance with a term of three or more independent allocation shares: its
#' stored grid is a plotting grid whose heights are lattice cell masses over
#' their cell widths (per unit of the continuous mass), not renormalized over
#' the grid. Its exact continuous ordinate is unavailable:
#' [prior_density_ordinate()] returns `unknown` (not exact) with the plotting
#' grid's approximate height as `log_density`, while its atom probabilities
#' are exact. The grid stays inside the support and reaches the range that
#' leaves at most `tail_prob / 2` of the probability above it (except where
#' more lies within `1e-10` relative of a finite upper end); next to such an
#' end its heights are within about `1e-2` relative, and values whose height
#' is not resolved to that accuracy are left out. Plotted curves of these
#' densities add values spaced geometrically away from a bound of their
#' support at which the displayed density is infinite (e.g. a variance at 0),
#' so that the area under the drawn line next to the bound holds its
#' probability; curves of densities finite at their displayed bounds get no
#' such values.
#' Allocated SDs are the scale
#' prior T times an independent multiplier of the fitted model. T is the
#' `sd` prior of the allocation or, for an external scalar
#' [random_sd_source()], the prior-list entry of its node when `sd` would
#' accept that prior unchanged (one coordinate, nonnegative support, numeric
#' parameters and bounds), read without its `multiply_by` attribute (the
#' allocation scales the node itself); both give the same laws. Without such a
#' prior (a row-shaped source, a node without a prior-list entry, a prior
#' admitting negative values) the allocation-chain laws that need T (component
#' and block SDs and variances, totals and shares of an allocation with
#' inclusion gates, and the `sd_common` of a nested allocation) are
#' unavailable; the total or common SD of a root allocation without gates is
#' the node itself and keeps the law of its prior-list entry, also read
#' without `multiply_by`. The multiplier's
#' Dirichlet weights w span all components of the allocation: a component
#' SD is T sqrt(k w_i) (k the number of components of a mean-variance
#' allocation, 1 otherwise) while the gates of its allocation chain are on and
#' 0 otherwise, and an allocation total (`sd_total`, `var_total`) is
#' T sqrt(sum of w over the active components), 0 without an active
#' component and T with all of them, times the allocation chain of its parents
#' (their gates and Dirichlet shares) for a nested allocation. A level with
#' `gate_action = "redistribute"` instead divides its incoming SD among the
#' active components: a component SD is 0 while its gate is off, the incoming
#' SD when it is the only active component, and the incoming SD times
#' sqrt(V), V ~ Beta(alpha_i, sum of alpha over the other active
#' components), for each nonempty set of them; its total is the incoming SD
#' with an active component and 0 without one. The levels of a nested
#' allocation are independent, and the multiplier of a quantity is the product
#' of its levels' multipliers. Their densities
#' (and those of the variances) are exact: the atoms at zero, and the
#' continuous parts as mixtures over the gate configurations of the scale prior
#' and of the one-dimensional integrals over the Beta share margins (e.g., the
#' total of an ungated allocation that splits the component of a gate-only
#' allocation is the scale prior times the gate). The SD components and totals
#' of nested allocations multiply the scale prior by the shares of their
#' levels; products of two shares (after the exact reduction of
#' Beta(a, b) x Beta(a + b, c) to Beta(a, b + c)) are exact as well, through
#' the density of the logarithm of the product of the two shares. A value
#' within `1e-10` relative of a computed end of the support (zero only at an
#' end at zero) is read as that end: its ordinate is the one-sided limit of
#' the density from inside the support (e.g. the SDs 1 and 2 and the variances
#' 1 and 4 of a `U(1, 2)` scale times the square root of one share). At the
#' image of a bound inside the support, where the density jumps between
#' components or gate states, the ordinate is the common limit where both
#' sides agree within `1e-4` relative and is refused, naming both limits,
#' otherwise. Products of
#' three or more shares are densities without such provenance, returned for
#' plotting only (heights, region probabilities and point hypotheses are
#' unavailable, and their ordinates name the reason); their atoms stay exact.
#' The SD of a gate-only
#' allocation (one term with an inclusion gate) is the scale prior times its
#' gate, and an inclusion indicator (of an allocation gate, or
#' `inclusion(...)` of a component of a spike-and-slab or mixture SD prior) has
#' the Bernoulli prior of its marginal inclusion probability (points at 0 and
#' 1; the prior weight of the component, or the expected inclusion probability
#' of a spike-and-slab prior) and the exact support \{0, 1\}.
#' A pairwise correlation of an unstructured random-effect block with K
#' columns and an LKJ(eta) prior has the exact LKJ marginal: `2 B - 1` with
#' `B ~ Beta(eta - 1 + K/2, eta - 1 + K/2)` \insertCite{lewandowski2009generating}{BayesTools}.
#' This is its prior on the fitted scale, also when the SDs of the block have
#' inclusion gates or point masses (the correlation matrix is a priori
#' independent of them), and on the original scale of scaled predictors when
#' each coefficient of the pair is one rescaled fitted coefficient (e.g. two
#' scaled slopes; the correlation is then the fitted one wherever both SDs are
#' positive). An original-scale correlation that mixes fitted coefficients,
#' such as that of the intercept and a slope of a centred predictor, combines
#' the correlation with the SDs and returns `NULL`. The same rule holds for
#' allocated SDs: on the original scale, an SD that is one fitted SD rescaled
#' by a factor `c` (e.g. the SD of a scaled slope) has the fitted allocation
#' law rescaled by `c` (atoms at `c` times the fitted atoms; its variance by
#' `c^2`), and any other SD of a block with a scaled predictor combines several
#' fitted SDs and returns `NULL`. When `c^2`, or the scale of an allocation
#' share, lies outside the normal double range, the rescaled law is refused with a
#' `BayesTools_formula_measure_unavailable` condition (reason
#' `"numerical_scale_unavailable"`).
#'
#' `parameter_transform()` returns the one-to-one map from the selected source
#' coordinate to its public semantic quantity when that map exists. Composite
#' quantities return `NULL`. The forward, inverse, and Jacobian helpers are the
#' authoritative evaluators for these serializable descriptors, so downstream
#' consumers do not need to reproduce backend correlation, allocation, or
#' formula-scale transformations.
#'
#' @param object fitted object.
#' @param transform_scaled for the catalog of a fitted model, whether the
#'   random-effect quantities of blocks with scaled predictors are those of the
#'   original scale (`TRUE`, the default) or of the fitted scale of the
#'   standardized predictors (`FALSE`), as for [parameter_mixed_posterior()].
#' @param apply_modifiers for the catalog of a fitted model, whether its
#'   quantities have the formula modifiers of their priors (`multiply_by`)
#'   applied (`TRUE`, the default) or are the declared parameters (`FALSE`).
#'   With `TRUE`, `parameter_draws()` of a selection from the catalog returns
#'   a fixed coefficient or factor cell with a multiplier `m` as `m * beta`
#'   (also the total of an ordered prior, the slab value of a spike-and-slab
#'   prior or total, and the monitored components of a mixture), a
#'   random-effect or allocated SD as `|m| * sd` and a
#'   variance as `m^2 * var`, on either predictor scale. In a fit with
#'   modifiers, `TRUE` with `transform_scaled = TRUE` maps the fixed
#'   contributions to the original predictor scale, including centering
#'   shifts in the intercept and lower-order terms. With `FALSE` or no
#'   modifiers, fixed quantities in both catalogs keep their fitted
#'   coordinates. A multiplier that is an
#'   expression is evaluated per draw; a multiplier reads the draws and the
#'   constants of the fit (its scalar data and point priors) on both
#'   predictor scales. On the original scale, an SD that
#'   combines fitted columns with different multipliers is that of the
#'   effective covariance `M diag(m) Sigma diag(m) M'`; an SD or correlation
#'   needs only the multipliers of the columns its rows combine. Correlations
#'   are those
#'   of the signed effective covariance (on the fitted scale the declared
#'   correlation times the signs of the multipliers of the pair; a multiple
#'   correlation `cor_total` stays nonnegative), and are the
#'   declared ones when the multipliers are certified positive from their
#'   declarations or the pair has one multiplier certified nonzero: such a
#'   correlation has no modifier on the fitted scale. On the original scale,
#'   when the columns its two rows combine share one multiplier certified
#'   nonzero (which cancels), it keeps its declared law and reads no
#'   multiplier of its block; otherwise it keeps its
#'   declared law unless a multiplier of the pair is JAGS data (so
#'   [parameter_mixed_posterior()] and `parameter_transform()` serve it as
#'   declared), and its draws are read from the effective covariance of its
#'   two rows, equal to the declared ones to rounding. A correlation with a
#'   multiplier that is not certified nonzero (a monitored node such as
#'   `m <- step(d)`), on a side of its pair or shared by the columns of a
#'   structured block (its `rho` and the pairwise correlations of `cs()` and
#'   `hcs()`), is read with it on both scales: undefined (`NA`) where it is
#'   zero, and not served as declared. An applied original-scale quantity of a block whose
#'   original-scale map is not identified is refused (class
#'   `BayesTools_formula_transform_unavailable`); variance and allocation
#'   shares, R-squared
#'   quantities, indicators and inclusion quantities are unchanged. Identifiers, names and aliases are those of the declared
#'   catalog; the display scale of an applied quantity names its multiplier.
#'   A multiplier that is zero with positive prior probability (certified
#'   from its declaration) and a saved fit whose priors declare a multiplier
#'   that its design does not record are refused (classes
#'   `BayesTools_apply_modifiers_gated` and `BayesTools_apply_modifiers_refit`);
#'   the zero atom of an expression multiplier is not certified.
#'   `parameter_prior_density()` uses the law of the applied quantity.
#'   For a projection of one [prior_R2()] term with a separate continuous
#'   residual-scale prior, the density and interval probabilities integrate
#'   over that prior, retaining the mass at zero of a closed term.
#'   The default prior overlay for an applied budget coefficient spans
#'   the posterior range and its reflection, so even diffuse scales can
#'   be displayed. Supply `xlim` to choose another range.
#'   An unsupported joint law raises `BayesTools_formula_measure_unavailable`.
#'   `parameter_transform()` accepts constant scalar rescalings and refuses
#'   a sampled multiplier (`BayesTools_apply_modifiers_unsupported`).
#'   [parameter_declared_prior()] always
#'   describes the declared parameter.
#' @param catalog a `BayesTools_parameter_catalog` object.
#' @param quantities quantity rows matching the quantity schema.
#' @param aliases alias rows matching the alias schema.
#' @param provider scalar provider name owning every added quantity.
#' @param alias scalar exact canonical name or alias.
#' @param namespace optional exact namespace filter.
#' @param component optional exact component filter.
#' @param simplify_names whether to accept centrally generated simplified
#'   random-effect aliases. Defaults to `FALSE`.
#' @param selection a `BayesTools_parameter_selection` returned by
#'   `parameter_catalog_resolve()`.
#' @param model_samples optional numeric matrix containing the declared fitted
#'   source coordinates. This lets downstream summaries evaluate a selected semantic
#'   quantity on an already materialized posterior sample. Draws that record
#'   applied quantities (draw metadata `apply_modifiers = TRUE`, as every chain
#'   of `parameter_draws()` of an applied selection of a fit with a modifier
#'   does) are refused (class `BayesTools_apply_modifiers_supplied`).
#'   A single \code{coda::mcmc} matrix retains its recorded sampling timing;
#'   plain matrices use the default timing.
#'   Ordered quantities also require the total, Gamma allocation and component
#'   indicator sources listed by [JAGS_ordered_parameter_spec()] in each term's
#'   \code{source_coordinates}; increment-only columns do not establish their
#'   semantic values or structural measure. Include those primitive sources, or
#'   omit \code{model_samples} to read the complete fitted draws. Missing supplied
#'   ordered sources raise \code{BayesTools_ordered_coordinates_unavailable}.
#' @param transform a serializable transform descriptor returned by
#'   `parameter_transform()`.
#' @param n_grid number of grid points used for deterministic induced prior
#'   densities.
#' @param conditional Whether to restrict the prior law to the selected quantity's inclusion event.
#' @param tail_prob probability omitted from each continuous source-prior tail
#'   when constructing a finite numerical grid.
#' @param values numeric values on the source scale for
#'   `parameter_transform_forward()` and `parameter_transform_jacobian()`, or
#'   on the public quantity scale for `parameter_transform_inverse()`.
#' @param ... arguments for methods.
#'
#' @return `parameter_catalog()` and `parameter_catalog_extend()` return a
#' `BayesTools_parameter_catalog`. `parameter_catalog_schema()` returns the
#' allowed `predictor_scale` values and descriptions of the catalog tables.
#' `parameter_catalog_resolve()` returns a
#' `BayesTools_parameter_selection`. `parameter_draws()` returns a
#' `coda::mcmc.list` for BayesTools-owned quantities.
#' `parameter_prior_density()` returns a `prior_linear_density` or `NULL`.
#' `parameter_transform()` returns a serializable transform descriptor or
#' `NULL`; the transform helpers return numeric values.
#'
#' @references
#' \insertAllCited{}
#'
#' @export parameter_catalog
#' @export parameter_catalog_schema
#' @export parameter_catalog_extend
#' @export parameter_catalog_resolve
#' @export parameter_draws
#' @export parameter_prior_density
#' @export parameter_transform
#' @export parameter_transform_forward
#' @export parameter_transform_inverse
#' @export parameter_transform_jacobian
#' @name parameter_catalog
NULL

#' @rdname parameter_catalog
parameter_catalog <- function(object, ...){

  UseMethod("parameter_catalog")
}

#' @rdname parameter_catalog
#' @exportS3Method parameter_catalog BayesTools_fit
parameter_catalog.BayesTools_fit <- function(object, transform_scaled = TRUE,
                                             apply_modifiers = TRUE, ...){

  check_bool(transform_scaled, "transform_scaled", allow_NA = FALSE)
  check_bool(apply_modifiers, "apply_modifiers", allow_NA = FALSE)
  JAGS_validate_fit_contract(object, requires = "parameter_map")
  predictor_scale <- if(transform_scaled) "original" else "fitted"
  map <- if(transform_scaled) parameter_map(object) else .bt_parameter_fitted_map(object)
  if(!.bt_apply_modifiers_resolve(apply_modifiers, "parameter_catalog()", object)){
    return(.bt_parameter_map_catalog(map, predictor_scale = predictor_scale))
  }

  .bt_parameter_map_catalog(
    .bt_parameter_applied_map(object, map, predictor_scale),
    predictor_scale = predictor_scale,
    modifiers = "applied"
  )
}

# A fitted-scale view clears the fit-level scales, and keeps the original
# formula design. Check both declarations when deciding whether scales differ.
.bt_parameter_fit_has_scaled_predictors <- function(fit){

  designs <- attr(fit, "formula_design", exact = TRUE)
  .bt_formula_scale_has_scaled(attr(fit, "formula_scale", exact = TRUE)) ||
    .bt_formula_scale_has_scaled(lapply(designs, `[[`, "formula_scale"))
}

# The parameter map of the fitted scale of the predictors. The catalog of a
# fit with scaled predictors describes the original scale of its random-effect
# SDs, variances, and correlations (support, atoms, gates, extraction, scale of
# the source coordinates); built without the declared scales, the same
# coordinates give the catalog of the fitted coordinates. The quantity
# identifiers do not depend on the scale. The map is built from the stored
# coordinates, kept with the parameter map of the fit, and is the stored map
# itself for a fit whose predictors are not scaled (or whose scales change
# nothing). It keeps the aliases of the stored map.
.bt_parameter_fitted_map <- function(fit){

  map            <- parameter_map(fit)
  prior_list     <- attr(fit, "prior_list", exact = TRUE)
  formula_design <- attr(fit, "formula_design", exact = TRUE)
  if(!.bt_parameter_fit_has_scaled_predictors(fit)){
    return(map)
  }

  parameter_map_cache(
    map      = map,
    provider = "BayesTools.fitted_scale",
    key      = list(version = 3L, apply_modifiers = FALSE, prior_list = prior_list,
                    formula_design = formula_design),
    compute  = function(){
      catalog <- .bt_build_parameter_catalog(
        coordinates    = map$coordinates,
        prior_list     = prior_list,
        formula_design = formula_design,
        formula_scale  = NULL
      )
      provided <- map$relationships$provider != "BayesTools"
      relationships <- rbind(catalog$relationships, map$relationships[provided, , drop = FALSE])
      rownames(relationships) <- NULL
      if(identical(catalog$quantities, map$quantities) && identical(relationships, map$relationships)){
        return(map)
      }
      # The accepted names do not depend on the scale: the aliases of the stored
      # map stay (the compilation without the scales would drop the original-scale
      # labels of a log-intercept, such as 'exp(intercept)'), and those of a
      # quantity that has none are compiled for the fitted scale.
      aliases <- map$aliases[
        map$aliases$quantity_id %in% catalog$quantities$quantity_id, , drop = FALSE
      ]
      added <- catalog$aliases[
        !catalog$aliases$quantity_id %in% aliases$quantity_id, , drop = FALSE
      ]
      aliases <- rbind(aliases, added)
      rownames(aliases) <- NULL

      .bt_parameter_map_new(map$coordinates, catalog$quantities, aliases, relationships)
    }
  )
}

# The fit on the fitted scale of its predictors: without the declared scales
# and with the parameter map of that scale.
.bt_parameter_fitted_fit <- function(fit){

  map <- .bt_parameter_fitted_map(fit)
  attr(fit, "formula_scale") <- list()
  attr(fit, "parameter_map") <- map
  fit
}

# The fit on the fitted scale of its predictors, and the quantity of 'selection'
# (a selection of either catalog of the fit) in the catalog of that fit.
.bt_parameter_fitted_scale <- function(fit, selection){

  # The hypothesis provider supplies declared selections here.
  if(identical(.bt_parameter_selection_modifiers(selection), "applied")) stop("Internal error: an applied selection.", call. = FALSE)
  fitted  <- .bt_parameter_fitted_fit(fit)
  catalog <- .bt_parameter_map_catalog(parameter_map(fitted), predictor_scale = "fitted")
  fit     <- fitted
  rows    <- match(selection$quantity_id, catalog$quantities$quantity_id)
  if(anyNA(rows)){
    stop("The quantity '", selection$quantities$canonical_name[is.na(rows)][1L],
         "' is not available on the fitted scale of the predictors.",
         call. = FALSE)
  }
  selection <- .bt_parameter_selection_new(catalog, catalog$quantities[rows, , drop = FALSE])

  list(fit = fit, selection = selection)
}

# Check membership against the declared view. Even when a quantity's rows
# coincide, extraction of its draws and prior can depend on the predictor scale.
.bt_parameter_selection_scale <- function(fit, selection){

  .bt_validate_parameter_selection(selection, catalog = parameter_catalog(
    fit, transform_scaled = identical(selection$predictor_scale, "original"),
    apply_modifiers = identical(.bt_parameter_selection_modifiers(selection), "applied")
  ))
  selection$predictor_scale
}

# The fit that a selection is extracted from: the fit for a selection of its
# catalog, and the fit on the fitted scale for a selection of the catalog of
# that scale (the draws, prior density, transform and gate states of the
# selection are then those of the fitted-scale quantity).
.bt_parameter_selection_fit <- function(fit, selection){

  if(identical(.bt_parameter_selection_scale(fit, selection), "fitted")){
    return(.bt_parameter_fitted_fit(fit))
  }

  fit
}

#' @rdname parameter_catalog
parameter_catalog_schema <- function(){

  quantities <- data.frame(
    field = .bt_parameter_catalog_quantity_columns,
    type = c(
      rep("character", 11L), "list", rep("character", 6L),
      "numeric", "logical", "character", "list", "character", "list", "list"
    ),
    description = c(
      "Stable provider-namespaced quantity identifier.",
      "Exact canonical semantic name.",
      "Package or subsystem owning extraction.",
      "Exact resolver namespace.",
      "Semantic role.",
      "Owning formula output parameter, or an empty string.",
      "Semantic owner type, such as random_block or variance_allocation, or an empty string.",
      "Stable semantic owner name, or an empty string.",
      "Semantic quantity such as sd, cor, var_prop, var_mult, or sd_mult, or an empty string.",
      "Allocation scale role: total, common, or an empty string.",
      "Owning aggregate quantity identifier for a nested quantity, or an empty string.",
      "Ordered semantic parameter arguments; factor/index levels use square brackets inside each argument.",
      "Formula term or semantic subterm, or an empty string.",
      "Quantity component, or an empty string.",
      "Unambiguous default display label.",
      "Scale of stored dependency coordinates.",
      "Display units of this quantity in its catalog view; the predictor units are given by the catalog's predictor_scale.",
      "One of sampled, structural, derived, or unavailable.",
      "Exact structural value; otherwise NA.",
      "Whether the quantity is private implementation metadata.",
      "Relationship to concrete source coordinates: identity, one_to_one_transform, composite, or none.",
      "Exact support of the quantity from the prior provenance of its source coordinates (a posterior_support_attribute() object; a quantity with point masses lists them as the points of a support of type \"mixed\"), or NULL when it is not derivable.",
      "Draws where the quantity is defined: 'always', or the reason of possibly undefined (NA) draws ('correlation': an SD is zero; 'allocation_active': no allocation component is active; 'positive_block_variance': the block variance is zero; 'term_included': the R-squared term is closed).",
      "Structured label parts from which parameter_labels() renders the selector, table, plot, and warning labels of the quantity (NULL for extension quantities described by their display label only).",
      "Serializable plain-data extraction recipe."
    ),
    stringsAsFactors = FALSE
  )
  aliases <- data.frame(
    field = .bt_parameter_catalog_alias_columns,
    type = c(rep("character", 4L), "logical", "list"),
    description = c(
      "Exact accepted alias.",
      "Quantity identifier targeted by the alias.",
      "Exact resolver namespace.",
      "Optional component filter, or an empty string.",
      "Whether the alias requires 'simplify_names = TRUE'.",
      paste0(
        "Label parts from which parameter_labels(style = \"table\") renders the ",
        "alias (a random-effect alias under a caller 'vocabulary'); NULL for ",
        "extension aliases without them."
      )
    ),
    stringsAsFactors = FALSE
  )
  list(
    schema_version = .bt_parameter_map_version,
    predictor_scale = c("original", "fitted"),
    modifiers = c("declared", "applied"),
    quantities = quantities,
    aliases = aliases,
    relationships = .bt_relationship_schema()
  )
}

#' @rdname parameter_catalog
parameter_catalog_extend <- function(catalog, quantities, aliases,
                                     provider){

  .bt_validate_parameter_catalog(catalog)
  check_char(provider, "provider", check_length = 1L, allow_NA = FALSE)
  if(is.data.frame(aliases) && !"label_parts" %in% names(aliases)){
    # extension aliases without label parts
    aliases$label_parts <- I(rep(list(NULL), nrow(aliases)))
  }
  if(!grepl("^[A-Za-z][A-Za-z0-9.]*$", provider)){
    stop("'provider' must start with a letter and contain only letters, numbers, and dots.",
         call. = FALSE)
  }
  if(identical(provider, "BayesTools")){
    stop("'BayesTools' is reserved for quantities created by BayesTools.",
         call. = FALSE)
  }
  .bt_validate_parameter_catalog_tables(
    quantities,
    aliases,
    known_quantity_ids = c(
      catalog$quantities$quantity_id,
      quantities$quantity_id
    ),
    memo = NULL
  )
  if(nrow(quantities) == 0L && nrow(aliases) == 0L){
    stop("At least one extension quantity or alias must be supplied.",
         call. = FALSE)
  }
  if(any(quantities$provider != provider)){
    stop("Every extension quantity must be owned by 'provider'.", call. = FALSE)
  }
  provider_prefix <- paste0(provider, "::")
  if(any(!startsWith(quantities$quantity_id, provider_prefix))){
    stop("Every extension 'quantity_id' must start with the provider namespace '",
         provider_prefix, "'.", call. = FALSE)
  }
  collisions <- intersect(
    catalog$quantities$quantity_id,
    quantities$quantity_id
  )
  if(length(collisions) > 0L){
    stop(
      "Extension quantity IDs already exist: ",
      paste0("'", collisions, "'", collapse = ", "),
      ".",
      call. = FALSE
    )
  }

  out <- catalog
  out$quantities <- rbind(out$quantities, quantities)
  out$aliases <- rbind(out$aliases, aliases)
  rownames(out$quantities) <- NULL
  rownames(out$aliases) <- NULL
  .bt_validate_parameter_catalog(out)
  out
}

#' @rdname parameter_catalog
parameter_catalog_resolve <- function(catalog, alias, namespace = NULL,
                                      component = NULL,
                                      simplify_names = FALSE){

  .bt_validate_parameter_catalog(catalog)
  check_char(alias, "alias", check_length = 1L, allow_NA = FALSE)
  check_char(namespace, "namespace", check_length = 1L, allow_NULL = TRUE,
             allow_NA = FALSE)
  check_char(component, "component", check_length = 1L, allow_NULL = TRUE,
             allow_NA = FALSE)
  check_bool(simplify_names, "simplify_names", allow_NA = FALSE)

  quantities <- catalog$quantities
  public <- !quantities$internal
  canonical_rows <- public & quantities$canonical_name == alias
  if(!is.null(namespace)){
    canonical_rows <- canonical_rows & quantities$namespace == namespace
  }
  if(!is.null(component)){
    canonical_rows <- canonical_rows & quantities$component == component
  }
  canonical_ids <- quantities$quantity_id[canonical_rows]
  alias_rows <- catalog$aliases$alias == alias &
    (!catalog$aliases$simplified | simplify_names)
  if(!is.null(namespace)){
    alias_rows <- alias_rows & catalog$aliases$namespace == namespace
  }
  if(!is.null(component)){
    alias_rows <- alias_rows & catalog$aliases$component == component
  }
  candidate_ids <- unique(c(
    canonical_ids,
    catalog$aliases$quantity_id[alias_rows]
  ))
  candidates <- quantities[
    quantities$quantity_id %in% candidate_ids & public,
    ,
    drop = FALSE
  ]

  # every refused contrast-coefficient selector contains `{`
  if(nrow(candidates) == 0L && grepl("{", alias, fixed = TRUE)){
    refused <- .bt_parameter_catalog_level_coefficient_selectors(catalog)
    refused <- refused[
      refused$selector == alias &
        (is.null(namespace) | refused$namespace %in% namespace),
      ,
      drop = FALSE
    ]
    if(nrow(refused) > 0L){
      .bt_parameter_catalog_selector_unavailable_stop(refused)
    }
  }
  if(nrow(candidates) == 0L){
    available <- sort(unique(c(
      quantities$canonical_name[public],
      catalog$aliases$alias[
        catalog$aliases$quantity_id %in% quantities$quantity_id[public] &
          (!catalog$aliases$simplified | simplify_names)
      ]
    )))
    .bt_parameter_catalog_stop(
      class = "BayesTools_parameter_not_found",
      message = paste0("No public parameter quantity matches '", alias, "'."),
      alias = alias,
      available = available
    )
  }
  if(nrow(candidates) > 1L){
    candidates <- candidates[order(candidates$quantity_id), , drop = FALSE]
    named <- utils::head(candidates$canonical_name, 5L)
    .bt_parameter_catalog_stop(
      class = "BayesTools_parameter_ambiguous",
      message = paste0(
        "Parameter alias '", alias, "' is ambiguous: it names ",
        paste0("'", named, "'", collapse = ", "),
        if(nrow(candidates) > length(named)){
          paste0(" and ", nrow(candidates) - length(named), " more")
        },
        "; use 'namespace' or 'component' to select one quantity."
      ),
      alias = alias,
      candidates = candidates
    )
  }

  out <- .bt_parameter_selection_new(catalog, candidates)
  .bt_validate_parameter_selection(out)
  out
}

# Build a selection from rows of its originating catalog.
.bt_parameter_selection_new <- function(catalog, quantities){

  out <- list(
    schema_version = .bt_parameter_selection_version,
    parameter_map_version = catalog$schema_version,
    predictor_scale = catalog$predictor_scale,
    modifiers = .bt_parameter_catalog_modifiers(catalog),
    quantity_id = quantities$quantity_id,
    quantities = quantities
  )
  class(out) <- c("BayesTools_parameter_selection", "list")
  out
}

#' @rdname parameter_catalog
parameter_draws <- function(object, selection, ...){

  UseMethod("parameter_draws")
}

#' @rdname parameter_catalog
parameter_prior_density <- function(object, selection, ...){

  UseMethod("parameter_prior_density")
}

#' @rdname parameter_catalog
#' @exportS3Method parameter_draws BayesTools_fit
parameter_draws.BayesTools_fit <- function(object, selection,
                                            model_samples = NULL, ...){

  object <- .bt_parameter_selection_fit(object, selection)
  quantities <- selection$quantities

  .bt_parameter_draws_from_quantities(
    object          = object,
    quantities      = quantities,
    model_samples   = model_samples,
    apply_modifiers = identical(.bt_parameter_selection_modifiers(selection), "applied")
  )
}

# Draws of catalog quantities with the catalog's draw metadata: the exact
# supports of the quantities, keyed by canonical name, the quantities whose
# draws may be undefined (NA) with the reason of their definedness, and
# whether the modifiers are applied ('apply_modifiers': the quantities are
# rows of the applied catalog, whose extraction keys carry the modifier of
# each quantity, .bt_parameter_quantity_modifier()).
.bt_parameter_draws_from_quantities <- function(
    object, quantities, model_samples = NULL, apply_modifiers){

  check_bool(apply_modifiers, "apply_modifiers", allow_NA = FALSE)
  # (supplied draws are read as fitted coordinates; the chains of 'object'
  # are checked by its coda method)
  if(!is.null(model_samples)){
    .bt_apply_modifiers_supplied_check(model_samples)
  }
  if(apply_modifiers){
    for(i in seq_len(nrow(quantities))){
      .bt_apply_modifiers_gated_check(quantities[i, , drop = FALSE])
      .bt_apply_modifiers_undefined_check(quantities[i, , drop = FALSE])
    }
  }
  draws <- .bt_parameter_draws_values(object, quantities, model_samples, apply_modifiers)
  transformed_source <- !is.null(model_samples) &&
    (length(.bt_draws_output_transformations(model_samples))>0L || isTRUE(.bt_meta_get(model_samples,"transform_scaled")))
  for(i in seq_len(nrow(quantities))){
    if(transformed_source){
      .bt_ordered_quantity_plan(object,quantities[i,,drop=FALSE])
      next
    }
    projection <- .bt_ordered_quantity_projection(object,quantities[i,,drop=FALSE],
      if(!is.null(model_samples)) as.matrix(model_samples))
    if(is.null(projection)) next
    flat <- as.matrix(draws)
    if(nrow(flat)!=length(projection$values)) stop("Ordered quantity sources do not align with their draw rows.",call.=FALSE)
    position <- 0L
    for(chain in seq_along(draws)){
      rows <- position + seq_len(nrow(draws[[chain]]))
      if(length(rows)) draws[[chain]][,i] <- projection$values[rows]
      position <- position + length(rows)
    }
  }
  if(apply_modifiers){
    draws <- .bt_apply_modifiers_multiply(object, draws, quantities, model_samples)
  }
  # (applied draws also on every chain, which can be supplied as draws
  # again; the declared chains stay those of the start commit, as do the
  # draws of a fit without a modifier, which are its fitted coordinates)
  marked <- apply_modifiers && .bt_fit_has_modifiers(object)
  if(marked) for(chain in seq_along(draws)){
    draws[[chain]] <- .bt_meta_set(draws[[chain]], "apply_modifiers", TRUE)
  }
  draws <- .bt_meta_set(draws, "apply_modifiers", marked)
  supports <- stats::setNames(quantities$support, quantities$canonical_name)
  supports <- supports[!vapply(supports, is.null, logical(1))]
  if(length(supports) > 0L){
    draws <- .bt_meta_set(draws, "support", unclass(supports))
  }
  undefined <- quantities$definedness != "always"
  if(any(undefined)){
    draws <- .bt_meta_set(draws, "undefined_draws", stats::setNames(
      quantities$definedness[undefined],
      quantities$canonical_name[undefined]
    ))
  }
  draws
}

.bt_parameter_draws_values <- function(object, quantities, model_samples = NULL,
                                       apply_modifiers){

  check_bool(apply_modifiers, "apply_modifiers", allow_NA = FALSE)
  if(any(quantities$provider != "BayesTools")){
    stop(
      "The selection contains quantities owned by another provider; use that provider's 'parameter_draws()' method.",
      call. = FALSE
    )
  }
  unavailable <- quantities$status == "unavailable"
  if(any(unavailable)){
    unavailable_row <- quantities[which(unavailable)[1L], , drop = FALSE]
    if(identical(unavailable_row$definedness, "positive_block_variance")){
      key <- unavailable_row$extraction_key[[1L]]
      term <- .bt_parameter_catalog_find_random_term(object, key)
      allocation <- .bt_parameter_catalog_find_allocation(object, key, term)
      detail <- if(identical(allocation$source$shape, "row") && !isTRUE(allocation$source$positive)){
        paste0("row-shaped SD source '", allocation$source$name,
               "' has no declaration of strict positivity at every row.")
      }else "its fitted SD, simplex or gate coordinates are unavailable."
      .bt_variance_share_unavailable(allocation, detail)
    }
    .bt_stop_refit_required(
      "The parameter quantity '", quantities$canonical_name[unavailable][[1L]],
      "' is unavailable in this fit: its source coordinates are not part of ",
      "the posterior draws. Refit the model with those coordinates monitored.",
      class = "BayesTools_refit_monitoring"
    )
  }

  ordinary <- vapply(
    quantities$extraction_key,
    function(key) identical(key$type, "coordinate"),
    logical(1)
  )
  if(all(ordinary)){
    if(!is.null(model_samples)){
      dependencies <- vapply(
        quantities$extraction_key,
        function(key) key$dependencies[[1L]],
        character(1)
      )
      out <- .bt_parameter_draw_supplied_dependencies(
        model_samples,
        dependencies
      )
      out <- lapply(out, function(chain){
        values <- as.matrix(chain)
        colnames(values) <- quantities$canonical_name
        mcpar <- attr(chain, "mcpar", exact = TRUE)
        coda::mcmc(values, start = mcpar[1L], end = mcpar[2L], thin = mcpar[3L])
      })
      return(coda::mcmc.list(out))
    }
    return(JAGS_materialize_draws(
      object,
      parameters = quantities$canonical_name,
      include_internal = FALSE
    ))
  }
  if(nrow(quantities) != 1L){
    stop("Mixed or multiple derived selections are not supported in one extraction call.",
         call. = FALSE)
  }

  key <- quantities$extraction_key[[1L]]
  # the multipliers an applied random-effect quantity reads, refused by name
  # before the coordinates are validated: those of a quantity evaluated from
  # the effective covariance of its block (their draws, chains in order, are
  # read by .apply_random_sd_unscale(), which leaves the columns of a
  # multiplier the draws lack unavailable; the other multipliers of the
  # block are not required; a correlation whose common multiplier cancels,
  # route "common", reads none), and the block multipliers that the declared
  # evaluation of a supplied quantity without that route reads. Both are
  # passed to the evaluation from their lookup (a constant of the fit, such
  # as a point prior, also when the supplied draws omit its column); a
  # multiplier is matched by its exact coordinate name ('v[2]') or its name.
  modifier_state <- NULL
  effective <- apply_modifiers && isTRUE(key$modifier$route %in% c("effective", "common"))
  # A parent allocation can span several blocks. Its multiplier comes
  # from the allocation source, with no block-specific dependencies.
  if(effective || (apply_modifiers && !is.null(model_samples) &&
                   identical(key$type, "random_summary") && nzchar(key$random_block))){
    random_term <- .bt_parameter_catalog_find_random_term(object, key)
    block_multipliers <- .bt_random_effect_sd_multiplier_parameters(random_term)
    in_block <- key$dependencies %in% block_multipliers |
      .bt_parameter_coordinates_base(key$dependencies) %in% block_multipliers
    needed <- if(effective) key$modifier$nodes else unique(key$dependencies[in_block])
    if(length(needed) > 0L){
      state <- .bt_apply_modifiers_state(object, needed, model_samples)
      found <- c(colnames(state), .bt_parameter_coordinates_base(colnames(state)))
      if(!all(needed %in% found)){
        # (the declared quantity is suggested where it does not read them:
        # not on the declared route, nor for a correlation of the declared
        # law, whose declared route reads every multiplier of its block)
        .bt_apply_modifiers_missing_stop(paste0("quantity '", quantities$canonical_name, "' is"),
                                         setdiff(needed, found),
                                         declared = effective && !isTRUE(key$modifier$declared_law))
      }
      if(effective && any(!is.finite(state))){
        .bt_formula_transform_stop(paste0("The multiplier of the applied quantity '", quantities$canonical_name,
                                          "' is not finite in some draws."), reason = "nonfinite_transform")
      }
      modifier_state <- state
    }
    # (a multiplier that is also a sampled SD coordinate of the block stays a
    # dependency: the covariance of the rows reads it as an SD; one fixed by
    # a point prior is read from its prior, .bt_random_effect_parameter_draws())
    prior_list <- attr(object, "prior_list", exact = TRUE)
    sampled_sd <- key$dependencies %in% random_term$sd_parameter_names & !vapply(
      .bt_parameter_coordinates_base(key$dependencies),
      function(name) .bt_parameter_coordinates_structural_point(prior_list[[name]]), logical(1))
    key$dependencies <- key$dependencies[!in_block | sampled_sd]
  }
  dependencies <- if(identical(quantities$definedness, "positive_block_variance")){
    term <- .bt_parameter_catalog_find_random_term(object, key)
    allocation <- .bt_parameter_catalog_find_allocation(object, key, term)
    .bt_variance_share_dependencies(object, allocation$source, key$dependencies, model_samples)
  }else if(is.null(model_samples)){
    .bt_parameter_draw_dependencies(object, .bt_parameter_draw_present_dependencies(object, key))
  }else{
    if(key$type %in% c("R2_share", "R2_open", "R2_marginal", "R2_full", "R2_part") && is.matrix(model_samples) && is.numeric(model_samples)){
      .bt_R2_require_columns(model_samples, key$dependencies)
    }
    .bt_parameter_draw_supplied_dependencies(
      model_samples,
      .bt_parameter_draw_present_dependencies(object, key, model_samples)
    )
  }
  position <- 0L
  out <- vector("list", length(dependencies))
  for(chain_i in seq_along(dependencies)){
    chain <- dependencies[[chain_i]]
    if(!is.null(modifier_state)){
      rows <- position + seq_len(nrow(chain))
      position <- position + nrow(chain)
      extra <- setdiff(colnames(modifier_state), colnames(chain))
      chain <- cbind(as.matrix(chain), modifier_state[rows, extra, drop = FALSE])
      attr(chain, "mcpar") <- attr(dependencies[[chain_i]], "mcpar", exact = TRUE)
    }
    model_samples <- if(identical(key$type, "factor_level") &&
                        length(key$dependencies) == 0L){
      matrix(
        numeric(),
        nrow = nrow(chain),
        ncol = 0L,
        dimnames = list(NULL, character())
      )
    }else{
      as.matrix(chain)
    }
    values <- if(identical(key$type, "factor_level")){
      .bt_parameter_draw_factor_level(key, model_samples)
    }else if(identical(key$type, "ordered_allocation")){
      .bt_parameter_draw_ordered_allocation(object, key, model_samples)
    }else if(identical(key$type, "R2_share")){
      .bt_parameter_draw_R2_share(object, key, model_samples)
    }else if(identical(key$type, "R2_part")){
      .bt_parameter_draw_R2_part(object, key, model_samples)
    }else if(identical(key$type, "R2_marginal")){
      .bt_parameter_draw_R2_marginal(object, key, model_samples)
    }else if(identical(key$type, "R2_open")){
      .bt_parameter_draw_R2_open(object, key, model_samples)
    }else if(identical(key$type, "R2_full")){
      # the full-model R-squared of a budget without a core: its total
      model_samples[, key$dependencies]
    }else{
      .bt_parameter_draw_random_summary(
        fit = object,
        key = key,
        model_samples = model_samples,
        apply_modifiers = apply_modifiers
      )
    }
    values <- matrix(
      as.numeric(values),
      ncol = 1L,
      dimnames = list(NULL, quantities$canonical_name)
    )
    mcpar <- attr(chain, "mcpar", exact = TRUE)
    out[[chain_i]] <- coda::mcmc(
      values,
      start = mcpar[1L],
      end = mcpar[2L],
      thin = mcpar[3L]
    )
  }
  coda::mcmc.list(out)
}

#' @rdname parameter_catalog
#' @exportS3Method parameter_prior_density BayesTools_fit
parameter_prior_density.BayesTools_fit <- function(
    object, selection, n_grid = .prior_linear_density_default_grid(),
    tail_prob = .prior_linear_density_tail_prob(), ..., conditional = FALSE){

  object <- .bt_parameter_selection_fit(object, selection)
  if(nrow(selection$quantities) != 1L){
    stop("'selection' must contain exactly one parameter quantity.",
         call. = FALSE)
  }
  check_int(n_grid, "n_grid", lower = 16)
  check_real(tail_prob, "tail_prob", lower = 0, upper = 0.5,
             allow_bound = FALSE)

  check_bool(conditional, "conditional", allow_NA = FALSE)
  .bt_parameter_prior_density_quantity(
    object      = object,
    selection   = selection,
    n_grid      = n_grid,
    tail_prob   = tail_prob,
    conditional = conditional
  )
}

# The prior density of the one quantity of a validated selection. With
# 'conditional', the density of a gated random-effect allocation quantity is
# conditional on its inclusion event (parameter_mixed_posterior()): the
# component's gates on for a component SD or variance, its own gate on for a
# variance proportion, and any component active for an allocation total. The
# density of a quantity of the fitted coordinates of one mixture or
# spike-and-slab prior with point components is that of the prior restricted
# to its declared alternative components (.bt_parameter_point_event_components()).
.bt_parameter_prior_density_quantity <- function(object, selection, n_grid,
                                                 tail_prob,
                                                 conditional = FALSE){

  modifier <- selection$quantities$extraction_key[[1L]]$modifier
  if(!is.null(modifier) && !isTRUE(modifier$declared_law)){
    return(.bt_applied_prior_density(object, selection$quantities, n_grid, tail_prob, conditional))
  }
  # the random-effect quantities have the laws of their declared priors: the
  # 'multiply_by' multiplier of an SD prior scales only the random effects
  attr(object, "prior_list") <- .bt_random_effect_prior_list_declared(
    attr(object, "prior_list", exact = TRUE)
  )
  # a prior with expression() parameters has no R-side law (JAGS-only support):
  # NULL, the documented result of a quantity without a prior density
  tryCatch(
    .bt_parameter_prior_density_quantity_law(
      object      = object,
      selection   = selection,
      n_grid      = n_grid,
      tail_prob   = tail_prob,
      conditional = conditional
    ),
    BayesTools_formula_measure_unavailable = function(condition){
      if(!identical(condition$reason, "expression_prior_law_unavailable")){
        stop(condition)
      }
      NULL
    }
  )
}

.bt_parameter_prior_density_quantity_law <- function(object, selection, n_grid,
                                                     tail_prob,
                                                     conditional = FALSE){

  quantity <- selection$quantities[1L, , drop = FALSE]
  if(!identical(quantity$provider, "BayesTools")){
    stop("The selected quantity is owned by another provider.",
         call. = FALSE)
  }
  key <- quantity$extraction_key[[1L]]
  # the full-model R-squared of a budget without a core has the law of its
  # total
  if(identical(key$type, "R2_full")){
    quantity <- .bt_R2_full_alias_total_quantity(quantity)
    selection$quantities <- quantity
    key <- quantity$extraction_key[[1L]]
  }
  if(identical(key$type, "R2_share")){
    return(.bt_parameter_prior_density_R2_share(object, quantity, key, n_grid, tail_prob, conditional))
  }
  if(identical(key$type, "R2_marginal")){
    # a structural zero (a split without fixed-effect terms) is a point at zero
    if(identical(quantity$status, "structural")){
      return(.bt_parameter_prior_density_scalar(prior("point", list(location = quantity$fixed_value)),
                                                n_grid = n_grid, tail_prob = tail_prob))
    }
    .bt_R2_marginal_density_unavailable()
  }
  R2_law <- .bt_R2_quantity_law(object, key, conditional)
  if(!is.null(R2_law)){
    out <- .bt_parameter_prior_density_scalar(.bt_R2_grid_law(R2_law), n_grid = n_grid,
                                              tail_prob = tail_prob)
    if(!is.null(out)){
      attr(out, "parameter_prior_density") <- c(
        list(quantity_id = quantity$quantity_id, source = "fitted_parameter_map"),
        if(isTRUE(conditional)) list(conditional = "inclusion")
      )
    }
    return(out)
  }
  if(identical(key$type, "ordered_allocation") ||
     (identical(key$type, "coordinate") &&
      !is.null(.bt_ordered_total_owner(attr(object, "prior_list", exact = TRUE), key$dependencies)))){
    return(.bt_parameter_prior_density_ordered(
      object, quantity, key, n_grid, tail_prob, conditional
    ))
  }
  # the point plan of a mixture or spike-and-slab prior of the fitted
  # coordinates: conditioning restricts that prior to its declared alternatives
  point_plan <- if(isTRUE(conditional) &&
                   (key$type %in% c("coordinate", "factor_level", "random_summary"))){
    plan <- .bt_parameter_gate_plan(object, quantity)
    if(identical(plan$kind, "point")) plan
  }
  conditioned <- NULL
  if(!is.null(point_plan)){
    .bt_parameter_point_event_check(quantity$canonical_name, point_plan)
    conditioned <- .bt_parameter_point_conditioned_fit(
      object, point_plan, quantity$canonical_name
    )
    if(is.null(conditioned)) return(NULL)
  }
  if(key$type %in% c("coordinate", "factor_level")){
    out <- .bt_parameter_prior_density_coordinates(
      object = if(is.null(conditioned)) object else conditioned,
      quantity = quantity,
      key = key,
      n_grid = n_grid,
      tail_prob = tail_prob
    )
    if(!is.null(out)){
      attr(out, "parameter_prior_density") <- c(
        list(
          quantity_id = quantity$quantity_id,
          source = "fitted_parameter_map"
        ),
        if(!is.null(point_plan)) list(conditional = "inclusion")
      )
    }
    return(out)
  }
  if(!identical(key$type, "random_summary")){
    return(NULL)
  }
  out <- .bt_parameter_prior_density_random_summary(
    object      = if(is.null(conditioned)) object else conditioned,
    quantity    = quantity,
    key         = key,
    n_grid      = n_grid,
    tail_prob   = tail_prob,
    conditional = conditional && is.null(point_plan)
  )
  if(!is.null(out)){
    attr(out, "parameter_prior_density") <- c(
      list(
        quantity_id = quantity$quantity_id,
        source = "fitted_parameter_map"
      ),
      if(isTRUE(conditional)) list(conditional = "inclusion")
    )
  }
  out
}

# The prior density of a random-summary quantity by its evaluator. With
# 'atoms_only', the locations of the point masses of that density instead
# (sorted and unique; NULL without a structural density route and for the
# quantities whose density has no allocation product: the SDs and variances
# scaled by inclusion gates, the totals, and the gated variance shares have
# one). The supports of the catalog declare exactly these points, built from
# the same measure as the density.
.bt_parameter_prior_density_random_summary <- function(
    object, quantity, key, n_grid, tail_prob, conditional = FALSE,
    atoms_only = FALSE){

  component_sd <- key$evaluator %in% c("sd", "sd_variance") &&
    (isTRUE(key$allocation_derived) ||
       .bt_parameter_prior_density_gate_only_sd(object, key))
  allocation_total <- key$evaluator %in% c("allocation_sd", "allocation_var") &&
    identical(key$source_type, "composite")
  if(isTRUE(atoms_only) && !component_sd && !allocation_total &&
     !identical(key$evaluator, "allocation")){
    return(NULL)
  }

  if(component_sd){
    .bt_parameter_prior_density_random_component_sd(
      object = object,
      key = key,
      n_grid = n_grid,
      tail_prob = tail_prob,
      conditional = conditional,
      square = identical(key$evaluator, "sd_variance"),
      atoms_only = atoms_only
    )
  }else if(identical(key$evaluator, "allocation_inclusion")){
    .bt_parameter_prior_density_inclusion(
      object = object,
      key = key,
      n_grid = n_grid,
      tail_prob = tail_prob
    )
  }else if(identical(key$evaluator, "inclusion")){
    .bt_parameter_prior_density_indicator(
      object = object,
      quantity = quantity,
      key = key,
      n_grid = n_grid,
      tail_prob = tail_prob
    )
  }else if(identical(key$evaluator, "allocation")){
    .bt_parameter_prior_density_allocation_quantity(
      object = object,
      quantity = quantity,
      key = key,
      n_grid = n_grid,
      tail_prob = tail_prob,
      conditional = conditional,
      atoms_only = atoms_only
    )
  }else if(allocation_total){
    .bt_parameter_prior_density_allocation_total(
      object = object,
      key = key,
      n_grid = n_grid,
      tail_prob = tail_prob,
      conditional = conditional,
      atoms_only = atoms_only
    )
  }else if(identical(key$evaluator, "correlation")){
    .bt_parameter_prior_density_lkj_correlation(
      object = object,
      key = key,
      n_grid = n_grid,
      tail_prob = tail_prob
    )
  }else{
    .bt_parameter_prior_density_direct_quantity(
      object = object,
      quantity = quantity,
      key = key,
      n_grid = n_grid,
      tail_prob = tail_prob
    )
  }
}

# Prior density of a fitted coordinate or a factor level, the weighted sum
# sum_j w_j beta_j of its fitted coordinates: the prior-density context of
# the priors owning those coordinates (a coefficient's 'multiply_by' scales
# only its linear-predictor contribution, not the coefficient) evaluated at
# the level's weights. Structural quantities are their fixed value. NULL only
# when no fitted prior owns the coordinates; an owner that is not a BayesTools
# prior (or a list of them) stops, and failures to build the prior-density
# context propagate. 'conditional' names the prior (its inclusion event) the
# context conditions on, as as_mixed_posteriors(conditional = ) does.
.bt_parameter_prior_density_coordinates <- function(object, quantity, key,
                                                    n_grid, tail_prob,
                                                    conditional = NULL){

  dependencies <- key$dependencies
  if(length(dependencies) == 0L || identical(quantity$status, "structural")){
    fixed <- quantity$fixed_value
    if(!is.numeric(fixed) || length(fixed) != 1L || !is.finite(fixed)){
      return(NULL)
    }
    return(.bt_parameter_prior_density_scalar(
      prior("point", list(location = fixed)),
      n_grid = n_grid,
      tail_prob = tail_prob
    ))
  }
  weights <- if(identical(key$type, "coordinate")){
    rep(1, length(dependencies))
  }else{
    key$weights
  }

  prior_list <- .marginal_posterior_strip_multiply_by(
    attr(object, "prior_list", exact = TRUE)
  )
  if(!is.list(prior_list) || length(prior_list) == 0L){
    return(NULL)
  }
  owner_columns <- lapply(names(prior_list), function(parameter){
    columns <- .prior_linear_prior_columns(parameter, prior_list[[parameter]])
    if(any(dependencies %in% columns)) columns else NULL
  })
  names(owner_columns) <- names(prior_list)
  owners <- names(owner_columns)[!vapply(owner_columns, is.null, logical(1))]
  columns <- unlist(owner_columns[owners], use.names = FALSE)
  if(length(owners) == 0L || !all(dependencies %in% columns)){
    return(NULL)
  }
  unsupported <- owners[!vapply(
    prior_list[owners], .bt_parameter_prior_density_is_prior, logical(1)
  )]
  if(length(unsupported) > 0L){
    stop(
      "The prior density of '", quantity$canonical_name, "' is unavailable: ",
      "the prior distribution of '", unsupported[1L], "' is not a BayesTools prior.",
      call. = FALSE
    )
  }

  context <- .prior_density_build_context(
    prior_list   = prior_list[owners],
    column_names = columns,
    n_grid       = n_grid,
    tail_prob    = tail_prob,
    conditional  = conditional
  )
  full_weights <- stats::setNames(numeric(length(columns)), columns)
  full_weights[dependencies] <- weights
  .prior_density_from_context(context, full_weights)
}

# Whether a prior-list entry is a BayesTools prior or a model list of them
# (the prior-list entries a prior-density context accepts).
.bt_parameter_prior_density_is_prior <- function(prior){

  if(is.prior(prior)){
    return(TRUE)
  }
  is.list(prior) && !is.object(prior) && length(prior) > 0L &&
    all(vapply(prior, is.prior, logical(1)))
}

.bt_parameter_prior_density_direct_quantity <- function(
    object, quantity, key, n_grid, tail_prob){

  source_prior <- .bt_random_scalar_source_prior(object, key)
  if(is.null(source_prior)){
    return(NULL)
  }
  transform <- .bt_parameter_transform_from_quantity(object, quantity)
  .bt_parameter_prior_density_transformed(
    source_prior,
    transform,
    n_grid = n_grid,
    tail_prob = tail_prob
  )
}

# Prior density of a pairwise correlation of an LKJ(eta) block with K columns.
# Every off-diagonal correlation r of an LKJ(eta) correlation matrix has the
# marginal (r + 1) / 2 ~ Beta(eta - 1 + K / 2, eta - 1 + K / 2)
# (Lewandowski, Kurowicka, and Joe, 2009), as has the correlation of a column
# with a level cell of an exchangeable unit under the LKJ prior restricted to
# an identity unit block (its correlations with the unit's columns have a
# uniform direction); the multiple correlation of a column with a unit of k
# columns has t^2 ~ Beta(k / 2, eta + (K - k - 1) / 2) (the onion construction,
# their Section 3). The first-row correlations are the
# canonical partial correlations of the emitted primitives, whose shape is
# eta + (K - 2) / 2, and the LKJ density is invariant under permutations of
# the columns. The primitives are a priori independent of every SD, gate, and
# allocation node, so the marginal is also the prior of the correlation given
# any SD or gate state, e.g. given the SDs that define it. The quantity has
# this density when it is the fitted-scale correlation, or +-1 times it: on
# the fitted scale and, in a scaled block, when the original-scale
# coefficients of the pair are each one rescaled fitted coefficient (e.g. two
# scaled slopes, whose original-scale correlation is the fitted one wherever
# both SDs are positive). A pair mixing several fitted coefficients (the
# intercept and a slope of a centred predictor) combines the correlation with
# the SDs and returns NULL.
.bt_parameter_prior_density_lkj_correlation <- function(object, key, n_grid,
                                                         tail_prob){

  random_term <- .bt_parameter_catalog_find_random_term(object, key)
  correlation <- random_term$correlation
  K <- random_term$n_columns
  eta <- correlation$eta
  rows <- .bt_random_effect_correlation_rows(random_term)
  if(!is.list(correlation) || !identical(correlation$type, "lkj") ||
     !is.numeric(K) || length(K) != 1L || is.na(K) || K < 2L ||
     !is.numeric(eta) || length(eta) != 1L || !is.finite(eta) || eta <= 0 ||
     !is.numeric(key$index) || length(key$index) != 1L ||
     key$index > length(rows)){
    return(NULL)
  }
  row <- rows[[key$index]]
  pair <- row$columns
  unscale <- .bt_parameter_prior_density_random_unscale_matrix(
    object      = object,
    random_term = random_term,
    parameter   = key$formula_parameter
  )
  if(is.null(unscale)){
    return(NULL)
  }
  sources <- lapply(pair, function(row){
    which(.random_sd_unscale_row_nonzero(unscale[row, ]))
  })
  if(any(lengths(sources) != 1L) || anyDuplicated(unlist(sources))){
    return(NULL)
  }
  # a column that a block with an external SD source cannot represent on the
  # original scale has no original-scale correlation, nor its prior law
  # (.random_sd_unrepresented_check_selection())
  formula_scale <- attr(object, "formula_scale", exact = TRUE)
  if(.bt_random_effect_external_sd_block(random_term) &&
     !.bt_parameter_catalog_random_sd_is_direct(random_term, key$formula_parameter, formula_scale) &&
     any(pair %in% .random_sd_block_unrepresented_columns(
       formula_scale[[key$formula_parameter]], key$formula_parameter, random_term,
       attr(object, "formula_design", exact = TRUE)[[key$formula_parameter]]$source_data))){
    return(NULL)
  }
  # the columns of a unit keep its reported quantities when one factor
  # rescales all of them
  unit_columns <- row$elements[[2L]]$columns
  if(length(unit_columns) > 1L){
    factors <- unscale[cbind(unit_columns, unlist(sources[match(unit_columns, pair)]))]
    if(!isTRUE(all.equal(factors, rep(factors[[1L]], length(factors)), tolerance = 1e-12))){
      return(NULL)
    }
  }

  if(identical(row$type, "total")){
    # the multiple correlation t of a column with a unit of k columns:
    # t^2 ~ Beta(k / 2, eta + (K - k - 1) / 2)
    return(.bt_parameter_prior_density_transformed(
      prior("beta", list(alpha = row$k / 2, beta = eta + (K - row$k - 1) / 2)),
      list(type = "sqrt_scale", scale = 1),
      n_grid = n_grid,
      tail_prob = tail_prob
    ))
  }
  # pairs and the level cells of a unit have the LKJ(eta) marginal of dimension
  # K; the Beta margin is symmetric, so a sign flip keeps it
  shape <- eta - 1 + K / 2
  .bt_parameter_prior_density_transformed(
    prior("beta", list(alpha = shape, beta = shape)),
    list(type = "affine", offset = -1, scale = 2),
    n_grid = n_grid,
    tail_prob = tail_prob
  )
}

# The map from the fitted-scale coefficients of a random-effect block to the
# coefficients its summaries report, rows and columns in block column order:
# the identity on the fitted scale, and the unscale matrix that
# .apply_random_sd_column_unscale() applies to the covariance of a scaled
# block. NULL when a scaled block has no column-wise map (fits without SD-leaf
# metadata, or a linearly dependent block design that has no unique map).
.bt_parameter_prior_density_random_unscale_matrix <- function(object,
                                                               random_term,
                                                               parameter){

  K <- random_term$n_columns
  formula_scale <- attr(object, "formula_scale", exact = TRUE)
  # a block with an external SD source of a fit saved before its
  # correlations were converted
  .bt_random_effect_external_sd_refit_check(random_term, formula_scale[[parameter]], parameter)
  if(.bt_parameter_catalog_random_sd_is_direct(
    random_term   = random_term,
    parameter     = parameter,
    formula_scale = formula_scale
  )){
    return(diag(K))
  }
  sd_names <- .bt_random_effect_unscale_leaf_names(random_term)
  parameter_scale <- formula_scale[[parameter]]
  groups <- .random_sd_column_unscale_groups(
    random_sd_cols = sd_names,
    formula_scale  = parameter_scale,
    prefix         = parameter
  )
  if(is.null(groups) || length(groups) != 1L ||
     length(groups[[1L]]$column_terms) != K){
    return(NULL)
  }

  design <- attr(object, "formula_design", exact = TRUE)[[parameter]]
  tryCatch(.random_sd_unscale_matrix(
    column_terms  = groups[[1L]]$column_terms,
    formula_scale = parameter_scale,
    prefix        = parameter,
    random_term   = random_term,
    source_data   = design$source_data,
    unidentified  = "unavailable"
  ), BayesTools_formula_transform_unavailable = function(condition){
    if(!identical(condition$reason, "original_scale_not_representable")) stop(condition)
    NULL
  })
}

.bt_parameter_prior_density_allocation_quantity <- function(
    object, quantity, key, n_grid, tail_prob, conditional = FALSE,
    atoms_only = FALSE){

  random_term <- if(nzchar(key$random_block)){
    .bt_parameter_catalog_find_random_term(object, key)
  }else{
    NULL
  }
  allocation <- .bt_parameter_catalog_find_allocation(
    object,
    key,
    random_term
  )
  prior_list <- attr(object, "prior_list", exact = TRUE)
  source_prior <- prior_list[[allocation$weight_name]]
  if(identical(quantity$quantity, "var_prop") && identical(allocation$scale, "mean_variance") &&
     identical(allocation$target, "sd_component")){
    # Each SD component is the same block scale times sqrt(K * w_i).
    # The ratio is w_i wherever its denominator is positive. Its density
    # therefore uses the unchanged Dirichlet law only on that population.
    if(isTRUE(atoms_only)) return(numeric())
    return(.bt_component_share_prior_density(allocation, prior_list, quantity$canonical_name,
      key$index, conditional, n_grid, tail_prob))
  }
  transform <- .bt_parameter_transform_from_quantity(object, quantity)
  if(is.null(transform)){
    if(!identical(quantity$quantity, "var_prop") ||
       !identical(allocation$scale, "total_variance")){
      return(NULL)
    }
    return(.bt_parameter_prior_density_gated_var_prop(
      allocation = allocation,
      source_prior = source_prior,
      prior_list = prior_list,
      index = key$index,
      n_grid = n_grid,
      tail_prob = tail_prob,
      conditional = conditional,
      atoms_only = atoms_only
    ))
  }
  if(isTRUE(atoms_only)){
    # a mapped Dirichlet share has a density without atoms
    return(NULL)
  }
  index <- key$index
  if(identical(quantity$quantity, "sd_mult") &&
     index > allocation$n_targets){
    index <- index - allocation$n_targets
  }
  beta_prior <- .bt_parameter_prior_density_simplex_marginal(
    source_prior,
    index
  )
  if(is.null(beta_prior)){
    return(NULL)
  }
  .bt_parameter_prior_density_transformed(
    beta_prior,
    transform,
    n_grid = n_grid,
    tail_prob = tail_prob
  )
}

# The scale prior T of an allocation chain whose root is 'source', the law of
# the node that scales the chain: the prior an owned source declares, or the
# entry of 'prior_list' (the fit's priors) named by an external scalar source
# when it would be accepted unchanged as an owned SD prior
# (.bt_random_sd_prior_accepted()). Either is read without a 'multiply_by'
# attribute: the chain reads the raw node. The model applies no multiplier of
# a prior-list node to the chain (on a formula coefficient it scales only the
# coefficient's linear-predictor term), and an applied multiplier of an owned
# SD prior scales the effective SDs of the blocks (the random effects, their
# prediction and marginal covariance), not T or the SDs derived from it on
# either scale (a design saved without the record applied none).
# The SDs, variances and totals of either chain are T times the same
# multipliers, so they then have the same laws. NULL for anything else (a
# row-shaped source, a node without a prior-list entry, a vector prior or one
# admitting negative values): the laws that need T are unavailable. Every route that
# needs the law of T reads it here; the within-block shares, which need only
# the event labels of the declared prior, read
# .bt_allocation_declared_scale_prior().
.bt_allocation_scale_prior <- function(source, prior_list){

  if(!is.list(source)) return(NULL)
  if(identical(source$kind, "prior")){
    prior <- source$prior
  }else if(identical(source$kind, "external") && identical(source$shape, "scalar") &&
           is.list(prior_list) && .bt_random_sd_prior_accepted(prior_list[[source$name]])){
    prior <- prior_list[[source$name]]
  }else{
    return(NULL)
  }
  if(is.prior(prior)) .bt_prior_without_multiply_by(prior) else prior
}

# The scale prior an allocation chain declares, unchecked: the prior of an
# owned source, else the prior-list entry of an external scalar source node.
# The within-block shares of a mean-variance SD component
# (.bt_component_share_prior_density() and their gate plan) are ratios in
# which T cancels, so they need only its event labels: the null/alternative
# components of a declared mixture with its monitored indicator, which define
# their inclusion event, and the certification of that event's positive prior
# probability. A declared mixture that is no accepted scale prior (a component
# admitting negative values, an expression-valued parameter) keeps those labels
# and is refused where positivity cannot be certified.
.bt_allocation_declared_scale_prior <- function(source, prior_list){

  if(identical(source$kind, "prior")) return(.bt_random_effect_prior_declared(source$prior))
  if(identical(source$shape, "scalar")) prior_list[[source$name]]
}

.bt_component_share_prior_density <- function(allocation, priors, label, index, conditional, n_grid, tail_prob){

  refuse <- function(detail){
    .bt_formula_density_stop(paste0("Prior density for '", label, "' is unavailable: ", detail, "."),
      target = label, reason = "positive_block_variance_prior_unavailable", detail = detail)
  }
  root <- .bt_allocation_declared_scale_prior(allocation$source, priors)
  parent_gates <- unlist(lapply(allocation$parent_factors, `[[`, "inclusion_name"), use.names = FALSE)
  for(gate in parent_gates){
    owner <- Filter(function(p) identical(attr(p, "random_allocation_indicator", exact = TRUE), gate), priors)
    possible <- if(length(owner) == 1L) .bt_component_share_positive_source(owner[[1L]], FALSE) else NA
    if(is.na(possible)) refuse(paste0("the prior opening probability of parent gate '", gate, "' is unknown"))
    if(!possible) refuse(paste0("parent gate '", gate, "' has zero prior probability of opening"))
  }
  group <- if(is.prior.mixture(root)) attr(root, "components", exact = TRUE)
  has_event <- length(group) > 0L && all(group %in% c("null", "alternative")) && any(group == "alternative")
  if(!isTRUE(allocation$source$positive)){
    positive <- .bt_component_share_positive_source(root, conditional && has_event)
    if(is.na(positive)) refuse("a positive block variance independent of the component weights cannot be certified from its declared scale prior")
    if(!positive) refuse("the block has zero prior probability of positive variance in the requested population")
  }else if(conditional && has_event){
    if(!isTRUE(.bt_component_share_positive_source(root, TRUE))){
      refuse("positive prior probability of the scale's inclusion event cannot be certified")
    }
  }
  for(factor in allocation$parent_factors){
    if(!is.null(factor$weight_name)){
      alpha <- priors[[factor$weight_name]]$parameters$alpha
      if(!is.numeric(alpha) || !length(alpha) || any(!is.finite(alpha) | alpha <= 0)){
        refuse("the parent allocation weights do not declare a numeric positive Dirichlet law")
      }
    }
  }
  beta <- .bt_parameter_prior_density_simplex_marginal(priors[[allocation$weight_name]], index)
  if(is.null(beta)) refuse("the within-block allocation does not declare a numeric Dirichlet marginal")
  .bt_parameter_prior_density_scalar(beta, n_grid, tail_prob)
}

# Positivity of the definition event suffices. Its probability cancels
# exactly; avoid multiplying tiny component and gate probabilities together.
.bt_component_share_positive_source <- function(prior, conditional){

  if(!is.prior(prior)) return(NA)
  if(is.prior.mixture(prior)){
    if(is.prior.spike_and_slab(prior)){
      inclusion <- .get_spike_and_slab_inclusion(prior)
      if(.bt_prior_has_expression(inclusion)) return(NA)
      # For a nonnegative spike-and-slab SD, only its included slab can
      # contribute to a positive scale, however small its inclusion odds.
      active <- .bt_component_share_positive_source(inclusion, FALSE)
      if(!isTRUE(active)) return(active)
      return(.bt_component_share_positive_source(.get_spike_and_slab_variable(prior), FALSE))
    }
    weights <- attr(prior, "prior_weights", exact = TRUE)
    if(!is.numeric(weights) || length(weights) != length(prior) || any(!is.finite(weights))) return(NA)
    active <- weights > 0
    if(conditional) active <- active & attr(prior, "components", exact = TRUE) == "alternative"
    possible <- vapply(prior[active], .bt_component_share_positive_source, logical(1), conditional = FALSE)
    if(anyNA(possible)) return(NA)
    return(any(possible))
  }
  if(!is.prior.simple(prior) || is.prior.factor(prior) || .bt_prior_has_expression(prior) ||
     any(vapply(prior$truncation, is.expression, logical(1)))) return(NA)
  if(is.prior.point(prior)) return(prior$parameters$location > 0)
  if(identical(prior$distribution, "bernoulli")) return(ccdf(prior, 0) > 0)
  if(is.prior.discrete(prior) || prior$truncation$lower < 0) return(NA)
  prior$truncation$upper > 0
}

# The most free inclusion gates whose 2^k states an enumeration expands. Above
# it a density stops with a message naming the limit, and an atoms-only route
# that needs the enumeration (the total of a removing allocation) returns NULL
# (not derivable), which .bt_parameter_catalog_random_support() turns into an
# inexact hull when the chain has atoms. The active-set law of a component
# (.bt_parameter_prior_density_active_set_law()) has closed-form atoms and
# enumerates only for its continuous part.
.bt_parameter_prior_density_gated_var_prop_free_gate_limit <- function(){
  20L
}

# Prior inclusion probability of the allocation gate 'indicator_name'.
.bt_parameter_prior_density_gate_probability <- function(prior_list,
                                                         indicator_name){

  gate_priors <- Filter(function(prior){
    identical(attr(prior, "random_allocation_indicator", exact = TRUE),
              indicator_name)
  }, prior_list)
  if(length(gate_priors) != 1L){
    return(NA_real_)
  }
  .bt_parameter_prior_density_inclusion_probability(gate_priors[[1L]])
}

.bt_parameter_prior_density_inclusion_probability <- function(prior_object){

  if(is.null(prior_object) || !is.prior(prior_object) || .is_prior_expression(prior_object)){
    return(NA_real_)
  }
  probability <- mean(prior_object)
  if(!is.numeric(probability) || length(probability) != 1L ||
     !is.finite(probability) || probability < 0 || probability > 1){
    return(NA_real_)
  }
  probability
}

.bt_parameter_prior_density_allocation_parent_gate_probability <- function(
    allocation, prior_list){

  parent_factors <- allocation$parent_factors
  if(!is.list(parent_factors) || length(parent_factors) == 0L){
    return(1)
  }

  probability <- 1
  for(parent in parent_factors){
    if(is.null(parent$inclusion_name) || !nzchar(parent$inclusion_name)){
      next
    }
    gate_priors <- Filter(function(prior){
      identical(attr(prior, "random_allocation_indicator", exact = TRUE),
                parent$inclusion_name)
    }, prior_list)
    if(length(gate_priors) != 1L){
      return(NA_real_)
    }
    parent_probability <- .bt_parameter_prior_density_inclusion_probability(
      gate_priors[[1L]]
    )
    if(!is.finite(parent_probability) || parent_probability <= 0){
      return(parent_probability)
    }
    probability <- probability * parent_probability
  }
  probability
}

.bt_parameter_prior_density_allocation_component_probabilities <- function(
    allocation, K){

  probability <- rep(1, K)
  inclusion <- allocation$inclusion
  if(!is.list(inclusion) || length(inclusion) == 0L){
    return(probability)
  }

  for(record in inclusion){
    index <- record$index
    if(!is.numeric(index) || length(index) != 1L || is.na(index) ||
       index != as.integer(index) || index < 1L || index > K){
      return(NULL)
    }
    component_probability <- .bt_parameter_prior_density_inclusion_probability(
      record$prior
    )
    if(!is.finite(component_probability)){
      return(NULL)
    }
    probability[[as.integer(index)]] <- component_probability
  }
  probability
}

.bt_parameter_prior_density_gated_var_prop <- function(
    allocation, source_prior, prior_list, index, n_grid, tail_prob,
    conditional = FALSE, atoms_only = FALSE){

  # The proportion is a function of the weights and gates alone (its draws
  # never read the scale), so its law is the same under every accepted scale
  # prior, a point at zero included; a source without an accepted scale prior
  # keeps no prior law.
  if(is.null(.bt_allocation_scale_prior(allocation$source, prior_list))){
    return(NULL)
  }
  parent_probability <- .bt_parameter_prior_density_allocation_parent_gate_probability(
    allocation,
    prior_list
  )
  if(!is.numeric(parent_probability) || length(parent_probability) != 1L ||
     !is.finite(parent_probability) || parent_probability <= 0 ||
     parent_probability > 1){
    return(NULL)
  }

  if(!is.prior.simplex(source_prior) ||
     !identical(source_prior$distribution, "dirichlet")){
    return(NULL)
  }
  alpha <- source_prior$parameters$alpha
  if(!is.numeric(alpha) || length(alpha) < 2L ||
     any(!is.finite(alpha)) || any(alpha <= 0) ||
     !is.numeric(index) || length(index) != 1L || is.na(index) ||
     index != as.integer(index) || index < 1L || index > length(alpha)){
    return(NULL)
  }
  index <- as.integer(index)
  K <- length(alpha)
  probability <- .bt_parameter_prior_density_allocation_component_probabilities(
    allocation,
    K
  )
  if(is.null(probability)){
    return(NULL)
  }
  if(isTRUE(conditional)){
    # conditional on the component's own gate: the proportion given that it
    # is active (the atom at 0 of an inactive component drops out)
    probability[[index]] <- 1
  }

  .bt_parameter_prior_density_gated_var_prop_mixture(
    alpha = alpha,
    index = index,
    probability = probability,
    n_grid = n_grid,
    tail_prob = tail_prob,
    atoms_only = atoms_only
  )
}

# The joint law of the gate of component 'index' and the set B of the other
# open components of a node with Dirichlet(alpha) weights and independent
# gates with inclusion probabilities 'probability' (1 for an ungated
# component), before any normalization: 'own_off_others_on' (its gate off and
# another on), 'own_alone' (its gate on and every other off), and for the sets
# B that are not empty, the probabilities 'open_weight' of B without the
# component's own gate (the weights of all other gates on or off), with the
# Beta parameter 'open_beta' = sum_{k in B} alpha_k of its share of the open
# weight. The variance proportion of the component (normalized by the
# probability that a gate is on) and the multiplier of a redistributing
# allocation (unnormalized) are both read from it. The closed-form atom
# probabilities come first: with 'atoms_only' they are returned whatever the
# number of gates, and the sets are not enumerated. The enumeration of the
# sets declines above
# .bt_parameter_prior_density_gated_var_prop_free_gate_limit() free gates with
# a classed prior-density refusal naming 'what'.
.bt_parameter_prior_density_active_set_law <- function(alpha, index, probability,
                                                       what, atoms_only = FALSE){

  p_i <- probability[[index]]
  others <- seq_along(alpha)[-index]
  p_others <- probability[others]
  alpha_others <- alpha[others]

  log_others_off <- sum(log1p(-p_others))
  law <- list(
    p_i               = p_i,
    alpha_i           = alpha[[index]],
    log_others_off    = log_others_off,
    own_off_others_on = (1 - p_i) * -expm1(log_others_off),
    own_alone         = p_i * exp(log_others_off)
  )
  if(isTRUE(atoms_only)){
    return(law)
  }

  always_off <- p_others <= 0
  always_on <- p_others >= 1
  free <- !always_off & !always_on
  fixed_beta <- sum(alpha_others[always_on])
  free_alpha <- alpha_others[free]
  free_p <- p_others[free]
  n_free <- length(free_p)
  limit <- .bt_parameter_prior_density_gated_var_prop_free_gate_limit()
  if(n_free > limit){
    detail <- paste0("it has ", n_free, " free inclusion gates, more than the limit of ", limit,
                     " whose states are enumerated")
    # the released sentence, then the observed number of free gates
    .bt_formula_density_stop(
      paste0("Independently gated ", what, " prior density is unavailable for more than ",
             limit, " free inclusion gates. It has ", n_free, " free inclusion gates."),
      reason = "structural_target_law_unavailable", detail = detail
    )
  }

  mix_weight <- 1
  mix_beta <- fixed_beta
  if(n_free > 0L){
    for(j in seq_len(n_free)){
      mix_weight <- c(mix_weight * (1 - free_p[[j]]), mix_weight * free_p[[j]])
      mix_beta <- c(mix_beta, mix_beta + free_alpha[[j]])
    }
  }
  open <- mix_beta > 0
  law$open_weight <- mix_weight[open]
  law$open_beta <- mix_beta[open]

  law
}

# The Beta parameters 'beta' with the summed probabilities 'weight' of equal
# parameters (exactly equal doubles).
.bt_parameter_prior_density_group_beta <- function(beta, weight){

  if(length(beta) == 0L){
    return(list(beta = numeric(), weight = numeric()))
  }
  key <- sprintf("%a", beta)
  unique_key <- unique(key)
  # one pass over the keys (grouped in order of first appearance)
  groups <- split(weight, factor(key, levels = unique_key))
  list(
    beta   = beta[match(unique_key, key)],
    weight = vapply(groups, sum, numeric(1), USE.NAMES = FALSE)
  )
}

.bt_parameter_prior_density_gated_var_prop_mixture <- function(
    alpha, index, probability, n_grid, tail_prob, atoms_only = FALSE){

  # The probability that at least one gate is on, from the log complements:
  # `1 - prod(1 - p)` loses every digit for probabilities near 1e-16.
  log_all_off <- sum(log1p(-probability))
  p_positive <- -expm1(log_all_off)
  if(!is.finite(p_positive) || p_positive <= 0){
    return(NULL)
  }

  law <- .bt_parameter_prior_density_active_set_law(
    alpha, index, probability,
    what = "variance-proportion",
    atoms_only = atoms_only
  )
  if(is.null(law)){
    return(NULL)
  }
  p_i <- law$p_i
  alpha_i <- law$alpha_i
  p_atom0 <- law$own_off_others_on / p_positive
  p_atom1 <- law$own_alone / p_positive
  if(isTRUE(atoms_only)){
    return(c(if(p_atom0 > 0) 0, if(p_atom1 > 0) 1))
  }

  grouped <- .bt_parameter_prior_density_group_beta(
    beta   = law$open_beta,
    weight = (p_i / p_positive) * law$open_weight
  )
  grouped_beta <- grouped$beta
  grouped_weight <- grouped$weight

  # The measure is one mixture prior (atoms at 0 and 1 and Beta components),
  # so its density carries the deterministic provenance of that prior.
  components <- list()
  if(p_atom0 > 0){
    components[[length(components) + 1L]] <- prior(
      "point", list(location = 0), prior_weights = p_atom0
    )
  }
  if(p_atom1 > 0){
    components[[length(components) + 1L]] <- prior(
      "point", list(location = 1), prior_weights = p_atom1
    )
  }
  for(j in seq_along(grouped_beta)){
    if(grouped_weight[[j]] > 0){
      components[[length(components) + 1L]] <- prior(
        "beta",
        list(alpha = alpha_i, beta = grouped_beta[[j]]),
        prior_weights = grouped_weight[[j]]
      )
    }
  }
  if(length(components) == 0L){
    return(NULL)
  }
  measure <- if(length(components) == 1L){
    components[[1L]]
  }else{
    prior_mixture(
      components,
      is_null = vapply(components, is.prior.point, logical(1))
    )
  }
  .bt_parameter_prior_density_scalar(
    measure,
    n_grid = n_grid,
    tail_prob = tail_prob
  )
}

# The allocation chain of an allocation-derived component SD: its
# allocation, the scalar source prior, the factors (Dirichlet weight, index,
# scale and optional inclusion gate) from the root allocation to the
# component, and the 'scale' that maps the fitted SD to the reported one: 1
# in a block without a scaled column, and in a scaled block the
# 'source_scale' of a key that is a pure rescaling of the fitted SD
# (.bt_parameter_catalog_random_rescaled_composite()) or the
# 'observed_sd_scale' of a key that reads the monitored SD leaf of such a
# rescaling when the allocation source is not monitored. NULL when the
# component SD is not a direct allocation product, or a composite of several
# fitted SDs.
.bt_parameter_prior_density_component_chain <- function(object, key){

  random_term <- .bt_parameter_catalog_find_random_term(object, key)
  scale <- 1
  if(!.bt_parameter_catalog_random_sd_is_direct(
    random_term = random_term,
    parameter = key$formula_parameter,
    formula_scale = attr(object, "formula_scale", exact = TRUE)
  )){
    observed_scale <- key$observed_sd_scale
    if(.bt_parameter_catalog_random_rescaled_composite(key)){
      scale <- key$source_scale
    }else if(is.numeric(observed_scale) && length(observed_scale) == 1L &&
             is.finite(observed_scale) && observed_scale > 0){
      scale <- observed_scale
    }else{
      return(NULL)
    }
  }
  binding <- random_term$sd_binding
  if(is.null(binding) || !isTRUE(binding$true_allocation) ||
     length(binding$allocations) != 1L ||
     !is.numeric(key$index) || length(key$index) != 1L ||
     is.na(key$index)){
    return(NULL)
  }
  allocation <- binding$allocations[[1L]]
  target <- .bt_random_effect_allocation_target_metadata(allocation)
  source_prior <- .bt_allocation_scale_prior(
    allocation$source, attr(object, "prior_list", exact = TRUE)
  )
  if(is.null(source_prior) || !is.prior(source_prior) ||
     .prior_linear_prior_dimension(source_prior) != 1L){
    return(NULL)
  }
  if(identical(target, "sd_component")){
    # the catalog index of an SD is its leaf, the weight index of a component
    # allocation (several columns can share one leaf)
    if(!key$index %in% allocation$leaf_index_by_column){
      return(NULL)
    }
    factors <- allocation$parent_factors
    factors[[length(factors) + 1L]] <- list(
      weight_name = allocation$weight_name,
      index = as.integer(key$index),
      scale = allocation$scale,
      n_targets = allocation$n_targets
    )
  }else if(identical(target, "block")){
    factors <- allocation$factors
  }else{
    return(NULL)
  }

  list(allocation = allocation, source_prior = source_prior, factors = factors,
       scale = scale)
}

# 'value', a quantity that the rescaled law of the chain needs (the square of
# the chain's scale c, or the scale k c^2 of an allocation share), when it is
# in the normal double range. Outside it the rescaled law cannot be
# represented: with 'atoms_only' NULL (the catalog support then places no
# atoms), otherwise a classed refusal that names 'quantity'.
.bt_parameter_prior_density_chain_scale_square <- function(value, chain, key,
                                                           quantity,
                                                           atoms_only = FALSE){

  if(is.finite(value) && value >= .Machine$double.xmin){
    return(value)
  }
  if(isTRUE(atoms_only)){
    return(NULL)
  }
  .bt_parameter_prior_density_scale_unavailable(key, chain$scale, quantity)
}

# The classed refusal of the original-scale prior law of a rescaled random-
# effect SD or variance (c times the fitted SD of a scaled block) whose
# 'quantity' lies outside the normal double range.
.bt_parameter_prior_density_scale_unavailable <- function(key, scale, quantity){

  .bt_formula_density_stop(
    paste0(
      "The prior law of an original-scale random-effect ",
      if(identical(key$evaluator, "sd_variance")) "variance" else "SD",
      " of block '", key$random_block, "' of formula parameter '",
      key$formula_parameter, "' is unavailable: ", quantity, ", with c = ",
      format(scale, digits = 15L), " the factor from the fitted to the ",
      "original-scale SD, lies outside the normal double range. Use the fitted scale ",
      "(transform_scaled = FALSE), or express the predictor in units that bring ",
      "c closer to 1."
    ),
    parameter = key$formula_parameter,
    target    = key$summary_name,
    scale     = scale,
    reason    = "numerical_scale_unavailable"
  )
}

# The prior density of an allocation-derived component SD (or, with 'square',
# its variance): the scale prior T times the multiplier of its allocation
# chain (.prior_allocation_product_density()). The chain's gates are on with
# probability p (the product of their inclusion probabilities; 1 under
# 'conditional', the inclusion event), when the SD is T sqrt(k w_i), w_i ~
# Beta(a_i, a_- - a_i) of the one Dirichlet factor (k = K for mean-variance,
# 1 for total-variance allocations), or T for a chain of gates only; off it
# is 0. A nested allocation, whose chain multiplies two or more Dirichlet
# shares, is the same law with the product of the shares
# (.bt_parameter_prior_density_multiplier_measure(): exact for at most two
# shares after exact reductions, a plotting density beyond). The
# original-scale SD of a scaled block that is a pure rescaling c of the fitted
# SD is c T times the same multiplier: c is folded into the multiplier (the
# point 1 becomes c, a share sqrt(k S) becomes sqrt(c^2 k S), a product
# sqrt(k_1 k_2 S_1 S_2) becomes sqrt(c^2 k_1 k_2 S_1 S_2); 0 stays 0), so the
# atoms, hull, range and route are those of the rescaled product. A plotting
# grid (three or more shares) is instead built on the fitted scale and mapped
# once by c, so it is the fitted grid in the new units. A chain with a
# redistributing level folds c into the product of its levels' laws in the
# same way.
.bt_parameter_prior_density_random_component_sd <- function(
    object, key, n_grid, tail_prob, conditional = FALSE, square = FALSE,
    atoms_only = FALSE){

  chain <- .bt_parameter_prior_density_component_chain(object, key)
  if(is.null(chain)){
    return(NULL)
  }
  scale_square <- .bt_parameter_prior_density_chain_scale_square(
    chain$scale^2, chain, key, quantity = "the square of c",
    atoms_only = atoms_only
  )
  if(is.null(scale_square)){
    return(NULL)
  }
  prior_list <- attr(object, "prior_list", exact = TRUE)
  if(any(vapply(chain$factors, .bt_random_variance_allocation_factor_redistributes, logical(1)))){
    # a redistributing level: the product of the per-level multiplier laws
    law <- .bt_parameter_prior_density_chain_law(
      factors     = chain$factors,
      prior_list  = prior_list,
      conditional = conditional,
      atoms_only  = atoms_only
    )
    if(is.null(law)){
      return(NULL)
    }
    return(.bt_parameter_prior_density_multiplier_measure(
      source_prior = chain$source_prior,
      law          = law,
      n_grid       = n_grid,
      tail_prob    = tail_prob,
      square       = square,
      what         = "an SD component",
      atoms_only   = atoms_only,
      scale        = chain$scale,
      chain        = chain,
      key          = key
    ))
  }
  active_probability <- 1
  for(factor in chain$factors){
    if(!is.null(factor$inclusion_name) &&
       is.character(factor$inclusion_name) &&
       length(factor$inclusion_name) == 1L &&
       !is.na(factor$inclusion_name) && nzchar(factor$inclusion_name)){
      gate_probability <- .bt_parameter_prior_density_gate_probability(
        prior_list,
        factor$inclusion_name
      )
      if(!is.finite(gate_probability)){
        return(NULL)
      }
      active_probability <- active_probability * gate_probability
    }
  }
  # conditional on the inclusion event (every gate of the chain on), the
  # gate atom drops out
  if(isTRUE(conditional)){
    active_probability <- 1
  }
  weighted <- Filter(function(factor) !is.null(factor$weight_name), chain$factors)
  if(length(weighted) > 1L){
    # a nested allocation: the scale prior times the product of the levels'
    # shares (.bt_parameter_prior_density_multiplier_measure())
    shares <- lapply(weighted, .bt_parameter_prior_density_factor_share, prior_list = prior_list)
    if(any(vapply(shares, is.null, logical(1)))){
      return(NULL)
    }
    return(.bt_parameter_prior_density_multiplier_measure(
      source_prior = chain$source_prior,
      law          = list(zero  = 1 - active_probability,
                          terms = list(list(weight = active_probability, shares = shares))),
      n_grid       = n_grid,
      tail_prob    = tail_prob,
      square       = square,
      what         = "an SD component",
      atoms_only   = atoms_only,
      scale        = chain$scale,
      chain        = chain,
      key          = key
    ))
  }

  multipliers <- list(.prior_allocation_point(0, 1 - active_probability))
  if(length(weighted) == 0L){
    multipliers[[2L]] <- .prior_allocation_point(chain$scale, active_probability)
  }else{
    share <- .bt_parameter_prior_density_factor_share(weighted[[1L]], prior_list)
    if(is.null(share)){
      return(NULL)
    }
    share$scale <- .bt_parameter_prior_density_chain_scale_square(
      share$scale * scale_square, chain, key,
      quantity = paste0("the scale k c^2 of its allocation share (k = ",
                        format(share$scale, digits = 15L), ")"),
      atoms_only = atoms_only
    )
    if(is.null(share$scale)){
      return(NULL)
    }
    share$weight <- active_probability
    multipliers[[2L]] <- share
  }
  if(isTRUE(atoms_only)){
    return(.prior_allocation_product_atoms(
      source_prior = chain$source_prior,
      multipliers  = multipliers,
      square       = square
    ))
  }
  .prior_allocation_product_density(
    source_prior = chain$source_prior,
    multipliers  = multipliers,
    n_grid       = n_grid,
    tail_prob    = tail_prob,
    square       = square
  )
}

# Whether an allocation-derived component SD with a redistributing level is
# its scale prior times a multiplier that is only 0 or 1 (each redistributing
# level a certified identity: no other component of it can open), so that the
# SD behaves at zero as its source does rather than as a product of shares.
.bt_parameter_prior_density_component_identity <- function(object, key){

  chain <- .bt_parameter_prior_density_component_chain(object, key)
  if(is.null(chain) ||
     !any(vapply(chain$factors, .bt_random_variance_allocation_factor_redistributes, logical(1)))){
    return(FALSE)
  }
  law <- .bt_parameter_prior_density_chain_law(
    chain$factors, attr(object, "prior_list", exact = TRUE), atoms_only = TRUE
  )
  !is.null(law) && !any(vapply(law$terms, function(term){
    term$weight > 0 && length(term$shares) > 0L
  }, logical(1)))
}

# Whether a composite random-effect SD is scaled by gate-only allocations
# (a single term with an inclusion gate and no weights): the SD is then the
# scale prior times its gates, not an allocation-derived share.
.bt_parameter_prior_density_gate_only_sd <- function(object, key){

  if(!identical(key$type, "random_summary") ||
     !identical(key$source_type, "composite") ||
     !is.character(key$random_block) || !nzchar(key$random_block)){
    return(FALSE)
  }
  random_term <- .bt_parameter_catalog_find_random_term(object, key)
  allocations <- random_term$sd_binding$allocations
  length(allocations) > 0L && all(vapply(allocations, function(allocation){
    isTRUE(allocation$gate_only)
  }, logical(1)))
}

# The prior of an allocation inclusion indicator: Bernoulli with the gate's
# marginal inclusion probability (the mean of its probability prior), points
# at 0 and 1.
.bt_parameter_prior_density_inclusion <- function(object, key, n_grid,
                                                  tail_prob){

  .bt_parameter_prior_density_bernoulli(
    probability = .bt_parameter_prior_density_gate_probability(
      attr(object, "prior_list", exact = TRUE),
      key$source_parameter
    ),
    n_grid      = n_grid,
    tail_prob   = tail_prob
  )
}

# Prior of the inclusion indicator of a component of a spike-and-slab or
# mixture prior of a random-effect SD (the 'inclusion' random summary): the
# Bernoulli on {0, 1} whose probability of 1 is the prior probability of the
# component (the expected prior inclusion probability of a spike-and-slab
# prior, whose inclusion probability may have its own prior).
.bt_parameter_prior_density_indicator <- function(object, quantity, key,
                                                  n_grid, tail_prob){

  prior <- attr(object, "prior_list", exact = TRUE)[[key$source_prior]]
  .bt_parameter_prior_density_bernoulli(
    probability = .bt_prior_component_probability(prior, quantity$component),
    n_grid      = n_grid,
    tail_prob   = tail_prob
  )
}

# The prior probability of the component 'component' (a label of the prior's
# 'components' attribute) of a spike-and-slab or mixture prior; NA when it is
# not defined.
.bt_prior_component_probability <- function(prior, component){

  if(!is.prior(prior) || !(is.prior.spike_and_slab(prior) || is.prior.mixture(prior))){
    return(NA_real_)
  }
  components <- attr(prior, "components", exact = TRUE)
  info <- .bt_fi_info(prior)
  if(!is.null(info) && is.na(info$prob)) return(NA_real_)
  if(is.prior.spike_and_slab(prior)){
    probability <- if(!is.null(info)) info$prob else .bt_parameter_prior_density_inclusion_probability(
      .get_spike_and_slab_inclusion(prior)
    )
    return(switch(
      component,
      "alternative" = probability,
      "null"        = 1 - probability,
      NA_real_
    ))
  }
  weights <- attr(prior, "prior_weights", exact = TRUE)
  if(!is.numeric(weights) || length(weights) != length(components) ||
     any(!is.finite(weights)) || any(weights < 0) || sum(weights) <= 0 ||
     !component %in% components){
    return(NA_real_)
  }
  # Relative to the largest weight: the sum of weights near the double maximum
  # would overflow and erase the prior atoms.
  weights <- weights / max(weights)
  sum(weights[components == component]) / sum(weights)
}

# The Bernoulli prior density of an inclusion indicator with probability
# 'probability' of 1 (points at 0 and 1); NULL when the probability is not
# available.
.bt_parameter_prior_density_bernoulli <- function(probability, n_grid, tail_prob){

  if(!is.numeric(probability) || length(probability) != 1L ||
     !is.finite(probability) || probability < 0 || probability > 1){
    return(NULL)
  }
  components <- list()
  if(probability < 1){
    components[[length(components) + 1L]] <- prior(
      "point", list(location = 0), prior_weights = 1 - probability
    )
  }
  if(probability > 0){
    components[[length(components) + 1L]] <- prior(
      "point", list(location = 1), prior_weights = probability
    )
  }
  measure <- if(length(components) == 1L){
    components[[1L]]
  }else{
    prior_mixture(components, is_null = c(TRUE, FALSE))
  }
  .bt_parameter_prior_density_scalar(measure, n_grid = n_grid, tail_prob = tail_prob)
}

# The mapped share sqrt(k w_i) of one Dirichlet allocation factor: w_i ~
# Beta(a_i, a_- - a_i), k = K for a mean-variance and 1 for a total-variance
# allocation; NULL when the factor's weights or scale are not declared.
.bt_parameter_prior_density_factor_share <- function(factor, prior_list){

  beta_prior <- .bt_parameter_prior_density_simplex_marginal(
    prior_list[[factor$weight_name]],
    factor$index
  )
  if(is.null(beta_prior)){
    return(NULL)
  }
  scale <- if(identical(factor$scale, "mean_variance")){
    factor$n_targets
  }else if(identical(factor$scale, "total_variance")){
    1
  }else{
    return(NULL)
  }
  .prior_allocation_share(
    alpha  = beta_prior$parameters$alpha,
    beta   = beta_prior$parameters$beta,
    scale  = as.numeric(scale),
    weight = 1
  )
}

# The log-lattice law of the continuous part of the scale prior T times a
# product of independent square-root shares sqrt(k_i S_i), S_i ~ Beta(a_i, b_i)
# (each a .prior_allocation_share(); none: T itself). Its logarithm Z is the
# sum of the independent terms log(T) and log(k_i S_i) / 2, so the masses of
# each term in the cells [z - h/2, z + h/2) of one lattice of step h
# (differences of its distribution function; the singular ends of the shares
# and the point components of T are held exactly) are convolved
# (.prior_linear_density_fft_convolve(), padded to a power of two). The cells
# of a term span its omitted / 2 and 1 - omitted / 2 quantiles, each floored at
# .Machine$double.xmin (a 1e-10 quantile of a Beta(0.01, 1) share or a
# Gamma(0.01, 1) scale prior underflows), and its first and last cells hold
# the whole tails beyond them, so the masses sum to the term's probability.
# The continuous part of T is its continuous leaves, and with shares also its
# positive points (times a continuous share). Returns the lattice 'start' (the
# centre of the first cell) and the cell 'mass' (NULL without a continuous
# part).
.bt_parameter_prior_density_share_product_lattice <- function(leaves, shares, h, omitted){

  continuous <- Filter(function(leaf) is.null(leaf$point), leaves)
  positive <- if(length(shares) > 0L) Filter(function(leaf) !is.null(leaf$point) && leaf$point > 0, leaves)
  if(length(continuous) + length(positive) == 0L){
    return(NULL)
  }
  floored_log <- function(values) log(pmax(values, .Machine$double.xmin))
  source_range <- range(c(
    unlist(lapply(continuous, function(leaf){
      floored_log(suppressWarnings(as.numeric(quant(leaf$prior, c(omitted, 1 - omitted)))))
    })),
    log(vapply(positive, `[[`, numeric(1), "point"))
  ))
  share_ranges <- lapply(shares, function(share){
    (log(share$scale) + floored_log(c(stats::qbeta(omitted, share$alpha, share$beta), 1))) / 2
  })
  # the cell masses of a term with the distribution function 'mass(lower, upper)'
  # of its logarithm, on cells centred from its lower end; the outer edges are
  # infinite (the tails go to the end cells)
  cells <- function(range, mass){
    edges <- range[1L] + h * (seq_len(ceiling(diff(range) / h) + 2L) - 1L) - h / 2
    edges[c(1L, length(edges))] <- c(-Inf, Inf)
    list(start = range[1L], mass = pmax(mass(utils::head(edges, -1L), utils::tail(edges, -1L)), 0))
  }
  source <- cells(source_range, function(lower, upper){
    out <- numeric(length(lower))
    for(leaf in continuous){
      out <- out + leaf$weight * as.numeric(.prior_scalar_interval_probability(leaf$prior, exp(lower), exp(upper)))
    }
    for(leaf in positive){
      location <- log(leaf$point)
      out <- out + leaf$weight * (lower <= location & location < upper)
    }
    out
  })
  factors <- c(list(source), Map(function(share, range){
    beta <- prior("beta", list(alpha = share$alpha, beta = share$beta))
    cells(range, function(lower, upper){
      as.numeric(.prior_scalar_interval_probability(beta, exp(2 * lower - log(share$scale)),
                                                    exp(2 * upper - log(share$scale))))
    })
  }, shares, share_ranges))
  mass <- factors[[1L]]$mass
  start <- factors[[1L]]$start
  for(term in factors[-1L]){
    mass <- as.numeric(.prior_linear_density_fft_convolve(mass, term$mass))
    start <- start + term$start
  }
  list(start = start, mass = mass)
}

# The width of the log range of one term of the lattice (see above), which
# sets the common step h.
.bt_parameter_prior_density_share_product_width <- function(leaves, shares, omitted){

  continuous <- Filter(function(leaf) is.null(leaf$point), leaves)
  positive <- if(length(shares) > 0L) Filter(function(leaf) !is.null(leaf$point) && leaf$point > 0, leaves)
  floored_log <- function(values) log(pmax(values, .Machine$double.xmin))
  source_range <- range(c(
    unlist(lapply(continuous, function(leaf){
      floored_log(suppressWarnings(as.numeric(quant(leaf$prior, c(omitted, 1 - omitted)))))
    })),
    log(vapply(positive, `[[`, numeric(1), "point"))
  ))
  diff(source_range) + sum(vapply(shares, function(share){
    -floored_log(stats::qbeta(omitted, share$alpha, share$beta)) / 2
  }, numeric(1)))
}

# The locations of the atoms of the product grid below: the atom at zero with
# probability 'zero', the atoms of the scale prior for a term without shares,
# and for a term with shares only the atom at zero of the scale prior (a share
# is continuous and positive), times the grid's 'scale'. The square of each for
# a variance. NULL when a leaf of the scale prior has no structural density.
.bt_parameter_prior_density_share_product_atoms <- function(source_prior, terms,
                                                            zero, square,
                                                            scale = 1){

  leaves <- .prior_allocation_source_leaves(source_prior)
  if(is.null(leaves)){
    return(NULL)
  }
  points <- unlist(lapply(leaves, `[[`, "point"), use.names = FALSE)
  locations <- if(zero > 0) 0
  for(term in terms){
    if(term$weight <= 0){
      next
    }
    locations <- c(locations, if(length(term$shares) == 0L) points else
      points[points == 0])
  }
  if(scale != 1 && length(locations) > 0L){
    locations <- scale * locations
  }
  if(isTRUE(square)){
    locations <- locations^2
  }

  sort(unique(locations))
}

# The plotting density of the scale prior times a mixture of share products:
# 'terms' are lists with a probability 'weight' and the 'shares' of the term
# (the scale prior alone without shares), and 'zero' is the probability of the
# exact atom at zero. A product of three or more independent square-root
# shares (after exact reductions; .bt_parameter_prior_density_multiplier_measure()
# routes the others) has no structural route, so its log-lattice convolution
# (.bt_parameter_prior_density_share_product_lattice(), one step h = 1/512 for
# all terms, coarser only beyond 2^20 cells) is a plotting density; the
# 'provenance_unavailable' attribute names 'what' as the reason, which
# ordinates report and point hypotheses refuse with. The displayed quantity
# is X = exp(a + b Z) for the SD (a = log of the 'scale', b = 1) and for the
# variance (a doubled, b = 2), built from the lattice directly: a cell of mass
# m at z covers the physical interval [exp(a + b (z - h/2)), exp(a + b (z +
# h/2))], so the density at its centre x is m / (2 x sinh(b h / 2)), the cell
# mass over its physical width, interpolated linearly in z as x f(x) onto the
# display values. These are 'n_grid' equally spaced values (at most 1024, as
# the product grids of combinations) between the tail_prob / 2 and 1 -
# tail_prob / 2 quantiles of the continuous part, the lower one at least
# 1e-3 spacings above 0 (a lower bound away from a singular end, as the
# display grids of allocation products), and 64 log-spaced values below the
# second of them when the lower end lies far below it (a density singular at
# zero is resolved where it rises). Heights are not renormalized: the continuous mass and the
# atoms come from the declared weights (the gate's 'zero', the terms'
# weights, the leaves of T: its points at 0, and its positive points for a
# term without shares). (A product of density grids resolved the shares'
# boundary behavior poorly, with spikes of up to 4.6 times the density next to
# zero for Dirichlet(0.5, 0.5) margins; a Riemann renormalization of the
# lattice density let a singular lower end take most of the mass.) NULL when a
# component of T has no structural density.
.bt_parameter_prior_density_share_product_grid <- function(source_prior, terms,
                                                           zero, n_grid,
                                                           tail_prob, square,
                                                           what,
                                                           atoms_only = FALSE,
                                                           scale = 1){

  positive <- Filter(function(term) term$weight > 0, terms)
  terms <- if(length(positive) > 0L) positive else terms[1L]
  if(isTRUE(atoms_only)){
    return(.bt_parameter_prior_density_share_product_atoms(
      source_prior, terms, zero, square, scale = scale
    ))
  }
  leaves <- .prior_allocation_source_leaves(source_prior)
  if(is.null(leaves)){
    return(NULL)
  }
  omitted <- 1e-10
  # a term without a continuous part (a point scale prior without shares, a
  # redistributing allocation whose peers are all closed) is purely atomic: it
  # has no lattice (nor a width), and its atoms come from the declared weights
  continuous_term <- function(term){
    any(vapply(leaves, function(leaf){
      is.null(leaf$point) || (length(term$shares) > 0L && leaf$point > 0)
    }, logical(1)))
  }
  widths <- vapply(Filter(continuous_term, terms), function(term){
    .bt_parameter_prior_density_share_product_width(leaves, term$shares, omitted)
  }, numeric(1))
  if(!all(is.finite(widths))){
    return(NULL)
  }
  h <- max(1 / 512, max(widths, -Inf) / 2^20)
  lattices <- lapply(terms, function(term){
    .bt_parameter_prior_density_share_product_lattice(leaves, term$shares, h, omitted)
  })
  # the declared masses: the atoms at 0 (the gate and the points 0 of T), the
  # positive points of T in a term without shares, and the continuous rest
  leaf_weight <- function(select) sum(vapply(Filter(select, leaves), `[[`, numeric(1), "weight"))
  atoms <- data.frame(x = 0, p = zero + sum(vapply(terms, `[[`, numeric(1), "weight")) *
                        leaf_weight(function(leaf) !is.null(leaf$point) && leaf$point == 0))
  continuous_mass <- 0
  for(term in terms){
    points <- Filter(function(leaf) !is.null(leaf$point) && leaf$point > 0, leaves)
    if(length(term$shares) == 0L){
      atoms <- rbind(atoms, data.frame(x = scale * vapply(points, `[[`, numeric(1), "point"),
                                       p = term$weight * vapply(points, `[[`, numeric(1), "weight")))
    }
    continuous_mass <- continuous_mass + term$weight *
      (leaf_weight(function(leaf) is.null(leaf$point)) + if(length(term$shares) > 0L) leaf_weight(function(leaf){
        !is.null(leaf$point) && leaf$point > 0
      }) else 0)
  }
  if(isTRUE(square)){
    atoms$x <- atoms$x^2
  }
  # X = exp(a + b Z)
  b <- if(isTRUE(square)) 2 else 1
  a <- b * log(scale)
  density <- NULL
  singular <- FALSE
  unresolved <- 0L
  end <- list(bound = Inf, singular = FALSE)
  present <- !vapply(lattices, is.null, logical(1))
  if(continuous_mass > 0 && any(present)){
    lattices <- lattices[present]
    weights <- vapply(terms[present], `[[`, numeric(1), "weight")
    nodes <- lapply(lattices, function(lattice) lattice$start + h * (seq_along(lattice$mass) - 1L))
    # the display range between the quantiles of the terms' continuous parts
    limits <- range(unlist(Map(function(lattice, z){
      cumulative <- cumsum(lattice$mass) / sum(lattice$mass)
      z[c(which(cumulative >= tail_prob / 2)[1L], which(cumulative >= 1 - tail_prob / 2)[1L])]
    }, lattices, nodes)))
    size <- max(16L, min(n_grid, .prior_linear_density_product_grid()))
    # the values stay inside the support: below its finite upper end (the
    # cells next to it pass it by up to a step), outside the band of
    # .prior_density_end_tolerance() that is read as the end; within 64 steps
    # of the end the range reaches the point above which the deficit law
    # leaves at most tail_prob / 2 of the continuous mass
    # (.bt_parameter_prior_density_share_product_upper_limit())
    end <- .bt_parameter_prior_density_share_product_end(leaves, terms[present], square, scale)
    window <- 128 * h
    if(is.finite(end$bound)){
      upper <- .bt_parameter_prior_density_share_product_upper_limit(
        end$pieces, continuous_mass * tail_prob / 2, window, end$closest
      )
      if(!is.na(upper)){
        limits[2L] <- end$log_end - upper
      }
    }
    limits <- pmax(exp(a + b * limits), .Machine$double.xmin)
    limits[2L] <- min(limits[2L], end$last)
    # a lower end far below the spacing starts 1e-3 spacings above 0, as the
    # display grids of allocation products (.prior_allocation_product_density()),
    # and a density infinite at the upper end reaches at least 1e-3 spacings
    # below it
    limits[1L] <- max(limits[1L], 1e-3 * (limits[2L] - limits[1L]) / (size - 1L))
    if(end$singular){
      limits[2L] <- min(end$last, max(limits[2L], end$bound - 1e-3 * (limits[2L] - limits[1L]) / (size - 1L)))
    }
    x <- seq(limits[1L], limits[2L], length.out = size)
    # a density infinite at zero resolves its rise up to the 64th value with
    # log-spaced values at ratios of at most 1.02, so that the plotted curve,
    # interpolated linearly between the values, is within 1e-4 relative of
    # the density there (a chord of x^(g - 1) over [x, r x] errs by about
    # (r - 1)^2 / 8 |(g - 1) (g - 2)|), and 6e-5 between the equally spaced
    # values beyond (equally spaced values from the second missed it by 1e-3
    # ten spacings from zero)
    singular <- .bt_parameter_prior_density_share_product_singular_zero(leaves, terms[present], square)
    top <- x[if(singular) min(64L, size) else 2L]
    if(top > 4 * x[1L]){
      n_log <- if(singular) max(64L, ceiling(log(top / x[1L]) / log(1.02)) + 1L) else 64L
      x <- sort(unique(c(exp(seq(log(x[1L]), log(top), length.out = n_log)), x)))
    }
    # the same at a finite upper end, in the distance from it, where the
    # density behaves as a power of the distance: the values between the 64th
    # from the end and the last one
    if(is.finite(end$bound)){
      first <- end$bound - x[length(x) - min(63L, size - 1L)]
      last <- end$bound - x[length(x)]
      if(last > 0 && first > 4 * last){
        n_log <- max(64L, ceiling(log(first / last) / log(1.02)) + 1L)
        distances <- exp(seq(log(first), log(last), length.out = n_log))
        x <- sort(unique(c(end$bound - distances[-c(1L, n_log)], x)))
      }
    }
    # x f(x) of each term: the cell mass over its physical width times x,
    # interpolated linearly in z
    height <- numeric(length(x))
    for(i in seq_along(lattices)){
      cell <- lattices[[i]]$mass / (2 * sinh(b * h / 2))
      height <- height + weights[i] * stats::approx(nodes[[i]], cell, xout = (log(x) - a) / b,
                                                    yleft = 0, yright = 0)$y
    }
    # the cells do not resolve a finite upper end, where the last of them
    # straddles it: within 64 steps of the end the heights come from finer
    # lattices of the pieces' deficits
    # (.bt_parameter_prior_density_share_product_end_height()), and values
    # whose height these do not resolve to 1e-2 are left out
    if(is.finite(end$bound)){
      near <- which(end$distance(x) < window / 2)
      if(length(near) > 0L){
        fine <- .bt_parameter_prior_density_share_product_end_height(end$pieces, end$distance(x[near]), window)
        height[near] <- fine$density / b
        dropped <- near[!fine$resolved]
        if(length(dropped) > 0L){
          unresolved <- length(dropped)
          x <- x[-dropped]
          height <- height[-dropped]
        }
      }
    }
    density <- list(x = x, y = height / x / continuous_mass, mass = continuous_mass)
  }
  dist <- list(
    density = density,
    points  = .prior_linear_density_aggregate_points(atoms),
    n_grid  = n_grid
  )
  class(dist) <- c("prior_linear_density", "prior_density")
  attr(dist, "provenance_unavailable") <- paste0(
    "The prior density of ", what, " of a nested variance allocation ",
    "(the scale prior times three or more independent allocation shares) has no ",
    "structural route; its numerical product grid is used only for plotting",
    " (display heights within about 1e-2 relative)",
    if(unresolved > 0L) paste0(
      "; ", unresolved, " values next to the upper end of the support, where the lattice ",
      "does not resolve the density to 1e-2, are left out"
    ),
    "."
  )
  if(singular || end$singular){
    attr(dist, "singular_bounds") <- list(lower = if(singular) 0 else numeric(),
                                          upper = if(end$singular) end$bound else numeric())
  }
  dist
}

# The pieces of the lattice law of 'terms': for each term with positive
# weight and each leaf of the scale prior T that makes it continuous (a
# continuous leaf, or a positive point times shares), its probability
# 'weight' (of the term and the leaf), its upper end 'top' on the scale of
# the lattice (the leaf's upper end u, a positive point or the end of a
# continuous leaf, .bt_parameter_prior_density_upper_end(), times the ends
# sqrt(k_i) of the shares; Inf where u is) and the 'factors' of its deficit
# below the end. The logarithm of a piece is log(top) minus the sum of the
# independent deficits of its factors, -log(S_i) / 2 for a share
# S_i ~ Beta(a_i, b_i) and log(u) - log(T) for a continuous leaf (none for a
# point); a factor is the probability mass(lower, upper) of its deficit in
# [lower, upper), and has the density ~ v^(g - 1) at 0 (g = b_i for a share,
# the exponent of the leaf at u). 'exponent' is G, the sum of g, the exponent
# of the deficit sum's density ~ v^(G - 1) (NA when unknown).
.bt_parameter_prior_density_share_product_pieces <- function(leaves, terms){

  share_factor <- function(share){
    force(share)
    # 1 - S ~ Beta(b, a), and -log(S) / 2 < v when 1 - S < -expm1(-2 v)
    function(lower, upper){
      stats::pbeta(-expm1(-2 * upper), share$beta, share$alpha) -
        stats::pbeta(-expm1(-2 * lower), share$beta, share$alpha)
    }
  }
  leaf_factor <- function(prior, end){
    force(prior)
    force(end)
    function(lower, upper){
      as.numeric(.prior_scalar_interval_probability(prior, end * exp(-upper), end * exp(-lower)))
    }
  }
  pieces <- list()
  for(term in terms){
    if(term$weight <= 0){
      next
    }
    shares <- term$shares
    share_top <- prod(sqrt(vapply(shares, `[[`, numeric(1), "scale")))
    share_exponent <- sum(vapply(shares, `[[`, numeric(1), "beta"))
    share_factors <- lapply(shares, share_factor)
    for(leaf in leaves){
      if(leaf$weight <= 0 || (!is.null(leaf$point) && (leaf$point <= 0 || length(shares) == 0L))){
        next
      }
      piece <- if(!is.null(leaf$point)){
        list(top = leaf$point * share_top, exponent = share_exponent, factors = share_factors)
      }else{
        upper <- .bt_parameter_prior_density_upper_end(leaf$prior)
        list(top = upper$bound * share_top, exponent = upper$exponent + share_exponent,
             factors = c(list(leaf_factor(leaf$prior, upper$bound)), share_factors))
      }
      piece$weight <- term$weight * leaf$weight
      pieces <- c(pieces, list(piece))
    }
  }
  pieces
}

# The upper end of the support of the lattice 'terms' on the displayed scale
# ('bound': the SD times 'scale', or its square; 'log_end' its logarithm on
# the scale of the lattice), the last display value 'last' inside it and
# outside the band of .prior_density_end_tolerance() that is read as the end
# ('closest' its distance on the scale of the lattice), the 'distance' of
# values below it on the scale of the lattice (negative above it), and
# whether the density is infinite there ('singular'). The support ends at the
# largest end of its pieces (.bt_parameter_prior_density_share_product_pieces();
# Inf when one is unbounded), and the density is infinite there where a piece
# that ends there has G < 1: its deficit sum has the density ~ v^(G - 1), the
# exponents of independent nonnegative deficits adding, and the maps to the
# SD and the variance are regular at a positive end (three Beta(2, 0.2)
# shares of a point scale 1: (1 - x)^(-0.4)). A piece whose exponent is
# unknown declares nothing. Each piece's 'offset' is the distance of its end
# below the largest one on the scale of the lattice.
.bt_parameter_prior_density_share_product_end <- function(leaves, terms, square, scale){

  pieces <- .bt_parameter_prior_density_share_product_pieces(leaves, terms)
  tops <- vapply(pieces, `[[`, numeric(1), "top")
  if(length(tops) == 0L || anyNA(tops) || any(tops == Inf)){
    return(list(bound = Inf, log_end = Inf, last = Inf, singular = FALSE))
  }
  b <- if(isTRUE(square)) 2 else 1
  top <- max(tops)
  bound <- (scale * top)^b
  at_end <- .prior_density_at_end(top, tops)
  exponents <- vapply(pieces, `[[`, numeric(1), "exponent")
  for(i in seq_along(pieces)){
    pieces[[i]]$offset <- if(at_end[i]) 0 else log(top) - log(tops[i])
  }
  closest <- 2 * .prior_density_end_tolerance()
  list(
    bound    = bound,
    log_end  = log(top),
    last     = bound * (1 - closest),
    closest  = -log1p(-closest) / b,
    distance = function(x) -log1p((x - bound) / bound) / b,
    singular = any(at_end & !is.na(exponents) & exponents < 1),
    pieces   = pieces
  )
}

# The distance below the largest end of the support (on the scale of the
# lattice) above which the law of the 'pieces' has at most the probability
# 'tail' (in the units of the pieces' weights), between 'closest' and
# 'window': the root of the upper bound of the probability within a distance
# d of the end, the sum over the pieces of their weight times the product of
# their factors' probabilities below d less the piece's offset (a sum of
# independent nonnegative deficits is below d only when each of them is),
# so that at most 'tail' lies above the returned distance. NA where the bound
# at 'window' is within the tail (the quantiles of the lattice place the
# range), and 'closest' where the tail lies closer to the end (three
# Beta(2, 0.01) shares leave about half of their mass within 1e-10 relative
# of the end).
.bt_parameter_prior_density_share_product_upper_limit <- function(pieces, tail, window, closest){

  above <- function(log_distance){
    sum(vapply(pieces, function(piece){
      reach <- exp(log_distance) - piece$offset
      if(reach <= 0){
        return(0)
      }
      piece$weight * prod(vapply(piece$factors, function(factor) factor(0, reach), numeric(1)))
    }, numeric(1))) - tail
  }
  if(above(log(window)) <= 0){
    return(NA_real_)
  }
  if(above(log(closest)) >= 0){
    return(closest)
  }
  exp(stats::uniroot(above, log(c(closest, window)), tol = 1e-3)$root)
}

# The density f_Z of the logarithm Z of the lattice law (on the scale of the
# lattice, x f(x) times the map's power b) at the distances 'distance' below
# the largest end, within half the 'window': the sum over the pieces that end
# above a value of their weight times the density of their deficit sum at the
# distance of the value below their own end
# (.bt_parameter_prior_density_share_product_deficit_density()), with
# 'resolved' FALSE where a piece's density is not resolved to 1e-2.
.bt_parameter_prior_density_share_product_end_height <- function(pieces, distance, window){

  density <- numeric(length(distance))
  resolved <- rep(TRUE, length(distance))
  for(piece in pieces){
    deficit <- distance - piece$offset
    above <- deficit > 0
    if(any(above)){
      part <- .bt_parameter_prior_density_share_product_deficit_density(piece$factors, deficit[above], window)
      density[above] <- density[above] + piece$weight * part$density
      resolved[above] <- resolved[above] & part$resolved
    }
  }
  list(density = density, resolved = resolved)
}

# The masses of the sum of independent nonnegative deficits ('factors', the
# probabilities mass(lower, upper) of each in [lower, upper)) in 'cells'
# cells of [0, window): the convolution of the factors' cell masses (the
# cell J of the sum holds the sums of cells j_1 + ... + j_n = J, whose values
# lie in [J, J + n) cells).
.bt_parameter_prior_density_share_product_deficit_masses <- function(factors, window, cells){

  edges <- (window / cells) * (0:cells)
  mass <- 1
  for(factor in factors){
    cell_mass <- pmax(factor(edges[-(cells + 1L)], edges[-1L]), 0)
    mass <- .prior_linear_density_fft_convolve(mass, cell_mass)[seq_len(cells)]
  }
  mass
}

# The density of the sum of independent nonnegative deficits ('factors') at
# the values 'v' in (0, window / 2), with 'resolved' whether it is resolved
# to 1e-2. A sum below w needs every deficit below w, so the masses of the
# factors in cells of [0, w), convolved, give the masses of the sum in the
# cells of [0, w) up to the discretization
# (.bt_parameter_prior_density_share_product_deficit_masses()); each
# factor's mass lies about half a cell above the cell's lower edge, so the
# cell J of the sum of n factors is centred at (J + n / 2) times the cell
# width. A value is read from the windows w = window / 16^l (l = 0, 1, ...)
# at least 32 times its distance, 128 cells and more from the end of 4096
# cells, so the density's rise ~ v^(G - 1) next to the end is resolved at
# every plotted value; the reading from 8192 cells is the value, and it is
# resolved where the two readings differ by at most 1e-2 of it (the error of
# the discretization falls with the cell width). The windows stop after the 8
# levels that the resolution of the display needs: they read every value from
# 16^-7 / 32 of the window, which (128 lattice steps of at least 1/512) reaches
# the closest display value, 2e-10 of the end; a value closer to an end (of a
# piece below the largest one) stays unresolved.
.bt_parameter_prior_density_share_product_deficit_density <- function(factors, v, window){

  out <- numeric(length(v))
  resolved <- rep(TRUE, length(v))
  open <- which(v > 0)
  level <- window
  read <- function(cells, values){
    width <- level / cells
    mass <- .bt_parameter_prior_density_share_product_deficit_masses(factors, level, cells)
    centres <- width * (seq_len(cells) - 1 + length(factors) / 2)
    stats::approx(centres, pmax(mass, 0) / width, xout = values, rule = 2)$y
  }
  for(depth in seq_len(8L)){
    if(length(open) == 0L){
      break
    }
    use <- open[v[open] >= level / 32]
    if(length(use) > 0L){
      coarse <- read(4096L, v[use])
      out[use] <- read(8192L, v[use])
      resolved[use] <- is.finite(out[use]) & abs(coarse - out[use]) <= 1e-2 * out[use]
      open <- setdiff(open, use)
    }
    level <- level / 16
  }
  resolved[open] <- FALSE
  list(density = out, resolved = resolved)
}

# The upper end of the support of a simple continuous scale prior (its upper
# truncation, or the end 1 of a beta and the upper parameter of a uniform
# family) and the exponent g of its density there, f(t) ~ c (u - t)^(g - 1):
# the second beta parameter at the end 1, and 1 at a truncation inside the
# family's support or the end of a uniform, where the density is positive and
# finite; NA otherwise. An unbounded prior ends at Inf.
.bt_parameter_prior_density_upper_end <- function(prior){

  upper <- prior$truncation$upper
  if(!is.numeric(upper) || length(upper) != 1L || is.na(upper)){
    return(list(bound = NA_real_, exponent = NA_real_))
  }
  natural <- switch(
    prior$distribution,
    "beta"    = 1,
    "uniform" = prior$parameters[["b"]],
    Inf
  )
  if(!is.numeric(natural) || length(natural) != 1L || is.na(natural)){
    return(list(bound = NA_real_, exponent = NA_real_))
  }
  bound <- min(upper, natural)
  exponent <- if(!is.finite(bound)) NA_real_ else if(upper < natural) 1 else switch(
    prior$distribution,
    "beta"    = prior$parameters[["beta"]],
    "uniform" = 1,
    NA_real_
  )
  list(bound = bound, exponent = exponent)
}

# Whether the plotting density of the lattice 'terms' is infinite at zero.
# The SD X = T sqrt(prod S_i) of a term behaves at zero as x^(r - 1)
# log(1 / x)^(j - 1) (.prior_beta_product_scale_zero()), with r the smallest
# of the exponent d of a continuous leaf of T
# (.prior_beta_product_factor_exponent(); a positive point leaf has none) and
# 2 alpha_i of its shares, and j the multiplicity of r; it is infinite when
# r < 1, or r = 1 and j > 1, and its square, the variance, when r < 2, or
# r = 2 and j > 1. A leaf whose exponent is unknown (NA) declares nothing.
.bt_parameter_prior_density_share_product_singular_zero <- function(leaves, terms, square){

  limit <- if(isTRUE(square)) 2 else 1
  for(term in terms){
    shares <- 2 * unlist(lapply(term$shares, `[[`, "alpha"), use.names = FALSE)
    for(leaf in leaves){
      if(leaf$weight <= 0 || (!is.null(leaf$point) && (leaf$point <= 0 || length(shares) == 0L))){
        next
      }
      d <- if(is.null(leaf$point)) .prior_beta_product_factor_exponent(leaf$prior) else Inf
      exponents <- c(d, shares)
      if(anyNA(exponents)){
        next
      }
      r <- min(exponents)
      if(r < limit || (r == limit && sum(exponents == r) > 1L)){
        return(TRUE)
      }
    }
  }
  FALSE
}

# The multiplier of the own components of an allocation's total: the scale
# prior's factor sqrt(sum_{j in A} w_j) over the active component set A, as the
# probability 'zero' of the empty set (total 0) and 'terms' of the nonempty
# sets: the full set (the weights sum to one: no share; the total is the scale
# prior) and each partial set, a share sqrt(W_A), W_A ~ Beta(a_A, a_- - a_A),
# with the probabilities of the sets of equal Beta parameters merged. Component
# inclusion gates of a total-variance allocation make A random; other scales
# and allocations without gates have the full set only, and a gate-only
# allocation is its gates (all on: the scale prior; else 0). With 'conditional'
# the empty set drops out (renormalized over the nonempty sets). NULL when the
# multiplier is not available from the declared priors.
.bt_parameter_prior_density_allocation_own_multiplier <- function(
    allocation, prior_list, conditional = FALSE, atoms_only = FALSE){

  if(isTRUE(allocation$gate_only)){
    probability <- 1
    for(record in allocation$inclusion){
      gate_probability <- .bt_parameter_prior_density_inclusion_probability(record$prior)
      if(!is.finite(gate_probability)){
        return(NULL)
      }
      probability <- probability * gate_probability
    }
    if(isTRUE(conditional)){
      if(probability <= 0){
        return(NULL)
      }
      probability <- 1
    }
    return(list(
      zero  = 1 - probability,
      terms = list(list(weight = probability, shares = list()))
    ))
  }

  K <- allocation$n_targets
  probability <- if(identical(allocation$scale, "total_variance")){
    .bt_parameter_prior_density_allocation_component_probabilities(allocation, K)
  }else{
    rep(1, K)
  }
  weight_prior <- prior_list[[allocation$weight_name]]
  if(is.null(probability) || !is.prior.simplex(weight_prior) ||
     !identical(weight_prior$distribution, "dirichlet") ||
     length(weight_prior$parameters$alpha) != K){
    return(NULL)
  }
  alpha <- weight_prior$parameters$alpha

  free <- which(probability > 0 & probability < 1)
  if(length(free) > .bt_parameter_prior_density_gated_var_prop_free_gate_limit()){
    if(isTRUE(atoms_only)){
      return(NULL)
    }
    stop(
      "Independently gated allocation-total prior density is unavailable for more than 20 free inclusion gates.",
      call. = FALSE
    )
  }
  # active sets: always-on components plus every subset of the free gates
  active <- matrix(probability >= 1, nrow = 1L)
  set_probability <- 1
  for(k in free){
    off <- active
    on <- active
    on[, k] <- TRUE
    active <- rbind(off, on)
    set_probability <- c(set_probability * (1 - probability[[k]]),
                         set_probability * probability[[k]])
  }
  size <- rowSums(active)
  if(isTRUE(conditional)){
    # conditional on an active component, the empty set drops out
    if(sum(set_probability[size > 0L]) <= 0){
      return(NULL)
    }
    set_probability[size == 0L] <- 0
    set_probability <- set_probability / sum(set_probability)
  }

  terms <- list(list(weight = sum(set_probability[size == K]), shares = list()))
  partial <- which(size > 0L & size < K & set_probability > 0)
  shares <- lapply(partial, function(i){
    c(alpha = sum(alpha[active[i, ]]), beta = sum(alpha[!active[i, ]]))
  })
  keys <- vapply(shares, function(share){
    paste(sprintf("%a", share), collapse = ":")
  }, character(1))
  for(key_i in unique(keys)){
    share <- shares[[match(key_i, keys)]]
    terms[[length(terms) + 1L]] <- list(
      weight = sum(set_probability[partial[keys == key_i]]),
      shares = list(.prior_allocation_share(
        alpha  = share[["alpha"]],
        beta   = share[["beta"]],
        scale  = 1,
        weight = 1
      ))
    )
  }
  list(zero = sum(set_probability[size == 0L]), terms = terms)
}

# Total SD (or, with 'square', variance) of an allocation: the scale prior T
# times the multiplier chain of its parent allocations (the gates of the chain
# as point multipliers and each parent Dirichlet share as a Beta share, as for
# its component SDs) times sqrt(sum_{j in A} w_j) over its own active component
# set A (.bt_parameter_prior_density_allocation_own_multiplier()). The density
# is the .prior_allocation_product_density() mixture when every term has at
# most two shares after exact reductions (e.g. one parent share and a partial
# own set): exact atoms and ordinates. A term with three or more independent
# shares has no structural route; the density is then used for plotting only
# (as for the SD components of nested allocations,
# .bt_parameter_prior_density_multiplier_measure()). With
# 'conditional' the parent gates are on and the empty own set drops out
# (renormalized over the nonempty sets): the event that the total is positive.
.bt_parameter_prior_density_allocation_total <- function(object, key,
                                                         n_grid, tail_prob,
                                                         conditional = FALSE,
                                                         atoms_only = FALSE){

  random_term <- if(nzchar(key$random_block)){
    .bt_parameter_catalog_find_random_term(object, key)
  }else{
    NULL
  }
  allocation <- .bt_parameter_catalog_find_allocation(object, key, random_term)
  prior_list <- attr(object, "prior_list", exact = TRUE)
  source_prior <- .bt_allocation_scale_prior(allocation$source, prior_list)
  if(!is.prior(source_prior) ||
     .prior_linear_prior_dimension(source_prior) != 1L){
    return(NULL)
  }
  square <- identical(key$evaluator, "allocation_var")

  own_redistributes <- .bt_random_variance_allocation_redistributes(allocation)
  if(own_redistributes ||
     any(vapply(allocation$parent_factors, .bt_random_variance_allocation_factor_redistributes,
                logical(1)))){
    # a redistributing level: the product of the parent levels' multiplier
    # laws and the own multiplier (the incoming SD, or 0 without an open
    # component, when the allocation redistributes)
    own <- if(own_redistributes){
      .bt_parameter_prior_density_redistributed_total_law(allocation, prior_list, conditional)
    }else{
      .bt_parameter_prior_density_allocation_own_multiplier(
        allocation, prior_list, conditional = conditional, atoms_only = atoms_only
      )
    }
    parents <- .bt_parameter_prior_density_chain_law(
      factors     = allocation$parent_factors,
      prior_list  = prior_list,
      conditional = conditional,
      atoms_only  = atoms_only
    )
    law <- if(!is.null(own) && !is.null(parents)){
      .bt_parameter_prior_density_fold_laws(list(parents, own), atoms_only = atoms_only)
    }
    if(is.null(law)){
      return(NULL)
    }
    return(.bt_parameter_prior_density_multiplier_measure(
      source_prior = source_prior,
      law          = law,
      n_grid       = n_grid,
      tail_prob    = tail_prob,
      square       = square,
      what         = "the total",
      atoms_only   = atoms_only
    ))
  }

  own <- .bt_parameter_prior_density_allocation_own_multiplier(
    allocation, prior_list, conditional = conditional,
    atoms_only = atoms_only
  )
  if(is.null(own)){
    return(NULL)
  }
  parent_probability <- if(isTRUE(conditional)){
    1
  }else{
    .bt_parameter_prior_density_allocation_parent_gate_probability(
      allocation, prior_list
    )
  }
  if(!is.numeric(parent_probability) || length(parent_probability) != 1L ||
     !is.finite(parent_probability)){
    return(NULL)
  }
  parent_shares <- list()
  for(factor in allocation$parent_factors){
    if(is.null(factor$weight_name)){
      next
    }
    share <- .bt_parameter_prior_density_factor_share(factor, prior_list)
    if(is.null(share)){
      return(NULL)
    }
    parent_shares[[length(parent_shares) + 1L]] <- share
  }

  # the total is 0 with probability 'zero' (a parent gate or the whole own set
  # off), and otherwise the scale prior times the shares of the term
  zero <- (1 - parent_probability) + parent_probability * own$zero
  terms <- lapply(own$terms, function(term){
    list(
      weight = parent_probability * term$weight,
      shares = c(parent_shares, term$shares)
    )
  })
  .bt_parameter_prior_density_multiplier_measure(
    source_prior = source_prior,
    law          = list(zero = zero, terms = terms),
    n_grid       = n_grid,
    tail_prob    = tail_prob,
    square       = square,
    what         = "the total",
    atoms_only   = atoms_only
  )
}

# The prior density (or, with 'atoms_only', the atom locations) of the scale
# prior T times a multiplier whose law is 'law': the probability 'zero' of 0
# and the 'terms' with a probability 'weight' and the 'shares' whose product
# they multiply (none: T itself). The shares of each term are first reduced
# exactly (.prior_beta_product_reduce(): Beta(a, b) x Beta(a + b, c) is
# Beta(a, b + c)). When every term of positive probability then has at most
# two shares the measure is the .prior_allocation_product_density() mixture
# (points 0 and 1, the shares and the products of two shares with the summed
# probabilities of equal ones): exact atoms, ordinates and region
# probabilities. A term with three or more independent shares has no
# structural route; the density is then a plotting density only, with exact
# atoms (.bt_parameter_prior_density_share_product_grid(), naming 'what').
# A 'scale' c other than 1 (the rescaled component SD 'key' of 'chain',
# .bt_parameter_prior_density_component_chain()) is folded in as in
# .bt_parameter_prior_density_random_component_sd(): the point 1 becomes c, a
# share sqrt(k S) becomes sqrt(c^2 k S) and a product sqrt(k_1 k_2 S_1 S_2)
# becomes sqrt(c^2 k_1 k_2 S_1 S_2), with the scales range-checked, 0 stays 0,
# and the plotting grid takes log(c) as the offset of its logarithm.
.bt_parameter_prior_density_multiplier_measure <- function(source_prior, law,
                                                           n_grid, tail_prob,
                                                           square, what,
                                                           atoms_only = FALSE,
                                                           scale = 1,
                                                           chain = NULL,
                                                           key = NULL){

  zero <- law$zero
  terms <- Filter(function(term) term$weight > 0, law$terms)
  # exact reductions first: Beta(a, b) x Beta(a + b, c) is Beta(a, b + c)
  terms <- lapply(terms, function(term){
    term$shares <- .prior_beta_product_reduce(term$shares)
    term
  })
  if(any(vapply(terms, function(term) length(term$shares) > 2L, logical(1)))){
    return(.bt_parameter_prior_density_share_product_grid(
      source_prior = source_prior,
      terms        = terms,
      zero         = zero,
      n_grid       = n_grid,
      tail_prob    = tail_prob,
      square       = square,
      what         = what,
      atoms_only   = atoms_only,
      scale        = scale
    ))
  }

  multipliers <- list(
    .prior_allocation_point(0, zero),
    .prior_allocation_point(scale, sum(vapply(terms, function(term){
      if(length(term$shares) == 0L) term$weight else 0
    }, numeric(1))))
  )
  shared <- Filter(function(term) length(term$shares) == 1L, terms)
  keys <- vapply(shared, function(term){
    share <- term$shares[[1L]]
    paste(sprintf("%a", c(share$alpha, share$beta, share$scale)), collapse = ":")
  }, character(1))
  # one pass over the keys (grouped in order of first appearance)
  for(index in split(seq_along(shared), factor(keys, levels = unique(keys)))){
    members <- shared[index]
    share <- members[[1L]]$shares[[1L]]
    share$weight <- sum(vapply(members, `[[`, numeric(1), "weight"))
    if(scale != 1){
      share$scale <- .bt_parameter_prior_density_chain_scale_square(
        share$scale * scale^2, chain, key,
        quantity = paste0("the scale k c^2 of its allocation share (k = ",
                          format(share$scale, digits = 15L), ")"),
        atoms_only = atoms_only
      )
      if(is.null(share$scale)){
        return(NULL)
      }
    }
    multipliers[[length(multipliers) + 1L]] <- share
  }
  # products of two shares, sqrt(k_1 k_2 S_1 S_2) (with c^2 folded into the
  # scale k_1 k_2), merged over equal pairs
  paired <- Filter(function(term) length(term$shares) == 2L, terms)
  pairs <- lapply(paired, function(term){
    shares <- term$shares
    order <- order(vapply(shares, `[[`, numeric(1), "alpha"), vapply(shares, `[[`, numeric(1), "beta"))
    list(alpha = vapply(shares[order], `[[`, numeric(1), "alpha"),
         beta  = vapply(shares[order], `[[`, numeric(1), "beta"),
         scale = shares[[1L]]$scale * shares[[2L]]$scale)
  })
  keys <- vapply(pairs, function(pair){
    paste(sprintf("%a", c(pair$alpha, pair$beta, pair$scale)), collapse = ":")
  }, character(1))
  for(index in split(seq_along(pairs), factor(keys, levels = unique(keys)))){
    pair <- pairs[[index[[1L]]]]
    if(scale != 1){
      pair$scale <- .bt_parameter_prior_density_chain_scale_square(
        pair$scale * scale^2, chain, key,
        quantity = paste0("the scale k c^2 of its allocation shares (k = ",
                          format(pair$scale, digits = 15L), ")"),
        atoms_only = atoms_only
      )
      if(is.null(pair$scale)){
        return(NULL)
      }
    }
    multipliers[[length(multipliers) + 1L]] <- .prior_allocation_share_product(
      alpha  = pair$alpha,
      beta   = pair$beta,
      scale  = pair$scale,
      weight = sum(vapply(paired[index], `[[`, numeric(1), "weight"))
    )
  }
  if(isTRUE(atoms_only)){
    return(.prior_allocation_product_atoms(
      source_prior = source_prior,
      multipliers  = multipliers,
      square       = square
    ))
  }
  .prior_allocation_product_density(
    source_prior = source_prior,
    multipliers  = multipliers,
    n_grid       = n_grid,
    tail_prob    = tail_prob,
    square       = square
  )
}

# The multiplier laws of allocation levels. The SD a level passes down is its
# incoming SD times its multiplier M; the levels of one chain are
# independent (each has its own weights and gates), so the multiplier of a
# chain is the product of its levels' multipliers. A law is the probability
# 'zero' of M = 0 and the 'terms' list(weight, shares) of M = 1 (no share) and
# M = sqrt(k S) (one .prior_allocation_share()).
#
# The law of one factor: a gate-only factor is 0 or 1 by its gate; a removing
# weighted factor is 0 when its gate is off and sqrt(k w_j),
# w_j ~ Beta(a_j, a_- - a_j), when it is on; a redistributing factor is 0 when
# its gate is off, 1 when its component is the only open one (probability
# p_j prod_{k != j} (1 - p_k)), and sqrt(V), V ~ Beta(a_j, sum_{k in B} a_k),
# for each nonempty set B of other open components (probability p_j P(B);
# ungated components are always in B), from the unnormalized active-set
# enumeration of the variance proportions. With 'conditional', the factor's
# own gate is on (its inclusion event); the other components' gates keep their
# law. NULL when a probability or Dirichlet law is not declared, or when the
# conditioning event has probability zero.
.bt_parameter_prior_density_factor_law <- function(factor, prior_list,
                                                   conditional = FALSE,
                                                   atoms_only = FALSE){

  own <- if(is.null(factor$inclusion_name)) 1 else
    .bt_random_variance_allocation_gate_probabilities(factor$inclusion_name, prior_list)
  if(!is.finite(own)){
    return(NULL)
  }
  if(isTRUE(conditional)){
    if(own <= 0){
      return(NULL)
    }
    own <- 1
  }
  if(is.null(factor$weight_name)){
    return(list(zero = 1 - own, terms = list(list(weight = own, shares = list()))))
  }
  if(!.bt_random_variance_allocation_factor_redistributes(factor)){
    share <- .bt_parameter_prior_density_factor_share(factor, prior_list)
    if(is.null(share)){
      return(NULL)
    }
    return(list(zero = 1 - own, terms = list(list(weight = own, shares = list(share)))))
  }

  probability <- .bt_random_variance_allocation_gate_probabilities(
    factor$peer_inclusion_names, prior_list
  )
  weight_prior <- prior_list[[factor$weight_name]]
  alpha <- if(is.prior.simplex(weight_prior) &&
              identical(weight_prior$distribution, "dirichlet")) weight_prior$parameters$alpha
  if(any(!is.finite(probability)) || !is.numeric(alpha) ||
     length(alpha) != factor$n_targets || any(!is.finite(alpha) | alpha <= 0)){
    return(NULL)
  }
  if(own <= 0){
    # a component that never opens is the point at zero, whatever its peers
    return(list(zero = 1, terms = list()))
  }
  probability[[factor$index]] <- own
  law <- .bt_parameter_prior_density_active_set_law(
    alpha, factor$index, probability,
    what = "allocation-component",
    atoms_only = atoms_only
  )
  if(is.null(law)){
    return(NULL)
  }
  terms <- list(list(weight = law$own_alone, shares = list()))
  if(isTRUE(atoms_only)){
    # the atoms need only whether a share is possible, not which one
    terms[[2L]] <- list(
      weight = law$p_i * -expm1(law$log_others_off),
      shares = list(.prior_allocation_share(law$alpha_i, sum(alpha[-factor$index]), 1, 1))
    )
  }else{
    grouped <- .bt_parameter_prior_density_group_beta(law$open_beta, law$p_i * law$open_weight)
    for(i in seq_along(grouped$beta)){
      terms[[length(terms) + 1L]] <- list(
        weight = grouped$weight[[i]],
        shares = list(.prior_allocation_share(law$alpha_i, grouped$beta[[i]], 1, 1))
      )
    }
  }

  list(zero = 1 - law$p_i, terms = terms)
}

# The multiplier law of a chain of allocation factors (from the root), the
# product of its levels' laws.
.bt_parameter_prior_density_chain_law <- function(factors, prior_list,
                                                  conditional = FALSE,
                                                  atoms_only = FALSE){

  if(!isTRUE(conditional)){
    # a gate that never opens on the path makes the multiplier the point at
    # zero, whatever the other levels: decided before any level is enumerated
    own <- unlist(lapply(factors, function(factor){
      if(!is.null(factor$inclusion_name)){
        .bt_random_variance_allocation_gate_probabilities(factor$inclusion_name, prior_list)
      }
    }), use.names = FALSE)
    if(any(is.finite(own) & own <= 0)){
      return(list(zero = 1, terms = list()))
    }
  }
  laws <- lapply(factors, .bt_parameter_prior_density_factor_law,
                 prior_list = prior_list, conditional = conditional,
                 atoms_only = atoms_only)
  if(any(vapply(laws, is.null, logical(1)))){
    return(NULL)
  }

  .bt_parameter_prior_density_fold_laws(laws, atoms_only = atoms_only)
}

# The product of independent multiplier laws: 0 when a factor is 0, and
# otherwise the products of their terms, with the probabilities of terms of
# equal shares summed. The number of products is bounded before they are
# formed (above it, NULL with 'atoms_only' and a classed prior-density refusal
# otherwise).
.bt_parameter_prior_density_fold_laws <- function(laws, atoms_only = FALSE){

  limit <- 2^.bt_parameter_prior_density_gated_var_prop_free_gate_limit()
  n_products <- prod(vapply(laws, function(law) max(1, length(law$terms)), numeric(1)))
  if(n_products > limit){
    if(isTRUE(atoms_only)){
      return(NULL)
    }
    detail <- paste0("its levels combine into ", format(n_products, big.mark = ",", scientific = FALSE),
                     " multiplier terms, more than the limit of ",
                     format(limit, big.mark = ","), " (2^",
                     .bt_parameter_prior_density_gated_var_prop_free_gate_limit(), ")")
    .bt_formula_density_stop(
      paste0("The prior density of a nested variance allocation is unavailable: ", detail, "."),
      reason = "structural_target_law_unavailable", detail = detail
    )
  }
  share_key <- function(share){
    paste(sprintf("%a", c(share$alpha, share$beta, share$scale)), collapse = ":")
  }
  zero <- 0
  terms <- list(list(weight = 1, shares = list()))
  for(law in laws){
    zero <- zero + sum(vapply(terms, `[[`, numeric(1), "weight")) * law$zero
    products <- list()
    for(term in terms){
      for(level in law$terms){
        weight <- term$weight * level$weight
        if(weight > 0){
          products[[length(products) + 1L]] <- list(
            weight = weight,
            shares = c(term$shares, level$shares)
          )
        }
      }
    }
    keys <- vapply(products, function(term){
      paste(sort(vapply(term$shares, share_key, character(1))), collapse = "|")
    }, character(1))
    # one pass over the keys (grouped in order of first appearance)
    groups <- split(seq_along(products), factor(keys, levels = unique(keys)))
    terms <- unname(lapply(groups, function(index){
      members <- products[index]
      list(
        weight = sum(vapply(members, `[[`, numeric(1), "weight")),
        shares = members[[1L]]$shares
      )
    }))
  }

  list(zero = zero, terms = terms)
}

# The own multiplier of the total of a redistributing allocation: the open
# components share the incoming variance, so the total is the incoming SD
# unless every gate is off (probability prod_k (1 - p_k), from the log
# complements and without enumeration; ungated components are always open).
# With 'conditional' the empty set drops out. NULL when a probability is not
# declared or the conditioning event has probability zero.
.bt_parameter_prior_density_redistributed_total_law <- function(allocation,
                                                                 prior_list,
                                                                 conditional = FALSE){

  probability <- .bt_parameter_prior_density_allocation_component_probabilities(
    allocation, allocation$n_targets
  )
  if(is.null(probability)){
    return(NULL)
  }
  log_all_off <- sum(log1p(-probability))
  any_open <- -expm1(log_all_off)
  if(isTRUE(conditional)){
    if(!(any_open > 0)){
      return(NULL)
    }
    return(list(zero = 0, terms = list(list(weight = 1, shares = list()))))
  }

  list(zero = exp(log_all_off), terms = list(list(weight = any_open, shares = list())))
}

.bt_parameter_prior_density_simplex_marginal <- function(prior_object,
                                                         index){

  if(!is.prior.simplex(prior_object) ||
     !identical(prior_object$distribution, "dirichlet")){
    return(NULL)
  }
  alpha <- prior_object$parameters$alpha
  if(!is.numeric(alpha) || length(alpha) < 2L ||
     any(!is.finite(alpha)) || any(alpha <= 0) ||
     !is.numeric(index) || length(index) != 1L || is.na(index) ||
     index != as.integer(index) || index < 1L || index > length(alpha)){
    return(NULL)
  }
  index <- as.integer(index)
  prior(
    "beta",
    list(alpha = alpha[[index]], beta = sum(alpha[-index]))
  )
}

.bt_parameter_prior_density_scalar <- function(
    prior_object, n_grid, tail_prob, output_transformation = NULL,
    output_transformation_arguments = NULL){

  .prior_linear_combination_density(
    prior_list = list(source = prior_object),
    weights = c(source = 1),
    n_grid = n_grid,
    tail_prob = tail_prob,
    output_transformation = output_transformation,
    output_transformation_arguments = output_transformation_arguments
  )
}

# Density of the semantic transform of a scalar source prior, built with the
# transform as the output transformation so that the density records its
# deterministic provenance: affine maps are 'lin', 'tanh' is named, and the
# square-root and square maps of a nonnegative source are 'exp_lin'
# (sqrt(s x) = exp(log(s) / 2) x^(1/2), (s x)^2 = exp(2 log(s)) x^2).
# Bounded-logit maps have no named equivalent: their provenance records the
# map itself, and heights use the refined numerical grid.
.bt_parameter_prior_density_transformed <- function(prior_object, transform,
                                                    n_grid, tail_prob){

  if(is.null(transform)){
    return(NULL)
  }
  scalar <- function(output_transformation = NULL, arguments = NULL){
    .bt_parameter_prior_density_scalar(
      prior_object,
      n_grid = n_grid,
      tail_prob = tail_prob,
      output_transformation = output_transformation,
      output_transformation_arguments = arguments
    )
  }
  # the declared support of the source (as the catalog's support producer
  # reads it): the components of a mixture or spike-and-slab wrapper included
  nonnegative <- function(){
    support <- .posterior_support_from_prior(prior_object)
    !is.null(support) && isTRUE(support$bounds[1L] >= 0)
  }
  switch(
    transform$type,
    "identity" = scalar(),
    "affine" = scalar("lin", list(a = transform$offset, b = transform$scale)),
    "tanh" = scalar("tanh"),
    "sqrt_scale" = if(nonnegative()){
      scalar("exp_lin", list(a = log(transform$scale) / 2, b = 1 / 2))
    },
    "square" = if(nonnegative()){
      scalar("exp_lin", list(
        a = 2 * log(.bt_parameter_transform_square_scale(transform)),
        b = 2
      ))
    },
    "bounded_logit" = scalar(.bt_parameter_prior_density_bounded_logit(
      transform$lower, transform$upper
    )),
    NULL
  )
}

# lower + (upper - lower) * plogis(x) as a transformation list whose closures
# capture only the two bounds.
.bt_parameter_prior_density_bounded_logit <- function(lower, upper){

  force(lower)
  width <- upper - lower
  list(
    fun = function(x) lower + width * stats::plogis(x),
    inv = function(x) stats::qlogis((x - lower) / width),
    jac = function(x) width * stats::plogis(x) * (1 - stats::plogis(x))
  )
}

#' @rdname parameter_catalog
parameter_transform <- function(object, selection){

  if(!inherits(object, "BayesTools_fit")){
    stop("'object' must be a BayesTools fit.", call. = FALSE)
  }
  object <- .bt_parameter_selection_fit(object, selection)
  if(nrow(selection$quantities) != 1L){
    stop("'selection' must contain exactly one parameter quantity.",
         call. = FALSE)
  }
  quantity <- selection$quantities[1L, , drop = FALSE]

  transform <- .bt_parameter_transform_from_quantity(object, quantity)
  key <- quantity$extraction_key[[1L]]
  modifier <- key$modifier
  if(is.null(modifier) || isTRUE(modifier$declared_law)) return(transform)
  .bt_apply_modifiers_gated_check(quantity)
  .bt_apply_modifiers_undefined_check(quantity)
  factor <- .bt_apply_modifiers_constant(modifier)
  if(is.null(factor)){
    .bt_apply_modifiers_unsupported("parameter_transform()", "the applied quantity has no constant scalar map")
  }
  if(identical(transform$type, "square")){
    transform$scale <- .bt_parameter_transform_square_scale(transform) * sqrt(factor)
  }else if(identical(transform$type, "affine")){
    transform$scale <- transform$scale * factor
    transform$offset <- transform$offset * factor
  }else if(identical(transform$type, "identity") || identical(key$type, "coordinate")){
    transform <- list(type = "affine", offset = 0, scale = factor)
  }else{
    return(NULL)
  }
  .bt_validate_parameter_transform(transform)
  transform
}

.bt_parameter_transform_from_quantity <- function(object, quantity){

  if(!identical(quantity$provider, "BayesTools")){
    stop("The selected quantity is owned by another provider.",
         call. = FALSE)
  }
  key <- quantity$extraction_key[[1L]]
  if(!identical(key$type, "random_summary") ||
     identical(key$source_type, "composite")){
    return(NULL)
  }

  source_transform <- key$source_transform
  transform <- if(identical(source_transform, "identity") ||
                  identical(source_transform, "var_prop")){
    list(type = "identity")
  }else if(identical(source_transform, "lkj2")){
    # cor = sign * (2u - 1), the sign of a level cell of a unit
    sign <- if(is.numeric(key$source_scale) && isTRUE(is.finite(key$source_scale))){
      key$source_scale
    }else{
      1
    }
    list(type = "affine", offset = -sign, scale = 2 * sign)
  }else if(identical(source_transform, "fisher_z")){
    list(type = "tanh")
  }else if(identical(source_transform, "logit")){
    random_term <- .bt_parameter_catalog_find_random_term(object, key)
    bounds <- random_term$correlation$bounds
    if(!is.numeric(bounds) || length(bounds) != 2L ||
       any(!is.finite(bounds)) || bounds[1L] >= bounds[2L]){
      return(NULL)
    }
    list(
      type = "bounded_logit",
      lower = unname(bounds[1L]),
      upper = unname(bounds[2L])
    )
  }else if(identical(source_transform, "square")){
    list(type = "square")
  }else if(identical(source_transform, "random_var")){
    formula_scale <- attr(object, "formula_scale", exact = TRUE)
    if(is.null(formula_scale) || length(formula_scale) == 0L){
      list(type = "square")
    }else if(is.numeric(key$source_scale) &&
             length(key$source_scale) == 1L &&
             is.finite(key$source_scale) && key$source_scale > 0){
      list(type = "square", scale = key$source_scale)
    }else{
      NULL
    }
  }else if(identical(source_transform, "random_sd")){
    formula_scale <- attr(object, "formula_scale", exact = TRUE)
    if(is.null(formula_scale) || length(formula_scale) == 0L){
      list(type = "identity")
    }else if(is.numeric(key$source_scale) &&
             length(key$source_scale) == 1L &&
             is.finite(key$source_scale) && key$source_scale > 0){
      list(type = "affine", offset = 0, scale = key$source_scale)
    }else{
      NULL
    }
  }else if(source_transform %in% c("var_mult", "sd_mult")){
    random_term <- if(nzchar(key$random_block)){
      .bt_parameter_catalog_find_random_term(object, key)
    }else{
      NULL
    }
    allocation <- .bt_parameter_catalog_find_allocation(
      object,
      key,
      random_term
    )
    allocation_scale <- .bt_random_effect_allocation_scale_metadata(
      allocation,
      context = "Parameter transform"
    )
    n_targets <- .bt_random_effect_summary_allocation_n_targets(
      allocation,
      K = allocation$n_targets
    )
    variance_scale <- if(identical(allocation_scale, "mean_variance")){
      as.numeric(n_targets)
    }else{
      1
    }
    if(identical(source_transform, "var_mult")){
      list(type = "affine", offset = 0, scale = variance_scale)
    }else{
      list(type = "sqrt_scale", scale = variance_scale)
    }
  }else{
    NULL
  }

  if(!is.null(transform)){
    .bt_validate_parameter_transform(transform)
  }
  transform
}

#' @rdname parameter_catalog
parameter_transform_forward <- function(values, transform){

  .bt_validate_parameter_transform(transform)
  if(identical(transform$type, "identity")){
    return(values)
  }
  if(identical(transform$type, "affine")){
    return(transform$offset + transform$scale * values)
  }
  if(identical(transform$type, "tanh")){
    return(tanh(values))
  }
  if(identical(transform$type, "bounded_logit")){
    return(transform$lower +
      (transform$upper - transform$lower) * stats::plogis(values))
  }
  if(identical(transform$type, "sqrt_scale")){
    scaled <- transform$scale * values
    out <- rep(NaN, length(scaled))
    valid <- !is.na(scaled) & scaled >= 0
    out[valid] <- sqrt(scaled[valid])
    return(out)
  }
  if(identical(transform$type, "square")){
    return((.bt_parameter_transform_square_scale(transform) * values)^2)
  }

  stop("Unsupported semantic parameter transform.", call. = FALSE)
}

#' @rdname parameter_catalog
parameter_transform_inverse <- function(values, transform){

  .bt_validate_parameter_transform(transform)
  if(identical(transform$type, "identity")){
    return(values)
  }
  if(identical(transform$type, "affine")){
    return((values - transform$offset) / transform$scale)
  }
  if(identical(transform$type, "tanh")){
    return(atanh(values))
  }
  if(identical(transform$type, "bounded_logit")){
    probability <- (values - transform$lower) /
      (transform$upper - transform$lower)
    return(stats::qlogis(probability))
  }
  if(identical(transform$type, "sqrt_scale")){
    return(values^2 / transform$scale)
  }
  if(identical(transform$type, "square")){
    return(sqrt(values) / .bt_parameter_transform_square_scale(transform))
  }

  stop("Unsupported semantic parameter transform.", call. = FALSE)
}

#' @rdname parameter_catalog
parameter_transform_jacobian <- function(values, transform){

  .bt_validate_parameter_transform(transform)
  if(identical(transform$type, "identity")){
    return(rep(1, length(values)))
  }
  if(identical(transform$type, "affine")){
    return(rep(abs(transform$scale), length(values)))
  }
  # The complements are formed without subtracting rounded probabilities from
  # one: sech(x)^2 = 4 e / (1 + e)^2 and p (1 - p) = e / (1 + e)^2 with
  # e = exp(-|x|) stay accurate for large |x|, where the differences are 0.
  if(identical(transform$type, "tanh")){
    e <- exp(-2 * abs(values))
    return(4 * e / (1 + e)^2)
  }
  if(identical(transform$type, "bounded_logit")){
    e <- exp(-abs(values))
    return((transform$upper - transform$lower) * e / (1 + e)^2)
  }
  if(identical(transform$type, "sqrt_scale")){
    scaled <- transform$scale * values
    out <- rep(NaN, length(scaled))
    valid <- !is.na(scaled) & scaled >= 0
    out[valid] <- transform$scale / (2 * sqrt(scaled[valid]))
    return(out)
  }
  if(identical(transform$type, "square")){
    # (scale * |value|) first: scale^2 alone overflows for scales beyond 1e154
    # although the Jacobian is representable. The factor 2 comes last: 2 * scale
    # overflows beyond 9e307 and gives NaN at a zero value.
    scale <- .bt_parameter_transform_square_scale(transform)
    return(2 * (scale * (scale * abs(values))))
  }

  stop("Unsupported semantic parameter transform.", call. = FALSE)
}

.bt_validate_parameter_transform <- function(transform){

  scalar_number <- function(value, finite = TRUE){
    is.numeric(value) && length(value) == 1L && !is.na(value) &&
      (!finite || is.finite(value))
  }
  valid <- is.list(transform) &&
    is.character(transform$type) && length(transform$type) == 1L &&
    !is.na(transform$type) && transform$type %in% c(
      "identity", "affine", "tanh", "bounded_logit", "sqrt_scale",
      "square"
    )
  if(valid && identical(transform$type, "affine")){
    valid <- scalar_number(transform$offset) &&
      scalar_number(transform$scale) && transform$scale != 0
  }
  if(valid && identical(transform$type, "bounded_logit")){
    valid <- scalar_number(transform$lower) &&
      scalar_number(transform$upper) && transform$lower < transform$upper
  }
  if(valid && identical(transform$type, "sqrt_scale")){
    valid <- scalar_number(transform$scale) && transform$scale > 0
  }
  if(valid && identical(transform$type, "square") && !is.null(transform$scale)){
    valid <- scalar_number(transform$scale) && transform$scale > 0
  }
  if(!valid){
    stop("Unsupported semantic parameter transform.", call. = FALSE)
  }

  invisible(TRUE)
}

# The optional 'scale' of a square transform: (scale * x)^2.
.bt_parameter_transform_square_scale <- function(transform){

  if(is.null(transform$scale)) 1 else transform$scale
}

# The table is a constant, built once per session; callers get the shared
# value, which R copies before any modification.
.bt_parameter_catalog_empty_quantities <- function(){

  out <- .BayesTools_private$parameter_catalog_empty_quantities
  if(is.null(out)){
    out <- .bt_parameter_catalog_empty_quantities_build()
    .BayesTools_private$parameter_catalog_empty_quantities <- out
  }
  out
}

.bt_parameter_catalog_empty_quantities_build <- function(){

  out <- data.frame(
    quantity_id = character(),
    canonical_name = character(),
    provider = character(),
    namespace = character(),
    role = character(),
    formula_parameter = character(),
    owner_type = character(),
    owner_name = character(),
    quantity = character(),
    scale_role = character(),
    parent_quantity_id = character(),
    term = character(),
    component = character(),
    display_label = character(),
    fitted_scale = character(),
    display_scale = character(),
    status = character(),
    fixed_value = numeric(),
    internal = logical(),
    source_type = character(),
    definedness = character(),
    stringsAsFactors = FALSE
  )
  out$arguments <- I(list())
  out$support <- I(list())
  out <- out[, setdiff(.bt_parameter_catalog_quantity_columns,
                       c("label_parts", "extraction_key")),
             drop = FALSE]
  out$label_parts <- I(list())
  out$extraction_key <- I(list())
  out
}

# The table is a constant, built once per session; callers get the shared
# value, which R copies before any modification.
.bt_parameter_catalog_empty_aliases <- function(){

  out <- .BayesTools_private$parameter_catalog_empty_aliases
  if(is.null(out)){
    out <- data.frame(
      alias = character(),
      quantity_id = character(),
      namespace = character(),
      component = character(),
      simplified = logical(),
      stringsAsFactors = FALSE
    )
    out$label_parts <- I(list())
    .BayesTools_private$parameter_catalog_empty_aliases <- out
  }
  out
}

.bt_parameter_catalog_new <- function(quantities, aliases, relationships = .bt_empty_relationships()){

  out <- list(
    schema_version = .bt_parameter_map_version,
    predictor_scale = "original",
    modifiers = "declared",
    quantities = quantities,
    aliases = aliases,
    relationships = relationships
  )
  class(out) <- c("BayesTools_parameter_catalog", "list")
  .bt_validate_parameter_catalog(out)
  out
}

.bt_parameter_catalog_quantity_id <- function(canonical_name, namespace,
                                               role){

  encoded <- .bt_parameter_encode(list(
    kind = "catalog",
    formula_parameter = namespace,
    term = canonical_name,
    role = role
  ))
  paste0("BayesTools::", encoded)
}

.bt_parameter_catalog_quantity <- function(
    canonical_name, namespace, role, formula_parameter = "", term = "",
    component = "", label_parts = NULL,
    fitted_scale = "fitted_original", display_scale = fitted_scale,
    status = "derived", fixed_value = NA_real_, internal = FALSE,
    owner_type = "", owner_name = "", quantity = "",
    scale_role = "", parent_quantity_id = "",
    arguments = character(), source_type = "none", extraction_key){

  # The canonical name is the selector of the label parts; the default display
  # label is their table label. Quantities without label parts (extensions of
  # other providers) are displayed by their canonical name.
  if(is.null(label_parts)){
    display_label <- canonical_name
  }else{
    selector <- .bt_label(label_parts, style = "selector")
    if(!identical(selector, canonical_name)){
      stop(
        "Parameter catalog label parts do not render the canonical name '",
        canonical_name, "' (they render '", selector, "').",
        call. = FALSE
      )
    }
    display_label <- .bt_label(
      label_parts,
      style          = "table",
      formula_prefix = TRUE,
      simplify       = TRUE
    )
  }
  # One row in the column order of the schema, built directly: the row is the
  # empty table with one value per column, without the per-row cost of the
  # data frame assignment methods.
  values <- list(
    quantity_id        = .bt_parameter_catalog_quantity_id(canonical_name, namespace, role),
    canonical_name     = as.character(canonical_name),
    provider           = "BayesTools",
    namespace          = as.character(namespace),
    role               = as.character(role),
    formula_parameter  = as.character(formula_parameter),
    owner_type         = as.character(owner_type),
    owner_name         = as.character(owner_name),
    quantity           = as.character(quantity),
    scale_role         = as.character(scale_role),
    parent_quantity_id = as.character(parent_quantity_id),
    arguments          = I(list(as.character(arguments))),
    term               = as.character(term),
    component          = as.character(component),
    display_label      = as.character(display_label),
    fitted_scale       = as.character(fitted_scale),
    display_scale      = as.character(display_scale),
    status             = as.character(status),
    fixed_value        = as.numeric(fixed_value),
    internal           = as.logical(internal),
    source_type        = as.character(source_type),
    # declared by .bt_parameter_catalog_add_support() when the catalog is built
    support            = I(list(NULL)),
    definedness        = "always",
    label_parts        = I(list(label_parts)),
    extraction_key     = I(list(extraction_key))
  )
  # a field without exactly one value would give the row a column of another
  # length, which no data frame method would have built
  wrong_length <- names(values)[lengths(values) != 1L]
  if(length(wrong_length) > 0L){
    stop(
      "Parameter catalog quantity fields must each hold one value: ",
      paste0("'", wrong_length, "'", collapse = ", "), ".",
      call. = FALSE
    )
  }
  structure(
    values[.bt_parameter_catalog_quantity_columns],
    row.names = 1L,
    class = "data.frame"
  )
}

# Contrasts whose term design rows are exact 0/1 structure. For these, a design
# row equal to a unit vector states that the level cell is that coordinate.
# Mean-difference and orthonormal rows come from a closed-form basis, where a
# unit row (the last mean-difference row has a single nonzero entry, equal to
# one only up to rounding) is a property of the chosen basis, not of the meaning
# of the contrast, so they never state a level cell.
.bt_parameter_catalog_structural_contrasts <- function(){

  c(
    "contr.treatment",
    "contr.independent",
    "contr.ordered_cumulative",
    "contr.ordered_cumulative_levels"
  )
}

.bt_parameter_catalog_factor_prior <- function(parameter, prior){

  if(!.bt_prior_is_factor_family(prior) ||
     .bt_is_random_effect_prior(prior)){
    return(NULL)
  }
  .complete_factor_metadata(prior, parameter)
}

# For each fitted coordinate (design column) of a factor term, the design row
# (level cell) that the coordinate structurally is, or NA.
.bt_factor_direct_cells <- function(prior, design){

  .bt_factor_direct_cells_design(
    design,
    attr(prior, "factor_contrasts", exact = TRUE)
  )
}

.bt_factor_direct_cells_design <- function(design, contrasts){

  direct <- rep.int(NA_integer_, ncol(design))
  if(length(contrasts) == 0L ||
     !all(as.character(contrasts) %in%
            .bt_parameter_catalog_structural_contrasts())){
    return(direct)
  }
  # A unit row: exactly one nonzero entry, equal to one.
  nonzero <- design != 0
  unit_rows <- which(rowSums(nonzero) == 1L)
  if(length(unit_rows) == 0L){
    return(direct)
  }
  unit_columns <- max.col(nonzero[unit_rows, , drop = FALSE], ties.method = "first")
  unit <- design[cbind(unit_rows, unit_columns)] == 1
  unit_rows <- unit_rows[unit]
  unit_columns <- unit_columns[unit]
  for(coordinate in seq_len(ncol(design))){
    matches <- unit_rows[unit_columns == coordinate]
    if(length(matches) == 1L){
      direct[coordinate] <- matches
    }
  }
  direct
}

# The catalog component of factor label parts: the level token of a cell, or
# `{j}` of a contrast coefficient.
.bt_parameter_catalog_factor_component <- function(parts){

  if(!is.na(parts$coefficient)){
    return(paste0("{", parts$coefficient, "}"))
  }
  .bt_label_cell_token(parts$levels)
}

# Maps every fixed factor term (formula terms of all contrasts and ordinary
# factor priors, whose level labels are 1..K by construction) to label-keyed
# quantities: one `<parameter>[<level token>]` quantity per level or cell, and
# one `<parameter>{j}` quantity per coordinate that is not a structural level
# cell. JAGS coordinate names are backend columns, never factor selectors.
.bt_parameter_catalog_factor_map <- function(coordinates, prior_list,
                                             derived = character()){

  out <- list(
    quantities = .bt_parameter_catalog_empty_quantities(),
    coordinates = character()
  )
  if(length(prior_list) == 0L || is.null(names(prior_list))){
    return(out)
  }
  quantity_rows <- list()
  for(parameter in names(prior_list)){
    prior <- .bt_parameter_catalog_factor_prior(
      parameter,
      prior_list[[parameter]]
    )
    if(is.null(prior)){
      next
    }
    expected_coordinate_names <- .JAGS_prior_factor_names(parameter, prior)
    coordinate_names <- .bt_parameter_catalog_coordinates(
      coordinates,
      expected_coordinate_names
    )
    coordinate_index <- suppressWarnings(as.integer(
      .bt_parameter_coordinates_index(coordinate_names)
    ))
    if(length(coordinate_names) > 1L){
      coordinate_names <- coordinate_names[order(coordinate_index)]
    }
    coordinate_rows <- match(coordinate_names, coordinates$coordinate_name)
    if(length(coordinate_names) != length(expected_coordinate_names) ||
       anyNA(coordinate_rows) ||
       (length(coordinate_names) > 1L && anyNA(coordinate_index)) ||
       length(unique(coordinates$role[coordinate_rows])) != 1L ||
       !coordinates$role[coordinate_rows][1L] %in%
         c("fixed_coefficient", "parameter")){
      .bt_stop_refit_required(
        "Parameter catalog factor coordinates are missing or malformed for '",
        parameter, "'. Refit the model with this version of BayesTools."
      )
    }
    coordinate_metadata <- coordinates[coordinate_rows, , drop = FALSE]
    design_info <- .factor_term_design_from_metadata(prior)
    design <- design_info$design
    if(is.null(design_info$level_names)){
      .bt_stop_refit_required(
        "Parameter catalog factor levels are missing for '", parameter,
        "'. Refit the model with this version of BayesTools."
      )
    }
    owner_fields <- c("formula_parameter", "term", "fitted_scale")
    if(any(vapply(owner_fields, function(field){
      length(unique(coordinate_metadata[[field]])) != 1L
    }, logical(1)))){
      .bt_stop_refit_required(
        "Parameter catalog factor coordinates have inconsistent ownership for '",
        parameter, "'. Refit the model with this version of BayesTools."
      )
    }

    formula_parameter <- coordinate_metadata$formula_parameter[1L]
    namespace <- if(nzchar(formula_parameter)) formula_parameter else "model"
    role <- coordinate_metadata$role[1L]
    # Ordinary factor priors own no formula term; the prior name is the term.
    term <- if(nzchar(coordinate_metadata$term[1L])){
      coordinate_metadata$term[1L]
    }else{
      parameter
    }
    label_parts <- .bt_label_parts_factor(
      parameter         = parameter,
      prior             = prior,
      formula_parameter = formula_parameter,
      term              = term
    )
    if(ncol(design) != length(coordinate_names) ||
       nrow(design) != length(label_parts$cells) ||
       any(!is.finite(design))){
      .bt_stop_refit_required(
        "Parameter catalog factor metadata disagree with parameter coordinates for '",
        parameter, "'. Refit the model with this version of BayesTools."
      )
    }
    cell_selectors <- .bt_label(label_parts$cells, style = "selector")
    if(anyDuplicated(cell_selectors) ||
       !all(startsWith(cell_selectors, paste0(parameter, "[")))){
      .bt_stop_refit_required(
        "Parameter catalog factor metadata do not identify the level cells of '",
        parameter, "' uniquely. Refit the model with this version of BayesTools."
      )
    }
    fitted_scale <- coordinate_metadata$fitted_scale[1L]
    coordinate_status <- ifelse(
      coordinate_names %in% derived,
      "derived",
      coordinate_metadata$monitor_status
    )
    factor_quantity <- function(parts, status, fixed_value, source_type,
                                dependencies, weights){
      .bt_parameter_catalog_quantity(
        canonical_name = .bt_label(parts, style = "selector"),
        namespace = namespace,
        role = role,
        formula_parameter = formula_parameter,
        term = term,
        component = .bt_parameter_catalog_factor_component(parts),
        label_parts = parts,
        fitted_scale = fitted_scale,
        display_scale = fitted_scale,
        status = status,
        fixed_value = fixed_value,
        internal = FALSE,
        source_type = source_type,
        extraction_key = list(
          type = "factor_level",
          dependencies = dependencies,
          weights = weights
        )
      )
    }

    direct_cells <- label_parts$direct

    for(cell in seq_len(nrow(design))){
      parts <- label_parts$cells[[cell]]
      direct <- match(cell, direct_cells)
      if(!is.na(direct)){
        status <- coordinate_status[direct]
        quantity <- factor_quantity(
          parts = parts,
          status = status,
          fixed_value = if(identical(status, "structural")){
            coordinate_metadata$fixed_value[direct]
          }else{
            NA_real_
          },
          source_type = "identity",
          dependencies = coordinate_names[direct],
          weights = 1
        )
      }else{
        nonzero <- which(design[cell, ] != 0)
        dependencies <- coordinate_names[nonzero]
        weights <- unname(as.numeric(design[cell, nonzero]))
        dependency_status <- coordinate_status[nonzero]
        structural <- length(nonzero) == 0L ||
          all(dependency_status == "structural")
        unavailable <- length(nonzero) > 0L &&
          any(dependency_status == "unavailable")
        quantity <- factor_quantity(
          parts = parts,
          status = if(structural){
            "structural"
          }else if(unavailable){
            "unavailable"
          }else{
            "derived"
          },
          fixed_value = if(!structural){
            NA_real_
          }else if(length(nonzero) == 0L){
            0
          }else{
            sum(weights * coordinate_metadata$fixed_value[nonzero])
          },
          source_type = if(length(dependencies) == 0L){
            "structural_zero"
          }else if(length(dependencies) == 1L){
            "identity"
          }else{
            "composite"
          },
          dependencies = dependencies,
          weights = weights
        )
      }
      quantity_rows[[length(quantity_rows) + 1L]] <- quantity
    }

    for(coordinate in which(is.na(direct_cells))){
      status <- coordinate_status[coordinate]
      quantity <- factor_quantity(
        parts = label_parts$coordinates[[coordinate]],
        status = status,
        fixed_value = if(identical(status, "structural")){
          coordinate_metadata$fixed_value[coordinate]
        }else{
          NA_real_
        },
        source_type = "identity",
        dependencies = coordinate_names[coordinate],
        weights = 1
      )
      quantity_rows[[length(quantity_rows) + 1L]] <- quantity
    }
    out$coordinates <- c(out$coordinates, coordinate_names)
  }
  if(length(quantity_rows) > 0L){
    out$quantities <- .bt_parameter_catalog_bind_quantities(quantity_rows)
  }
  out
}

.bt_parameter_catalog_factor_coefficient_component <- function(index){

  paste0("{", index, "}")
}

# Coordinates owned by a point prior with an expression location are
# deterministic functions of other nodes: derived, never structural.
.bt_parameter_catalog_derived_coordinates <- function(coordinates, prior_list){

  if(length(prior_list) == 0L || is.null(names(prior_list))){
    return(character())
  }
  expression_points <- names(prior_list)[vapply(prior_list, function(prior){
    is.prior.point(prior) && .is_prior_expression(prior)
  }, logical(1))]
  bases <- .bt_parameter_coordinates_base(coordinates$coordinate_name)
  coordinates$coordinate_name[
    bases %in% expression_points & coordinates$monitor_status == "sampled"
  ]
}

.bt_parameter_catalog_coordinate_quantities <- function(
    coordinates, suppress = character(), derived = character(),
    prior_list = NULL, formula_design = NULL){

  out <- .bt_parameter_catalog_empty_quantities()
  keep <- coordinates$role != "backend_anchor" & !coordinates$internal &
    !coordinates$coordinate_name %in% suppress
  coordinates <- coordinates[keep, , drop = FALSE]
  if(nrow(coordinates) == 0L){
    return(out)
  }
  label_parts <- .bt_parameter_coordinates_row_label_parts(
    coordinates    = coordinates,
    prior_list     = prior_list,
    formula_design = formula_design
  )
  coordinate_rows <- .bt_parameter_catalog_rows(coordinates)
  rows <- vector("list", nrow(coordinates))
  for(i in seq_len(nrow(coordinates))){
    row <- coordinate_rows[[i]]
    namespace <- if(nzchar(row$formula_parameter)){
      row$formula_parameter
    }else{
      "model"
    }
    rows[[i]] <- .bt_parameter_catalog_quantity(
      canonical_name = row$coordinate_name,
      namespace = namespace,
      role = row$role,
      formula_parameter = row$formula_parameter,
      term = row$term,
      component = row$column,
      label_parts = .bt_label_parts_update(
        label_parts[[i]],
        selector = row$coordinate_name
      )[[1L]],
      fitted_scale = row$fitted_scale,
      display_scale = row$fitted_scale,
      status = if(row$coordinate_name %in% derived){
        "derived"
      }else{
        row$monitor_status
      },
      fixed_value = row$fixed_value,
      internal = FALSE,
      source_type = "identity",
      extraction_key = list(
        type = "coordinate",
        dependencies = row$coordinate_name
      )
    )
  }
  .bt_parameter_catalog_bind_quantities(rows)
}

.bt_parameter_catalog_level_alias <- function(term, component){

  if(startsWith(component, "{")){
    paste0(term, component)
  }else{
    paste0(term, "[", component, "]")
  }
}

# Label parts of an alias: the first candidate whose table label is the alias
# text, otherwise the alias text itself as one component (an alias that is no
# table label of structured parts, such as the canonical name of a fitted
# coordinate or the selector of a transformed factor level).
.bt_parameter_catalog_alias_parts <- function(alias, candidates = list(),
                                              labels = NULL){

  # the first candidate whose table label is the alias
  if(is.null(labels)){
    labels <- vapply(candidates, .bt_label, character(1), style = "table")
  }
  matched <- match(alias, labels)
  if(!is.na(matched)){
    return(candidates[[matched]])
  }

  .bt_label_parts(alias, selector = alias)
}

# Label parts whose table label is the table label of 'parts' without the
# formula prefix ('formula_prefix = FALSE') and with the simplified
# random-effect arguments ('simplify = TRUE').
.bt_parameter_catalog_alias_rendering <- function(parts, formula_prefix = TRUE,
                                                  simplify = FALSE){

  if(!formula_prefix){
    parts$formula_parameter <- ""
  }
  if(simplify && !is.null(parts$random)){
    parts$random$arguments <- parts$random$display_arguments
  }
  .bt_validate_label_parts(parts)
  parts
}

# The aliases of a quantity rendered from label parts: 'values' with the
# label parts each one is rendered from.
.bt_parameter_catalog_rendered_aliases <- function(parts_list){

  parts_list <- Filter(Negate(is.null), parts_list)
  values <- vapply(parts_list, .bt_label, character(1), style = "table")
  keep <- !duplicated(values)
  list(values = values[keep], parts = parts_list[keep])
}

# Labels a quantity is selected by besides its canonical name: every label
# the summaries render for it - its table labels with and without the formula
# prefix, the exp(intercept) label of the log intercept in original-scale
# tables, and for factor level cells the level names and table rows of
# transformed contrasts - with the label parts each is rendered from. The
# totals, total indicators, and shares of ordered terms also keep the labels
# they had before their labels followed the label grammar ('legacy_parts').
# Random-effect quantities have their own semantic aliases.
.bt_parameter_catalog_label_aliases <- function(quantity, formula_scale = NULL,
                                                legacy_parts = NULL){

  parts <- quantity$label_parts[[1L]]
  if(is.null(parts)){
    return(list(values = character(), parts = list()))
  }
  original_scale <- .bt_label_parts_log_intercept(parts, formula_scale)[[1L]]
  renderings <- list(
    .bt_parameter_catalog_alias_rendering(parts, formula_prefix = TRUE),
    .bt_parameter_catalog_alias_rendering(parts, formula_prefix = FALSE)
  )
  if(!is.null(legacy_parts)){
    # the labels the quantity had before its labels followed the label grammar
    renderings <- c(renderings, list(
      .bt_parameter_catalog_alias_rendering(legacy_parts, formula_prefix = TRUE),
      .bt_parameter_catalog_alias_rendering(legacy_parts, formula_prefix = FALSE)
    ))
  }
  if(!identical(original_scale, parts)){
    # the original-scale label differs only for the log intercept; otherwise
    # its renderings repeat the two above
    renderings <- c(renderings, list(
      .bt_parameter_catalog_alias_rendering(original_scale, formula_prefix = TRUE),
      .bt_parameter_catalog_alias_rendering(original_scale, formula_prefix = FALSE)
    ))
  }
  if(.bt_parameter_catalog_is_factor_quantity(quantity) &&
     length(parts$levels) > 0L){
    dif <- .bt_label_parts_update(parts, transformation = "dif")[[1L]]
    selector <- .bt_label(dif, style = "selector")
    renderings <- c(
      renderings,
      list(
        .bt_parameter_catalog_alias_parts(selector),
        .bt_parameter_catalog_alias_rendering(dif, formula_prefix = TRUE),
        .bt_parameter_catalog_alias_rendering(dif, formula_prefix = FALSE)
      )
    )
  }
  .bt_parameter_catalog_rendered_aliases(renderings)
}

.bt_parameter_catalog_aliases <- function(quantities, formula_design = NULL,
                                          formula_scale = NULL,
                                          legacy_parts = list()){

  out <- .bt_parameter_catalog_empty_aliases()
  public <- quantities[!quantities$internal, , drop = FALSE]
  if(nrow(public) == 0L){
    return(out)
  }
  # the alias rows are collected as vectors and built into one table at the end
  pieces <- list()
  secondary <- list()
  # 'aliases' holds the alias values and the label parts each is rendered from
  add_aliases <- function(quantity, aliases, simplified){
    keep <- !is.na(aliases$values) & nzchar(aliases$values) &
      !duplicated(aliases$values)
    values <- aliases$values[keep]
    if(length(values) == 0L){
      return(invisible(NULL))
    }
    pieces[[length(pieces) + 1L]] <<- list(
      alias       = values,
      quantity_id = rep(quantity$quantity_id, length(values)),
      namespace   = rep(quantity$namespace, length(values)),
      component   = rep(quantity$component, length(values)),
      simplified  = rep(simplified, length(values)),
      parts       = unname(aliases$parts[keep])
    )
    invisible(NULL)
  }
  for(quantity in .bt_parameter_catalog_rows(public)){
    parts <- quantity$label_parts[[1L]]
    if(startsWith(quantity$role, "random_")){
      aliases <- .bt_parameter_catalog_rendered_aliases(c(
        if(!is.null(parts)){
          list(.bt_parameter_catalog_alias_rendering(parts, formula_prefix = FALSE))
        },
        .bt_parameter_catalog_random_correlation_aliases(
          quantity,
          formula_design
        ),
        .bt_parameter_catalog_random_formula_aliases(quantity, formula_design)
      ))
    }else{
      structured <- if(!is.null(parts)){
        list(
          parts,
          .bt_parameter_catalog_alias_rendering(parts, formula_prefix = FALSE)
        )
      }else{
        list()
      }
      values <- unique(c(
        quantity$canonical_name,
        quantity$display_label,
        if(identical(quantity$extraction_key[[1L]]$type, "R2_part")){
          .bt_R2_part_aliases(quantity$extraction_key[[1L]], quantity$formula_parameter, formula_design)
        },
        if(!identical(quantity$owner_type, "r2_budget") || identical(quantity$quantity, "coefficient")){
          quantity$term
        },
        if(identical(quantity$owner_type, "r2_budget") && identical(quantity$quantity, "term_inclusion")){
          paste0(quantity$extraction_key[[1L]]$total, "_gate[", quantity$term, "]")
        },
        if(nzchar(quantity$term) && nzchar(quantity$component) &&
           .bt_parameter_catalog_is_factor_quantity(quantity)){
          .bt_parameter_catalog_level_alias(
            quantity$term,
            quantity$component
          )
        }else{
          character()
        }
      ))
      values <- values[!is.na(values) & nzchar(values)]
      structured_labels <- vapply(structured, .bt_label, character(1),
                                  style = "table")
      aliases <- list(
        values = values,
        parts  = lapply(values, .bt_parameter_catalog_alias_parts,
                        candidates = structured, labels = structured_labels)
      )
      # rendered labels that may coincide with another quantity's selector
      label_aliases <- .bt_parameter_catalog_label_aliases(
        quantity, formula_scale, legacy_parts[[quantity$canonical_name]]
      )
      new_labels <- !label_aliases$values %in% values
      if(any(new_labels)){
        secondary[[length(secondary) + 1L]] <- list(
          alias       = label_aliases$values[new_labels],
          quantity_id = rep(quantity$quantity_id, sum(new_labels)),
          parts       = unname(label_aliases$parts[new_labels])
        )
      }
    }
    add_aliases(quantity, aliases, simplified = FALSE)
    if(startsWith(quantity$role, "random_")){
      add_aliases(
        quantity,
        .bt_parameter_catalog_random_simplified_aliases(quantity),
        simplified = TRUE
      )
    }
  }
  if(length(pieces) == 0L){
    return(out)
  }
  out <- .bt_parameter_catalog_alias_table(pieces)
  out <- out[!duplicated(out[setdiff(names(out), "label_parts")]), , drop = FALSE]
  rownames(out) <- NULL
  secondary_table <- if(length(secondary) > 0L){
    table <- data.frame(
      alias = unlist(lapply(secondary, `[[`, "alias"), use.names = FALSE),
      quantity_id = unlist(lapply(secondary, `[[`, "quantity_id"), use.names = FALSE),
      stringsAsFactors = FALSE
    )
    table$label_parts <- I(do.call(c, lapply(secondary, `[[`, "parts")))
    table
  }
  .bt_parameter_catalog_secondary_aliases(
    out,
    public,
    secondary = secondary_table
  )
}

# The alias table of the collected pieces (alias values with their owner and
# label parts, one piece per quantity and kind of alias).
.bt_parameter_catalog_alias_table <- function(pieces){

  field <- function(name){
    unlist(lapply(pieces, `[[`, name), use.names = FALSE)
  }
  out <- data.frame(
    alias       = field("alias"),
    quantity_id = field("quantity_id"),
    namespace   = field("namespace"),
    component   = field("component"),
    simplified  = field("simplified"),
    stringsAsFactors = FALSE
  )
  out$label_parts <- I(do.call(c, lapply(pieces, `[[`, "parts")))
  out
}

.bt_parameter_catalog_is_factor_quantity <- function(quantity){

  key <- quantity$extraction_key[[1L]]
  is.list(key) && identical(key$type, "factor_level")
}

# Adds the rendered labels of the quantities (secondary label-to-quantity
# rows, with their label parts) as aliases unless a label is rendered for
# several quantities or is the canonical name of a different quantity in the
# same namespace, which keeps its precedence. A label that equals another
# selector of a different quantity (for example the untransformed label of a
# level literally named 'dif: b' and the transformed label 'dif: b' of level
# 'b') stays an alias of both, so that resolving it raises the ambiguity
# instead of silently selecting one of them.
.bt_parameter_catalog_secondary_aliases <- function(aliases, public,
                                                    secondary = NULL){

  if(is.null(secondary) || nrow(secondary) == 0L){
    return(aliases)
  }
  quantity_rows <- match(secondary$quantity_id, public$quantity_id)
  secondary <- secondary[!is.na(quantity_rows), , drop = FALSE]
  quantity_rows <- quantity_rows[!is.na(quantity_rows)]
  if(nrow(secondary) == 0L){
    return(aliases)
  }
  added <- data.frame(
    alias = secondary$alias,
    quantity_id = secondary$quantity_id,
    namespace = public$namespace[quantity_rows],
    component = public$component[quantity_rows],
    simplified = FALSE,
    stringsAsFactors = FALSE
  )
  added$label_parts <- I(unname(unclass(secondary$label_parts)))
  added <- added[!duplicated(added[setdiff(names(added), "label_parts")]), , drop = FALSE]
  added <- added[!is.na(added$alias) & nzchar(added$alias), , drop = FALSE]
  if(nrow(added) == 0L){
    return(aliases)
  }

  label_key <- function(alias, namespace){
    paste(alias, namespace, sep = "\r")
  }
  # A label shown for several coordinates identifies none of them.
  added_key <- label_key(added$alias, added$namespace)
  added_owners <- tapply(added$quantity_id, added_key, function(x){
    length(unique(x))
  })
  added <- added[added_owners[added_key] == 1L, , drop = FALSE]

  # The canonical name of another quantity in the namespace takes precedence.
  added_key <- label_key(added$alias, added$namespace)
  canonical_owner <- public$quantity_id[
    match(added_key, label_key(public$canonical_name, public$namespace))
  ]
  added <- added[
    is.na(canonical_owner) | canonical_owner == added$quantity_id, ,
    drop = FALSE
  ]
  if(nrow(added) == 0L){
    return(aliases)
  }

  out <- rbind(aliases, added)
  out <- out[!duplicated(out[setdiff(names(out), "label_parts")]), , drop = FALSE]
  rownames(out) <- NULL
  out
}

# The simplified aliases of a random-effect quantity (with its label parts):
# its simplified table labels with and without the formula prefix, and
# without its owner.
.bt_parameter_catalog_random_simplified_aliases <- function(quantity){

  parts <- quantity$label_parts[[1L]]
  if(is.null(parts) || is.null(parts$random)){
    return(list(values = character(), parts = list()))
  }
  without_owner <- parts
  without_owner$random$owner <- ""

  .bt_parameter_catalog_rendered_aliases(list(
    .bt_parameter_catalog_alias_rendering(parts, formula_prefix = TRUE, simplify = TRUE),
    .bt_parameter_catalog_alias_rendering(parts, formula_prefix = FALSE, simplify = TRUE),
    .bt_parameter_catalog_alias_rendering(without_owner, formula_prefix = FALSE,
                                          simplify = TRUE)
  ))
}

# Formula-style selectors refer to the grouping expression as written, and
# also to the block name, which can distinguish repeated groupings. Keep all
# matches so the resolver, including its namespace filter, decides ambiguity.
.bt_parameter_catalog_random_formula_aliases <- function(quantity, formula_design){

  key <- quantity$extraction_key[[1L]]
  parts <- quantity$label_parts[[1L]]
  if(!identical(quantity$owner_type, "random_block") ||
     !quantity$quantity %in% c("sd", "cor") ||
     !key$evaluator %in% c("sd", "correlation")) return(list())
  arguments <- parts$random$arguments
  if(!length(arguments)) return(list())
  term <- .bt_parameter_catalog_alias_random_term(formula_design, key)
  if(is.null(term)) return(list())
  groups <- unique(c(term$group_label, .bt_random_effect_public_name(term)))
  arguments[arguments == "intercept"] <- "1"
  terms <- unique(c(paste(arguments, collapse = ", "), paste(arguments, collapse = ",")))
  parts$formula_parameter <- ""
  parts$random$owner <- ""
  out <- list()
  for(group in groups) for(label in terms) for(separator in c(" | ", "|")){
    parts$random$arguments <- parts$random$display_arguments <- paste0(label, separator, group)
    out[[length(out) + 1L]] <- parts
  }
  out
}

# The label parts of the pairwise aliases of the shared correlation of a
# compound-symmetry (cs, hcs) block: the correlation of every pair of its
# components, with and without the formula prefix.
.bt_parameter_catalog_random_correlation_aliases <- function(
    quantity, formula_design){

  if(!identical(quantity$role, "random_correlation")){
    return(list())
  }
  parts <- quantity$label_parts[[1L]]
  if(is.null(parts) || is.null(parts$random)){
    return(list())
  }
  key <- quantity$extraction_key[[1L]]
  random_term <- .bt_parameter_catalog_alias_random_term(
    formula_design,
    key
  )
  if(!is.list(random_term)){
    return(list())
  }
  owners <- .bt_parameter_catalog_random_public_block_owner(
    formula_design,
    quantity$formula_parameter,
    random_term
  )
  if(!is.character(owners) || anyNA(owners)){
    return(list())
  }

  if(!identical(key$evaluator, "rho")){
    return(list())
  }
  structure <- .bt_random_effect_summary_term_structure(random_term)
  if(!structure %in% c("cs", "hcs")){
    return(list())
  }
  components <- .bt_random_effect_summary_column_components(random_term)
  if(length(components) < 2L){
    return(list())
  }
  pairs <- utils::combn(components, 2L)
  out <- list()
  for(formula_prefix in c(TRUE, FALSE)){
    for(owner in owners){
      for(pair in seq_len(ncol(pairs))){
        pair_parts <- parts
        pair_parts$random <- list(
          owner             = owner,
          quantity          = "cor",
          arguments         = pairs[, pair],
          display_arguments = pairs[, pair]
        )
        out[[length(out) + 1L]] <- .bt_parameter_catalog_alias_rendering(
          pair_parts,
          formula_prefix = formula_prefix
        )
      }
    }
  }
  out
}

.bt_parameter_catalog_random_public_block_owner <- function(
    formula_design, parameter, random_term){

  designs <- .bt_random_effect_summary_designs(formula_design)
  designs <- Filter(function(design){
    identical(design$parameter, parameter)
  }, designs)
  terms <- unlist(lapply(designs, `[[`, "random_effects"), recursive = FALSE)
  blocks <- unique(vapply(terms, `[[`, character(1), "block_name"))
  if(length(blocks) <= 1L && !isTRUE(random_term$component_visible)){
    return("")
  }

  .bt_random_effect_public_name(random_term)
}

.bt_parameter_catalog_alias_random_term <- function(formula_design, key){

  designs <- .bt_random_effect_summary_designs(formula_design)
  designs <- Filter(function(design){
    identical(design$parameter, key$formula_parameter)
  }, designs)
  terms <- unlist(lapply(designs, `[[`, "random_effects"), recursive = FALSE)
  terms <- Filter(function(term){
    identical(term$block_name, key$random_block)
  }, terms)

  if(length(terms) == 1L) terms[[1L]] else NULL
}

.bt_parameter_catalog_coordinates <- function(coordinates, names){

  names <- unique(names[!is.na(names) & nzchar(names)])
  if(length(names) == 0L){
    return(character())
  }
  bases <- .bt_parameter_coordinates_base(coordinates$coordinate_name)
  unique(coordinates$coordinate_name[
    coordinates$coordinate_name %in% names |
      coordinates$monitor_name %in% names |
      bases %in% names
  ])
}

.bt_parameter_catalog_random_block_dependencies <- function(
    coordinates, formula_parameter, random_block,
    roles = c("random_sd", "random_correlation")){

  coordinates$coordinate_name[
    coordinates$formula_parameter == formula_parameter &
      coordinates$random_block == random_block &
      coordinates$role %in% roles
  ]
}

.bt_parameter_catalog_random_correlation_sources <- function(coordinates,
                                                             random_term){

  structure <- .bt_random_effect_summary_term_structure(random_term)
  correlation <- .bt_random_effect_correlation_metadata(
    random_term,
    structure = structure,
    context = "Parameter catalog"
  )
  if(is.null(correlation)){
    return(character())
  }
  if(identical(correlation$type, "lkj")){
    primitive_dependencies <- .bt_parameter_catalog_coordinates(
      coordinates,
      correlation$primitive_names
    )
    n_free <- length(.bt_random_effect_lkj_layout(
      random_term,
      context = "Parameter catalog"
    )$free_pairs)
    if(length(primitive_dependencies) == n_free){
      return(primitive_dependencies)
    }
    return(.bt_parameter_catalog_coordinates(
      coordinates,
      as.vector(.bt_random_effect_cholesky_names(
        random_term,
        random_term$n_columns
      ))
    ))
  }
  if(identical(correlation$type, "rho")){
    return(.bt_parameter_catalog_coordinates(
      coordinates,
      c(correlation$rho_name, correlation$sample_name)
    ))
  }
  character()
}

.bt_parameter_catalog_allocation_names <- function(allocation){

  if(is.null(allocation)){
    return(character())
  }
  source_name <- if(is.null(allocation$source)){
    character()
  }else{
    .bt_random_sd_binding_source_name(allocation$source)
  }
  factors <- c(allocation$factors, allocation$parent_factors)
  factor_names <- unlist(lapply(factors, function(factor){
    c(factor$weight_name, .bt_random_variance_allocation_factor_gate_names(factor))
  }), use.names = FALSE)
  inclusion_names <- unlist(lapply(allocation$inclusion, function(record){
    record$indicator_name
  }), use.names = FALSE)
  unique(c(
    allocation$weight_name,
    allocation$scale_name,
    allocation$source_node,
    source_name,
    factor_names,
    inclusion_names
  ))
}

# Select the declared primary simplex or its complete Gamma representation.
.bt_parameter_catalog_allocation_weights <- function(allocation, prior_list, monitored){
  nodes <- unique(c(allocation$weight_name,
    unlist(lapply(allocation$parent_factors, `[[`, "weight_name"), use.names = FALSE)))
  stats::setNames(lapply(nodes, function(node){
    suffix <- paste0("[", seq_len(prior_list[[node]]$parameters$K), "]")
    primary <- paste0(node, suffix)
    if(all(primary %in% monitored)) primary else paste0(.JAGS_prior_dirichlet_eta_name(node), suffix)
  }), nodes)
}

.bt_parameter_catalog_allocation_scale_names <- function(allocation){

  if(is.null(allocation) || !is.list(allocation$source) ||
     !identical(allocation$source$shape, "scalar")){
    return(character())
  }
  factor_names <- unlist(lapply(allocation$parent_factors, function(factor){
    c(factor$weight_name, .bt_random_variance_allocation_factor_gate_names(factor))
  }), use.names = FALSE)
  unique(c(
    .bt_random_sd_binding_source_name(allocation$source),
    factor_names
  ))
}

# A scalar allocation source that is absent from the parameter map (for
# example, a source node that was not monitored) leaves every quantity scaled
# by it unevaluable.
.bt_parameter_catalog_allocation_source_missing <- function(allocation,
                                                             coordinates){

  source <- allocation$source
  is.list(source) && identical(source$shape, "scalar") &&
    length(.bt_parameter_catalog_coordinates(
      coordinates,
      .bt_random_sd_binding_source_name(source)
    )) == 0L
}

.bt_parameter_catalog_random_status <- function(
    key, coordinates, prior_list, formula_design, formula_scale){

  if(isTRUE(key$R2_rho$closed)) return(list(status = "derived", fixed_value = NA_real_))
  dependency_rows <- match(key$dependencies, coordinates$coordinate_name)
  if(anyNA(dependency_rows)){
    .bt_stop_refit_required(
      "Parameter catalog random-summary dependencies are missing from the parameter map. Refit the model with this version of BayesTools."
    )
  }
  dependency_status <- coordinates$monitor_status[dependency_rows]
  if(any(dependency_status == "unavailable")){
    return(list(status = "unavailable", fixed_value = NA_real_))
  }
  if(any(dependency_status == "sampled")){
    return(list(status = "sampled", fixed_value = NA_real_))
  }

  values <- matrix(
    coordinates$fixed_value[dependency_rows],
    nrow = 1L,
    dimnames = list(NULL, key$dependencies)
  )
  fit <- structure(
    list(),
    prior_list = prior_list,
    formula_design = formula_design,
    formula_scale = formula_scale
  )
  fixed_value <- tryCatch(
    .bt_parameter_draw_random_summary(fit, key, values, apply_modifiers = FALSE),
    error = function(error) error
  )
  # A row mixing SDs in different units has no declared original-scale
  # value, even if all dependencies are points. Defer that refusal to
  # extraction so the fitted and applied views remain available.
  if(inherits(fixed_value, "BayesTools_formula_transform_unavailable") &&
     identical(fixed_value$reason, "random_sd_multiplier")){
    return(list(status = "derived", fixed_value = NA_real_))
  }
  if(inherits(fixed_value, "error") || length(fixed_value) != 1L ||
     !is.finite(fixed_value)){
    .bt_stop_refit_required(
      "Parameter catalog could not evaluate a structural random summary from its declared dependencies. Refit the model with this version of BayesTools."
    )
  }
  list(status = "structural", fixed_value = as.numeric(fixed_value))
}

# A one-to-one random summary (identity, square, or the rescaling of one source
# coordinate by its original-scale factor) is structural exactly when that
# coordinate is structural, whatever the status of the other coordinates its
# block evaluator reads.
.bt_parameter_catalog_random_source_status <- function(source, coordinates,
                                                       source_transform,
                                                       source_scale = NA_real_){

  row <- match(source, coordinates$coordinate_name)
  rescaled <- source_transform %in% c("random_sd", "random_var")
  if(length(source) != 1L || is.na(row) ||
     !source_transform %in% c("identity", "square", "random_sd", "random_var") ||
     (rescaled && (!is.numeric(source_scale) || length(source_scale) != 1L ||
                     !is.finite(source_scale) || source_scale <= 0))){
    .bt_stop_refit_required(
      "Parameter catalog one-to-one random-summary source metadata are malformed. Refit the model with this version of BayesTools."
    )
  }
  status <- coordinates$monitor_status[row]
  if(!identical(status, "structural")){
    return(list(status = status, fixed_value = NA_real_))
  }
  value <- coordinates$fixed_value[row]
  value <- switch(
    source_transform,
    identity   = value,
    square     = value^2,
    random_sd  = source_scale * value,
    random_var = (source_scale * value)^2
  )

  list(status = "structural", fixed_value = as.numeric(value))
}

.bt_parameter_catalog_random_sd_is_direct <- function(
    random_term, parameter, formula_scale){

  if(is.null(formula_scale) || length(formula_scale) == 0L ||
     is.null(formula_scale[[parameter]]) ||
     length(formula_scale[[parameter]]) == 0L){
    return(TRUE)
  }
  # (the SD leaves of a block with an external SD source, which has no SD
  # parameters: its correlations are scaled quantities all the same)
  sd_names <- .bt_random_effect_unscale_leaf_names(random_term)
  parameter_scale <- formula_scale[[parameter]]
  column_groups <- .random_sd_column_unscale_groups(
    random_sd_cols = sd_names,
    formula_scale = parameter_scale,
    prefix = parameter
  )
  is.null(column_groups) || length(column_groups) == 0L
}

# Whether a random-effect SD (or variance) key is a composite that is a pure
# rescaling of the block's fitted SD: an allocated SD of a scaled block whose
# row of the original-scale map has one nonzero entry, on its own coordinate.
# It reads the allocation coordinates of its fitted SD, and its draws and
# prior law are those of the fitted SD rescaled by 'source_scale' (|c|; the
# variance (|c| sd)^2). Composite keys of maps stored without this
# classification carry no scale and keep their composite evaluation.
.bt_parameter_catalog_random_rescaled_composite <- function(key){

  identical(key$type, "random_summary") &&
    identical(key$source_type, "composite") &&
    ((identical(key$evaluator, "sd") && identical(key$source_transform, "random_sd")) ||
       (identical(key$evaluator, "sd_variance") && identical(key$source_transform, "random_var"))) &&
    is.numeric(key$source_scale) && length(key$source_scale) == 1L &&
    is.finite(key$source_scale) && key$source_scale > 0
}

.bt_parameter_catalog_random_definitions <- function(coordinates, prior_list,
                                                     formula_design,
                                                     formula_scale = NULL){

  out <- list(
    derived = .bt_parameter_catalog_empty_quantities(),
    suppress = character()
  )
  if(is.null(prior_list)){
    prior_list <- list()
  }
  out$suppress <- unique(c(
    out$suppress,
    names(.bt_parameter_coordinates_random_prior_auxiliary_owners(prior_list)),
    .bt_random_variance_allocation_inclusion_indicator_names(formula_design)
  ))
  random_design <- .bt_random_effect_summary_designs(formula_design)
  if(length(random_design) == 0L){
    return(out)
  }

  rows <- list()
  used_names <- character()
  add_definition <- function(raw_name, role, parameter,
                             evaluator, dependencies, metadata = NULL,
                             block = "",
                             term = "", component = "",
                             fitted_scale = "fitted_covariance",
                             display_scale = "original",
                             owner_type, owner_name, quantity,
                             public_owner = owner_name,
                              scale_role = "", parent_quantity_id = "",
                              arguments = character(),
                              display_arguments = arguments,
                              source_type, source_parameter = "",
                              source_prior = "",
                              source_transform = "identity",
                              source_scale = NA_real_,
                              allocation_derived = FALSE,
                              status_source = NULL,
                              unavailable = FALSE){
    canonical_name <- .bt_random_effect_semantic_name(
      parameter = parameter,
      owner = public_owner,
      quantity = quantity,
      arguments = arguments,
      formula_prefix = TRUE
    )
    if(canonical_name %in% used_names){
      stop(
        "Random-effect semantic parameter names are not unique: '",
        canonical_name,
        "'. Assign unique random-block or variance-allocation names.",
        call. = FALSE
      )
    }
    used_names <<- c(used_names, canonical_name)
    namespace <- if(nzchar(parameter)) parameter else "model"
    dependencies <- unique(dependencies)
    if(identical(source_transform, "identity") && is.na(source_scale)){
      source_scale <- 1
    }
    key <- c(
      list(
        type = "random_summary",
        evaluator = evaluator,
        formula_parameter = parameter,
        random_block = block,
        summary_name = raw_name,
        dependencies = dependencies,
        source_type = source_type,
        source_parameter = source_parameter,
        source_prior = source_prior,
        source_transform = source_transform,
        source_scale = source_scale,
        allocation_derived = allocation_derived
      ),
      metadata[names(metadata) %in% c(
        "prior_name", "allocation_label", "parent_allocation", "index",
        "unit_dimension", "standard_quantity", "observed_sd_scale", "R2_rho"
      )]
    )
    label_parts <- .bt_label_parts(
      components        = if(nzchar(term)) term else quantity,
      formula_parameter = parameter,
      random            = list(
        owner             = public_owner,
        quantity          = quantity,
        arguments         = as.character(arguments),
        display_arguments = as.character(display_arguments)
      )
    )
    state <- if(isTRUE(unavailable)){
      list(status = "unavailable", fixed_value = NA_real_)
    }else{
      .bt_parameter_catalog_random_status(
        key = key,
        coordinates = coordinates,
        prior_list = prior_list,
        formula_design = formula_design,
        formula_scale = formula_scale
      )
    }
    if(!is.null(status_source) && !identical(state$status, "unavailable")){
      state <- .bt_parameter_catalog_random_source_status(
        source = status_source,
        coordinates = coordinates,
        source_transform = source_transform,
        source_scale = source_scale
      )
    }
    rows[[length(rows) + 1L]] <<- .bt_parameter_catalog_quantity(
      canonical_name = canonical_name,
      namespace = namespace,
      role = role,
      formula_parameter = parameter,
      term = term,
      component = component,
      label_parts = label_parts,
      fitted_scale = fitted_scale,
      display_scale = display_scale,
      status = state$status,
      fixed_value = state$fixed_value,
      owner_type = owner_type,
      owner_name = owner_name,
      quantity = quantity,
      scale_role = scale_role,
      parent_quantity_id = parent_quantity_id,
      arguments = arguments,
      source_type = source_type,
      extraction_key = key
    )
    invisible(NULL)
  }

  add_allocation <- function(allocation, parameter, random_term = NULL){
    if(is.null(allocation)){
      return(invisible(NULL))
    }
    K <- allocation$n_targets
    gate_only <- isTRUE(allocation$gate_only)
    if(!is.numeric(K) || length(K) != 1L || is.na(K) ||
       K < if(gate_only) 1L else 2L){
      .bt_stop_refit_required("Random-effect allocation metadata have no valid 'n_targets'. Refit the model with this version of BayesTools.")
    }
    K <- as.integer(K)
    allocation_type <- .bt_random_effect_summary_allocation_type(allocation)
    allocation_owner <- .bt_random_effect_allocation_public_name(allocation)
    allocation_public_owner <- allocation_owner
    if(!is.null(random_term) && !nzchar(allocation_owner) && identical(
      .bt_random_effect_summary_allocation_target(allocation),
      "sd_component"
    )){
      allocation_owner <- .bt_random_effect_public_name(random_term)
      allocation_public_owner <-
        .bt_parameter_catalog_random_public_block_owner(
          formula_design,
          parameter,
          random_term
        )
    }
    components <- .bt_random_effect_summary_allocation_components(
      allocation,
      K = K,
      random_term = random_term
    )
    block <- if(is.null(random_term)) "" else random_term$block_name
    metadata <- list(
      allocation_label = allocation$label,
      parent_allocation = if(is.null(allocation$parent)) "" else
        allocation$parent$allocation,
      allocation = allocation,
      random_term = random_term
    )
    scale_role <- .bt_random_effect_allocation_scale_role(allocation)
    scale_names <- .bt_parameter_catalog_allocation_scale_names(allocation)
    # The allocation scale is evaluable only from its scalar source
    # coordinate; without it (a row-shaped or unmonitored source) the
    # sd/var totals are unavailable, and gate or weight coordinates must not
    # stand in as their dependencies.
    source_available <- length(scale_names) > 0L &&
      !.bt_parameter_catalog_allocation_source_missing(allocation, coordinates)
    allocation_gate_names <-
      .bt_random_effect_summary_allocation_gate_names(allocation)
    component_gate_names <-
      .bt_random_effect_summary_allocation_gate_names(
        allocation,
        include_parents = FALSE
      )
    realized_total <- identical(scale_role, "total") &&
      length(component_gate_names) > 0L
    if(realized_total && source_available){
      scale_names <- unique(c(
        scale_names,
        allocation$weight_name,
        component_gate_names
      ))
    }
    scale_dependencies <- .bt_parameter_catalog_coordinates(
      coordinates,
      scale_names
    )
    if(source_available && !gate_only){
      source_name <- .bt_random_sd_binding_source_name(allocation$source)
      parent_factors <- allocation$parent_factors
      if(is.null(parent_factors)){
        parent_factors <- list()
      }
      direct_scale <- length(parent_factors) == 0L && !realized_total
      source_prior <- if(direct_scale && source_name %in% names(prior_list)){
        source_name
      }else{
        ""
      }
      sd_quantity <- .bt_random_effect_allocation_sd_quantity(allocation)
      add_definition(
        raw_name = .bt_random_effect_summary_name(
          parameter = parameter,
          type = sd_quantity,
          parts = allocation$label
        ),
        role = paste0("random_", sd_quantity),
        parameter = parameter,
        evaluator = "allocation_sd",
        dependencies = scale_dependencies,
        metadata = metadata,
        block = block,
        term = allocation$label,
        component = allocation$label,
        owner_type = "variance_allocation",
        owner_name = allocation_owner,
        public_owner = allocation_public_owner,
        quantity = sd_quantity,
        scale_role = scale_role,
        source_type = if(direct_scale) "identity" else "composite",
        source_parameter = if(direct_scale) source_name else "",
        source_prior = source_prior,
        source_transform = "identity"
      )
      var_quantity <- .bt_random_effect_allocation_var_quantity(allocation)
      add_definition(
        raw_name = .bt_random_effect_summary_name(
          parameter = parameter,
          type = var_quantity,
          parts = allocation$label
        ),
        role = paste0("random_", var_quantity),
        parameter = parameter,
        evaluator = "allocation_var",
        dependencies = scale_dependencies,
        metadata = metadata,
        block = block,
        term = allocation$label,
        component = allocation$label,
        owner_type = "variance_allocation",
        owner_name = allocation_owner,
        public_owner = allocation_public_owner,
        quantity = var_quantity,
        scale_role = scale_role,
        source_type = if(direct_scale){
          "one_to_one_transform"
        }else{
          "composite"
        },
        source_parameter = if(direct_scale) source_name else "",
        source_prior = source_prior,
        source_transform = "square"
      )
    }
    # The coordinates the allocation owns (its scale node, weights and gates)
    # are implementation rows. A public source coordinate, a model parameter
    # used through random_sd_source() such as a model-level 'tau', stays its
    # own catalog quantity.
    owned <- coordinates$internal[match(scale_dependencies, coordinates$coordinate_name)]
    out$suppress <<- unique(c(out$suppress, scale_dependencies[owned %in% TRUE]))
    dependencies <- .bt_parameter_catalog_coordinates(
      coordinates,
      c(allocation$weight_name, allocation_gate_names)
    )
    out$suppress <<- unique(c(out$suppress, dependencies))
    component_shares <- identical(allocation_type$summary, "var_mult")
    missing_weight_sources <- FALSE
    weight_metadata <- metadata
    if(component_shares){
      weight_metadata$standard_quantity <- random_allocation_standard_quantity(allocation, random_term)
      source <- allocation$source
      required <- unique(c(allocation_gate_names, if(!isTRUE(source$positive)) source$name))
      monitored <- coordinates$coordinate_name[coordinates$monitor_status != "unavailable"]
      bases <- .bt_parameter_catalog_allocation_weights(allocation, prior_list, monitored)
      required <- c(required, unlist(bases, use.names = FALSE))
      local <- bases[[allocation$weight_name]]
      missing_weight_sources <- !all(local %in% monitored)
      if(!all(.bt_parameter_coordinates_base(local) == allocation$weight_name)){
        dependencies <- .bt_parameter_catalog_coordinates(coordinates, c(local, allocation_gate_names))
      }
      share_dependencies <- .bt_parameter_catalog_coordinates(coordinates, required)
      missing_share_sources <- !all(required %in% monitored) ||
        (identical(source$shape, "row") && !isTRUE(source$positive))
      if(isTRUE(source$positive)){
        optional <- .bt_parameter_catalog_coordinates(coordinates, source$name)
        share_dependencies <- union(share_dependencies, intersect(optional, monitored))
      }
    }
    if(!gate_only) for(i in seq_len(K)){
      raw_name <- .bt_random_effect_summary_name(
        parameter = parameter,
        type = allocation_type$name,
        parts = c(allocation$label, components[i], i)
      )
      add_definition(
        raw_name = raw_name,
        role = paste0("random_", allocation_type$summary),
        parameter = parameter,
        evaluator = "allocation",
        dependencies = dependencies,
        metadata = c(weight_metadata, list(index = i)),
        block = block,
        term = allocation$label,
        component = components[i],
        fitted_scale = "unitless",
        display_scale = "unitless",
        owner_type = "variance_allocation",
        owner_name = allocation_owner,
        public_owner = allocation_public_owner,
        quantity = allocation_type$summary,
        scale_role = scale_role,
        arguments = components[i],
        source_type = if(identical(allocation_type$summary, "var_prop") &&
                         length(allocation_gate_names) == 0L){
          "identity"
        }else if(identical(allocation_type$summary, "var_prop")){
          "composite"
        }else{
          "one_to_one_transform"
        },
        source_parameter = if(identical(allocation_type$summary, "var_prop") &&
                              length(allocation_gate_names) > 0L){
          ""
        }else{
          allocation$weight_name
        },
        source_prior = if(identical(allocation_type$summary, "var_prop") &&
                          length(allocation_gate_names) > 0L){
          ""
        }else{
          allocation$weight_name
        },
        source_transform = allocation_type$summary,
        unavailable = missing_weight_sources
      )
      if(identical(.bt_random_effect_summary_allocation_target(allocation),
                   "sd_component")){
        if(component_shares){
          add_definition(
            raw_name = .bt_random_effect_summary_name(parameter, "var_prop", c(allocation$label, components[i], i)),
            role = "random_var_prop", parameter = parameter, evaluator = "allocation",
            dependencies = share_dependencies, metadata = c(weight_metadata, list(index = i)),
            block = block, term = allocation$label, component = components[i],
            fitted_scale = "unitless", display_scale = "unitless", owner_type = "variance_allocation",
            owner_name = allocation_owner, public_owner = allocation_public_owner, quantity = "var_prop",
            scale_role = scale_role, arguments = components[i], source_type = "identity",
            source_parameter = allocation$weight_name, source_prior = allocation$weight_name,
            source_transform = "var_prop", unavailable = missing_share_sources
          )
        }
        multiplier_name <- .bt_random_effect_summary_name(
          parameter = parameter,
          type = "sd_mult",
          parts = c(allocation$label, components[i], i)
        )
        add_definition(
          raw_name = multiplier_name,
          role = "random_sd_mult",
          parameter = parameter,
          evaluator = "allocation",
          dependencies = dependencies,
          metadata = c(weight_metadata, list(index = K + i)),
          block = block,
          term = allocation$label,
          component = components[i],
          fitted_scale = "unitless",
          display_scale = "unitless",
          owner_type = "variance_allocation",
          owner_name = allocation_owner,
          public_owner = allocation_public_owner,
          quantity = "sd_mult",
          scale_role = scale_role,
          arguments = components[i],
          source_type = "one_to_one_transform",
          source_parameter = allocation$weight_name,
          source_prior = allocation$weight_name,
          source_transform = "sd_mult", unavailable = missing_weight_sources
        )
      }
    }
    inclusion <- allocation$inclusion
    if(!is.null(inclusion) && length(inclusion) > 0L){
      inclusion_i <- 0L
      for(component_label in names(inclusion)){
        inclusion_i <- inclusion_i + 1L
        component_name <- .bt_random_effect_allocation_component_name(
          allocation,
          component_label
        )
        raw_name <- .bt_random_effect_summary_name(
          parameter = parameter,
          type = "inclusion",
          parts = c(allocation$label, component_label, inclusion_i)
        )
        inclusion_dependencies <- .bt_parameter_catalog_coordinates(
          coordinates,
          inclusion[[component_label]]$indicator_name
        )
        add_definition(
          raw_name = raw_name,
          role = "random_inclusion",
          parameter = parameter,
          evaluator = "allocation_inclusion",
          dependencies = inclusion_dependencies,
          metadata = c(metadata, list(index = inclusion_i)),
          block = block,
          term = allocation$label,
          component = component_name,
          fitted_scale = "unitless",
          display_scale = "unitless",
          owner_type = "variance_allocation",
          owner_name = allocation_owner,
          public_owner = allocation_public_owner,
          quantity = "inclusion",
          arguments = component_name,
          source_type = "identity",
          source_parameter = inclusion[[component_label]]$indicator_name,
          source_prior = inclusion[[component_label]]$indicator_name
        )
      }
    }
    invisible(NULL)
  }

  seen_allocations <- character()
  for(design in random_design){
    parameter <- design$parameter
    for(random_term in design$random_effects){
      block <- random_term$block_name
      group <- .bt_random_effect_summary_group_label(random_term)
      owner <- .bt_random_effect_public_name(random_term)
      public_owner <- .bt_parameter_catalog_random_public_block_owner(
        formula_design,
        parameter,
        random_term
      )
      structure <- .bt_random_effect_summary_term_structure(random_term)
      term_metadata <- list(random_term = random_term)
      external_sd <- !is.null(random_term$sd_binding) &&
        .bt_random_sd_binding_has_external_source(random_term$sd_binding) &&
        !isTRUE(random_term$sd_binding$true_allocation)
      sd_names <- unique(random_term$sd_parameter_names)
      sd_names <- sd_names[!is.na(sd_names)]
      missing_allocation_lkj <- FALSE
      if(!external_sd && length(sd_names) > 0L){
        components <- .bt_random_effect_summary_sd_components(
          random_term,
          sd_names
        )
        direct_sd <- .bt_parameter_catalog_random_sd_is_direct(
          random_term = random_term,
          parameter = parameter,
          formula_scale = formula_scale
        )
        allocation_sd <- !is.null(random_term$sd_binding) &&
          length(random_term$sd_binding$allocations) > 0L
        allocation_derived <- allocation_sd && !all(vapply(
          random_term$sd_binding$allocations,
          function(allocation) isTRUE(allocation$gate_only),
          logical(1)
        ))
        direct_source <- direct_sd && !allocation_sd
        # SD rows scaled by an allocation source missing from the map cannot
        # be evaluated; they are unavailable, as are the allocation totals.
        allocation_source_missing <- allocation_sd && any(vapply(
          random_term$sd_binding$allocations,
          .bt_parameter_catalog_allocation_source_missing,
          logical(1),
          coordinates = coordinates
        ))
        allocation_dependencies <- .bt_parameter_catalog_coordinates(
          coordinates,
          unlist(lapply(
            random_term$sd_binding$allocations,
            .bt_parameter_catalog_allocation_names
          ), use.names = FALSE)
        )
        # Allocated level SDs can also be recovered from separately monitored leaves.
        allocation <- if(allocation_sd) random_term$sd_binding$allocations[[1L]]
        component_sd <- identical(allocation$target, "sd_component") &&
          identical(allocation$scale, "mean_variance") && identical(allocation$source$shape, "scalar")
        if(component_sd){
          monitored <- coordinates$coordinate_name[coordinates$monitor_status != "unavailable"]
          bases <- .bt_parameter_catalog_allocation_weights(allocation, prior_list, monitored)
          # a redistributing parent level also reads the gates of its other
          # components (.bt_random_variance_allocation_factor_gate_names())
          required <- unique(c(allocation$source$name, .bt_random_effect_summary_allocation_gate_names(allocation),
                               .bt_parameter_factor_gate_names(allocation$parent_factors),
                               unlist(bases, use.names = FALSE)))
          allocation_source_missing <- !all(required %in% monitored)
          allocation_dependencies <- intersect(monitored, required)
        }
        # SDs that an R-squared budget owns are derived from the budget
        # coordinates (R/priors-R2-random.R), as allocated SDs are from theirs
        if(.bt_random_effect_is_R2_owned(random_term)){
          R2_sources <- .bt_R2_random_sd_sources(random_term, prior_list)
          # displayed as block SDs (the budget rows show its shares)
          allocation_sd <- TRUE
          direct_source <- FALSE
          allocation_source_missing <- !all(R2_sources %in% coordinates$coordinate_name[
            coordinates$monitor_status != "unavailable"])
          allocation_dependencies <- .bt_parameter_catalog_coordinates(coordinates, R2_sources)
        }
        correlation_source_dependencies <-
          .bt_parameter_catalog_random_correlation_sources(
            coordinates,
            random_term
          )
        if(component_sd && identical(random_term$correlation$type, "lkj")){
          L <- .bt_random_effect_cholesky_names(random_term, random_term$n_columns)
          primitives <- .bt_random_effect_lkj_primitive_names(random_term, random_term$n_columns)
          missing_allocation_lkj <- !all(primitives %in% monitored) &&
            !all(L[lower.tri(L, diag = TRUE)] %in% monitored)
        }
        # An SD of a scaled block is classified from its own persisted
        # covariance transformation, not from the coordinates the block
        # evaluator reads: it is a one-to-one transform of its coordinate when
        # it is a pure rescaling of it (see .random_sd_original_scale_laws()),
        # and a composite otherwise. An allocated SD that is a pure rescaling
        # stays a composite of its allocation coordinates, rescaled by its
        # scale (.bt_parameter_catalog_random_rescaled_composite()).
        rescaling <- if(!direct_sd){
          .random_sd_original_scale_laws(
            parameter_scale = formula_scale[[parameter]],
            prefix = parameter,
            design = .bt_formula_design_random_unscale_view(design)
          )$scale
        }else{
          stats::setNames(numeric(), character())
        }
        sd_dependencies <- if(allocation_sd){
          unique(c(
            allocation_dependencies,
            if(!direct_sd) correlation_source_dependencies else character()
          ))
        }else{
          unique(c(
            .bt_parameter_catalog_coordinates(coordinates, sd_names),
            if(!direct_sd) correlation_source_dependencies else character()
          ))
        }
        for(i in seq_along(sd_names)){
          sd_quantity <- "sd"
          # the SD of an exchangeable unit: its coordinates' selectors are refused
          unit_metadata <- .bt_parameter_catalog_unit_metadata(random_term, sd_names[i])
          sd_arguments <- .bt_random_effect_semantic_sd_arguments(
            components[i]
          )
          sd_display_arguments <-
            .bt_random_effect_semantic_sd_display_arguments(
              random_term,
              components[i]
            )
          raw_name <- .bt_random_effect_summary_name(
            parameter = parameter,
            type = "sd",
            parts = c(block, components[i])
          )
          out$suppress <- unique(c(
            out$suppress,
            intersect(sd_names[i], coordinates$coordinate_name)
          ))
          dependencies <- if(direct_source){
            .bt_parameter_catalog_coordinates(coordinates, sd_names)
          }else{
            sd_dependencies
          }
          source_coordinate <- .bt_parameter_catalog_coordinates(
            coordinates,
            sd_names[i]
          )
          sd_metadata <- c(term_metadata, list(index = i), unit_metadata)
          unavailable <- allocation_source_missing
          if(component_sd && allocation_source_missing){
            if(sd_names[i] %in% monitored && (direct_sd || sd_names[i] %in% names(rescaling))){
              dependencies <- sd_names[i]
              sd_metadata$observed_sd_scale <- if(direct_sd) 1 else unname(rescaling[[sd_names[i]]])
              unavailable <- FALSE
            }else if(all(sd_names %in% monitored)){
              dependencies <- unique(c(sd_names, correlation_source_dependencies))
              unavailable <- FALSE
              if(.bt_random_effect_summary_requires_correlation(random_term)){
                if(identical(random_term$correlation$type, "lkj")){
                  unavailable <- missing_allocation_lkj
                }else{
                  unavailable <- !length(correlation_source_dependencies)
                }
              }
            }
          }
          rescaled <- !allocation_sd && length(source_coordinate) == 1L &&
            sd_names[i] %in% names(rescaling)
          # an allocated SD whose leaf is a pure rescaling reads its
          # allocation coordinates only (its fitted SD, rescaled)
          rescaled_allocation <- allocation_sd && !allocation_source_missing &&
            sd_names[i] %in% names(rescaling)
          if(rescaled_allocation){
            dependencies <- allocation_dependencies
          }
          source_type <- if(direct_source){
            "identity"
          }else if(rescaled){
            "one_to_one_transform"
          }else{
            "composite"
          }
          source_prior <- .bt_parameter_coordinates_base(sd_names[i])
          if(!source_prior %in% names(prior_list)){
            source_prior <- ""
          }
          source_parameter <- if((direct_source || rescaled) &&
                                 length(source_coordinate) == 1L){
            source_coordinate
          }else{
            ""
          }
          source_transform <- if(direct_source) "identity" else "random_sd"
          status_source <- if((direct_source || rescaled) &&
                              length(source_coordinate) == 1L){
            source_coordinate
          }else{
            NULL
          }
          source_scale <- if(rescaled || rescaled_allocation){
            unname(rescaling[[sd_names[i]]])
          }else{
            NA_real_
          }
          add_definition(
            raw_name = raw_name,
            role = "random_sd",
            parameter = parameter,
            evaluator = "sd",
            dependencies = dependencies,
            metadata = sd_metadata,
            block = block,
            term = block,
            component = components[i],
            owner_type = "random_block",
            owner_name = owner,
            public_owner = public_owner,
            quantity = sd_quantity,
            arguments = sd_arguments,
            display_arguments = sd_display_arguments,
            source_type = source_type,
            source_parameter = source_parameter,
            source_prior = source_prior,
            source_transform = source_transform,
            source_scale = source_scale,
            allocation_derived = allocation_derived,
            status_source = status_source,
            unavailable = unavailable
          )
          var_name <- .bt_random_effect_summary_name(
            parameter = parameter,
            type = "var",
            parts = c(block, components[i])
          )
          add_definition(
            raw_name = var_name,
            role = "random_var",
            parameter = parameter,
            evaluator = "sd_variance",
            dependencies = dependencies,
            metadata = sd_metadata,
            block = block,
            term = block,
            component = components[i],
            owner_type = "random_block",
            owner_name = owner,
            public_owner = public_owner,
            quantity = "var",
            arguments = sd_arguments,
            display_arguments = sd_display_arguments,
            # var = sd^2 is one-to-one exactly when sd is; a scaled SD
            # (sd = s * source) gives var = (s * source)^2.
            source_type = if(direct_source ||
                             identical(source_type, "one_to_one_transform")){
              "one_to_one_transform"
            }else{
              "composite"
            },
            source_parameter = if(direct_source ||
                                  identical(source_type, "one_to_one_transform")){
              source_parameter
            }else{
              ""
            },
            source_prior = source_prior,
            source_transform = if(rescaled_allocation || (!direct_source &&
                                  identical(source_type, "one_to_one_transform"))){
              "random_var"
            }else{
              "square"
            },
            source_scale = if(rescaled_allocation || (!direct_source &&
                              identical(source_type, "one_to_one_transform"))){
              source_scale
            }else{
              NA_real_
            },
            allocation_derived = allocation_derived,
            status_source = status_source,
            unavailable = unavailable
          )
        }
      }

      inclusion_names <- .bt_random_effect_summary_inclusion_prior_names(
        random_term,
        prior_list
      )
      inclusion_i <- 0L
      for(prior_name in inclusion_names){
        prior <- prior_list[[prior_name]]
        prior_components <- attr(prior, "components", exact = TRUE)
        summary_components <- if(is.prior.spike_and_slab(prior)){
          "alternative"
        }else{
          unique(prior_components)
        }
        for(summary_component in summary_components){
          inclusion_i <- inclusion_i + 1L
          parts <- c(block, .bt_random_effect_summary_safe_label(prior_name))
          if(!is.prior.spike_and_slab(prior)){
            parts <- c(parts, summary_component)
          }
          raw_name <- .bt_random_effect_summary_name(
            parameter = parameter,
            type = "inclusion",
            parts = parts
          )
          effect_parameter <- .bt_random_effect_summary_inclusion_argument(
            random_term,
            prior_name
          )
          argument <- if(is.prior.spike_and_slab(prior)){
            effect_parameter
          }else{
            paste0(effect_parameter, "[", summary_component, "]")
          }
          add_definition(
            raw_name = raw_name,
            role = "random_inclusion",
            parameter = parameter,
            evaluator = "inclusion",
            dependencies = .bt_parameter_catalog_coordinates(
              coordinates,
              paste0(prior_name, "_indicator")
            ),
            metadata = c(term_metadata, list(index = inclusion_i)),
            block = block,
            term = block,
            component = summary_component,
            fitted_scale = "unitless",
            display_scale = "unitless",
            owner_type = "random_block",
            owner_name = owner,
            public_owner = public_owner,
            quantity = "inclusion",
            arguments = argument,
            source_type = "identity",
            source_parameter = paste0(prior_name, "_indicator"),
            source_prior = prior_name
          )
        }
      }

      correlation <- .bt_random_effect_correlation_metadata(
        random_term,
        structure = structure,
        context = "Parameter catalog"
      )
      if(!is.null(correlation) && identical(correlation$type, "rho")){
        raw_name <- .bt_random_effect_summary_name(
          parameter = parameter,
          type = "cor",
          parts = block
        )
        rho_scale <- .bt_random_effect_rho_scale_metadata(
          correlation,
          random_term,
          context = "Parameter catalog"
        )
        source_parameter <- if(identical(rho_scale, "rho")){
          correlation$rho_name
        }else{
          correlation$sample_name
        }
        dependencies <- .bt_parameter_catalog_coordinates(
          coordinates,
          c(correlation$rho_name, correlation$sample_name)
        )
        out$suppress <- unique(c(out$suppress, dependencies))
        rho_metadata <- term_metadata
        rho_metadata$R2_rho <- .bt_R2_structured_rho_state(random_term)
        dependencies <- c(dependencies, rho_metadata$R2_rho$gates)
        source_prior <- correlation$prior_name
        if(is.null(source_prior) || length(source_prior) != 1L ||
           is.na(source_prior) || !source_prior %in% names(prior_list)){
          source_prior <- .bt_parameter_coordinates_base(source_parameter)
        }
        if(!source_prior %in% names(prior_list)){
          source_prior <- ""
        }
        add_definition(
          raw_name = raw_name,
          role = "random_correlation",
          parameter = parameter,
          evaluator = "rho",
          dependencies = dependencies,
          metadata = rho_metadata,
          block = block,
          term = block,
          fitted_scale = "fitted_covariance",
          display_scale = "unitless",
          owner_type = "random_block",
          owner_name = owner,
          public_owner = public_owner,
          quantity = "cor",
          source_type = if(identical(rho_scale, "rho")){
            "identity"
          }else{
            "one_to_one_transform"
          },
          source_parameter = source_parameter,
          source_prior = source_prior,
          source_transform = if(identical(rho_scale, "rho")){
            "identity"
          }else{
            rho_scale
          }
        )
      }
      if(!is.null(correlation) && identical(correlation$type, "lkj") &&
         random_term$n_columns > 1L){
        correlation_rows <- .bt_random_effect_correlation_rows(random_term)
        scaled_correlation <- !.bt_parameter_catalog_random_sd_is_direct(
          random_term = random_term,
          parameter = parameter,
          formula_scale = formula_scale
        )
        correlation_suppress <- .bt_parameter_catalog_random_block_dependencies(
          coordinates,
          formula_parameter = parameter,
          random_block = block,
          roles = c("random_sd", "random_correlation")
        )
        # A correlation is undefined on draws where an SD of its pair is zero,
        # scaled block or not, so its recipe reads the SD (and allocation)
        # coordinates that establish the definedness next to the primitives.
        correlation_dependencies <- unique(c(
          .bt_parameter_catalog_random_correlation_sources(
            coordinates,
            random_term
          ),
          .bt_parameter_catalog_coordinates(coordinates, sd_names),
          .bt_parameter_catalog_coordinates(
            coordinates,
            unlist(lapply(
              random_term$sd_binding$allocations,
              .bt_parameter_catalog_allocation_names
            ), use.names = FALSE)
          ),
          # the original-scale correlations of a column that combines columns
          # of different multipliers read the effective covariance
          # (.apply_random_sd_column_unscale())
          if(scaled_correlation && length(unique(lapply(random_term$sd_multiply_by, function(m){
            if(is.null(m)) 1 else m
          }))) > 1L){
            .bt_parameter_catalog_coordinates(
              coordinates,
              .bt_random_effect_sd_multiplier_parameters(random_term)
            )
          },
          # the monitored rows of the row-indexed source of a block with an
          # external SD source, which decide where its original-scale
          # correlations are defined unless the source is declared positive
          # (.random_sd_external_relative_sd()); the extraction reads them
          # where present (.bt_parameter_draw_present_dependencies())
          if(scaled_correlation && .bt_random_effect_external_sd_block(random_term) &&
             .bt_random_sd_binding_has_row_external_source(random_term$sd_binding)){
            intersect(
              .bt_parameter_catalog_coordinates(coordinates, random_term$sd_binding$source$name),
              coordinates$coordinate_name[coordinates$monitor_status != "unavailable"]
            )
          }
        ))
        out$suppress <- unique(c(out$suppress, correlation_suppress))
        for(i in seq_along(correlation_rows)){
          row <- correlation_rows[[i]]
          pair <- row$parts
          # in a two-column block, a pair or level-cell correlation is its
          # primitive's partial correlation 2u - 1 times the sign of the cell
          # weight; a multiple correlation is its absolute value
          one_to_one <- random_term$n_columns == 2L && !scaled_correlation &&
            length(correlation$primitive_names) == 1L &&
            !identical(row$type, "total")
          raw_name <- .bt_random_effect_summary_name(
            parameter = parameter,
            type = row$quantity,
            parts = c(block, pair)
          )
          add_definition(
            raw_name = raw_name,
            role = "random_correlation",
            parameter = parameter,
            evaluator = "correlation",
            dependencies = correlation_dependencies,
            unavailable = missing_allocation_lkj,
            metadata = c(
              term_metadata,
              list(index = i),
              if(identical(row$type, "total")) list(unit_dimension = row$k)
            ),
            block = block,
            term = block,
            component = row$label,
            fitted_scale = "fitted_covariance",
            display_scale = "unitless",
            owner_type = "random_block",
            owner_name = owner,
            public_owner = public_owner,
            quantity = row$quantity,
            arguments = pair,
            source_type = if(one_to_one){
              "one_to_one_transform"
            }else{
              "composite"
            },
            source_parameter = if(one_to_one){
              correlation$primitive_names
            }else{
              ""
            },
            source_transform = if(one_to_one) "lkj2" else "lkj",
            # the sign of a level cell (a pair is the partial correlation itself)
            source_scale = if(one_to_one && identical(row$type, "level")){
              sign(prod(vapply(row$elements, `[[`, numeric(1), "weights")))
            }else{
              NA_real_
            }
          )
        }
      }

      allocations <- if(is.null(random_term$sd_binding)){
        list()
      }else{
        random_term$sd_binding$allocations
      }
      for(allocation in allocations){
        allocation_key <- paste(parameter, allocation$label, sep = "::")
        if(!allocation_key %in% seen_allocations){
          add_allocation(allocation, parameter, random_term)
          seen_allocations <- c(seen_allocations, allocation_key)
        }
      }
    }
    for(allocation in design$random_allocations){
      allocation_key <- paste(parameter, allocation$label, sep = "::")
      if(!allocation_key %in% seen_allocations){
        add_allocation(allocation, parameter)
        seen_allocations <- c(seen_allocations, allocation_key)
      }
    }
  }

  if(length(rows) > 0L){
    out$derived <- do.call(rbind, rows)
    rownames(out$derived) <- NULL
    allocation_rows <- which(
      out$derived$owner_type == "variance_allocation"
    )
    allocation_labels <- vapply(allocation_rows, function(i){
      key <- out$derived$extraction_key[[i]]
      if(!is.character(key$allocation_label) ||
         length(key$allocation_label) != 1L ||
         is.na(key$allocation_label) || !nzchar(key$allocation_label)){
        .bt_stop_refit_required(
          "Parameter catalog variance-allocation metadata require one non-empty allocation label. Refit the model with this version of BayesTools."
        )
      }
      key$allocation_label
    }, character(1))
    # Allocation labels are unique only within one formula parameter.
    allocation_parameters <- out$derived$formula_parameter[allocation_rows]
    allocation_owner_key <- function(parameter, label){
      .bt_random_group_tuple_key(c(parameter, label))
    }
    allocation_keys <- vapply(seq_along(allocation_rows), function(row_i){
      allocation_owner_key(
        allocation_parameters[row_i],
        allocation_labels[row_i]
      )
    }, character(1))
    allocation_owners <- unique(allocation_keys)
    allocation_sd_ids <- stats::setNames(rep("", length(allocation_owners)),
                                          allocation_owners)
    for(owner in allocation_owners){
      candidates <- allocation_rows[
        allocation_keys == owner &
          out$derived$quantity[allocation_rows] %in% c("sd_total", "sd_common")
      ]
      if(length(candidates) == 1L){
        allocation_sd_ids[[owner]] <- out$derived$quantity_id[candidates]
      }
    }
    for(row_i in seq_along(allocation_rows)){
      i <- allocation_rows[row_i]
      owner <- allocation_keys[row_i]
      if(!out$derived$quantity[i] %in% c("sd_total", "sd_common")){
        out$derived$parent_quantity_id[i] <- allocation_sd_ids[[owner]]
        next
      }
      key <- out$derived$extraction_key[[i]]
      parent <- key$parent_allocation
      if(is.character(parent) && length(parent) == 1L && nzchar(parent)){
        parent_owner <- allocation_owner_key(allocation_parameters[row_i], parent)
        if(parent_owner %in% names(allocation_sd_ids)){
          out$derived$parent_quantity_id[i] <- allocation_sd_ids[[parent_owner]]
        }
      }
    }
  }
  out
}

.bt_build_parameter_catalog <- function(coordinates, prior_list = NULL,
                                        formula_design = NULL,
                                        formula_scale = NULL){

  .bt_validate_parameter_coordinates(coordinates)
  derived <- .bt_parameter_catalog_derived_coordinates(
    coordinates = coordinates,
    prior_list = prior_list
  )
  factor_map <- .bt_parameter_catalog_factor_map(
    coordinates = coordinates,
    prior_list = prior_list,
    derived = derived
  )
  random_map <- .bt_parameter_catalog_random_definitions(
    coordinates = coordinates,
    prior_list = prior_list,
    formula_design = formula_design,
    formula_scale = formula_scale
  )
  base <- .bt_parameter_catalog_coordinate_quantities(
    coordinates = coordinates,
    suppress = c(random_map$suppress, factor_map$coordinates),
    derived = derived,
    prior_list = prior_list,
    formula_design = formula_design
  )
  quantities <- rbind(
    base, factor_map$quantities, random_map$derived,
    .bt_ordered_share_quantities(coordinates, prior_list),
    .bt_R2_share_quantities(coordinates, prior_list)
  )
  rownames(quantities) <- NULL
  quantities <- .bt_R2_register_catalog_owners(quantities, prior_list)
  quantities <- .bt_parameter_catalog_add_support(
    quantities     = quantities,
    prior_list     = prior_list,
    formula_design = formula_design,
    formula_scale  = formula_scale
  )
  aliases <- .bt_parameter_catalog_aliases(
    quantities,
    formula_design,
    formula_scale = formula_scale,
    legacy_parts = .bt_ordered_legacy_label_parts(prior_list)
  )
  .bt_parameter_catalog_new(quantities, aliases,
    .bt_build_parameter_relationships(quantities, formula_design, prior_list, formula_scale))
}

# Exact support and definedness of the catalog quantities, declared when the
# catalog is built from the prior provenance of the quantities' source
# coordinates (never from draws). A support that is not derivable is NULL.
.bt_parameter_catalog_add_support <- function(quantities, prior_list,
                                              formula_design = NULL,
                                              formula_scale = NULL){

  if(nrow(quantities) == 0L){
    return(quantities)
  }
  # What the quantities of one catalog share is computed once here: the
  # prior list without 'multiply_by' and the columns its priors own.
  object <- structure(
    list(),
    prior_list     = prior_list,
    formula_design = formula_design,
    formula_scale  = formula_scale,
    linear_support = .bt_parameter_catalog_linear_support_context(prior_list),
    # the unscale matrix of each random-effect block, built once on first use
    unscale_cache  = new.env(parent = emptyenv())
  )
  rows <- .bt_parameter_catalog_rows(quantities)
  quantities$support <- I(lapply(rows, function(row){
    .bt_parameter_catalog_quantity_support(object = object, quantity = row)
  }))
  quantities$definedness <- vapply(rows, function(row){
    .bt_parameter_catalog_quantity_definedness(object = object, quantity = row)
  }, character(1))
  quantities
}

# The quantities table of one-row quantity tables (from
# .bt_parameter_catalog_quantity()), which is the rbind() of the rows without
# its per-row cost: every column of the schema is concatenated once.
.bt_parameter_catalog_bind_quantities <- function(rows){

  columns <- lapply(.bt_parameter_catalog_quantity_columns, function(name){
    values <- lapply(rows, .subset2, name)
    if(is.list(values[[1L]])){
      # list columns hold one element per row and are marked as I()
      I(do.call(c, lapply(values, unclass)))
    }else{
      unlist(values, use.names = FALSE)
    }
  })
  names(columns) <- .bt_parameter_catalog_quantity_columns

  structure(
    columns,
    row.names = .set_row_names(length(rows)),
    class = "data.frame"
  )
}

# The rows of a quantities table as lists with the value of every column, read
# as the fields of a one-row table ('$field', '[[1L]]' of a list column)
# without subsetting the data frame row by row.
.bt_parameter_catalog_rows <- function(quantities){

  columns <- unclass(quantities)
  lapply(seq_len(nrow(quantities)), function(i){
    lapply(columns, function(column) column[i])
  })
}

.bt_parameter_catalog_quantity_support <- function(object, quantity){

  if(identical(quantity$status, "unavailable")){
    return(NULL)
  }
  if(identical(quantity$status, "structural")){
    return(.posterior_support_point(quantity$fixed_value, source = "catalog"))
  }
  key <- quantity$extraction_key[[1L]]
  # the full-model R-squared of a budget without a core has the support of
  # its total
  if(identical(key$type, "R2_full")){
    return(.bt_parameter_catalog_quantity_support(object, .bt_R2_full_alias_total_quantity(quantity)))
  }
  # the supports of the quantities of R-squared budgets are structural (no
  # configuration of a gated budget is enumerated)
  R2_support <- .bt_R2_quantity_support(object, key)
  if(!is.null(R2_support)){
    return(R2_support)
  }
  if(key$type %in% c("R2_share", "R2_marginal")){
    return(.posterior_support_new(c(0, 1), source = "catalog", type = "interval"))
  }
  if(identical(key$type, "ordered_allocation") || identical(key$type, "coordinate")){
    ordered <- .bt_ordered_quantity_support(object, key)
    if(!is.null(ordered)){
      return(ordered)
    }
  }
  if(key$type %in% c("coordinate", "factor_level")){
    weights <- if(identical(key$type, "coordinate")){
      rep(1, length(key$dependencies))
    }else{
      key$weights
    }
    return(.bt_parameter_catalog_linear_support(
      prior_list = attr(object, "prior_list", exact = TRUE),
      weights    = stats::setNames(as.numeric(weights), key$dependencies),
      context    = attr(object, "linear_support", exact = TRUE)
    ))
  }
  if(!identical(key$type, "random_summary")){
    return(NULL)
  }

  # one-to-one quantities: the source prior's support mapped by the transform
  # (an inclusion indicator is 0 or 1, whatever prior its source names)
  if(key$source_type %in% c("identity", "one_to_one_transform") &&
     !identical(quantity$quantity, "inclusion")){
    source_support <- .bt_parameter_catalog_source_support(object, key)
    transform <- .bt_parameter_transform_from_quantity(object, quantity)
    if(!is.null(source_support) && !is.null(transform)){
      return(.bt_parameter_catalog_transform_support(source_support, transform))
    }
  }

  .bt_parameter_catalog_random_support(object, quantity, key)
}

# Support of a linear combination of fitted coordinates under their priors
# (a coefficient's 'multiply_by' scales only its linear-predictor
# contribution); NULL when a coordinate has no owning prior.
.bt_parameter_catalog_linear_support <- function(prior_list, weights,
                                                 context = NULL){

  if(!is.list(prior_list) || length(prior_list) == 0L || length(weights) == 0L){
    return(NULL)
  }
  if(is.null(context)){
    context <- .bt_parameter_catalog_linear_support_context(prior_list)
  }
  if(!all(names(weights) %in% context$owned)){
    return(NULL)
  }
  .posterior_support_from_prior_list_weights(context$prior_list, weights, source = "catalog")
}

# The linear-support context of the prior list of 'object': the one the catalog
# builder shares among its quantities, or computed for the object alone.
.bt_parameter_catalog_object_linear_support <- function(object){

  context <- attr(object, "linear_support", exact = TRUE)
  if(is.null(context)){
    context <- .bt_parameter_catalog_linear_support_context(
      attr(object, "prior_list", exact = TRUE)
    )
  }

  context
}

# The prior list of the linear supports without 'multiply_by', and the columns
# its single priors own.
.bt_parameter_catalog_linear_support_context <- function(prior_list){

  if(!is.list(prior_list) || length(prior_list) == 0L){
    return(NULL)
  }
  prior_list <- .marginal_posterior_strip_multiply_by(prior_list)
  columns <- lapply(names(prior_list), function(parameter){
    if(!is.prior(prior_list[[parameter]])){
      return(NULL)
    }
    .prior_linear_prior_columns(parameter, prior_list[[parameter]])
  })
  owned <- unlist(columns, use.names = FALSE)

  list(
    prior_list = prior_list,
    owned      = owned,
    # the prior that owns each of the columns
    owner      = stats::setNames(rep(names(prior_list), lengths(columns)), owned)
  )
}

# Support of the source prior of a one-to-one random-effect quantity: the
# named prior, or the Beta(eta, eta) of an LKJ pairwise correlation.
.bt_parameter_catalog_source_support <- function(object, key){

  prior_list <- attr(object, "prior_list", exact = TRUE)
  if(nzchar(key$source_prior) && key$source_prior %in% names(prior_list)){
    source_prior <- prior_list[[key$source_prior]]
    if(is.prior.simplex(source_prior)){
      # a Dirichlet weight lies in (0, 1)
      return(.posterior_support_new(c(0, 1), source = "catalog", type = "interval"))
    }
    if(!is.prior(source_prior)){
      return(NULL)
    }
    # the source coordinate under its prior, also when the prior has several
    # coordinates (the SDs of the levels of a factor term): the route of the
    # coordinate quantities
    context <- .bt_parameter_catalog_object_linear_support(object)
    if(nzchar(key$source_parameter) && key$source_parameter %in% context$owned){
      return(.bt_parameter_catalog_linear_support(
        prior_list = prior_list,
        weights    = stats::setNames(1, key$source_parameter),
        context    = context
      ))
    }
    if(.prior_linear_prior_dimension(source_prior) != 1L){
      return(NULL)
    }
    return(.posterior_support_from_prior(source_prior, source = "catalog"))
  }
  if(identical(key$source_transform, "lkj2")){
    return(.posterior_support_new(c(0, 1), source = "catalog", type = "interval"))
  }

  NULL
}

# A support mapped by a monotone transform descriptor (parameter_transform()).
.bt_parameter_catalog_transform_support <- function(support, transform){

  map <- function(values){
    if(length(values) == 0L){
      return(values)
    }
    parameter_transform_forward(values, transform)
  }
  if(identical(transform$type, "square") && support$bounds[1L] < 0){
    # a square is monotone only on a nonnegative source
    return(NULL)
  }
  bounds <- map(support$bounds)
  points <- map(support$points)
  if(anyNA(bounds) || anyNA(points)){
    return(NULL)
  }

  .posterior_support_new(
    bounds = range(bounds),
    points = points,
    exact  = support$exact,
    source = "catalog",
    type   = support$type
  )
}

# Supports of composite random-effect quantities: correlations lie in
# [-1, 1], variance shares in [0, 1], multipliers between zero and the
# allocation scale, and inclusion indicators at 0 and 1. Composite SDs and
# variances are nonnegative; their hull [0, Inf) is exact only when every
# scale prior is supported on [0, Inf). A quantity whose allocation chain has
# inclusion gates, or whose scale prior has a point component, has point
# masses: the support lists the atoms of the quantity's own prior density
# (.bt_parameter_prior_density_random_summary()) as points of a mixed support.
# Where the atom route derives none (an external SD source without a
# BayesTools prior, a composite SD outside its allocation component, a total or
# allocation without a structural density) but the chain has an inclusion gate
# or a point component in a scale prior, the quantity has point masses that the
# catalog cannot place: its support is the hull declared inexact, never an
# exact atomless interval.
.bt_parameter_catalog_random_support <- function(object, quantity, key){

  support <- .bt_parameter_catalog_random_hull(object, quantity, key)
  if(is.null(support) || identical(quantity$quantity, "inclusion")){
    return(support)
  }
  atoms <- .bt_parameter_prior_density_random_summary(
    object      = object,
    quantity    = quantity,
    key         = key,
    n_grid      = NA_integer_,
    tail_prob   = NA_real_,
    atoms_only  = TRUE
  )
  if(is.null(atoms) &&
     .bt_parameter_catalog_random_chain_has_atoms(object, quantity, key)){
    return(.posterior_support_new(
      bounds = support$bounds,
      exact  = FALSE,
      source = "catalog",
      type   = "interval"
    ))
  }
  if(length(atoms) == 0L){
    return(support)
  }

  .posterior_support_new(
    bounds = support$bounds,
    points = atoms,
    exact  = support$exact,
    source = "catalog",
    type   = "mixed"
  )
}

.bt_parameter_catalog_random_hull <- function(object, quantity, key){

  interval <- function(lower, upper, exact = TRUE){
    .posterior_support_new(c(lower, upper), exact = exact, source = "catalog",
                           type = "interval")
  }
  switch(
    quantity$quantity,
    "cor"       = interval(-1, 1),
    "cor_total" = interval(0, 1),
    "var_prop"  = interval(0, 1),
    "inclusion" = .posterior_support_new(c(0, 1), points = c(0, 1), source = "catalog",
                                         type = "points"),
    "var_mult"  = ,
    "sd_mult"   = {
      scale <- .bt_parameter_catalog_allocation_variance_scale(object, key)
      if(is.null(scale)){
        NULL
      }else if(identical(quantity$quantity, "var_mult")){
        interval(0, scale)
      }else{
        interval(0, sqrt(scale))
      }
    },
    "sd"        = ,
    "var"       = ,
    "sd_total"  = ,
    "var_total" = ,
    "sd_common" = ,
    "var_common" = interval(
      0, Inf,
      exact = .bt_parameter_catalog_unbounded_scale(object, key)
    ),
    NULL
  )
}

# The variance scale of an allocation's multipliers: the number of targets
# for mean-variance allocations, 1 for total-variance allocations.
.bt_parameter_catalog_allocation_variance_scale <- function(object, key){

  random_term <- if(nzchar(key$random_block)){
    .bt_parameter_catalog_find_random_term(object, key)
  }else{
    NULL
  }
  allocation <- .bt_parameter_catalog_find_allocation(object, key, random_term)
  if(is.null(allocation)){
    return(NULL)
  }
  scale <- .bt_random_effect_allocation_scale_metadata(
    allocation,
    context = "Parameter catalog support"
  )
  if(identical(scale, "mean_variance")){
    return(as.numeric(.bt_random_effect_summary_allocation_n_targets(
      allocation,
      K = allocation$n_targets
    )))
  }
  1
}

# Whether a random-effect quantity can have point masses: an inclusion gate
# among its dependencies (the gates of its allocation chain, except a gate that
# is always on), or a point component in a scale prior that owns them. The SDs,
# variances, totals and variance shares are asked, and the original-scale
# correlations of a scaled block; the fitted-scale correlations, multipliers
# and indicators have none.
.bt_parameter_catalog_random_chain_has_atoms <- function(object, quantity, key){

  if(quantity$quantity %in% c("cor", "cor_total")){
    # A correlation has atoms only on the original scale of a scaled block: where
    # an SD is zero, the original-scale pair of coefficients that share the
    # other fitted coefficient are perfectly correlated (the fitted-scale
    # correlation is undefined there, not atomic).
    random_term <- .bt_parameter_catalog_find_random_term(object, key)
    if(.bt_parameter_catalog_random_sd_is_direct(
      random_term   = random_term,
      parameter     = key$formula_parameter,
      formula_scale = attr(object, "formula_scale", exact = TRUE)
    )){
      return(FALSE)
    }
  }else if(!quantity$quantity %in% c("sd", "var", "sd_total", "var_total",
                                     "sd_common", "var_common", "var_prop")){
    return(FALSE)
  }
  prior_list <- attr(object, "prior_list", exact = TRUE)
  gated <- vapply(prior_list, function(prior){
    indicator <- attr(prior, "random_allocation_indicator", exact = TRUE)
    is.character(indicator) && length(indicator) == 1L &&
      indicator %in% key$dependencies &&
      !isTRUE(.bt_parameter_prior_density_inclusion_probability(prior) >= 1)
  }, logical(1))
  if(any(gated)){
    return(TRUE)
  }
  context <- .bt_parameter_catalog_object_linear_support(object)
  owners <- unique(unname(context$owner[
    .bt_parameter_catalog_scale_dependencies(object, key)
  ]))
  any(vapply(context$prior_list[owners], .bt_parameter_catalog_prior_has_point,
             logical(1)))
}

# Whether a prior has a point (spike) component of positive probability.
.bt_parameter_catalog_prior_has_point <- function(prior){

  if(!is.prior(prior)){
    return(FALSE)
  }
  if(is.prior.point(prior)){
    return(TRUE)
  }
  if(!is.prior.mixture(prior) && !is.prior.spike_and_slab(prior)){
    return(FALSE)
  }
  components <- seq_along(prior)
  weights <- .prior_density_ordinate_mixture_weights(prior)
  if(!is.null(weights)){
    components <- which(weights > 0)
  }
  any(vapply(components, function(i){
    .bt_parameter_catalog_prior_has_point(prior[[i]])
  }, logical(1)))
}

# The dependencies of a random-effect quantity that are coordinates of scale
# priors: those owned by a prior that is neither a simplex (allocation weights)
# nor discrete.
.bt_parameter_catalog_scale_dependencies <- function(object, key){

  context <- .bt_parameter_catalog_object_linear_support(object)
  # each dependency is a coordinate of its owning prior (the SD of a factor
  # level is one coordinate of the prior of the term); only scale priors count
  owners <- unname(context$owner[key$dependencies])
  scale <- !is.na(owners) & vapply(owners, function(owner){
    !is.na(owner) && {
      prior <- context$prior_list[[owner]]
      !is.prior.simplex(prior) && !is.prior.discrete(prior)
    }
  }, logical(1))
  key$dependencies[scale]
}

# The scale dependencies that one SD (or variance) of a random-effect block
# actually reads. The dependencies of a composite SD list every SD coordinate of
# the block evaluator, but the SD of a reported coefficient is a combination of
# the SDs of the fitted coefficients in its row of the unscale matrix only (the
# intercept SD of a block with a scaled predictor reads the intercept and slope
# SDs, not the SDs of an unrelated factor term). Other dependencies (the
# coordinates of correlation or allocation priors) are kept, as are all of them
# where the row cannot be identified from the persisted block.
.bt_parameter_catalog_own_scale_dependencies <- function(object, key){

  dependencies <- .bt_parameter_catalog_scale_dependencies(object, key)
  if(!key$evaluator %in% c("sd", "sd_variance") || !nzchar(key$random_block) ||
     length(dependencies) == 0L){
    return(dependencies)
  }
  random_term <- .bt_parameter_catalog_find_random_term(object, key)
  sd_names <- random_term$sd_parameter_names
  K <- random_term$n_columns
  if(length(sd_names) != K || anyNA(sd_names) || anyDuplicated(sd_names) ||
     length(key$index) != 1L || !key$index %in% seq_len(K)){
    return(dependencies)
  }
  unscale <- .bt_parameter_catalog_block_unscale_matrix(
    object      = object,
    random_term = random_term,
    parameter   = key$formula_parameter
  )
  if(!is.matrix(unscale) || !identical(dim(unscale), c(K, K))){
    return(dependencies)
  }
  own <- sd_names[.random_sd_unscale_row_nonzero(unscale[key$index, ])]
  dependencies[!dependencies %in% sd_names | dependencies %in% own]
}

# The unscale matrix of a random-effect block
# (.bt_parameter_prior_density_random_unscale_matrix()). While the catalog
# support is built, the object carries a cache so that the matrix is built once
# per block and read row by row for each of its SDs and variances; elsewhere it
# is built on every call.
.bt_parameter_catalog_block_unscale_matrix <- function(object, random_term,
                                                       parameter){

  cache <- attr(object, "unscale_cache", exact = TRUE)
  if(!is.environment(cache)){
    return(.bt_parameter_prior_density_random_unscale_matrix(
      object      = object,
      random_term = random_term,
      parameter   = parameter
    ))
  }
  id <- paste(parameter, random_term$block_name, sep = "\r")
  if(!exists(id, envir = cache, inherits = FALSE)){
    # a block without a column-wise map (NULL) is stored as well
    assign(id, list(.bt_parameter_prior_density_random_unscale_matrix(
      object      = object,
      random_term = random_term,
      parameter   = parameter
    )), envir = cache)
  }

  get(id, envir = cache, inherits = FALSE)[[1L]]
}

# Whether the scale priors a composite random-effect SD or variance reads
# (.bt_parameter_catalog_own_scale_dependencies()) are all supported on
# [0, Inf): a composite SD is positively homogeneous in the scales, so it then
# reaches every value in (0, Inf). A scale bounded away from zero can bound the
# composite away from zero as well (e.g. the original-scale intercept SD
# sqrt(sd_0^2 + c^2 sd_1^2) of a scaled predictor), and a scale bounded above
# bounds it above, so the hull is then not exact.
.bt_parameter_catalog_unbounded_scale <- function(object, key){

  prior_list <- attr(object, "prior_list", exact = TRUE)
  context <- .bt_parameter_catalog_object_linear_support(object)
  coordinates <- .bt_parameter_catalog_own_scale_dependencies(object, key)
  if(length(coordinates) == 0L){
    return(FALSE)
  }
  all(vapply(coordinates, function(coordinate){
    support <- .bt_parameter_catalog_linear_support(
      prior_list = prior_list,
      weights    = stats::setNames(1, coordinate),
      context    = context
    )
    !is.null(support) && isTRUE(support$exact) && support$bounds[1L] == 0 &&
      is.infinite(support$bounds[2L])
  }, logical(1)))
}

# Draws where a catalog quantity is defined: original-scale correlations are
# undefined where an SD is zero, and variance shares of gated total-variance
# allocations where no component is active.
.bt_parameter_catalog_quantity_definedness <- function(object, quantity){

  key <- quantity$extraction_key[[1L]]
  # the share of a gated term is undefined where the term is closed (under
  # either gate_action)
  if(identical(key$type, "R2_share")){
    priors <- attr(object, "prior_list", exact = TRUE)
    split <- priors[[key$total]]$split
    if(!is.null(split) && is.null(key$simplex)){
      rows <- split$leaves$unit %in% key$units & split$leaves$active
      return(if(!is.null(split$indicator) || all(split$leaves$gate[rows] > 0L)) "term_included" else "always")
    }
    prior <- priors[[key$term]]
    if(.bt_R2_term_has_core(prior) && !is.null(.bt_R2_term_open_column(prior)) &&
       .bt_R2_term_can_close(prior)){
      return("term_included")
    }
    return("always")
  }
  if(!identical(key$type, "random_summary")){
    return("always")
  }
  if(identical(key$evaluator, "correlation")){
    return(if(identical(quantity$quantity, "cor_total")) "multiple_correlation" else "correlation")
  }
  if(!is.null(key$R2_rho)) return("correlation")
  if(identical(key$evaluator, "allocation") &&
     identical(quantity$quantity, "var_prop")){
    random_term <- if(nzchar(key$random_block)){
      .bt_parameter_catalog_find_random_term(object, key)
    }else{
      NULL
    }
    allocation <- .bt_parameter_catalog_find_allocation(object, key, random_term)
    if(identical(quantity$scale_role, "common")) return("positive_block_variance")
    if(!is.null(allocation) &&
       identical(.bt_random_effect_allocation_scale_metadata(
         allocation,
         context = "Parameter catalog definedness"
       ), "total_variance") &&
       length(.bt_random_effect_summary_allocation_gate_names(allocation)) > 0L){
      return("allocation_active")
    }
  }

  "always"
}

.bt_parameter_catalog_valid_native_key <- function(key, quantity){

  if(identical(key$type, "coordinate")){
    return(
      length(key$dependencies) == 1L &&
        identical(key$dependencies, quantity$canonical_name)
    )
  }
  if(identical(key$type, "factor_level")){
    return(
      is.numeric(key$weights) && !anyNA(key$weights) &&
        all(is.finite(key$weights)) &&
        length(key$weights) == length(key$dependencies)
    )
  }
  if(identical(key$type, "R2_share")){
    return(.bt_parameter_catalog_valid_R2_share_key(key))
  }
  if(identical(key$type, "R2_part")){
    return(.bt_parameter_catalog_valid_R2_part_key(key))
  }
  if(identical(key$type, "R2_marginal")){
    return(.bt_parameter_catalog_valid_R2_marginal_key(key))
  }
  if(identical(key$type, "R2_open")){
    return(.bt_parameter_catalog_valid_R2_open_key(key))
  }
  if(identical(key$type, "R2_full")){
    return(.bt_parameter_catalog_valid_R2_full_key(key))
  }
  if(identical(key$type, "ordered_allocation")){
    return(
      length(key$dependencies) >= 2L &&
        is.character(key$parameter) && length(key$parameter) == 1L &&
        !is.na(key$parameter) && nzchar(key$parameter) &&
        is.character(key$allocation_key) && length(key$allocation_key) == 1L &&
        !is.na(key$allocation_key) && nzchar(key$allocation_key) &&
        is.numeric(key$index) && length(key$index) == 1L &&
        !is.na(key$index) && key$index == as.integer(key$index) &&
        key$index >= 1L && key$index <= length(key$dependencies)
    )
  }
  if(!identical(key$type, "random_summary")){
    return(FALSE)
  }
  scalar_character <- function(value, allow_empty = FALSE){
    is.character(value) && length(value) == 1L && !is.na(value) &&
      (allow_empty || nzchar(value))
  }
  evaluators <- c(
    "allocation_sd", "allocation_var", "sd", "sd_variance", "inclusion",
    "rho", "correlation",
    "allocation", "allocation_inclusion"
  )
  if(!scalar_character(key$evaluator) ||
     !key$evaluator %in% evaluators ||
     !scalar_character(key$formula_parameter, allow_empty = TRUE) ||
     !scalar_character(key$random_block, allow_empty = TRUE) ||
     !scalar_character(key$summary_name) ||
     !scalar_character(key$source_type) ||
     !key$source_type %in% c(
       "identity", "one_to_one_transform", "composite"
     ) ||
     !scalar_character(key$source_parameter, allow_empty = TRUE) ||
     !scalar_character(key$source_prior, allow_empty = TRUE) ||
     !scalar_character(key$source_transform) ||
     !is.numeric(key$source_scale) || length(key$source_scale) != 1L){
    return(FALSE)
  }
  if(key$evaluator %in% c("sd", "sd_variance", "inclusion", "correlation")){
    return(
      is.numeric(key$index) && length(key$index) == 1L &&
        !is.na(key$index) && key$index == as.integer(key$index) &&
        key$index >= 1L
    )
  }
  if(key$evaluator %in% c(
    "allocation_sd", "allocation_var", "allocation", "allocation_inclusion"
  )){
    return(
      scalar_character(key$allocation_label) &&
        (key$evaluator %in% c("allocation_sd", "allocation_var") ||
           (is.numeric(key$index) && length(key$index) == 1L &&
              !is.na(key$index) && key$index == as.integer(key$index) &&
              key$index >= 1L))
    )
  }
  identical(key$evaluator, "rho")
}

# Validates the tables once per distinct content: a later call with tables
# identical() to validated ones returns without checking them again, and any
# modified table is checked in full (see .bt_validate_once()). 'memo' names the
# kind of tables ("catalog" for a whole catalog, "selection" for the few rows
# of a selection) so that the two do not compete for the same entries; NULL
# validates without memo, as for the tables of a catalog extension.
.bt_validate_parameter_catalog_tables <- function(
    quantities, aliases,
    known_quantity_ids = quantities$quantity_id,
    memo = "catalog"){

  if(is.null(memo) || !is.data.frame(quantities) || !is.data.frame(aliases)){
    return(.bt_validate_parameter_catalog_tables_uncached(
      quantities, aliases, known_quantity_ids
    ))
  }
  # the default known IDs are those of 'quantities', so they need no key of
  # their own; an explicit NULL is a different request from the default
  known_key <- if(missing(known_quantity_ids)){
    structure(list(), class = "BayesTools_default_known_ids")
  }else{
    known_quantity_ids
  }
  .bt_validate_once(
    paste0("parameter_", memo, "_tables"),
    list(quantities, aliases, known_key),
    function() .bt_validate_parameter_catalog_tables_uncached(
      quantities, aliases, known_quantity_ids
    )
  )
}

.bt_validate_parameter_catalog_tables_uncached <- function(
    quantities, aliases,
    known_quantity_ids = quantities$quantity_id){

  valid <- is.data.frame(quantities) && is.data.frame(aliases) &&
    identical(names(quantities), .bt_parameter_catalog_quantity_columns) &&
    identical(names(aliases), .bt_parameter_catalog_alias_columns)
  if(!valid){
    .bt_stop_refit_required("Parameter catalog tables have a missing or unsupported schema. Refit or rebuild the catalog with this version of BayesTools.")
  }
  character_columns <- setdiff(
    .bt_parameter_catalog_quantity_columns,
    c("arguments", "fixed_value", "internal", "support", "label_parts",
      "extraction_key")
  )
  if(!all(vapply(quantities[character_columns], is.character, logical(1))) ||
     !is.list(quantities$arguments) ||
     !all(vapply(quantities$arguments, function(arguments){
       is.character(arguments) && !anyNA(arguments)
     }, logical(1))) ||
     !is.numeric(quantities$fixed_value) ||
     !is.logical(quantities$internal) ||
     !is.list(quantities$extraction_key) ||
     !all(vapply(
       aliases[setdiff(names(aliases), c("simplified", "label_parts"))],
       is.character,
       logical(1)
     )) ||
     !is.logical(aliases$simplified) ||
     !is.list(aliases$label_parts) ||
     !all(vapply(aliases$label_parts, function(parts){
       is.null(parts) || inherits(parts, "BayesTools_label_parts")
     }, logical(1))) ||
     !is.list(quantities$support) ||
     !all(vapply(quantities$support, function(support){
       is.null(support) || inherits(support, "BayesTools_posterior_support")
     }, logical(1))) ||
     !is.list(quantities$label_parts) ||
     !all(vapply(seq_along(quantities$label_parts), function(i){
       parts <- quantities$label_parts[[i]]
       if(is.null(parts)){
         return(!identical(quantities$provider[i], "BayesTools"))
       }
       inherits(parts, "BayesTools_label_parts")
     }, logical(1))) ||
     anyNA(quantities[setdiff(names(quantities),
                             c("fixed_value", "support", "label_parts",
                               "extraction_key"))]) ||
     anyNA(aliases[setdiff(names(aliases), "label_parts")])){
    .bt_stop_refit_required("Parameter catalog tables contain malformed field types or missing metadata. Refit or rebuild the catalog with this version of BayesTools.")
  }
  required_nonempty <- c(
    "quantity_id", "canonical_name", "provider", "namespace", "role",
    "display_label", "fitted_scale", "display_scale", "status",
    "source_type"
  )
  if(any(!nzchar(as.matrix(quantities[required_nonempty]))) ||
     any(!nzchar(aliases$alias)) || any(!nzchar(aliases$quantity_id)) ||
     any(!nzchar(aliases$namespace)) ||
     anyDuplicated(quantities$quantity_id) ||
     any(!quantities$source_type %in%
           c("identity", "one_to_one_transform", "composite",
             "structural_zero", "none")) ||
     any(!quantities$status %in%
           c("sampled", "structural", "derived", "unavailable")) ||
     any(!quantities$definedness %in%
           c("always", names(.bt_undefined_draws_reasons))) ||
     any(!is.na(quantities$fixed_value[quantities$status != "structural"])) ||
     any(!is.finite(quantities$fixed_value[quantities$status == "structural"]))){
    .bt_stop_refit_required("Parameter catalog tables contain invalid names, statuses, or structural values. Refit or rebuild the catalog with this version of BayesTools.")
  }
  # `quantity_id` is the key; `canonical_name` is a selector, and
  # `parameter_catalog_resolve()` narrows it by namespace and component before
  # reporting a typed ambiguity. Two providers describing one term under the
  # same public name is therefore legitimate - that is what
  # `parameter_catalog_extend()` exists to produce - and only rows that the
  # resolver could not tell apart are rejected here.
  selector <- duplicated(quantities[c("canonical_name", "namespace", "component")])
  if(any(selector)){
    stop(
      "Parameter catalog quantities repeat the selector '",
      quantities$canonical_name[selector][[1L]],
      "' within one namespace and component, so it cannot be resolved. ",
      "Give the extending provider a distinct canonical name or component.",
      call. = FALSE
    )
  }
  provider_prefix <- paste0(quantities$provider, "::")
  if(any(!startsWith(quantities$quantity_id, provider_prefix))){
    .bt_stop_refit_required("Parameter catalog quantity IDs do not match their providers. Refit or rebuild the catalog with this version of BayesTools.")
  }
  if(any(!aliases$quantity_id %in% known_quantity_ids)){
    .bt_stop_refit_required("Parameter catalog aliases reference unknown quantity IDs. Refit or rebuild the catalog with this version of BayesTools.")
  }
  if(any(!quantities$scale_role %in% c("", "total", "common")) ||
     any(nzchar(quantities$parent_quantity_id) &
           !quantities$parent_quantity_id %in% known_quantity_ids) ||
     any(quantities$parent_quantity_id == quantities$quantity_id)){
    .bt_stop_refit_required("Parameter catalog quantities contain invalid scale hierarchy metadata. Refit or rebuild the catalog with this version of BayesTools.")
  }
  random <- startsWith(quantities$role, "random_")
  if(any(random & (
    !nzchar(quantities$owner_type) |
      (!nzchar(quantities$owner_name) &
         quantities$owner_type != "variance_allocation") |
      !nzchar(quantities$quantity) |
      quantities$source_type == "none"
  ))){
    .bt_stop_refit_required("Parameter catalog random quantities contain incomplete semantic ownership or source metadata. Refit or rebuild the catalog with this version of BayesTools.")
  }
  valid_keys <- vapply(seq_len(nrow(quantities)), function(i){
    key <- quantities$extraction_key[[i]]
    valid <- is.list(key) && is.character(key$type) && length(key$type) == 1L &&
      !is.na(key$type) && nzchar(key$type) &&
      is.character(key$dependencies) && !anyNA(key$dependencies) &&
      !anyDuplicated(key$dependencies)
    if(!isTRUE(valid)){
      return(FALSE)
    }
    if(!identical(quantities$provider[i], "BayesTools")){
      return(TRUE)
    }
    .bt_parameter_catalog_valid_native_key(
      key,
      quantities[i, , drop = FALSE]
    )
  }, logical(1))
  if(!all(valid_keys)){
    .bt_stop_refit_required("Parameter catalog extraction keys are malformed. Refit or rebuild the catalog with this version of BayesTools.")
  }
  invisible(TRUE)
}

.bt_validate_parameter_catalog <- function(catalog){

  if(is.list(catalog) && !is.null(catalog[["schema_version"]])){
    .bt_check_parameter_map_version(catalog[["schema_version"]], derived = TRUE)
  }
  if(inherits(catalog, "BayesTools_parameter_catalog") && is.list(catalog) &&
     is.null(catalog[["predictor_scale"]])){
    .bt_parameter_selection_stop(paste0(
      "The catalog does not record its predictor scale. Rebuild it with 'parameter_catalog(fit)' ",
      "or 'parameter_catalog(fit, transform_scaled = FALSE)' and resolve the parameter again."
    ))
  }
  # (a catalog stored before catalogs recorded their modifiers has the
  # declared ones)
  valid <- inherits(catalog, "BayesTools_parameter_catalog") &&
    is.list(catalog) &&
    (identical(names(catalog), c("schema_version", "predictor_scale", "modifiers", "quantities", "aliases", "relationships")) ||
       identical(names(catalog), c("schema_version", "predictor_scale", "quantities", "aliases", "relationships"))) &&
    (identical(catalog$predictor_scale, "original") || identical(catalog$predictor_scale, "fitted")) &&
    (is.null(catalog$modifiers) || identical(catalog$modifiers, "declared") || identical(catalog$modifiers, "applied")) &&
    identical(catalog$schema_version, .bt_parameter_map_version)
  if(!valid){
    .bt_stop_refit_required("Parameter catalog metadata are missing or unsupported. Refit or rebuild the catalog with this version of BayesTools.")
  }
  .bt_validate_parameter_catalog_tables(catalog$quantities, catalog$aliases)
  .bt_validate_relationships(catalog$relationships, catalog$quantities)
  invisible(TRUE)
}

.bt_parameter_catalog_stop <- function(class, message, ...){

  condition <- structure(
    c(list(message = message, call = NULL), list(...)),
    class = c(class, "BayesTools_parameter_resolution_error", "error",
              "condition")
  )
  stop(condition)
}

# A selection that is malformed, stale, or from another catalog: the remedy is
# to resolve the parameter again, not to refit. Class
# BayesTools_parameter_resolution_error, the parent of the resolution errors.
.bt_parameter_selection_stop <- function(message){

  .bt_parameter_catalog_stop(class = character(), message = message)
}

# Contrast-coefficient selectors `<term>{j}` of the fitted factor coordinates
# that are structurally a level cell (the coordinates of treatment and
# independent contrasts, and the first ordered coordinate). The catalog has a
# `{j}` quantity only for coordinates that are not a level cell, so a level
# coordinate is the one-coordinate, unit-weight level cell of a coordinate
# without a `{j}` quantity. One row per refused selector (the selector, table
# labels, and term alias forms of `{j}`) with the level cell rendered in the
# same form, its term, quantity id and namespace. Selectors that name a
# catalog quantity are never refused.
.bt_parameter_catalog_level_coefficient_selectors <- function(catalog){

  out <- data.frame(
    selector    = character(),
    level       = character(),
    term        = character(),
    coefficient = integer(),
    quantity_id = character(),
    namespace   = character(),
    stringsAsFactors = FALSE
  )
  quantities <- catalog$quantities
  keys <- quantities$extraction_key
  parts <- unclass(quantities$label_parts)
  factor_rows <- !quantities$internal &
    vapply(keys, function(key){
      is.list(key) && identical(key$type, "factor_level")
    }, logical(1)) &
    !vapply(parts, is.null, logical(1))
  dependency <- vapply(keys, function(key){
    if(is.list(key) && length(key$dependencies) == 1L &&
       identical(as.numeric(key$weights), 1)){
      key$dependencies[[1L]]
    }else{
      NA_character_
    }
  }, character(1))
  coefficient <- rep(NA_integer_, length(parts))
  coefficient[factor_rows] <- vapply(parts[factor_rows], function(part){
    part$coefficient
  }, integer(1))
  cell <- rep(FALSE, length(parts))
  cell[factor_rows] <- vapply(parts[factor_rows], function(part){
    length(part$levels) > 0L && !isTRUE(part$marginal) &&
      identical(part$transformation, "none")
  }, logical(1))
  coefficient_coordinates <- dependency[factor_rows & !is.na(coefficient)]
  cells <- which(factor_rows & cell & !is.na(dependency) &
                   !dependency %in% coefficient_coordinates)
  shared <- dependency[cells][duplicated(dependency[cells])]
  cells <- cells[!dependency[cells] %in% shared]

  rows <- lapply(cells, function(i){
    index <- .bt_parameter_coordinates_index(dependency[[i]])
    j <- if(nzchar(index)) suppressWarnings(as.integer(index)) else 1L
    if(is.na(j) || j < 1L){
      return(NULL)
    }
    level_parts <- parts[[i]]
    coefficient_parts <- .bt_label_parts_update(
      level_parts,
      levels      = character(),
      coefficient = j
    )[[1L]]
    data.frame(
      selector = c(
        .bt_label(coefficient_parts, style = "selector"),
        .bt_label(coefficient_parts, style = "table", formula_prefix = TRUE),
        .bt_label(coefficient_parts, style = "table", formula_prefix = FALSE),
        .bt_parameter_catalog_level_alias(
          quantities$term[[i]],
          .bt_parameter_catalog_factor_coefficient_component(j)
        )
      ),
      level = c(
        .bt_label(level_parts, style = "selector"),
        .bt_label(level_parts, style = "table", formula_prefix = TRUE),
        .bt_label(level_parts, style = "table", formula_prefix = FALSE),
        .bt_parameter_catalog_level_alias(
          quantities$term[[i]],
          quantities$component[[i]]
        )
      ),
      term        = paste(level_parts$components, collapse = ":"),
      coefficient = j,
      quantity_id = quantities$quantity_id[[i]],
      namespace   = quantities$namespace[[i]],
      stringsAsFactors = FALSE
    )
  })
  rows <- rows[!vapply(rows, is.null, logical(1))]
  rows <- lapply(rows, function(row){
    row$reason <- rep("level", nrow(row))
    row
  })
  rows <- c(rows, .bt_parameter_catalog_unit_coordinate_selectors(quantities, keys, parts))
  if(length(rows) == 0L){
    out$reason <- character()
    return(out)
  }
  out <- do.call(rbind, rows)
  # one level form per selector and level (the first, rendered in its style)
  out <- out[!duplicated(out[, c("selector", "quantity_id")]), , drop = FALSE]
  # a selector naming a catalog quantity of the same namespace is never
  # refused; one naming a quantity of another namespace is refused within this
  # namespace (a namespace-filtered resolution does not see the other one)
  known <- c(
    paste(quantities$namespace, quantities$canonical_name, sep = "\r"),
    paste(catalog$aliases$namespace, catalog$aliases$alias, sep = "\r")
  )
  out <- out[!paste(out$namespace, out$selector, sep = "\r") %in% known, ,
             drop = FALSE]
  rownames(out) <- NULL
  out
}

# The refused selectors of the contrast coordinates `<term>{j}` of an
# exchangeable unit (rows of .bt_parameter_catalog_level_coefficient_selectors()
# with reason "unit"): `sd(f{j})` and `var(f{j})` for its SD and variance, and
# `cor(o,f{j})` in both orders for its multiple correlation `cor_total(o,f)`,
# each suggesting the unit's quantity in the same form.
.bt_parameter_catalog_unit_metadata <- function(random_term, sd_name){

  for(unit in random_term$sd_leaves$units){
    if(identical(random_term$sd_parameter_names[[unit$columns[[1L]]]], sd_name)){
      return(list(unit_dimension = length(unit$columns)))
    }
  }

  list()
}

.bt_parameter_catalog_unit_coordinate_selectors <- function(quantities, keys, parts){

  rows <- which(!quantities$internal & vapply(keys, function(key){
    is.list(key) && is.numeric(key$unit_dimension) && length(key$unit_dimension) == 1L
  }, logical(1)) & !vapply(parts, is.null, logical(1)))
  forms <- function(part){
    c(
      .bt_label(part, style = "selector"),
      .bt_label(part, style = "table", formula_prefix = TRUE),
      .bt_label(part, style = "table", formula_prefix = FALSE)
    )
  }
  out <- list()
  for(i in rows){
    part <- parts[[i]]
    random <- part$random
    k <- keys[[i]]$unit_dimension
    unit_position <- if(identical(random$quantity, "cor_total")) 2L else 1L
    term <- random$display_arguments[[unit_position]]
    for(j in seq_len(k)){
      coordinate <- paste0(term, .bt_parameter_catalog_factor_coefficient_component(j))
      variants <- if(identical(random$quantity, "cor_total")){
        list(c(random$display_arguments[[1L]], coordinate),
             c(coordinate, random$display_arguments[[1L]]))
      }else{
        list(coordinate)
      }
      for(arguments in variants){
        refused <- random
        refused$quantity <- if(identical(random$quantity, "cor_total")) "cor" else random$quantity
        refused$arguments <- arguments
        refused$display_arguments <- arguments
        refused_part <- .bt_label_parts_update(part, random = refused)[[1L]]
        out[[length(out) + 1L]] <- data.frame(
          selector    = forms(refused_part),
          level       = forms(part),
          term        = gsub("__xXx__", ":", term, fixed = TRUE),
          coefficient = j,
          quantity_id = quantities$quantity_id[[i]],
          namespace   = quantities$namespace[[i]],
          reason      = "unit",
          stringsAsFactors = FALSE
        )
      }
    }
  }

  out
}

# Refuses a contrast-coefficient selector `<term>{j}` whose coordinate is a
# level (rows of .bt_parameter_catalog_level_coefficient_selectors() for one
# selector): class BayesTools_selector_unavailable (parents
# BayesTools_hypothesis_target and BayesTools_parameter_resolution_error),
# with the fields 'selector', 'level' (the level forms), and 'quantity_id'.
.bt_parameter_catalog_selector_unavailable_stop <- function(refused){

  selector <- refused$selector[[1L]]
  levels <- unique(refused$level)
  message <- if(identical(refused$reason[[1L]], "unit")){
    paste0(
      "Selector '", selector, "' is unavailable: the columns of factor term '",
      refused$term[[1L]], "' are one exchangeable unit, whose contrast ",
      "coordinates have no own SD or correlation. Select ",
      paste0("'", levels, "'", collapse = " or "), "."
    )
  }else{
    paste0(
      "Selector '", selector, "' is unavailable: coefficient ",
      refused$coefficient[[1L]], " of factor term '", refused$term[[1L]],
      "' is a level, not a contrast coefficient. Select it by its level ",
      "label, ", paste0("'", levels, "'", collapse = " or "), "."
    )
  }
  .bt_parameter_catalog_stop(
    class = c("BayesTools_selector_unavailable", "BayesTools_hypothesis_target"),
    message = message,
    selector    = selector,
    level       = levels,
    quantity_id = unique(refused$quantity_id)
  )
}

.bt_validate_parameter_selection <- function(selection, catalog = NULL){

  if(is.list(selection) && !is.null(selection[["parameter_map_version"]])){
    .bt_check_parameter_map_version(selection[["parameter_map_version"]], derived = TRUE)
  }
  # (a selection of version 2, stored before selections recorded their
  # modifiers, has the declared ones)
  valid <- inherits(selection, "BayesTools_parameter_selection") &&
    is.list(selection) &&
    ((identical(
      names(selection),
      c("schema_version", "parameter_map_version", "predictor_scale", "modifiers",
        "quantity_id", "quantities")
    ) && identical(selection$schema_version, .bt_parameter_selection_version) &&
      (identical(selection$modifiers, "declared") || identical(selection$modifiers, "applied"))) ||
     (identical(
       names(selection),
       c("schema_version", "parameter_map_version", "predictor_scale", "quantity_id",
         "quantities")
     ) && identical(selection$schema_version, 2L))) &&
    (identical(selection$predictor_scale, "original") || identical(selection$predictor_scale, "fitted")) &&
    identical(selection$parameter_map_version,
              .bt_parameter_map_version) &&
    is.character(selection$quantity_id) &&
    is.data.frame(selection$quantities) &&
    length(selection$quantity_id) == nrow(selection$quantities)
  if(!valid){
    .bt_parameter_selection_stop("Parameter selection metadata are missing or unsupported. Resolve the parameter again with this version of BayesTools.")
  }
  .bt_validate_parameter_catalog_tables(
    selection$quantities,
    .bt_parameter_catalog_empty_aliases(),
    known_quantity_ids = unique(c(
      selection$quantities$quantity_id,
      selection$quantities$parent_quantity_id[
        nzchar(selection$quantities$parent_quantity_id)
      ]
    )),
    memo = "selection"
  )
  if(!identical(selection$quantity_id, selection$quantities$quantity_id)){
    .bt_parameter_selection_stop("Parameter selection IDs and quantity metadata disagree. Resolve the parameter again.")
  }
  if(!is.null(catalog)){
    expected <- match(selection$quantity_id, catalog$quantities$quantity_id)
    if(!identical(selection$predictor_scale, catalog$predictor_scale) ||
       !identical(.bt_parameter_selection_modifiers(selection), .bt_parameter_catalog_modifiers(catalog)) ||
       anyNA(expected)){
      .bt_parameter_selection_stop("The parameter selection does not belong to this fitted catalog. Resolve the parameter again from this catalog.")
    }
    catalog_rows <- catalog$quantities[expected, , drop = FALSE]
    if(!identical(selection$quantities, catalog_rows)){
      .bt_parameter_selection_stop("The parameter selection is stale or does not belong to this fitted catalog. Resolve the parameter again from this catalog.")
    }
  }
  invisible(TRUE)
}

.bt_parameter_draw_dependencies <- function(fit, dependencies){

  JAGS_materialize_draws(
    fit,
    parameters = dependencies,
    include_internal = TRUE
  )
}

# The dependencies an extraction reads. The rows of a row-indexed external SD
# source that the recipe of a correlation of its block lists are optional:
# read where the draws carry them, never required. The evaluator decides
# (.random_sd_external_relative_sd()): a source declared strictly positive
# needs none and validates those present; an undeclared one needs every
# fitted row and otherwise refuses with the block named. (The draws of a
# prior replay carry no rows of such a deterministic source.)
.bt_parameter_draw_present_dependencies <- function(fit, key, model_samples = NULL){

  dependencies <- key$dependencies
  if(!identical(key$evaluator, "correlation") || !isTRUE(nzchar(key$random_block))){
    return(dependencies)
  }
  random_term <- .bt_parameter_catalog_find_random_term(fit, key)
  if(!.bt_random_effect_external_sd_block(random_term) ||
     !.bt_random_sd_binding_has_row_external_source(random_term$sd_binding)){
    return(dependencies)
  }
  rows <- .bt_parameter_coordinates_base(dependencies) == random_term$sd_binding$source$name
  if(!any(rows)){
    return(dependencies)
  }
  present <- if(is.null(model_samples)){
    colnames(.extract_posterior_samples(fit, as_list = TRUE)[[1L]])
  }else{
    colnames(model_samples)
  }

  dependencies[!rows | dependencies %in% present]
}

.bt_variance_share_dependencies <- function(fit, source, dependencies, model_samples = NULL){

  if(isTRUE(source$positive)){
    # Validate before projecting onto required columns. A replay may omit a
    # recorded source or include rows not present in the original fitted map.
    if(is.null(model_samples)){
      for(chain in coda::as.mcmc.list(fit)) .bt_check_positive_share_draws(source, as.matrix(chain))
    }else if(is.matrix(model_samples) && is.numeric(model_samples)){
      .bt_check_positive_share_draws(source, model_samples)
    }
    optional <- if(identical(source$shape, "row")) .bt_parameter_coordinates_base(dependencies) else dependencies
    dependencies <- dependencies[optional != source$name]
  }
  if(is.null(model_samples)) .bt_parameter_draw_dependencies(fit, dependencies) else
    .bt_parameter_draw_supplied_dependencies(model_samples, dependencies)
}

.bt_parameter_draw_supplied_dependencies <- function(model_samples,
                                                      dependencies){

  if(!is.matrix(model_samples) || !is.numeric(model_samples) ||
     is.null(colnames(model_samples)) || anyDuplicated(colnames(model_samples))){
    stop("'model_samples' must be a numeric matrix with unique column names.",
         call. = FALSE)
  }
  missing <- setdiff(dependencies, colnames(model_samples))
  if(length(missing) > 0L){
    stop(
      "The supplied 'model_samples' are missing declared source coordinates: ",
      paste(missing, collapse = ", "),
      ".",
      call. = FALSE
    )
  }
  values <- model_samples[, dependencies, drop = FALSE]
  mcpar <- if(inherits(model_samples, "mcmc")) attr(model_samples, "mcpar", exact = TRUE) else NULL
  chain <- if(is.null(mcpar)) coda::mcmc(values) else
    coda::mcmc(values, start = mcpar[1L], end = mcpar[2L], thin = mcpar[3L])
  coda::mcmc.list(chain)
}

.bt_parameter_draw_factor_level <- function(key, model_samples){

  dependency_names <- colnames(model_samples)
  valid_dependencies <- if(length(key$dependencies) == 0L){
    ncol(model_samples) == 0L
  }else{
    identical(dependency_names, key$dependencies)
  }
  if(!isTRUE(valid_dependencies)){
    stop(
      "Selected factor level is unavailable from its declared dependencies.",
      call. = FALSE
    )
  }
  as.vector(model_samples %*% key$weights)
}

.bt_parameter_catalog_find_random_term <- function(fit, key){

  designs <- attr(fit, "formula_design", exact = TRUE)
  design <- designs[[key$formula_parameter]]
  if(is.null(design)){
    .bt_stop_refit_required("Selected random summary has no matching formula design. Refit the model with this version of BayesTools.")
  }
  matches <- vapply(design$random_effects, function(term){
    identical(term$block_name, key$random_block)
  }, logical(1))
  if(sum(matches) != 1L){
    .bt_stop_refit_required("Selected random summary has no unique random-effect block. Refit the model with this version of BayesTools.")
  }
  design$random_effects[[which(matches)]]
}

.bt_parameter_catalog_find_allocation <- function(fit, key, random_term){

  designs <- attr(fit, "formula_design", exact = TRUE)
  design <- designs[[key$formula_parameter]]
  allocations <- list()
  if(!is.null(random_term) && !is.null(random_term$sd_binding)){
    allocations <- random_term$sd_binding$allocations
  }
  allocations <- c(allocations, design$random_allocations)
  allocation_keys <- vapply(allocations, function(allocation){
    allocation$label
  }, character(1))
  allocations <- allocations[!duplicated(allocation_keys)]
  matches <- vapply(allocations, function(allocation){
    identical(allocation$label, key$allocation_label)
  }, logical(1))
  if(sum(matches) != 1L){
    .bt_stop_refit_required("Selected random summary has no unique variance-allocation definition. Refit the model with this version of BayesTools.")
  }
  allocations[[which(matches)]]
}

.bt_parameter_catalog_complete_cholesky_triangle <- function(random_term,
                                                             model_samples){

  structure <- .bt_random_effect_summary_term_structure(random_term)
  correlation <- .bt_random_effect_correlation_metadata(
    random_term,
    structure = structure,
    context = "Parameter catalog"
  )
  if(is.null(correlation) || !identical(correlation$type, "lkj") ||
     random_term$n_columns < 2L){
    return(model_samples)
  }
  names <- .bt_random_effect_cholesky_names(
    random_term,
    random_term$n_columns
  )
  upper_names <- names[upper.tri(names)]
  missing <- upper_names[!upper_names %in% colnames(model_samples)]
  if(length(missing) == 0L){
    return(model_samples)
  }
  zeroes <- matrix(
    0,
    nrow = nrow(model_samples),
    ncol = length(missing),
    dimnames = list(NULL, missing)
  )
  cbind(model_samples, zeroes)
}

.bt_parameter_draw_random_summary <- function(fit, key, model_samples,
                                               transform_scaled = TRUE,
                                               shared_leaf = "stop",
                                               apply_modifiers){

  check_bool(apply_modifiers, "apply_modifiers", allow_NA = FALSE)
  # applied modifiers of an original-scale SD of a scaled block: the SDs of
  # the effective covariance (.bt_parameter_quantity_modifier(); the
  # quantities of the other route are multiplied after their declared draws,
  # .bt_apply_modifiers_multiply())
  effective <- apply_modifiers && identical(key$modifier$route, "effective")
  prior_list <- attr(fit, "prior_list", exact = TRUE)
  formula_scale <- if(transform_scaled) attr(fit, "formula_scale", exact = TRUE) else NULL
  evaluator <- key$evaluator
  # one selected original-scale SD or correlation is refused only when the
  # SD multipliers leave that quantity without a value, not another of its
  # block (.random_sd_multiplier_check_selection())
  unscale_mode <- if(identical(shared_leaf, "stop")) "select" else shared_leaf
  random_term <- if(nzchar(key$random_block)){
    .bt_parameter_catalog_find_random_term(fit, key)
  }else{
    NULL
  }
  if(!is.null(random_term)){
    model_samples <- .bt_parameter_catalog_complete_cholesky_triangle(
      random_term,
      model_samples
    )
  }
  if(evaluator %in% c("allocation_sd", "allocation_var")){
    allocation <- .bt_parameter_catalog_find_allocation(
      fit,
      key,
      random_term
    )
    values <- .bt_random_effect_summary_allocation_scale_samples(
      allocation = allocation,
      model_samples = model_samples,
      prior_list = prior_list
    )
    if(is.null(values)){
      stop("Selected random allocation scale is unavailable from its declared dependencies.",
           call. = FALSE)
    }
    return(if(identical(evaluator, "allocation_var")) values^2 else values)
  }else if(evaluator %in% c("sd", "sd_variance")){
    variance <- identical(evaluator, "sd_variance")
    if(!is.null(key$observed_sd_scale)){
      leaf <- unique(random_term$sd_parameter_names)[[key$index]]
      if(!identical(key$dependencies, leaf) || !is.numeric(key$observed_sd_scale) ||
         length(key$observed_sd_scale) != 1L || !is.finite(key$observed_sd_scale) || key$observed_sd_scale <= 0){
        .bt_stop_refit_required("The selected SD has an invalid monitored-coordinate declaration. Rebuild the parameter map from the fitted model.")
      }
      fitted <- model_samples[, leaf]
      values <- fitted
      if(transform_scaled && key$observed_sd_scale != 1){
        values <- fitted * key$observed_sd_scale
        # the same range check as the rescaled composite below
        .random_sd_check_range(
          source_sd      = cbind(fitted),
          M              = matrix(1),
          transformed_sd = cbind(if(variance) values^2 else values),
          group_key      = random_term$block_name,
          quantity       = if(variance) "variance" else "SD",
          prefix         = key$formula_parameter,
          terms          = .random_sd_block_column_terms(random_term)[
            random_term$sd_parameter_names %in% leaf]
        )
      }
      return(if(variance) values^2 else values)
    }
    if(.bt_parameter_catalog_random_rescaled_composite(key)){
      # a pure rescaling of the fitted SD: its declared (allocation)
      # dependencies give the fitted SD, which the scale maps to the original
      # predictor scale
      summary <- .bt_random_effect_summary_sd_samples(
        random_term = random_term,
        model_samples = model_samples,
        prior_list = prior_list,
        parameter = key$formula_parameter,
        formula_scale = NULL,
        formula_design = attr(fit, "formula_design", exact = TRUE)[[key$formula_parameter]],
        shared_leaf = shared_leaf,
        apply_modifiers = FALSE
      )
      fitted <- summary$values[, key$index]
      values <- fitted
      if(transform_scaled){
        values <- fitted * key$source_scale
        # the rescaled SD (and, for the variance, its square) is refused
        # where it is not finite or rounds to zero from a positive fitted SD
        .random_sd_check_range(
          source_sd      = cbind(fitted),
          M              = matrix(1),
          transformed_sd = cbind(if(variance) values^2 else values),
          group_key      = random_term$block_name,
          quantity       = if(variance) "variance" else "SD",
          prefix         = key$formula_parameter,
          terms          = .random_sd_block_column_terms(random_term)[
            random_term$sd_parameter_names %in% summary$names[[key$index]]]
        )
      }
      return(if(variance) values^2 else values)
    }
    summary <- .bt_random_effect_summary_sd_samples(
      random_term = random_term,
      model_samples = model_samples,
      prior_list = prior_list,
      parameter = key$formula_parameter,
      formula_scale = formula_scale,
      formula_design = attr(fit, "formula_design", exact = TRUE)[[key$formula_parameter]],
      shared_leaf = unscale_mode,
      apply_modifiers = effective
    )
    if(identical(unscale_mode, "select")){
      .random_sd_multiplier_check_selection(
        leaves = summary$multiplier_leaves, columns = NULL,
        prefix = key$formula_parameter, random_term = random_term,
        sd_name = summary$names[[key$index]]
      )
    }
    values <- summary$values[, key$index]
    return(if(identical(evaluator, "sd_variance")) values^2 else values)
  }
  if(identical(evaluator, "inclusion")){
    summary <- .bt_random_effect_summary_inclusion_samples(
      random_term = random_term,
      model_samples = model_samples,
      prior_list = prior_list,
      parameter = key$formula_parameter
    )
    match <- match(key$summary_name, summary$names)
    if(is.na(match)){
      stop("Selected random inclusion summary is unavailable from its declared dependencies.",
           call. = FALSE)
    }
    return(summary$values[, match])
  }
  if(identical(evaluator, "rho")){
    values <- .bt_random_effect_summary_rho_samples(random_term, model_samples)
    if(isTRUE(key$R2_rho$closed)) values[] <- NA_real_
    for(gate in key$R2_rho$gates){
      values[.bt_R2_event_draws(model_samples, gate) == 0] <- NA_real_
    }
    # (applied, the effective route: the one multiplier of the block is not
    # certified nonzero, and rho is undefined where it is zero)
    for(multiply_by in if(effective) unique(random_term$sd_multiply_by[lengths(random_term$sd_multiply_by) > 0L])){
      multiplier <- .bt_random_effect_sd_multiplier_values(multiply_by, random_term, length(values),
                                                           model_samples, prior_list)
      if(any(!is.finite(multiplier))){
        .bt_formula_transform_stop(paste0("The multiplier '", multiply_by, "' of the random-effect SDs of block '",
                                          random_term$block_name, "' is not finite in some draws."),
                                   reason = "nonfinite_transform")
      }
      values[multiplier == 0] <- NA_real_
    }
    return(values)
  }
  if(identical(evaluator, "correlation")){
    complete <- .bt_random_effect_summary_complete_scaled_samples(
      random_term = random_term,
      model_samples = model_samples,
      prior_list = prior_list,
      parameter = key$formula_parameter,
      formula_scale = formula_scale,
      formula_design = attr(fit, "formula_design", exact = TRUE)[[key$formula_parameter]],
      shared_leaf = unscale_mode,
      # (the applied original-scale correlations of a scaled block are those
      # of the signed effective covariance, those of a multiplier common to
      # their rows the declared ones, route "common"; the other applied
      # correlations are the declared ones times the signs of the
      # multipliers, .bt_apply_modifiers_multiply(), or, for one multiplier
      # of the pair not certified nonzero, undefined where it is zero, below)
      apply_modifiers = effective
    )
    if(identical(unscale_mode, "select")){
      .random_sd_multiplier_check_selection(
        leaves = attr(complete, "random_sd_multiplier_leaves", exact = TRUE),
        columns = attr(complete, "random_sd_multiplier_columns", exact = TRUE),
        prefix = key$formula_parameter, random_term = random_term,
        correlation_row = .bt_random_effect_correlation_rows(random_term)[[key$index]]
      )
      # a correlation of a column that a block with an external SD source
      # cannot represent on the original scale
      .random_sd_unrepresented_check_selection(
        columns = attr(complete, "random_sd_unrepresented_columns", exact = TRUE),
        prefix = key$formula_parameter, random_term = random_term,
        correlation_row = .bt_random_effect_correlation_rows(random_term)[[key$index]]
      )
    }
    summary <- .bt_random_effect_summary_correlation_samples(
      random_term,
      complete
    )
    values <- summary$values[, key$index]
    if(!isTRUE(attr(complete, "original_scale_correlation", exact = TRUE))){
      # The fitted correlation is the original-scale one (no scaled column
      # mixes the coordinates): it is undefined where an SD of its pair is
      # zero, as the original-scale correlations of a scaled block are.
      values <- .bt_random_effect_summary_mask_undefined_correlation(
        random_term = random_term,
        values = values,
        index = key$index,
        model_samples = model_samples,
        prior_list = prior_list,
        effective = effective
      )
    }
    return(values)
  }
  if(identical(evaluator, "allocation_inclusion")){
    values <- .bt_random_effect_allocation_gate_draws(
      parameter_name = key$source_parameter,
      posterior = model_samples
    )
    if(is.null(values)){
      stop(
        "Selected random allocation inclusion is unavailable from its declared dependency.",
        call. = FALSE
      )
    }
    return(values)
  }
  if(identical(evaluator, "allocation")){
    allocation <- .bt_parameter_catalog_find_allocation(
      fit,
      key,
      random_term
    )
    if(identical(key$source_transform, "var_prop") && identical(allocation$scale, "mean_variance")){
      return(.bt_random_allocation_variance_shares(allocation, model_samples, prior_list)[, key$index])
    }
    summary <- .bt_random_effect_summary_allocation_samples(
      allocation = allocation,
      random_term = random_term,
      model_samples = model_samples,
      prior_list = prior_list,
      include_multipliers = TRUE
    )
    # the component is identified by its persisted index, never by the
    # sanitized summary name
    index <- key$index
    if(!is.numeric(index) || length(index) != 1L || is.na(index) ||
       index < 1L || index > ncol(summary$values)){
      stop("Selected random allocation summary is unavailable from its declared dependencies.",
           call. = FALSE)
    }
    return(summary$values[, index])
  }

  stop("Unsupported BayesTools parameter-catalog extraction key.", call. = FALSE)
}
