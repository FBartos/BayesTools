# Fit-level hypothesis Bayes factors

Contract of `hypothesis_BF()` for a fitted model, the engine behind it
(`hypothesis_BF_model()`), the provider that describes a model to the engine
(`hypothesis_provider()`), and the registry of density backends. Draw-based
`hypothesis_BF.default()`, the parser and the Bayes-factor algebra are in
[priors.md](priors.md) (Savage-Dickey Ordinates); formula and parameter-map
metadata are in [jags-formula.md](jags-formula.md).

With `apply_modifiers = TRUE`, the hypothesis planner checks the compiled
quantity before using the declared posterior. A zero point is the same
nested model when the common multiplier is nonzero almost surely. Sign and
homogeneous comparisons require positivity almost surely. A known constant
changes thresholds and the two reported ordinates by the density Jacobian.
For a nested zero point with a sampled multiplier, the declared ordinates
give the nested-model Bayes factor. An explicit request to display the
applied ordinates is refused because the two laws can differ at zero.
Other scalar statements and linear level contrasts use the applied
posterior and its contribution law. A nonzero point involving a stochastic
multiplier needs an explicit `density_method = "KDE"` request. Consumers
must preserve that distinction when choosing a provider default. Region
tests use the applied law without a display grid. An improper multiplier
prior makes prior-dependent tests unavailable. The fit default is `TRUE`.
Stored marginal means keep the units of their provider. Consumers that
apply their own multipliers request `FALSE` explicitly.

## Files

- `R/hypothesis-BF.R`: `hypothesis_BF()` generic; `.default` (draws, marginal
  posteriors, marginal inference; unknown arguments stop;
  the statements may be a `hypothesis_parse()` object), the shared draw
  evaluator `.hypothesis_BF_draws()`, and `.BayesTools_fit`
  (calls the engine; unused `...` warn; the statements are character strings,
  a parsed hypothesis stops with `BayesTools_hypothesis_statement`).
- `R/hypothesis-model.R`: entry `hypothesis_BF_model()`, group execution,
  binding, row names, `hypothesis_cache_clear()`.
- `R/hypothesis-model-plan.R`: refusals, plan cache, plan skeleton, scalar,
  linear (levels, combinations), exp-affine routes, formula route
  (`JAGS_formula_coefficient_route()`), linear-weight checks
  (`posterior_formula_measure_check()`, `posterior_linear_weight_space()`,
  `posterior_fitted_linear_weights()`), `hypothesis_stop()`.
- `R/hypothesis-model-random.R`: random-effect routes (SD, variance through its
  SD, variance point against region, prior-draw region route).
- `R/hypothesis-model-R2.R`: statements on several levels of a factor term that
  an R-squared budget owns (one linear combination, joint regions).
- `R/hypothesis-model-marginal.R`: marginal-means plans (provider kind
  `"marginal_means"`).
- `R/hypothesis-model-select.R`: parsing against the provider catalog, parameter
  selection, component vocabulary, level-token insertion, rewrite.
- `R/hypothesis-model-ordinates.R`: stored-ordinate bookkeeping, attachment
  through a backend, warning and diagnostics lifting to table rows.
- `R/hypothesis-model-provider.R`: `hypothesis_provider()` generic, the default
  provider of a `BayesTools_fit`, provider validation.
- `R/hypothesis-model-backends.R`: backend constructor and registry.
- `R/hypothesis-model-quantities.R`: `hypothesis_quantities()`.
- `R/hypothesis-multiway.R`: statements with more than two hypotheses, for
  draws and fitted models alike (see More than two hypotheses).

Interval chains such as `-0.1 <= mu < 0.1` use the same Boolean region and
complement as their two inequalities joined by `&`. The operators determine
which region receives an endpoint atom. An explicit `vs unconstrained`
comparison uses the encompassing distribution under the same scale and
conditioning as the constrained side. Its mass is one. The three optional display switches are `include_densities`,
`include_probabilities`, and `include_method`. Point ordinates and region
probabilities use the selected prior and posterior distributions. Region
probabilities follow the displayed sides. Table labels and refusal messages
preserve the user's spelling and normalize whitespace; a single relation with a
constant on the left reads parameter-left (`0 > x` as `x < 0`), while chains,
`a = b`, and `a - b = 0` keep their form (maintainer decision, 2026-11-20).
Messages name the statement as written, not its rendered rewrite. For precomputed densities, the method
label uses the estimator recorded with the ordinate or density used.

## More than two hypotheses

`"a vs b vs c"` (maintainer decisions, 2026-12-03, RoBMA issue 169) is
evaluated by the entry point that received it (`hypothesis_BF.default()`,
`hypothesis_BF_model()` for fits and marginal means) as ordinary two-sided
statements and assembled in `R/hypothesis-multiway.R`; the AST stays
two-sided, and a parsed statement holds one or two hypotheses.
`hypothesis_parse()` reads a request with such a statement (all its
hypotheses nonempty) as its two-sided statements, after
`.hypothesis_multiway_check()`: the AST that the entry points attach to their
table as `attr(, "hypothesis_ast")` (without pairwise statements), so that a
caller can read the targets before evaluating. The draws method
(`hypothesis_BF.default()`) evaluates that tree as its two-sided statements,
one row each; the fitted-model entry points refuse a parsed tree
(`BayesTools_hypothesis_statement`), so the multiway table of a model comes
from the statement as a string.

With a fitted object in `catalog`, `hypothesis_parse()` resolves the
original-scale catalog by default (fitted scale for `transform_scaled = FALSE`)
and attaches `prior_parameters` to the same AST.
This list has one element per original input, including a single union for
all the sides of each multi-way comparison. It uses the fitted extraction
keys, the formula transformation's nonzero and state-dependent sources,
and the same joint budget ownership as prior generation. Only participating
covariance rows and their LKJ inputs count. For correlations include
the priors of SD ratios and the gates that determine whether the
correlation exists. A common positive SD cancels. Follow registered parents of
model-syntax multipliers and refuse an unknown source that survives the
transform. It does not read draws. A symbol rewrite drops the annotation.
Passing a catalog alone still asks only for syntax and quoting, without
resolving prior owners.
The aliases `sd(1 | g)`, `sd(x | g)` and `cor(1, x | g)` are registered
on the quantities of a random block. A repeated group can refer to several
blocks, so all matches remain available to the usual ambiguity checks.

- `.hypothesis_multiway_split()` splits each statement at its top-level `vs`
  (outside quotes, brackets, and parentheses) in two ordered attempts: as
  written, and with the catalog aliases that the parser quotes masked
  (longest first; the quotes and parentheses then read from the masked
  text). One test decides both: a reading is valid when the expansion
  accepts its parts, each parsed with the aliases quoted (so an operator
  inside an alias is no operator); with more than two parts every part must
  be a point or a region (not empty, `unconstrained`, a negated point, or
  unreadable), with one or two every part must be read by the parser. The
  first valid reading is taken; when neither is valid, the first is kept
  with the error of its expansion. An alias in backticks is always
  one name, so an alias that contains ` vs ` and reads as more than two
  hypotheses when split needs backticks (`hypothesis_parse()` with a catalog
  and the fitted-model entry points pass the aliases; a statement of one or
  two hypotheses goes to the parser, which reads the aliases as names). A
  statement with more than two parts becomes `"<h> vs unconstrained"` per
  hypothesis and, with
  `include_pairwise = TRUE`, `"<h_i> vs <h_j>"` per pair in the order written;
  other statements of the request pass through unchanged. Each generated
  statement keeps its hypotheses (`parts` of the expansion), and the parser
  reads the catalog aliases within each of them, as the split read them,
  never across the separator the expansion wrote (`.hypothesis_parse()`,
  `.bt_hypothesis_quote_statement_aliases(parts = )`, also in
  `.hypothesis_multiway_side()`); the fitted-model entry point evaluates the
  generated statements as so parsed (`.hypothesis_model_evaluate()`) without
  reading their text again. The engine runs once
  on all of them with every display column, and the rows are mapped back by
  the `row_statement` attribute of its table.
- The value of a hypothesis is its Bayes factor against the unconstrained
  distribution on the selected scale and conditioning. A main-table row is
  `value / mean(values of the others)` (equal weights; `Null` is `"others"`),
  computed on the log scale, with the first-order relative error of that ratio
  from the errors of the values (`NA` when a needed error is unavailable). No
  hypothesis prior or posterior probabilities are reported: the density and
  probability columns describe the prior and posterior distribution, and a
  main-table row shows only those of its own hypothesis (the `*_null` columns
  are absent, or `NA` beside ordinary statements).
- The pairwise table (attribute `"pairwise"`, printed below the main table,
  component `"hypothesis/pairwise"` of `as.data.frame()`) holds the rows of the
  two-sided pair statements unchanged. Each table prints a distinct warning
  once, while its `"warnings"` attribute keeps it for every row it applies to.
- The hypotheses must be points or regions of one quantity that exclude each
  other (`.hypothesis_multiway_check()`, on the parsed left sides, before
  anything is evaluated): every region is built from comparisons of the same
  expression with numbers (a comparison of two expressions is their difference
  against zero), so the overlap of two regions is decided exactly on one value
  in every open piece between and beyond the stated numbers. A point inside or
  at the bound of a region is no overlap. `unconstrained` and `!=` hypotheses
  are refused. Refusals have the class `BayesTools_hypothesis_statement`.
- Row names: `label (i.k)` for hypothesis `k` of statement `i` and
  `label (i.a-b)` for a pair, where the label repeats in the table.

## Stages of `hypothesis_BF_model()`

`namespace` selects the provider component (a formula parameter) and
`component` the level token of a factor term; they combine. A reference to a
factor term without a level stands for the token's level (`x = 0.1` with
`component = "B"` is `x[B] = 0.1`).

1. Arguments are checked; the provider is validated; `density_method` is
   matched (case-insensitive, partial) over `provider$density_methods` or the
   registered backends that are not of type `"stored"`; the provider's
   `check_density_control()` runs first, then the backend's `control()`
   normalizes `density_control` (ordinate backends always, other backends when
   a control is supplied).
2. Every statement is parsed with the provider catalog (`simplify_names =
   TRUE`) and planned (resolve, select the entry, rewrite onto the tested
   parameter, route, targets with `prior_ordinate_status()`). The display
   columns are selected across all parsed statements before grouping. The draws of a
   statement are extracted while it is planned, before its point targets
   classify their prior ordinates, and without the public `seed`.
3. Every plan is checked against the requested backend
   (`.hypothesis_model_plan_status()`): plan refusal; region-only statements
   pass; point-target refusals; `source_refusals`; the backend's
   `available(object, plan, control)`; then `method_refusals` (keyed by the name
   of the backend, then by the evaluation `method` of a draws backend, then by
   its type). Nothing is evaluated before all plans are checked. Availability
   is computed on every call and never cached. `available()` receives the
   control normalized by the backend's `control()`, also for marginal means
   (the call's control or the provider's stored default); for marginal means,
   if normalization fails, the plans are checked with the control as given and
   the failure is raised after the plan checks and the request validation. A
   model route raises the failure of `control()` at stage 1, before any plan is
   made or checked (`available()` is not called).
4. `provider$check_plans(plans)` validates across statements.
5. Statements with the same plan `group` are evaluated together (scalar,
   levels, combination, random, random sd, random sd-region, levels of an
   R-squared budget factor, marginal means); the group includes the name by
   which a statement writes its quantity (`plan$written`, see Scale and
   conditioning), so statements that write one quantity differently are
   evaluated apart.
   Point statements under an ordinate backend: stored ordinates at the requested
   values are dropped unless `reuse()` accepts them, `attach()` computes the
   missing ones, the engine checks them with `posterior_ordinate_supports_bf()`,
   the group is evaluated as `"precomputed"` by `.hypothesis_BF_draws()`, and
   warnings and diagnostics are lifted. Region statements use the draws. The
   joint prior sample of factor levels is drawn only for a region without an
   exact route, from the priors the levels' coefficients depend on (never a
   coefficient's `multiply_by` multiplier unless the original-scale transform
   reads it); see priors.md.
6. Results are bound in statement order: labels as written, `label (i)` row
   names, `raw_log_BF`-based BF formatting, merged footnotes, row-keyed
   warnings, and the backend's `bind_diagnostics()` for `density_diagnostics`.

## Random numbers

Draws and prior densities are built during planning without the public `seed`
(the fit-level methods never reseed); `seed` reaches `.hypothesis_BF_draws()`,
the prior-draw route of random-effect region tests, and the `n_samples` prior
draws of a joint region of R-squared budget factor levels
(`.hypothesis_model_plan_execute_R2_levels()`, one sample per group of
statements, drawn with `seed` and the caller's random-number state restored
afterwards) only. The plan cache
does not contain `seed`. The level prior sample is drawn at its first sampled
region, after any random numbers that earlier statements of the call used.

## Caching

One cache per model object (`rlang::hash(provider$object)`), bounded (4 objects,
256 entries, 256 MB each), holds structural plans, draws, and random-effect
selections; the key of a plan contains the component, level component, scale,
conditioning, `n_samples`, and the provider metadata. Backends own their caches
(`clear_cache()`); `hypothesis_cache_clear()` drops the plan caches and calls
every registered backend's `clear_cache()`. The cache is lost with the
session and when the package is reloaded.

## Provider (`hypothesis_provider()`)

`hypothesis_provider.BayesTools_fit()` is the default provider; a model class
starts from `hypothesis_provider(<its fit>)` and replaces callbacks with
`utils::modifyList()`. Fields (defaults are those of the fit provider):

| field | meaning |
|---|---|
| `kind` | `"model"`; `"marginal_means"` for stored marginal means |
| `object`, `fit`, `capability_object` | model object (hashed, passed to backends as `request$model`), its `BayesTools_fit`, object backends compute from (`request$object`; default `object`) |
| `build`, `refit_class`, `caller`, `component_argument`, `ordinate_label`, `random_point_mass_advice`, `transform_scaled_default` | wording and class hooks: build named in refit requests, classes prefixed to `BayesTools_refit_required`, entry point named in reasons (`"hypothesis_BF()"`), the user-facing argument that selects a `components` value in the messages of the engine (default `"namespace"`; a model class whose argument is `component` sets `"component"`), label of the ordinate backends in refusal reasons, sentence ending the random point-mass reason, default scale of `hypothesis_quantities()` |
| `apply_modifiers_capable`, `apply_modifiers_default`, `apply_modifiers` | whether the callbacks read the resolved switch of `hypothesis_BF_model(apply_modifiers = )` from the provider element `apply_modifiers` (set by the engine, never a callback argument; without the capability `TRUE` is refused with `BayesTools_apply_modifiers_provider`), and the `hypothesis_quantities()` default; the plan and draw caches key on the switch |
| `density_methods` | names `density_method` may match, in order (default: registered non-`stored` backends) |
| `components` | `values`, `synonyms`, `default`, `refused` (named reasons), `random`, `advice`; fit provider: `auto`, formula parameters / `model`, `random` |
| `metadata()` | `list(catalog, entries)`; entry columns `quantity_id, parameter, component, term, source, formula_parameter, role, quantity, status, fixed_value, aliases, member_quantity_ids`; alias rows of the extended catalog carry `namespace = component = entry component` |
| `uncovered(resolution, quantity_ids, symbol, metadata)` | refusal list (`reason` plus `type` or complete `class`) for resolved quantities without an entry |
| `sample_parameters(parameter)`, `mixed_posteriors(parameters, conditional, conditional_rule, transform_scaled, n_prior_samples)`, `density_parameter(samples, parameter, sample_parameters)`, `formula_name_map(formula_parameter)` | draws of a fixed target: prior-list names to mix, `as_mixed_posteriors()`, element tested, formula coefficient owners |
| `random` | `select`, `mixed_posterior`, `support` (of the scale requested from `select`), `density_target`, `sd_pair`, `zero_boundary`, `defined_share`, `defined_footnote`, `defined_draws`, `prior_draws` (signatures in `?hypothesis_provider`); a `density_target()` refusal may carry `type` (default `"target"`) and `cause` (default `"random_target"`, or `"original_scale"`) |
| `point_mass_reason()`, `full_ensemble(parameter)`, `combination_hint(plan)`, `check_plans(plans)`, `check_density_control(density_method, density_control)` | optional hooks (default provider: no point-mass text, mixture rule, hint for factor terms with null components, none, none); `check_density_control()` stops to refuse a control before the backend's `control()` wherever that runs (not for `KDE`/`normal` with `NULL`), including the stored marginal-means default |

Marginal-means providers add `inference`, `model_averaged` (logical),
`inference_model` (optional: the `BayesTools_fit` that
`as_marginal_inference()` built `inference` from),
`select(hypothesis, parameter)` (parameter and aliases of a statement),
`density_method_default()`, `density_control_default(density_method)`,
`source_missing_reason` (used when `capability_object` is `NULL`), and
`metadata()` returning `term_map` (its `label`, or `term`, names the terms of
a conditioning event). `conditional = TRUE` selects `inference$conditional`
of a model-averaged provider for the whole statement, otherwise
`inference$averaged`; see Scale and conditioning.

The default provider builds entries from `parameter_catalog(fit)`: fixed
coefficients (a factor term is one `formula_coefficient_group` entry whose
members are its level cells, with an extension quantity of provider
`"BayesToolsHypothesis"`), scalar `parameter` quantities that own a prior
(not indicators, inclusions, or vector-prior components), and supported
random-effect quantities (`sd`, `var`, totals, `cor`, `var_prop`, multipliers;
component `"random"`, canonical names as row labels), and the totals (one per
slice) and the shares of the random allocations of ordered terms (source
`"ordered"`, component the formula parameter, displayed labels as row labels).
The ordered quantities take the random-effect route with the root of their
entry, the canonical name with its trailing bracket in braces
(`mu_f_ordered_allocation{mid}`), because the parser reads `f[share: mid]` as
a level of `f`: the references the resolution matched to the quantity become the
symbol of the root (`.hypothesis_model_ordered_symbols()`) and errors name the
displayed label. A spike-and-slab or mixture total refuses point tests at its
null with `conditional = FALSE` (`BayesTools_point_mass_at_null`), as do its
shares; its draws
carry the component their monitored indicator selects and the exact support of
every component, and a conditional total the support under the priors
restricted to the event, so that several bounded alternatives are reflected at
their own bounds (`.bt_ordered_total_mixture_components()`,
`.bt_ordered_conditioned_support()`); a point
total is fixed by the model; a total with a parameter expression has no prior
law; on the original scale a total is tested only when the scaling leaves the
coefficients of its term unchanged. Contrast coefficients and
the other catalog quantities are refused as targets
(`BayesTools_hypothesis_statement` / `BayesTools_hypothesis_target`). Limits of
the default provider: non-formula vector and factor priors have no entries;
`random$zero_boundary()` marks allocation-derived SDs at 0 without naming an
omission alternative; `conditional = TRUE` for random-effect quantities is what
`parameter_mixed_posterior(conditional = TRUE)` supports (allocation gates, and
the continuous components of a spike-and-slab or `null`/`alternative` mixture
prior of an SD, a variance, or a structured correlation); quantities that
combine several coordinates with point masses stop with its error.

The allocated contribution `r2(x)` is a unitless `R2_part` catalog quantity,
zero on closed draws. Its gate plan follows the open term. Evaluate the
product of the realized total and the within-state share **before** mixing
over gate states. In an ungated split, the fixed or complementary random
fraction and optional child share multiply this amount. Point splits scale
its support or give a structural zero. The negative-log convolution in
`priors-R2-parts.R` evaluates probabilities and ordinates independently of
the display grid. An external variance source declares no R-squared.

The selection of an R-squared budget total, share, coefficient or factor level
keeps the selected quantity's prior law. Its provider entry uses the source
`BayesTools::r2_budget` and retains the catalog's `quantity` kind. A law
unavailable for a kernel
projection or gated configuration produces a target-local
`BayesTools_R2_density_unavailable` refusal in both the plan and the
eligibility table. Under `gate_action = "remove"` the realized `{total}` has
the mixture law of its gate states (`.bt_R2_core_total_components()`, see
priors.md): region probabilities come from its distribution function and point
ordinates from its exact density, through the state branches of
`.prior_region_prior_affine()` and `.prior_density_ordinate_primitive()`;
`= 0` follows the other spike-and-slab totals (a bound of the support given
inclusion, `BayesTools_point_mass_at_null` otherwise; `"{total} > 0"` compares
the atoms). `{full}` has the Beta law of the total with the atom of the
spike. A share is the term's
share of the realized total under either action, undefined where its term is
closed (`definedness = "term_included"`), with its law given the term open
(the mixture over the open configurations, an atom at one where the term can
be the only open term; no atom at zero). With `conditional = TRUE` `{full}`
and a coefficient take their laws within their inclusion events (the Beta
total and the full-model coefficient, without the atom). The event of `{full}` (and of
the realized `{total}`) is the budget's: its slab selected and at least one
retained unit open (`.bt_R2_core_event_node()`, the budget indicator, also
for a budget that closes without a spike); a budget with an always-open
retained unit and no spike has none, so its conditional `{full}` is the
unconditional one. The empty configuration (every unit absent) is never on:
its `{total}` is a point at zero (support `"points"`, atom mass 1, refused as
fixed), it has no inclusion row, and `conditional = TRUE` on `{total}` or
`{full}` is the refusal `BayesTools_no_inclusion_event` with
`event_probability = 0` (`plan$event_impossible` of the point plan), which
`hypothesis_BF()` does not replace by the unconditional posterior.
Other quantities of the fit retain their own eligibility.

The levels of one factor term that a budget owns (catalog levels of one
term, formula parameter, and budget; an interaction term is one factor) are
one factor, as the levels of a `prior_factor()` term
(`R/hypothesis-model-R2.R`, maintainer decision 2026-12-03): a statement that
references several of them selects one entry built for it (role
`"R2_factor_levels"`, members all levels of the term, including those its
contrast fixes), not the per-level entries. Levels of two terms, or a level
and another quantity, stay `BayesTools_hypothesis_ambiguous`.

- Every point side and every comparison of a region side (bounds, intervals,
  `&`, `|`, `!`, complements) is read as a linear combination of the levels
  (`hypothesis_linear_target_side()`), and the identities that the declared
  contrast of the term fixes are substituted before the route is chosen and
  before anything is evaluated (`.hypothesis_model_R2_substitute()`, the
  identities from the contrast metadata of the term's prior,
  `.hypothesis_model_R2_coding()`, never from the numbers of the coding or
  from draws): a treatment reference level is zero and moves to the compared
  value, and the levels of a mean-difference or orthonormal factor sum to
  zero, so the coefficient of the last level is subtracted from the other
  levels (in an interaction, along each such factor; an independent factor
  has no identity). Every later step uses the substituted coefficients. The
  substitution holds comparison by comparison: a comparison without a linear
  form in the levels (`abs(f[c]) > 0.05`) is kept as written for the joint
  evaluation, and the other comparisons of its statement are substituted. A
  comparison whose coefficients all vanish (`f[a] + f[b] + f[c] > 0` of a
  mean-difference factor, `f[a] > 0` of a treatment reference level) is a
  constant and refuses the statement (`BayesTools_hypothesis_fixed`), also
  inside `&`, `|`, `!`, beside comparisons without a linear form, and on
  either side of `vs`. A term whose metadata do not state its identities
  refuses statements with a linear comparison of several of its levels
  (`BayesTools_hypothesis_target`, naming the term).
- Each substituted comparison is brought to its canonical combination: the
  coefficients are divided by the first of the largest in magnitude (so that
  none exceeds one and the law of the combination stays representable), a
  negative divisor turning the inequality
  (`.hypothesis_model_R2_canonical_form()`). A comparison whose quotients are
  not finite, underflow, or are subnormal is not canonicalised and keeps its
  substituted coefficients. Comparisons share a law only when their
  coefficient vectors are identical doubles (`identical()`, no tolerance).
  Comparisons whose canonical coefficients are identical doubles are one
  comparison: they can differ from the written comparisons only on draws
  within rounding of the boundary, which a fitted model does not produce
  apart from exact zeros of closed terms, where homogeneous comparisons
  agree. Combinations whose coefficients differ by more than double precision
  resolves (a ratio near `2^53`) are outside the numerical domain of the
  substitution. A
  statement whose sides all have one combination (`f[b] > f[c]`,
  `f[c] >= f[b]`, `2*f[b] - 2*f[c] > 0.7`, `0 < f[b] - f[c] < 0.35`,
  `f[b] = f[c]`; for a mean-difference factor also
  `-f[c] > 0.35 vs f[a] + f[b] <= 0.35`) is a statement on that combination,
  so equivalent writings give the identical Bayes factor from one law; nearly
  parallel writings take the joint route. The combination is a quantity of
  the term: its catalog key combines the keys of the levels, so its draws,
  its prior law (the term's law restricted to the combination,
  `.bt_R2_functional_law()`), its atoms, and its inclusion event are those a
  level has, and it takes the route of the R-squared budget quantities with
  every density method and refusal of a level (a point without an exact
  ordinate stops with the class a level gets). A combination that is one
  level with coefficient one (a contrast with a level fixed at zero) is
  planned as a statement on that level, with its law and cache.
- Statements whose sides need two different combinations
  (`f[b] > f[c] & f[c] > 0`) are evaluated on the joint posterior draws of the
  levels of their substituted combinations (rewritten onto them when an
  identity changed a comparison), within the inclusion event of the term when
  `conditional`, with the prior probability from `n_samples` draws of the
  term's prior (residual-SD units, without `multiply_by`; the continuous part
  given an open term when conditional), drawn at the evaluation with `seed`.
  On the original scale each level, in both draws, is multiplied by the
  constant of the predictor scaling of its coefficients
  (`.bt_R2_original_scale_factor()`: 1 for a factor, `1 / sd(x)` for an
  interaction with a scaled `x`); a level that combines several fitted
  coefficients there is refused (`BayesTools_hypothesis_target`). A point
  side of such a statement is refused (`BayesTools_hypothesis_statement`), as
  for `prior_factor()` levels.
- A factor split between fixed effects and random slopes projects the
  full-model law with the extra fixed-share shrinker, also on an open
  gate under `"remove"`. Redistribution over partly open split units
  needs a different joint law (`BayesTools_R2_density_unavailable`).
- `hypothesis_quantities()` lists, for a level of such a term, the contrasts
  with the other levels of its term (`contrast_test`, `contrast_test_methods`),
  decided from the structure without the law of a contrast: a contrast with a
  level fixed at zero is the level. Under the exact law, both a level and
  a difference of levels are linear projections with the same eligibility.
  Under kernel laws, a difference requiring multiple coordinates has no
  marginal law even if each level does. A cold call constructs only the
  individual level laws.

## Scale and conditioning

`transform_scaled = FALSE` (fitted scale) is the default for coefficients and
random-effect SDs, variances, and correlations alike. For a random-effect
quantity `parameter_mixed_posterior(transform_scaled = )` takes the fit without
its declared predictor scales and the quantity of that fit's catalog (rebuilt
from the stored coordinates, same quantity identifiers), so the draws, the
declared support and atoms, the prior density, and the conditioning share the
scale (the quantity of `parameter_catalog(fit, transform_scaled = FALSE)`, the
catalog that downstream providers resolve their selections from for the fitted
scale; see [jags-formula.md](jags-formula.md)); the callbacks of the default
provider's `random` read the same quantity
(`select()` status, `support()`, `sd_pair()`, `zero_boundary()`,
`defined_share()`, and the extraction of `prior_draws()`). The coefficient
route extracts through `as_mixed_posteriors(transform_scaled = )`.
`conditional = TRUE` conditions coefficients through
`as_mixed_posteriors(conditional = <parameter>,
conditional_rule = "AND")` and random-effect quantities through
`parameter_mixed_posterior(conditional = TRUE)`: an allocation-derived quantity
within its gates, and an SD, variance, or structured correlation with a
spike-and-slab or mixture prior within the draws whose monitored component
indicator selects a continuous (`alternative`) component, with the prior
restricted to those components and renormalized, as
`JAGS_estimates_table(conditional = TRUE)` conditions the same rows. Selection
priors, unmonitored indicators, other mixture components, and combined
coordinates stay refused.

`conditional = TRUE` is the default (maintainer decision, 2026-12-03, RoBMA
issue 169): a fitted model is tested against hypotheses that restrict the
unrestricted prior of the tested quantity, a region or a point, so the whole
statement is evaluated on the prior and posterior of the included quantity.
`conditional = FALSE` is the opt-in description of the model-averaged prior
and posterior as fitted; there the null component belongs to the hypothesis
that contains its value, and a point null at a prior point mass stops with
`BayesTools_point_mass_at_null`. The earlier warning about tests on the full
ensemble is gone, and `conditional_omitted` is accepted and unused.

- A quantity without an inclusion event is always included, and `conditional`
  does not change its test: a coefficient for which the provider's
  `full_ensemble(parameter)` is not `TRUE` is planned unconditionally, and a
  random-effect quantity whose `mixed_posterior(conditional = TRUE)` stops with
  `BayesTools_no_inclusion_event` (no inclusion gate) takes its unconditional
  posterior. An event of prior probability zero (the condition carries
  `event_probability = 0`, e.g. the empty configuration of an R² budget) and
  other reasons for which a quantity cannot be conditioned stay refusals.
- Conditional draws declare the share of the posterior draws of the fit in
  their event (`posterior_metadata(x, "condition")$probability`, set by
  `as_mixed_posteriors()`, `parameter_mixed_posterior()`, and the conditional
  marginals of `as_marginal_inference()`). The table names the event and that
  share in a footnote (`<name>: conditional on its inclusion (posterior
  probability p).`; for an event of several terms `... on the inclusion of at
  least one of <terms> ...`).
- Every line under a table that names the tested quantity (the event
  footnote, the footnote of the defined draws, and the warnings of density
  backends, which name it from `request$label`) uses the name by which the
  statement refers to it (maintainer decision, 2026-12-03): the reference as
  written (`x`, `f[b]`, `(mu) x`), or for a factor term or the levels of one
  factor the root of its references (`f`); a level request of a factor names
  the level as written (`.hypothesis_model_written_name()`,
  `.hypothesis_model_written_label()`). A term in `<terms>` that is the
  statement's own quantity is named so as well; the others keep their
  displayed labels. Equal lines print once.
- An event without posterior draws is a target refusal that names the remedy
  (`.hypothesis_model_no_event_draws_reason()`): fitting the model without the
  null component for the event of one term, more posterior samples for an event of
  several terms. The message does not point to `conditional = FALSE`, which
  answers a different question.
- Marginal means: a level is conditioned on the event its stored conditional
  marginal declares. `as_marginal_inference()` builds it per level under the
  rule `"OR"` as "at least one contributing parameter is included"; a
  contributing parameter without a null component (and no point prior,
  `.condition_prior_always_included()`) is always included, so such a level
  keeps the averaged posterior. A statement that is one linear combination of
  levels is conditioned on its own event: the combined coefficient weights
  decide which requested labels are active, so a term that cancels (the
  intercept in a difference of two levels) is no part of it, and the result
  equals the same statement on the fitted coefficients. The engine uses the
  stored conditional levels when they carry that event, the averaged ones when
  the event holds in every draw, and otherwise rebuilds the levels within the
  event from `provider$inference_model` and the `"specification"` attribute of
  the marginal inference (`.hypothesis_model_marginal_event_levels()`, cached
  per event). Without them the stored conditional levels are used. A
  conditional statement comparing several levels in one linear combination
  (`g[a] > g[b]`) takes the combination route for this reason; statements on
  several levels that are no single combination need levels with one event.
  Single-model providers always use the averaged marginal means.

## Density backends

`hypothesis_density_backend(name, type, available, control, attach, reuse,
warnings, diagnostics, bind_diagnostics, rescale_failure, refusal_classes,
clear_cache, method, policy, advertised, package)`; registry in the package
environment (`register_hypothesis_density_backend(backend, overwrite)`,
`unregister_hypothesis_density_backend(name)`,
`hypothesis_density_backends()`). Built-ins: `KDE` and `normal` (type `draws`,
evaluated by `.hypothesis_BF_draws()`; `normal` is not advertised) and
`precomputed` (type `stored`, draw inputs only). Names must not differ only by
case; built-ins are not replaceable. Types: `draws` (method `KDE`/`normal`),
`ordinate` (needs `attach`), `stored`.

Callbacks: `available(object, plan, control)` returns `NULL` or a refusal
(`reason`, optional `type`, additional `class`, `fields`); `control(control)`
normalizes and validates (default: no settings); `attach(posterior, request,
control, cache)` returns the posterior with one ordinate per requested value in
`posterior_ordinate` metadata (matching the draws' parameter and condition
metadata) or stops with the backend's own condition; `reuse(entry, request,
control, posterior)` (default `FALSE`; `posterior` holds the entry);
`warnings(posterior, request)` (records with `warning, parameter, level,
label, value`; default reads `diagnostics$warning`);
`diagnostics(posterior, request)` and `bind_diagnostics(list)`; `warnings()`
and `diagnostics()` receive the group's first attach request, never `NULL`;
`rescale_failure(condition, requested, evaluated, label, density_method)` for
variances evaluated through SDs; `refusal_classes(cause)` for the generic causes
`original_scale`, `conditional_random`, `random_target`; `clear_cache()`.
`request`: `kind` (`scalar`/`level`), `route` (plan kind), `object`, `model`,
`parameter`, `label`, `level`, `values` (those not reused), `conditional`,
`condition` (the non-`NULL` of `conditional`, `conditional_rule`,
`condition_key`, `condition_event`, `resolved_condition_event` declared by the
draws' `posterior_metadata()`; `list()` when none), `spec` (`primitive`,
`linear` with `weights` and `prior_density`, or provider specs),
`display_transform`, `density_method`, `inference_type`. The engine owns
bookkeeping only; acceptance rules, thresholds, warnings and their text belong
to the backend.

## Conditions

Engine conditions carry BayesTools classes only: `BayesTools_hypothesis_statement`
(restate), `_ambiguous` (parent `_statement`), `_component_mismatch`,
`_parameter_mismatch` (marginal-means providers), `BayesTools_hypothesis_unavailable`
with `_fixed`, `_target`, `_method`, the classes of `prior_ordinate_status()`
(+ `BayesTools_hypothesis_ordinate`), and BayesTools resolution errors after
`BayesTools_hypothesis_statement`. Backend conditions stay the backend's.
`hypothesis_stop()` raises the same refusals for other entry points of a
package. `posterior_fitted_linear_weights()` raises
`BayesTools_fitted_linear_weights_unavailable` (parent
`BayesTools_formula_transform_unavailable`; fields `reason`, `cause`) for
stochastic formula contribution products; the engine turns it into the method
refusal of cause `"original_scale"` (no fields; the backend adds its classes).
It and `posterior_linear_weight_space()` take the caller's `build` and
`refit_class` for refit requests. `hypothesis_quantities()` returns a 0-row
table of its columns for a model without tested entries.

## Checks

`tests/testthat/test-hypothesis-BF-model.R` (unit, synthetic fits, toy backend,
toy providers), `test-hypothesis-BF-model-review.R` (cached fits: level tokens,
empty quantities, refusal types, backend request conditioning), and
`test-hypothesis-BF-model-fixture.R` (cached fits:
`fit_hypothesis_hcs`, `fit_hypothesis_car`, `fit_hypothesis_spike_ar1`,
`fit_label_random_slope`, `fit_re_summary_point_components`,
`fit_dual_param_regression`, `fit_formula_treatment`). The one-call result must
equal the three-step extraction exactly for the same seed.
`test-hypothesis-BF-conditional.R` (unit, synthetic model-averaged fits of
`helper-hypothesis-conditional.R`: the conditional default, events without
draws, marginal-means events), `test-hypothesis-BF-multiway.R` (unit:
statements with more than two hypotheses against their two-sided statements
and closed forms), `test-hypothesis-BF-R2-levels.R` (unit, synthetic budget
fits without JAGS: contrasts of budget-factor levels against the posterior
odds of their draws, equivalent writings, the laws `hypothesis_quantities()`
constructs, joint regions against exchangeability, the identities of the
coding, identical canonical coefficients, the original scale and a numeric
multiplier at a nonzero threshold, ambiguity),
`test-hypothesis-BF-R2-levels-fixture.R` (cached fits
`fit_R2_levels_treatment`, `fit_R2_levels_gated`, and
`fit_R2_random_treatment`: independent JAGS prior references at nonzero
thresholds, gated budgets with the averaged joint prior of an inclusive
region, a factor split with random slopes), and the certification case
`hypothesis-R2-levels` (live fits: the exact laws of an interaction contrast
and of a contrast beside a random intercept the budget owns, against
independent JAGS prior references).
