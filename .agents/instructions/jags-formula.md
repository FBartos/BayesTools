# JAGS, Formula, and Fitted-Metadata Contracts

Use this guide when changing `JAGS_fit()`, generated JAGS syntax, formulas,
scaling, contrasts, random effects, posterior extraction, parameter metadata,
or marginal likelihoods.

For the rationale and superseded alternatives behind random-summary scaling,
unavailable table values, and parameter-map 17, see
[maintainer decisions](decision-rationale.md).

## Model and execution records

Use `bt_predictor()` once per predictor and pass the named declarations to
`bt_model()`. The sampler owns parallel compiler arguments internally.
Successful sampling commits one versioned source with all chains and their
continuation states. Read its numeric fields through `bt_execution()` and
the joint population through `bt_draws()`. No extension of a view.
Coordinate and display projections must retain the originating row set.

## Keep the Fitting Paths Synchronized

The `prior_g()` binder reserves terms before formula defaults and stores
the centred Gram matrix of their fitted columns with its Cholesky factor
in the shared `g_owner` and `g_term` records. The group emits one normal
vector with precision `(D G D + I - D) / g`. The univariate case uses
`dnorm`. Its scalar aliases are the monitored coefficients or the slab
variables of the existing spike-and-slab nodes. The design multiplier
applies `sigma` in the predictor. Bridge sampling uses the ungated aliases
and g directly, omitting point-fixed g. Its sole joint density contribution
belongs to the first group term, plus the scalar prior of g, even if JAGS
samples reciprocal g or the complement of hyper-g shrinkage. Validate
the complete group on replay. A gated bridge is unavailable.

For blocks owned by an R-squared budget, the known group kernel is
prepared before the SD nodes and reused for sampling. A structured
block's gate leaves its latent correlation in the model. The reported
correlation is undefined on draws where that child is closed. Catalog
and estimates tables read the fitted gate coordinates, including a
budget spike. The level weights of `hcs` and `har` are normalized
Gamma coordinates like the weights over blocks.

Mixtures of ordered prior containers retain constructor and RNG support, but
JAGS formula binding refuses with the ordered-unavailable condition family.
Supported mixture or spike-and-slab behavior belongs on the ordered total.

Named `prior_regularized()` groups claim fixed-effect terms before formula
defaults. Binding uses the fitted factor coding: treatment and independent
coordinates have separate local scales, while mean-difference and orthonormal
coordinates form an exchangeable unit per partner column. Use the same unit
map as random factors. Each centered unit of dimension `d` has one horseshoe
local scale or one group-lasso variance `W ~ Gamma((d+1)/2, rate=1/2)`.
The supplied scale is in the fitted contrast coordinates. An interaction-only
group's explicit contrast must agree with the actual non-indicator factor
codings. If the group owns a constituent main effect, the mismatch check
applies to its own factors and separately declared partners keep their coding.
With an omitted contrast use the fitted basis, including for level summaries
and a product-space zero component.
Keep the shared global and slab nodes
once per group, including when a term belongs to a product-space mixture.
The coefficient is sampled in its fitted units. Bridge sampling uses the
normalized conditional coefficient density and each primitive prior once.
Extension and replay require consistent group declarations across the stored
fit and formula priors.

Unix builds with an explicit JAGS_ROOT or --with-jags-prefix use that prefix's
headers, libraries and version, preserving explicit include/lib/version overrides.
They never inherit unrestricted global pkg-config flags or fall back to unrelated
system headers. No-prefix automatic discovery retains its existing behavior.

`R/JAGS-fit.R` owns the main fitting wrapper. Generated syntax, data,
initialization, monitored nodes, posterior extraction, and bridge-sampling
parameters form one contract. A change to one path must be checked against the
others rather than patched only at the first failing consumer.

- Runtime and settings: `R/JAGS-runtime.R`, `R/JAGS-fit-settings.R`, and
  `R/JAGS-convergence.R`.
- Prior syntax, initialization, and monitors: `R/JAGS-prior-*.R`.
- Formula parsing and prepared designs: `R/JAGS-formula*.R`.
- Bridge context and marginal likelihood: `R/JAGS-bridge-*.R` and
  `R/JAGS-marglik*.R`.
- Posterior extraction: `R/posterior-extraction.R` and
  `R/JAGS-bridge-posterior*.R`.
- Generated deterministic nodes: `R/JAGS-deterministic-nodes*.R`.

The names of the internal nodes that BayesTools generates for a fit are
reserved (`.bt_check_generated_node_names()`, `R/JAGS-fit.R`): a
`prior_list` entry, a `data` entry, or a left-hand side of the model syntax
whose base name is an internal root stops with
`BayesTools_generated_node_name` before JAGS is called, whatever its
subscript, loop, or value, also in a statement that would not run
(maintainer decision, 2026-12-04); every other definition is left to JAGS,
which reports a redefinition itself. The internal roots
(`.bt_generated_node_roots()`) are the left-hand base names
(`.bt_jags_syntax_graph()`) of the emitted syntax of each formula and of the
prior syntax of each entry (its own name excluded), the formula data, and the
R-squared random splits that no syntax defines (not the marginal R-squared,
a catalog quantity and no JAGS node), minus the formula parameters and the
names of their prior-list entries (the coefficients), which the user reads by
contract; a new generator needs no registration. A `data` entry identical to
the formula data of its name is the same data, except for the constants of a
diluted R-squared budget (`<parameter>_<budget>_gate_slab<k>`), which keep
their own stricter check (`.bt_R2_dilution_check_fit_names()`): a `data`
entry of that name is refused also when identical, and so is model syntax
that only reads the name. One definition of a formula
parameter is refused with the same class
(`.bt_check_formula_parameter_priors()`): a `prior_list` entry of exactly the
parameter's name whose prior writes a node of that name (a scalar declaration
of the formula's vector, which ends the R process in JAGS; an indexed entry
and `prior_none()` stay with JAGS). The model `data` is checked
against the formula data before the two are merged; the rest after the
fit-local sampler binding (`.bt_nested_weights_bind()`, which clears a stored
plan) against the prior syntax that the fit emits once
(`.JAGS_prior_list_syntax()`).
`add_parameters` entries only monitor and may name generated nodes. The
specific checks that run first keep their messages and conditions, every
class included (formula coefficients vs `prior_list`, a `simpleError`;
R-squared names; sampler markers), and add `BayesTools_generated_node_name`
with its fields when a clash that the message reports involves a name of the
user (the fields describe the first such clash); the backend anchor keeps its
own error.

Ordinary scalar and vector bridge parameter extraction checks required monitor
names before reading a posterior row and uses `BayesTools_missing_monitored_columns`
(parent `BayesTools_marglik_input`) for absent coordinates. Preserve row-value
shapes and names; a present NA value is distinct from an absent name, and literal
point priors need no monitor.
A bridge target declares its coordinates through the stored or supplied
non-formula priors, the formula priors, and `add_parameters`; a target with none
is refused (`BayesTools_marglik_input`), and only a target whose declared
coordinates are all point-fixed is evaluated exactly. For a fit that stores its
priors, a supplied non-formula prior must have the semantics of the stored prior
of the same name (`BayesTools_refit_required` otherwise, as for formula priors);
supplied names the fit does not store, and stored names omitted from
`prior_list`, stay allowed because callers may integrate omitted parameters in
their callback.
For a block fitted with `random_effects_compile(marginalized = ...)`, the SD
coordinates and priors stay in the bridge target, but under `bridge_context =
FALSE`/`"none"` (the default) the likelihood callback receives neither the SD
values nor the covariance. It reconstructs them from primitive coordinates
(`add_parameters` or its own evaluator), or requests `"marginal"` or `"full"`
(`TRUE`); the bridge does not refuse the default, because callers (RoBMA) supply
their own reconstruction. A refusal with an opt-out is a maintainer decision.
Bridge sampling checks affine rank of varying finite supplied coordinates before
bound transformations, then checks the transformed coordinates separately with
the existing QR tolerance and diagnostics. Constant columns retain the existing
sampler policy. Before each check, finite nonzero columns are rescaled by their
maximum absolute value in a local diagnostic copy to avoid variance overflow
or underflow; actual draws and sampler bounds remain unchanged. This is not a
general nonlinear dependence detector.
Both refusals use `BayesTools_marglik_rank_deficiency` (parent
`BayesTools_marglik_input`), with `rank`, `n_coordinates` after finite/varying
filtering, `n_draws` including duplicate rows, and complete available
`dependent_coordinates` from the QR-pivot tail (otherwise `character(0)`).
`reason = "insufficient_draws"` records `n_draws <= n_coordinates`;
`"dependent_coordinates"` records deficient numerical sample rank otherwise.
These are nonexclusive observations, not certified structural causes or
guaranteed remedies; pivot names are basis-dependent sampled redundancy.
Every marginal-likelihood result has the class vector
`c("BayesTools_marglik", "bridge", "list")`, so bridgesampling's `bf()`,
`post_prob()` and `logml()` apply to it as to the `bridge` objects of 0.3.0; a
single repetition also keeps `niter` and `method` at the top level. Keep the
sampler draws once, in `diagnostics$upstream`: `summary()` and
`error_measures()` forward to it, and a result without one (failed, manual,
exact) stops with `BayesTools_marglik_sampler_result_unavailable` (parent
`BayesTools_marglik_unavailable`).
Such a result (successful, one sampler repetition) prints through
bridgesampling's `print.bridge` as in 0.3.0, plus the iteration-limit line when
`iteration_limit_exceeded` is TRUE; failed, manual, exact and repeated results
keep the BayesTools summary print.
A result computed under improper priors (`prior_jeffreys()`) has the field
`improper_priors`: a character vector of `"location"` / `"scale"` named by the
model parameter (a formula intercept by its node, `mu_intercept`), sorted by
name; it is absent otherwise, so other results are unchanged. A bridge
records the union of the improper priors of its prior lists and of the fit's
own prior list, so a callback that evaluates a fitted improper kernel itself
does not remove it. Print and
summary add one line that lists them; `bridgesampling_object(improper_priors =
)` declares it for a closed-form value. The value is defined up to the constant
the improper priors share: `.model_averaging_marglik_values()` (and through it
`ensemble_inference()`, `models_inference()`, `mix_posteriors()` and
`marginal_inference()`) refuses a set whose fields differ, failed values
excepted (`BayesTools_improper_prior_mismatch`; fields `models`,
`signatures`). `compute_inference()`, `inclusion_BF()` and bridgesampling's
`bf()` / `post_prob()` take numbers or bypass the check.
A formula intercept with `prior_jeffreys("location")` keeps its node and
syntax; with `formula_scale`, its original-scale value is the fitted intercept
minus a linear combination of the other coefficients, so its prior is the same
flat prior and its prior law is unavailable with cause `improper_prior`; the
catalog keeps such an intercept on the fitted scale when the shift reads a
model state (slopes with `multiply_by = "sigma"`) and records
`improper_priors = c(mu_intercept = "location")`; its original-scale draws
have no atoms. Hypotheses whose
prior law reads an improper prior stop with
`BayesTools_hypothesis_improper_prior` (also the levels of grouped marginal
means), which names the parameters (a declared measure refusal carries them
in its `sources`) and every refused statement as submitted, in the order
submitted (a statement with more than two hypotheses, not its expanded
parts). The statements are identified by position (`statement_index`), which
the entry points map through the multi-way expansion
(`.hypothesis_improper_restate()`), never by their text; the statements of a
request are all checked before the refusal. `.hypothesis_prior_draw_selection()`
leaves improper priors out of every draw.
Marginal-likelihood `success` records finite-estimate availability; finite
repetitions remain aggregated even when the known total iteration count
exceeds `maxiter`. Optional schema-1 field `iteration_limit_exceeded` is TRUE
for any known excess, FALSE when all counts are known without excess, and NA
when counts are absent/partly unknown without known excess (also for manual
and exact results). An absent historical field means unavailable telemetry.
Legacy repetition `within_maxiter` remains TRUE for an unknown count, and its
`success` remains finite AND within_maxiter. No field certifies convergence:
upstream totals may include successful retries. Known excess always warns
with `BayesTools_marglik_iteration_limit` (parent
`BayesTools_marglik_diagnostic`; affected repetition rows, maxiter and upstream
warnings) independently of `silent`, which controls progress. Flagged results
print a visible diagnostic; scalar extraction/nonfinite policy stay unchanged.
A `NA` from the bridge likelihood callback is no density: at a posterior draw
the sampler route stops (`BayesTools_marglik_callback_na`, parent
`BayesTools_marglik_input`, with the number of draws), and at proposal draws
it is evaluated as `-Inf` with a warning of the same class that reports the
share of proposal draws. The counts are read from the warnings of
`bridgesampling` (it replaces the `NA` itself), which a regression test pins
against the installed version; the exact route and `NA` priors keep their
refusals. The policy covers `method = "normal"`: `bridgesampling` stops on an
`NA` with `method = "warp3"` with an unclassed upstream error (documented, and
pinned by a test), so a `warp3` callback must not return `NA`.

Every deterministic node BayesTools generates (allocation-derived SDs, scalar
and LKJ correlations, publication weights, the experimental p-hacking nodes,
spike-and-slab and mixture
parameters, the coordinates of ordinary Dirichlet and multivariate-t priors,
formula linear predictors) belongs to one registered family whose
node specification emits its JAGS syntax and carries the R evaluator and the
declared dependencies: `JAGS_formula()` writes the linear predictor from the
node of the fitted design, and `selection_backend_spec()` writes the weights
from the `omega` node specification and the p-hacking constants, null masses,
compositions and `sel_vector_rule` from the `phacking` node specifications (one
evaluator, `.bt_dnode_phacking_quantity()`, serves the registry, bridge sampling
and the marginal-likelihood parameters; a prior without a p-hacking branch
registers no such node, and `selection_backend_spec()` writes its constant
`sel_vector_rule` with the same helper). The `names` and `global_breaks` of
`selection_backend_spec()` change only the syntax it emits: the evaluators
(`JAGS_marglik_parameters()`, `JAGS_marglik_priors()`, bridge sampling) read the
default names and the grid that `JAGS_fit()` emits.
The internal intermediates of random-effect blocks (latent transforms, realized
coefficients, mean-centering locations and their helpers, structured
recurrences) are not families: they are internal coordinates, and the
random-effect reconstruction recomputes block contributions from the
canonical latents, SDs, and correlations.
`JAGS_deterministic_nodes()` lists the nodes;
`JAGS_deterministic_evaluator()` resolves them once into an evaluator
of draws (repeated or one-draw evaluation), and `JAGS_evaluate_deterministic()`
is that evaluator applied once. A prepared evaluator may locate a family's
columns once per set of draw column names, but shares the family's lookup
rules, arithmetic, and checks (values identical to the family evaluator).
Prior draws, catalog quantities, bridge and marginal-likelihood
parameters, prediction, marginal posteriors of formula parameters,
random-effect unscaling, and convergence-role parents use the family
evaluators. Declared dependencies are the coordinates the R evaluator reads. A
new generated node gets a family and a parity test against the JAGS monitors,
not another evaluator. Bias-term specs retain their declared branch count;
finite indicators must exactly index that declaration before inactive zeros
are constructed. Missing or inconsistent fitted declarations require refitting. Intercept priors cannot carry `multiply_by`; it scales
only formula-term coefficients.

A fixed-term `multiply_by` is one finite number (written by
`.JAGS_prior_number()`), one JAGS node reference (a name or an indexed element
such as `tau[2]`, the pattern of random-effect SD multipliers, written as it
is), or one other text that parses as one R expression of model parameters,
model data and numbers that JAGS reads as finite numbers
(`.bt_formula_multiplier_expression_valid()`: no strings, logical values,
integer suffixes such as `"2L"`, or overflowing numbers such as `"1e400"`);
anything else is refused when the formula is compiled with
`BayesTools_formula_multiplier_invalid` (`.bt_formula_multiplier_check()`).
An expression of numbers or data only (`"exp(0)"`, `"k + 1"`) multiplies the
term as any expression does; only a diluted budget decides its role from its
value (below). The
text of one finite decimal number (`"2"`, `" -1.5e0 "`;
`.bt_formula_multiplier_number()`, read as JAGS reads it) is that number:
`JAGS_formula()` stores the number in the compiled prior before anything reads
it (`.bt_formula_multiplier_normalize_priors()`), so its model text, its
R-squared dilution role (`.bt_R2_dilution_prior_role()`: a known offset, not
an uncertain direction) and every R consumer are those of the number, and the
readers of stored multipliers (bridge and prediction evaluators, the
predictor basis, the dilution role, the prior-density and contribution
readers) read such a text as the number (`.bt_formula_multiplier_value()`).
An expression is written in parentheses, `(sigma + 1) * mu_x * mu_data_x[i]`
(`.bt_dnode_linear_predictor_multiplier_syntax()`), also in the mean-centring
re-emissions of the term; numbers and node references keep the text they had
before. Only the JAGS model evaluates an expression. The fit-time
declarations keep it as a `state` named by the expression, its nodes are
formula dependencies (`.bt_formula_predictor_multiplier_dependencies()`), and
every R consumer that needs the multiplier's value refuses it with
`BayesTools_formula_multiplier_expression` (fields `parameter`, `term`,
`expression`; `.bt_formula_multiplier_expression_stop()`): formula evaluation
and prediction, the predictor basis, `JAGS_bridgesampling()` (before
sampling), the effective-coefficient prior laws, marginal posteriors, the
coefficient state of `as_mixed_posteriors()`, `mix_posteriors()`, and the
hypothesis engine, and, with standardized predictors, the original-scale
transform and everything built on it. The original-scale refusal is
formula-wide, also for a coefficient whose original value does not read the
multiplier. The readers of a multiplier (the prior-density split and context,
the formula-contribution draws, the hypothesis engine's linear weights, and
the collectors of the sources of a combination) decide by the classifier
alone: a text that is neither a node reference nor a number is an expression,
also where a prior of the list or a column of the draws has that text as its
name. The internal Beta share of an ordered level (`.ordered_share`,
`.prior_ordered_share_terms()`) is a name of its own list recognised by the
marker of its prior (`ordered_allocation`; `.bt_prior_internal_scale()`,
`.bt_prior_multiplier_node()`). Results that do not use the multiplier (fitted-scale summaries and
catalog quantities, coefficient prior densities) are unchanged. A saved fit
from before stores the unparenthesized text it was fitted with; its R
consumers refuse it in the same way.

The multiplier of a term is the attribute of its whole prior, also of a whole
mixture, spike-and-slab or ordered prior. A `multiply_by` on a prior nested in
it (a mixture component, the spike, slab or inclusion prior of a
spike-and-slab prior, the total or an allocation prior of an ordered prior,
recursively) is not applied by the model and is refused when the formula is
compiled with `BayesTools_formula_multiplier_placement`
(`BayesTools_formula_multiplier`; fields `term`, `placement`, `multiply_by`;
`.bt_formula_nested_multiplier_placements()`), numbers, names and expressions
alike. On the intercept prior any nested multiplier is the intercept error.
A `multiply_by` on a `prior_regularized()` declaration is refused with the
same class (`.bt_regularized_multiplier_stop()`, placement `"the
regularization declaration"`): the term priors of the group carry no
multiplier.

Seeding belongs to the same contract. Initial values are drawn after
`set.seed(seed)`; each chain's `.RNG.seed` comes from `.JAGS_chain_seeds()`
(`sample.int(.Machine$integer.max, chains)` after `set.seed(seed)`, so a
chain's seed does not depend on the number of chains), and automatic restarts
take their seeds from the separate stream of `.JAGS_restart_seeds()`. Every
path that seeds JAGS chains uses these helpers; never derive seeds as
`seed + chain` or `seed + attempt`, which makes adjacent seeds share streams.
Seeded functions restore the caller's `.Random.seed` and `RNGkind()`.
Every mixture, selection and p-hacking bias mixtures included, initializes all
components and draws its starting component from its prior weights
(`.rng_mixture_components()`) inside this seeded scope.
`JAGS_extend()` has no seed: it continues the stored generator state of every
chain, and no extension replays the streams of the fit.

A fit that cannot start is returned, not raised (RoBMA and RoBSA test
`inherits(fit, "error")` and continue): `.bt_fit_error()` gives the condition
of the last attempt the first class `BayesTools_fit_error` and the fields
`phase`, `jags_message` and `attempts`. The step that fails records the phase
on its condition, also on a worker (`.bt_fit_phase()`): `.bt_rjags_model()`
passes the initial values to `rjags::jags.model()` as a function, which rjags
reads only after compiling, so a failure before the read is `compile` and one
after it `initialize`; the JAGS calls of adaptation, burn-in and sampling
(`rjags::adapt()`, `update()`, `rjags::coda.samples()`) are `sample`; a data
block that fails before the first attempt is `compile` with zero attempts;
anything else, including BayesTools' checks and processing of the returned
draws, is `NA`. Only an `initialize` failure appends the remedy sentence to the
verbatim message, naming `restarts` only off the JASP path (one attempt);
restart warnings keep the original message. When the node of that message
("Error in node <node>") is, or has in its expression, the effective SD
`<stem>_xRE_STDx` of a sampled block that the fitted designs record as
mean-centered (the precision `pow(<SD>[j], -2)` prints as `(<SD>[j]^(-2))`),
or is that block's group effects `<stem>_xRE_MEANx` (an SD too close to zero
gives them an infinite precision, reported as "Node inconsistent with
parents"; `.bt_mean_centered_start_block()` resolves the block from the
records, never from the shape of a name), one more sentence says that the SDs
of that block were zero, too close to zero or not finite at the start and
names the remedies (noncentered for
the block, or SD and multiplier priors away from zero), and the condition
gets the field `block`. This is the representability limit of the
continuous-family list of the multiplier classifier below: a continuous law
can underflow to zero, or to a value whose precision overflows, in JAGS
(`Gamma(0.0001, 1)`).

Autofit, `JAGS_extend()` and the default `JAGS_check_convergence()` share one
selection read from the fit's `convergence_role` column. The roles are set at
fit time from the prior list, the parsed model syntax, the fully observed
data names and the formula name maps, never from the draws. Generated
deterministic formula monitors are derived and checked only on request. Unit
correlation diagonals and Cholesky constants are structural. A user
`add_parameters` node is structural only when it is fully observed data or its
deterministic definition has no stochastic ancestor. Indicators and inclusion
probabilities come from their priors, not their names. The latent slab draw
`<parameter>_variable` of a spike-and-slab prior (plain and formula
parameters, random-effect SDs and correlations, ordered and allocation
totals) whose gate can be closed is auxiliary when the compiled model reads
it only in the generated gate definition of its parameter, so that it does
not enter the model while the gate is closed. Any other reader (the user's
model, a deterministic node, an expression prior, a `multiply_by` reference,
a sampler marker), a model in which the gate is not found, and a point
inclusion at 1 (the draw is the parameter) leave it the role of its slab
prior; a constant slab stays structural. A `random_sd_variable` coordinate
that no prior declares is sampled. The slab draw of an R-squared budget is a
private auxiliary node that cannot be named in `monitor`. The default
selection leaves out the full-model R-squared node `<total>_full` of a budget
core under `gate_action = "remove"` (`{full}`, identified from the cores of
the stored prior list, never from its name): its role stays `sampled`, the
realized total stays selected, and a `monitor` that names the node checks it.
Saved fits keep their stored roles. The backend anchor is auxiliary. `JAGS_check_convergence()` reports one message per failed
criterion with the most extreme value, as 0.3.0 did, followed by the sentence
that names the failing parameters (the first five and the number of the
others); the `diagnostics` attribute holds the per-parameter values.
Both automatic-fitting loops check through `.bt_autofit_check()`, with
`allow_not_assessable = TRUE`: fitting stops once every diagnostic that can be
assessed meets the criteria. Assessability is judged from the draws at each
check, per diagnostic: a diagnostic that is not assessable then (a state no
chain has visited yet, constant draws) neither extends the fit nor sizes an
extension, so a quantity that only more draws would reveal is not waited for,
while the computed diagnostics of the same quantity still count. A loop that
stops this way signals `BayesTools_autofit_not_assessable` (parent
`BayesTools_fit_diagnostic`) unless `silent`, with the messages of
`JAGS_check_convergence()`, and does not store it in the `warnings`
attribute, since RoBMA stores its own check's message. `autofit_control` has
no `allow_not_assessable` element (removed after 0.4.0); the argument of
`JAGS_check_convergence()` only decides what that check reports.
With `autofit_control$sample_extend = "auto"` the check runs without
`fail_fast`, so that every selected quantity is assessed, and
`.bt_autofit_extension_size()` sizes the next extension from those same
diagnostics when the loop is about to run it; it computes no diagnostics of
its own. `JAGS_extend()` checks the supplied fit before its first extension,
without R-hat for one chain, whose warning the later checks give. With
`max_time`, `.bt_autofit_time_cap()` then shortens the extension, also below
the 1000 minimum, to what the time left allows at the wall-clock rate observed
on the `max_time` clock (the retained draws per chain run on that clock over
its elapsed seconds), and stops the fitting below 100 draws, also once no time
is left. The first `JAGS_extend()` extension has no rate yet and is not
shortened. Every automatic extension is also at most
`.bt_autofit_iteration_cap()`, the largest multiple of 100 retained draws per
chain whose `draws * thin` sampling iterations fit rjags' signed-integer
`n.iter`; sizes stay whole doubles until these caps apply. The fixed step
keeps `fail_fast` and its size.

The estimates and MCMC diagnostics of an estimates table come from
`.runjags_summary_fast()` (coda's time-series MCMC error, `effectiveSize()`,
univariate `gelman.diag()`, R-hat 1 for equal state occupancy
(`.bt_equal_state_occupancy()`), blank SD and quantiles of inclusion rows, no
diagnostics for columns with undefined draws). `JAGS_summarize_draws()` exports
it for draws a consumer derives (chains stacked chain by chain, `indicator` for
inclusion rows) and returns a table of the same class and columns, so its rows
print as the table's rows for the same draws; it adds no rule of its own. Its
input checks keep that rule well defined: `indicator` columns hold only 0, 1 or
`NA`, and `probs` neither repeats a probability nor gives two probabilities the
same column label (`as.character()`).

`adapt`, `burnin` and `sample` of `JAGS_fit()`, and the `adapt` of
`JAGS_extend()`, count draws at the fit's `thin` (a breaking change after
0.4.0, where `adapt` and `burnin` counted iterations): the backend runs
`adapt * thin` adaptation iterations where a sampler adapts (rjags' `adapt()`
runs none for a model whose samplers need no adaptation), `burnin * thin`
burn-in and `sample * thin` sampling iterations, and the first retained draw
is public iteration `(adapt + burnin) * thin + 1` either way.
`JAGS_check_and_list_fit_settings()` refuses,
before any backend work and naming the four settings, a fit whose last
retained draw `(adapt + burnin + sample - 1) * thin + 1` (double arithmetic)
passes `.Machine$integer.max`; `JAGS_extend()` refuses an `adapt` whose
`adapt * thin` adaptation iterations pass it. An extension of either
function, of fixed or `"auto"` size, is not started, with the iteration-limit
warning (`.bt_extension_fits_iterations()`), when the public number of its
last draw or its `(adapt + sample_extend) * thin` iterations (double
arithmetic) would pass it: a sampler rebuilt for the extension counts its
adaptation and sampling iterations as an integer, and rjags numbers the first
draw `model$iter() + thin` in integer arithmetic. Both functions then run the
whole numbers that `check_int()` accepted (`.JAGS_whole_count()`), as does
`JAGS_check_and_list_autofit_settings()` for numeric `burnin_extend` and
`sample_extend`: rjags thins by `as.integer(thin)` and trims `n.iter` to a
multiple of it, so a `thin` of `2 - 1e-9` would thin by 1. A value below a
setting's minimum is refused also within the tolerance (`check_int()` tests
the bound first). `fit$burnin`, the readiness record and the `adaptation`
record count draws at the fit's thinning, like `fit$sample`. From this
version on, the stored counts of a fit are draws at its thinning; fits saved
by earlier development versions with `thin` above 1 are read the same way,
without a compatibility layer.

The readiness check between burn-in and sampling (`R/JAGS-burnin-check.R`)
runs in the initial run of every `JAGS_fit()` with `burnin_max_Rhat` set, at
least two chains and a block of `D = min(burnin_extend, burnin)` draws at the
fit's `thin` (the last `D * thin` iterations of burn-in) with `D` at least
100; never in `JAGS_extend()` or automatic extensions, and afresh in every
restart attempt. The omitted `autofit_control` elements take their defaults
(`.bt_burnin_check_settings()`); the validator does not fill them in, so that
an explicit `burnin_max_Rhat = NULL` (off) differs from an omission. The
default `"auto"` resolves to `1.7 + 0.9 / chains` (`.bt_burnin_threshold()`,
where `JAGS_fit()` knows `chains`); the record stores the resolved number. A model
whose compiled graph has no sampler (`rjags::list.samplers()` empty after
adaptation, decided in each process before any burn-in sweep; the processes
must agree, else an internal error) is not checked: JAGS draws every monitored
node afresh in each sweep, so the check could only pass and monitoring would
change the stream. It runs its whole burn-in unmonitored, as with the check
off, and records no check. Each
process runs `(burnin - D) * thin` unmonitored sweeps, then the `D * thin` sweeps
of the block with the fit's monitors on at the fit's `thin` (no probability
read-outs, never in the retained chunks) through the shared
`.bt_rjags_samples()`, and keeps its live model. The block's draws are those
JAGS records at the fit's `thin`, the first sweep of each window of `thin`
sweeps as in sampling, so the last checked draw is `thin - 1` sweeps before
the end of burn-in. The coordinator checks the
blocks of all chains in the original order and, under `autofit`, asks for
further blocks of `burnin_extend` draws (`burnin_extend * thin` sweeps, each
checked alone) until ready, `burnin_max_extend` blocks, `max_time` on the
fit's clock (read before a block), or a block that would number the last
retained draw beyond `.Machine$integer.max` (stop reason `iteration_limit`,
with a remedy of its own). Every extension that appends draws (an automatic
extension after sampling and `JAGS_extend()`, fixed or `"auto"` size) is
checked the same way, and for the adaptation and sampling iterations of a
rebuilt sampler (above), before it starts (`.bt_extension_fits_iterations()`);
one that does not fit is not run, and the fitting stops with the last valid
fit and its own warning. Within a few `thin` of the limit, or when a live
sampler continues after an explicit `adapt` near it, rjags' own integer
counter can still overflow; the extension then fails with the backend's
message and the last valid fit is returned. Sampling then continues on the same models; serial, PSOCK
and JASP runs share this staged structure, and only a JASP fit with `autofit`
keeps its workers' models after sampling. On every exit before a staged
parallel run completes (an error, an interrupt, a JASP cancellation) its
unwind path releases the workers' models, unless a worker call is in flight
(an interrupt leaves its reply pending) or failed. The statistic is the split-chain Gelman-Rubin point
estimate over `2 x chains` half-chains for the selection of
`.bt_convergence_select()` (indicators as state occupancies; a requested
state of a categorical indicator is resolved against its declared states,
not the states the block visits, and an unvisited one is constant and not
assessable, while a selector naming no indicator or an impossible state stays
a terminal error), with the
degenerate cases decided on the half-chains (so that the middle draw an odd
block drops cannot decide them) before coda: a value that is not finite in
every half-chain, or all values equal, not assessed; a value that is not
finite in some half-chains only, `Inf` (the chains do not agree); every
half-chain constant at different values, `Inf`; varying half-chains with
equal means, 1. No assessable quantity records
`not_assessable` and neither extends nor warns. An error of the check itself
is not retried as a sampler failure. Only the kept attempt signals
`BayesTools_burnin_not_converged` (whatever `silent` is), after its initial
sampling has finished and before any automatic extension (so that a discarded
restart attempt warns nothing), and stores it once in the fit's warnings. `attr(fit, "burnin_check")` records the check (with
`thin`; `block`, `blocks$draws` and `extension` in draws at the fit's
thinning), `fit$burnin` adds the extension's draws, and the public iteration
numbers count its `extension * thin` sweeps. A
passing check leaves the draws, end states, samplers and warnings identical
to the check off, for any `thin`, unless a monitored node has no observed
descendants: JAGS forward-samples such a node only while it is monitored.

The Windows build of JAGS 5 links its own OpenBLAS and OpenMP runtime; with
the default thread count every larger BLAS or LAPACK call starts a thread
team, which makes models with multivariate nodes more than a thousand times
slower; the draws were identical in every comparison. Every step of a chain
group (serial and on each PSOCK worker) and the data-block generator
therefore run inside
`.bt_with_single_threaded_jags()`, which sets that library's own
`omp_set_num_threads()` to one (`src/r-jags-threads.c`) and restores the
previous count on exit (the count applies to the calling thread, on which
JAGS runs with `n.threads = 1`); elsewhere, or without the library's thread
controls, nothing is changed, and neither option nor environment variable is involved.

Worker connection failures stop fitting retries; new initial values cannot
repair the existing cluster. Preserve the original backend condition. Classify
a transport failure where the worker call fails: an error raised by the
cluster call itself (whatever its wording, fail-closed) becomes
`BayesTools_JAGS_worker_connection_error` with the original as its parent;
an error that a worker returns, or one raised on the coordinator, keeps its
class whatever its message says. If cluster shutdown fails, attempt every remaining worker and close failed
connections before reporting cleanup failure; do not run the runtime finish
callback when worker shutdown failed. Explicit worker-output paths are
call-specific and must not be replayed from a serialized fit.
After a graceful last-valid-fit return, do not recapture `runtime_state` onto
the retained fit from the failed attempt. Serial automatic extensions and JASP
parallel automatic extensions retain their compiled samplers within one fitting
call. JASP progress ticks divide the requested draws into at most five batches.
Only the calling process ticks, after every group completes its batch.
Returned fits store the compiled model text and data, chain states and RNGs.
An explicit `JAGS_extend()` rebuilds the sampler, uses the recorded adaptation
length (or the call-specific override; `adapt * thin` iterations), and starts sampling with zero additional
burn-in. Record the adaptation settings and rebuild status for each extension.
The incomplete-adaptation warning (`BayesTools_adaptation_incomplete`) and the
readiness warning share the parent class `BayesTools_fit_diagnostic`. The
readiness warning lists up to five values above the threshold. It formats the
limit first, with two decimals when that reads back as the threshold and
otherwise rounded down to three, so that the printed limit never reads above
the threshold (a given value just below 1.501 prints 1.500; the automatic
value is computed as one division, so six chains give the double 1.85).
Each listed value then has as many decimals as it takes to read strictly above
`max(threshold, printed limit)`, and where fifteen are not enough the shortest
representation that reads back as the value. Both are formatted and compared
with a decimal point; only the displayed text takes the session's `OutDec`.

The optional `runtime_report` callback (stored as `attr(fit, "runtime_report")`,
replayed by `JAGS_extend()` like `runtime_cache`) runs with
`phase = "report"` in every process that ran chains immediately after every
backend run (initial run including all JASP sampling batches, restart attempts, automatic and
`JAGS_extend()` extensions), also after a failed run, so that read-and-clear
consumers start the next attempt clean, but never after a worker connection
error. Only successful runs enter `attr(fit, "runtime_report_values")` (one
list per kept run, one element per process, `NULL` kept in place; `NULL`
overall when nothing was reported), and only their callback warnings enter
the fit's `warnings`. A callback error leaves `NULL` for its process; after a
callback warning the value is kept. Base `attr()` matches names partially:
`runtime_report` is a prefix of `runtime_report_values`, which is harmless
only because values are never stored without the callback (the reverse
naming returned the callback for absent values); read both with
`exact = TRUE` in package code. It is a separate
callback because released consumers reconfigure on every non-"start" phase of
`runtime_setup`; do not add phases to `runtime_setup` or route reports through
`runtime_cache`. `JAGS_extend()` removes the input's values, so a call without
a successful extension returns none; error fits carry none, and fits without
the callback are unchanged.

Sampler declarations (`sampler_gates` and `sampler_blocks` of `JAGS_fit()`,
`R/JAGS-sampler-declarations.R`) add observed marker nodes
`BayesTools_gate_<k> ~ dbt_gate(<node>, <active>)` and
`BayesTools_block_<k> ~ dbt_block(<node>, <id>)` with data 0 to the final model
text. `JAGS_add_priors()` and `attr(fit, "model_syntax")` stay marker-free; the
BayesTools fit keeps the markers and their data, so extensions recompile them.
A marker's density is 0 at 0 whatever its parents, so the posterior does not
change. The factories `BayesTools::GatedSlice` and `BayesTools::FactorSlice`
(`src/samplers/`) claim only a node whose marker is observed at 0 and names the
node itself as its first parent (and, for a gate, whose node is no ancestor of
`<active>` through any path); a declared node that no factory claims keeps a
stock sampler, possibly another one than without the marker, because conjugate
samplers do not recognize a marker child. Gates are declared only for the
continuous, non-point leaves of a publication-bias mixture branch whose nodes the final
text uses only in the branch's own statements and, multiplied by the branch's
activity test, in the composition (otherwise the branch is declined with its
reason). Branches, leaves, node names and activity tests come from the
emitters' node specifications, never from name patterns. For a bound nested
selection pair the shared weight leaves are active under either label, and
the fine-only leaf is active under the fine label. Shared declaration rows
have a missing single branch ID and retain the full activity expression.
A closed gate draws
its node from the node's own distribution and keeps the previous value when a
deterministic descendant would not be finite. That restore is exact for the
gates `JAGS_fit()` writes: there a non-finite descendant makes the composed
node, and with it the likelihood, undefined. A hand-written `dbt_gate` on a
node with a descendant that can be non-finite while the likelihood stays
defined would restrict that node's prior to the finite region. Blocks expand prior names to
scalar leaves; `sampler_blocks` may be a function of the combined prior list,
called once in the declaration step, so callers can select formula priors by
their final names and attributes. `JAGS_sampler_sources()` reports these same
block leaves or their reasons for decline from the bound prior list before
compilation. A block of fewer than two leaves is declined
(recorded, not an error). A random-effect prior joins a block only as a simple
continuous scalar prior (a direct random-effect SD or a scalar structured
correlation, a leaf under its own name), a plain allocation SD, or Dirichlet
allocation weights; spike-and-slab, mixture, ordered, point, discrete, vector,
inclusion, and other random-effect priors (factor SDs, summary priors) are
refused with `BayesTools_sampler_declaration_error`. The total of an R-squared
budget stands for its sampled total: an ungated budget's plain Beta total is a
leaf under its own name, and the core of a budget with inclusion gates, a
spike-and-slab total, or terms its formula lacks contributes its stochastic
total node (`.bt_sampler_R2_core_total_leaves()`), under each convention where
the convention is available (`gate_action = "remove"` admits only the common
one for such a budget): the Beta total `<total>_variable` under the common and
conditioning conventions, the Gamma coordinate `prior_par_H_<total>` under the
linked convention; never the realized total `<total>` or `<total>_full`,
which are deterministic. The gates, the budget indicator, the inclusion rate
and the allocation coordinates keep their samplers. A bound R-squared term
(its coefficients are deterministic) and the empty configuration (the formula
lacks or excludes every term) are refused. The factor slice sampler holds a
member strictly inside its support (it slices on the log-odds of (0, 1) and
the log of (0, Inf)), so prior mass that doubles round to an endpoint is not
sampled. For budget totals this is a rule: a total with more than
`.bt_sampler_endpoint_tolerance` (1e-4) of its prior mass, at each endpoint
separately, where a double rounds it to zero (below 2^-1074, slightly
conservative: the midpoint is 2^-1075) or to one (1 - x below 2^-54) is
refused like any other unsupported member; the reason names the law, its
shapes, the share and the endpoint. The rule reads the Beta laws the total can
reach, whose masses are monotone in the open concentration: the law of the
largest open configuration the gates can take (every unit of the formula
open; under table-backed dilution the largest configuration with positive probability in
the gate table, `.bt_R2_dilution_joint_rows()`, as aliased terms are never
open together), and under the conditioning convention also the law of the
smallest open configuration (`.bt_R2_gated_min_shapes()`, shared with the
shape validator) and the reference pair (a, b) where no term is always open.
Under the linked convention that law is Beta(A_open, b), and only its mass at
one binds: the block member is `H`, and where `H` is negligible against the
open coordinates the realized total rounds to one and the model fails, while
a total at zero comes from the allocation coordinates, which are not in the
block (the mass at zero of the checked law is a conservative extra). An
ungated total's shapes are always numeric (`prior_R2()` admits no expression
or truncation for it). Every other prior (plain, truncated, factor and
random-effect Beta priors, Gamma and inverse-gamma priors) has no such rule
and joins a block as before. A fit with a marker requires the
BayesTools module and package (workers included), and
`attr(fit, "sampler_declarations")` records the declared and declined items,
which `JAGS_extend()` keeps. Its `gate_claims` table reconciles each gate
with the actual JAGS assignment when the declared name or a direct copy
from the weight emitter identifies exactly one member. Ambiguous matches
and missing assignments are unresolved. Both samplers report incomplete adaptation until
their first update in adaptive mode and draw only from the chain's JAGS
generator. The factor slice sampler sums the full conditional itself and, like
the stock slice sampler, stops with a node error when the density is NaN or +Inf
at a proposal or the current state (a NaN is no evidence of zero density, so a
rejection could silently truncate the target). With the defaults
the model text and data handed to rjags are those of a fit without
declarations.

The orbit sampler of the full-model R-squared is the rule `r2_orbit` of
`sampler_policy = "default"` (the sampler policy paragraph below; measured on
MetaCentrum, `research/budget-samplers/README.md`, "Orbit campaign"). Under the
rule `JAGS_fit()` declares every fixed-only R-squared core that removes and has at least
two units, absent-only cores included, with
`BayesTools_orbit_<k> ~ dbt_r2_orbit(<total>_variable, <eta>[1:U],
c(<open_u>, ...), c(a, b), c(<alpha_u>, ...), <k>)`
(`R/JAGS-sampler-r2-orbit.R`); without a policy and under `"jags"` nothing is
declared, and a prior list without such a core declares nothing. The factory
`BayesTools::R2Orbit` (`src/samplers/BTR2Orbit.h`), tried before the other
module factories, verifies an untruncated `dbeta` total and `dgamma(shape, 1)`
coordinates with fixed parameters equal to the declaration, embeds the samplers the later
factories give the core (and the free nodes of its declared blocks), and after
them proposes a move that keeps W_o and the open shares p_O: E' ~ Gamma(A),
the open share S' from p(S | W_o) (an exact Beta draw at a = A, otherwise
three slice steps in logit S), q_C' ~ Dirichlet, accepted with the
likelihood ratio of the core's stochastic children. The ratio is 1 when only
the budget's own coefficients read the core; another node that reads the
full total, an `eta` or an allocation (such as
`R2_model(sigma = "<total>_full")` of a second formula, or user syntax) can
make the move reject (its ratio can also exceed 1). It
declines with a recorded reason otherwise, also a core with a claimed node
that is a parent of an observed `sum` or `dsum` (directly or through
deterministic nodes): JAGS samples all the parents of such a constraint in
one sampler of its own, which the factories offered only the claimed nodes
cannot make. A hand-written declaration whose total is observed or fixed is
not examined (the factory starts from free totals): it leaves no decline,
and its record would have the status `"not reported"`; public inputs cannot
produce one, since data that supplies a generated total and syntax that
defines one are refused (syntax may read it). A budget whose total or
coordinates user syntax censors (`dinterval`) can fail to initialize under
`"default"` ("Node inconsistent with parents"): JAGS's censoring sampler
(`bugs::Censored`) needs the censored node to have no other stochastic
child, and the marker is one; such a model is fitted with
`sampler_policy = NULL` (a known limit, not handled).
`attr(fit, "sampler_declarations")$r2_orbit` records each
declaration, the decision, the embedded samplers and the move's counters
(adaptation, burn-in and sampling; summed over workers and the runs that
report them). The decision is that of the latest run, `"not reported"` for
a core it does not report: an extension compiles the model again and the
factory decides again; a run that continued the compiled models of the
previous one keeps the earlier decision of every core and adds its
counters (the native store drops a decline R has read once another model is
compiled). Parallel workers of one run that decide differently (status,
reason, or an owner's embedded samplers and number of claimed nodes), or a
core that only some workers report, give the status `"mixed"` with each
worker's decision as the reason, and no embedded samplers or claimed count
where the workers' values differ (`.bt_r2_orbit_workers()`,
`.bt_r2_orbit_runs()`). A fit that ends with an error records every core as
`"not reported"`; a `JAGS_extend()` call that returns its input fit (no
extension succeeded) keeps the input's record. The native store
keys decisions and counters by a compile generation that R starts before it
compiles a model and keeps with it (`.bt_r2_orbit_reset()`, attribute
`r2_orbit_generation`), so a model compiled in between, such as a fit inside a
`runtime_report` callback, leaves another model's counters alone; markers that
share an id are all declined (every marker of the model counts, on each of
the factory's passes).
The posterior of the compiled model is unchanged: every child of the
budget's own likelihood reads `(r, eta)` only through `(W_o, p_O)`, and the
move changes only the coordinates these leave free (`E`, `S` at fixed `W_o`,
`q_C`), drawing `E` and `q_C` exactly from their conditionals and `S` exactly
at `a = A` or by slice steps that leave its conditional invariant. The
proposal is reversible under the prior of `(r, eta)` and accepted with the
likelihood ratio of every stochastic child (also another node that reads the
total or a coordinate), so the move is a valid update of the full
conditional. A fit without the rule has the
model text, samplers and draws of a fit without the sampler.

The sampler policy (`sampler_policy` of `JAGS_fit()`,
`R/JAGS-sampler-policy.R`; decided by the maintainer on 2026-12-04) is `NULL`,
`"default"` or `"jags"`. `NULL`
is the fit without a policy, bit for bit, with no record. `"jags"` checks the
five `sampler_*` arguments for type and syntax and then sets them aside (no
marker, no joint callback, no probability recorder, no nested weights): they
are not used, so their references to model nodes are not checked and their
functions (a `sampler_blocks` function, the `sampler_joint` callback) are not
called. It names those set to a non-default value in the record, without a
warning, and applies no rule. A model whose assembled syntax uses a sampler
marker distribution of the module (`.bt_sampler_marker_distributions`:
`dbt_gate`, `dbt_block`, `dbt_r2_orbit`; after `~`, comments excluded) or calls a tag
function of its finite sampler (`.bt_sampler_finite_functions`) is refused under
`"jags"` with `BayesTools_sampler_policy_error` before any backend work
(`.bt_sampler_policy_check_markers()`); the scientific distributions of the
module (`dbt_invgamma`, `dbt_moment`, `dbt_lkj_*`, `dbt_jeffreys_*`, ...) stay
available.
`"default"` applies the rule names of `.bt_sampler_policy_rules()`; each rule
is one function (`.bt_sampler_policy_rule()`) returning what it fills of the
declarations a caller left undeclared, and the first rule that fills a
declaration gives it. Explicit declarations always win: `random_block()` and
top-level `prior_random()` parameterizations, `sampler_blocks`,
`sampler_gates`, `sampler_joint`. Rule `mean_centered` fills the top-level
parameterization of a `prior_random()` that declares none (`NULL`, the
constructor's default): the formula compiles exactly as under
`prior_random(parameterization = "mean_centered")`, so its blocks record
`parameterization_origin = "default"` and their fallback reasons. Without a
filling rule `NULL` is resolved to `"noncentered"` at the entry of
`.bt_JAGS_formula_compile()` (`.bt_prior_random_resolve()`), before any reader
of the object; no fit stores a `prior_random()` object, so stored fits of calls
without a policy are unchanged. The rule set of `"default"` lacks it until
the maintainer adds the mean-centering rule after a MetaCentrum run over
glmmBMA's battery and RoBMA's scenarios; tests reach it by mocking
`.bt_sampler_policy_rules()`. Rule `r2_orbit` (the rule set of `"default"`)
declares the eligible R-squared cores to the orbit sampler (above); a model
without one compiles as without a policy. A caller's `sampler_blocks`,
`sampler_gates` and `sampler_joint` keep their samplers, which the orbit
sampler embeds for the core's nodes and any declared block containing one
(a block of `sampler_blocks` that names the budget's total contains
`<total>_variable`, and the owner claims the block's other nodes; certified
in `test-certification-R2-orbit.R`). With the totals of two budgets in one
declared block, one core's owner claims the shared block, the other budget's
total included, and the other core records `"declined"` ("a node of the core
is sampled by another sampler") and keeps the stock samplers of its
allocation coordinates; with the totals in separate blocks both cores are
owned.
A fit under a policy stores `attr(fit, "sampler_policy")`: `name`, `rules` (the rule names that applied),
`choices` (`rule`, `parameter`, `target`, `value`, `replaced`, `reason`; one
row per core declared under `r2_orbit` with the formula `parameter` that owns
it (`NA` for a budget bound outside the fit's formulas, such as the priors of
a `JAGS_formula()` output passed to `JAGS_fit()`; the declaration stores the
same), the core's prior name as `target`, `value = "orbit"`, `replaced = NA` and the
number of units in `reason`, then one row per sampled block that took a
filled parameterization, in design order; `rules` names `r2_orbit` only when
it declared a core) and `ignored`; error fits keep it too. A choice of a rule is traced through
the record's `choices$rule`; `JAGS_sampler_sources()` is unchanged in step 1
and does not report the policy. The rule set may change between
versions, so no rebuild or extension executes a rule; the fitted design is
the only source of what a rule chose. `JAGS_extend()` keeps the record with
the compiled model. A rebuild against a fitted or carried design (the formula
rebuild of `JAGS_bridgesampling()`, `JAGS_formula_draws()` on draws that carry
a design) compiles an undeclared top-level parameterization as
`"mean_centered"` when a block of that parameter's fitted design, sampled or
marginalized, has `parameterization_origin = "default"` and as
`"noncentered"` otherwise
(`.bt_formula_design_undeclared_parameterization()`); the blocks then replay
their fitted resolutions and reasons (`random_default_parameterizations` of
`.bt_formula_rebuild_state()`). A record naming a rule this version does not
know is therefore no reason to refuse. A fresh compilation (`JAGS_formula()`,
`JAGS_formula_draws()` without a carried design) takes `"noncentered"`.
Restarts reuse the compiled model call, so the rule set is read once per
`JAGS_fit()` call. `.bt_sampler_policy_fit_record()` checks a record before
the bridge rebuild and the extension use the fit, with
`BayesTools_refit_required` when it fails: the outer shape, character
`choices` columns without `NA` in `rule`, `target` and `value` nor in the
`parameter` of a row of another rule than `r2_orbit`, each `choices$rule` in
`rules`, `ignored` within the five argument names
(`.bt_sampler_policy_ignorable`), each `r2_orbit` row naming the pair of
formula and core of one declaration of
`attr(fit, "sampler_declarations")$r2_orbit` (its formula `NA` or with a
fitted design) with `value = "orbit"`, and each other choice row naming a sampled block
of the fitted design of `parameter` with `parameterization_origin =
"default"` and `parameterization_resolved` equal to `value`.

The block source rules share the bound prior metadata and naming helpers
with the prior emitters, including factor dimensions and the Dirichlet
auxiliary names. `JAGS_mixture_sources()` reads the mixture and selection
node specifications used by the emitters for branch components and global
selection bins. The prior-root map in `R/JAGS-prior-roots.R` serves
ordered and regularized name-collision checks and includes deterministic
names and array shapes. After sampling, `R/JAGS-parameter-coordinates.R`
combines retained columns with bound priors and formula metadata. The
catalog builds semantic quantities and extraction keys using those
coordinates. In the fitted coordinates, `monitor_status = "sampled"` means
draws were retained, including when the compiler evaluates a deterministic
R-squared coefficient from its sampled source. The native sampler table
records actual assignment and may name a coordinate by an equivalent
compiled alias.

Package sampler callbacks receive the bound priors, finalized formula designs,
and combined input data once. Their typed declarations add fresh observed
zero markers or terminal deterministic tags after the legacy gate scan.
Tags use the lowercase prefix of a declared provider module with a fixed
finite value at every admitted parent value. Reserve each tag function for
annotations and register it without aliases. JAGS can reuse a compiled
logical node for identical calls, so the scientific model cannot call the
same tag function. Tags have no observed data
entry, cannot be read by the model or any other declaration, and are excluded
from scientific monitors. The internal finite readout functions are reserved
for the recorder. An observed marker uses the BayesTools block marker
or a distribution prefixed with `d<lowercased-module>_`. Only the scientific
gate scanner emits `dbt_gate` in this API.
Its gates take priority over `dbt_block`. Declare BayesTools FactorSlice
blocks through one fitting argument to avoid ID and compiled alias collisions.
Marker references must come from model relations or inputs. Each extra
data key must appear in a marker reference.
Providers must implement a normalized point mass at zero
for every admitted parent value. Store the validated declaration plus the final
model text and data. Compiled sampler ownership comes from the rjags
assignment table. Gate claims resolve against emitted aliases. Parallel
fits preserve each worker's table and chain IDs if the tables disagree.
Gate ownership is summarized across workers, with a mixed status when
the ownership differs. Recorded indicators must agree across workers
on readout availability and column labels.

Explicit finite-indicator requests add terminal tags after gate analysis.
Before compilation, place the recorder immediately before the active stock
`base::Finite` factory so all earlier owners, including joint updates, keep
their claims. The virtual monitor resolves the compiled marker's target by
identity. Aliases of one indicator share its recorder, and other owners give
a named null entry. Open the virtual monitors in the same `coda.samples()`
call as the scientific monitors. The sidecar follows the scientific samples'
retained chain order and iteration labels through extension. Its columns stay
outside convergence diagnostics and parameter coordinates.

The factor slice algorithm itself is the installed header-only kernel
`inst/include/BayesTools/factor_slice_kernel.h` (namespace
`BayesTools::factor_slice`, standard C++ without JAGS or R types; contract at
its top): `Coordinate` (the member transforms), `slice_along()` (one univariate
slice update along a direction, templated on the log density and the uniform
and exponential variate sources) and `Axes` (directions, widths and their
adaptation). `src/samplers/BTFactorSlice.cc` keeps only the JAGS side. RoBMA's
block sampler builds on the same header through `LinkingTo: BayesTools`, which
acts at build time: RoBMA picks up a header change only when it is rebuilt.
The back-transforms are the original quotients wherever `exp(|u|)` is finite
and the log-scale distance from the nearer bound only beyond that; there an
interval member reaches values at subnormal distances from a bound, as a
one-sided member always could, and a model whose density is not finite at such
a value stops the fit with the non-finite density error. Precision limit: the
sampler holds a bounded member through its distance from the anchoring bound
(for an interval, the nearer bound; near the centre, the span), so it resolves
the member only relative to that distance: to about 16 significant digits of it
near the centre of an interval and to about 14 to 15 for a one-sided bound or
close to a bound. A posterior much narrower than that distance is sampled on a
coarse grid, with wrong moments or a chain that can freeze; this is not
detected. Measured on development (a standard normal, 10,000 draws): symmetric
bounds at 1e13 give 1,969 distinct values with correct moments, at 1e14 296
with moments within Monte Carlo error, at 1e15 34 and an SD 15% too small, at
1e16 3 to 5 and an SD up to 60% too large (some chains freeze), at 1e17 a
frozen chain; one bound at a distance of 1e12 gives 1,416 distinct values, 1e13
188, 1e14 11, and 1e15 a frozen chain. The ratio of the distance to the
posterior scale decides (the kernel header lists further measurements).
Convergence diagnostics can pass on such coarse grids; frozen chains are not
assessable or fail R-hat. There is no check of the bounds or
of the starting values: starting values are prior draws, which lie far from a
bound for vague priors whose posterior does not, and a member far from its bound
in large units samples correctly; a refusal at a starting distance above 1e10
was tried and withdrawn in the release audit of November 2026. For such a
member, declare the block
without the node; removing the bound instead is valid only when it excludes no
posterior mass. A two-sided member whose span `upper - lower` is not finite
stops the fit at construction with a "Factor slice sampler:" node error. An
additive constant so large that the log densities lose their differences
breaks the slice arithmetic itself. The kernel's
numerical behaviour is pinned by FactorSlice's seeded draws: a change must keep
them bit-identical (compare the draws of the certification case's sampler tests
between the two builds with `identical()`) unless the algorithm is meant to
change. `test-factor-slice-kernel.R` compiles a toy that includes only the
header and samples a bivariate normal; the installed headers enter the
fit-cache and certification keys with `src/`.

Do not silently repair malformed covariance matrices, alter prior bounds, drop
formula terms, or substitute a different likelihood target. If a covariance
structure requires intersecting a prior with its mathematical support, make the
normalization explicit and preserve the existing warning or validation
contract. Invalid inputs and unsupported paths must fail with a targeted
condition.

## Formula Coordinates and Scaling

Coefficient-transform target schemas include the existing `state_dependent`
map type. Fixed exponential outputs must be finite and strictly positive;
underflow remains unavailable rather than a structural zero. Manipulated
continuous marginal grids use `c(-1, 0, 1)` in fitted/SD or original view units.
Public linear-target coefficient/threshold range loss retains the existing
typed hypothesis numerical refusal, without rounding or clamping.

Selected existing terms preserve the fitted terms' variable order, coding,
raw columns, levels, and concrete contrasts on the actual matrix input.
Equivalent interaction orders resolve before prior lookup. Selected replay
requires only its own predictors and checks raw column identities.

Expression-valued scalar point coefficients retain a compact private owner
from the actual full prior declarations and needed model data. Its original
AST and array dimensions are independent of prediction rows. R replays a
location from the text written into the JAGS model for it, with the numeric
constants as JAGS read them from that text (as for `expression()` terms),
never from R's reading of the AST's constants. The writer removes a nested
`expression(...)` from the text, as BayesTools 0.5.0 did
(`.bt_prior_expression_text()`), so the model of such a location can be
another expression than the declared call, with other names and parents; it
keeps the model it had and has no replay (`unsupported_point_expression`, as
in 0.5.0), whatever `scipen`. An owner of
version 2 stores the call of the written text (`.bt_prior_expression_text()`),
validated independently of `OutDec`, `scipen` and `digits`. A version-1
owner (BayesTools 0.5.0, whose fit wrote the `deparse()` text, 15 significant
digits) validates its label as a `deparse()` text of the location (the
tokens of the location, each constant within two units of the fifteenth
significant digit of the declared constant, at most 2e-14 of it, in the
decade of the largest power of ten whose double is at most the constant: the
writer's `scipen` chose its
notation, and R's formatter can write the last digit differently by notation
and platform) and its stored call by structure, with the constants JAGS reads
from the label in place of R's doubles, so neither the reader's options nor
the platform's parser or formatter refuse a genuine owner; which text within
that precision the fit wrote is not checked. It replays the stored label
with the constants JAGS read from it; unreleased builds between #159 and
version 2 replay as version 1. The parents of a point are the symbols of
its location. A design rebuilt for fitted draws
(`JAGS_formula_draws()`) keeps the generation of the owner it carries: a
version-1 owner keeps the fitted label of a location it holds and writes the
`deparse()` text for another. Supported replay
uses the bounded expression grammar in scalar mode, with no loop `i`, through
the registered `point_expression` family; missing parents, syntax, scalar,
index, cycle and owner failures remain distinct typed unavailability.
Valid monitors supply ordinary values first; explicit replay replaces stale
derived values from available parents. A monitor-only coefficient can supply
its dependent formula without claiming the coefficient was recomputed.
Affected missing owners require refitting. These additive owners leave
unaffected formula/map schemas unchanged: expression points were already
derived in map schema 10, and their new declared parents are compiled at
the actual owner. Full public bridge prior-expression refusal remains:
`JAGS_bridgesampling()` refuses any prior with a parameter expression
(also a mixture or spike-and-slab component) after its checks of the fit,
the `prior_list` names, `add_parameters` and `add_bounds` and its refusal of
discrete priors, whose errors it does not replace, and before any prior
density or callback evaluation, with
class `BayesTools_marglik_prior_expression`
(parent `BayesTools_marglik_input`), naming the declared priors and their
formula parameter in the field `parameters`. `JAGS_bridgesampling_posterior()`
called directly gives the same condition, naming its `prior_list` entries
(with an empty formula parameter), after its checks of the types and shapes of
`posterior`, `prior_list` (also its names: fully named, without duplicates,
`.check_prior_list_unique_names()`), `add_parameters` and `add_bounds` and
before its refusals of spike-and-slab and mixture priors.

Bridge fixed and random reconstruction use one explicit natural state:
retained scalar constants, decoded ordinary/formula-prior values, genuine
sampled extras, and then available reconstructed formula parents. Natural
owners override transformed row aliases; malformed or contradictory owners
never fall back. Scalar SD and marginal batch/cache routes forward that state.
Prediction data cannot shadow retained multiplier constants.

Fixed-factor contrasts belong to `prior_factor()`, independently of the
terms a formula has. A formula's fixed-effect terms and random-coefficient
blocks (below) follow its coding mode,
`attr(formula, "coding")`: `"declared"` (default, also when absent) or `"R"`;
other values are refused. The mode is read once by `JAGS_formula()` and
stored in the design (`coding`) with the code of every variable in every term
(`factor_codes`, shaped like the terms `factors` attribute: 1 = the factor's
contrast, 2 = level indicators). Every fixed design (fitting, the term cell
grid, prediction, marginal means, selected-term replay, bridge sampling,
unscaling, R-squared dimensions) is built by `.bt_coded_model_matrix()` from
those codes, and every consumer reads a term's coding from the codes or the
term's `factor_contrasts` (`contr.independent` for indicator coding), never
from the formula's structure. `.bt_model_matrix()` compiles every logical
column with the treatment coding (`FALSE` = 0, `TRUE` = 1) whatever
`options(contrasts)`; every rebuild of a stored design (fixed and random
replay, prediction, bridge sampling, `JAGS_formula_draws()`) codes a logical
by the contrast its stored model matrix recorded (`contrasts`, 0.5.0 recorded
the session option), and by treatment when it recorded none. Unscaling does
too: a random block's specification takes the block's recorded contrasts, and
a fixed specification, which records none, is completed from its owning design
wherever that is at hand (`.bt_formula_scale_with_logical_contrasts()`: the
scale list with the designs, formula states, the coefficient route,
`as_mixed_posteriors()`, estimates tables, prior samples). Non-treatment
contrasts only are carried (`logical_contrasts`), so new fits keep their
specifications. A specification without its design (`transformed_prior_density()`,
`plot_transformed_prior()`, `ensemble_estimates_table()`) uses treatment and
refuses with `BayesTools_refit_required` when the rebuilt columns differ (its
raw-column guard). A fixed term codes a logical by its contrast wherever it
occurs (indicator coding is refused), so a fixed map depends on that contrast
only through the column names; random blocks may code a logical by level in
one term and by its contrast in another, where the basis itself matters.
Designs saved by 0.5.0 or earlier have no mode or codes: their terms'
`factors` attribute (R's rule for lower-order terms, the intercept added) is
the code. Recompiling a formula for an existing fit (bridge sampling,
`JAGS_formula_draws()` on draws carrying the parameter's design) passes the
stored design's rebuild state (`.bt_formula_rebuild_state()`: the fitted mode,
the recorded logical contrasts, and the stored or legacy-derived codes of each
random-coefficient block, also for `random_effects_formula()`
objects, which keep their input's attribute) to the internal compiler
`.bt_JAGS_formula_compile(rebuild = )`; for a 0.5.0 design the mode is the
internal `legacy` mode, which only that state sets (the public attribute
accepts only the two strings), and which rebuilds it with those codes and
stores no mode or codes. An explicit attribute must give the fitted codes,
otherwise it stops with `BayesTools_formula_transform_unavailable`
(`coding_mismatch`), also through `JAGS_bridgesampling()`.
`JAGS_formula_draws()` replaces a carried design only when the rebuilt one has
its columns and basis up to the order of the terms (but a `prior_R2()`
budget's in the fitted order, below) and gives the draws the
model they were fitted with: a rebuild evaluates existing draws, so inputs that
only spell that model otherwise (another prior of a sampled SD or correlation,
another parameterization) are accepted and exact
(`.bt_formula_rebuilt_design_check()`: each fixed column's name, coefficient,
codes, recorded contrasts and factor levels; each random block, matched by
name, its columns in order and their contrasts, and, by the bridge's
comparisons restricted to what the draws mean
(`.bt_random_effect_rebuilt_block_differs(rebuild = TRUE)`), its grouping
variable, SD sources and multipliers, correlation settings and known group
covariance; and the covariance structure when either is `cs`, `hcs`, `ar1`,
`har` or `car`, since an `ar1()` and a `cs()` block of one index share their
columns and parameters), otherwise `BayesTools_refit_required`. The SD record
of a one-column block is the kind of its own SD or the name, shape, declared
`inputs` and `values` of an external source, since `id()` names its own SD by
the structure: a one-column `diag()`, `us()` or `id()` block is one block, and
a relabel to or from `id()` is evaluated through monitored coefficients
(latents alone stop with `BayesTools_refit_monitoring`). The correlation record keeps the
type, structure, unit columns, rho and parameter names, a fixed correlation as
a number with its `rho_scale`, and the CAR fields; it leaves out `eta`, the
prior and sample names, primitives, bounds, the `rho_scale` of a sampled
correlation (the draws hold the correlation, which both scale directions read
exactly) and the node names a centered compilation
derives. Before the check, each rebuilt `parameter_source(values = )` source
takes the callback of the carried source with its name, shape and declared
`inputs` in the matched block (matched as the check matches them) or
allocation (by its label), the sources of one key paired by their order
(`.bt_formula_rebuild_fitted_source_values()`); a source without a fitted
partner keeps the supplied callback. Comparing functions cannot tell a
callback built again, or written otherwise, from one that computes other SDs.
Draws without a design use the supplied callback, which the caller keeps;
bridge sampling compares callbacks by identity, environment included, and
refuses another callback object with `BayesTools_refit_required`. A block that
reads its SDs per fitted row from the draws (a row-shaped source without
`values`) also needs the fitted rows in their order: the supplied data must
hold the fitted data's values in the variables both have (compared as text,
numbers and logicals as doubles first, so a grouping factor read back as
integers is the same rows), and row names that are not the fitted ones in
another order (rows that agree in every shared column cannot be told apart
without their row names; `fitted_rows` is the route for other orders; other
row names, automatic ones included, carry no information), otherwise the
refusal names evaluation through the carried design with `fitted_rows`. A
rebuild compares what the draws mean, not the prior distributions: the
returned draws carry the supplied priors, so bridge sampling them is valid
only with the fitted priors (bridge-sample the fit, or give
`JAGS_bridgesampling()` the formula inputs with the fit, which compares the
priors). The refusals name only the inputs the draws were fitted with,
since draws without a design are evaluated under the supplied inputs
unchecked. For `prior_R2()` budgets the supplied inputs must also compile to
budgets that bind the draws as the fitted ones and took the same constants
from the data rows and their weights
(`.bt_formula_rebuilt_R2_budget_check()`), otherwise
`BayesTools_refit_required` names the budget and the part in plain words. It
compares per budget, by name (a budget of one unit with an external total and
no split entry has no prior-list entry, `.bt_R2_source_anchor()`, and is read
from the `sd_binding$R2` of its block): its owned fixed terms by
`.bt_R2_term_key()` (`x:f` is `f:x`) with their numbers of units, and its
owned blocks; the order of what the draws hold by position (the allocation
units when two or more, the random children of a unit when two or more, the
gated terms, and a spike on the total); the kind of its variance source (its
own total, or an external parameter by name); a fixed share fixed to a point
on either side by its value; and the data constants at `1e-8`: each term's
metric by its scales `sqrt(diag)` relatively and its correlations absolutely
(so the zero entries of a balanced design carry no noise), the owned blocks'
second moments relatively, and a diluted budget's `log_D` by difference when
both have one. Above the table size compare the column owners and the
projected Gram in the original block frames (the polar factors remove
singular-vector signs and rotations). Reordered rows and rescaled weights pass only if they also
preserve the frequency-weighted standardization of every predictor in the
formula (including terms outside the budget). Compare SDs relatively and
mean differences in units of the fitted SD at the same tolerance. Other data
constants, another positional order, gated set or source are refused (owned
blocks under different terms may be listed in another order, random-only
units may not); a formula without a budget keeps accepting reordered terms.
The returned draws carry the supplied budgets, as the other supplied priors.
The design check does not cover unweighted standardization or the grouping-factor
levels and their order; the caller supplies the `formula_scale` and data the
draws were fitted with. Every rebuild keeps the stored compile mode of each
block it shares with the stored design: a supplied compilation that samples
a block the fit marginalized, or the reverse, is refused when the modes are
resolved, before any block or the mean-centering planner is compiled
(`.bt_formula_rebuild_compile_modes_check()`), with the bridge's refusal of
differing compile metadata (`.bt_JAGS_bridge_random_design_mismatch()`,
whose message names the route). The bridge comparison compares the effective
codes of factors and logicals (and modes only when both designs record one),
then the remaining scale metadata.

A sampled structured block (`cs`, `hcs`, `ar1`, `har`, `car`) has one of two
latent layouts: dense (a standardized latent per group and column) or
group-local (`latent_layout`: only the observed cells, chosen by the compiler
for a noncentered block whose coefficients are not monitored when it is sparse
enough or the dense one exceeds the complexity limits). Both name their latents
`<stem>_xRE_Zx[group,column]`, but group-local latents are innovations across
the gaps of their group, so the layout belongs to the draws. Every rebuild for
existing draws (bridge sampling with formula inputs, `JAGS_formula_draws()` on
draws that carry a design) keeps each stored block's layout, recorded in the
rebuild state (`random_latent_layouts`), whatever the supplied
parameterization, monitoring, or complexity limits would choose: a dense block
stays dense, and a group-local block keeps its cells when the rebuilt block is
noncentered and its data observe them
(`.bt_random_effect_rebuild_group_local()`). Otherwise (a final compilation
that is mean-centered or centered, other observed cells, also a subset of the
fitted rows) the rebuild stops with `BayesTools_refit_required` naming the
block and both layouts, and, for other observed cells, names the route for
other rows (evaluating or predicting them from the draws with their design).
The top-level mean-centering default compiles a structured block noncentered
unless the block yields to another block's explicit request (the second plan,
`mean_centering_serves`); that mean-centered compilation is provisional: it
compiles dense without a refusal, and the final compilation after the plans
and the fallback pass is checked (`.bt_random_effect_rebuild_layout_check()`):
a group-local block that the kept plan leaves out keeps its layout, one it
mean-centers is refused. Bridge sampling reports a refusal as a formula-input mismatch, as it reports any rebuild failure,
keeping the `BayesTools_refit_required` class, and its comparison of the
latent layout and parameterization is unchanged. The monitoring request
decides no layout in a rebuild: a group-local block rebuilt with coefficient
monitoring keeps its layout; the complexity limits budget a sampler and are
not applied to a replayed layout. `JAGS_formula_draws()` of draws without a
design cannot check the compiled layout against a record: the standardized
latents of each sampled structured block present in the draws must be exactly
the cells of the compiled layout, with or without its monitored coefficients
(the returned design gives the latents to every later reader), and extra or
missing cells stop with `BayesTools_refit_required` naming the block
(`.bt_random_effect_check_draws_latent_cells()`, which also checks carried
draws). Draws without any latent of a block are not checked. The check reads
only the names of the cells, so draws without a design must be the complete
export of the fit under the inputs it was compiled with (a dense matrix
filtered to the cells of a group-local layout passes it).

Declared: a term's columns depend only on the term and its factors' codings
(row-wise products of contrast columns); an omitted intercept or lower-order
term is a structural zero in that basis, for every contrast. A factor's terms
share one contrast; the priors that declare it are those of the terms in
which it is the only factor (its main effect, `g:x`) when one of them declares
a contrast, with or without the main effect, and otherwise those of all its
terms (an interaction of several factors otherwise takes its factors'
contrasts whatever its prior class). They must agree (the conflicting-contrast
error names the remedies), except that a term whose prior is independent
codes every factor of the term by level indicators (code 2), in every formula
(`~ g:h`, `~ g + g:h`, and `~ g * h` give the same `g:h` level cells and
public labels; raw column names can differ); if all of a factor's terms are
independent the factor is independent. A regularized interaction keeps its
own contrast resolution. A
treatment-coded term whose term without the factor is absent (the intercept,
for a main effect, when its prior is exactly the structural zero) signals one
`BayesTools_formula_reference_zero` message per `JAGS_formula()` call, except
for zero point priors; internal recompilation for an existing fit muffles it
(`.bt_without_formula_notice()`). Its field `cases` has one row per case in
message order (`term`, `factor`, `reference`, `block`, `omitted` with `"1"`
for the intercept, `omitted_factor`), so callers restate the notice from the
records alone, never from its text.

A plain point prior at exactly zero or `prior_none()` on a fixed-effect
factor term (`.bt_formula_is_plain_zero_prior()`) fixes every coefficient of
the term at zero in any coding, so it declares no contrast and takes no part
in the coding: the agreement and the declared codes (also the per-term
independent cells, where it is no declaration of its factor) are resolved
without it, and a factor whose terms all have such priors is treatment coded,
also when its data carry other contrasts. Every other term then compiles as
if the zero term declared nothing. `.bt_formula_zero_factor_priors()` binds
the zero prior to the codes its term has (a factor's resolved contrast, or
independent where the term codes it by level indicators): the term's columns
are the products of those codes, and the prior becomes the zero spike of
`prior_factor()` (`.bt_formula_zero_factor_prior()`, keeping its model weight
and, like a zero prior on a continuous term, its other attributes) in the
contrast of an explicit spike that resolves to the same contrasts and codes,
found by resolving the coding with each candidate (the contrast describing
the term's codes first: their common one, else orthonormal, else
mean-difference, else treatment; then treatment, mean-difference,
orthonormal, independent). The compiled formula is then identical to one
with that spike. Where no spike resolves the same way (the term's factors
have different contrasts, e.g. `g:h` of `~ g:k + h:l + g:h` with
orthonormal `g:k` and mean-difference `h:l`), the term keeps its codes and
takes the describing contrast for its summaries. No spike has an ordered
contrast: a term coded by ordered contrasts only, with no equivalent spike,
is refused (`BayesTools_ordered_unavailable`), naming
`prior_ordered(prior("spike", list(0)))` with the contrast, or the
independent zero spike where the 0.5.0 rule for ordered priors refuses that
one (`~ g + g:x` in declared coding). A plain zero on an excluded factor term
of an R-squared budget becomes the spike in the budget's contrast, which the
budget declares for its terms, and as in 0.5.0 keeps only the model weight of
its prior (`.bt_R2_exclusion_prior()`, the same builder without the other
attributes); an explicit `prior_factor()` zero spike there keeps its metadata,
as in 0.5.0. A plain zero never changes the basis of a random block: when
every fixed term of a factor that a random block uses is a plain zero, its
treatment fallback stays in the fixed design, and the blocks and the stored
source data (from which the formula is evaluated again) keep the contrasts
the factor was supplied with (`.bt_factor_zero_terms_only()`); a factor
supplied without contrasts is treatment coded there either way. An explicit
`prior_factor()` zero spike declares its contrast to the blocks, as in 0.5.0,
so for a factor supplied with other contrasts the two spellings differ. A
plain point at another value
stays refused with the released message and a sentence naming the accepted
points; mixtures and spike-and-slab priors of plain components stay refused.

Logical predictors keep their 0.5.0 outcomes in both modes: a formula whose R
codes with the intercept added (and, in R mode, of the written formula) code
an unstandardized logical by indicators is refused, as
`logical_factor_interaction` in a term with a factor and as
`logical_indicator_coding` otherwise (`flag:x` without `x`, R-mode
`~ 0 + flag`). The guarantee covers the logical's own coding; the factors of
its terms follow the mode (`~ g + flag:g`: two `g:flag` columns and the notice
when declared, three as in 0.5.0 in R mode). Random blocks refuse only
`logical_factor_interaction`; their other terms keep R's indicator coding
(`(flag:x | id)`: `flagFALSE:x`, `flagTRUE:x`).

R: the codes of `stats::model.matrix()` for the written formula, including
indicators for a factor whose lower-order term is missing and for the first
coded variable of a no-intercept formula (the structural zero intercept is
kept). Where R codes a factor by indicators, a treatment prior keeps its
distribution on the level coefficients and the term records
`contr.independent` for that factor; mean-difference, orthonormal, and
ordered priors are refused (`.bt_validate_indicator_coded_factor_priors()`,
`indicator_coded_factor_prior`, keeping the released `simpleError` class),
except a mean-difference or orthonormal point mass at zero. Indicator-coded
terms do not take part in the contrast agreement; when no term codes the
factor by its contrast they agree among themselves. The agreement is that of
0.5.0 (also for legacy rebuilds): only a main effect (or direct override)
exempts the interactions of several factors. With an intercept this is
the 0.5.0 behavior. Without an intercept the level cells absorb it, so
R-squared budgets are refused (`BayesTools_R2_unavailable`). Ordered priors
keep their 0.5.0 outcome in declared coding too: they are refused on a term
with an omitted lower-order term.

Marginal means without formula state rebuild the design from the terms'
contrast metadata; a factor term whose coefficient columns that design does
not give (a factor coded differently by its terms) is evaluated from its
stored per-term `factor_design`, and refuses with `BayesTools_refit_required`
without it.

Random-coefficient blocks (`id()`, `diag()`, `us()` / `un()`, bars) take the
mode of their formula; there is no per-block mode. A block codes each factor
by one contrast in all its terms (the block override, else the fixed-factor
contrast, else treatment), with no per-term exception: one random coefficient
per level comes from an independent block contrast. Declared: every variable
is coded by its contrast (a factor with an independent block contrast keeps
the codes of the formula with its intercept: the same columns with R's
names), so an omitted block intercept or lower-order term is a structural
zero, no random effect in that direction. R: `stats::model.matrix()`'s codes
of the written block formula, including the first coded variable of a block
without an intercept; only factors follow the mode (an unstandardized logical
keeps its 0.5.0 codes, R's of the block formula with the intercept, in both
modes, also as the first coded variable: `diag(0 + flag + g | id)` gives
`flagTRUE, gb, gc`); such a factor records `contr.independent` in the term
and no scalar SD prior is refused (with an intercept this is 0.5.0).
Exception kept from 0.5.0: an ordered factor that 0.5.0 also coded by level
indicators (a term without its margin; R's codes of the block formula with
its intercept are 2) keeps its contrast's metadata (numbered coordinates);
one that only R's no-intercept rule codes by indicators takes the level
columns' metadata, and an ordered SD prior on it stops, whatever its
dimension (the increments would otherwise bind to level SDs), with
`BayesTools_formula_transform_unavailable` and `BayesTools_ordered_unavailable`
(`indicator_coded_factor_prior`, naming declared coding). Each block stores its codes
(`random_term$factor_codes`); every block design (fitting, memory preflight,
the term cell grid, prediction and new levels, marginal covariance, unscaling,
bridge sampling) is built by `.bt_random_effect_design_matrix()` from them,
with the intercept added back and dropped for a block without one, and the
level coding of a block term (cell labels, exchangeable units, SD priors) is
read from them. A block saved without codes (0.5.0 and earlier) is read
with R's codes of its formula with the intercept added back
(`.bt_random_term_factor_codes()`), and a formula recompiled for an existing
fit takes its blocks' fitted codes from the rebuild state.
Treatment-coded block terms without their lower-order term join the formula's
one `BayesTools_formula_reference_zero` message (field `blocks`) unless their
resolved SDs are zero point masses, decided after SD binding (an allocation or
SD source whose prior is a zero point mass counts). Refusals that declared
coding of omitted terms newly causes name their remedies, each only when it
compiles (the block is resolved again under the alternative coding or block
contrast): Dirichlet allocation weights of another dimension than the
resolved SD components (`BayesTools_random_allocation_dimension_mismatch`,
the block and both counts, also for a single SD component, which takes no
allocation; supplying the declared number of weights, and R coding with the
number of components it resolves, as a change of mode alone only when the
supplied weights match it), and several correlated exchangeable units of one
term (`several_correlated_units`: `diag()`, the block contrasts that leave at
most one unit of several columns, and R coding when it gives the 0.5.0 design
and that design has at most one such unit; units of several terms keep the
released wording). The index of a structured block (`cs`,
`hcs`, `ar1`, `har`, `car`) is owned by its structure: one indicator per level
(or the CAR coordinates) in both modes, and no codes.

An interaction of two or more factors in which a factor is coded by a
mean-difference or orthonormal contrast takes only a prior that does not
depend on that basis: a mean-difference or orthonormal prior, or a treatment or
independent prior (or mixture) whose every component is an untruncated
zero-mean `normal` or a spike at zero. When every coded factor of the term has
two levels, its coordinate can only change sign under a change of basis, so
every treatment or independent prior (or mixture) whose components are
symmetric about zero is accepted instead: a `normal`, `t`, Cauchy, `moment`, or
`invmoment` prior centred at zero, a `uniform` prior with `a = -b`, or a zero
spike, each with no truncation or truncation symmetric about zero. Any other
treatment or independent prior (a shifted or one-sided truncated prior, a
nonzero point, another family) and every ordered prior on such a term is
refused before fitting with `BayesTools_formula_transform_unavailable` (an
ordered prior also carries `BayesTools_ordered_unavailable`), reason
`basis_dependent_factor_prior`, naming the term and the coded factors. With
three or more levels the changes of basis are rotations and, among priors with
independent coordinates, only the normal is invariant under every rotation, so
any other prior would define a different level-effect prior for each basis. A
term whose coded factor is indicator-coded (in declared coding, every term
whose prior is independent), and terms without a
mean-difference or orthonormal factor, are not affected. Heavier tails that keep
exchangeability come from the mean-difference or orthonormal `mt` and `mcauchy`
priors.

Formula design metadata is authoritative for fixed and random terms. Fixed
and random coefficient formulas may use literal whole interaction-expansion
degrees from 2 through `.Machine$integer.max`, such as `(x + z)^2`. This is the
formula expansion operator. `I(x^2)` is an arithmetic square. The compiler
lowers `log(x)`, `I(x^2)` and fixed `poly(x, degree, raw = )` terms to
JAGS-safe names before any formula operations. The source columns,
declarations and fitted orthogonal basis coefficients are stored in
`inline_predictors`. Prediction and bridge rebuilds replay the stored
basis before standardizing, with no lookup in a caller environment.
Each polynomial is one term with one vector of coefficients and, when
gated, one inclusion event. The design assignment and prior owner stay
intact. Its individual numeric columns have separate entries in the
unscaling map, which uses the unstandardized basis as original units.
Public degree 0/1 and symbolic powers retain the existing base-R terms refusal;
fractional degrees retain the grammar refusal. Do not reorder formula parsing.
Every factor prior carries complete factor metadata (levels, level names,
contrasts, design, and cell names): formula terms and random-effect SD factor
priors from their design, ordinary factor priors from
`prior_factor_levels()`. Levels and coordinate names are never inferred from
a coefficient count; fitting stops on incomplete factor metadata. Refusals of
`JAGS_formula()` inputs that callers may need to tell apart are
`BayesTools_formula_transform_unavailable` errors with a `reason`: a factor with
a single level in the data, which has no contrasts to code
(`single_level_factor`, raised before base R's contrasts error; structured
`cs`/`hcs`/`ar1`/`har` indexes may have one level), a logical predictor that
`model.matrix()` would code by indicators in a factor interaction, fixed
or random (`logical_factor_interaction`), or in another fixed term
(`logical_indicator_coding`, above), a random-only factor with a contrasts
matrix or an unsupported contrast name (`unsupported_random_factor_contrast`),
an interaction prior that depends on the basis of a mean-difference or
orthonormal factor (`basis_dependent_factor_prior`, above), and a homogeneous
scaled block (`homogeneous_scaled_block`, below).
`transform_scale_samples()` reports a `formula_scale` entry that omits a
standardized predictor of the fit as `incomplete_formula_scale`. Formula
evaluation and prediction (`JAGS_evaluate_formula()`,
`JAGS_predict_formula()`) go only through the stored design: draws without a
fit get it from `JAGS_formula_draws()`, which builds it as `JAGS_fit()` does;
never evaluate from prior-list factor metadata. The one route that rebuilds the
model matrix from contrast names, `marginal_posterior()` on draws without a
formula state, refuses a stored orthonormal or mean-difference basis that
differs from the current contrasts (`BayesTools_refit_required`). The
`log(intercept)` flag of an evaluation is the stored flag of the design, also
for an explicit formula without the attribute; an explicit attribute that
disagrees with it stops with
`BayesTools_formula_transform_unavailable` (reason `log_intercept_mismatch`; as
`marginal_posterior()` requires them to agree).
Formulas stored in designs and
fits keep no caller environment (only the base or empty environment), or a
saved fit serializes the caller's workspace; random-effect term formulas read
their predictors only from data columns, and prediction stops when the data
lack one (`test-fixture-integrity.R` walks every cached fit for this). Preserve
the distinction between fitted standardized coordinates, original-scale
display coordinates, unit latent variables, realized group coefficients, and
covariance parameters.

For multiple draws, prediction applies fixed-term multipliers to the
coefficient draws in fitted design order and evaluates the fixed part in
one matrix product. A single draw keeps the arithmetic of the bridge
reconstruction. For ordinary random blocks with fitted groups, prediction
multiplies the rows of each group by its coefficient draws when those
coefficients together are smaller than the result. Otherwise it streams
one column at a time. Both paths use the same coefficient reconstruction
and preserve the order of the fixed, random and expression contributions.
Roundoff within a contribution can differ from the term-wise calculation.

Replayable data-array expressions pair multiple indices pointwise as JAGS does;
only scalar indices repeat to a common nonzero length. Coordinates must be
finite positive integers within their declared array dimensions. One-index
parameter reconstruction retains its existing vector rules. A supplied
formula matches the `expression()` terms of a fitted design, in order, when
the formatter's text of each is the fitted text or has the same tokens, its
numeric constants read as JAGS reads them (`.JAGS_read_number()`, not R's
parser, which does not round long digit strings correctly) and compared with
`identical()`, so `scipen`, `OutDec`, and `digits` at fitting or at replay do
not matter; a matched term is evaluated with the fitted text, whose constants
R also takes as JAGS read them. Only a design without the `expression_rendering`
record (saved before the constants were written exactly) also matches the
`deparse()` rendering of a supplied term by the same comparison, and is
evaluated with its stored term (see the numeric constants in
[priors](priors.md)). Bridge sampling and
`JAGS_formula_draws()` on draws that carry a design apply the same rule
(`.bt_formula_expression_terms_match()`), refuse other terms with the same
input-mismatch error (`.bt_stop_formula_input_mismatch()`, no condition class:
the caller supplies the fitted formula; `BayesTools_refit_required` is for fits
that themselves need refitting), and the draws keep the fitted text and its
record. A coefficient
transform request for an absent formula parameter, including scalar and weighted
prior-density requests, raises `BayesTools_formula_transform_unavailable` with
reason `missing_formula_design` after fit-contract validation.

Scaling changes must update design metadata, posterior transformation, prior
transformation, prediction, summaries, and tests together. Fixed-coefficient
unscaling is derived only from the fitted design that `formula_scale` carries
(`unscale_design`); `formula_scale` without it stops with
`BayesTools_formula_transform_unavailable`, also for random-effect SD columns
alone. Routes that receive the fit take its fitted structure (design, log
intercept, random-effect SD structure) also for a passed `formula_scale`.
Never infer an unscaling map from sampled values or parameter-name
coincidences; tests build `formula_scale` through `JAGS_formula()` (see
`formula_scale_for_test()`).

`JAGS_formula_design_matrix()` returns the design prediction multiplies by the
coefficients: the fixed part from `.bt_formula_fixed_design_matrix()`, whose
steps (`.bt_formula_design_check_predictors()`,
`.bt_formula_design_code_factors()`, `.bt_formula_coded_design_matrix()`)
`JAGS_evaluate_formula()` runs with its prior checks between them, keeping its
order of errors, and a block from `.bt_random_effect_prediction_design()`,
which block prediction uses, so the fitted levels, contrasts, codes, column
order and errors stay those of prediction. A block design scales and validates
only the predictors of the block's own terms (the formula's other predictors
need not be in the data). Its columns carry R's names (`raw_column_names`) in
coefficient order; the other block fields of the stored design stay private.
`scale = "original"` only skips the standardization
(`.bt_apply_formula_scale_to_data(standardize = FALSE)`), so `X_s = X_o A`
with `A` of `.bt_formula_unscale_design_transform()`; the index design of a
structured block has no scale. Change a design rule in these helpers only.

Formula-design 7, unscale-design 2 and coefficient-transform 4 require refitting
older formats. One private finalizer completes current compiler specs from
actual full priors and owned scalar data for fit/draws-only producers, writing
the same owner to both carriers; fit readers never complete missing ownership.
`JAGS_formula_point_finalize()` and `JAGS_formula_scale_finalize()` are the
validated public wrappers of the point and scale finalizers for downstream
packages that rebuild a fitted design; the expression finalization and the
formula-data merge of `JAGS_fit()` stay private.
Explicit prior-only entry points may complete a current compiler copy. Numeric
overrides retain fitted declarations. Original coefficients use
`sum_k A[j,k] * z_k * m_k / m_j` on one immutable original snapshot for every
prefix, with equal canonical multipliers canceled even at zero and declared
zero terms elided. A different needed zero denominator refuses the requested
numeric vector. C has finite static rows and all-NA dynamic rows; A remains
finite. Nonzero ratio arithmetic preserves the ordinary multiplication-first
grouping when its intermediates are normal, then tries ratio-first grouping;
unresolved range loss refuses rather than declaring a zero coefficient.
Weighted original-scale requests refuse nonidentity exp outputs, including
state-dependent maps; a scalar exp target retains its declared transformed law.
Formula values/measures use compiled contributions and fitted rows on
both views. Public marginal `at` values retain fitted/SD units on fitted views
and original units on original views; standardize only the latter to compare
the same physical row. Retain fixed sources, actual multipliers and needed gate/replay
parents, never a sampler/training matrix/random latent closure. Exact posterior
model probabilities and original eligible joint gate frequencies survive output
selection and allocation; unknown certificates remain explicitly unavailable.

`formula_scale` centers every scaled predictor, also in terms without a free
intercept (maintainer decision): the model is specified on the standardized
scale. `~ 0 + x` with scaled `x` fits `mu = b (x - m) / s`, whose
original-scale intercept is `-b m / s`; original-scale tables report it even
though the standardized intercept is `spike(0)`. A formula without an
intercept (written without one, with the structural zero intercept prior:
the compiled prior, so `prior_none()` counts, is a point at the number 0 or
1 for a log intercept, never an expression point;
the design and its unscaling specification record `no_intercept`, and a
rebuild for an existing fit keeps the stored record) has a
structural intercept column that takes no part where its own columns hold
the shifts uniquely: `.bt_formula_unscale_design_transform()` first solves on
the design without that column (built as a random block without an intercept
is), so the level indicators of `~ 0 + g + x` take `-b m / s`, those of
`~ 0 + g * x` take `-(b + d_k) m / s`, and the original-scale intercept keeps
its fitted zero. Where that solve refuses as not representable (`~ 0 + x`,
declared treatment `~ 0 + g + x`) or not identified (independent `g` and `h`
in `~ 0 + g + h + x`), the map with the intercept column applies unchanged,
with its induced intercept or refusal. Every coefficient receiving a shift,
not only a level coefficient (in `~ 0 + g + x * z` with `x` and `z` scaled,
`x` receives the shift of `x:z`), takes it in its multiplier's units only
where that multiplier is a resolved nonzero number (numeric, or a parameter
fixed at a nonzero value) or cancels with the source's: the rule is one
static choice in `.bt_formula_coefficient_transform_uncached()`, decided
from the declarations without evaluating a ratio and read by draws, tables,
mixed posteriors and prior laws alike. A zero multiplier (numeric, or a
parameter fixed at zero) or an unresolved parameter other than the
source's, which can be zero on some draws, on any receiving coefficient
selects the map with the intercept column for every draw where the design
admits it (`~ 0 + g + x`; `~ 0 + g + x * z` with a free multiplier on `x`
alone, even under a strictly positive prior), and otherwise keeps the own
map with its per-draw `zero_multiplier_denominator` refusal (`~ 0 + g * x`).
Ratios are evaluated in the map finally chosen, so a ratio that overflows
only in the own map (a `1e-307` level multiplier) does not prevent the
fallback, and one that is not finite in the chosen map keeps its
`nonfinite_transform` refusal. Designs saved without
the record keep their earlier map. A random block without a random
intercept, such as `(0 + x | g)`, likewise implies an original-scale
random intercept `-u m / s`, perfectly correlated with the slope `u / s`; its
summaries report only the block's own coefficients.

Fixed and random original-scale maps expand each numeric monomial into its
declared lower-order subsets. Exactly zero means never drop a variable;
every nonzero induced coefficient is retained, however small. Unscaled
logicals remain categorical and scaled logicals are numeric. Categorical
functions use the persisted coding on the existing synthetic grid. A complete
positional/name map is accepted only when every induced component has one
identically coded partner; this preserves redundant independent-factor maps.
Otherwise all numeric-subset categorical groups must have full rank before
any missing-term refusal. Solve first in a complete source-variable hierarchy
basis, then a certified 0/1 indicator-partition lift when available, otherwise
the full categorical group. The lift requires complete declared source cells
crossed once with each observed outside cell, without requiring unneeded
outside logical interactions. Excluded basis columns are structurally zero;
computed within-basis nonzeros are never snapped. Normalized categorical
square solves verify all grid rows with the floating backward-error bound;
numeric affine coefficients are applied afterwards. Whole base `prod()` and
safe ratio regrouping preserve representable nonzeros or raise
`nonfinite_transform`, including on the direct random name-paired fallback.
Fixed missing lower-order effects refuse even when their coefficients are tiny.
Orthonormal and mean-difference contrasts are a closed-form normalised
Helmert basis, bit-identical on every platform; stored doubles are orthogonal
only to rounding, and tiny within-basis coefficients can have poor relative
accuracy in doubles.
Parameter-map 16 and coefficient-transform 4 invalidate older classifications;
refit and recreate detached derived objects. Design 6/unscale-design 2 remain.

Random-effect SDs and correlations of a block with a scaled slope follow the
block's own design, as the fixed coefficients do: when the standardized block
columns equal the original-scale columns times a matrix `A` (verified on the
synthetic grid of `.bt_formula_unscale_design_transform()`), the coefficients
transform as `u_o = A u_s` and the covariance as `A Sigma A'`. A factor that
enters the block as a main effect and in an interaction with the scaled slope
(`diag(1 + f + f:x | g)`) is representable, so the induced shifts of the
intercept and of the factor levels are reported. Every route that has the fit
passes its fitted formula design (`transform_scale_samples()`,
`transform_prior_samples()`, estimates tables, mixed posteriors, catalog
random summaries); the block is found by its block name and SD coordinates.
A block with no such matrix in its own columns (`(0 + x | g)`, `diag(1 + f:x | g)`,
`us(0 + f + x:f | g)`: a term would have to be induced) keeps the documented
name-paired map that drops it only when every structurally nonzero component
is retained once with identical categorical coding or is unrepresentable by
its target numeric group. The existing categorical solver checks omitted
components when that group exists; exact-zero means induce no component.
Mixed-coding or omitted representable contributions refuse the whole
original-scale block with `original_scale_not_representable`, rather than
returning a partial map. Only the design transform's
`original_scale_not_representable` refusal selects the name-paired fallback;
a refusal from its certificate is final, and all other failures propagate.
For a scaled slope that interacts with a factor whose level
effects are not columns of the block (`diag(1 + f:x | g)`: the level intercepts;
`diag(1 + z + f:x:z | g)` with `z` unscaled or scaled: the level slopes of `z`),
the induced level-specific shifts are not block columns. The surviving-coordinate
map retains the shifted coefficient (the intercept, or the lower-order slope) at
the predictor mean, but `JAGS_estimates_table(transform_scaled = TRUE)` reports
the unavailable original-scale SD/variance and correlations of every such column
as `NA` with row-specific notes, retaining the quantities of the other columns.
A column is shifted when a dropped centering contribution of some column has no
nonzero entry of the fallback map in its numeric target group (the intercept
group for `f:x`, the `z` group for `f:x:z`): the columns of that group coded on
a subset of the source column's categorical variables are the unavailable ones;
exact maps (`diag(1 + z + x:z | g)`) have none. This reporting rule applies
also to raw tables and returned table samples; it does not redefine inference
accessors or the parameter catalog. The name-paired map takes each column as its own coordinate by
position: the indicator columns of a logical predictor's interaction with a
scaled slope share one SD leaf and put no weight on each other, and the leaf's
SD is their common per-column value. Hand-built SD-leaf metadata without the
fitted design pair names.
A block whose design is linearly dependent (`diag(1 + x + x:f:f2 | g)`: a
three-way term without its margins) has no unique original-scale map
(`original_scale_not_identified`). The fit and its parameter map are never lost
to it: the block's SDs are composite catalog quantities without an
original-scale law, and every request for original-scale values stops with
`BayesTools_formula_transform_unavailable`, reason
`original_scale_not_identified` (`transform_scale_samples()`,
`parameter_draws()` and the mixed posteriors of
those SDs, the prior law of an SD on the original scale). Original-scale
estimates tables instead retain the affected random-effect rows as `NA` with
notes; fixed-effect transformation errors are not caught by this reporting rule.
A refusal of a random-effect block names it: the condition carries `blocks`
(block names) and `terms` (the terms concerned; for a linearly dependent
design its dependent terms, `intercept` and `g:h` in `diag(1 + g:h + g:x | id)`
under R coding) next to `parameter` and `reason`, and its message names the
block, not the fixed terms of the formula (`.random_sd_block_stop()`; also the
uncertified fallback and the uncertified shared-leaf refusals, the
`random_sd_multiplier` refusals, `random_effect_block_incomplete` for missing
SD columns or a partial correlation or Cholesky matrix, and
`nonfinite_transform`). Missing allocation coordinates of a row-indexed
external SD source stay `BayesTools_refit_monitoring` (a monitoring
condition, not a transformation refusal) and carry the same `blocks` and
`terms` fields.
The estimates table
with `transform_scaled = FALSE` reports its fitted-scale random-effect
quantities, including in `standard` and `full` summaries. An SD shared by
several columns of a block (the indicator columns
of a logical predictor's interaction with a scaled slope, the columns of an
exchangeable meandif/orthonormal unit) has one original-scale value only when
its columns are certified to transform to the same SD. A diagonal block
certifies it by equal variance weights; a correlated block when every column of
the leaf is its own fitted column rescaled by one common factor (the SD of
`us(1 + z + flag:x | g)` is `tau / sd(x)`, and a unit keeps its identity
correlation block). A correlated column that mixes fitted columns (the
centering contribution of a scaled slope to the intercept) is not certified,
even when the columns happen to transform to the same value. Otherwise
original-scale requests stop with
`BayesTools_formula_transform_unavailable`, reason
`original_scale_not_representable`. Original-scale tables apply the rule per
row: only the shared SD (and its variance) is `NA` with a note ("its shared
design columns cannot be certified to have a single SD on the original scale"),
and so are the
rows of the columns that no block column represents (see above). The other
rows of the block are identified pure rescalings or exact map entries and keep
their original-scale values, among them the SDs of the unshared columns and the
correlations among identified columns (`sd(z)` in `us(1 + z + flag:x | g)` is
the diagonal block's `tau / sd(z)`); the raw table sets the shared leaf's SD
coordinate to `NA` and transforms the rest. Fitted-scale estimates tables remain
available in every summary mode.
For a diagonal block, shared-column equality compares variance weights on
each source SD leaf separately with the existing relative tolerance 1e-12.
Zero/nonzero weights differ exactly, however large another leaf's weight is;
each leaf has its own independent SD scale. Common tiny weights and zero/zero
pairs retain their equality; a correlated block compares the common rescaling
factors with the same tolerance.
The ensemble and marginal tables with `transform_scaled = TRUE` take the block
design from the formula state of the mixed posteriors (`as_mixed_posteriors()`;
`mix_posteriors()` attaches a state whenever a requested parameter is a fixed
coefficient or a random-effect SD of a fitted formula, and none for a mixture
of SDs alone that includes a model without a fitted formula design), one design
per model of a mixture. A model without effective prior probability for
every formula owner of the state (prior weight zero, or removed by
`on_failure = "drop"`; decided from the prior probabilities of the mixture,
which differ by owner with `conditional = TRUE`, not from the fit) has an
inactive record (`.bt_formula_state_inactive_record()`): it declares nothing,
owns no rows and keeps its model index, and the state does not read its fit
(which `mix_posteriors()` validates at entry, as every fit); the readers that
visit every model (`.bt_formula_contribution_metadata()`, the formula rows of
`marginal_posterior()`) skip it. A model without the formula that keeps
prior probability for any owner is refused
(`BayesTools_formula_transform_unavailable`, reason
`missing_multiplier_state`). Samples without it unscale a block
exactly name-paired as before, and refuse the SDs of any other block (a
scaled column without its lower-order partners, or two scaled columns that
share one term name, as the
indicator columns of a logical predictor's interaction with a scaled slope) with
`BayesTools_formula_transform_unavailable`, reason
`random_effect_design_unavailable`, not with the values of the pairing.

A block whose SDs come from an external SD source without SD parameters of the
block (`random_sd_source()` bound to the block, or a row-indexed source
allocated over its columns, as a meta-analytic scale formula on the block
compiles; `.bt_random_effect_external_sd_block()`) has no SD draws. Its SD
leaves stay in the formula-scale structure, marked `external_sd`
(`.bt_random_effect_scale_sd_leaves()`; `JAGS_formula()` attaches the
structure for such a block too), and its original-scale correlations are
those of `M diag(s) R diag(s) M'` with the relative SDs `s` of its columns
(`.random_sd_external_relative_sd()`): the allocation factors with the source
set to 1 (the row-indexed reconstruction's own factors), or the SD draws of a
scalar source bound to the block. A common (row-specific) factor cancels; a
column with a zero relative SD has no correlation. Every consumer follows the
block's group (`transform_scale_samples()`, `transform_prior_samples()`,
estimates tables, the catalog's composite correlation rows and their draws,
mixed posteriors; the original-scale prior law of such a correlation exists only
where the pair's map rows are pure rescalings). No SD of the block is reported
on either scale; its allocation weights and `var_prop`/`var_mult`/`sd_mult`
are declared in fitted coefficient units, the same on both scales, as for a
scalar source. Samples without the block's fitted design or without the draws
that relate its column SDs refuse with `random_effect_design_unavailable` or
`random_effect_sd_unavailable`, naming the block.

A source is decided by the declared prior that owns its node in the
combined prior list of `JAGS_fit()` (`.bt_prior_node_owner()`): the entry of
that name (a parameter of `prior_list`, or a compiled formula coefficient),
the entry of its base name for an element, or the prior that generates it,
which resolves the node to its component (the slab `<name>_variable` and the
inclusion prior `<name>_inclusion` of a spike and slab, the component
`<name>_component_<k>` of a mixture, the total `<name>_ordered_total` of an
ordered prior, the global, local, slab and variance scales of a regularized
prior with the laws of `.bt_regularized_primitives()` (the global scale owned
by the term that emits it), recursively; the 0/1 and 1..K indicators; the
Gamma variables of a Dirichlet prior and the Dirichlet allocations of an
ordered prior with their Gamma variables, positive for positive numeric
concentrations; the nodes of the core of an R-squared budget, with the laws
of `.bt_R2_core_node_laws()`; the nodes whose law the emitter of a
multivariate or selection prior fixes, by coordinate
(`.bt_prior_generated_laws()`: the mean, precision, Gamma scale and Normal
latent coordinates of a multivariate normal or t prior; the publication
weights and their Beta, Gamma and log-scale auxiliaries; the p-hacking
severity, null masses and constants; the PET and PEESE terms and the branch
indicator of a publication-bias mixture, composed over the branches of
positive weight); the node `PET` or `PEESE` of such a prior under any entry
name; any other emitted root, `.bt_prior_emitted_roots()`, such as the
local weights of an opt-in nested layout or the unwritten first coordinate
of log-scale weights, is owned with no established law). The
support of that component (`.bt_prior_node_support()`: the declared prior's
`.posterior_support_from_prior()` over every component it reaches, never
draws; for a coordinate of an ordered prior, or every coordinate of a whole
node, the support of its total times its shares,
`.posterior_support_ordered_coordinates()`) must lie in [0, Inf). A support
that admits negative values is refused before sampling as such, and one
that cannot be established (a point at an expression, a generated node
without a declared law) as unestablished, with
`BayesTools_random_sd_source_support` (`BayesTools_random_effects_error`;
fields `source`, `owner`, `prior`; `.bt_check_random_sd_source_support()`,
after the improper-prior check). A nonnegative source compiles the same model
text. A source that no declared prior owns (a node of the model syntax, the
output of a formula; a `prior_none()` entry writes no node of its name) is
not decided there: `random_sd_source(positive = )` declares whether it can be
zero, and its draws are checked against [0, Inf) where its SDs are
summarized.

The source factor cancels only where it is positive. A source declared
strictly positive (`random_sd_source(positive = TRUE)`, or a scalar source
whose prior in the prior list has a support that excludes zero;
`.random_sd_external_source_positive()`) is set to 1 and needs no draws; its
draws, where the samples carry them, must honour the declaration (as for the
variance shares; `BayesTools_random_effect_allocation_out_of_support`
otherwise). Without the declaration the draws decide per draw. A scalar source
is read from its draws or point prior: zero gives missing correlations, no
draws `random_effect_sd_unavailable`. A row source needs the draws of every
fitted row (`.bt_parameter_source_row_names()` of the block's fitted rows):
positive in every row, the correlations above; zero in every row, missing
correlations; zero in some rows only, `random_effect_correlation_row_dependent`;
the draws of no row or of only some rows (a partial monitor),
`random_effect_sd_unavailable`. The catalog's correlation recipe of such a
block lists the monitored rows of its source, and the extraction reads those
the draws carry without requiring them
(`.bt_parameter_draw_present_dependencies()`), so that a replay of prior draws,
which carry no rows of a deterministic source, converts a declared source and
refuses an undeclared one with the block named.

The columns of such a block that the block cannot represent on the original
scale (the table's `.random_sd_block_unrepresented_columns()`: the level
intercepts that centering `x` induces in `us(1 + g:x | id)`) have no
original-scale correlations: `transform_scale_samples()` refuses the block
with `original_scale_not_representable` naming those terms, a selected
correlation of such a column is refused by `parameter_draws()` and the mixed
posteriors, its prior law is `NULL`, and the estimates table reports it as
`NA` with its note; the correlations among the represented columns keep their
values and laws. (Blocks with SD parameters keep the surviving-coordinate
convention above, which the scalar-source allocation shares.) A refusing
request that reads only other columns (`as_mixed_posteriors()` of other
parameters) leaves such a block unconverted and unrefused.

A fit saved before the structure was attached stores no `external_sd` marker
for such a block, and its stored catalog maps the correlation one to one. One
check (`.bt_random_effect_external_sd_refit_check()`: an external SD binding,
a column of a scaled predictor, no marker) makes every original-scale
request of the block's quantities (the transform, the catalog draws and
tables, the prior laws) stop with `BayesTools_refit_required` naming the
block (`parameter`, `blocks`, `terms`). The fitted scale, the other blocks and
formulas, and the allocation shares keep working; the parameter-map version is
unchanged. An estimates table applies its selection (`keep_parameters`,
`keep_formulas` and the other filters) before it evaluates a random-effect
summary or converts the raw coordinates of a block, so a table that excludes
the block does not request it.

A request on the fitted scale (`transform_scaled = FALSE`, and the draws of
`as_mixed_posteriors()` with it and of `mix_posteriors()`) builds and requires
no original-scale map, fixed or of a block: a fit whose map is unavailable
(`~ g:x` with a scaled `x`, a block above) keeps every fitted-scale output,
including the hypothesis engine on it, and only original-scale requests refuse,
where they are made. The map is built where the original scale is requested,
never caught on the fitted path. The formula state of fitted-scale draws
(`.bt_formula_state_new(original = FALSE)`) is the original-scale state: it
reads the coordinates, owners and gates the map links to the selected
coordinates from the structure of the map
(`.bt_formula_coefficient_structure()`: the persisted design's categorical
coding and declarations, not the numerical coefficients of the means and SDs),
so the component partition of a marginal is the same on both scales (its point
Bayes factor is evaluated on the requested scale and differs between them).
Where the structure is unavailable (the map's
classed refusal), the state requires only the selected coordinates (with their
multiplier states and gates), so the fitted owners are the partition, and keeps
the formula's other fitted coordinates; an ordered term among them is kept
unreplayed with its primitives and replayed, and validated, only by a later
original-scale request whose targets read it. A later original-scale table of
those draws refuses if it needs the unavailable map.

The prior density and prior mass of a random-effect SD of
`as_mixed_posteriors(transform_scaled = TRUE)` are those of the original-scale
SD, never the fitted-scale law. The stored prior-density context carries the
fitted block design (`formula_design`: the `.bt_formula_design_random_unscale_view()`
of each parameter) next to `formula_scale`, and its conditional components
inherit it. An SD whose row of the block's original-scale map has one nonzero
entry, on its own coordinate (`.random_sd_original_scale_laws()`; every column
of a shared leaf must give the same entry), is a pure rescaling: its law is the
fitted SD's law rescaled by `|c|` (exact for every prior kind, applied as the
SD's weight in `.prior_density_context_standardized_weights()`). Any other SD of
a block with a scaled column (the intercept SD with a non-centered scaled slope,
factor-level SDs that absorb induced shifts) combines several fitted SDs, and so
does an SD with any further nonzero entry, however small beside its diagonal:
small predictor units alone can make an induced entry consequential, and SD
priors can also differ in scale by orders of magnitude. The exact zeros of the
map that the draws use
(`.random_sd_unscale_matrix()`) are the one zero rule
(`.random_sd_unscale_row_nonzero()`): the random-effect wrapper returns the
design transform or documented name-paired fallback unchanged. Draws, the prior
law of an SD, the catalog support of a composite SD (which SDs it reads), and the
prior law of a correlation read the same retained rows. The shared design
helper uses the structural affine/categorical representation above; the random
wrapper adds no magnitude threshold. An exactly zero predictor mean keeps a
pure intercept rescaling. Centering by subtraction can leave a numerically
nonzero mean: if its induced entry is retained, the intercept SD is composite,
its transformed draws remain available, and its prior law is refused. The prior
density of a composite is unavailable with cause `random_sd_prior_law_unavailable`, and with cause
`random_effect_design_unavailable` when the context holds no design of its block
(an older object, or `plot_transformed_prior()`, which has no fit). SDs of blocks
without a scaled column and of structured blocks keep their fitted law.
Allocated SDs have no prior-list owner and are not reached here;
`parameter_prior_density()` gives a pure rescaling among them the fitted law
rescaled by `|c|` (see the mapping of a random-effect SD below). The
refusal is raised where the SD's weight is evaluated, never when a context over
fixed columns is built, and `as_mixed_posteriors()` marks the `prior_density`
(and the support the same evaluation refuses) of the SD's element, so
`hypothesis_BF()`, `marginal_posterior(prior_samples = TRUE)` and
`plot_posterior(prior = TRUE)` refuse with
`BayesTools_formula_measure_unavailable`; the draws, the estimate tables and
`plot_posterior(prior = FALSE)` do not read the prior law. The prior draws of
the level comparisons unscale the SDs with the context's design.

Independence is also specified on the centered scale. `(1 + x || g)` or
`diag()` with scaled `x` has independent `u0`, `u1` (SDs `t0`, `t1`); the
original-scale intercept `u0 - u1 m / s` and slope `u1 / s` then have
correlation `-(t1 m / s) / sqrt(t0^2 + (t1 m / s)^2)` (about -0.93 for equal
SDs and `m / s = 2.5`), which such blocks do not report. A homogeneous-SD block
(`id()`, `covariance = "id"`, `diag(hom = TRUE)`) with more than one column and
a scaled-predictor column has no original-scale SDs (one shared SD, different
column SDs) and is refused by `JAGS_formula()`, whether its shared SD is
sampled or fixed by a point prior, with `BayesTools_formula_transform_unavailable`
(reason `homogeneous_scaled_block`; the remedy is a heterogeneous structure or
an unscaled slope, so it holds inside `JAGS_formula()` as well as for the
unscaling of hand-built metadata); single-column homogeneous blocks are
unaffected.

Unscaled correlations are `cov / (sd_i * sd_j)` of the transformed
covariance: defined whenever both SDs are positive, including singular draws
(perfect correlation), and missing only when an SD is zero. A rounding excess
of `|r| - 1 <= 1e-8` is set to `sign(r)`; a larger excess is an internal
error. The Cholesky factor and LKJ primitives exist only for positive-definite
correlation matrices, so semantic correlations are read from the unscaled
correlation matrix, not reconstructed from those coordinates. Monitored and
summarized LKJ correlation matrices (the module's `bt_lkj_corr()` and the R
reconstructions through `.bt_lkj_cholesky_L_to_R()`) set their diagonal to
exactly 1 rather than computing it from row products, so `R[k,k]` is a
structural constant in convergence checks.

The implementation is split across `R/JAGS-formula-scale.R`,
`R/JAGS-formula-scale-random-sd.R`, `R/JAGS-formula-scale-transform.R`, and
the related design and prediction files. Reuse those maps rather than creating
a second transformation path.

## Parameter Map

Map schema 26 records the default allocation quantity from the fitted block design, within-block shares of coefficient variance and the directed relationships between public quantities,
declared scalar or row sources, formula-scoped allocations and their components.
Use `parameter_relationships()` to traverse source and consumer identities,
including the exact parent component, ownership and normalization. Use the
stored numeric recipe for draws and prior densities. A containment/reporting
edge alone does not define an equality between random variables. Register a
model builder's additional declared inputs with
`register_parameter_relationships()`; keep those rows when extending catalogs,
requesting the fitted predictor scale, or serializing a fit.

For an ordinary public model coordinate, the native `prior_owns` edge identifies
its fitted prior-list entry, including the base entry of an indexed coordinate.
A provider may use that quantity as a source. Additional provider inputs belong
to model-defined coordinates and the provider's own derived quantities.

Fit and map accessors require the current parameter-map schema. When a saved
version differs, report the saved and supported versions with
`BayesTools_refit_required`. Refit the model and regenerate derived catalogs,
selections and cached results from that fit.

Each formula is compiled alone, so its name map (saved with its design) also
lists the nodes it only references: the external random-effect SD sources its
blocks declare (a model parameter, or a node of another formula). The row's
shape does not tell a reference from an owned node, and what a formula defines
is a property of the whole emitted model. `JAGS_fit()` therefore records, once
the prior syntax of the fit exists, the names of each formula's own map that
the formula does not define in the fitted model in the design field
`referenced_nodes` (`.bt_formula_record_referenced_nodes()`; absent when there
are none, so that the design of a formula without references stays the
design `JAGS_formula_draws()` compiles for it). A formula
defines the nodes it generates (`.bt_formula_generated_nodes()`, also read by
the reserved-name check: the left-hand sides of its formula syntax, its
generated data, the left-hand sides of the piece of the fit's prior syntax of
each of its prior-list entries, and the non-catalog names of its R²
random-effect splits), its parameter, and the base names of its prior-list
entries. Every recorded name must be an external SD source the design
declares; any other is an internal error, so that a new generator fails
instead of being read as a reference. The per-formula maps, their validator
and their schema version are unchanged. The combined map of a fit
(`.bt_parameter_coordinates_name_map()`, read by the coordinate table, the
catalog and its labels, and the convergence roles) binds the maps unchanged
when no name is repeated, without reading the records. For a repeated name, a
row is a reference when its design's record lists it: one other row is the
node's row (its owner's label and namespace); none makes the node a model
parameter, without a row, with the namespace (`model`), label and selector
answers of a model parameter that no formula references, in any formula
order; two or more are a generated-name collision
(`BayesTools_refit_required`). A design without the record (saved by an
earlier build, or compiled by `JAGS_formula()` outside a fit) references
nothing; a record that is not a character subset of its own map's names asks
for a refit. A name that is not repeated keeps its row, also a single
reference, in its formula's namespace. `JAGS_extend()` and saved fits keep the
designs, and `JAGS_formula_draws()` carries the record to a rebuilt design.
`JAGS_fit()` builds the combined map before sampling and refuses there, as
input errors: a node that the maps of several formulas list as a reference
(a scalar block source; a row-shaped source and an allocation root are not
listed and are not affected) and that a formula defines without listing it in
its map (an internal node, such as its data size `N_<parameter>`;
`BayesTools_random_sd_source_unavailable`), and priors of
two formulas that share a Dirichlet ordered allocation (`prior_ordered(id = )`
on one factor; `BayesTools_ordered_unavailable`), which the fit emits once
while each formula's coefficient densities read its own prior list. Entries
of one formula, a formula and the model's `prior_list`, and fixed allocations
may share an allocation.

An R² budget owns its total, term shares, realized inclusion events, rate and
coefficient members, and under `gate_action = "remove"` the full-model total
`<name>{full}` (`<budget>_full`, listed after `{total}`; for a budget without
gates, a spike or absent terms an alias of `{total}` without a node). The
budget's inclusion event (`budget_inclusion`, the `budget_gate` edge of the
total and the conditional columns of `{total}` and `{full}`) reads
`.bt_R2_core_event_node()`; the empty configuration has none (no
`budget_inclusion` quantity or inference row), and its indicator node, when a
spike emits one, is a backend coordinate. Under either action a share is
the term's share of the realized total, the Gamma coordinates of its units
over those of the open retained units (`.bt_R2_share_values()`; under
`"remove"` the allocation nodes keep the full-model allocation, the units of
absent terms are never open, and an external total sums over its retained
units), undefined where the term is closed even while another term is open;
a budget that retains a single term has no share quantity. Conditions and
share summaries consume the same effective-open
sources as the catalog. A partial draw view needs every source used by the
requested result. Use `parameter_plot_samples()` for a selected scalar's
posterior plot input. The residual SD multiplies predictor contributions,
and an allocation share remains unitless.

A budget with a random-effect split (`R/priors-R2-random.R`) adds its random
units to the shares (`<name>[share: random_intercept]`), the fixed shares as
coordinate quantities `<name>[fixed share: <term>]`, the children weights as
`R2_share` quantities of their simplex (`<name>[weight: <unit>, <block>]`,
key field `simplex`), and the derived `R2_marginal` quantity
`<name>{marginal}` (`r sum_t phi_t lambda_t`; a structural zero, with status
`structural`, fixed value 0 and a point prior law, when the budget has no
fixed-effect term). The children Dirichlet nodes are backend coordinates.
The SD rows of an owned block are block SDs derived from the budget
coordinates (`source_type` composite, not `allocation_derived`).
`.bt_JAGS_bridge_compile_random_sd_evaluator()` (all four bridge call sites)
and `.bt_random_effect_sd_draws()` recompute owned SDs from the budget
coordinates through the `R2_random_sd` nodes and never read the monitored SD
columns; the block binding carries the split record in `sd_binding$R2`. An
owned block is noncentered (also for `"auto"`) or mean-centered; a
mean-centered block with a fixed share fixed at one (an SD of exactly zero) is
refused when the block requests mean-centering and noncentered under the
top-level default.

Gated random splits use noncentered blocks and the full LKJ matrix,
including on draws with zero SDs. Both deterministic families evaluate
the same leaf masses from the actual Gamma, fixed-share and gate draws
(`.bt_R2_split_values()`). A unit share aggregates its open leaves
and is undefined when none are open. The marginal R² multiplies the
realized total by the share of the open fixed leaves in the retained
signal. The split's fixed shares and child weights describe the full
model. Random SD and variance events use the union of the contributing
leaf events on the selected predictor scale. The full configuration with
named zero-probability leaves and no stochastic gates can be bridged under
both actions. Rebuilds check the recorded leaf hierarchy and gates.

A budget with an external total, `total = parameter_source("tau")`
(`R/priors-R2-source.R`), allocates `tau^2` and has no total or marginal
quantity: its shares, fixed shares and weights keep their rows and laws with
an empty `parent_quantity_id`, its coefficients are members of the budget, and
`tau` stays the model parameter of its own prior. Its coefficients carry no
`multiply_by` and its owned blocks no `sd_multiply_by`. In estimates tables
the shares and weights take the place of the allocation and children
coordinates, in the order of the draws. `JAGS_fit()`, and the formulas that
`JAGS_bridgesampling()` rebuilds, check the source against the model's
`prior_list` and record its prior in the bound terms, the anchor and
`sd_binding$R2$source` (`.bt_R2_source_bind()`); the parameter relationships
read `tau` as the budget's one `budget_total` source, without a `residual_sd`,
also for a budget without prior-list entries (one random-intercept unit with
one child), from `sd_binding$R2` of its owned block. Its records and
prior-draw registries are keyed by `<parameter>/<budget>`; JAGS node names
are unchanged.

`formula_inclusion()` is a named declaration alongside the coefficient
priors. Bind each term once, preserving its scalar, factor or polynomial
slab and one indicator for all its columns. A declaration with no terms
adjusts existing owners. A single explicit dilution exponent applies to
all population-term gates of the formula. Its geometry uses the weight
column of the formula's R² budgets, or equal row weights when absent.

The `formula_inclusion` attribute of a member records its index and the
common law. An ordinary mixture has a structural presence map separate
from its hypothesis labels and retains relative weights within each class.
Normalize the joint law separately within every combination of explicit
budget spikes, preserving their probabilities. The joint table counts
spikes and raw gates toward the 12-decision threshold. Larger formulas
use an active Gram matrix on the realized flags, with a spike-dependent
offset equal to one plus the log normalizer minus the least log normalizer.
Refuse a protected tilt without exact normalizers. Integrate separate
Beta rates by polynomial-exact Gauss-Jacobi rules, partition nonempty
restrictions by the first included gate, and project each resulting
law to an owner's coordinates only after conditioning. The same joint
state supplies all members in one prior draw. Rebuilds check the gate
structure and weighted geometry also for an ordinary-only formula.

When it is the only inclusion owner, a diluted R² budget computes its geometry in `.bt_R2_bind_formula()` from the
fitted model matrix (after `formula_scale`; directions present in every
configuration are projected out, the intercept only when it is uncertain and
then by two-pass centering) and keeps every existing node. With row weights
the centering is weighted and the rows are multiplied by `sqrt(w)` before
the reduction, so the Euclidean geometry is the weighted one; the room
`n - rank` keeps the row count. The joint columns
are reduced to a small factor by a tree of Householder QRs over row chunks
of `max(h0, 2 p)` rows (`.bt_R2_dilution_reduce()`,
`.bt_R2_dilution_leaf_height`); numerical ranks and log-determinant errors
use the unit `c eps L max(p, k)` of `R/priors-R2-dilution.R` (depth `L`; `c`
and `h0` calibrated against exact rational references, not a proven bound),
amplified per block by its condition and its loading on weak compulsory
directions. Compulsory directions at or below the rank cut count as exactly
dependent, and so does a block direction at or below the absorbed cut (the
block keeps its other directions; an alias through the dropped one is not
detected); a block direction between the absorbed and kept cuts is
unresolved and makes its multi-block configurations undetermined. With up
to 12 gated terms the gates
under the slab read conditional probabilities from formula `$data` vectors
`<parameter>_<budget>_gate_slab<t>` indexed by the code of the earlier gates;
`JAGS_fit()` registers these names in its fit-wide node clash check and,
before compiling, refuses (`BayesTools_R2_invalid`) a constant named like
another formula's output or data, the model `data`, the root of a
`prior_list` name (`<name>[1]` is an element of the node `<name>`), or an
identifier of the user's model syntax. Under the spike the gates keep the
undiluted expression. Chains start in the maximal supported configurations of the
table (`starts`: no other supported row contains their open gates; most
open gates first, then row code), chain c in row `((c - 1) mod M) + 1`, with
the budget open; a design whose full configuration is supported has that
row only and draws nothing extra for its starting values. A restart of
`JAGS_fit()` after a failed attempt starts every chain in the first row
(the likelihood can give another maximal row zero density) and draws its
other starting values as the spread starts would.
Without an observed descendant (prior only) JAGS forward-samples these
monitored gates exactly. The table refuses an unsupported
inclusion owner of the formula, a gated term that no slab configuration includes, slab and realized
inclusion probabilities below `eps`, positive weights that overflow, and
conditionals the sampler cannot represent.

Above `.bt_R2_dilution_max_gates` for this single budget, a
full-rank selectable stack and a resolved minimum weight are required.
Use the raw base gates, including their nonempty restriction where needed,
and an observed zero Poisson count with rate `1 - omega * log_D`. Its
likelihood is a constant times the tilt for both spike states. The native
function `bt_dilution_logdet` factors only the active principal submatrix.
The owner indices, Gram matrix and observed zero are registered formula
data, named `<parameter>_<budget>_gate_{owner,gram,tilt}`. The estimates
table with diagnostics includes per-chain occupancy and transition counts
of the realized flags as `dilution_diagnostics` for both paths. Strong
collinearity can leave term indicators stuck while the total mixes.

The dilution role of a term with a character `multiply_by` combines the role
of its coefficient with the law of the multiplier
(`.bt_R2_dilution_multiplier_law()`, `R/priors-R2-multiplier-law.R`): zero
closes the term, a nonzero constant keeps the role (a known offset), a
multiplier that is nonzero with probability one and not constant makes a
constant coefficient an uncertain direction (compulsory), and one that is
zero with positive probability makes the term another inclusion owner
(refused). The role of the coefficient (`.bt_R2_dilution_coefficient_law()`)
classifies every scalar law its prior reaches (the prior itself, the reached
components of a mixture or spike-and-slab prior, only the slab with inclusion
1, the total of an ordered prior; a discrete prior by its support) as zero, a
constant, nonzero with probability one and varying, zero with a probability
strictly between 0 and 1, or not established, and combines them
(`.bt_R2_dilution_combine_laws()`): all zero closes the term; a zero branch
beside a nonzero one, or a law with an atom at zero, is another inclusion
owner; the same nonzero constant in every branch (the same coefficient vector
for a factor) is a known offset; otherwise the term is compulsory. A law that
is not established is refused with `BayesTools_R2_unavailable`, naming the
prior as printed, never taken as compulsory. An ordered coefficient is its
total times its shares: a constant when the total is a constant and the
allocation fixed, compulsory when the total varies or a Dirichlet allocation
varies the shares. A point coefficient at an expression location is the point 1
with that location folded into its multiplier
(`.bt_R2_dilution_point_fold()`), so `point(k)` with observed `k = 2` is a
known offset and `point(s)` with `s ~ U(1, 2)` a compulsory direction; the
intercept's role takes the same context, so an intercept `point(k)` with
observed `k` has the table of `point(2)` (no intercept direction) and one
at a varying location is a compulsory direction. A
varying coefficient stays compulsory under a nonzero
multiplier when the two are independent (disjoint declared priors), or when
its prior is continuous given its parameters and the multiplier does not
depend on the coefficient's node: given those parameters the product is
continuous, so a `normal(0, tau)` coefficient times `"tau"` varies. The
multiplier `"1 / mu_q"` of the
coefficient's own node, or one whose dependence is not established, is
refused (with it the coefficient of `q` is 1). A mixture whose branches
differ in value keeps its dependence on its own node (the choice of the
branch), so `"mu_q"` and `"1 / mu_q"` on a mixture of points are refused
the same way; the Dirichlet allocation of an ordered term is a node of its
own, as the model emits it, so terms that share an allocation `id` share
that node. Constancy is decided apart
from zero: a nonzero multiplier whose constancy is not established
(`"s / (2 * s)"`, `"s / s"`) refuses a point coefficient, whose role it
would decide. Roles are properties of the real-valued model: a continuous
law has no point mass, operations on operands of disjoint sets of declared
priors keep the claims of their operands, and operands that share a node
establish no more than their range does (`s - s` and `s / s` are not
folded; `s * s` is the square of `s`); `1 ^ x = 1`, `x ^ 0 = 1` and
`0 * x = 0` are folded for an established finite `x`.

Roles are not checked in the double-precision arithmetic of the model:
JAGS draws the coefficient of a term whose role counts (an offset or a
compulsory direction, the intercept included) from the declared laws, and a
difference from the reals below the precision of doubles is immaterial next
to Monte Carlo error. A node whose
prior has expression parameters (`.bt_R2_conditional_law()`: normal, t,
Laplace, lognormal, gamma, exponential, inverse gamma and beta, also
truncated, and a coordinate of a multivariate normal, t or Cauchy prior)
has its family's law given them, continuous when its scale, shape, rate and
degrees of freedom are positive with probability one. Regularized terms
are compulsory directions unless the global scale of their group can be
zero, which makes them another inclusion owner. A multiplier node that is a
coefficient of an ordered term (`"mu_f[1]"`, and the scalar node `"mu_h"` of
a two-level ordered factor) has the law of its total times
its share (`.bt_R2_ordered_node_law()`: a fixed weight, or the Beta marginal
of a Dirichlet allocation with numeric parameters). Generated nodes carry the
laws their emitter fixes (allocation pieces Gamma, allocations Beta,
`exp(log_omega)` weights, the precision diagonal `1 / pow(scale, 2)` from
its scale's law), and their zero flags come from these laws
(`.bt_R2_components_zero()`): FALSE without a point mass at zero, TRUE for
a coordinate that is zero, NA where the law is not established; one with a
continuous part (a Gamma piece, the Beta slab variable or inclusion, an
allocation share open together with another unit) varies. A constant
is the double R computes from the expression (`str2lang()`); a last-bit
difference from the double JAGS reads changes no role. The law is decided
from declared structure only: a node has the law of the declared prior of
the fit that owns it or of the node that prior generates
(`.bt_prior_node_owner()`; one point is its constant; generated nodes carry
the scalar law and the transformed bounds their emitter gives them), an
observed element of the model data of `JAGS_fit()` (or of
`JAGS_formula_draws()`'s `model_data`) is its number (with `k = c(NA, 1)`,
`k[2]` is 1 and `k[1]` a parameter without a declared law), and data and
number expressions are constants. A multiplier whose law is not
established refuses the diluted budget with `BayesTools_R2_unavailable`,
naming the multiplier and why (a node neither declared nor data, a datum
that is not one observed number, a prior whose law is not established,
named as printed, another operation such as `max()`), and in
`JAGS_formula()` alone, which knows neither the model data nor the priors of
the fit, so does a node that its formula does not declare. `JAGS_fit()`
binds a formula after the formulas whose declared priors own or generate a
node of its multipliers, and, in a formula with a diluted budget, of the
expression locations of the point priors it uses after its term defaults
are resolved (`.bt_formula_fixed_references()`); a point location of a
formula without a diluted budget orders nothing. The table
records the laws (`multipliers`), which a rebuild of the fitted design
replays (`.bt_formula_rebuild_state()`); a design saved before they were
recorded keeps the earlier role (any character multiplier an uncertain
direction).

For a log-intercept formula, `exp(intercept)` aliases the fitted coefficient
quantity; selection alone does not unscale it. Downstream display scale, such
as RoBMA's `standardized_coefficients`, is selected independently.


Fitted-parameter metadata has one authoritative, versioned
`BayesTools_parameter_map` with three linked tables:

- `coordinates` maps concrete posterior coordinates, keyed by
  `coordinate_name`, to formula ownership, semantic role, random-effect block,
  fitted scale, monitor status, display metadata, and internal status.
- `quantities` declares selectable semantic quantities, keyed by
  `canonical_name`, together with structured ownership, source provenance, and
  deferred extraction keys.
- `aliases` maps exact accepted selectors to quantity IDs, each with the label
  parts whose table label is the alias (the alias text itself as one
  component where the alias is no table label of structured parts, e.g. a
  canonical name); `parameter_labels(aliases, "table", vocabulary = )`
  renders random-effect aliases, including the pairwise aliases of `cs()`
  and `hcs()` correlations, under a caller's quantity names. Extension
  aliases may omit their parts.

Build and attach all three atomically through `R/aaa-parameter-map.R`; the
coordinate and semantic compilers remain pure stages in
`R/JAGS-parameter-coordinates.R` and `R/JAGS-parameter-catalog.R`.
`parameter_coordinates()` and `parameter_catalog()` are views over the same
stored map. Use these accessors and `R/parameter-source.R` rather than parsing
names.

The stored catalog describes the original scale of the random-effect SDs,
variances, and correlations of blocks with scaled predictors (support, atoms,
gates, status, extraction). `parameter_catalog(fit, transform_scaled = FALSE)`
is the catalog of the fitted scale: the same coordinates compiled without the
declared predictor scales (`.bt_parameter_fitted_map()`, built once per fit and
kept in the parameter-map runtime cache; the stored map itself when the scales
change nothing), with the same quantity identifiers, names, and aliases.
`parameter_draws()`, `parameter_prior_density()`, `parameter_transform()`,
`parameter_gate_states()`, `random_effects_marginal_update_plan()`, and
`parameter_mixed_posterior()` accept a selection of either catalog and extract
it on the scale recorded in the catalog and selection header (`predictor_scale`
is `"original"` or `"fitted"`). Validate the selected rows against that
catalog. Identical rows can have different draws and laws, for example the
allocated intercept SD of a diagonal block with a scaled slope. A provider extension preserves the
view. Selections made before the scale was recorded must be resolved again
from the fitted object. Downstream packages therefore
select the scale through the catalog they resolve from and do not blank
`formula_scale` of the fit. A selection of neither catalog is a stale or foreign
selection, and `parameter_mixed_posterior(transform_scaled = TRUE)` refuses a
selection of the fitted-scale catalog when the fit has scaled predictors. For
an unscaled fit, the posterior accepts either catalog view with either setting.
For a scalar random-effect component trace, resolve the same catalog selection
with `parameter_diagnostic_owner()` and pass its owner to `JAGS_diagnostics()`.

The catalog and selection header also records `modifiers`: `"declared"`
(the parameters as their priors declare them) or `"applied"`
(`parameter_catalog(fit, apply_modifiers = TRUE)`, `R/apply-modifiers.R`).
Applied quantities are the default. On a fit without modifiers either
setting returns the declared view. Read monitored coordinates with an
explicit `apply_modifiers = FALSE` before applying any formula multiplier.
The applied catalog has the ids, names and aliases of the declared one, built
from it per scale and kept in the parameter-map runtime cache; each modified
row carries `extraction_key$modifier` (route, declarations, nodes, label,
laws, gated, undefined) and a display scale naming the multiplier.
`parameter_draws()` multiplies fixed coefficients and factor cells by `m`,
SDs by `|m|` and variances by `m^2` after their declared draws (route
`"multiply"`; an expression multiplier per draw; a multiplier reads the draws
and the constants of the fit, `.bt_apply_modifiers_constants()`: the state
constants of the design's formula scale, which the fitted-scale view keeps,
the scalar JAGS data `fit$data` and the point priors); an original-scale SD of a
scaled block that combines columns of different multipliers is read from the
effective covariance `M diag(m) Sigma diag(m) M'` (route `"effective"`,
`.apply_random_sd_unscale(apply_modifiers = TRUE)`; a row of one column
multiplies its declared SD), as are the applied
correlations of such a block (the signed effective covariance). An SD,
variance or correlation takes its declarations, gating and the multipliers
it requires of supplied draws (checked before the other coordinates) from
the columns its own rows combine, and under `TRUE` a supplied one without
that route refuses by name a block multiplier its declared evaluation
reads (block multipliers match by exact coordinate, `v[2]`, or name; the
multipliers read are passed to the evaluation from their lookup, so an
omitted point-prior column is its value); a block without a modifier builds no map,
and a modified block without one refuses its applied original-scale
quantities (`BayesTools_formula_transform_unavailable`). The other
applied correlations are the declared ones times the signs of the multipliers
of the pair (`modifier$sign`), undefined (`NA`) where that product is zero
(a multiplier of a side not certified nonzero is zero there), and a
correlation whose multiplier product is
certified positive from the declarations, or whose sides share one
multiplier certified nonzero (`.bt_apply_modifiers_nonzero()`), has no
modifier on the fitted scale. A multiplier shared by the sides of a pair,
or by the columns of a structured block (the `rho`, evaluator `"rho"`, of
every structured block that has one, `cs()`, `hcs()`, `ar1()`, `har()` and
`car()`, and the pairwise aliases of `cs()` and `hcs()`),
that is neither certified nonzero nor gated (an undecided law, such as a
monitored node `m <- step(d)`) keeps the effective route on both scales:
it is read, the correlation is undefined (`NA`) where it is zero, and it
has no declared law; such a `rho` has `definedness = "correlation"`, and a
draw of its multiplier that is not finite is refused
(`reason = "nonfinite_transform"`). On the original scale, when every column the two rows
combine has one multiplier certified nonzero, it scales their covariance
by its square and cancels: the correlation keeps its declared law and is
read from the declared covariance of those rows (route `"common"`), which
reads no multiplier of the block, neither the common one nor an unrelated
one (an SD coordinate of the block that is also its multiplier is still
read as an SD when it is sampled; one fixed by a point prior is read from
that prior, so supplied draws need not carry it). A certificate from a continuous prior describes the model, not edited
draws: supplied draws in which a certified common multiplier was set to
exactly zero are read as nonzero. Otherwise on the original scale of a scaled block it keeps its declared law
(`modifier$declared_law`: display, support, and the functions without
applied modifiers read its declared row) and is read from the effective
covariance of its two rows, which needs only the multipliers of the columns
they combine, where the declared route reads every multiplier of the block
(one whose pair has a JAGS data multiplier, which the declared route cannot
read, is a modifier with the effective route). A multiple correlation
(`cor_total`) is invariant to nonzero rescaling of either side. It uses
the effective covariance where the original scale mixes columns and checks
the effective SDs on either scale when a multiplier can vanish.
An applied SD or variance that also depends on a sampled multiplier is
composite in the catalog. Its extraction key keeps the declared source
for `parameter_declared_prior()`. Missing values of required multipliers and
products that overflow or lose a nonzero draw are refused with
`BayesTools_formula_transform_unavailable`.
A coordinate quantity whose dependencies are all declared multiplied columns
(the total of an ordered prior, and the value coordinates of the components
of a mixture or spike-and-slab prior or ordered total that the compiled nodes
name, `.bt_dnode_prior_mixture()`, `.bt_dnode_ordered_total()`:
`<term>_variable`, `<term>_component_<k>`, `<term>_ordered_total_variable`)
is multiplied like its coefficients. Variance and allocation shares, R2,
indicators and inclusion quantities keep their declared draws. In a fit
with modifiers, applied original-scale coefficients use the rows of the
design basis on the fitted contributions. This includes intercepts and
lower-order terms that receive a shift, even without their own multiplier.
There is no division by the target multiplier. The declared catalog keeps
the fitted coordinates of fixed coefficients on either scale, as does a
fit without modifiers. See `R/apply-modifiers-fixed.R`.
A multiplier certified zero with positive prior probability from its
declaration and a saved design that does not record a declared SD multiplier
are refused under `TRUE`; the zero atom of an expression multiplier is not
certified. A coordinate or SD leaf shared by different multipliers has a
defensive guard (`BayesTools_apply_modifiers_undefined`): no public
declaration reaches it. Mixed posteriors, plots and estimates tables opt in
with `apply_modifiers = TRUE`. The fitted contribution prior context supplies
the prior law of the requested linear weights. Unsupported joint laws leave
the posterior available with its prior marked unavailable. Applying a
sampled multiplier to a nonzero atom requires rebuilding its atom status.
Bridge sampling, the SD
and atom unscaling of the stored laws and the provider's prior draws pass
`FALSE`. The fitted-scale map, plan and prior-density caches key on it.
Every chain of `parameter_draws()` of an applied selection of a fit with a
modifier (`.bt_fit_has_modifiers()`) records `apply_modifiers = TRUE` (the
declared draws, and the draws of a fit without a modifier, keep the chains
of the start commit), and draws or samples that record `TRUE`, on
themselves or on an element of a list at any depth (a fit: on itself or
its chains `mcmc`, not its other fields such as observed data), are refused where
supplied draws enter (`.bt_apply_modifiers_supplied_check()`, which reads
the marker without the value fingerprint;
`BayesTools_apply_modifiers_supplied`). It sits at the shared internal
readers, before any coercion that drops attributes, so that one call covers
every exported entry through it: the chains of a fit in
`as.mcmc.list.BayesTools_fit()` (every reader of a fit) and in
`JAGS_extend()`, which appends to them directly; draws in place of a fit in
`.fit_to_posterior()`; `model_samples` in
`.bt_parameter_draws_from_quantities()`; `JAGS_with_draws()`; the
deterministic evaluator and `.bt_deterministic_draws_matrix()` (also the
ordered spec, density kernel and gate states); the allocation and formula
draws; `posterior_samples` of `JAGS_formula_predictor_basis()`,
`.bt_random_effect_marginal_covariance_posterior()` (the marginal
covariance, factor-state and update-grid readers) and
`.bt_random_effect_correlation_draws_posterior()`; the marginal estimates
table on the list as supplied; and `JAGS_bridgesampling_posterior()`
and the row-wise prior evaluator. The ensemble estimates table explicitly
accepts applied samples with `apply_modifiers = TRUE`. The guard on the chains of a fit holds
for fits created by this version: a fit saved by BayesTools 0.4.0 has
`runjags` first in its class, so with the runjags package loaded
`coda::as.mcmc()` dispatches to the runjags method. The one-row prior and parameter
evaluators of the bridge sampler read a row, which carries no marker, and
functions that only summarize, transform or plot what they are given, or
read marginal or mixed posteriors made by the guarded readers, are not
readers of fitted coordinates. The samples of
`parameter_mixed_posterior()` and `parameter_plot_samples()` of a fit with a
modifier record `declared_modifiers` (their element priors no longer carry
`multiply_by`), which `.bt_samples_have_modifiers()` reads.
Selections of schema version 2 are read as `"declared"`.
Factor coordinates may share an indicator, and a certified single ordered
increment uses the mixture indicator on its total.
The fit-cache key of the tests contains
`parameter_catalog.BayesTools_fit` (the fitting file calls it): editing it, or
what it calls, needs a `fit` profile refresh of the cached fits.

- Keep coordinate names and quantity IDs unique within their respective
  schemas, and keep every schema field type-stable. `canonical_name` is a
  selector rather than a key: it must be unique per namespace and component,
  because that is what `parameter_catalog_resolve()` narrows on before raising
  a typed ambiguity. A catalog extended by another provider may reuse a
  canonical name for its own view of the same term, and must not be rejected
  at construction for it.
- User-facing summaries, plotting, density estimation, and hypotheses must
  resolve catalog quantities and obtain their draws through
  `parameter_draws()`. Do not promote monitored coordinate rows to public
  aliases.
- Declare source mappings as identity, one-to-one transforms, composites, or
  structural zeros. A factor-level cell with no nonzero contrast weights is
  `structural_zero`; a single weighted cell is `identity`. Do not infer that
  distinction from posterior draws.
  Record dependencies in extraction keys instead of adding private inputs as
  public catalog rows.
  The mapping of a random-effect SD or variance comes from its own persisted
  covariance transformation, not from the coordinates its block evaluator
  reads: in a scaled block an SD whose row of the original-scale map
  (`.random_sd_original_scale_laws()`) has one nonzero entry, on its own
  coordinate, is a one-to-one transform of that coordinate with the entry as
  its scale (also when the block has other SDs), and any other SD is a
  composite. An allocated SD (gate-only allocations included) whose row is
  such a pure rescaling stays a composite of its allocation coordinates only
  (no correlation coordinates), with `source_transform` `"random_sd"`
  (`"random_var"` for its variance) and the entry as `source_scale`
  (`.bt_parameter_catalog_random_rescaled_composite()`): its draws, prior law,
  gate atoms, support and `block_sd`/`block_var` relationship edges are those
  of the fitted SD rescaled by that scale. Its prior law is the allocation
  product with the scale folded into the multiplier (the point 1 becomes `c`,
  a share `sqrt(k S)` becomes `sqrt(c^2 k S)`, the product of two shares of a
  nested chain `sqrt(k_1 k_2 S_1 S_2)` becomes `sqrt(c^2 k_1 k_2 S_1 S_2)`,
  and the plotting grid of a chain of three or more shares is built from the
  fitted-scale log lattice with `c` added as `log(c)`: `x -> c x`, density
  `/ c`, atoms `c x`). Such an SD read from its monitored leaf because the
  allocation source is not monitored (`observed_sd_scale`) has the same law.
  Where `c^2` or the scale `k c^2` of an allocation share leaves the normal
  double range, `parameter_prior_density()` refuses
  (`numerical_scale_unavailable`), and `parameter_mixed_posterior()` refuses
  with the same reason, or with `nonfinite_transform` when its draws are
  refused first; `parameter_gate_states()` keeps its events and refuses with
  the same condition only when a reported atom `c * point` (squared for the
  variance) of a positive point is not finite or rounds to zero, and draws,
  also those read from the monitored leaf, are refused (`nonfinite_transform`)
  only where `c * sd` (squared for the variance) is not finite or rounds to
  zero from a positive fitted SD. Composite keys of maps stored without this
  scale keep their composite behaviour.
- Square brackets after a factor term always hold a level label, or a cell of
  level labels, never a coordinate position. Every level or cell of a fixed
  factor term (all contrasts, and ordinary factor priors, whose levels are
  set by `prior_factor_levels()`: the given names, or 1..K for a count) is
  the quantity `<parameter>[<level>]` with a `factor_level`
  extraction key, and the `[dif: <level>]` labels of transformed
  mean-difference and orthonormal levels are its aliases (transformed
  treatment and ordered levels are labelled by the cell itself). A
  coordinate is a direct level cell only where the contrast makes
  it so structurally (treatment, independent, first ordered coordinate),
  never by floating-point equality of design rows. The quantities of an
  ordered term follow the same grammar (one helper,
  `.bt_ordered_label_text()`, builds every label): the total is a coefficient
  of the term that is not a level, `f{total}`, written on the last component
  that is not an ordinary factor (`f:x{total}`, `f:o{total}`), and the share of
  the total added at a level is a per-level quantity of its ordered factor,
  `f[share: mid]`, with the tag on the component of that factor
  (`f[share: mid]:x`, `f:o[share: q]`). When the ordinary factors of the term
  index several slices (`theta_dim > 1`), the slice follows the last ordinary
  factor, `f{total}:g{1}`, `f[share: mid]:g{1}`, `g{1}:f{total}`,
  `f{total}:g:h{1}`, unless the allocation is shared by `id` (no slice). The
  inclusion indicator of a mixture total reads like an ordinary inclusion row,
  `f{total} (inclusion)`, without a slice. Only the rendered labels follow this
  grammar: the JAGS nodes, the catalog canonical names (`mu_f_ordered_total`),
  the label-part selectors, and the columns of
  `JAGS_ordered_parameter_spec()$sampled_parameters` keep the backend names, and
  the earlier labels of the total and its indicator (`f_ordered_total`,
  `f:g_ordered_total[1]`) remain catalog aliases. In a random interaction, a
  factor that the block codes by level indicators (code 2 of the block's
  stored codes: R coding of a term whose margin is absent from the block, as
  in `f:g` without `f` or `g`, or `f:x` without `x`) counts as independent
  whatever its declared contrast, so the columns of such a term are level
  cells (`f[a]:x`); declared coding keeps the block contrast there. A
  factor coded by an orthonormal or mean-difference contrast keeps the tag gate
  (labels follow the coding, not the declared contrast tag). Every other
  coordinate is contrast coefficient `<parameter>{j}`, labelled so in tables,
  diagnostics, and mixed-posterior columns of fixed effects. A
  `{j}` selector of a direct level coordinate is refused (in catalog
  resolution and in `hypothesis_parse()` with a catalog) with class
  `BayesTools_selector_unavailable`, naming the level in the same form. JAGS
  coordinate names such as `mu_g[2]` remain backend column names, used by
  coordinate-based functions such as `JAGS_materialize_draws()`, but are not
  factor selectors.
  Exchangeable units. In ID/DIAG/US blocks (not the structured families,
  which own their basis) the columns that a meandif or orthonormal factor
  codes (`.bt_random_effect_factor_units()`) form one unit: `f`, `f:x` with
  `x` continuous, and `f:g` with every factor so coded; a term crossing such
  factors with treatment, independent, ordered, or indicator-coded factors has
  one unit per column of that partner coding (`f:h[b]`). The unit is checked
  against the stored term design (the Kronecker product of the factor
  codings, first factor fastest). A unit has one SD leaf, the scalar node
  `<stem>_<term>` of a scalar prior (indexed `[u]` per unit of a multi-unit
  term or for allocation and external-source leaves), labelled by the term
  (`sd(f)`, `sd(f:h[b])`); a factor-classed or vector SD prior on it is refused
  (`BayesTools_random_effects_exchangeable_units_unavailable`, reason
  `unit_sd_prior`). Its coordinates `<term>{j}` are internal (raw tables and
  raw LKJ labels only); their selectors (`sd(f{j})`, `cor(o,f{j})`) are
  refused with `BayesTools_selector_unavailable` (reason "unit" in the refused
  table, `unit_dimension` in the extraction key), naming the unit's quantity. Under US a unit of two or more columns is first in the
  LKJ vine with its within-unit primitives fixed at 1/2
  (`random_term$correlation$unit_columns`); two such units in one block are
  refused (reason `several_correlated_units`), a block that is one unit has no
  correlation parameter (a `cor` prior is refused as for a single column) and
  is stored as the diagonal block it is (`random_term$structure` "diag", its SD
  priors tagged "diag", `random_term$formula_structure` "us" for prediction
  matching), and
  a one-column unit (two-level factor) is an ordinary LKJ column in the
  design order. Correlation rows (`.bt_random_effect_correlation_rows()`):
  pairs of ordinary columns, `cor(o,f[a])` per level cell of a unit (cells of
  two units for a one-column unit, the one-column element leading), and
  `cor_total(o,f)` = sqrt(r' R_ff^-1 r), support [0, 1], whenever the leading
  element is one column (undefined, NA, in a draw whose R_ff is singular at
  working precision, as an original-scale unit can be at a zero SD, or whose
  rounded value would leave its support beyond sqrt(eps); definedness
  "multiple_correlation"); on the original scale the level
  cells of a unit whose shared SD is not certified are NA with the shared-SD
  note; within-unit correlations, the fixed within-unit primitives, and the
  identity Cholesky block of a unit leading the design are structural
  (convergence role `structural`), and a reordered vine makes `L[1,1]`
  `derived`. Prior laws: pairs and cells 2 Beta(eta - 1 + K/2) - 1;
  `cor_total` t^2 ~ Beta(k/2, eta + (K - k - 1)/2) for a unit of k columns.
  In a two-column block a cell's `lkj2` source carries its sign in
  `source_scale` (cor = sign (2u - 1)).
  The indicator columns of a logical predictor's interaction with a continuous
  one whose margin is absent from the block (`flagFALSE:x`, `flagTRUE:x` of
  `(1 + flag + flag:x | id)`) share one SD, labelled by the term (`sd(flag:x)`),
  and are labelled by their level cells (`flag[FALSE]:x`, `flag[TRUE]:x`) in
  the correlations, so that every correlation name identifies one pair of
  columns.
  A continuous coefficient's backend name is not a level label: aliases such
  as `x[mu_x]` and `intercept[mu_intercept]` are unavailable. Parameter-map
  schema 10 requires refitting older maps rather than retaining their aliases.
- Every label is rendered by one renderer (`.bt_label()`, exported as
  `parameter_labels()`) from structured label parts (`R/parameter-labels.R`):
  catalog selectors and aliases, table rows, mixed-posterior column names,
  plot legends, diagnostics titles, and warnings. Catalog quantities store
  their parts in `label_parts`; mixed, transformed-factor, and marginal draws
  store per-column parts, catalog quantity ids, and fitted-coordinate
  dependencies and weights in the `quantities` draw metadata. A column's
  quantity id and parts describe the values it holds: a fitted-scale column
  whose original-scale quantity differs (the SDs of a block with a
  standardized random slope) is its fitted coordinate, and the transform to
  the original scale gives it the catalog quantity it keeps in the internal
  `original_scale_quantities` field. Estimates tables (model, ensemble, and
  marginal) carry the per-row `quantities` attribute (row, quantity id, label
  parts); values transformed after labelling (`posterior_transform()`, the
  `transformations` of model tables) record the transformation in their parts
  and have no quantity id. Consumers map
  columns to coordinates and render labels from these, never by parsing label
  text; original-scale transforms of mixed columns go through the fitted
  design by these coordinates and stop for columns that do not identify them
  or that the design does not contain, and for random-effect SDs that the
  random-effect structure of the passed scale does not cover.
- The scale prior T of an allocation chain (`.bt_allocation_scale_prior()`)
  is the `sd` prior of an owned source or, for an external scalar
  `random_sd_source()`, the fit's prior-list entry of that node when `sd`
  would accept it unchanged (one coordinate, a scalar family, numeric
  parameters and bounds, nonnegative support; nothing is truncated or
  repaired), in either case without its `multiply_by` attribute: the chain
  reads the raw node, the model applies no multiplier of a prior-list node to
  it, and an applied multiplier of an owned `sd` prior scales the blocks'
  effective SDs, not T. Every
  allocation-chain law that needs T (component and block SDs and variances,
  totals and shares of a gated allocation, a nested `sd_common`) reads it
  there, so such a chain has the laws of its owned twin, its mixture indicator
  read as `<node>_indicator` when monitored; a row-shaped source, a node
  without an entry, or a prior `sd` would refuse gives no T. The total or
  common SD of an ungated root allocation is the node itself and keeps the
  node's prior-list law, also read without `multiply_by`
  (`.bt_random_scalar_source_prior()`).
  The within-block shares of a mean-variance SD component, in which T
  cancels, read the declared prior unchecked
  (`.bt_allocation_declared_scale_prior()`): they need only its mixture's
  event labels and the positivity certification of its inclusion event, which
  a declared mixture keeps even when it is no accepted T.
- Catalog quantities declare their exact `support` (from the prior
  provenance of their source coordinates; `NULL` when not derivable, and a
  composite SD's `[0, Inf)` hull is exact only when every scale prior is
  supported on `[0, Inf)`; the SDs, variances, totals, and variance shares of
  allocations with inclusion gates or a scale prior with a point component list
  the atoms of their own prior density as `points` of a `"mixed"` support,
  derived from the same measure as the density; where such a chain has no
  derivable atoms (an external SD source without an accepted scale prior, a
  composite SD outside its allocation component), the hull is declared inexact
  instead of an exact atomless interval; the original-scale correlation of a
  scaled block whose chain has gates or point-mass SD components has atoms at
  -1 and 1 that the catalog does not place, so its `[-1, 1]` is inexact too, while
  a fitted-scale correlation, undefined where an SD is zero, keeps an exact
  support) and `definedness` when the map is built;
  downstream packages read
  them instead of deriving supports.
- Draws that can be undefined are declared, never inferred from names or
  values: `parameter_draws()` sets the `undefined_draws` draw metadata of its
  `mcmc.list` from the catalog's `definedness` (canonical name to reason:
  `"correlation"` for random-effect correlations (every LKJ correlation,
  fitted- or original-scale, and the original-scale correlations of a block
  with scaled columns, are undefined where an SD is zero; a fitted-scale
  correlation whose block has no readable SD draws, because its external SD
  source is row-indexed or not monitored, keeps its fitted draws, since nothing
  establishes where it is undefined; on the original scale such a block's
  correlations are converted with the relative SDs of its columns and are
  undefined where a relative SD is zero),
  `"allocation_active"` for variance shares of gated total-variance
  allocations). Summaries such as `ensemble_estimates_table()` accept missing
  draws only for declared columns, summarize the defined draws, and footnote
  their share; any other missing draw is an error.
- Prior draws from `transform_prior_samples()` carry every generated monitor
  that the model defines deterministically from nodes with prior draws
  (allocation-derived SDs, Fisher-z/logit scalar correlations, LKJ factors,
  matrices, and partial correlations), computed with the model's definitions
  and the posterior evaluators, so that catalog quantities built on them
  evaluate on prior and posterior draws alike. The indicators of mixture and
  spike-and-slab priors and the inclusion probability and slab draws of
  spike-and-slab priors come from the components of their `rng()` draws (the
  stream of the other columns is unchanged); so do ordered-prior totals with
  these nodes of a spike-and-slab or single-slice mixture total. Multi-slice
  spike-and-slab totals share one inclusion probability and indicator, as in
  the fitted model; general mixture totals require one slice. Joint ordered
  prior draws reuse the first allocation under each declared shared `(id, factor)`
  key, while consuming every original per-prior RNG stream. Standalone prior
  calls remain independent. Latent
  group effects, nodes derived only from them, the component nodes of
  mixtures, and the auxiliaries of Dirichlet priors have no prior draws;
  catalog quantities that need them are unavailable from prior draws.
- Internal latent, realized, allocation, LKJ, spike-and-slab, and other
  implementation coordinates remain coordinate-only and must not be presented as
  original-scale public parameters. Raw estimates tables show them as backend
  coordinates with rendered labels that are not catalog aliases; semantic
  tables omit them, including the gamma allocation nodes of ordered-factor
  priors.
- Ordered-factor terms are summarized like the other contrasts: transformed
  tables show the level effects (without design-fixed zero levels and without
  the total, which the last level repeats); untransformed model tables show
  the sampled parameters, the total and the normalized allocation shares, on the
  fitted scale. The total of each slice (its total coordinate) and each share of
  a random allocation (derived from the gamma coordinates of its allocation,
  `mu_f_ordered_allocation[mid]`; fixed allocations have none, and a shared
  `id` allocation has the shares of every term that uses it) are catalog
  quantities: the total has the support and the prior law of the `total` prior,
  the share the support [0, 1] and the Beta marginal of the Dirichlet prior.
  The level of an ordered term (any linear combination of its coefficients) is
  the total of each slice times a convex combination of the combination's
  weights: its support is exact where that multiplier is fixed (equal weights,
  as the top level of a cumulative contrast, which is the total, or fixed
  allocations) and otherwise a hull of the total's bounds that is not exact
  (`.posterior_support_group_ordered()`), under the restricted total when
  conditioned. The levels of a term whose total is a mixture or spike-and-slab
  prior carry the component of the total (`ordered_total_component`) and the
  support of the level under each component (the spike is the point 0), so
  that its ordinate is reflected within each bounded component; in an
  ensemble (`mix_posteriors()`, also conditional) a component is a model and,
  for its ordered terms with a mixture total, the component of that total
  (keys `.model` and the parameter), or the model alone when no sampled model
  has such a total (the supports then follow from the prior lists of the
  sampled models). Ordinary spike-and-slab and mixture priors are not mixed
  across models. Mixed producers retain these primitive sources
  with their selected model and row; raw ensemble tables use their complete declared-model
  union, including fixed allocations and undefined shares in absent models.
  `JAGS_ordered_parameter_spec()` owns source names, labels (`f{total}`,
  `f[share: mid]`; the sampled columns keep the backend names), tensor
  projections and exact scalar point states. Every available ordered semantic value uses
  its retained primitive projection, including continuous cumulative effects;
  declared view transformations and undefined rows retain their meaning.
  Formula projections receive fitted weights and reuse the aligned fitted
  projection context directly, including ordinary coefficients, without
  reapplying an original-scale coefficient view. Select owners from nonzero
  fitted weights and retain every provided source of each contributing prefix;
  unrelated prefixes are excluded. Scaling belongs to the registered prefix's
  emitted scale record. Contexts agree within a prefix; combined-prefix targets
  union aligned sources by authoritative names and refuse contradictory overlaps.
  Raw ordered producers canonicalize each prefix from its retained primitive
  sources unless that prefix is being unscaled through its own emitted scale
  record. An unscaled prefix therefore canonicalizes raw values and atoms under
  either transform_scaled setting, even when another prefix is scaled. Scaled mixed
  objects without needed fitted ordinary sources are unavailable and must be
  recreated from their source fits; never combine fitted weights with original-scale
  draws or reconstruct fitted draws by inverting the scale map.
  Registered ordered families replay Gamma
  allocations and coefficient chains; `JAGS_ordered_density_kernel()` is the
  separate active-component numerical kernel, not a bridge density. Numeric
  literals and emitted total syntax are persisted as literal/emission evidence
  under the fitted parameter-map contract version; changes to their formatting
  require a deliberate contract-version decision, never an in-memory migration
  or acceptance of source-incomplete fits. Missing provenance requires a real
  refit. Continuous total families remain continuous with expression parameters;
  Bernoulli expression probabilities retain the declared numeric support.
  Expression point locations provide fitted snapshot values only unless a
  certified ancestor recipe exists, and never acquire point atoms from their
  wrapper or observed constancy.
- The `fitted_scale` of a fixed coordinate is `fitted_standardized` only when its
  design involves a standardized predictor (the intercept of a formula with a
  standardized predictor, and terms with a standardized component); every other
  coefficient keeps `fitted_original`, also in a formula that standardizes
  other predictors or has formula-scale metadata for another reason. The nodes
  that a coefficient prior declares besides the coefficient (the indicator,
  inclusion probability and slab of a spike-and-slab prior, the indicator of a
  mixture) take the fitted scale of their coefficient, found from the prior's
  declared nodes and never from their names.
- Validate coordinate uniqueness, quantity uniqueness, aliases, extraction
  recipes, and coordinate dependencies atomically at map construction. Public
  accessors reuse that result through the map runtime cache rather than
  rebuilding schema checks on every call, as long as the stored coordinate,
  quantity, and alias tables are still the constructed objects. Replacing those
  tables re-runs validation. The fit contract stores one
  `parameter_map_version`; there are no separate registry/catalog versions or
  fit attributes. Bump `.bt_parameter_map_version` whenever selectors or map
  semantics change.
  Version 17 corrects the persisted pure-rescaling classification of named
  random-effect fallback maps; older maps must not be relabelled in place.
  Version 26 was kept when 0.5.0.9002 corrected the stored original-scale
  classification of allocated random-effect SDs (maintainer decision,
  2026-12-01): 0.5.0 is released and a bump refuses every saved fit, while an
  older map under the new code keeps its earlier refusal and never returns a
  different result. Bring a version-preserving correction of a released
  schema to the maintainer; it is not the default.
  Version 18 gives the spike-and-slab and mixture nodes of a structured
  block's scalar-correlation prior random-effect roles and an
  `inclusion(cor)` quantity, as for SD priors.
  Version 19 makes a meandif or orthonormal factor term one exchangeable unit
  (one SD row, level-cell `cor` rows and `cor_total` rows, free LKJ
  primitives only).
- That cache is session-local: the map carries only a `runtime_cache_id`, and
  the entries live in a bounded package registry. Never attach a cache to the
  map itself - it would be serialized into every saved fit and replayed on load,
  long after the code that derived it changed. Consumers store map-derived
  values through `parameter_map_cache()`, supplying a key covering every other
  input they used; BayesTools owns that environment and discards all providers'
  entries whenever the map tables are replaced. The transformed prior densities
  of `as_mixed_posteriors(transform_scaled = TRUE)` live there, for the two
  most recently used input sets of each fit.
- Repeated pure work shares one session memo (`.bt_content_memo()`): validators
  of catalogs, selections, hypothesis ASTs, and label parts
  (`.bt_validate_once()`) and the formula coefficient transform keep recent
  inputs by reference and recognise them only when `identical()`. A modified
  object is validated or rebuilt again; nothing is marked on the object itself.
- Missing, malformed, or unsupported map metadata requires refitting with the
  current BayesTools version. Do not add in-memory migrations for stale fitted
  objects without an explicit maintainer decision.

## Random Effects

Random-effect compilation and reconstruction are shared infrastructure. Keep
block names, grouping levels, design columns, correlation structure, scale,
monitor names, and reconstruction metadata consistent across
`R/JAGS-formula-random*.R` and `R/random-effects-*.R`.

A block name is public (`prior_random()` overrides, parameter names and
labels, `blocks =`, `random_effects_compile()`): the `name =` of its term, else
its grouping label, both through `.bt_random_effect_sanitize_name()` (only
letters, digits and `_`; `g1:g2` is `g1_g2`, `name = "g.1"` is `g_1`). The
parser (`.bt_random_effect_automatic_names()`) names several terms without
`name` on one grouping label as lme4 does, with `_` for lme4's `.`, which no
block name admits: the first keeps the label's name and the following ones
are `<name>_1`, `<name>_2`, ... in formula order (after `/` expansion, per
level; a `random_effects_formula()` component prefixes them as other unnamed
terms). Those terms alone record `automatic_name` and `name_hint` (the written
call with `name = "..."`; for a level of a nested term, the `g/h` term as
written, whose `name` each level takes with the level appended, so the hint
keeps the nesting order of the groups), so formulas that compiled before keep
their stored terms; the model equals the one of the blocks named by hand with
those names. `.bt_validate_random_effect_block_names()` keeps automatic names
only while nothing addresses a block by name, by
`.bt_random_prior_addressed_names()`: the `random_block()` overrides and the
allocation `terms` of `prior_random()`, the `inclusion` names of a root
allocation without `terms` (which are then block names; its `weights` are
positional, and `component_names` and `parent` require `terms`), or the names
of `group_covariance` in `random_effects_formula()`; the shared settings
address none. Otherwise, and
when an automatic name collides with another block name, it refuses with the
released sentence "Random-effect block names must be unique." followed by the
terms and the names to give, class `BayesTools_random_effect_block_names`
(`BayesTools_random_effects_error`, `simpleError`), `reason`
`"named_priors"` or `"name_collision"`, and `blocks`. Duplicated names
without an automatic name keep the released plain refusal. A prediction
formula is named by the same rule over its own terms: a later automatically
named block is predicted from a term named in the formula or, without a
formula, by `blocks =`.

In estimates tables, `transform_scaled` selects fitted versus original predictor
units for both fixed coefficients and random-effect SDs, variances, and
correlations. `random_effects_summary` selects the depth of the summary,
independently of that scale choice. Allocation totals and weights retain their
declared parameterization. Catalog accessors continue to return their declared
quantities; fitted table rows that differ from original-scale catalog quantities
must not carry those quantity IDs. Original-scale availability errors and
induced-term footnotes apply only when transformation is requested.

A `multiply_by` multiplier `m` on a random-effect SD prior (a positive
number, written by `.JAGS_prior_number()`, or one scalar JAGS node reference,
a name or an indexed element such as `tau[2]`, validated by
`.bt_random_sd_prior_multiply_by()`; an expression is refused before any
syntax is emitted, while fixed terms accept one: see the fixed-term `multiply_by` paragraph above) states the SD in units of `m`, as for fixed terms: the SD parameter keeps its
declared prior, coordinates, monitors, labels, and summaries, and the
compiler writes the block's effective SD vector
`<stem>_xRE_STDx[j] = m * <sd>` (`.bt_random_effect_sd_assignment_syntax()`),
which every compile mode and parameterization reads (sampled noncentered,
centered and mean-centered latents, structured blocks, and the marginal
covariance syntax). It applies to the SD priors each block compiles, after
term overrides and allocation binding (`.bt_random_effect_sd_spec()`: shared,
block, per-term, and unit SDs, every covariance structure, the container of
a mixture or spike-and-slab prior, an ordered prior for all of its SDs), and
to the total SD of a variance allocation (`source$prior` of the binding),
which multiplies every SD derived from it; allocation SD nodes, `sd_total`,
`var_total`, and the shares stay declared. A multiplier on a correlation
prior, an allocation's weights or gates, a spike-and-slab inclusion prior,
or a component of a mixture, spike-and-slab, or ordered prior (of a bound
ordered prior, only the allocations bound to its term's ordered factors) is
refused with the released message and class
`BayesTools_random_effects_multiply_by` (`BayesTools_random_effects_error`,
`simpleError`; `.bt_check_random_block_multiply_by()`,
`.bt_check_random_allocation_multiply_by()`), as is an invalid value. Unused
priors (a shared SD every block or every term of a block replaces, the SD of
a block whose SDs come from a variance allocation, a correlation of a block
without one, an ordered allocation entry for a factor the term does not
order, a specification of a formula without random effects) are not checked.

Each compiled block records its per-column multipliers as
`random_term$sd_multiply_by` (a list with `NULL` entries, also when it has
none); the record marks a design that applies them
(`.bt_formula_design_random_sd_multipliers()`). The rebuild state carries it
as `random_sd_multipliers`: a design saved without the record (BayesTools
0.5.0, which stored and ignored such multipliers on random intercepts, shared
SDs, correlations, and allocations, and the fits #131 rebuilt) is rebuilt
without applying, checking, or recording multipliers, so inputs with or
without the attribute replay it; the multiplier 0.5.0 refused (on the SD
prior of a slope or factor term, `.bt_random_effect_sd_term_spec()`) stays
refused there. A design with the record is rebuilt with its multipliers, and
the bridge comparison (`.bt_JAGS_bridge_validate_random_term()`) and
`.bt_formula_rebuilt_design_check()` compare `sd_multiply_by`, so inputs that
drop or add a multiplier do not replay it; both refusals name the block and
each changed multiplier (`.bt_random_sd_multiplier_change()`). The bridge comparison of formula
prior metadata ignores `multiply_by` on random-effect priors; the record
decides. `JAGS_formula_draws()` of draws without a design is a new
compilation.

R consumers take the effective SDs from `.bt_random_effect_sd_draws(effective =
TRUE)` or `.bt_random_effect_apply_sd_multipliers()` (a parameter multiplier
is read from the bridge's natural state, the draws, or a point prior, and a
missing one refuses with `BayesTools_missing_monitored_columns`; conditional
prediction and `.bt_random_effect_marginal_covariance_samples()` first replay
an unmonitored expression-point multiplier from its parents through the
stored point resolver, `.bt_random_effect_materialize_sd_multipliers()`, as
fixed terms do): conditional,
marginal, and new-level predictions, `random_effects_marginal_vcov()`, the
factor states, bridge contributions, the marginal bridge evaluator, and the
bridge context's `scale$column_sd` and `covariance` (its `nodes` keep the SD
parameters). Summaries, the catalog, draws, and `parameter_prior_density()`
report the declared SD (`effective = FALSE`, and
`.bt_random_effect_prior_list_declared()` strips the multipliers from the
random-effect priors and allocation sources before a density is built);
`parameter_declared_prior()` returns the prior with the multiplier its
block records for that SD (`.bt_random_scalar_source_multiply_by()`), also
on its scalar projections (a vector point coordinate, the total of a
one-increment ordered SD), and without the attribute when none is recorded
(a design saved without the record, an external scalar source, a
correlation); the internal density routes read the law without it
(`.bt_random_scalar_source_prior()`). The predictor dependencies list a
parameter multiplier as `"multiplier"`.
Original-scale SDs transform the declared SDs: the multiplier commutes with
the column rescaling when every original-scale column combines columns of one
multiplier, an omitted one counting as `1`
(`.random_sd_multiplier_rows_certified()`); otherwise the SD is unavailable
(reason `"random_sd_multiplier"`, `NA` in the tables). Original-scale
correlations are those of the effective covariance: where a column combines
columns of different multipliers they are computed with the multiplier draws
(named ones from the fitted-scale draws or the scale's state constants; the
catalog correlation keys then depend on them), and without those draws that
column's correlations are unavailable for the same reason. `shared_leaf =
"select"` (one selected catalog quantity) records these quantities instead
of refusing the block, so a selection is refused only when it is one of them
(`.random_sd_multiplier_check_selection()`); `"stop"` (whole-posterior
transforms) refuses and `"na"` (tables) writes `NA`.
When all dependencies are points, a row that has no declared SD because
its units differ stays derived in the catalog. Only a request for the
unavailable view fails. Supplied draws of a parent allocation that spans
blocks use the allocation source directly, without looking up a single block.
`random_effects_marginal_update_plan()` is unsupported (reason
`"random_sd_multiplier"`) for a formula with any multiplied block, since its
plans place candidate values on the column scales.

Keep the parser's two random-effect families separate:

- `id()`, `diag()`, and `us()` / `un()` are random-coefficient formulas. Plain
  bars default to `us()` and double bars to `diag()`. Intercept controls have
  their formula meaning, while factor bases come from stored contrast metadata;
  `random_block(contrasts = ...)` is the explicit block-level override.
  The left side supports continuous slopes, factor slopes, and interactions;
  `1`, `0`, and `-1` control its intercept. A predictor named `intercept` is
  refused in a block as in the fixed-effect terms, with the same message
  (an unclassed error; `.JAGS_random_effect_formula()`): its coefficient and SD
  would be named as the block's intercept. The check also reads the original
  index variables of a structured block, whose normalized formula replaces
  several (`cs(t + intercept | id)`) by one combined index. `id()` shares one SD across
  independent columns, `diag()` has one SD per independent column, and `us()`
  has one SD per column plus an unstructured correlation matrix. Reuse existing
  fixed-factor contrasts by default when available. Their terms follow the
  formula's coding mode (see "Fixed-factor contrasts belong to
  `prior_factor()`" above): under the default declared coding,
  `us(0 + group | study)` with independent block contrasts has one correlated
  coefficient per group level and no random intercept, while `0 + group` or
  `group:x` without `x` with another contrast keeps that contrast (a
  structural zero); R coding codes them by level indicators.
- `cs()` / `hcs()`, `ar1()` / `ar()` / `har()`, and `car()` own an index basis.
  They reject block contrast overrides. `cs()`, `hcs()`, `ar1()`, and `har()`
  reject intercept controls; `car()` has no intercept, so it rejects an explicit
  `1` and accepts the redundant `0` and `- 1`. Discrete indices
  use persisted factor levels or sorted unique values; `car()` uses actual
  finite numeric distances. CS/HCS accepts one or more discrete columns,
  combining multiple columns by their observed interaction. AR1/HAR accepts
  exactly one discrete column. Discrete indices accept factor, character,
  numeric/integer, or logical values. CAR accepts exactly one finite
  numeric/integer coordinate or an ordered factor with numeric level labels.
  CAR design columns are named `<time>_<coordinate>` with `p` for the decimal
  point (always `.`, whatever `options(OutDec)`), `m` for a minus sign; a
  stored block is compared with a rebuilt one by its time coordinates
  (`.bt_random_effect_comparable_column_names()`, and the columns of the
  contrast matrix of an ordered-factor time with
  `.bt_random_effect_comparable_contrast_matrices()`; values and level rows
  are compared as they are), so a fit saved while another decimal mark was
  set predicts, bridge samples, and rebuilds its draws.

Do not treat `hcs()` as an alias for `us()`: HCS has one common pairwise
correlation and level-specific SDs, whereas US estimates an unrestricted
correlation matrix. Persist basis ownership, resolved index levels, design
columns, and public labels for every consumer.

Complete omitted correlation priors after resolving the structure and dimension.
Missing local covariance subcalls inherit the shared covariance; supplied
covariance constructors replace it completely with their constructor defaults,
including removal of its covariance-only SD fallback. Parent prior printing uses
the same resolved block and marks a correlation that depends on the formula
block's dimension "(when the formula block has a correlation parameter)".
Non-point vector SD laws are unsupported and refuse before nonnegative compiler
mutation; scalar and deterministic point behavior remains.
The scalar `cor_scale` omission/error rule applies to multi-column scalar
correlation structures only. US/UN uses LKJ; ID/DIAG and single-column blocks
have no applicable scalar correlation.

US/UN uses `LKJ(1)`; CS/HCS uses raw `Uniform(-1 / (K - 1), 1)` whose JAGS hull
is closed while evaluation treats the CS singular bound `-1/(K-1)` as open;
AR1/HAR uses raw `Uniform(-1, 1)`; CAR uses raw `Uniform(0, 1)` and includes
`rho = 0`. Do not treat Uniform as an open-interval family. Explicit scalar
priors retain
their Fisher-z default scale. In double precision a Fisher-z coordinate beyond
about 19 (a logit coordinate beyond about 36.7) in absolute value maps to
`|rho| = 1`: centered fits stop in JAGS ("Invalid parent values"), noncentered
draws are refused when the correlation is reconstructed, and a CAR prior whose
whole transformed support saturates is refused at compile time; narrower
correlation priors avoid it. The compiler applies no cutoff or truncation. SD magnitude belongs to the outcome model:
BayesTools must not supply a generic scale, and direct `JAGS_formula()` use
requires an SD prior, SD source, or variance allocation.

Sampled blocks are noncentered (standardized latents), centered (zero-mean
realized coefficients), or mean-centered (hierarchically centered;
`R/JAGS-formula-random-mean.R`). A mean-centered block samples its group
effects around the fixed terms it absorbs: whole terms whose columns lie in
the span of the block design (a constant least-squares map A; the predictor
keeps the rounding residual `(X_a - Z A) c_a`, so exactness never rests on
the span tolerance), whole group-level terms through the block's all-ones
column (every declared group observed), and the locations of a linked
mean-centered parent whose groups contain its groups and whose design is
exactly `Z P`. Blocks resolve parents first (proper nesting, formula order
otherwise); each fixed term and each parent is absorbed once; terms only
partly spanned stay in the predictor; a rank-deficient design or nothing to
absorb is refused. The top-level `prior_random(parameterization =
"mean_centered")` is the request of every sampled block without its own
`parameterization`; it names no block, so automatic block names stay
available. The top-level default `NULL` declares no parameterization and
means `"noncentered"` unless a sampler policy fills it or a rebuild reads it
from the fitted design (the sampler policy paragraph above). Such a block is compiled noncentered instead of refused when it
cannot be mean-centered: an SD that can be zero (an SD prior with an atom at
zero, an inclusion gate, an external SD source, or a budget fixed share at
one), CAR or known group covariance (all decided when the block resolves its
parameterization), or a rank-deficient design or nothing to absorb (decided
by `.bt_random_effect_mean_fallbacks()` for the blocks that pass those
checks). The default also compiles the structured blocks `cs`, `hcs`,
`ar1`, and `har` noncentered when they pass the first checks, with the
reason `"default noncentered parameterization: <structure>"`
(`.bt_random_effect_mean_default_structure_reason()`): their mean-centered
conditionals mixed far worse than their noncentered latents (glmmBMA's
sleepstudy runs), so they enter the planner only through the second plan
below, and it can give their absorbable terms to other blocks. Their own `random_block()` request
still mean-centers them (unlike CAR, which it refuses); the parameterization
changes only the sampling, not the model. The first block in translation order that
cannot be mean-centered falls back and the rest are translated again without
it, until all remaining blocks can be. An explicit block-level
`"mean_centered"` request outranks blocks that are mean-centered only by the
default: when the translation stops at an explicit block that has nothing to
absorb and no parent, the default blocks before it in the translation order
of the blocks that remain are tried one at a time, in that order, each by
translating all blocks again without that block alone, and the first whose
leaving out lets the translation finish without refusing an explicit block
falls back (the rescued block). The planner then continues from that
translation alone, exactly as for an explicit noncentered request on the
rescued block, except that the add-back step below tries the rescued block
too, after the others; so a rescue compiles the model of an explicit
noncentered request on the rescued block, or, when the rescued block is
added back, of explicit noncentered requests on the blocks that stay out
(`.expect_rescue_identity()` in the tests). In `~ x + (1 | k) + ar1(t | h)`
with `h` explicit, `k` falls back and `h` absorbs the intercept. In `~ x +
v + re(0 + x | g, name = 'a') + re(1 + x | h, name = 'e') + re(1 + x + v |
k, name = 'b') + re(0 + x + v | g, name = 'c0')` with `e` explicit, leaving
out `a` lets `b` take every term, `c0` falls back, and `a` is added back as
the parent of `e`. The rescued block's reason names the explicit block it
yields to and, when the last enlarged set fails at another block, that
block too (`.bt_random_effect_mean_fallback_reason()`). When no single
default block does, the explicit block is refused as before, as are an
explicit rank-deficient block and an explicit block whose terms another
explicit block takes; there is no joint search, so `~ x + (1 + x | k) + (1
| q) + (1 + x | g) + (1 | sub)` with only `sub` explicit is refused, as it
is with `k` explicitly noncentered. Models that compiled without this step
are unchanged. Then each block left out for having
nothing to absorb is added back, the first in translation order (of the
blocks other than the rescued one) first,
whenever every block of the enlarged set can be mean-centered (it may take
the terms of a remaining block that becomes its child), repeated until none
can be added. So no block that was left out can be added on its own; there
is no joint search, and left-out blocks that could only be added together
stay out (in `~ 0 + x + v + w + re(0 + x + v | g:h, name = 'a') + re(0 + x +
v + w | g:j, name = 'b') + re(0 + x + v | h, name = 'c0') + re(0 + x + v + w
| h, name = 'd0') + re(0 + x + v + w | g, name = 'e')` the default keeps
`{a, b}`, while explicit requests on `{a, b, c0, e}` compile). Ties go by
translation order: a fixed term that several blocks can absorb goes to the
first, and a parent links one child, the first (`~ x + (1 | g) + (1 | g:h) +
(1 | g:j)` keeps `g` and `g_h`; with the children swapped, `g` and `g_j`).
The losing child's reason names its parent block as already linked to the
other child.
The structured default yields to explicit requests: when this plan (steps,
rescue and add-back) refuses one for having nothing to absorb and no
parent, the formula compiler plans the formula once more, with the same
steps, with the structured default blocks compiled as ordinary default
blocks (`mean_centering_serves`; for a formula that compiled before the
structured default, the plan it had then) and keeps that plan when it
refuses no explicit request. Otherwise the first refusal stands, also when
the second plan's recompilation or planning stops with an error (such as
the dense compiler limits for a block that the first plan compiled
group-local); a rank refusal, which no plan changes, starts no second plan.
A structured block the second plan mean-centers records `"default
hierarchical centering around absorbed fixed terms; the default noncentered
parameterization of its <structure> yields to the block '<name>', which
requests mean centering"` (the refused block) when it is the mean-centered
parent of the refused block or of such a parent, and otherwise `"default
hierarchical centering around absorbed fixed terms; it follows the default
because the block '<name>' requests mean centering"`; one it leaves out
keeps its first compilation and the structured-default reason. The
warnings of the second compilations are raised only for the blocks the
kept plan mean-centers. In `~ x + ar1(t | g) + (1 | k) + (1 | q) + ar1(t |
h)` with `h` nested in `g` and only `h` explicit, `g` takes the intercept
and is the parent of `h`, the model of explicit requests on `g` and `h`;
with `u + ar1(u | m)` added (`u` an index in the fixed part), `m` also
takes `u` and follows the default. The compiler emits the kept plan's
translations without resolving them again.
The remaining blocks are those that their own `random_block()` requests would
mean-center, and the two specifications compile the same model. A block that
falls back there is compiled again noncentered; that compilation does not
repeat a warning its first compilation raised (same message) and shows any
other. Its record
keeps `requested = "mean_centered"` with `resolved = "noncentered"` and the
reason; a marginalized block resolves to `"marginalized"`. The SDs can also
be zero through the priors of model parameters: a named `multiply_by`
multiplier whose prior puts positive probability on zero, or a budget's
external total with a point prior at zero. The compiler reads them from
`model_prior_list` of `.bt_JAGS_formula_compile()`, to which it adds the
compiled priors of the formula's own terms under their node names
(`<formula>_<term>`); `JAGS_fit()` hands it its `prior_list` and the priors
of its other formulas. Before any block is resolved, `JAGS_fit()` binds the
fixed-term priors of every formula (`.bt_JAGS_formula_compile()` with
`fixed_only`: ordered metadata, R-squared budgets), so that a block reads the
bound priors of a formula compiled after it and neither the order of
`formula_list` nor a cycle of formulas whose blocks name each other's
coefficients changes a decision (the result and the model text keep the
order of `formula_list`). A formula's fixed terms are bound after those of
the formulas its term multipliers name, and in a formula with a diluted
budget the point locations it uses (`.bt_formula_fixed_waves()`, which can
decide a dilution role); formulas on a cycle of such references are
bound in one wave from each other's declarations (with `prior_none()` as a
point at zero, `.bt_formula_declared_priors()`). The blocks then compile in
`.bt_formula_compile_order()` (after the formulas whose coefficients they
name), reading the compiled priors of the formulas before them and the
bound fixed-term priors of the others. The warnings and messages of the
binding are raised by the compilation. A multiplier's prior is the
declared prior that owns its node (`.bt_prior_node_owner()`, as for SD
sources above: an entry, an element of a vector, factor or ordered prior, a
generated node's component or indicator). Its zero mass is decided by
`.bt_random_effect_node_zero_mass()` and
`.bt_random_effect_multiplier_zero_mass()` from the declared prior only.
Certainly none: a continuous `prior()` family (also PET and PEESE) with
numeric truncation, whatever its parameters (numbers or expressions: no
value of them gives a continuous law an atom), an element of a continuous vector, factor or Dirichlet
prior, a Jeffreys prior, a point at nonzero numbers, a discrete prior with
numeric parameters whose states exclude zero, a spike and slab or mixture
whose every reachable component is on this list, a mixture indicator, a
coordinate of an ordered prior whose total is on this list and whose shares
are positive fixed weights or Dirichlet elements with numeric
concentrations (`.bt_random_effect_ordered_zero_mass()`), a regularized
coefficient (decided by the global scale of its group, which its
constructor requires to be a positive number or a continuous prior on
positive values), and a generated node that is positive with probability one
(the Gamma variables of a Dirichlet law and the Dirichlet allocations of an
ordered prior). The nodes of the core of a gated or spiked R-squared budget
(`.bt_R2_core_nodes()`, its realized total among them) have the laws its
emitter gives them by coordinate (`.bt_R2_core_node_laws()`, kind `"law"`
with `.bt_node_coordinate_law()`): a gate can be zero unless a spike
truncates a single gate, an open flag also when the spike can close the
budget, the indicator, the realized total and a linked slab variable when no
unit can be open, an allocation when its unit can be closed (for a diluted
budget, from the rows of its table with positive probability); the Gamma
coordinates, H, the Beta slab variable, the spike's Beta inclusion and the
shared rate never; their supports are {0, 1} (or {1}), [0, 1] or
[0, Inf), so they all pass the SD-source check. Certainly
positive: a point at numeric 0 (also a `prior_none()` component or
undeclared-yet term), a discrete prior with zero among its states, a spike
and slab whose spike is a point at 0 and whose inclusion can exclude the
slab, a spike-and-slab indicator unless its inclusion is certainly one, a
coordinate of an ordered prior whose total has mass at zero or whose fixed
share is zero, and a mixture or spike and slab reaching a component on this
list. Positive as well, by the maintainer's decision: any other prior that,
after unwrapping mixtures (components of positive weight,
`.posterior_support_positive_prior_indices()`) and spike-and-slab priors
(the spike and the slab that the inclusion can select,
`.get_spike_and_slab_inclusion_state()`), and as the marginal of a vector or
factor element, reaches a point at zero, a point whose location is an
expression (reported as "an atom at an expression, which can be zero"), or a
Bernoulli prior with zero in its truncated support
(`.bt_random_effect_multiplier_zero_atom()`; a mixture whose point at zero has
a prior weight that underflows counts). Everything else owned by a declared
prior is not established (a discrete prior with expression parameters, a weight
function as a parameter, a prior with its own `multiply_by`, a generated
node without an established law such as a local weight of an opt-in nested
layout, an ordered prior without bound metadata). A generated node with the
law its emitter fixes (the nodes of an R-squared core, a multivariate prior
or a selection prior, as for SD sources above) is decided by its coordinate:
a constant by its value (a point at an expression can be zero), a declared
prior by the rules above, a continuous coordinate never, and a coordinate
composed over mixture branches when one of the branches of positive weight
can be zero. Positive mass or a
declared prior that does not establish it makes the default fall back and an
explicit request stop before JAGS
(`BayesTools_random_effects_mean_centered_unavailable`, fields `block`,
`source`, `reason`; `BayesTools_R2_random_unavailable` for a budget's zero
total); no mass mean-centers; refits resolve alike and `JAGS_extend()` keeps
the stored design. Only a multiplier that no declared prior owns (a node of
the model syntax, any node outside the formula for `JAGS_formula()` alone; a
`prior_none()` entry of `prior_list` writes no node of its name) is not
decided: the default falls back with the "could not be established" reason,
and an explicit request proceeds as before the check, so that its SDs cannot
be zero is the caller's responsibility. A point location that is an
expression is never evaluated in R: JAGS evaluates the emitted text, and a
constant that cancels can be nonzero in R and exactly 0 in JAGS.
The default's choice is made once, where there is no fitted design
(`JAGS_fit()`, a bare `JAGS_formula()`). A rebuild against a fitted design
(the draw carrier of `JAGS_formula_draws()`, conditional and marginal
bridge rebuilds with formula inputs) compiles each block that the supplied
`prior_random()` leaves to the default and whose fitted record came from it
(`.bt_random_effect_default_resolution()`) as if its fitted resolution were
requested explicitly, keeping the fitted request and reason; the planner
(fallback loop, add-back, multiplier classification) does not run there and
needs no model priors. Each block's record keeps where its resolution came
from, `parameterization_origin`: `"default"` (the top-level default, also
when replayed) or `"explicit"` (any other request); the replay is decided
from this field only, never from the reason text. A record without the field
is explicit: designs saved before the default existed rebuild as before, and
designs saved by earlier states of this unreleased branch are not replayed.
The checks that supplied inputs match the fit are unchanged and independent
of the replay (a supplied explicit setting that differs from the fitted
request is refused). The fitted predictor reads the group locations instead of
the absorbed terms and parent; the translation has a unit Jacobian, so
priors, posterior, semantic coefficients, standardized latents, evaluator,
predictions, and bridge coordinates stay those of the noncentered model.
Correlated mean-centered blocks use sequential scalar conditionals (Gibbs
updates; a dense `dmnorm.vcov` node gets a slow multivariate slice sampler)
in the arithmetic of the noncentered transforms that reconstruction replays:
the LKJ factor, the CS prefix recurrence, and the AR(1) recurrence. Free LKJ primitives are scalar
`dbt_lkj_cpc` nodes, so their bounded slice samplers evaluate the model only
inside `(0, 1)`. Bridge sampling compares the persisted translation by
identity when it rebuilds the design. CAR blocks and known group covariance
are not mean-centered; `auto` never resolves to it. A design saved while the
default still mean-centered structured blocks records them with origin
`"default"` and resolution `"mean_centered"`, and its rebuilds replay that
record like any other.

Random-effect catalog names use `(formula) owner: quantity(arguments)`.
Parentheses contain coefficient or parameter names; square brackets contain
factor or index levels, and curly braces contrast coefficients that are not a
level (`sd(g{j})`). Use public `cor`, while any compact backend `rho`
coordinate remains internal. Total-variance allocations expose `sd_total`,
`var_total`, and `var_prop(...)`; mean-variance allocations expose `sd_common`,
`var_common`, `var_prop(...)`, `var_mult(...)`, and `sd_mult(...)`. The new
within-block fraction is defined on positive-variance draws in fitted
coefficient units. Its recorded index is the Dirichlet coordinate, also used
by the variance multiplier. The SD multiplier retains its offset index.
For these three within-block summaries, the extraction key records the
compact reporting quantity in `standard_quantity`. Use `var_mult` when the
compiled design allocates a separate SD to each marginal level cell; use
`var_prop` for coefficient blocks. Classify the term from its formula,
concrete factor contrasts and SD leaves. Names and observed data patterns
are insufficient to establish a level basis.
Determine positivity from the common source and each ancestor weight and gate
before numerical products. A row-specific SD supplies a common definedness
event only with an explicit positive-source declaration.
For a declared positive external SD, the catalog also lists source coordinates
that were monitored. Validate any supplied scalar or row values before
selecting dependencies, including extra coordinates in a draw view. The
declaration remains sufficient when the replay omits that optional monitor.
Inclusion quantities follow the same labels: `inclusion(sd)` for the SD shared
by all columns, `inclusion(sd(f3:h3))` for the SD prior of a term (the term of
the prior's own name, never a backend `__xXx__` name or a list of cells),
`inclusion(sd(x)[component])` for a mixture component, `inclusion(cor)` for
the scalar-correlation prior of a structured block on any `cor_scale` (its
inference row is `<owner>: cor`; its prior listing keeps the sampling scale,
`<owner>: cor (Fisher z)` or `cor (logit)`), and, for an allocation
component, `inclusion(<component>)` with the allocation's public
`component_names`, as `var_prop(<component>)` has them.
Gate-only roots are slab-plus-inclusion containers and do not publish a root
`sd_total`; the child-split total is the public realized total.
A block allocation's `gate_action` decides what a closed gate does to its
component's variance (incoming SD T, weights w, gates I, active weight
s = sum_j I_j w_j): `"remove"` (the default; also every declaration, bound
record and saved fit without the field) gives component SD T I_j sqrt(w_j)
and realized total variance T^2 s; `"redistribute"` gives T I_j sqrt(w_j / s),
0 when s = 0, and T^2 1[s > 0]. Each nested node acts on the SD its parent
component passes down, with its own action. The declaration always carries
`gate_action`; the bound allocation records (also when a child consumes every
component) and the bridge metadata carry it only when it is `"redistribute"`,
so a removal record keeps the fields of a fit that predates the option and
stored and rebuilt designs compare identical. Only a weighted factor of a
redistributing node with gates differs from a removal factor: it adds
`gate_action`, `peer_inclusion_names` (every component's gate in weight-index
order, `NA` when ungated, its own gate at `index`), `active_weight_name` and
the owning `allocation`; the model defines s once per node and the factor as
`I_j * sqrt(w[j] / max(w[j], s + step(-s)))` (never `equals(s, 0)`, which JAGS
also returns for small positive s). R evaluators, the bridge and the catalog
compute the multiplier from the weights and the peer gates, which are
dependencies of the SD (also of an SD-component child's SDs, through its
parent factors) but not inclusion-event gates. `var_prop` is
I_j w_j / s under either action, with today's definedness, and `sd_total` /
`var_total` use the retained fraction (s or 1[s > 0]) separately from s.
Gate-only and ungated allocations emit the same syntax under either action.
Gate states classify each factor per draw as closed, identity (an open
gate-only factor or a sole open redistributed component) or a continuous
share; a positive source point is an SD atom only on draws whose whole path
is identity. The closed atom is the gates alone: an open redistributing
factor (or total) whose open components all have zero weight (s = 0, an
event of prior probability zero) is 0 by the law but continuous, as an open
zero-weight component under removal.
Conditioning a gated total on presence ANDs the binding-factor (parent) gates
that define a positive realized source, not every nested component gate. A
total of an allocation without parent gates whose components all have
inclusion gates is conditioned on the OR of the component gates (at least one
active); one whose components all have inclusion gates and which also has
parent gates combines both kinds of gates and is refused
(`parameter_mixed_posterior()` stops with "combines parent-allocation and
component inclusion gates"); a total without parent gates and with an ungated
component has no inclusion gate and is not conditionable.

Downstream consumers may explicitly request centrally generated simplified
names. Simplification removes only a sole `intercept` argument and permits
omitting an owner only when resolution remains unique; non-intercept arguments
stay explicit. A known group covariance has a fitted `sd`/`var` kernel scale,
not an `sd_mult`/`var_mult`.

A bare random formula or unnamed one-entry formula list suppresses a redundant
top-level component prefix. An explicitly named one-entry list retains its
name. In lists with two or more entries, generate missing names as
`component 1`, `component 2`, and so on. Keep allocation `name` as a required
stable backend identifier and use `display_name` and `component_names` for its
public semantic labels.

`random_effects_marginal_vcov()` owns posterior `Z G Z'` construction.
`random_effects_marginal_variance_factors()` exposes validated row-aligned
factors for downstream likelihoods that can marginalize only supported blocks.
`random_effects_marginal_update_plan()` classifies a selected public quantity's
exact scalar covariance update from the parameter map and compiled random
design; downstream optimizations must use this metadata rather than infer an
update form from posterior samples or evaluated covariance matrices.
One conditioning rule holds for every structure (plan field
`held_fixed = "allocation_weights"`): setting an allocation-derived SD to `v`
holds the allocation weights and every non-allocation coordinate fixed and moves
the allocation scale `tau` (`SD_k = tau * m_k(w)`, so `tau' = v / m_k(w)`, with
`m_k(w)` the product of the square roots of the weights on the path from `tau`
to the SD), the conditional of the variance prior declared on the independent
`(tau, w)`: the moved coordinate has the `tau` prior with Jacobian `1 / m_k(w)`
for an SD value and `1 / m_k(w)^2` on the variance parameterization of the scale
for a variance value. The scale reaches every block whose SD binding uses it,
through nested allocations (a split root with one `<block>_components`
allocation per block) or a shared `random_sd_source()`; the plan's `blocks`
lists all of them, the selected block first. One reach computation serves every
quantity that is the allocation scale times weights: the component `sd`/`var`
and the aggregates `sd_common`/`var_common`/`sd_total`/`var_total` of a nested
allocation (or of one with a shared source) move the root scale of their
allocation chain (`allocation$source`) with every weight fixed, so their plans
list the blocks of the sibling allocations as well. A reached block whose
columns are all driven by `tau` has its covariance multiplied by `c^2`,
`c = v / SD_k`, on every covariance structure, so the plan is the affine `scale`
plan (`A + h(v) B`) of the summed contribution of `blocks` whenever the scale
drives every column of every reached block, when the public SD is on the fitted
coefficient scale. If it drives only part of the columns of the one block it
reaches, the plan of a component SD is the factor `column_scale` plan with
`driven_columns`, and the grid carries `column_factor` for them, provided the
selected column is among the driven ones (a column the scale does not drive
would not move: `unsupported`, reason `selected_column_not_driven`); a scale that
reaches several blocks and only part of their columns, or part of the columns of
a block for an aggregate (which has no selected column), has no exact scalar
update (`unsupported`, reason `partial_scale_reach`). Downstream priors for the
update (RoBMA's IWMDE prior side) use the same conditional and move all reached
columns. A direct per-column SD keeps `column_scale` with its siblings fixed and
has no `held_fixed`. The catalog index of an SD is its SD leaf, not a column:
`component_index` is the first column of the selected SD, and an SD shared by
several columns lists all of them in `driven_columns`, whose scales the grid's
candidate replaces (a direct SD) or multiplies by `column_factor` (an
allocation-derived SD).
Formula-scaled allocation-derived SDs (pure rescalings included: the plan's
candidate values are on the fitted coefficient scale), and SDs that depend on
several fitted coordinates, have no exact single-coordinate update and are
`unsupported`.
Do not make a downstream package reconstruct these quantities from raw JAGS
columns.

Preserve explicit new-level policy and the distinction between full covariance
and `diagonal_only` output. Structural unavailability is not permission to
silently substitute zero covariance or a diagonal approximation.
Posterior-indexed row SD sources require explicit `fitted_rows` for supplied
prediction data. Only the unavailable new-row capability branch uses
`BayesTools_prediction_new_rows_unavailable` (parent
`BayesTools_prediction_unavailable`), with reason
`posterior_indexed_row_source`, block, displayed source label, affected
prediction-row indices and caller context. Evaluable source callbacks return
before this branch. The refusal applies only to new rows whose source is read,
under `new_levels = "sample"`: rows zeroed under `"zero"` read no source and
their `fitted_rows` entries are validated but ignored, so callers pass
`new_row & <policy is "sample">` to the fitted-rows check. Preserve
missing/malformed mapping validation precedence
and existing invalid-source and missing-monitor conditions; those do not mean
new-row capability is unavailable.
Known-group covariance marginal sampling supports noncentered multi-column
ID/DIAG/US blocks with the declared group kernel and each posterior draw's
coefficient covariance; the one-column sampling stream remains unchanged.

A single grouping factor keeps its declared levels as fitted groups, including
levels without fitting rows, and the fitted term records the observed ones in
`group_observed_levels`. Prediction (conditional and marginal) routes every
unobserved level through `new_levels` exactly like a new level. Blocks with a
known group covariance are the exception: the kernel intends its declared
levels, which keep their fitted coefficients. Multi-variable groupings contain
only observed tuples.

`JAGS_formula_group_effects()` returns the coefficients prediction multiplies
by a block's design, from `.bt_random_effect_group_coefficient_draws()`: the
monitored coefficients, else the latent effects with the effective SDs and
Cholesky factors of `.bt_random_effect_latent_coefficient_inputs()`, combined
by the column helpers that the contribution code uses too, so a coefficient
rule changes in one place. It keeps the groups prediction treats as fitted
(not `.bt_random_effect_prediction_unobserved_groups()`). The original scale
applies the block's exact map `b_o = A b_s`
(`.bt_formula_unscale_design_transform()`, as the SD summaries); the
name-paired fallback of `.random_sd_unscale_matrix()` is not exact for
effects, so a block it would serve is refused (`original_scale_not_representable`),
as is a block whose map is not uniquely determined
(`original_scale_not_identified`; a rank-deficient block with a determined map
returns effects). The map is applied with `.bt_formula_checked_product()`: an
effect it takes outside double precision (a nonzero product underflowing to
zero, an overflowing product or sum) is refused with
`BayesTools_formula_transform_unavailable` (`nonfinite_transform`) and the
remedy `scale = "fitted"`, while exact zeros (closed gates) stay exact zeros; no
extended precision is attempted. Structured blocks (decision D5), row-indexed
SD sources and effects that are undefined (`NA`) in some draws are refused with
`BayesTools_group_effects_unavailable` (parent
`BayesTools_prediction_unavailable`; reason `structured_block`,
`row_indexed_sd_source` or `undefined_draws`, block, structure); the accessor
checks the reconstructed effects, the shared reconstruction and prediction
keep their values.

Grouping identity uses tagged exact numeric keys (17 significant digits with
a '.' decimal mark and equivalent signed zeros) or tagged UTF8 character keys.
Display labels remain ordinary labels, disambiguated with '[<key>]' only when
needed. Prediction matches exact keys first. Numeric input can display-match
only character-owned training levels; character/factor input can match a unique
fitted label, but ambiguous raw labels refuse before the new-level policy.
The existing structured metric/index replay has its separate unique-label
fallback policy; grouping ownership does not change that policy. The current
formula schemas above require persisted component ownership and refitting
older designs.

## Verification

Use deterministic syntax and design assertions before live fitting. Follow the
profile order and centralized fixture rules in `testing.md`; do not duplicate
model fitting inside a focused consumer test.

`JAGS_with_draws()` creates a nonsampler `BayesTools_draws_view` with only
`original_fit` and `mcmc` slots. It retains the full original fit, copies
nonruntime analysis attributes and the unchanged parameter map, and clears
fit-level draw metadata and cached posterior estimates. Local view overrides
do not modify the original. Descriptive readers use supplied draws and actual
chain geometry; pooled coda draws use chain-major indices, while coda lists
retain chain timing. Extension, model convergence and bridge sampling refuse
views with classed errors before runtime/default arguments are forced. Extend
`fit$original_fit` and regenerate the view; missing view coordinates require
regeneration, while ordinary fitted-metadata errors keep their refit contract.
Uncanceled static ratio terms with subnormal stored weights use the original
basis, source value and declared multiplier ratio for draws and fixed targets.
Uncertified continuous laws from such scales are explicitly unavailable; do
not infer an exact law from draws. Genuine supplied single `mcmc` matrices keep
their own recorded timing through parameter extraction; plain matrices use
the established default timing.
