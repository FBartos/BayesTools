# Priors and Density Semantics

Use this guide when changing prior constructors, distribution methods, density
provenance, transformations, mixtures, or prior-density and Savage-Dickey
ordinates.

The [maintainer decision record](decision-rationale.md) explains why pure
random-SD rescaling preserves its prior law and why map 17 requires refitting.

## Prior Contract

`prior_g()` owns a set of continuous, single-column fixed terms. In their
declared units the open coefficients have joint precision `G[S,S] / g`,
where `G` is the centred fitted crossproduct divided by the row count.
The conditional law uses the submatrix of the precision. Inverting the
full matrix first and then extracting a submatrix changes the model.
The default inverse-gamma prior on g gives the multivariate Zellner–Siow
law. For `prior_hyper_g(a)`, the conventional Zellner parameter is `n*g`
and the retained fraction `n*g/(1+n*g)` is Beta(1, a/2 - 1).

Keep the group in joint prior draws, including the shared Beta inclusion
rate when declared. A projection of several active ungated coefficients
uses the covariance of the projection (`.bt_g_linear_plan()`). Fixed g
and untruncated inverse-gamma g yield a normal or Student t margin.
The other margins are normal scale mixtures. Gated coefficient densities
are unavailable (`BayesTools_g_unavailable`). Do not combine independent
margins to supply a contrast or an inclusion event of a shared group.
Space the automatic analytic hyper-g curve uniformly in `log1p(n*g)`
to resolve its peak at zero. Keep the requested point count and leave
explicit ranges and grids unchanged.

`prior_regularized()` uses ordinary zero-centered normal and Laplace laws
for single fixed-scale coefficients. A prior on the global scale defines a joint
coefficient law. Use the fitted factor design to resolve shrinkage units as for
random effects. Within a centered unit of dimension d, group lasso has density
proportional to exp(-||b||₂ / tau) and one shared Gamma((d+1)/2, rate=1/2)
variance multiplier. The horseshoe has one standard half-Cauchy local scale per
unit and its optional slab variance is shared by the entire named group. Keep
the scale on the coded coefficients for both centered contrasts. Preserve joint draws in contrasts, mixtures and prior
predictions. For a classical or regularized horseshoe, zero is a continuous
infinite-density ordinate and has zero point mass. A product-space point
component introduces its own inclusion indicator.
For a weighted contrast of two coordinate-wise lasso coefficients in one group, integrate
the conditional Laplace convolution over its single global scale. Keep the
repeated-scale limit continuous. Wider unverified shared-lasso product grids
do not supply display curves; interval hypotheses retain joint prior draws.

Ordinary bound factor mixtures and spikes sample through their exact declared
factor design. Scalar product components draw independent raw coordinates;
joint mnormal/mt/mpoint retain their joint calls and mt's common scale.
One component/inclusion gate per row is shared across all coordinates.
Explicit conflicting K declarations refuse; standalone RNG/defaults and
initialization keep their existing contracts. Ordered containers retain
their separate policy: a mixture of ordered containers needs bound containers
(its sample matrix needs the level count) and mixes only with ordered
containers, so unbound containers and point or none components refuse.
Mixture coercion turns only scalar point and none
components into factor spikes of the mixture's contrast: an explicit point
factor prior keeps its declared contrast, components with different contrasts
refuse, and a point factor without declared dimensions inherits K from its
sibling factor components. Alone on a formula factor term, a plain point at
zero or `prior_none()` takes no part in the coding and becomes the zero factor
spike on the codes its term resolves to (see the contrast agreement in
`jags-formula.md`); a plain point at another value is refused there. The marginal methods (`mcdf()`, `mccdf()`,
`mlpdf()`/`mpdf()`, `mquant()`) and `var()`/`sd()` of a bound orthonormal or
meandif `mnormal`/`mt` factor prior take the scale of each level from the
declared factor design (the prior scale times the norm of the level's design
row, as the bound sampler draws it), so interaction terms are covered. A row
that vanishes identically (the reference level of a treatment factor inside an
interaction, the atom at zero the cell declares) is not a continuous level: the
common norm is taken over the non-zero rows, and levels whose non-zero rows
differ in norm have no common marginal and refuse. Priors without a stored
design keep the single-factor contrast of K + 1 levels.

Mixture weights are odds. Constructors and the analytic probability routes
accept any positive finite weights. Every place that draws a mixture's
component from its weights or emits them for JAGS `dcat()` (`rng()` and the
initial values through `.rng_mixture_components()`, the `dcat()` emissions of
`JAGS_add_priors()` and `selection_backend_spec()`, the factor-mixture and
regularized prior replays) first calls `.check_mixture_prior_weights()`, which
refuses weights whose sum in sequential double addition (as `dcat()` and
`sample()` form it) overflows or is subnormal, or whose `sum()` (which the
factor-mixture replay normalizes by) overflows (class
`BayesTools_mixture_weights_unnormalizable`). The literal emission also checks
the weights JAGS reads back from the literals. A component whose share of an
admitted sum underflows is not refused; it is never drawn. A single component
is never refused. Consumers use the stored weights as they are and never
rescale them.

`R2_model(weights = )` names a column of the formula data holding row
weights: a row of weight `w` counts as `w` observations with residual
variance `sigma^2` each (`sigma^2 / w` is the variance of the row mean, the
likelihood `dnorm(mu, w / sigma^2)` that of the row means), so every row
average of the budget is weighted: the
metric `G_t = sum w (x - xbar_w)(x - xbar_w)' / sum w` (`.bt_R2_metric()`),
the second moments of owned random-effect children and the dilution
geometry. Binding reads the column from the raw formula data
(`.bt_R2_formula_weights()`) and
refuses (`BayesTools_R2_weights_invalid`, also `BayesTools_R2_invalid`) a
missing or non-numeric column, a weight that is zero, negative, missing or
infinite (rows are never dropped), weights whose ratio to the largest
underflows, and budgets of one formula that declare different weights
(compared by value, without names). It divides the weights by their largest
and returns `NULL` for equal weights and for zero rows, so equal weights and
none use the same arithmetic for budget averages on a given design.
For every continuous predictor selected by `formula_scale` in the formula,
the original frequencies determine the mean and sample SD (variance
denominator `sum(weights) - 1`, including equal frequencies). Standardizing
requires finite total weight greater than one. Integer weights reproduce
expanded rows. Rescaling weights can change the SD and the design.
New weighted designs record `R2_frequency_scaling`. Rebuilding a design
saved without that field preserves its unweighted standardization.
A weighted column whose
values are all equal centres to exactly zero, so it is refused as without
weights. The weights are not stored with the bound priors or blocks; an
`R2_model` without the field (every one saved by earlier builds) is
unweighted (`.bt_R2_weights_name()`). `random_variance_allocation()` averages
no rows and cannot share a block with a budget, so it takes no weights.
`JAGS_formula_draws()` refuses to rebuild carried draws from inputs whose
budgets took other constants from the rows and their weights
(`.bt_formula_rebuilt_R2_budget_check()`, jags-formula.md).

A gated or spiked R² budget has one gate law, read through
`.bt_R2_gate_marginals()`, `.bt_R2_core_states()`, `.bt_R2_core_rate_law()`
and `.bt_R2_core_draws()`; consumers do not reconstruct it from `gates$law`.
The sampler receives each inclusion probability as a double, `dbern(p)`, so
binding refuses (`BayesTools_R2_invalid`, `.bt_R2_check_exclusion()`) an
inclusion prior of a gate or of a spike-and-slab total whose exclusion
probability is below 1e-10 (strictly: 1e-10 is admitted; a computed closed
form that underflows to zero counts as below), and, where a spike-and-slab
total truncates gates over all terms sampled through the base law, a truncated
conditional whose closed side falls below 1e-10 (a table-backed diluted
budget keeps the limits below). Small inclusion probabilities have no limit.
With `dilution` > 0 and up to 12 gated terms, binding stores the exact configuration table
(`gates$dilution`, `R/priors-R2-dilution.R`): the base law under the spike,
the tilted slab law q0 D^omega / Z, aggregated only after weighting complete
configurations. It is the only source of the budget's probabilities; an
omitted or zero `dilution` keeps the undiluted analytic routes unchanged.
Binding refuses slab inclusion masses below `eps` (summed per side in log
space) and realized inclusion (times the spike-on probability) below `eps`;
log D is shifted by its largest supported value before the exponent
multiplies it, and a positive row whose weight overflows is refused. Joint
rows carry log probabilities: a row has mass when its log probability is
finite, and conditionals over joint rows are normalized in log space.
Structural gates are those whose positive-mass rows never vary.

Above 12 gates the raw gate law is the tilted law in both states of the
budget indicator (`R/priors-R2-dilution-large.R`). The projected Gram matrix
retains the relative lengths of the blocks after projection on always-open
slab terms. Off-block entries within the geometry's rounding unit are
treated as zero only when their combined perturbation changes the log
tilt by at most `1e-10` under the same spectral error model. Both the
sampler and prior calculations use that same Gram matrix. Its independent
components supply log masses by gate count.
Enumerate each component of up to 12 terms. For larger scalar components
at exponent one, fix the required gates, take the Schur complement and
expand its determinant in elementary symmetric polynomials of the weighted
eigenvalues. This gives exact gate probabilities and fixed-size determinant
samples. Combine component counts before applying shared Beta-rate weights
and any nonempty restriction. Under the spike the realized flags are all
closed but the raw gates still follow their tilted law. Resolve joint AND
conditions in one pattern and OR by the first included label or none.
An unsupported prior query raises `BayesTools_R2_dilution_prior_unavailable`
without affecting the fit or posterior draws. A query needing concentration
states also requires a common raw concentration over the free scalar terms
of each large component. The ordinary state limit still applies.

`prior_R2(gate_action = )` decides what a model without some units of the
budget (closed gates, the selected spike, terms that the formula lacks or
excludes) does with their shares. `"remove"` (the default; stored on the
core as `gate_action`, absent for `"redistribute"`, so a budget without the
field is read as `"redistribute"` through `.bt_R2_gate_action()`) keeps the
full-model prior in every model: every unit has a Gamma coordinate,
`allocation[u] = open[u] eta[u] / sum(eta)` over all units, the coefficients
read `W` of the full-model total `<budget>_variable` through a variance-source
record, `<budget>_full` is `r` (times the spike indicator) and the realized
total `<budget>` is `r S / (1 - r + r S)`. A coefficient of a single gated
unit reads `<budget>_variable` and its open flag, not the realized total, so
a replay from the primitive coordinates (gates, indicator, variable, Gamma
coordinates) is exact. An absent term is a unit that is
never open (`.bt_R2_absent_units()`; a kernel unit carries `d alpha`), so a
budget without gates whose formula lacks a term is a core without gates; a
budget whose terms the formula all lacks or excludes is bound as the empty
configuration (total `0 * <budget>_variable`, every allocation 0), whose
bridge-sampled marginal likelihood is that of the model without the budget.
Under R coding a retained term whose columns differ from its columns in the
full candidate formula (its margins absent) is refused
(`.bt_R2_check_retained_designs()`, `BayesTools_R2_coding_conflict`), and a
candidate design that cannot be built is `BayesTools_R2_invalid`
(`.bt_R2_candidate_design()`). The node `<budget>_full` is reserved only where
a core emits it (`.bt_R2_check_full_node()`); a budget without a core has
`{full}` as a catalog alias of its total (extraction key `R2_full`).
`"redistribute"` is the model of BayesTools 0.5.0 and compiles to the same
text (a computed constant may print with another last digit); a budget whose
units are all present and ungated compiles to the same text under either
action. Under `"remove"` the linked and conditioning
conventions and `fixed_total` are refused at construction when gates or a
spike can close a unit and at binding when a term is absent
(`BayesTools_R2_gate_action_conflict`). The marginal law of the coefficient of a
closable term over its gate mixes its law given an open gate (the slab; under
`"remove"` the full-model law) with an atom at zero whose mass is the closed
probability that `.bt_R2_core_term_inclusion()` carries beside the open one.
For a bound scalar coefficient or an explicit projection of one term,
`.bt_R2_scalar_law()` identifies continuous components with a supported
marginal. Use the marginal specification directly for regions and ordinates.
Only plotting grids use interpolated heights. A closable term must first
separate its zero atom from the slab.
The evaluation records outer quadrature work and a piecewise error
estimate. A coefficient's marginal is not a conditional prior given
other members of the budget. A primitive-only posterior ordinate backend
cannot use it in place of that conditional prior.
Under `"remove"`, the variance ratio `r / (1 - r)` of a closable unit is evaluated as
`r / (1 - r + step(-open))` (`.bt_R2_variance_source_emit()`), so a closed
unit, whose allocation is zero, gets zero coefficients even where the total
rounds to 1; an open unit with `r = 1` is an invalid state. A share is the term's share of the realized
total under either action, with the law of `.bt_R2_core_share_law()` given
the term open (the Gamma coordinates are independent of the gates, and
`"remove"` keeps the inherited concentrations); `{full}` is the Beta total with the spike's
atom; their laws given the inclusion event (`conditional = TRUE`) drop the
atom; the open and closed weights are carried separately, so a tiny slab
keeps its relative tail. The inclusion event of `{full}` and of the realized
total is the budget's, the slab selected and at least one retained unit open
(`.bt_R2_core_event_node()`: the budget indicator, which every non-empty
configuration has whenever the budget can close; NULL for the empty
configuration, `.bt_R2_core_empty()`). The law of the realized total
(`.bt_R2_core_total_components()`) is the mixture over the gate states of the
atom at zero, Beta(a, b) where every unit is open, and otherwise
`r S / (1 - r + r S)` with `S ~ Beta(A_O, A - A_O)` independent of `r`
(`.bt_R2_total_state()`: the signal law `.bt_R2_signal_spec(a, b, A_O, A)` at
`t / (1 - t)`; with `a = A` it is Beta(A_O, b)), states of equal `A_O` merged
by `.bt_R2_exact_key()` within the state limit; gated, absent, shared-rate and
diluted states all enter through `.bt_R2_core_states()`. A budget whose sum of
allocation shapes does not resolve its smallest unit (`A - min == A`) is
refused (`BayesTools_R2_density_unavailable`), as is a state moment whose tail
quadrature (on a bounded variable `u` with `odds(t) = odds(u)^4`, from the
upper tail alone, relative tolerance only) fails. Its components are
`prior.R2_budget` objects with a `total_state`, which the region and ordinate
routes evaluate exactly (`.bt_R2_total_state_region()`,
`.bt_R2_total_state_ordinate()`); only display grids interpolate their log
density (`.bt_R2_total_state_log_pdf_grid()`). The empty configuration is the
point zero (its total has point support, no inclusion row or
`budget_inclusion` quantity, and an inclusion event of probability zero, so
`conditional = TRUE` on `{total}` or `{full}` is
`BayesTools_no_inclusion_event`; its `{full}` keeps the declared law and the
spike's atom). `mix_posteriors()` mixes the total of the empty configuration
as a point at zero, as for a model without the budget. Any other core in a
mixture of the total (a partial ungated budget under `"remove"`, a gated or
spiked budget under either action) is refused with `BayesTools_R2_unavailable`
(`.mix_posteriors_R2_unavailable()`, its message naming the remedies); the
core of a model with neither prior nor posterior probability (prior weight
zero, or masked by conditional averaging) is dropped before that check, as
the model takes no part in the mixture; the total stays declared, so that it
mixes as zero when no active model has the budget. A requested share
(`<name>[share: <term>]`, `<parameter>_<name>_allocation[<term>]`) is a
catalog quantity, not a prior-list parameter, and is refused with
`BayesTools_R2_unavailable` (`.mix_posteriors_R2_share_unavailable()`, which
only refines the error). The name is read in the catalogs of the active fits
where it resolves (else of all fits; a fit whose catalog errors is skipped):
one share in all of them is refused as that share, different shares as an
ambiguous name listing their labels, and another quantity in any of them
keeps the generic missing-parameter error. Where the prior lists hold the
vector `<parameter>_<name>_allocation`, it mixes as the backend allocation
(absent units included under `"remove"`). Mixing the realized total of a
partial or gated `"remove"` core across fits stays refused although it has a
prior law (a follow-up). A budget with an external total
whose terms the formula all lacks or excludes stays unbound, after the split,
dilution and absent-term checks (`.bt_R2_absent_units()`) that apply when it
retains a term.

An R² budget with `random = R2_random()` (`R/priors-R2-random.R`, stage 1:
single models) owns the random-effect SDs of its formula. Before
`.bt_R2_bind_formula()` freezes the units, `.bt_R2_random_tree()` resolves
from the parsed blocks the units (budget terms, then `random_intercept`, then
slopes without a fixed part) and each unit's children, (block, term) pairs;
the random-intercept unit is keyed `(random intercept)`, which no term key
can be, and keeps the public label `random_intercept`;
the block's SD-spec step computes each child's second moment `m` (the sum
over its columns of the mean of `z^2` over the fitted rows of the block's
`model_matrix`, weighted by the budget's row weights) and asserts that the
block's terms match the tree. A term with children reads its fixed share (a
Beta or a point, its own prior-list entry `<budget>_fixed_share_<term>`) in
its coefficient node; a unit with
two or more children has a Dirichlet `<budget>_children_<unit>`. Every
budget-owned SD is an `R2_random_sd` node,
`sqrt(W phi_t (1 - lambda_t) omega_tc / m)`, which reads gamma coordinates
(never stored normalized weights), and the block multiplies it by the
budget's `sigma` through `sd_multiply_by`. `W` is read through one
variance-source record (`.bt_R2_variance_source()`, its JAGS expression and
evaluator), which the coefficient node shares. The prior law of the
marginal R², other than its structural zero, remains unavailable.
`rng()` draws the fixed share with the budget. The split refuses
dilution, kernel laws, the linked and conditioning conventions and
`fixed_total` at construction, and a homogeneous SD over several units, SD priors, sources or
allocations of owned blocks, a slope of a term outside the budget, the
centered parameterization, and the mean-centered parameterization of a block
with a fixed share fixed at one (an SD of exactly zero, which its conditional
syntax divides by) at binding (`BayesTools_R2_random_unavailable`). Before
anything is emitted, and before the formula's generic checks of its term
labels, it refuses with `BayesTools_R2_invalid` a fixed term or random slope
labelled `random_intercept` or `<budget>_marginal` (the unit label and the
marginal R² quantity), a random slope labelled `intercept`, a fixed term
named like a fixed-share or children-weight node of the split, named
allocation concentrations other than the budget's declared terms (the full
candidate model: a term that the formula lacks or excludes is a valid,
unused name, as without a split) and its resolved random units, each once
(checked for every budget with a split, also without any unit or random
effects), a child without second moment, and a constant predictor of an
owned block that `formula_scale` cannot standardize (with the
standardization's message). `JAGS_fit()` registers the names that the split
adds (`.bt_R2_random_generated_names()`: fixed shares, children weights and
their gamma roots, owned SD leaves, and the marginal R², a fit parameter but
no JAGS node) with the model-wide `.bt_check_formula_node_clashes()`, which
refuses their clashes with `prior_list` entries (also the root of an indexed
entry), other formulas, and (the marginal) `add_parameters` with
`BayesTools_R2_invalid` before JAGS runs. The structural-zero marginal R² is
a hypothesis-index row, so hypotheses on it stop with
`BayesTools_hypothesis_fixed`.

The marginal law of a split coefficient adds the fixed share to the
independent Beta factors of its squared magnitude. An owned SD uses
the complementary fixed share and the child weight. Its law is the
absolute value of the corresponding symmetric functional scaled by
the inverse square root of the design second moment. Variance uses the
squared functional, with a different threshold at zero. The same
log-product integral supplies regions and ordinates. When three or more
factors remain after matched Beta factors are absorbed, Jacobi rules
integrate the log-share convolution in `R/priors-R2-random-laws.R`.
The standalone SD or variance display uses these heights at the grid
knots without the rectangle-sum rescaling for convolutions. Omit a
singular value at zero. The declared continuous and point masses remain
separate.
An original-scale SD must be a scalar rescaling of one leaf. Keep the
external-total and dependent-combination refusals. The gate mixture
under remove uses the full-model law and the closed atom.

An indexed block is one child of the unit named by its index (a combined
index uses the interaction label). CAR has its own `car(time)` unit. Its
gate is named `time | block`. For `cs`, `ar1` and `car`, m is 1. For
`hcs` and `har`, the level SDs allocate that child's variance through
an independent Dirichlet with concentration one per level, divided by
the corresponding weighted level frequencies. They share the child gate,
and `R2_random_sd` reads the level Gamma nodes. Each resulting leaf
records the two shapes of its marginal level weight in `level_weight`.
A known group covariance contributes its fitted diagonal by group to the
row second moment of each child in an `id`, `diag` or `us` block.

In a split with gates, a spike or absent fixed terms the core records the
full unit tree and the leaves to which gates apply (`core$split`,
`R/priors-R2-random-gates.R`). The fixed leaf of x has mass `phi_x lambda_x`,
its slope in block g has mass `phi_x (1 - lambda_x) omega_xg`. Each mass
is multiplied by its own open flag. Named `inclusion` entries use the
resolved block name (`1 | g`, `x | g`). A zero inclusion probability in
the list closes the leaf and retains its full-model split and correlation
matrix. A common inclusion prior gates all leaves with positive fractions.
The nonempty slab restriction applies across those leaves. A structural
zero has no gate. The open mass S determines the total under remove and
the common denominator under redistribute. A partially open unit makes
the ordinary Dirichlet law of S invalid. The laws that require it refuse
with `BayesTools_R2_density_unavailable`. The full-model total and fixed
shares retain their own laws.

An R² budget with `total = parameter_source("tau")` (`R/priors-R2-source.R`,
stage 1b), with or without `random`, allocates `B = tau^2`, the square of a
scalar SD parameter of the model, in place of `sigma^2 W`. Its variance-source
record has kind `"parameter"`: the coefficient and `R2_random_sd` nodes emit
`pow(tau, 2)` and read the source node directly. Bound terms carry the record
as `variance_source` and no `multiply_by` (both only for an external total, so
budgets with a Beta total compile to exactly the earlier model), and owned
blocks no `sd_multiply_by`. There is no total entry, and the budget is keyed
by `<parameter>/<budget>` (`.bt_R2_source_budget_key()`; the `total_name` of
its bound terms and entries, its budget record and its prior-draw registry
entry), since `<parameter>_<budget>` is ambiguous across formulas; its nodes
keep the prefix `<parameter>_<budget>`. The budget record of a budget with
several units or a split is the `R2_budget` attribute of its anchor (the
allocation, else its first fixed-share or children entry; fields `anchor`,
`total_name`, `parameter` and `source`), a budget of one unit without a split
is found through its terms, and one random-intercept unit with one child has
neither (its relationships come from `sd_binding$R2` of its block). The
marginal R² is not defined. Construction refuses a row source, an attribute
on the source that the budget would drop (`init_range` with its own
condition), and a non-default `R2_model(sigma = )`
(`BayesTools_R2_source_invalid`), and gates, dilution, kernel laws and the
linked and conditioning conventions (`BayesTools_R2_source_unavailable`).
`JAGS_formula()` refuses a source named like a term or node of its formula.
`JAGS_fit()` and the formulas `JAGS_bridgesampling()` rebuilds
(`.bt_R2_source_bind()`) refuse a source without a prior in the model's
`prior_list`, or also defined by the data, the model syntax (`~`, `<-`, `=`)
or another formula's output, or whose prior is not scalar or admits negative
values (`BayesTools_R2_source_invalid`). A prior with a point mass, read from
the support of the prior and its components (a spike, a Bernoulli prior, a
mixture or spike and slab with a point or discrete component), is unavailable
(`BayesTools_R2_source_unavailable`) except a plain point prior, a constant;
a point at zero with a sampled mean-centered owned block is refused
(`BayesTools_R2_random_unavailable`). They record the source's prior, without
its `init_range` (which stays on the model's prior and sets the initial value),
in every record, so the evaluators read a point source as a constant and
`rng()` of a term draws the source, also from a continuous mixture. The
prior-sample generator draws a source once for its budget and its own column;
it refuses a mixture source, and bridge sampling refuses any mixture prior.
Prior laws of the coefficients (also `mean()`) and owned SDs are unavailable
(`BayesTools_R2_density_unavailable`); shares, fixed shares and weights keep
theirs. The coefficient evaluator reads the point priors among a term's budget
priors (a point fixed share or source) as constants.

`prior()` creates the core `prior` S3 family. Distribution aliases and routing
live in `R/priors.R`; constructors and parameter normalization live in
`R/priors-constructors.R`; joint and marginal methods live in
`R/priors-methods-joint.R` and `R/priors-methods-marginal.R`. Specialized
distribution implementations live in `R/distributions-*.R`.

When adding or changing a distribution, keep these paths synchronized:

1. accepted names and aliases in `prior()`;
2. constructor validation, canonical parameters, support, and truncation;
3. applicable `rng`, `quant`, `cdf`/`ccdf`, `pdf`/`lpdf`, and marginal methods;
4. JAGS prior syntax, initialization, monitoring, and bridge-sampling density
   where the distribution is supported for fitting;
5. printing and plotting where applicable;
6. focused unit and visual tests using the existing prior helpers.

Do not claim a joint or marginal method for a prior family unless its
measure and return shape are defined. Point masses, continuous densities,
mixtures, vectors, and factor priors are not interchangeable merely because a
numeric representation can be produced.

Truncation is part of the distribution definition. Preserve exact support and
one-sided boundary behavior; do not replace valid endpoints with nearby values.
`prior()` refuses a continuous scalar prior with numeric parameters whose
truncation keeps less than `.prior_truncation_min_mass` (1e-8) of the
untruncated mass, or no positive finite mass, with
`BayesTools_prior_truncation_mass` (parent `BayesTools_prior_input`), since
JAGS samples such a truncation by inverting a rounded probability. The
correlation range restriction of a structured random-effect block applies the
same check to the restricted prior. Stored prior objects are not re-validated,
so internal code rebuilds them with the family constructor, not `prior()`; the
evaluator guards against an unresolved truncation mass stay for such objects.
Moment, inverse-moment and inverse-gamma scalar density, CDF and quantile
adapters preserve evaluation NA and NaN distinctly, including marginal methods.
Generic truncated scalar CDF/CCDF paths preserve both missing values as well;
this does not certify the unchanged truncated Normal quantile path.
Closed-form truncated Normal moments are returned only within a rounding-error
gate: `var()` refuses above a relative error of 1e-6, and `mean()` of a finite
interval above an absolute error of 1e-6 times the interval width (an interval
with an infinite bound has no cancellation and is not gated); both refuse
rather than return a value that can leave the support.

Constructors report invalid input with a package message, never a base R error.
The truncation of a point prior, including an expression point, must be numeric,
defined and ordered (an expression location is unknown in R and is not compared
with it); the `scale` of a gamma or exponential prior and the bounds of a
uniform prior must be numeric (only `rate` accepts an expression); the
dimension `K` of a vector prior is exactly a whole number and is `NA` only for
the priors created by `prior_factor()`.

Gamma coordinates in inverse-gamma and nonlocal kernels retain original-input
logs when intermediate ratios, squares, or roots lose precision. The bounded
small-shape Gamma series and certified leading log-root branch supplement the
existing JRmath backend; unsupported precision remains explicitly unavailable.
The FAR certificate is limited to the inspected static MinGW-w64 11.x x86-64
log route, documented Intel/AMD instruction bounds and live RN/PC53-or64/SSE
gradual-underflow checks, including preverified extended ln2 limits. Its
original-input outward coordinate error must be below 1/4, h above the outward
log(16*DBL_MAX) literal, shape positive and a*h finite. Original subtraction
overflow has no exp/logaddexp certificate here. Each interval endpoint retains
its own certificate. Missing certificates, shape underflow and incompatible
profiles remain unavailable; constructor domains and ordinary routes stay fixed.
FAR Gamma tails return log_lower 0, log_upper -Inf, lower 1 and upper 0;
prefix returns -Inf directly. Two-FAR nonempty continuous intervals have positive
mathematical mass but unavailable normalization, never declared zero mass.
The certified inverse-moment small-root branch reconstructs its final log
magnitude from the original lower Gamma log probability, df and order, avoiding
overflow of the intermediate Gamma log root. This preserves the public integer
order cap and the native declared parameter domain. Intermediate overflow alone
does not establish a final range result.
Continuous truncation normalizes from log interval mass; nonlocal intervals
split into their declared signed radial pieces and bounded inversion consumes
one uniform without fallback. Cache/check normalizers at evaluator construction
before bridge/quadrature work. Direct numerical range warnings and unavailable
warnings/errors inherit `BayesTools_numerical_condition`; actual RNG failures
also inherit `BayesTools_prior_rng_unavailable`. Finite-required consumers/JAGS
refuse raw range failures, without redraw, clipping, or model repair. Preserve
existing Normal-only rounding adjustments.
An exact nonlocal conditional sign-boundary uniform retains its inverse-CDF
location in bounded R sampling, even though the density is zero at that isolated
support point. This differs from uncertified magnitude/location rounding, which
remains unavailable. JAGS sampling states and deterministic initialization
additionally require a finite usable normalized log density and refuse that location;
general finite-required R collectors do not impose this state requirement.
Truncated nonlocal natural density-integral leaves construct one cached
log-density evaluator in natural-integral mode.
Only native-family interior range warnings whose recorded results are -Inf
can supply certified natural tail zero after finite normalization, kernel and
Jacobian checks; unknown range causes, NaN/+Inf and unavailable arithmetic
remain strict. The default finite-required mode promotes interior range and
unavailable warnings to classed errors with original fields and parent payload.
Public direct/truncated density methods retain both independent vector warning
subsets and original indices, excluding structural support/truncation zeros.
Primitive FAR density ordinates remain regular but inexact. The mean and
variance of a truncated non-normal prior integrate its truncated quantile
function q over u in (0, 1), mean = int q(u) du (anchored at the median, which
keeps the integrator's rounding floor at the spread of q) and
var = int (q(u) - mean)^2 du, so they are scale-free, need no subtraction of raw
moments and give a non-negative variance. They are refused with
`BayesTools_numerical_unavailable` when the quantile function is unavailable at
a node or the integrator's error estimate exceeds 1e-6 of the interquartile
range (mean) or of the variance (as for the truncated normal). Untruncated
families keep their closed forms and truncated normals their closed-form route.
Ordinary Gamma priors retain constructor acceptance for every existing shape.
For a numeric subnormal shape, normalization of a truncation that cuts positive
support is unavailable: base R's finite log tails can be wrong in this backend
precision regime. Refuse with the existing numerical-unavailability error
before normalized density, probability, quantile or sampling work. Whole
positive-support mass remains exactly one, with log mass zero. This limit does
not repair or certify raw untruncated base R Gamma extremes.

Simplex canonicalization requires finite nonnegative entries, a finite total
and finite floating-roundoff bound before sum-to-one comparison or normalization.
Preserve the existing near-one allowance and diagnostic labels; never normalize
an overflowing total to a zero vector. Dirichlet density coordinates and fixed
ordered allocations share this validation.

Numeric Dirichlet concentrations are finite and at least `0.01` in ordinary
priors, cumulative weight functions and ordered allocations; random SD
allocations reuse the ordinary constructor. Keep existing type, finite and
dimension validation order and defaults. Ordinary expression containers retain
their JAGS-only support, including literal elements that are not statically
evaluated or validated; R random generation refuses expressions. Cumulative
and ordered declarations remain numeric only. The minimum defines supported
inputs, not a numerical guarantee, and there is no upper concentration cap.
The two existing Dirichlet samplers retain values and RNG streams and refuse
non-finite/out-of-range entries or zero-total rows with
`BayesTools_dirichlet_rng_unavailable`, parent `BayesTools_prior_rng_unavailable`,
`error` and `condition`, with `call = NULL`; the prior sample-matrix wrapper
preserves this sampling family and its message. Individual rounded zero/one
entries are retained, not repaired or interpreted as new prior atoms. No retry,
clamping or sampler replacement is allowed. Two-bin cumulative JAGS
initialization whose drawn Gamma pair underflows or rounds the ratio to 0 or 1
starts at the median of the `Beta(alpha[2], alpha[1])` weight with the
median-fallback warning, as the initialization of more than two bins starts at
the medians; only a median that is not representable strictly inside `(0, 1)`
keeps the explicit refusal. No requested setting changes, and fitting success
is not promised universally.

LKJ prior sampling validates each unchanged Beta RNG call before storing its
primitive draws or deterministic replay. Nonfinite or endpoint draws outside
`(0, 1)` stop with `BayesTools_lkj_rng_unavailable`, parent
`BayesTools_prior_rng_unavailable`, with block/primitive/K/eta and original failed
row indices/count. Accepted values, call order and RNG stream are unchanged.
No retry, clamping, endpoint replacement or concentration change is allowed;
valid concentrations do not guarantee numerical representability. Scalar
correlation transforms keep their clear compiler refusal at saturated bounds.
The JAGS module distribution `dbt_lkj_cpc` refuses the same unrepresentable
draw during its own random generation (an initial value of the primitive whose
Beta quantile rounds onto `0` or `1`) with a JAGS error that names the cause and
suggests initial values or a larger `eta`; it never clamps or redraws.

An assembled fixed weight function requires reference-bin weight exactly
numeric `1`, including named and integer values. Nearby values are refused;
nonreference zero and above-one weights stay valid. An unbound `wf_fixed()`
descriptor validates finite/nonnegative weights before reference identity is
checked during assembly. Do not normalize weights or use a tolerance or names
as part of that exact value identity.

The direct ordered Dirichlet-product density uses stable log-share arithmetic
for a literal, untruncated Normal total with mean exactly zero and finite positive
SD. Its original quadrature budget, tolerances and zero-boundary identities
remain in force. Every other total takes the same quadrature at each display
value and accepts it when it converges within its tolerances and exceeds the
absolute tolerance, because the integral of a total concentrated away from zero
can miss the band where the integrand is positive and give zero with an accepted
error estimate. The display values it does not accept take the structural route
of the level (the total times a Beta share), built without a numerical grid as
the mixed-measure display builds it. A quadrature that does not converge is not
repeated for the rest of the level, since each failure spends the whole
subdivision budget. Small second Beta shapes can still lose rounded-share tails
of the quadrature. The guarded repair does not certify tiny or nonrepresentable
ranges. A display value that neither the quadrature nor the route resolves (an
NA height inside the support) is left out of its level and reported by one
`BayesTools_prior_curve_unavailable` warning of `density()` (fields
`unresolved_values` and `levels`); the limit at a support end without structural
classification goes to `structural_values` and does not warn. The mixed-measure
display reports its unresolved values the same way.

`selection_model()` captures fixed source choices and a deferred publication
column reference. Keep `group = NULL` immediately after `weight_rule`; consumers
resolve publication groups only for `"best"` branches. Product selection is
invariant to publication partitions and must not require or bind a group
column. `group` is a deferred column reference rather than a modelling
instruction, and callers parameterize `weight_rule` while forwarding one
`group` for both rules, so a group supplied alongside the product rule is inert
rather than contradictory: keep the combination constructible and let
`print()` of the specification report the group as unused. `print()` of a
weightfunction prior appends the specification only when it differs from the
default `selection_model()`, so that a default prior prints as in 0.3.0. Integration dependencies come from the integrated
sampling and random-effect covariances, independently of publication groups.
Preserve typed reference capture, branch metadata, and source-conditioning
choices.

Generated JAGS syntax and generated initial values are two renderings of one
node layout, so derive both from `.weightfunction_component_node_names()`
rather than rebuilding names on either side. Initial values belong on the
stochastic node; `omega_target` (`omega`, `omega_component_<id>`) is
deterministic and expanded onto the global cut grid, and initializing it either
does nothing or aborts JAGS with a dimension mismatch. Any check that mocks the
model, the sampler, or the backend cannot establish that the two sides still
agree - keep at least one test that compiles the real model.

Numeric constants of emitted prior syntax are round-trip literals
(`.JAGS_prior_number()`: the `as.character()` text where it parses back to the
same double, otherwise the shortest of 16 and 17 significant digits), checked
with the C library's `strtod()` that JAGS uses (`.JAGS_read_number()`), not
`as.numeric()`, which can differ in the last bit on Apple silicon, so that
the written text of a constant reads back as the declared double. The ordered and
regularized paths (`.prior_ordered_format_number()`, also recorded as the
ordered metadata's `numeric_literals`) and the random-effect emitters (CAR
distances and gaps, mean-centering weights, allocation bounds, LKJ shapes;
`.bt_JAGS_numeric_literal()`) write 17 significant digits where that text
reads back as the same double, and otherwise the text of
`.JAGS_prior_number()` (`.JAGS_checked_number_text()`): `format()` with 17
digits is one unit in the last place off for about one value in 10,000
above 1e40.

The text reading back is what BayesTools controls; JAGS may still change the
value of a constant when it compiles the model. It folds constant
expressions, including a literal with a minus sign (the negation of a
positive literal), and merges two such folded constants of one model that
differ by less than about 16 machine epsilons in absolute value into one
value: `-1` and `-1.000000000000001` are sampled as one value, and so are
`-1e-15` and `-2e-15`. Plain positive literals are not merged. The absolute
change is below 3.6e-15. BayesTools neither refuses nor rewrites such
constants.

The numeric constants of every R expression written
into JAGS code (expression-valued prior parameters, formula `expression()`
terms) and the numeric arguments of sampler markers go through the same
formatter (`.bt_jags_expression_text()`): an integer literal such as `2L` is a
JAGS number, a negative constant is written negated, and `OutDec` has no
effect. A formula design written by this version records that rendering
(`expression_rendering = "exact"` when it has `expression()` terms; no schema
change), and a supplied formula matches its terms only by the formatter's
text or a text of the same tokens whose constants JAGS reads as the same
doubles (the notation of `scipen` differs, the value does not;
`.bt_formula_expression_terms_equal()`). A design without the record was saved
before: it stored the `deparse()` text of its terms (15 significant digits) and
was fitted with those constants, so for it a supplied term whose `deparse()`
rendering is the stored term by that comparison also matches in bridge
sampling and `JAGS_formula_draws()`, and
the evaluator and the draws then use the stored term
(`.bt_formula_expression_terms_match()`,
`.bt_formula_expression_fitted_terms()`). A non-finite constant (`Inf`,
`NA`, `NaN`, also an element of a vector constant such as the `c(1, Inf)` of
a constructed call) of an expression-valued prior parameter has no JAGS text (JAGS
would read the word as a node, which data can define) and stops before the
prior is written with `BayesTools_expression_nonfinite_constant` (parent
`BayesTools_expression_invalid`, `.bt_check_expression_constants()`), as
the formula-expression validator refuses it; a symbol of that name stays a
node. JAGS cannot bound `dunif`: a truncated uniform prior is
emitted as the uniform on the intersection of its range and truncation, without
`T()`. `phack_backend_constants()` refuses cut points whose null moments double
precision cannot resolve (an a priori relative rounding error above 1e-4).

Initial values are draws of the priors; their defaults do not change.
`attr(prior, "init_range") <- c(lower, upper)` declares the region the initial
value of a continuous prior is drawn from, on the scale of its own node
(`multiply_by` does not enter). Eligibility is by the compiled node: the prior
must be initialized as one scalar node through `.JAGS_init.simple()` (an entry
of a prior list, a continuous formula coefficient, also with a fixed-scale ridge
or lasso prior, a random-effect SD that is one node), be a continuous factor
prior (treatment, independent, orthonormal or mean-difference contrast), be
the slab, inclusion prior or component of a spike-and-slab or mixture prior,
or be the Beta `total` of `prior_R2()` (see the end of this section). A
regularized prior that supplies a group or a factor term and the components of
a correlation mixture refuse it, as do point, ordered and R-squared factor
priors. On a factor prior the range applies to every coordinate of the term's
node (`.JAGS_init_range_factor()`): the level coefficients of treatment and
independent contrasts, the `K - 1` coordinates of orthonormal and
mean-difference contrasts. The checks below run on the law of one coordinate
(`.JAGS_init_range_coordinate_prior()`: the level prior, or the marginal normal
or t). Independent coordinates (treatment, independent, the spherical
multivariate normal) take the scalar rule one after another. Multivariate t and
Cauchy coordinates are drawn in order from their conditional laws given the
earlier ones, `t(df + j - 1)` with scale
`scale * sqrt((df + sum of earlier squares / scale^2) / (df + j - 1))`
(checked against prior draws), each restricted to the range and checked as a
scalar prior (component `conditional law of coordinate j`): a point of the box
with positive prior density, not a draw of the joint prior restricted to it.
The first coordinate is drawn from the marginal law itself (for a tiny `df`,
`df + 1 - 1` rounds to zero), later ones use `df + (j - 1L)`, and equal bounds
fix every coordinate without a conditional law.
Its scale-mixture node `prior_par_s_<name>` starts at 1 and
`prior_par_z_<name>` at the coordinates, which JAGS's `z / sqrt(s)` (the
prior is centred at zero) recovers exactly; it draws one uniform per
coordinate, like the others. The factor-indexed SDs of `hcs` and `har` blocks
are such an independent factor prior, built from the block's SD prior. For a
mixed model a consumer can declare the starts of the intercept, the
coefficients (also of factor terms) and the random-effect SDs. The priors an
R-squared budget owns other than its total, ordered priors and regularized
priors other than a fixed-scale ridge or lasso on a single continuous
coefficient stay unavailable.
The range applies to the values handed to JAGS: JAGS' own initialization of a
multivariate normal node can move a coordinate by a rounding error.
`.JAGS_init_range_draw()` (`R/JAGS-prior-inits-range.R`) intersects the range
with the truncation and maps one uniform through the quantile function between
the prior probabilities of the two bounds, in log space from the better tail as
truncated priors do; equal bounds fix the start and draw no random number. The
start is inside the range and follows the restricted prior to the resolution of
the prior's quantile function, without a second inversion in the parameter's
units: a finite quantile that rounds outside the range is set to the nearer
bound, and in a range narrower than that resolution chains can share a start.
Before any random number is drawn, the restricted quantiles at the probabilities
0.005, 0.5 and 0.995 of the range must be finite, inside it, and have a finite
log density of the prior, or the range is refused (`probability`) whatever the
seed; a checked quantile at the location of a moment or inverse-moment prior
(the median of a symmetric range) needs only to be finite and inside the range.
At the draw, a NaN from the inversion is set to the lower bound below 0.005
and to the upper bound above 0.995; any other non-finite result, and a start
without a finite log density (also one at that location), is refused
(`probability`). The check before drawing covers the bulk of the range, not its
extreme tails: a start there that rounds onto a pole or overflows is refused
when it is drawn, and another seed or a narrower range avoids it. Declarations
are checked when initial
values are drawn (`.JAGS_check_inits_input()`), and where an input would lose
the attribute first, before that: a `parameter_source()` total of
`prior_R2()` and the `fixed_share` of `R2_random()`; in
`JAGS_formula()` a regularized group or factor-term prior, an unused
`__default_factor` or `__default_continuous`, and the objects of the formula
priors that are not priors (R-squared budgets, random-effect blocks,
covariances, allocations, LKJ priors); and a known `group_covariance` in
`random_effects_formula()`. Every refusal is `BayesTools_init_range_invalid`
(parent `BayesTools_prior_input`; fields `parameter`, `component`, `reason` =
`malformed`, `support`, `probability` or `scope`, and `init_range`). Nothing
else reads the attribute: emitted syntax and data, densities, `rng()`, printing,
bridge sampling and `JAGS_extend()` are those of the prior without it, and
without it the initial values and the random numbers they consume are the
default draw's. Comparisons of priors that must not see it remove it
recursively with `.bt_without_init_range()`, from factor priors as from the
others: the `prior_list` check of
`JAGS_check_convergence()`, the formula prior metadata of bridge sampling, and
the merging of equal prior pairs in the conditional PET-PEESE plot. Any other
difference in the declaration remains a difference.

The Beta `total` of `prior_R2()` (the slab of a spike-and-slab total) may
carry the attribute, which restricts the start of the budget's total `r` in
the model. `prior_R2()` checks it on the declared prior
(`.bt_R2_total_init_range()`, parameter `total`, component `slab`) and records
it in the budget as `total_init_range`, only when given; the spike-and-slab
prior itself, its spike and its inclusion prior refuse it (`scope`), since the
budget starts with the slab selected and its inclusion probability as without
it. Binding sets it on the prior-list entry whose node is `r`, after the bound
terms copied that entry, so that the terms (their `budget` and `core`) never
carry it: the Beta total entry of a budget without a core (its node is the
total, also under a convention that derives its shapes and with a random-effect
split), or the core of a gated, spiked or incomplete budget under `"remove"`,
whose node `<total>_variable` `.bt_R2_core_inits()` draws from the Beta law of
`r` with every gate open (`core$shapes`, as without the attribute), restricted
to the range, also when a diluted budget starts with a gate closed. The law
used at initialization is `.bt_R2_core_variable_prior()`;
`.bt_R2_init_range_kind()` decides scope. A start fixed at one is refused
(`support`, `.bt_R2_refuse_total_start_one()`), in `prior_R2()` and on a bound
total or core, since the model divides by `1 - r`; `c(0, 0)` starts. Under
`"redistribute"`, a budget none of whose terms the formula has is not part of
the model (`.bt_R2_bind_formula()` skips it) and its range is not used, so
that a model space that also fits `~ 1` binds. A core under the linked
convention derives `r` from the allocation and `H`, has no node to start, and
refuses the attribute (`scope`); the refusal comes when initial values are
drawn, as for the other priors of a budget. The allocation, fixed shares, children weights, gates, directions
and a `parameter_source()` total keep their refusals; the source's own prior
in `prior_list` declares the start of the source.

`prior_jeffreys(type)` (`R/priors-improper.R`) is the improper prior
`p(mu) = 1` on the real line (`"location"`) or `p(sigma) = 1 / sigma` on
`(0, Inf)` (`"scale"`), emitted as `dbt_jeffreys_location(k)` /
`dbt_jeffreys_scale(k)` of the BayesTools module, where the ignored argument
`k` is the position of the prior in the prior list; the module's refusals of
the node report it, and `.bt_improper_backend_stop()` names the parameter by
it whatever alias JAGS reports for the node. Its class is
`c("prior", "prior.improper")`, not `prior.simple`: every consumer that
switches on `prior.simple` or on a family name skips it, so a path that is
not enabled for it fails rather than computes. Enabled: `print()` and
`format()` (label `Jeffreys(location)` / `Jeffreys(scale)`, kept in
`.bt_improper_label`), `range()` (the support, its `truncation`), `pdf()`
(the unnormalized kernel, `1` and `1 / x`, `0` outside the support) and
`lpdf()` (its log, `0` and `-log(x)`, `-Inf` outside), syntax,
monitors, initial values, the module requirement, bridge evaluators (the
kernel; `JAGS_marglik_priors*()` too), posterior support, and the draws of
`as_mixed_posteriors()` and `mix_posteriors()` (a parameter improper in every
model; its prior density marked `measure_unavailable` with cause
`improper_prior`). `mix_posteriors()` resolves the prior family of a
parameter among the models with positive effective prior probability, after
the failure policy (`.mix_posteriors_resolve_improper()`): the models `"drop"`
removed and the models with prior weight zero do not count; under `"zero"` a
failed model keeps its prior probability, and a parameter improper in some
counted models and not in others has no mixed prior
(`BayesTools_improper_prior_mismatch`). The comparison of marginal
likelihoods (`.model_averaging_marglik_values()`) leaves out failed
computations and models with prior weight zero.
Refused with `BayesTools_prior_improper` (fields `prior`, `operation`):
`rng()`, `cdf()`, `ccdf()`, `quant()`, the moments, `plot()`, `lines()`,
`density()`, the marginal methods, `range()` with `quantiles`,
`prior_density_ordinate()` (`prior_ordinate_status()` reports that condition
as the reason and suggests no region), the identity display of
`plot_transformed_prior()`, and the prior draws of `transform_prior_samples()`
(the typed condition is rethrown).
A prior law that reads an improper prior, as a source with a nonzero weight or
as the `multiply_by` multiplier of one, stops with
`BayesTools_formula_measure_unavailable` (reason `improper_prior`, field
`improper_priors`): `.prior_linear_improper_sources()` in
`.prior_linear_combination_density()`, and the formula contribution measures
(which apply the multiplier only to contributions). Draws whose prior density
is unavailable for this cause declare the parameters with improper priors in
the `sources` list column of `measure_unavailable` (set where the measure is
marked: `.bt_improper_mark_prior_density()`, the contribution measures, the
mixed-posterior refusal, and propagated by `.bt_formula_measure_linear()`);
the measure refusal returns them as its `sources` field, which the hypothesis
refusal reads (`.bt_hypothesis_improper_parameters()`). The reason text only
displays them. A formula row with a
nonzero weight on the flat location prior, which no other weighted prior
reads, is atom-free with the support of the real line
(`.bt_formula_improper_continuous_rows()`): the original-scale intercept of a
standardized formula plots, and a prior overlay warns
(`BayesTools_prior_curve_unavailable`; `plot_ensemble_models()` omits the prior
summaries with the same class). Admitted places: a plain scalar of
`prior_list` and a formula intercept of the location type; every other place
is refused before JAGS with `BayesTools_prior_improper_unsupported` (fields
`parameter`, `reason`): a component or the inclusion of a spike-and-slab or
mixture, a container that draws or normalizes it (the distribution or
parameters of `prior()`, `prior_factor()`, `prior_PET()` and `prior_PEESE()`,
variance-allocation weights and inclusion, R-squared, ordered, regularized and
selection priors), its own `multiply_by`, random-effect SDs and correlations
(reason: a random-effect SD or correlation needs a proper prior), other
formula terms, and a formula without rows. A parameter as or below the SD
source of a random effect is refused by `JAGS_fit()` with the same class
(`.bt_check_improper_random_sd_sources()`), after the formula priors are
combined with the prior list and the prior relations are added, before the
sampler markers: every declared source (`random_sd_source()` of any shape,
allocation roots, SD components) with an improper prior in the combined list,
or a deterministic node whose deterministic ancestors, followed by base name
through `<-` relations only, include one. A stochastic relation ends the walk
(a proper conditional prior with an improper hyperparameter is not decided
there). The message is "The improper prior of '<parameter>' is not supported
as (below) the SD source '<source>' of a random effect; use a proper prior, or
express the SD in units of the residual SD with a proper SD prior whose
'multiply_by' attribute names it" (the record `sd_multiply_by`). Neither
refusal claims that the posterior is improper. Whether data depend on an improper node is decided by the
compiled JAGS graph, never by the model text: a node without any observed
descendant is forward-sampled by JAGS, which the module distributions refuse
(after compilation, `.bt_rjags_improper_sample_catch()` classes that refusal;
during compilation it concerns a missing initial value), and the sampler
factory `BayesTools::ImproperCheck` (`src/samplers/BTImproperCheck.cc`, moved
to the front of JAGS's factories before such a model compiles) refuses a node
whose observed descendants, reached through deterministic and unobserved
stochastic nodes, are all sampler markers (`dbt_gate`, `dbt_block`, the
orbit marker `dbt_r2_orbit` of `sampler_policy = "default"`, or a point mass
with a fixed support, as package markers are). `JAGS_fit()` stops
both as `BayesTools_prior_improper_unsupported` with the reason that no data
depend on the parameter, so its posterior is improper. The
attribute `init_range` is required and has its own branch
(`.JAGS_init_range_improper_bounds()`): finite bounds in the support,
`lower > 0` for the scale type, one uniform drawn (log-uniform for the scale
type), no mass, normalizer or quantile. All four improper-prior conditions
inherit from `BayesTools_improper_prior`. Posterior propriety is the caller's
responsibility (documented on `?prior_jeffreys`).

## Structural Prior-Density Ordinates

A posterior-only atom probability owner certifies that posterior measure's
masses and scientific presence, not a prior law, context or recipe. Generic
posterior-only draws may map their valid atoms without inventing a prior.
Prior-side paired model/formula/ordered/context/recipe promises remain strict;
an atom source label never supplies missing prior semantics.

`prior_density_ordinate()` classifies the mathematical behavior of a prior at
one exact finite value. Its stable schema and behavior values are public. Keep
`R/prior-density-ordinate.R`, its roxygen documentation, and
`tests/testthat/test-prior-density-ordinate.R` synchronized.

Classification must come from the prior definition and deterministic
provenance. Never infer `regular`, `zero`, `infinite`, `point_mass`, or
`undefined` from:

- prior or posterior samples;
- KDE output;
- a finite grid, interpolation, or FFT clipping;
- probing `value +/- epsilon`;
- binary64 underflow or overflow alone.

A structurally regular ordinate remains regular if its representable density
underflows. A regular ordinate whose value is unavailable (a quadrature
rejected by its diagnostics, or a boundary limit without a structural value)
has `exact = FALSE`, `log_density = NA` and the failure as `reason`:
`exact = TRUE` always comes with an available regular log density, and
consumers (RoBMA's point-test eligibility) read `exact`. Exact point mass
takes precedence at the requested value; the
continuous behavior remains diagnostic provenance: every `point_mass` result
(and only such a result) carries `provenance$continuous_behavior`, the
behavior (`regular`, `zero`, `infinite`, `undefined` or `unknown`) of the
measure without its point masses at that value, with `log_density` the log
density of that continuous part (not renormalized). It is documented in the
roxygen `@return`, and consumers (RoBMA's point-test eligibility) read it, so
keep it on every point-mass path, including stored atoms of linear densities.
Unsupported transformations or convolutions return `unknown` rather than a
guessed structural class. A bare `prior_PET()` or `prior_PEESE()` object is its
underlying (truncated) simple prior: its ordinate is the primitive one, regular
and exact, the same ordinate the density-context route returns.
In an affine formula coefficient, an independent continuous summand with
nonzero weight makes a sum with Bernoulli or fixed scalar coordinates
atom-free, including treatment or independent factor coordinates. The atom
certificate leaves the prior ordinate and support on their existing routes.
For an affine sum of ordinary Bernoulli and numeric point coordinates with
declared finite supports, including mixtures of these components,
`as_mixed_posteriors(transform_scaled = TRUE)` uses the observed joint tuple
frequencies of the single conditioned fit to report transformed Bernoulli
coefficients. Draws from the contributing terms must stay aligned.
Named monotone compositions retain normalized arguments, declared signed
support hulls and established atoms. Two-term convolutions retain their
independent primitive terms, signed weights and offset; zero weights need no
source support. Missing structural-domain information is unknown, not proof
of an invalid domain. Constant affine routes are point measures even without a
source. Finite images that round to exponential or tanh limits cannot certify
exact support or atom provenance; mathematical endpoint limits remain valid.
Point producers, finite builtin support bounds and named atom replay check
representable images before replacement, coalescing or metadata assignment.
They refuse finite exponential/positive-power underflow, tanh saturation and
nonfinite finite-source images with `BayesTools_transformation_image_unavailable`
(parent `BayesTools_transformation`, call NULL; transformation/source_values/images
fields retain matched failing entries). Posterior nonfinite/domain and custom
Jacobian error precedence remains unchanged. Custom maps retain their supplied
semantics; NA atom-state holes are not declarations. Conservative provenance
certification returns unknown rather than asserting a false atom. True zero,
infinite support limits and supported prior constants retain their meaning.
A provenance-free stored measure with declared continuous mass exactly zero
has exact zero continuous density off its atoms. Positive grids and deferred
measures with missing mass stay unknown; do not infer mass from grid shape.
Positive `exp_lin` powers map nonnegative sources, including zero atoms, to
their mathematical images. Atom masses remain separate from continuous density,
whose mixture weights are not renormalized. Point/none/Bernoulli leaves have
zero continuous boundary density. Region indicators preserve strict and
inclusive comparisons at the mapped zero. Negative domains and zero atoms
under negative powers retain explicit refusal.

End tolerance: the ends of a support and the images of truncation bounds
inside it are the doubles the code computes for them, without a certificate
that a computed image is the true one. A value within
`.prior_density_end_tolerance()`, 1e-10 relative, of such an end
(`.prior_density_at_end()`; an end at 0 matches only 0) is read as that end
for ordinates, point hypotheses and Savage-Dickey ratios alike: primitive
truncation bounds, mapped and log-source bounds, convolution ends, the hull
ends and corners of scale products and the end of a point scale times
shares. Its ordinate is the one-sided limit of the density from inside the
support, or the classed refusal where that limit is not established. A
tolerance rather than exact equality, since computed images carry rounding
(the variance 3 T^2 S, T ~ U(1, 2), S ~ U(0, 1), has corners 3 and 12 that
the code computes one unit in the last place beside them); its cost is that
a value closer than 1e-10 relative to an end, on either side, is read as the
end (just outside a primitive bound the density 0 becomes the limit inside;
just inside a singular end the finite density becomes the infinite limit).
The band scales with the size of the end, not with the width of the support
(it is 1e-4 of the width of U(1, 1 + 1e-6)). Every other value takes its
ordinary route. Through a transformation the value is matched against the
mapped ends of the support hull in the units of the requested value, and a
value outside the image of the hull beyond the band is 0 and is not matched
to a source end again after the inverse map
(`.prior_density_ordinate_endpoint_source()`; U(1, 1 + 1e-6) centred and
scaled to [0, 1] has the density 0 at -5e-5, whose inverse is within the
band of the source end 1). The band of an affine image a + b s also
includes the rounding of its computation, 4 eps max(|a|, |b s|)
(`.prior_density_affine_rounding()`): 3 X - 0.3, X ~ U(0.1, 1), maps the
bound 0.1 to 5.6e-17, and 0 is read as that bound. Inside the hull the
inverse is classified in source units with the band there, which a change
of units can widen: Beta(1/2, 1) moved to [1000, 1000.001] and centred and
scaled back has the infinite limit of its end 0 at 5e-5, whose inverse is
within 1e-10 relative of the source bound 1000. The ends of inner pieces (a
gap between the pieces of a mixture) are matched in source units only: U(0,
1) and U(2, 3) shifted by -2 read -1e-11 at the end 0 of the upper piece (a
test of every piece in the output units changed only values within about
1e-11 of an inner end and made transformed ordinates 1.25 to 1.39 times
slower). The batched density of a transformation reads a value at the
image of an end of a piece of its source at that end only when every
continuous component of the source is an allocation law
(`.prior_density_route_allocation_only()`: the gate states and leaves of
`.prior_density_route_side_limits()`, atoms, and mixtures of fitted models
and transformations of such laws; the inverse 3.0000000000000004 of the
variance 9 is read as the end 3 of U(1, 3)). A law with another continuous
component (a model without an allocation in a mixture of fitted models),
and a transformed law without an allocation, evaluates the inverse as it
is, for every component: read at the end, a mixture of declared priors that
meet there would sum the closed ends of both components, and an end read
for the allocated model alone would be given to the other model too (an
equal mixture of U(0, 1) and U(1, 2), or a mixture of them with weights
3/4 and 1/4 beside a gated allocation with slab U(1, 2), drew a multiple of
its density at the junction under 0.1 + 0.3 X).

A point hypothesis that the prior reads at an end is evaluated by the
posterior density at that end: `.posterior_support_null_value()` moves a
null to an exact bound of the posterior support under the same rule
(`.prior_density_at_end()`, with the band of a `lin` image, which
`posterior_transform()` stores as the support's `rounding`), wherever a
null is compared with posterior support bounds (`Savage_Dickey_BF()`, also
per mixture component, the kernel heights of `hypothesis_BF()`, and stored
posterior density heights). 3 X - 0.3 at 0 then has the Bayes factor of X
at 0.1 (it was `Inf`: the transformed support starts at 5.6e-17); a null
beyond the band stays outside the support. A pooled posterior (one
continuous component, or several with one exact support) reads the null at
its support with that support's `rounding`. Limits that stay: the band is
not carried through consecutive maps, so two `posterior_transform()` calls
in a row (3 X - 0.3, then 2 Y) give `BayesTools_zero_ordinate` at a bound
of the first that cancels to 0; and a stored exact posterior ordinate is
looked up at the written null before the null is read at the bound, so an
ordinate stored at the bound does not answer a null written within its
band (a stored density grid or the kernel estimate does).

In the law of an allocated SD or variance (the gate states and leaves of an
allocation route, `.prior_density_route_side_limits()`), a value at an end
of a component's support inside the support takes the one-sided limits,
the weighted sums over the components that reach each side
(`.prior_density_mixture_sides()`, from
`.prior_density_route_support_intervals()`), so a component is clipped only
at an end of its own support. One reached side is an end of the support of
the complete law (also at a gap between components: point multipliers 1/4
and 1 of T ~ U(1, 2) give 2 at 0.5 and 0.5 at 1) and gives its limit; two
reached sides give their common limit, the mean, where they agree within the
1e-4 of exact ordinates (point multipliers 1/2 and 1 with weights 1/3 and
2/3 meet at 1 with 2/3), and otherwise the classed refusal names both limits
(gates of probability 0.5 on T and on T sqrt(S), S ~ U(0, 1), jump at 1 from
0.5 to 1). The batched route density there is the common limit, or the
larger limit at a jump, so stored grids and plotted curves draw a jump at its
upper side. Through a monotone transformation the refusal names the limits
divided by the Jacobian, on swapped sides for a decreasing map, and keeps
its condition (`.prior_density_ordinate_wrap()`; the squared SD of the
gated example jumps from 0.125 to 0.25). Mixtures of declared priors and
model mixtures keep the weighted sum of their components' ordinates, each
the limit inside its own closed
support at its bounds (N(0, 1) and N(0.5, 1) truncated to [0, Inf) at 0 sum
both components), which their per-model posterior ordinates match.

Full-precision rule: no ordinate is exact when its value is computed from a
subnormal required primitive factor argument inside a scale-product quadrature,
even when the original target is a normal positive double, or from a
subnormal (nonzero, absolute value below `.Machine$double.xmin`), underflowed
or non-finite intermediate (`.prior_density_full_precision()`,
`.prior_density_affine_full_precision()` for a distance from an exact anchor
and its standardizations). Such an ordinate has `exact = FALSE`, no log
density, and the reason "... not representable at full precision"; its
behavior is `regular` where the route has established the support and
`unknown` otherwise (a linear density then shows its grid estimate). One
place per route kind applies it:
- primitive densities (`.prior_density_ordinate_primitive()`, which every
  scalar chain reaches): a nonzero subnormal value, except inverse-gamma and
  nonlocal families whose original-input Gamma log coordinates remain available (the
  distribution functions rescale their argument; a gamma(3, 0.7) log density
  was 2.8e-4 off at 1e-320); 0 keeps its structural class; the rescaled
  argument of a normal value whose log the family takes (`value * rate` of
  a gamma with shape other than 1, `value * sdlog` of a lognormal; a
  gamma(2, 1e-20) log density was 1.1e-5 off at 1e-300); a
  t density below `.Machine$double.xmin`, which `extraDistr::dlst()`
  evaluates before its log (a Cauchy log density was 4.1e-4 off at 1e160),
  while a t density that underflows to 0 keeps `-Inf`;
- the scalar affine map and `lin` output transformations: the distance from
  the offset and the inverse value (an underflowed 0 was classified as the
  source bound, a subnormal one rounded); `tanh`: its inverse value;
  `exp_lin`: its inverse value `exp(...)`; the log source: `e^z`, also when
  it overflows (the density is then not evaluated, rather than asserted
  `-Inf`);
- Jacobians (`.prior_density_ordinate_wrap()`): a regular source whose log
  density is `-Inf` (underflowed, e.g. a t density evaluated before its log)
  under a Jacobian factor above 1, which can make the transformed density
  representable;
- quadrature leaves: the scale product (distance from the offset and its
  standardization), the pure scale mixture (the same, standardized by the
  multiplied SD and mean) and the two-term convolution (the distance and its
  standardizations by both weights); their plotted values there are NA; an
  accepted integral value below `.Machine$double.xmin`
  (`.prior_density_quadrature_ordinate()`: the log image of a half-Cauchy
  product was 1.2e-2 off at z = 370), whose plotted value keeps the
  estimate; the log image of a scale product: `e^z`;
- endpoint matching: a value within the end tolerance of an endpoint
  (`.prior_density_at_end()`, below) counts as the endpoint; the spacing of
  subnormal doubles exceeds it, so the smallest subnormal is not the bound 0.
  The scalar affine map and its log source match a bound of
  their mapped support the same way (a bound whose inverse image rounds just
  outside the source support, as `exp(log(upper))` can, has the one-sided limit
  inside the support as its ordinate, not the density 0 outside it); any other
  value is classified by its inverse image.
Safe without the rule: the `exp` output transformation (`log(y)` of a
positive double is finite and 0 or at least 1.1e-16 in absolute value),
closed-form Gaussian sums, the truncated-normal convolution and Gaussian
convolutions with an additive SD (the value enters only Gaussian kernels of
standardized distances, whose relative change under an absolute rounding of
at most the smallest subnormal is negligible), offsets and support bounds
(exact structural points), atoms, mixtures and row mixtures (weighted sums of
the above), and grid ordinates (never exact). Plotted closed-form densities
at subnormal values are not changed (display only).

The density-provenance implementation is shared across
`R/priors-density-context.R`, `R/priors-linear-density.R`,
`R/priors-linear-density-combinations.R`, `R/priors-density.R`, and
`R/prior-density-ordinate.R`. Extend this path instead of building a parallel
density algebra. Provenance must remain deterministic and compact: do not store
draws, large grids, fitted objects, environments, or closures capturing them.

Conditional-normal quadratures are independent 1-D integrals: each distinct
design row, model or conditional mixture component, and mixture leaf receives
the full evaluation budget (`n_grid`) and its own convergence check. Each such
integral is split at the multiplier's (other term's) support bounds, at its
declared-prior quantiles (1e-6, 1e-3, .02, .25, .5, .75, .98, and their
complements), and at the location peak of the conditional normal and +-1, 3,
10 local SDs around it when the multiplied SD is at most half of the
absolute value of its mean (always for Gaussian convolutions; beyond that
guard the window is not a peak and is not used). Next to a finite bound with
infinite density, a breakpoint much closer to the bound than the next one
makes QUADPACK count the mass near
the bound twice: there the extreme quantile is skipped, and up to the quartile
on that side a breakpoint is kept only if its distance to the bound is at
least 1e-3 of the next kept breakpoint's distance. Gaussian-peak breakpoints
at least one local SD from the bound are exempt, so a narrow peak next to the
bound keeps its breakpoints (closer peak points, i.e. rounding residues, are
still dropped). Breakpoints closer than
1e-9 of their magnitude (at least 1) are merged, so no piece is only a few
ulps wide, but the merge width never exceeds half the peak's local SD, so the
peak breakpoints are never merged. In a two-term convolution the images of
the other term's finite support bounds are never thinned or merged away (the
neighbouring breakpoint is dropped instead), so a narrow piece beside a
singular bound keeps its own breakpoint; so are the images of a scale
product's factor bounds, where its integrand jumps, also over the law of two
shares (below), whose images are logarithms, and in the common partition of
its batched display values (each value adds its own images). Merged next to a
share's zero, a lower bound's image cost one-share allocation SDs 2.1% at SD
0.01 (exp(1) scale on [50, Inf), Beta(1, 2) share, k = 2) with exact
ordinates; merged into a quantile image 1.2e-9 away in u (a uniform scale on
[1, 1 + 2^-25] times shares Beta(0.25, 0.3) and Beta(0.75, 0.3), k = 3), it
cost a two-share SD 2.0% at 0.001. The band of a log image u_q =
2 log(d / q) - log(k) is 8 eps (1 + |log d| + |log q| + |log k| + |u_q|) wide
(absolute roundings of the logarithms), and its probability under the law is
bounded in closed form through the log-Beta factors
(`.prior_beta_product_log_interval_bound()`).
Every piece gets the full budget, and the
acceptance criterion applies to the summed value and error: every piece
converged, a positive value, and a reported absolute error of at most 1e-4 of
the value. The criterion is purely relative (Savage-Dickey uses log
ordinates), so a far-tail value is never accepted on an absolute floor; the
first QUADPACK pass stops at an absolute floor of 1e-12 in total, and a total
that misses the relative criterion is refined once against its own value
(every quadrature piece again with its full budget, and an exactly evaluated
Gaussian-convolution piece of value 0 whose bound 2 * Phi(-10) of its mass is
too large for the total by quadrature). A total that still misses it is
rejected (`exact = FALSE`, refused at point hypotheses); plotted curves may
draw its estimate, which never makes an ordinate exact. Such a plotted value
is a display estimate, not an exact density: next to a bounded end of a
scale product (normal(0, 1) on [0, 2] times sqrt(2 S), S ~ Beta(1, 2), at
the SD 2.8284271247459074, a relative 1e-13 from the end) the ordinate is
refused while the plotted value is 5.3e-4 low.
Budgets are never divided among them; the budget only caps how many mixture
leaves are expanded. Known limitations: pure scale mixtures with heavy-tailed
multipliers can stop as non-convergent (mostly with a small multiplied SD); a
piece that QUADPACK flags stops the ordinate even when its value is negligible
against the total (e.g. a far tail piece reported as "probably
divergent"); a quadrature that evaluates to exactly zero is rejected (it
cannot be told apart from a missed peak), which also stops a mixture with
such a component, e.g. a narrow component far from the value; very narrow
Gaussian peaks can stop as non-convergent where QUADPACK reaches the
floating-point resolution: next to a bound with infinite density away from
zero (e.g. an SD of 1e-10 at the upper bound of a beta), or when only a few
hundred ulps wide; and the scale peak of a value far in the
multiplier's heavy tail (beyond its extreme quantiles) is not a breakpoint,
also with a nonzero multiplied mean when the multiplied SD is not small
against it, so its mass can be missed without a convergence failure. Such
ordinates are small at ordinary scales, but the missed fraction does not
depend on the units of the value, and the reported error does not bound it.

Ordered terms in interactions: a coefficient of an ordered term is
`T_s * prod_k G_{k,s}[i_k]`, the total of its slice `s` (the coordinates of the
ordinary factors, which are treatment or independent coded, so a coefficient
touches one slice) times one cumulative allocation per ordered factor. A
combination of coefficients is reduced per slice to a tensor over the
allocation records that stay random, keyed by the record (`id`), never by the
prior-list entry (`.prior_ordered_linear_slices()`, the tensor contraction of
R/JAGS-ordered-projection.R): fixed allocations contract with their weights,
a full simplex disappears, and increment weights are never added across slices
(weights of +1 and -1 on fixed allocations of two slices do not cancel). A
combination of one slice with one remaining allocation whose nonzero weights
are one value has the Beta share below. Every other combination is the
ordered-product leaf (`R/prior-density-ordered-product.R`,
`R/prior-density-ordered-route.R`, route type `ordered_product`, method
`"scale_mixture"`): `X = m + sum_j c_j(B) T_j` with the totals `T_j` of the
slices, `m` the deterministic offset, and `c_j` multilinear in independent Beta
coordinates `B` of the Dirichlet allocations. An allocation whose coefficients
take two values in the combination is one cumulative share; otherwise its
increments that no term distinguishes are aggregated (the Dirichlet
aggregation property) and its stick-breaking coordinates `V_j ~ Beta(alpha_j,
sum_{k > j} alpha_k)` are used, one set per allocation record for every slice
and term that uses it. Given `B` the law is closed form: a single random
total of any simple continuous prior with an exact density and distribution
function is `f_T((x - s) / c) / |c|` (`s` the point totals' shift); several
totals, and normal terms added to the combination, are normal only when all
random totals are untruncated normal priors, with mean `s + sum c_j mu_j` and
variance `sum c_j^2 sigma_j^2` plus the added variance; any other
combination refuses (cause `unsupported_contribution_measure`).
Ordinates and region probabilities integrate this law over `B` with the tensor
Gauss-Jacobi rule of the Beta weights (the weights absorb the endpoint
singularities), doubling the nodes per coordinate until two rules agree at the
relative criterion of the other quadrature leaves (1e-4,
`.prior_linear_density_refinement_tolerance()`); the tensor rule is capped at
`2^21` nodes (at most five coordinates admit a doubling), a Beta exponent below
the strong-singularity limit (0.1) rejects the result with the leaf's
integration diagnostics (`converged = FALSE`), and more coordinates refuse the
route. A single random total with a finite support bound (uniform, truncated
families) has a conditional density with jumps or kinks in `B` where
`(x - s(B)) / c(B)` crosses a bound, which consecutive tensor rules miss alike
(rule doubling accepted a relative error of 5e-3 for `T ~ U(1, 1.01)` times two
uniform shares). Its integrals are therefore split at closed-form breakpoints
(`R/prior-density-ordered-pieces.R`): `c` and `s` are affine in each coordinate,
so `x - s = b c` and `c = 0` are affine equations in a coordinate; the innermost
coordinate is split at their roots, and each outer coordinate at the roots of
the same equations at the corners of the deeper coordinates (where the inner
breakpoints reach an end of `[0, 1]`, the only kinks of the inner integral).
Pieces that reach an end of `[0, 1]` are Gauss-Jacobi rules with the Beta weight
of that end, the other pieces Gauss-Jacobi rules without a weight with the
Beta density as a factor. A piece next to a breakpoint where the density of the
total is ~ dist^(e - 1) with e < 1 (infinite: a Beta or gamma total with a
shape below 1) or a non-integer e below 4 is not of the pure form a Jacobi weight
absorbs (the probability of a region and the outer coordinates have a constant
or analytic part beside the dist^e term); its end is smoothed by the
substitution tau = s^q, q = ceiling(6 / e), with a Gauss-Legendre rule in s (the
exponents are known in closed form: the shapes of the Beta and gamma families at
their natural bounds, 1 otherwise). A total whose density is infinite at a bound
with an unknown exponent, or with e < 0.5 (the nodes resolve only 1e-16 of the
distance, neglecting (1e-16)^e of the mass), and a bounded total with more than
three coordinates are refused. A value is accepted when the last two rules agree
at the criterion, their difference is at least halved from the one before, and
the two rules before agreed at 100 times the criterion (the differences of a
convergent sequence decrease; cancelling errors of a slowly converging sequence
were accepted before, e.g. 3.3e-4 for a Beta(1, 0.9) total times two uniform
shares); other values are rejected. The nodes of a smoothed piece closer to a
singular breakpoint than 8 units of the floating-point resolution of its location
(or whose argument rounds onto any bound of the total, which changes the
density from its value there to 0, or back) are not resolved. What they leave
out is bounded without sampling the integrand, by the larger of the computed
value and an analytic bound of the density at the node: next to a singular
bound the envelope of the family at the exact (logarithmic) distance of the node
from the bound (Beta `C max(1, (1 - d)^(b - 1)) d^(a - 1)` with the mass `C` of
the truncation, gamma `C d^(k - 1)`; zero on the side of the bound outside the
support), next to a regular bound the supremum of the density within 1e-8 of
it (uniform `1 / width`, Beta, gamma, exponential and normal densities as
products of monotone or unimodal factors), times the weight of the node. The
unrounded value of an unresolved node of the last outer coordinate is not
carried (only its rounded value is): the inner integral there is bounded by
`sup(beta_p |c|) / |kappa|` (the substitution to the argument t, whose
derivative is `kappa / c^2` with the constant `kappa = -ds c0 - dc (x - s0)`,
for an innermost share of both shapes at least 1; at most the computed integral
plus the bound of the inner nodes if larger), and the unresolved nodes of an
earlier outer coordinate have no bound. A node without a bound (a bound that
is no singular breakpoint of its piece, a family without an envelope or
supremum, a share with an infinite density, a cancelling `kappa`) makes the
bound infinite. A value whose bound exceeds the criterion is rejected with the
representability limit named in the message, never zeroed silently (a
Beta(0.5, 0.5) total times two uniform shares at a distance of 1e-10 from its
bound lost 1.1e-3 of the density when the unresolved nodes were set to 0, and a
uniform total of width 1e-12 times two uniform shares lost 2.4e-4 when its
bounds were not checked); densities of such Beta totals are accepted down to a
distance of about 1e-6 of the bound, of uniform totals down to a width of about
1e-10. The probabilities of regions
are continuous in the shares and are not affected. Plotted densities accept the
last two rules at 1e-3 (the outer coordinates of three or more are not split).
The range of a combination (display grids) is the product of the total's range
and the range of the reduced coefficients: the coefficient is multilinear in
the allocations, each on its simplex, so it is extreme at a vertex, an entry
of the tensor; no cube of the shares is enumerated. The density at the offset is classified for one total times a product of
shares (`f_T(0) E[1 / |c|]` in closed form, infinite when a share's exponent
is at most 1); other offsets and the support bounds use the quadrature or stay
unclassified. Spike-and-slab and mixture totals are expanded per term before
the leaf is built (a shared indicator is one component of the term, never one
per slice, so the atom has the mass of the indicator); mixture totals of
several slices other than spike-and-slab refuse. Point totals shift the law
by `sum t c(B)`; with no random total the level is a point, a scaled Beta
share when one coordinate remains, and refused otherwise. A plotted grid of
three or more coordinates is coarser (257 values) and its values accept a
relative change of 1e-3 between the last two rules within a budget of 5e7
node evaluations. Ordered terms of one combination that share a random
allocation (the same `id` of a factor) are dependent: the display grid
convolves its groups as independent terms, so such combinations are refused
with `BayesTools_formula_measure_unavailable` (the slices of one term share
their records in the leaf).

Product terms (`multiply_by`) and ordered-prior levels share one route
(R/prior-density-route.R). An ordered level (or allocation subset) is the
ordered total times its allocation share (`.prior_ordered_linear_share()`):
a fixed share scales the total, a Beta share multiplies it. A literal numeric
point total, including a point-slab total or a mixture whose total leaves are
all literal numeric points, uses the existing mixed-measure density
producer for one ordered term, one scalar total and one allocation: exact
scaled-Beta curves, declared atoms and continuous mass. Unforced output does
not sample, store draws or advance the RNG; forced original seeded samples
are attached without replacing the analytic measure. Other discrete or
expression totals retain the existing fallback. The continuous grid's
trapezoid integral is its captured numerical integral, not the exact mass;
nonfinite route ordinates are omitted without renormalizing the curve.
A point multiplier or a deterministic multiplied part folds into an affine term. A
normal multiplied part with a normal or deterministic additive part is the
conditional-normal route; without an additive normal term it is a pure scale
mixture (additive SD 0), split additionally at the multiplier's zero and at
|value - a_m| / b_s (1/10, 1, 10) on both sides of it. At the deterministic
offset a_m its density is phi(b_m / b_s) E[1 / |s|] / b_s: the multiplier's
declared behavior at zero decides it (a vanishing density gives the finite
value, closed-form log inverse moments for the untruncated gamma, inverse-gamma,
lognormal and beta families and a quadrature otherwise; a positive or
infinite density an infinite ordinate). A single non-normal multiplied term
(or a non-normal ordered total) with a deterministic additive part is a
`scale_mixture` quadrature over the multiplier, split also at the images of
the term's quantiles and bounds; its offset is classified from both declared
behaviors at zero (infinite when either is infinite or both are positive;
f_L(0) E[1 / |s|] or f_s(0) E[1 / |L|] when only one vanishes; zero when
both vanish; a jump, where a term bounded at zero with a positive finite
limit meets a two-sided other term whose density vanishes at zero, is not
classified, while a two-sided other term with a positive density at zero
makes both one-sided limits infinite, e.g. the level of a t total with a
Beta(1, b) share). The same leaf with the multiplier map m(s) = sqrt(k s) of
a Beta(a, b) share is the continuous part of allocated random-effect SDs
(below): the integral over the share is split at its quantiles and at the
images s = (d / q)^2 / k of the term's quantiles and bounds q. The jump at a
bound's image is located only to within a band of a few units of its
floating-point resolution (the image and the integrand's argument are
rounded; 16 units of eps |s| for the square-root map), so an ordinate adds a
bound of the integral over the band to its error estimate: the band's
probability under the multiplier times the supremum of |t| f_L(t) over its
arguments t = d / m(s) within the term's support, divided by |w d| (the
integrand is f_s(s) |t| f_L(t) / |w d|), or, next to a singular bound of the
term, the supremum of f_s(s) m(s) / m'(s) over the band times the term's
probability of those arguments. The suprema of the densities are closed
forms for the normal, t (and so Cauchy), laplace, lognormal, gamma, inverse
gamma, Beta, exponential, uniform, moment and inverse-moment families
(`.prior_density_interval_log_supremum()`): the height of a mode inside the
interval, decided in the family's stable coordinate (the value; its
logarithm for the lognormal; its distance from the location for the moment
families) within 4 eps of the coordinates' magnitudes, divided by the
truncation's normalizing mass, and otherwise the larger value at the ends
(the normal and the lognormal are their mode's height less (d / sd)^2 / 2 at
the interval's distance d from the mode, less that rounding, standardized
before it is squared: d^2 and sd^2 under- or overflow separately, and
normal(0, 1e-162) on [2e-162, 3e-162] was bounded by -Inf). Each closed-form
height is raised by 8 eps times the sum of the magnitudes of its terms (and
of the subtracted square), which bounds its cancellation, so the bound is
never below the truth (Gamma(1e14, 1e14) cancels terms of 3e15 to a height
of 15.2, computed as 14.5; lognormal(0, 1e90) leaves a bound too large to
use). The density is
never evaluated at a rounded mode: lognormal(0.1, 1e-18) on [1.1, 1.11] was
bounded by e^-2367 instead of e^40.4, and a narrow piece of its scale product
reported 0 with error 0. A family without such a form, a closed form that is
not finite, or a singular end in the interval, leaves no bound (NA, or an
infinite one), which every caller treats as no bound, and the value that
needs it is refused. The integrand at the band's ends is no bound: both ends can lie
outside a term's support a few units in the last
place wide (uniform on [1, 1 + 2^-51] times sqrt(3 S), S ~ Beta(1.5, 1), at
SD 0.1, where the integrand is 2e15). Values whose integrand's domain is
little wider than the band are refused: next to the end of a support bounded
above (normal(0, 1) on [0, 2] times sqrt(2 S), S ~ Beta(1, 2): exact up to a
relative distance 1e-10 from 2 sqrt(2), refused from 1e-11; at 1e-13 the
value was 5e-4 low with an estimate of 1e-14), or with such a narrow term.

Allocation densities (these scale products and the point-scale leaves below)
follow three rules. A value marked exact is right to its kernel's tolerance,
without clamping or loosened tolerances (R1). What double precision cannot
resolve is refused with a numerical condition that names the cause, not
computed (R2): (a) a value within the margin of a critical value, a singular
or bounded end of the support or the image of a truncation bound of the scale
prior, where the density jumps, kinks or diverges, and a region with an
endpoint there (an ordinate within the end tolerance of such an end or image
is read at it, below); (b) a region whose distinct endpoints coincide after a
transform; (c) a piece too narrow to integrate whose contribution has no
valid bound; (d) a positive region probability below
.Machine$double.xmin / 1e-4, or one computed as zero, where the rounding of
subnormal numbers can exceed the tolerance (a point-scale variance S,
S ~ Beta(2, 1), on (0, 1e-161) was 1.2% low with an error of 0; a region
outside the support stays an exact zero). Outside these margins a value that was exact and right stays so,
at every scale whose mapped values are representable (R3). A critical value
is computed in ordinary double arithmetic, and one helper
(`.prior_density_critical_position()`) places a value clearly below it,
clearly above it, or within its margin, the bound of the rounding of the map
that produced it: 4 eps |top| for the ends t sqrt(k) and t (t k) of a point
scale (SD and variance; two correctly rounded operations put each within
eps (1 + eps / 4) |top| of the exact end; another output map within
(|b_o| + 4) eps |top|), and the band of a bound's image (above). Outside the
end's rounding, an ordinate next to an inexact end is accepted by one rule:
the rounding of its mapped argument (the end's rounding and that of the
map's own operations), carried through the density that is evaluated, stays
within the tolerance. The log density is evaluated at the mapped argument
and at the two ends of its rounding interval, and the ordinate is refused
with a numerical condition naming the end and its rounding where they differ
by more than the relative 1e-4 accepted for an exact value, where one of
them is not finite, or where the interval reaches the end. Beyond the end
tolerance this refuses only laws concentrated at their end (a Beta(1e14, 1)
share, h ~ e^(1e14 u), 1e-9 relative below its end); closer values are read
at the end. A region endpoint is refused
within the 4 eps rounding margin of a point-scale end; beyond it the region
is accepted when its error bound, which includes the rounding of its mapped
endpoints, is within the tolerance of its probability, and refused
otherwise. A tail region whose probability is of the order of the endpoint
rounding (about 1e-11 of the density times the end for a tolerance of 1e-4)
is therefore refused, also where the map happens to be exact. The absolute
error returned with a scale-product region is the integration's error
estimate; the rounding of the mapped arguments is covered by the acceptance
margins (the image bands and the refusals above), not by that field.
An image clearly beyond an end of the multiplier's support is no jump inside
it and is neither protected nor banded; an image within its band of an end
refuses a region with an endpoint whose image it is, and an ordinate that is
not read at a corner (the earlier examples are: the SD sqrt(3) of an
exponential scale on [1, Inf) times sqrt(3 S), whose image of the bound 1 is
one unit in the last place below the share's end, and the SD
10000000000.000002 of U[0.9, 1] times sqrt(1e20 S_1 S_2), whose log image
lies 4.4e-16 above the end 0 of the law of the two shares). The images are checked before the support hull certifies
anything (a zero ordinate, a region probability of 0 or 1), whose end is the
image of a bound in double arithmetic and next to which a value can lie on
either side of the exact end; the two-share map ends at the physical sqrt(k)
(not exp(log(k) / 2), a few units in the last place below it, which put the
hull's end of T ~ U(1, 2) with k = 2^300 below values of the support, whose
ordinates and upper tails were certified zero). A value within the end
tolerance of a corner of the support c + w (q m(e)), with a finite nonzero
truncation bound q of the scale prior and an end e of the multiplier's
support with a finite nonzero m(e), computed in double arithmetic as the
hull's ends are (the SD 1 and 2 of T sqrt(S) with T ~ U(1, 2); sqrt(3) for
exp(1) on [1, Inf) times sqrt(3 S); the variance corners 3 and 12 of
3 T^2 S), is read at the corner and takes the one-sided limit of the density
from inside the support (`.prior_scale_product_corner_ordinate()`). Near a corner
the integrand behaves as (e - s)^(a - 1) (t - q)^(b - 1) with t - q of the
order of e - s, so the limit is established where one of the two densities
is finite there (a or b at least 1): at an end of the hull it is 0, and at a
corner where the curve L m(s) = d enters the support (the image of a lower
bound at the upper end of a share) the density is continuous and the limit
is the quadrature at the corner's distance q m(e) with the image of q fixed
at e (q leaves the protected images and the location error). Where both
densities are infinite or
unclassified, where the scale prior's density is infinite at q of an
entering corner, or at a value that is several corners of different kinds,
the ordinate stays unknown. A piece narrower than 4096 units of the resolution of its ends (a
protected image a few units from its neighbour or from the share's end 1) is
not integrated but bounded like a band (by the multiplier's probability of
it in regions); a total that is zero only because its mass lies in such
pieces is refused for its error estimate. The cutoff is a conservative
policy, not a resolution limit: the quadrature's coordinate check accepts
some narrower pieces (the affine transport of [1, 1 + 2^-42] keeps distinct
interior nodes), and a shared node-resolution criterion could replace it
once refinement next to it is verified. The square-root map is
sqrt(k s) and v^2 / k while these intermediates are normal doubles and
sqrt(k) sqrt(s) and (v / sqrt(k))^2 otherwise (a share scale k near the
smallest normal double: k s rounded to a subnormal made exact ordinates 32%
off), and a mapped value that is itself subnormal is refused. A mixture
(the allocation route) whose regular value is unavailable keeps the reason of
its first such component. The mapped share's
density at zero behaves like v^(2a - 1) (zero for a > 1/2, 2 / (sqrt(k)
B(1/2, b)) at a = 1/2, infinite below), with E[1 / sqrt(k S)] =
B(a - 1/2, b) / (sqrt(k) B(a, b)). The product of two independent shares
of a nested allocation, sqrt(k S_1 S_2) (S_i ~ Beta(a_i, b_i), after the exact
reduction of Beta(a, b) x Beta(a + b, c) to Beta(a, b + c)), is the same leaf
over the law of U = log(S_1 S_2) on (-Inf, 0) with the map
m(u) = sqrt(k e^u) (`R/prior-density-beta-product.R`): the density of U is
the positive convolution of the two log-Beta densities, evaluated by
double-exponential rules on pieces split at its features (both factors'
bulk, the transitions at distance 1 from the ends, the exponential decay
exp(-(a_2 - a_1) y), end layers and the mode) and accepted when the steps h
and 2 h agree within 1e-6 in log (an error estimate, not a bound; the
high-precision reference comparisons found errors of at most 3.8e-9 where it
accepted), otherwise integrated by `stats::integrate()`
at 1e-10, and otherwise a numerical condition; never the closed form
G p^(a_1 - 1) (1 - p)^(b_1 + b_2 - 1) 2F1(a_1 + b_1 - a_2, b_2; b_1 + b_2; 1 - p),
which cancels near integer a_2 - a_1 (tests only). Its ordinates and region
probabilities add that 1e-6 to the relative error estimate before the 1e-4
acceptance. With a_min = min(a_i) of multiplicity m, f_P(p) ~
C p^(a_min - 1) log(1 / p)^(m - 1) at 0 (C = B(|a_2 - a_1|, b_k) / (B_1 B_2),
b_k of the share with the larger a; 1 / (B_1 B_2) for m = 2) and
(1 - p)^(b_1 + b_2 - 1) B(b_1, b_2) / (B_1 B_2) at 1; the mapped multiplier is
zero at 0 for a_min > 1/2, 2 C / sqrt(k) for a_min = 1/2 with m = 1 and
infinite otherwise, with E[(k P)^(-1/2)] = prod B(a_i - 1/2, b_i) /
B(a_i, b_i) / sqrt(k). The power of the density of T m at 0 is recorded:
x^(r - 1) log(1 / x)^(j - 1) with r = min(d, 2 a_min) for a scale prior with
f_T(t) ~ t^(d - 1) and j the multiplicity of r (the poles of the Mellin
transforms add), so the square (the variance) at 0 is zero, finite or
infinite by r / 2 - 1 and j, with the finite value from c_T E[M^(-d)] or
c_M E[T^(-r)] (closed forms for an untruncated gamma, lognormal and inverse
gamma T, the quadrature of t^(-r) f_T(t) for a T bounded away from 0,
`unknown` otherwise). The infinite piece of u reaches factor arguments
t = |d| / m(u) beyond the range of the primitive log densities (a t density
with 3 degrees of freedom is -Inf from about 1e81): nodes beyond the cap T of
the factor carry nothing. T is the largest power of ten, from the first one
at or above both the closed-form start of the decrease of t f(t) and the start
of the factor's support on that side (a lower truncation), up to which its log
density is finite; a bounded side is capped at its bound with nothing
omitted. Every family a scale product admits has such a start or a bounded
support: normal, t, laplace, gamma, lognormal, inverse gamma, exponential,
and moment (max(mu, 0) + sqrt((2 n + 1) tau) for order n) and inverse moment
(mu + (2 n tau^n / nu)^(1 / (2 n)) for mu >= 0, max(2 |mu| / nu,
(2 n tau^n (2 + nu) / nu)^(1 / (2 n))) otherwise), with mu the location on
that side. The omitted part, at most T f_T(T) P(U < u_T) / |d| with u_T =
2 log(|d| / T) - log(k) and the Chernoff bound P(U < u) <= E[P^(-s)] e^(s u),
is added to the error estimate of ordinates and of batched plotted values
alike (the t log density at T is evaluated as a softplus in logarithms; a cap
whose supremum still has no finite logarithm refuses its values). A value
whose omitted part and quadrature error together exceed the criterion is
refused, and a plotted value refused for its omitted part is not drawn. Only
when the log density is not finite at the first power of ten of the scan is
every node evaluated, and a node whose argument or log density lost its range
refuses the value. The two-share route agrees with the one-share route of the
reduced law through the far tail: for a half-Cauchy both return through
1e153.5 and refuse from 1e154; for a half-t(3) both return through 1e76.5, the
two-share route also at 1e77, and both refuse from 1e77.5. A density in the
normal double range can still be refused next to the cap, where the bound of
the omitted part exceeds the criterion. Batched plotted values of this leaf share one
partition of u (the quantiles of U and a grid of at most a quarter of the
interquartile range of log T, at most 512 points), so the density of U is
evaluated once per node for all values; with b_1 + b_2 < 1 they are batched
in the coordinate v = u below -1 and -(-u)^(b_1 + b_2) on [-1, 0], which
removes the singularity of h at u = 0 (the map is sqrt(k) there). Exact
reductions match a + b within four machine epsilons. Products of three or more shares
keep a plotting density (below). The route provenance of a scale product
retains natural/log inverse moments, availability/reason and an operand
floating-resolution diagnostic. This diagnostic is not a rigorous
special-function bound; unresolved mapped-Beta shifts/log-normalizer differences
and offset arithmetic remain regular/inexact with no ordinate value. Natural
moment overflow alone does not imply a structural infinite density.
The route provenance of a scale product
records its support hull and its offset behavior, so named transformations
(the square of an SD) classify it. A value whose distance from the offset,
x - c, or standardized distance (x - c) / w is not representable at full
precision has no scale-product ordinate value and its plotted value is NA
(the full-precision rule above: the integrand's factor argument would be
rounded, a gamma(2, 4) factor was off by 1.4e-4 at 1e-320). The rule is
applied at the leaf, so it holds on every route reaching it (products,
ordered levels, allocated SDs, output transformations and log images). Other products (several products, a
non-normal additive term with a product, several multiplied non-normal
terms) have no structural route; their capped product grid is never used for
heights or probabilities, which are then unavailable.

Multivariate t terms: a vector prior `mt` (and `mcauchy`, its one degree of
freedom case) is X = mu 1 + z / sqrt(w), z ~ N(0, s^2 I) and
w ~ Gamma(nu / 2, nu / 2) (the scale matrix s^2 I, not a covariance, as the
JAGS emitter `.JAGS_prior.vector()` draws it and `mvtnorm` evaluates it with
`sigma = s^2 I`). A linear combination a'X of its coordinates is the
univariate t with location mu sum(a), scale s ||a|| and nu degrees of freedom
(zero weights are dropped, so a' S a > 0; a zero combination is the point 0).
Before routing, each such group is rewritten as that scalar t term under the
prior's name, keeping its `multiply_by` scale
(`.prior_density_route_vector_t_terms()`; the ordinate provenance records
the rewritten groups as `multivariate_t`), so levels and contrasts of
mean-difference and orthonormal `mt` factor priors and any linear target of
them are scalar t terms: exact alone (`scalar_affine`, with the t
distribution function for regions and closed-form plotted densities), and
otherwise routed as below (a Gaussian convolution with normal terms, the
Cauchy sum for one degree of freedom, a two-term convolution with one other
non-normal term, a scale product with a `multiply_by` scale). Mixture and
spike-and-slab priors of `mt` components are expanded first (below). Groups
with non-numeric parameters, a truncation (which vector priors do not
support), a source transformation, or a scale that is not representable keep
the general route.

Sums without a product term: untruncated Cauchy terms (Cauchy or t with one
degree of freedom, no log source) first merge into one Cauchy term with the
summed locations and the summed absolute scales, so Cauchy sums are scalar and
exact. A Gaussian part plus one truncated normal term (a normal with a finite
bound, no log source) is closed form (`truncated_normal_convolution`,
`R/prior-density-truncated-normal.R`): with w T' the weighted truncated term,
N(m_1, s_1) before truncation to [l', u'], and the Gaussian part N(a_m, a_s),
f(x) = phi(x; a_m + m_1, s) [Phi(beta(x)) - Phi(alpha(x))] / [Phi(B) - Phi(A)],
s^2 = s_1^2 + a_s^2, alpha(x), beta(x) the bounds standardized by T' given
the sum (mean m_1 + s_1^2 / s^2 (x - a_m - m_1), SD s_1 a_s / s), A and B by
T' itself; both interval masses are evaluated in log space from lower- or
upper-tail probabilities. Its region probabilities keep the Gaussian-
convolution quadrature (they need the bivariate normal distribution
function). The exp of a log-source term X (weight 1, positive support) plus
a Gaussian part G ~ N(m, s), s > 0 (normal terms and points), e.g. the
unscaled intercept of a log-intercept formula scaling, is the scale product
X W with the lognormal multiplier W = exp(G) ~ lognormal(m, s)
(`.prior_density_route_exp_scale_product()`), with the scale-product
ordinates, region probabilities, plotted values and offset classification at
0 (f_X(0) E[1 / W]); mixture priors of X are expanded first. The log-scale
sum log(X) + G itself (e.g. formula marginal posteriors of log-scale linear
predictors) is the log image of that product (`log_scale_product`):
f_Z(z) = f_Y(e^z) e^z with the product's classification at e^z > 0 (no
offset case) and its quadrature error scaled by e^z (no ordinate value where
e^z is not a normal double, z below about -708.4 or above 709.8), region probabilities
P(Z in (a, b)) = P(Y in (e^a, e^b)), and plotted values through the same
ordinate; its exp is the product itself. Other weights of the log-source
term (X^w W) and a non-Gaussian other term keep the general convolution.
Two simple continuous terms (after merging) that are not both normal
and have no Gaussian part are a two-term `convolution`: the 1-D integral over
the first term (the one with an infinite density at a finite bound when only
one has such a bound, otherwise a term without a 1/x^2 tail when only the other
has one) of its density times the other term's density, split at
the first term's bounds and quantiles and at the images of the other term's
quantiles and finite bounds, with the conditional-normal budget and
acceptance criterion; its region probability integrates the first term's
density times the other term's exact region probability. A term has a 1/x^2 or
heavier tail when it is a `t` with `df <= 1` and an infinite truncation bound
or an inverse gamma with shape <= 1 and an infinite upper bound. Known
limitation: when both terms have such a tail (e.g. a half-Cauchy and an
inverse-gamma(1) term), QUADPACK can flag the infinite end piece of a region
with an infinite bound ("roundoff error", "probably divergent") and the
probability stops, as for a heavy-tailed conditional-normal multiplier below;
the ordinate is exact. Where finite bounds
of both terms meet at the value, the ordinate is classified from their
exponents p (1 for a positive finite density, above 1 for a vanishing one,
the gamma or beta shape for an infinite one): with e = p_A + p_B - 1 an end of
the support is zero for e > 0 and infinite for e < 0, and an inner meeting
point is infinite for e <= 0; the positive finite limit at an end with e = 0
(e.g. two arcsine terms at 0 and 2) is not classified. Combinations that keep
the numerical grid (`unknown` ordinates): three or more non-normal terms
after merging, a Gaussian part with two or more non-normal terms, log-source
terms other than lognormal ones in a sum (except one log-source term with
a Gaussian part, above), the products listed above, custom output
transformations and `bounded_logit`, the unclassified meeting points, and SD
components and totals (and their variances) of nested variance allocations
with a term of the scale prior times three or more independent allocation
shares after exact reductions.

Formula marginal levels retain the numerical grid of an untransformed sum of
independent scalar simple continuous priors and numeric points. At least one
nonzero continuous summand certifies atom freedom; declared support algebra
certifies the additive support. These certificates do not make an unknown
point ordinate exact. Products, vector dependence, expression points, and
unknown source transforms do not qualify for this additive certificate.

The numerical grid of a linear combination resolves its narrowest continuous
component (64 knots per robust scale, capped at the grid limit); a zero weight
is dropped. A simple untransformed component whose demanded spacing (its scale,
the absolute weight times the robust scale of its prior, divided by the 64
knots per scale) is below `.Machine$double.eps` times the largest absolute
coordinate of the combination's range does not set the spacing: the grid
coordinates cannot represent that spacing (a rounding-residue weight such as
that of a centered predictor equal to its mean), so the component is a point at
its mean (the weight times the prior mean). The resolution is that of the
coordinates, not a multiple of the dominant scale: every component that a
representable grid can resolve keeps setting the spacing, and a component with a
source transformation, a mixture or an undefined mean is never replaced.

Plotted linear-combination prior densities (`.prior_linear_density_to_plot_data()`)
evaluate the same route at every plotted value: closed forms vectorized over
the plotting grid, and quadrature leaves by one batched quadrature over all
plotted values (`R/prior-density-quadrature.R`): each value keeps its
ordinate's integrand and breakpoints, all pending intervals of all values are
evaluated in one vectorized call with QUADPACK's qk21 / qk15i rules and error
estimates, and each value is accepted at a relative error of 1e-8. Special
values (offsets, support bounds, meeting points), values that do not converge
within the round cap (60 refinement rounds) or whose refinement exceeds the
interval cap (4096 intervals per value; the value ends as unresolved instead of
growing without bound), and all values of a leaf whose integrand has an
integrable singularity (a term with an infinite density at a finite bound;
bisection without extrapolation converges too slowly there) take their
ordinate. A route with quadrature leaves is plotted on at most 200 equally
spaced values plus the values it must include (atoms, offsets, normal means,
meeting points, finite support bounds with a point 1e-6 of the plotted range
outside each bound: the value at a bound is the density's limit inside the
support, so the point as far inside would repeat it and is added only where
the density at the bound is numerically unavailable) and the parabola vertex
at each interior local maximum.
An infinite boundary density is omitted without adding a nearby interior
point (closer than the plotted values already are) or a zero-height edge, and
structural ordinates retain the infinite limit. Next to such a bound the
plotted values step away from it by the factor 1.5 in displayed distance,
from the nearest plotted value inside the support up to two displayed
spacings (`.prior_linear_density_singular_edge_values()`). The bound is a
bound of the complete law's support (one that no other piece of the law
covers from outside, `.prior_density_route_support_intervals()`; a pole of a
mixture component inside another component's support gets no values) at
which the displayed density, after the Jacobian of the plot's
transformation, is infinite: the batched route density, with no per-value
ordinate, where the Jacobian at the bound is finite and nonzero, and the
limit of the transformed route at the bound's image where it is not
(`exp_lin` at a source bound 0: the square root of Beta(0.5, 1) is uniform
and gets no values). An allocated variance whose support starts at 0 (also
an allocated SD squared by `posterior_transform()` with `exp_lin`, `b = 2`)
takes these values next to 0 whatever its limit there, since its density changes
within the first spacing (T^2 S, T ~ Gamma(2, 2): an unclassified infinite
limit with a uniform share, the limit 8 with a Beta(2, 3) share, whose first
segments drew 3.1 and 1.9 times their probability). This refinement applies
to the variance as declared and to the square of an allocated SD, and holds
each segment of the first two spacings of one share within 5% of its
probability in the tests; a variance plotted at 0 with its finite limit,
whose nearest value inside is a whole spacing away (two Beta(2, 3) shares
under Gamma(2, 2) draw the first segment 4.6 times its probability, two
Beta(5/4, 1) shares 8.9 times), and a variance mapped again by
`posterior_transform()` keep the regular spacing. Distances and spacings
are the strictly positive finite ones; a display without them (a saturating
`tanh`, a single finite displayed value) keeps its plotted values. A grid
without a route declares its bounds in its
`singular_bounds` attribute, used where the Jacobian is regular; it
resolves the rise with its own log-spaced values (below), which the plot
interpolates linearly. Every drawn
segment there then spans a ratio of at most 1.5 of distances from the bound,
whose trapezoid is within 2.8% of the integral of a density d^(g - 1),
0 < g <= 1; a straight segment from the value next to the bound to the first
equally spaced value overstated its probability up to 23 times (Gamma(2, 2)
scale, Beta(0.5, 0.5) shares, a 0.3 gate). The mass between the bound and
the first plotted value stays undrawn. Densities finite at their displayed
bounds get no such value, and their plot data are those of 48862e58 (equal
to development there) bit for bit, except where the end tolerance resolves
a bound's density that was unavailable there: `U(1, 2) sqrt(U(0, 1))` on
[0, 2] with 64 values has the limit 0 at 2, no longer the value 1e-6 inside
it, and so 62 equally spaced values instead of 61, and the parabola vertex
at the peak 1, one unit in the last place below that corner, is read as the
corner (63 values, without the curve warning of 48862e58).
Every plotted curve (closed forms, quadrature leaves, and the interpolated
numerical grid, whose bounds are those of the exact support hull of its
provenance) leaves a finite support bound of the continuous density by the
vertical edge of `density.prior()`: the bound's value is repeated with density
0 on its outer side (first point `(lower, 0)` then `(lower, f)`, last points
`(upper, f)` then `(upper, 0)`) when the bound lies in the plotted range (up to
a relative 1e-9 of it), the density there is positive and finite and zero
just outside it. A bound outside the range, one where the density is already 0
and one inside another component's support (an interior jump, drawn by the
display values) get no zero value. The repeat is made before the transformation
step, so a transformed curve maps it with the rules of `density.prior()` (a
bound mapped to -Inf is dropped with it; `exp_lin` takes its analytic limits
at a source value 0). A mapped bound (an output-transformed one, or a scalar
affine one with an offset) whose inverse image rounds just outside the source
support has the route density 0; its plotted value is the one-sided limit the
ordinate takes there
(`.prior_density_ordinate_endpoint_matches()`), and the bound is an edge when
that limit is positive. Only the plotted value at such a bound changes: the
route density, which grids use, stays 0.
A batched value can exist where the per-value ordinate's quadrature is rejected
by QUADPACK's flags (heavy-tailed pure scale mixtures): the plot shows it,
while heights and point hypotheses at that value stop. Only a combination
without a structural route, or a density without recorded provenance,
interpolates its numerical grid.

A row mixture of a density context (`.prior_density_from_context_rows()`,
e.g. the prior density of a formula `marginal_posterior()` level) whose
structure has no point mass (only continuous priors, no numeric multiplier,
every row with finite and nonzero weights that passes the checks of its build
(source maps, multiplier laws, its products) and keeps a continuous source on
the grid (an additive source, or a product with a structural route whose
linear part and multiplier both keep one, since the numerical product of a
product without one turns a collapsing range into an atom; a row of rounding
residues is a point), no output map but the affine one with valid
coefficients, as for a linear combination below;
an ordered prior is continuous with
a continuous total and Dirichlet allocations, the default Dirichlet(1, ...)
included, while a fixed allocation can make a level the point 0; the rows
then have no source or output map, and every row has an ordered term and
defers as its combination would below, so ordered terms sharing a random
allocation, which have no route, are refused at once) defers its numerical
grid, which
holds one exact display grid per row product component: its `density` field
keeps the builder's arguments and a cache, and the grid is built on the first
read of a grid field (plots without a given range, grid heights and
refinement, transformations of the density). Ordinates, exact heights and
region probabilities that the recorded route resolves never build it (the
numerical fallback of a combination without a structural route reads, and so
builds, the grid); the atoms (none), continuous mass (1) and grid size are
exact without it.

A linear combination without a product group defers its numerical grid in the
same way when its build is noticeable, a large grid
(`.prior_linear_density_large_grid()`, 65,536 knots: a narrow source beside a
wide or heavy-tailed one, since the grid has 64 knots per robust scale of the
narrowest source, up to 2,097,152) or an ordered level at any grid size (its
grid is the route quadrature of up to 1024 product values, about 0.5 s), and
its structure has no atom: every source that sets the grid a continuous scalar
prior or a continuous ordered prior (a rounding residue is a point that only
shifts the grid), no source transformation, and no output map but an affine
one. With an ordered level the structural route is known, has no atom (a level
whose share is identically zero is the point 0) and every ordered term is one
allocation share of one slice (a product of shares, whose quadrature can
resolve no value, builds at once), there is no output map (an affine map can
collapse the grid's values), every ordered term is a Beta share (a share that
is a fixed nonzero point scales the total's grid, which is cheap, and builds at
once), the steps of the level's build before its product quadrature run at
once (`.prior_ordered_level_grid_size()`: the share and the total's grid at the
combination's spacing, which refuses a range that is not finite or collapses,
a spacing the range cannot hold, or knots that do not differ), so their
refusals and warnings stay at construction, and the built grid's size, which
the deferred density reports, is the plan's (a product grid of at most 1024
values keeps its size unless it is resampled to the combination's spacing, and a
spacing within a factor of two of the resampling tolerance builds at once). A nonlinear
map can warn or fail on grid values, so it builds at once. Small grids
without ordered levels or regularized coefficients retain their numerical
diagnostics at construction. A single untransformed regularized coefficient
with a nonzero weight and no multiplier defers even selection of the grid:
the structural ordinate and region probability require no display quantiles.
For a single centered direction with one zero spike and one regularized slab,
the same deferral carries the declared atom location, atom probability and
continuous mass. The context retains its provenance, and materialization
checks those masses against the grid built by the ordinary mixture route.
The default plot range for that direction uses the slab's tail quantiles
and includes its declared atom. Conditioning down to the single active slab
retains its quantile range. A fixed zero intercept does not change either
measure or require a plotting grid.
Its deferred `n_grid` gives the requested minimum and its materialized grid
reports the resolved size and spacing. Grid attributes such as `product_grid_resolution`
belong to the built grid (`.prior_linear_density_materialize()`). A
builder that mixes or refines grids passes `.defer = FALSE`. The density of a
context (`.prior_density_from_context()`) defers the same grid with its own
provenance record and builds it, with its diagnostics, on the first read.

What deferral keeps at construction: the structural refusals (atoms, unknown
routes such as ordered terms sharing a random allocation, and missing, nested
or dependent multipliers, which every design row checks) and, for an ordered
level, the steps of its build before the product quadrature; products of
shares and output maps of ordered levels, and row mixtures with a numeric
multiplier, build at once. A numerical-
representability refusal of the remaining grid steps (resampling, scaling,
convolving or mixing grids at extreme scale ratios or over ranges of a few
representable values, or a quadrature that resolves no value) is raised when
the grid is first built, on its first read, as for every deferred grid;
ordinates, heights and region probabilities of such inputs keep their own
route checks (maintainer decision, 2026-11-03).

An inclusion prior that allows one state, a point or a Bernoulli with
probability exactly 0 (only the spike) or 1 (only the slab), is read as that
state by every reader that decides on states rather than on the inclusion
probability (`.get_spike_and_slab_inclusion_state()`: support and atoms,
convergence roles, R-squared dilution roles, positivity checks), so a
Bernoulli and a point inclusion at 0 or 1 give the same model. Readers of the
probability itself use `mean()` of the inclusion prior, which is 0 or 1 for
both.

An expression-valued inclusion hyperparameter leaves the spike-and-slab weight
unavailable; the monitored indicator still supplies observed states and
conditional draws. The slab law given inclusion is retained for a continuous
probability prior whose expression arguments directly name separate primitive
scalar priors with numeric parameters, when the slab itself is autonomous.
Opaque dependencies leave the conditional prior law and support unavailable.
An ordered-total restriction changes its bound total; fitted factor source
metadata survives restricting a mixture to one member.

`parameter_declared_prior(fit, selection)` returns the declared scalar prior for an
identity random SD, allocation scale, or raw correlation. A treatment-coded or
independent factor SD uses the scalar marginal of its catalog source coordinate,
including its mixture weights and shared spike-and-slab inclusion law. A vector
point supplies that coordinate's point. A one-coefficient ordered SD supplies
its total when the bound projection certifies a multiplier of one. Direct SDs,
factor SDs and those ordered increments use the same scalar source for the
prior, mixture component supports, per-draw states and diagnostic owner.
The owner's monitored indicator identifies the component. In a Bernoulli
component its monitored coordinate gives the state. In a continuous component
a draw equal to an atom of another component is still continuous. Keep these
row states aligned with the retained draws for KDE ordinates and plots;
aggregate model weights determine the atom masses separately. Apply the
selected SD or variance transformation to point locations and component bounds.
Inclusion comes from the declared component labels and monitored indicator.
It can be known even when some atom states are unavailable, or when all
components are continuous. Conditioning keeps the atoms of included components.
An SD whose certified pure rescaling factor is exactly one retains its declared prior. With
`source = TRUE`, a one-to-one variance or transformed correlation also exposes
its scalar source. Composite quantities have no single declared prior.
`parameter_prior_density()` uses the same scalar source for these factor SDs
and their variances, with conditioning applied to the owner before extraction.

The prior of a mean-variance SD-component's `var_prop` is its Dirichlet
coordinate marginal conditional on positive block variance. The common scale
and any parent factors cancel from the ratio wherever it is defined. Its
inclusion event adds parent gates and any declared common-scale alternatives.
Require positive prior probability for that population and independence of
the local shares, including numeric parent-Dirichlet and gate declarations.
A strict positivity contract on a modelled SD can certify the scale's
contribution to definedness. Otherwise, an unverified conditioning event or
one with probability zero makes the prior unavailable with cause
`positive_block_variance_prior_unavailable`. Defined posterior rows and
their support remain available when only the prior certification fails.
The standard allocation posterior and estimates table use the catalog's
preferred relative quantity per allocation. An unfiltered standard or
`summary = "var_prop"` posterior returns the available marginals and
records individually unavailable or empty shares in its named
`omitted_quantities` condition list. An explicit
filter or a request with no available marginal raises the original refusal.

Heights and region probabilities require recorded provenance (the
`adaptive_evaluation` attribute naming the prior measure): a density grid
without it has no error control and cannot be refined, so it is used for
plots only and heights and probabilities stop; without a continuous part a
density is its exact point masses. `prior_density_has_provenance()` is the
public signal of this (also `FALSE` for a recorded product without a
structural route, whose heights stop as well); the ordinate `method`
`"unsupported_provenance"` is not, since it also marks combinations without a
structural route, which have provenance and refined grid probabilities. Producers therefore build densities
through `.prior_linear_combination_density()` or the context builders:
`parameter_prior_density()` passes a semantic transform as the output
transformation (affine as `lin`, `tanh`, square root and square of a
nonnegative source as `exp_lin`, a bounded logit as a recorded custom map on
the refined grid) and a gated variance proportion as one mixture prior of its
atoms and Beta components (with a model-averaged, mixture scale prior as
well). The proportion is a function of the weights and gates alone, so its
law is the same under every accepted scale prior, a point at zero included
(whose SDs, variances and totals are the point 0); a source without an
accepted scale prior (`.bt_allocation_scale_prior()`) keeps no law.
An allocated random-effect SD is its scale prior T times an
independent multiplier M of the fitted model (shares w ~ Dirichlet(a) over
all K components of the allocation, not renormalized over active ones for
the default `gate_action = "remove"`; see below for `"redistribute"`), and
its density is the `allocation_product` measure
(`R/prior-density-allocation.R`; its stored grid of at most 256 values,
refused with `BayesTools_numerical_unavailable` when fewer than half of
its values resolve within the budget `n_grid` (laws of two shares) or none
does (the variance of T sqrt(S), T, S ~ Beta(1, 0.2), at `n_grid = 64`
failed in `seq()`; its values are the knots of the display grid, within
1e-3 of the spacing of an equally spaced grid from the first one, so that
no knot is evaluated twice), holds the route density at its values,
y * mass, the batched
quadrature that plotted curves evaluate (the ordinate itself where the
integrand is singular), within 1e-10 of the exact ordinates; it is not
rescaled by its rectangle sum, which on the linear grid made the heights of
densities infinite at zero 0.12 to 0.86 of the exact ones. A value at which
the density is infinite, or whose ordinate is refused without a display
estimate, leaves the grid, as it leaves the plotted curve; a refused ordinate
with a display estimate stores that estimate. The values are those of the
earlier display grid (seq(min, max, by = spacing) of the knots that
resolved), so plotted ranges are unchanged; heights and probabilities come
from the route; where the range of a point scale t times shares, t sqrt(k) or
its square, stops at or short of the leaf's end `top` (for one share and for
two) and the density is infinite there, the last value is that end and leaves
the grid (a value next to the end, (sqrt(3))^2 one unit in the last place
below 3, took a height of about 1e13 that the earlier rescaling turned into
1e-12 of every other height), as does an interior value at or up to 16 units
of eps below the singular end of another leaf (a mixture of point scales 0.6
and 1 hits 0.6 sqrt(3)): M is
a finite mixture of points (0 when a
gate of the chain is off or no component of a total is active, 1 for a total
with every component active or a gate-only chain) and mapped shares
sqrt(k W) (a component SD: W = w_i ~ Beta(a_i, a_- - a_i), k = K for
mean-variance and 1 for total-variance allocations; a total with the partial
active set A: W ~ Beta(a_A, a_- - a_A)), with the gate-configuration
probabilities. On the original predictor scale, an SD that is a pure
rescaling c of its fitted SD is c T M, with c folded into M (the point 1
becomes c, a share sqrt(k W) becomes sqrt(c^2 k W), a product of two shares
sqrt(k_1 k_2 W_1 W_2) becomes sqrt(c^2 k_1 k_2 W_1 W_2)); the plotting grid
of a chain of three or more shares (below) is built from the fitted-scale
lattice with c as the offset log(c) of its logarithm (atoms c x; c^2 for a
variance). The
shares of every term are first reduced exactly (Beta(a, b) x Beta(a + b, c)
is Beta(a, b + c), `.prior_beta_product_reduce()`). The total of a
nested allocation is T times the multiplier
chain of its parents (the gates as points, each parent Dirichlet share as a
Beta share, as for the component SDs) times the own active-set factor of the
total of a non-nested allocation (`conditional` conditions on a positive
total: the parent gates on and the own empty set dropped), so RoBMA's
`study / esid` total, T times a gate, is exact. T's mixture and
spike-and-slab components are expanded; each leaf is an atom, the scaled
scale prior, the square-root share scale product above, or the scale
product over the law of the logarithm of two shares. A positive point leaf
t times one share or two is the `beta_product_power` leaf Y = exp(a + b U)
with a = log t + log(k) / 2, b = 1 / 2, doubled for the variance, whose
density h((log y - a) / b) / (b y) is the density h of U = log S (closed
form for one share, `.prior_beta_share_law()`, with the complement
-expm1(u)) or the kernel of the law of two shares at the mapped value, with
the limits at 0 and at its upper end from the endpoint coefficients of the
law and region probabilities from the Beta tails (one share) or h integrated
over w = (-u)^min(b_1 + b_2, 1). The upper end `top` is computed in double
arithmetic from the physical quantities, the SD end t sqrt(k) and the
variance end t (t k) (squaring t first lost bits: t = 1.1 2^-537 squared to
the smallest subnormal, and with k = 2^1000 the variance end was 17% low;
t k lies between k and the end, and the order keeps an exact end such as k
for t = 1 exact, which the square of sqrt(k) is not; an intermediate or an
end that is subnormal, zero or not finite refuses the leaf with a numerical
condition), and ends the hull; values are compared with
it before taking logarithms and below it take log(y / top) as
log1p((y - top) / top). By the rules above, a value within its rounding,
the end itself among them, has no side of the end, and a value below it
whose log kernel h at u = log(y / top) / b and at u +- Delta differ by more
than 1e-4 (Delta the rounding of u: the end's top_rounding / top, the
quotient and log1p, and away from the end the logarithms, over b) has no
density resolved to 1e-4 (`.prior_beta_product_power_kernel()`; next to a
singular or vanishing end, h ~ (-u)^e with e = b_1 + b_2 - 1, b - 1 for one
share, that is within about |e| 4 eps |top| / 1e-4; for concentrated shares
also in their bulk); both are refused, the plotted density is NA there, and
values clearly above the end have
density 0 (the one-share leaf was a transformation of the share that
compared values with exp(a): at the variance end 18.75 of t = 2.5, k = 3 and a
Beta(1, 0.3) share it was a regular 8.9e8 that point tests admitted, 5 units
in the last place below 21% low, one above infinite; the double end
1.0800000000000001 of t = 0.6, k = 3 lies above the exact end, where the
double below it took a regular density and a Bayes factor of 8.3e10). A
region with an endpoint within the end's 4 eps rounding, or with distinct
endpoints that the map sends to one value (0.125 and 0.12500000000000003 of a
variance on [0, 1] both map to log(0.125); the interval was reported as
probability 0 with error 0), is refused with a numerical condition, as is one
whose distinct endpoints coincide after the second transform w = (-u)^c of
two shares (u = -2.5091953381045289 and -2.5091953381045284 for two
Beta(1, 0.3) shares, which gave the generic zero-integral diagnostic and
disappeared from a union). Beyond the 4 eps margin a region is accepted when
its error bound, the rounding of its mapped endpoints added to that of the
tails (one share) or of the quadrature (two), is within 1e-4 of its
probability, and refused otherwise; so a tail region whose probability is
of the order of the endpoint rounding (about 1e-11 of the density times the
end) is refused, also where the map happens to be exact (the uniform
variance above 1 - 2^-36 for t = k = 1). The plotted density draws the limit of h at u = 0 at
the double end itself (a display value). A region reaching 0 beyond the median of
U is one minus its finite complement (zero within the Chernoff bound
E[P^s] e^(-s u) of P(U > u) where its density underflows at every node),
otherwise its lower tail is cut at
u_hi - 60 / a_min or, for concentrated shares, lower, at the gamma-approximated
quantile at 1e-12 of its probability, with the Chernoff bound there in the
error), and a variance applies the square
(`exp_lin`) to every continuous leaf and to the atoms, so ordinates, region
probabilities and plotted densities share one route: ordinates and region
probabilities are exact or refused, and a plotted value is the accepted
quadrature or, where the ordinate is refused (next to a bounded end of the
scale prior, above), its display estimate, which is not exact. SD
components and totals of nested allocations with a term of three or more
independent shares after the reductions keep a plotting density without
provenance (`.bt_parameter_prior_density_share_product_grid()`): the masses
of log T and of each log(k_i S_i) / 2 in the cells of one logarithmic lattice
of width 1/512 (differences of their distribution functions, the ranges
floored at `.Machine$double.xmin` and the tails beyond them in the end cells)
are convolved by the padded FFT, and X = exp(a + b Z) (b = 1 for the SD, 2 for
the variance, built from the lattice directly) has at a cell centre the cell
mass over the cell's physical width, interpolated in z onto equally spaced
display values from 1e-3 spacings above 0 (plus 64 log-spaced values below the
second where the lower quantile lies far below it; where the density is
infinite at 0, log-spaced values at ratios of at most 1.02 below the 64th, so
that the linear interpolation of the plotted curve is within 1e-4 relative
of the density near 0, where equally spaced values from the second missed it
by 1e-3 ten spacings from 0; the grid declares that bound as
`singular_bounds` for the plotted curve: x^(r - 1) log(1 / x)^(j - 1) with r the smallest of the
exponent of T and 2 alpha_i of the shares and j its multiplicity, infinite
for the SD when r < 1 or r = 1 < j, for the variance when r < 2 or
r = 2 and j > 1). The values stay inside the support: it ends at the
largest end of the pieces of the law (each term with each leaf of T that
makes it continuous; a piece ends at the leaf's end, a positive point or the
end of a bounded continuous leaf, times the ends sqrt(k_i) of the shares),
and the last value lies twice the end tolerance below it. Below the end the
logarithm of a piece is its end minus the sum of its factors' independent
nonnegative deficits, each with a density ~ v^(g - 1) (g = b_i of a share,
the exponent of a continuous leaf at its end), so the density there is
~ (end - x)^(G - 1), G = sum of g, infinite for G < 1 (three Beta(2, 0.2)
shares of a point scale 1: (1 - x)^(-0.4); declared in
`singular_bounds$upper`). The range reaches the distance below the end
within which at most `tail_prob / 2` of the continuous probability lies,
bounded above by the product of the factors' probabilities below it (a sum
of nonnegative deficits is below d only when each is;
`.bt_parameter_prior_density_share_product_upper_limit()`), or the last
value where more lies closer (three Beta(2, 0.01) shares leave about half of
their mass within 1e-10 relative of the end). Within 64 steps of the end the
values are log-spaced from the 64th value from the end, and their heights
come from lattices of the deficits alone, 4096 and 8192 cells of nested
windows [0, w), w shrinking 16-fold, exact for sums below w since every
deficit is nonnegative, read at 128 cells and more from 0
(`.bt_parameter_prior_density_share_product_end_height()`); a height is kept
where the two resolutions agree to 1e-2 relative and is left out otherwise,
which the reason counts. The windows stop after the 8 levels that reach the
closest display value, 2e-10 of the end; a value closer to the end of a
smaller piece is left out as unresolved. The display heights next to finite
ends are within
about 1e-2 relative (the reason states it); the heights are not
renormalized, and the continuous mass and the atoms come from the declared
weights (a purely atomic term, a point T without shares, enters the atoms and
not the lattice). Its ordinates are `unknown` with the reason recorded
(`provenance_unavailable`), refused for heights and point hypotheses; their
atoms stay exact. `posterior_transform()` maps a grid that declares
`singular_bounds` point by point (each value mapped, its height divided by
the absolute derivative, the bounds mapped with it, no resampling;
`.prior_density_singular_grid_transform()`): resampling onto `n_grid`
values drew a near-infinite height next to the bound (area 4745.84 for mass
0.3 under `exp_lin`, `b = 2`, at `n_grid = 400`) or tied two knots, and
`lin` and `exp` drew 1.04 to 2.08 times the mass where they were served. A
map whose derivative (the transformation's own, which is exp(a) at 0 for
`exp_lin` with `b = 1`) is 0 or not finite at a declared bound (the square
at 0) is refused with `BayesTools_transformation_domain`, naming those
bounds and the catalog's variance, built directly, as the remedy. The plot
of a mapped grid keeps its regular spacing: the `tanh` plot of a three-share
grid infinite at a bound draws up to 8% over its mass, as before. Grids of
three or more unreduced shares without a declared bound are resampled as
other grids (a plotting approximation). A chain with a level of
`gate_action = "redistribute"` is the product of per-level multiplier
laws (the levels have their own weights and gates, so they are
independent): a redistributing component is 0 with
probability 1 - p_j, 1 with probability p_j prod_{k != j} (1 - p_k) (the sole
open component), and sqrt(V), V ~ Beta(a_j, a_B), with probability
p_j P(B) for each nonempty set B of other open components (ungated ones
always in B), from the active-set enumeration of the gated `var_prop` prior
before its normalization by P(some gate open); a redistributing total is 0
with probability prod_k (1 - p_k) (log complements, no enumeration limit) and
1 otherwise; removing and gate-only levels keep their laws above. The atoms
of a redistributing component (masses at 0 and 1) are closed forms available
whatever the number of gates, and a component that never opens is the point
0; only its continuous part enumerates the sets B, up to 20 free peer gates.
The levels are folded into a zero mass and terms with zero, one or several
shares (equal terms merged in one pass, the expansion bounded before it is
formed); both limits refuse with the classed
`BayesTools_formula_measure_unavailable` (cause
`structural_target_law_unavailable`); terms with at
most two shares after the reductions use the structural route, a term of
three or more shares the plotting density; on the original predictor scale a
pure rescaling c is folded into these terms as above (range checks of c^2 and
k c^2 included).
`conditional` sets each level's own gate on; the gates of the
other components keep their law. Gate probabilities come from
`.bt_random_variance_allocation_gate_probabilities()`, the independent
Bernoulli law of a standalone node, kept apart from the evaluation of the
allocation from its weights, gates and action. An allocation event of prior
probability zero (a gate of a conjunction, or every gate of a disjunction,
with probability exactly 0; never the underflowing product) is refused before
it is conditioned on, after the refusal of a total that combines parent and
component gates (`BayesTools_inclusion_event_unavailable`, also
`BayesTools_no_defined_posterior_draws`). Fitted
coordinates and factor levels use the prior-density context of the priors owning their
coordinates (`multiply_by` stripped). A pairwise correlation of a K-column
LKJ(eta) block is the LKJ marginal, `2 B - 1` with
B ~ Beta(eta - 1 + K / 2, eta - 1 + K / 2), passed as that Beta prior with
the affine (`lin`) output transformation: on the fitted scale (gated blocks
included, since the LKJ primitives are a priori independent of the SDs and
their gates) and for an original-scale pair whose coefficients are each one
rescaled fitted coefficient (the unscale-matrix rows of the pair have one
nonzero entry each). Original-scale correlations that mix fitted
coefficients (the intercept of centred predictors) combine the correlation
with the SDs and have no density. `parameter_mixed_posterior()` (and
`random_effects_summary_posterior()`, built on it) attaches this density,
the catalog support, and atoms declared from structure, never from draw
values: the atoms on which the per-draw states of the quantity's gates and
point components (`parameter_gate_states()`: allocation gates, the indicator
of a mixture scale prior with a point component, the component indicator
of a mixture or spike-and-slab prior of its coordinates, and the branch of
a selection prior: the constant weights of reference bins, fixed weights and
branches without a selection, 0 for `PET`/`PEESE` and the p-hacking
parameters in branches without them, and the `phack_kind` code) put it, with
their shares of the draws as masses (checked against the density's point
masses when there is a density; `parameter_gate_states()` also gives the
prior masses of point components from the component weights); none when the
density has no point mass or, without a density, when no coordinate of the
quantity can take a point mass (e.g. an original-scale LKJ correlation with
continuous SD priors). A coordinate cannot take one when its prior has no
point component (continuous priors, Dirichlet weights), when it is an LKJ
primitive or a standardized random effect, or when it is a generated
random-effect SD or correlation node (registry families `random_sd`,
`random_rho`, `lkj`) whose registry dependencies (`.bt_deterministic_nodes()`)
all cannot: the SDs of an allocation without inclusion gates whose scale
prior has no point component, so the original-scale correlations of an
allocated `us()` block declare none; a gate, component indicator, or point
component among the dependencies propagates. Correlations are
scale-invariant (cor(cS) = cor(S) for c > 0 multiplying every SD of the
block), so for a correlation the coordinates that enter its block only as a
common factor of every SD count as point-free
(`.bt_parameter_correlation_common_factors()`, from the registry chains of
the block's allocated SDs: the shared scale source and the gates of factors
shared by every chain, e.g. a gate-only allocation split by an
`sd_component` child); where the factor is 0 the draw is undefined and
dropped. Gates and point components acting on only some SDs of the block
still propagate (original-scale correlations can then be -1 or 1 where one
SD is 0). Atoms stay undeclared for unmonitored point states, composites of
coordinates with point masses (e.g. original-scale correlations of a block
whose SDs have their own spike-and-slab priors), and
coordinates whose point structure is not classified (coordinates without a
prior other than LKJ primitives, standardized random effects, and generated
random-effect SD and correlation nodes, e.g. a formula's linear predictor,
which is constant on rows whose design is zero; and selection coordinates,
e.g. the `_indicator`, `_inclusion`, and `_variable` coordinates of mixture
priors).
`parameter_mixed_posterior(conditional = TRUE)` keeps the draws of the
quantity's inclusion event and uses the density restricted to that event (the
gate atom drops out, atoms inside the event are renormalized). For a quantity
of the fitted coordinates of a mixture or spike-and-slab prior with point
components the event is the draws whose monitored component indicator selects a
continuous (`alternative`) component, as the conditional summaries and
`as_mixed_posteriors(conditional = )` condition it; the density is that of the
prior restricted to those components (prior probabilities renormalized to 1)
through the routes above, on the scale of the quantity, and no atom remains.
The declared support of conditional draws is that of the event, never the
unconditional one (a stale point or bound misleads boundary reflection and
transformations): for point components the catalog support of the quantity
under the restricted prior; for gated allocation quantities the catalog support
without the points the event excludes (the atom 0 of a gate that is off), with
the points it can still take (a variance proportion of 1).

A product component of a combination (a `multiply_by` product, or an ordered
level as its total times its Beta allocation share) with a structural route
is constructed from that route (`.prior_linear_density_route_product()`): its
grid is the route's continuous density on at most 1024 values over the
product range, with the product's exact atoms. The grid values share the
batched quadrature of plotted densities; unlike plotted curves, the values of
a leaf whose integrand has an integrable singularity are batched as well,
accepted at the ordinates' criterion (relative error estimate at most 1e-4),
and only values it does not accept take their ordinate. A leaf with a strong
singularity is not batched: a multiplier, share or factor whose density is
infinite at a finite bound with exponent p below 0.1 (density ~
distance^(p - 1); the shape of a Beta share at that bound or of a gamma term
at 0; an unknown exponent counts as strong), at any bound, including a zero
bound whose singularity the other term cancels. Next to it the bisection's
error estimate is not reliable (accepted grid values of a Dirichlet(0.05)
level share were 4.3e-4 off at an estimate of 1e-4), so all its values take
their ordinate. The capped product grid of the
factors' grids (`.prior_linear_density_product()`), which a heavy-tailed
factor can leave without a finite positive mass, remains only for products
without a structural route (plots only). The route-evaluated grid records
whether it resolves the product (`product_grid_resolution`: the Riemann sum
of the route density on the grid within 10% of the continuous mass). A
heavy-tailed factor (a Cauchy total or multiplier, whose 1e-4 tail range spans
thousands of scales on 1024 values) leaves it unresolved (about 80% low),
while normal, t3, t2, gamma, lognormal and inverse-gamma factors stay within
about 1%. A plotted sum without a structural route that relies on an
unresolved product grid (a prior curve 129-456% off) is omitted with a
`BayesTools_prior_curve_unavailable` warning (also
`BayesTools_plot_condition`); the rest of the plot is drawn, and heights stay
refused as for every product grid. Posterior plots (`plot_posterior()`,
`plot_marginal()`) of draws that declare no prior (`prior_none()`, e.g.
catalog mixed posteriors of quantities without a prior density) and carry no
prior density warn with the same class and draw the posterior alone; draws
with a prior list but without their prior density still stop. The
same warning class reports unresolved raw numerical plotting evaluations once
per continuous route, distinguishing a partially available curve from one
with no available continuous points. Its `unresolved_values` field contains
evaluation coordinates on the source scale, before any plotting transformation.
Available points and declared atoms remain; the warning of a posterior plot
(`plot_posterior()`, `plot_marginal()`) names `prior = FALSE`, which draws the
posterior alone, as the remedy, and the warning of a prior-only plot names none.
Mathematical infinite ordinates,
exact zero/support-zero densities and intentional transformation limits are
not unresolved evaluations. Finite displayed heights depend on the grid.
The mixed-measure `density()` of an ordered
prior (a total with a spike) evaluates each level with a structural route on
that route at the display values, never by interpolating its level grid.

Mixture ordinates (model, conditional, and mixture or spike-and-slab terms of
one linear combination) are weighted sums of per-component ordinates, each from
its own exact or regular method, so a numerical grid never spans a density jump
between components. A coordinate of a mixture whose components are vector
(factor) priors, e.g. a model-averaged mean-difference level of a single-fit
product-space prior, is no scalar term: the mixture is expanded, and each
component is routed as its vector prior (normal, the univariate t of a
multivariate t, or an atom for a point component). A Gaussian term plus one
other continuous scalar term
(and two non-normal terms) uses its quadrature (the closed form for a
truncated normal term) wherever it occurs, so the same
combination is never exact in one context and a grid approximation in
another. A mixture
height sums its components' exact or regular heights with those of components
that have none; each of the latter uses its own grid (never spanning another
component's jump), all such grids are refined in lockstep, and the documented
refinement criterion (a change of at most 1e-4 of the height, purely
relative) applies to the mixture height with the components'
weighted absolute changes (no cancellation between components). Single grids,
mixture component grids and grid region probabilities share this one
refinement loop (`.prior_linear_density_refine_grids()`). A refinement-
change criterion is not an error bound: grid-based heights of components with
singular source densities (e.g. gamma shape < 1) remain approximate within it.
Structural behavior is never flagged from grids or attached evaluators (the
former product flags and scalar density evaluators are gone); an `exp_lin`
image of a zero source has the structural boundary limit C / (b exp(a)) of a
source density ~ C x^(b - 1) (beta, gamma, and exponent-one families).

Scalar prior-region probabilities (`R/prior-density-region.R`) follow the
ordinate's classification wherever it has a structural route, for regions
whose relations are linear in the quantity (unions of intervals): point masses
add their exact mass (the exact condition decides strict and inclusive
bounds), scalar priors use their exact distribution function (through a log
source and named monotone output transformations), normal sums their normal
distribution function, two-term convolutions the 1-D integral described
above, and Gaussian convolutions and conditional-normal scale
mixtures the 1-D integral of the other term's density times the Gaussian
probability of the region, with the ordinate's breakpoints (the Gaussian-peak
window, under the same guard and so always for Gaussian convolutions, at every
finite region bound), the full budget per piece, and the same acceptance
criterion on the total; a rejected quadrature stops. Mixture,
spike-and-slab, model and conditional components and distinct design rows are
expanded as for the ordinate and summed with their probabilities; a
combination is evaluated this way only when every component has such a route.
Keep the two paths in step: a combination whose ordinate is structurally
classified has a structural region probability, and one whose ordinate is
`unknown` keeps the grid. A quadrature total may exceed [0, 1] by at most its
absolute error. For a Gaussian convolution G + w T, a piece that lies
entirely outside every window t* +- 10 s / |w| of the finite region bounds is
evaluated exactly as 0 or 1 times its mass under T's declared distribution
function (the Gaussian region probability is constant there to within
2 * Phi(-10) ~= 1.5e-23), so heavy tails and region bounds far beyond T's
quantiles need no quadrature. In a two-term convolution, a piece of the integral
over the first term with an infinite end is checked against the exact mass of
the term there and the bracket that the monotone distribution function of the
second term gives for the conditional probability of the region: QUADPACK's
map of an infinite piece starts 0.004 from its anchor and missed the mass
beyond the last breakpoint of a first term of scale 1e-4 or less (the
probability was short by the term's 1e-6 tail, with an error estimate of 1e-15),
and a value outside the bracket is replaced by its midpoint with the
half-width as the absolute error (zero where the conditional probability is
constant beyond the breakpoint). Known limitation: conditional-normal scale
mixtures integrate every piece, and with a heavy-tailed multiplier (e.g.
half-Cauchy or inverse-gamma(1)) QUADPACK flags the infinite end piece of a
region with an infinite bound ("roundoff error", "probably divergent"), so
such probabilities stop as they did on the grid. A region whose probability
underflows to zero stops like a zero ordinate, and so does a Gaussian
convolution whose region probability comes only from pieces evaluated as 0
(a representable probability below 2 * Phi(-10) of their mass under T, e.g. a
region far below a bounded or nonnegative T).

The prior mass of a `hypothesis_BF()` region over explicit factor levels whose
comparisons all concern one linear combination of the levels (a single level
is the combination with coefficient 1, e.g. `mu_fac[A] > mu_fac[B] + 0.5`,
also through `(`, `!`, `&`, `|`) is the exact mass under the joint-context
density of that combination, the density its point null uses
(`.hypothesis_linear_level_combination()`), with `route = "deterministic"`.
Nonlinear expressions, comparisons of different combinations
(`mu_fac[A] > 0 & mu_fac[B] > 0`) and levels without their own prior
context keep the sampled joint-context draws; levels in incompatible weight
spaces, a threshold quotient that is not finite or is subnormal and scaled
coefficients outside the representable range (`boundary_range`,
`coefficient_range`) keep them as well, while the point route refuses those
cases. A compiled threshold is the correctly rounded quotient of the
statement's value and divisor (no exact round-trip is required); a region is
never unavailable only because the exact route cannot represent it. A
combination whose level weights all cancel (the grand mean of orthonormal or
meandif levels) is the constant of its offset: its region has prior mass zero
or one and is refused by the prior-mass check like an exactly cancelled
`A - A`, never decided by round-off residue in sampled draws.
The level quantity checks its joint context and level weights when it is
built and draws the joint-context sample only when a statement takes the
sampled route (`.hypothesis_quantity_prior_draws()`, once per quantity): the
exact route draws nothing. In coefficient space the sample is drawn from the
priors that own the weighted coefficients and the columns their formula
coefficient transform reads, with every entry of an R-squared budget one of
them belongs to (`.hypothesis_prior_draw_selection()`); a coefficient's
`multiply_by` scales only its linear-predictor contribution, so its multiplier
is drawn only when that transform reads it (the original-scale intercept), and
the finite-value check applies to the drawn columns only. A fixed share at a
point is an entry of its budget (it can be the entry that carries the record
of a budget with an external total), so it is drawn with the budget, as a
point. The unused
formula-scale warnings of such a draw count the columns that the whole list's
draw generates for the entries it leaves out (`omitted_columns`), so it warns
as the whole list's draw would. The generator names those columns without
drawing them, with the names it gives its draws
(`.bt_prior_list_sample_names()`): none for an expression-valued point, which
the whole draw leaves out, one for a `prior_none()`, point or simple prior,
the value with its indicator, inclusion and slab columns for a spike-and-slab
prior, and the coefficients with the auxiliary columns of a factor
spike-and-slab or mixture prior for a factor prior. The draws of an R-squared
budget entry, a regularized, ordered, vector or mixture prior, or another
prior whose `rng()` draws give its columns (e.g., a weight function) decide
its columns (shared registries, the shape of the draws), so a context with a
formula scale that would leave one out keeps the whole list.
Contribution-space weights, a column without an owning prior, and a legacy
formula scale without a coefficient-transform design keep the whole context.
A continuous prior whose
numerical range is not finite refuses its density with
`BayesTools_numerical_unavailable` naming the prior and its parameter.

For the other prior-region probabilities, integrate the continuous grid's
piecewise-linear interpolant up to the exact region boundaries (the comparison
value, or boundaries located by bisection within the cells where a composite
condition changes), normalize by the interpolant's total over the same grid,
and evaluate point masses with the requested strict or inclusive operator. Do
not move a region boundary to nearby grid knots. Keep the existing refinement
gate.

## Savage-Dickey Ordinates

`hypothesis_BF()` applies one exactness rule to every point hypothesis: the
prior ordinate at the null must be `regular` and exactly classified by
`prior_density_ordinate()`; otherwise it stops with a classed error
(`BayesTools_point_mass_at_null`, `BayesTools_infinite_ordinate`,
`BayesTools_zero_ordinate`, `BayesTools_undefined_ordinate`,
`BayesTools_inexact_ordinate`, all also `BayesTools_hypothesis_ordinate`),
which callers match by class, never by message. `prior_ordinate_status()` is
this rule as data (per value: eligibility, class, message, and the continuous
behavior); the stopping check is its stop-at-first-ineligible wrapper, so the
two cannot diverge. Linear expressions of
marginal posteriors use the joint-context density, affine expressions of a
prior object its transformed density; nonlinear expressions of a
deterministic prior are inexact. Only user-supplied prior draws keep a
kernel (or normal) estimate of the prior ordinate, signalled by a warning of
the same inexact class (draw-only inputs have no structural prior density).
The fit-level method of `hypothesis_BF()` (a `BayesTools_fit` by public
catalog names), its provider, and its density backends are specified in
[hypothesis.md](hypothesis.md); it evaluates the same rule on the draws and
prior densities that the catalog extraction provides.
`Savage_Dickey_BF()` applies the same rule and classes to its prior ordinate
through the same check: a zero or infinite prior ordinate makes the density
ratio a 0/0 or singular limit that a posterior kernel estimate cannot
estimate, so a scalar call stops. A level of a list posterior and the
marginals of marginal inference (and its tables) instead get an NA Bayes
factor with the reason, as a level fixed at the null, for each of the five
known conditions, not only the zero and infinite ordinates; the zero and
infinite ordinates keep their Savage-Dickey reason text and the others the
message of their condition.

Precomputed ordinate matching validates original single attributes before
filtering by each leaf's own parameter aliases and condition event. Aggregate
metadata never override explicit child labels; named containers may permit
unlabeled leaves through the existing named-selection rule. Filter before
exact-null parsing, keep compatible other-null leaves relevant, and preserve
the missing-null refusal and existing source precedence. Return only filtered
leaves through direct, child and source-collection paths, including NULL lookup.
`marginal_posterior()` gives the metadata of the parameter itself precedence
over those of the list of mixed posteriors: an own density is never replaced,
and the list adds only the ordinates at null values the parameter does not
supply.

The posterior ordinate of a Savage-Dickey ratio (`R/marginal-savage-dickey.R`)
is a kernel estimate from the continuous draws: the exact Gaussian kernel sum
at the null with bandwidth `bw.nrd0()` of the (per-component) continuous
draws, reflected at finite exact support bounds, never an evaluation grid,
interpolation or binning (a grid spanning a long-tailed draw range is coarser
than the bandwidth). The kernel needs at least two distinct continuous draws,
pooled and, on the component route, for every component containing the null
(a component of one draw uses the pooled bandwidth): fewer, or identical, draws
stop with `BayesTools_hypothesis_numerical_unavailable`
(`fewer_than_two_finite_continuous_draws`, `zero_spread_continuous_draws`)
unless the exact support excludes the null; a level of a list posterior, and a
parameter or level of marginal inference (scalar marginals included), instead
get an NA Bayes factor with the reason. The raw-draw ordinates of
`hypothesis_BF()` use the same kernel sum; for numeric draws with a prior
object they are reflected, with the same reflection helper, at the bounds the
prior object declares (its truncation, or the support of its family, carried
to the evaluated affine expression) when the draws lie within them, and are
unreflected without a prior object (user-supplied prior draws, data frames),
for an unbounded prior, for the normal approximation and for draws outside
the declared support. For numeric draws with a prior object that
declares point masses, the kernel runs over the draws not exactly at a
declared atom location (matched on the parameter draws before any expression
is evaluated) and is scaled by their share, and without such draws the
continuous height is zero. A kernel sum below the double range (draws
many bandwidths from the null) is 0, and the Bayes factor is then +Inf; no
numerical floor is added. A null outside the prior's exact support has a
zero prior ordinate (classified structurally, never from the range of a
grid) and follows the zero-ordinate rule above.
Everything around the ordinate comes
from declared metadata: posterior atoms, exact support, and for mixtures each
draw's component with the components' exact supports (`components`:
the model of a `mix_posteriors()` ensemble, or the indicator tuple of the
mixture terms entering the quantity for `as_mixed_posteriors()`: for an ordered
term the component of its mixture total, `ordered_total_component`). Never infer
atoms, supports, or components from the draws. A Bernoulli parameter declares
its atoms at the states its prior declares (both, or the one a degenerate
probability leaves; `.posterior_support_from_prior()`), and only their masses
are estimated, as the draw frequencies of those states (as the probabilities of
a mixture are the frequencies of its indicator): `posterior_atoms_free()` is
`FALSE` and `plot_posterior()` draws point masses, also for a Bernoulli
mixture component (within the draws of the component), a Bernoulli model of
`mix_posteriors()` (within the draws of the model) and a Bernoulli coordinate of
`parameter_mixed_posterior()`. For a factor, count the observed coefficient
tuples within the declared Bernoulli branch so a joint posterior keeps the
dependence between coefficients. In a model ensemble, use each fitted model's
eligible draws for its conditional atom masses, then apply the model's
posterior probability. A change in the number of display draws leaves those
probabilities intact. A draw outside the declared states stops.
For ordered Bernoulli totals, use the ordered tensor projection to certify
each increment, factor level and joint tuple. Store each represented model's
complete eligible within-model frequencies, including the states of a
positive-probability model that contributes no display draw. The model
average can retain one primitive row per distinct component and tuple of
structural total locations; free share values do not determine atom status.
Subsetting a single fit conditions the empirical frequencies on the retained
rows. A saved ordered ensemble without the relevant state population must be
recreated from its fitted models.
On the original predictor scale, project an ordered random SD's finite total
states through its block's certified SD multipliers. An unrelated scaled
fixed predictor leaves the SD unchanged. Preserve the transformed draws of
a composite SD and refuse its unavailable atom law by the block's cause.
An atom table has one row per distinct joint location. Sum contributions
from different branches at the same location and retain their separate
component probabilities. Compare coordinates at full numeric precision.

Draw metadata (supports, atoms, components, undefined draws, prior densities
and their context, precomputed posterior densities and ordinates, formula
flags, linear weights, conditioning) live in one validated attribute,
`bayestools_meta` (`R/draws-metadata.R`). Read and write them only through
`.bt_meta_get()`/`.bt_meta_set()` (the public `posterior_metadata()` for
downstream packages), never as free attributes; a unit lint test enforces it.
Outer model probabilities retain original finite log odds with a compact paired
declaration. Exact raw zero is structural; rounded numeric zero does not remove
a model. Model-produced component metadata requires its complete paired owner;
missing owners require recreation, never probabilities inferred from row counts.
Model/conditional contexts and ordered sources use version2; formula
states use schema2 with prior and posterior log model probabilities. Natural
prior setters invalidate their old log owner; paired setters update both.
Numerical laws that require positive normal model weights refuse through
numerical_model_probability_unavailable before natural filtering. Optional
measure_unavailable diagnostics carry only aligned model indices/log vectors
and a declared stage; they survive supported transformations and consumers.
Ordered projections without allocated rows require an existing complete atom
certificate, otherwise structural_target_law_unavailable applies. Retain the
original-fit exclusion fractions and formula gate plans they actually own;
do not infer a missing population or fabricate atom-free structure.
Complete fixed weightfunction declarations supply joint points through their
actual omega mapping; null is declared one, and continuous families stay continuous.
Fixed-allocation ordered point-total components retain their complete joint
point vectors with original eligible component frequencies. Successful scalar
certification clears only that column's superseded atoms refusal; the joint
condition and other refused measures remain.
PET/PEESE point shortcuts require the complete paired regression declaration:
equal mu plus equal bias type and point, or identically zero bias across types.
Separate raw mu/bias point equality does not certify the mapped regression law.
Numeric owner multipliers consumed by an additive split are removed before
recursive mixture, Cauchy, or grid-recipe reuse. Genuine state products remain.
Formula laws recursively strip child multiplier attributes and reattach only
the compiler-owned top-level declaration; raw coefficient recipes remain raw.
Shared states retain one owner. Unsupported ratios/products keep corrected
numeric draws and explicit measure_unavailable entries, checked before every
stale law/atom/support fallback. Bounded component certificates use declarations
and actual original eligible joint gate frequencies, with exact posterior model
probabilities, never prior component weights or finite allocated counts. Unknown
component supports stay NULL/non-exact and preserve pooled posterior KDE when
valid. linear_weight_space distinguishes coefficient recipes from fitted
formula_contribution rows; those rows never pass through C/A again.
Folding a numeric or point multiplier into a finite nonzero row weight must
retain a representable nonzero scale. Lost range makes prior/atom/support
measures explicitly unavailable with numerical-scale provenance; it never
declares a zero atom or replays the failed fold through a grid fallback.
Producers of the `condition` field set its logical `averaged` element
(unconditional draws), which consumers read instead of comparing condition
keys with a literal.
Posterior atoms come only from the `atoms` field; a precomputed posterior
density describes only the continuous part and carries no point masses. The
optional named scalar `marginals` cover every column position and take precedence
in scalar extraction; they never imply a joint atom. Ordered projections derive
them from finite coefficient tensors and declared total/component states,
including zero and full-simplex identities. Semantic point-state values equal
their locations exactly. Inclusion uses the declared total event, while primitive
allocations remain defined on zero-total draws; absent model allocations are
undefined. One row-subsetting helper preserves retained source alignment.
The component of a draw has one encoding: `component` indexes the declared
component list, with `component_source` the list it indexes (`"model"`: the
models of a `mix_posteriors()` ensemble,
`"mixture"` or `"spike_and_slab"`: the components of the prior, whose slab and
spike positions come from its `components` attribute); an ordered total's
component is `ordered_total_component`. Draws without a mixture carry no
component and form one component. Metadata build failures propagate (never
caught into missing metadata and a silently different estimator); metadata
are absent only by explicit rules (e.g. no linear support for the mixed
draws of a log-intercept term, or for columns outside the prior-density
context). With log-intercept formula scaling the unscaled
intercept is exp(M[intercept, ] L), L the fitted coefficients with the log of
the fitted intercept, so prior-density contexts accept a combination with the
unscaled intercept only through its log (a `log` source transformation, whose
weights M maps onto the fitted coefficients), and the simple marginal
posterior of the unscaled intercept takes its prior density, support and
component supports from the exp of that log (support algebra maps the log
source's support). Formula marginal posteriors of log-scale linear
predictors, whose rows are linear in L, derive their supports, components and
declared atoms through the same log source (atom locations of a point
intercept enter as their log), also for unscaled (`transform_scaled`)
coefficients; their `joint_prior_transformation` marks that their linear
weights act on the log of the intercept. `Ops`/`Math` group generics, `c()`,
`as.numeric()` and subsetting of draws return plain numerics without
metadata; consumers that need the metadata stop on plain draws, and
producers that transform draws transform their metadata explicitly
(`posterior_transform()`, which `marginal_posterior(transformation = )`
applies to the untransformed marginal posterior: strictly monotone maps only;
supports and atoms mapped, prior densities rebuilt with the transformation as
output transformation or transformed on top of their recorded provenance,
stored posterior densities and ordinates changed by the Jacobian, and the
transformation appended to the label parts, whose relation to the term is
their first `transformation` element). The container of draws records a
fingerprint of the values it describes (length, missing count, and two
sums); reading or setting the metadata of draws whose values changed while
their attributes were kept (`x[] <- `, `x[i] <- `, `pmin()`) stops with class
`BayesTools_stale_metadata`, so a producer that replaces values under an
existing container rebuilds it (`.bt_meta_refresh()`) and then transforms
or removes the fields that no longer apply. The fingerprint is computed in one
native pass per read or update, or by an R evaluator of the same definition
when the native routines are not loaded (the package loads without its DLL
when JAGS cannot be located, and metadata never need JAGS); the package
retains no draws between calls.
Subsetting a list of mixed posteriors with `[` keeps the list's container,
with the prior densities of the kept elements.

- When continuous components have different supports, estimate the ordinate
  per component (boundary-reflected on its own support, zero when that
  support excludes the null, the one-sided limit on a bound) and mix by the
  components' shares of the continuous draws. A single continuous component,
  or several with one exact support, keep the pooled estimate, reflected at
  that support when the draws declare no exact interval support of their own
  (the unconditional support of a mixture with an atom is not an interval).
  Unavailable or inexact component supports keep the pooled estimate with the
  support of the draws.
- A null outside the continuous draws gives the finite kernel-tail value with
  the warning of 0.3.0 that the density ratio is likely to be overestimated,
  once per parameter or level, emitted without a label.
  A kernel sum below the representable range retains numerical zero and its
  boundary-valued Bayes factor; no floor is added.
- A declared posterior point mass at the null leaves the ratio undefined:
  level lists and marginal inference return `NA` with the reason in the
  `"warnings"` attribute and compute the other levels; a scalar call stops
  with `BayesTools_posterior_point_mass_at_null` (also
  `BayesTools_hypothesis_ordinate`).

## Numerical Evidence

Ordered expression totals refuse nonzero linear range and distribution requests
with the existing formula-measure condition and ordered-expression diagnostics.
Exact zero allocation projections remain point masses. Factor marginal weights
and their prior context remain available independently of scalar-law availability.

Priors with `expression()` parameters (expression points and containers, the
components of mixtures and spike-and-slab priors, and the totals of ordered
priors) have no R-side prior law. The linear-combination builders never read
their numeric parameters: a source with a nonzero weight, or the `multiply_by`
owner of one, whose prior `.bt_prior_has_expression()` finds an expression makes
the density unavailable with the measure cause `expression_prior_law_unavailable`
(`.prior_linear_combination_density()` raises the typed
`BayesTools_formula_measure_unavailable` condition; `.prior_density_route_linear()`
returns an unknown route). An ordered prior whose share of the combination is
structurally zero stays the point 0. Only the prior density is unavailable: draws,
support and atoms keep their declarations, except on the routes that build them
from the contributing priors (formula marginals, `transform_scaled`), where the
atoms and the support carry their own `unsupported_contribution_measure` marks.
`parameter_prior_density()` returns
`NULL` and `parameter_mixed_posterior()` its draws and atoms without a density,
`marginal_posterior()` and `posterior_transform()` mark the `prior_density` of
the draws with the cause, and `plot_posterior(prior = TRUE)` draws the posterior
without the prior curve and warns with `BayesTools_prior_curve_unavailable`
unless the atoms or support of the element are unavailable. The spike-at-zero
detectors of the summary tables compare numeric locations only.

Scalar deterministic region producers retain authoritative backend log masses
only for already accepted positive natural masses, including subnormals.
Scalar affine structural routes carry the same truncation-aware backend logs
through their result and hypothesis consumers. Mixture/row log sums use only
component-provided logs; natural quadrature logs are not backend-exact.
Region-odds and transitive ratios share those logs; natural zero/nonfinite
availability and Monte Carlo errors stay unchanged. An implicit rounded-one
region is valid only when its independently evaluated complement is positive.
Measure diagnostics also accept the narrow existing typed ordered-expression
condition with call NULL; arbitrary conditions remain invalid metadata.

Conditional-Normal and scale-product ordinate leaves alone may supply log
callbacks. Their quadrature coordinates keep physical pieces/endpoints and
budget ownership, selecting finite log-magnitude transport only when initial
mapped nodes preserve interior correspondence. Narrow unresolved log geometry
preselects checked power-of-two affine transport, carrying its log Jacobian
before exponentiation; a failed wide piece never retries an affine route.
One-sided infinite transport uses the physical anchor's
power-of-two scale and combines the full log Jacobian before exponentiation.
Required range/collapse loss is a typed numerical refusal, distinct from a
certified support-zero kernel and a regular final subnormal ordinate.
Region inverses keep genuine endpoints and strict/inclusive atom events, refusing
finite endpoint loss or collapse. Translate only known numerical conditions at
the hypothesis-region boundary so valid sibling rows retain their diagnostics.

Use distribution-library references, analytic identities, or independently
derived results. Cover interior values, exact support boundaries, outside-
support values, invalid parameters, transformations, mixtures, and meaningful
extreme tails. Test identities such as CDF/CCDF complementarity and
quantile/CDF inversion only where they are mathematically defined.

For prior changes, run `unit` first and `visual` when plots change. Add `fit`
and `fixture` when generated JAGS syntax, initialization, monitoring, marginal
likelihoods, or cached fitted objects can change.

Whole-factor hypothesis tables retain each level: known ordinate and prior-region
availability errors become NA with their original reason, while scalar/indexed
calls and invalid metadata remain strict. Prior-region leaves share
`BayesTools_hypothesis_region`; deterministic provenance is mandatory for
regions. Opted-in point/marginal tables may report a known inexact ordinate as
NA. Numerical refusal criteria, messages and budgets stay unchanged.


Affine hypothesis arithmetic keeps a checked numerator/divisor; point readers
estimate the unshifted linear part at the translated null and report heights in
the requested quantity units. Structural constants reach declared eligibility
before density estimation. Unknown grammar returns no route; supported numeric
loss raises the narrow hypothesis numerical leaf under the ordinate or region
and numerical families. Shared log-ratio screening uses the scalar relative
1e-4 source as an absolute log budget; it is an operand-resolution heuristic.
Live BayesTools_BF carriers bind canonical BF10 logs to values/direction/rows;
plain replacement, Ops and Math invalidate them, and exports omit the carrier.
Printing a carrier shows its values, warnings and bound operators, and printing
an `ensemble_inference()` element hides only the logarithmic bookkeeping
attributes, as 0.3.0 printed them.
Deterministic scalar affine/Boolean region routes precede prior draws and carry
one actual numerical result into MC variance and prior_numerical_diagnostics.
BF_error stays MC-only. Formula measure refusals have an explicit declared-cause
allow-list; missing targets/sources/priors/context and program failures propagate.
Moment constructor acceptance includes finite positive tau whose derived mode
remains finite despite an overflowing intermediate product; a positive supplied
mode can still fail because its derived tau loses representable range.
Nonlocal JAGS initialization requires an actual finite usable normalized log
density and rejects the excluded location. Preserve the ordinary bounded R
sampling and quantile sign boundary and its RNG consumption; never redraw an
unusable start. Live BF named slices align every row carrier by visible vector
indexing, and both replacement operators invalidate ownership unconditionally.

## Applied R-squared coefficient laws

For a single projection of a budget term with a simple independent scale,
the scalar law carries the multiplier prior after conditioning on gates.
Integrate the symmetric declared density at `x / abs(s)` with Jacobian
`1 / abs(s)`, and its upper tail without the Jacobian. Classify the origin
from the two limits and inverse moments. A closed term retains its zero
mass. Only plotted curves may use the checked standardized density spline.
See the [independent Gaussian reference](../../../research/glmmBMA-upstream/applied-hypotheses/README.md)
for direct evidence integration, the nonzero point Jacobian, and a
conditional Monte Carlo comparison with KDE.
