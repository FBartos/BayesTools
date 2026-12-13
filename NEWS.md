# development version
### Breaking changes
- New model, joint sample and quantity interfaces require refitting older models.
- Ensemble plots and interpretation now use `plot_ensemble_models()` and `interpret_ensemble()`.
- A fixed-effect or random-effect interaction whose lower-order term is omitted keeps its factor's declared contrast instead of one coefficient per level (`~ g + g:x`, `us(1 + g + g:x | id)`)
- An independent prior on an interaction codes all its factors by level also when they have main effects (`~ g * h`)
- `hypothesis_BF()` on a fitted model tests each quantity within its inclusion event by default (`conditional = TRUE`) and names the event and its posterior probability under the table; `conditional = FALSE` gives the model-averaged statement, and the warning about tests on the full ensemble is removed
- The conditional marginal means of `as_marginal_inference()` with the rule `"OR"` equal the averaged ones for levels with a contributing parameter that has no null component
- `prior_R2()` budgets whose models can lack some terms (inclusion gates, a spike-and-slab total, terms a formula lacks or excludes) keep the prior of the full model in every model by default (`gate_action = "remove"`)
- `prior_R2()` places `gate_action` and `dilution` before `model`; pass `model =` by name
- `R2_model()` places `weights` before `contrast`; pass `contrast =` by name
- `plot_model_probabilities()` draws the dotted separators between models only with `separator_probability`, around the models with at least that probability
- `prior()` refuses a truncation that keeps less than 1e-8 of the mass of a continuous prior, and so does `JAGS_formula()` for a structured correlation prior restricted to its valid range

### Features
- `bt_bias_plot_data()` prepares weightfunction and PET-PEESE curves from fitted draws
- Shared model generics include `summary_models()`, `interpret()`, `log_lik()`, `marginal_means()`, `plot_models()`, `plot_diagnostic()`, `dffits()`, `add_marglik()`, `add_loo()` and `add_waic()`
- `parameter_catalog()` and `hypothesis_BF()` expose the R² allocated to a term, its fixed and random parts, and individual random-effect blocks
- `JAGS_evaluate_formula()` and `JAGS_predict_formula()` use less memory for fixed effects and fitted random-effect groups
- Hypotheses about scalar R² budget coefficients use their marginal prior distributions for regions and point densities
- `prior_g()` gives continuous formula terms a shared g prior with optional inclusion gates and `prior_hyper_g()` supports hyper-g mixing
- `JAGS_formula()` accepts `log(x)`, `I(x^2)` and fixed-effect `poly()` terms and reuses the fitted polynomial basis for prediction
- `parameter_prior_density()` and `hypothesis_BF()` support coefficients with random slopes and the SDs and variances allocated by an R² budget
- `hypothesis_parse()` reports prior dependencies per statement when given a fit, and random-effect selectors accept `sd(x | g)` and `cor(1, x | g)`
- `plot_model_probabilities()` marks the boundaries between models with short axis ticks (`model_ticks`)
- Mean-difference and orthonormal priors are available for interactions whose lower-order term is omitted
- `attr(formula, "coding") <- "R"` codes the factors of the fixed-effect terms and random-coefficient blocks of a formula as `stats::model.matrix()` does
- `prior_R2()` gains `gate_action`: `"redistribute"` divides the shares of the terms a model lacks among its terms, as before
- `R2{full}` summarizes the R-squared of the full model of a `prior_R2()` budget under `gate_action = "remove"`; it is not part of the default convergence checks
- `hypothesis_BF()`, `parameter_prior_density()` and prior plots support the realized R-squared `R2{total}` of a `prior_R2()` budget whose terms can be closed or are absent
- `prior_R2()` gains `dilution`, which weights inclusion by design redundancy and supports more than 12 gates
- `formula_inclusion()` gates whole formula terms and applies dilution jointly with ordinary and R-squared inclusion priors
- `JAGS_estimates_table()` records per-chain inclusion frequencies and transitions for diluted budgets
- `prior_R2(random = R2_random())` allocates variance to random effects and supports separate inclusion gates for fixed effects, random intercepts and random slopes
- `R2_model(weights = )` counts a row of weight w as w observations for `prior_R2()` budgets and predictor standardization
- `R2_random()` supports structured random effects (`cs()`, `hcs()`, `ar1()`, `har()` and `car()`) and known group covariances
- `prior_R2(total = parameter_source("tau"))` allocates the square of an SD parameter of the model that has its own prior, such as the total heterogeneity of a meta-analysis, in place of an R-squared
- `random_variance_allocation()` gains `gate_action`: `"redistribute"` divides the variance of closed components among the open ones instead of removing it
- `multiply_by` on random-effect SD priors states the prior in units of the multiplier (a number or a model parameter such as `"sigma"`)
- Catalog quantities, posterior summaries, parameter plots and hypotheses apply `multiply_by` by default. Set `apply_modifiers = FALSE` for the declared scale used by `plot_models()`
- Point hypotheses that require a stochastic multiplier's density need an explicit `density_method = "KDE"`
- Several unnamed random-effect terms on one grouping factor are named `g`, `g_1`, ... when no prior addresses a block by name
- `prior_random(parameterization = "mean_centered")` mean-centers every random-effect block that can be mean-centered, except structured blocks (`cs()`, `hcs()`, `ar1()`, `har()`), and samples the others noncentered; when an explicit mean-centering request would otherwise be refused, structured blocks follow the default like the other blocks
- `attr(prior, "init_range") <- c(lower, upper)` draws the initial values of a continuous prior initialized as one scalar node, of every coordinate of a factor prior, or of the total R-squared of a `prior_R2()` budget (on its Beta `total`), from that range
- `JAGS_fit()` reports whether a failed fit could not be compiled, initialized or sampled, and names the remedies for a fit that cannot start
- `hypothesis_BF_model()` takes `conditional` for marginal means: a statement may compare a point with a region, a call may mix point and region statements, and a combination of levels such as `g[a] = g[b]` is conditioned on the terms that contribute to it
- `hypothesis_BF()` accepts statements with more than two hypotheses, such as `"mu < 0 vs mu = 0 vs mu > 0"`, testing each against the others; `include_pairwise = TRUE` adds the pairwise Bayes factors, and `hypothesis_parse()` reads such statements as the two-sided statements they are evaluated with
- `hypothesis_BF()` tests statements on several levels of a factor term of a `prior_R2()` budget, such as `f[b] > f[c]`, as statements on one factor
- `prior_jeffreys()` adds the improper Jeffreys location and scale priors for scalar parameters and formula intercepts
- `JAGS_fit()` gains `sampler_policy`: `"default"` applies BayesTools' rules for what a call leaves undeclared, `"jags"` uses only JAGS' own samplers
- `JAGS_fit(sampler_policy = "default")` samples the full-model R-squared of a `prior_R2()` budget that can lack some of its terms under `gate_action = "remove"` with a dedicated sampler
- `sampler_blocks` of `JAGS_fit()` accepts the total of a `prior_R2()` budget with inclusion gates, a spike-and-slab total, or terms its formula lacks
- `prior_random(parameterization = )` defaults to `NULL` (no declaration, sampled as `"noncentered"`)
- `JAGS_summarize_draws()` summarizes a matrix of posterior draws with the estimates and MCMC diagnostics of the estimates tables
- `JAGS_formula_design_matrix()` returns the design matrix of the fixed-effect terms or of a random-effect block of a fitted formula for given data, on the fitted or the original scale of standardized predictors
- `JAGS_formula_group_effects()` returns the posterior draws of the group-level effects of a random-effect block of a fitted formula, on the original or the fitted scale of standardized predictors

### Fixes
- `prior_R2()` refuses a predictor whose values are all equal also when the mean of its column rounds away from that value (many rows, or macOS on Apple silicon)
- `sampler_blocks` of `JAGS_fit()` refuses the total of a `prior_R2()` budget with more than 0.01% of its prior mass at either endpoint where a double rounds it to zero or one instead of truncating that mass
- `plot_model_probabilities()` draws plots with thousands of models quickly on the Windows graphics device
- The latent slab variable of a spike-and-slab prior whose gate can close is not part of the default convergence checks when the model uses it only through the gate (refit saved models)
- A point prior at zero or `prior_none()` is accepted on factor terms and leaves the coding of the other terms unchanged
- Logical predictors coded by a contrast use `FALSE` = 0 and `TRUE` = 1 whatever `options(contrasts)` (a logical interaction in a random-effect block keeps its two level columns); saved fits keep the coding they recorded
- `prior_R2()` budgets with inclusion gates or a spike-and-slab total give the open terms their whole allocation when the allocation concentrations are small
- `prior_R2()` inclusion priors of gates and spike-and-slab totals whose exclusion probability is below 1e-10 are refused
- `plot_prior_list()` draws a gated `prior_R2()` term in the window that `plot()` uses for it
- `as_marginal_inference()` Bayes factors of marginals that add a `prior_R2()` term to the intercept stop with a classed condition instead of an internal error
- `as_marginal_inference()` prior densities of marginals with a gated `prior_R2()` term keep the term's atom at zero
- Printed `prior_R2()` terms are marked as gated only where a gate or the spike can close them
- A printed spike-and-slab `prior_R2()` total gives its Beta law as the law given that the budget is included
- Original-scale prior densities, inclusion states, and atoms of allocated random-effect SDs and variances that rescale their fitted SD (refit saved models)
- A `multiply_by` attribute on a random-effect correlation, allocation weight or inclusion prior, or prior component is refused instead of ignored; saved fits replay as fitted
- Prior densities and probabilities of `prior_ordered()` levels whose allocation concentrations give Beta shares with shapes that sum to 2 only up to rounding (e.g., `c(0.4, 1.6)`)
- Prior densities, inclusion states, and atoms of random-effect SDs, variances, totals, and variance shares allocated from an external scalar SD source with a nonnegative prior
- Prior densities of random-effect SDs, variances, and allocation totals do not apply a `multiply_by` attribute that the model ignored (saved fits, external SD sources)
- Prior densities of random-effect SDs, variances, totals, and common SDs of nested variance allocations: exact for two levels, including ordinates and point hypotheses; corrected plotting density beyond
- `random_block(contrasts = )` may name only some of the block's factors; the others are coded as without the argument
- A numeric `multiply_by` of a fixed-effect term is written to the model with a decimal point whatever `options(OutDec)`
- Original-scale coefficients of formulas without an intercept whose factor is coded by level indicators (`~ 0 + g + x`, `~ 0 + g * x`) put the centering shift into the level coefficients instead of an intercept (refit saved models)
- `hypothesis_BF()` region tests of factor levels whose coefficients have `multiply_by` no longer need draws of the multiplier's prior (e.g., a residual SD whose prior cannot be sampled); a prior density whose numerical range is not finite refuses with a classed condition naming the prior
- Fitted-scale requests (`transform_scaled = FALSE`, `mix_posteriors()`) work for fits whose original-scale conversion is unavailable: `as_mixed_posteriors()`, `hypothesis_BF()`, `hypothesis_BF_model()`, `hypothesis_quantities()`, and `as_marginal_inference()` no longer stop
- Original-scale correlations of random-effect blocks whose SDs come from an external SD source, such as a scale formula on the block, are converted instead of reported on the fitted scale (refit saved models)
- A random-effect block that cannot be converted to the original scale is named in the condition (fields `blocks` and `terms`) and its message
- The lines under a `hypothesis_BF()` table (inclusion event, defined draws, density-backend warnings) name the tested quantity as the statement writes it
- A warning that applies to several rows of a printed table is printed once
- The column names of `car()` random-effect blocks are written with a decimal point whatever `options(OutDec)`, and fits saved under another decimal mark predict and bridge sample
- Numeric constants of `expression()` priors and formula expressions are written to the model as text that reads back as the doubles they hold, with integer literals (`2L`) as numbers and a decimal point whatever `options(OutDec)`
- Expression point priors are evaluated in R with the numeric constants the fit used
- `JAGS_bridgesampling()` and `JAGS_bridgesampling_posterior()` name the priors with parameter expressions they cannot evaluate
- A spike-and-slab prior whose inclusion prior is a Bernoulli with probability 0 or 1 is read as the spike or the slab alone, as a point inclusion is; an external R-squared total with a Bernoulli inclusion of probability 1 is no longer refused
- `JAGS_fit()` refuses a `prior_list` or `data` entry or a node of the model syntax named like an internal node that its formulas or priors generate
- A non-finite constant (`Inf`, `NA`, `NaN`) in an `expression()` prior parameter stops before the model is fitted instead of being read as a node of that name
- Prior densities of allocated random-effect SDs and variances (one share or two), `multiply_by` products, and `prior_ordered()` levels when the scale or total prior is truncated
- Prior densities, stored and plotted densities, point hypotheses, and region probabilities next to the end of the support of random-effect SDs and variances allocated from a point scale prior
- `mix_posteriors()` mixes formula coefficients when a model without the formula has prior weight zero or is removed by `on_failure = "drop"`
- `JAGS_fit()` accepts a random-effect SD source that is a node of another formula or a parameter shared by the random effects of several formulas
- A random-effect block refuses a predictor named `intercept`, as fixed-effect terms do
- CAR distances, mean-centering weights and the constants of `prior_ordered()` priors are written to the model as text that reads back as the doubles they hold
- A `multiply_by` expression on a fixed-term prior multiplies the whole term in the model (refit models that used one); functions that would evaluate it in R refuse it
- A fixed-term `multiply_by` given as the text of a number (`"2"`) is that number
- A `multiply_by` on a prior nested in a term's prior (a mixture component, the slab or inclusion prior of a spike-and-slab prior, the total or allocation of an ordered prior) or on a `prior_regularized()` declaration is refused instead of being ignored
- `JAGS_fit()` refuses a random-effect SD source (`random_sd_source()`) whose declared prior admits negative values, also for a node that a prior generates, instead of reporting negative SDs
- A block whose SD multiplier can be exactly zero is compiled noncentered under the mean-centering default and refused when mean-centering is requested explicitly
- `JAGS_formula_draws()` evaluates `cs()`, `hcs()`, `ar1()`, `har()`, and `car()` blocks with the latent layout (dense or group-local) their draws were sampled with, evaluates carried draws with their fitted SD callbacks, and refuses inputs or draws of another layout, covariance structure, grouping variable, SD source, fixed correlation, or group covariance, and data other than the fitted rows for SDs read per row
- `JAGS_formula_draws()` refuses to rebuild the draws of a `prior_R2()` budget from data, weights, or a term order that change the budget
- The stored density grid of prior densities of allocated random-effect SDs and variances with one or two shares (or three that reduce to fewer) holds their exact heights (`density$y * density$mass`) instead of heights rescaled by the grid's rectangle sum; one- or two-share grids mapped by `posterior_transform()` are renormalized for plotting, and grids of three or more unreduced shares remain plotting approximations
- Prior density ordinates and point hypotheses at an end of the support, or at the image of a truncation bound, of allocated random-effect SDs and variances and of ordered factor levels (e.g. 1 and 2 under a `U(1, 2)` scale) use the one-sided limit of the density instead of being refused; the variance of a single allocated share at 0 remains refused
- Prior density ordinates and point hypotheses read a value within `1e-10` relative of an end of the support of any prior, or of the image of a truncation bound, as that end; ends of inner pieces of a transformed prior are matched in the units of its source
- `Savage_Dickey_BF()` and `hypothesis_BF()` evaluate a point hypothesis that the prior reads as an end of the support by the posterior density at that end, also on draws from `posterior_transform()`, instead of returning `Inf`
- `posterior_transform()` maps the prior density grid of nested variance allocations with three or more unreduced shares that is infinite at a bound point by point instead of refusing it or overstating its area, and refuses a transformation whose derivative is 0 or not finite at that bound (such as the square of an SD at 0) with a remedy
- Prior density ordinates and point hypotheses where the density of an allocated random-effect SD or variance jumps between gate states or point multipliers are refused, naming both one-sided limits, and a continuous junction between them uses their common limit, instead of a value that combined both sides
- `parameter_prior_density()` returns the prior of the variance proportions of a gated allocation whose scale prior is a point at zero
- Plotted prior densities that are infinite at a bound of their support, and allocated random-effect variances of one share next to 0, draw the area next to the bound with its probability instead of overstating it
- Plotted prior densities of random-effect SDs and variances of nested allocations with three or more shares stay inside their support and reach their upper tail

# version 0.5.0
### Breaking changes
- Rebuild previously saved parameter catalogs and selections from the fitted object to record the predictor scale
- Recreate saved ordered mixed posteriors with a Bernoulli total from the fitted models to recover their component and atom probabilities
- Saved fits with an earlier parameter-map schema must be refitted for use with schema 26
- BayesTools requires JAGS 5.0.0 or later and rjags 5-5 or later. Thanks to [Matt Denwood](https://github.com/FBartos/BayesTools/pull/87) for the patch to obtain JAGS compiler flags directly from rjags, and to [Martyn Plummer](https://github.com/FBartos/RoBMA/pull/80) for the JAGS 5 C++ API guidance applied to the native module.
- `JAGS_fit()` returns a `BayesTools_fit` with coda methods on success and the error condition if initial fitting fails. Use `JAGS_extend()` to continue a fit
- `hypothesis_BF()` and `hypothesis_BF_model()` replace `columns` with `include_densities`, `include_probabilities`, and `include_method`; the `prior` and `posterior` columns are replaced by point densities and region probabilities, the kernel-density method is reported as `"Savage-Dickey (KDE)"`, and table labels keep the notation of the hypothesis, with a constant on the right of a single relation
- hypothesis statements cannot contain `#` comments
- a mixture of publication-bias priors must be named `bias` in the prior list
- removes `allow_not_assessable` from `autofit_control` of `JAGS_fit()` and `JAGS_extend()`; `JAGS_check_convergence()` keeps the argument
- automatic fitting stops once every diagnostic that can be assessed meets its criterion and, with `silent = FALSE`, warns about the diagnostics that cannot be assessed, instead of extending until `max_time` or `max_extend`
- `JAGS_fit()` counts `adapt` and `burnin` at the fit's thinning like `sample` (as does `JAGS_extend()` for `adapt`), so fits with `thin` above 1 run `thin` times as many burn-in iterations and, where a sampler adapts, adaptation iterations, and their draws can differ from earlier versions

### Features
- Random-effect summaries report fitted coefficient variance shares for slope blocks and variance multipliers for level-specific heterogeneity
- `parameter_declared_prior()` returns the scalar prior of a selected random-effect SD or correlation
- `transformed_prior_density()` returns the coefficient prior or factor-level marginals used by `plot_transformed_prior()`
- `parameter_diagnostic_owner()` resolves the mixture indicator owner for a selected random-effect SD, variance or correlation
- JASP progress updates retain the requested draw count and reuse adapted samplers throughout a fit
- `plot_model_probabilities()` displays posterior model probabilities and model states in a matrix with legends on any side
- `plot_posterior()` and `plot_marginal()` can select factor levels by name and draw a separate plot for each selected level; `posterior_factor_columns()` lists the plotted columns of a factor
- `hypothesis_BF()` accepts interval hypotheses such as `"-0.1 <= mu <= 0.1"` and explicit comparisons with `unconstrained`
- Selection contexts support observation-level publication-bias exemptions
- `prior_regularized()` adds ridge, lasso and horseshoe priors with joint shrinkage for centered factors
- `prior()` gains the Laplace distribution
- `JAGS_diagnostics_trace()` gains `statistic` and `batch_size` to trace batched inclusion probabilities, mixture-component probabilities, and switching rates
- `JAGS_extend()` gains `adapt` to set the adaptation of one extension, which by default is the fit's `adapt` instead of runjags' 1000 iterations; fits record their adaptation settings in the `adaptation` attribute
- `JAGS_fit()` can declare publication-bias mixture branches to a gated sampler (`sampler_gates`) and blocks of priors to a factor slice sampler (`sampler_blocks`) of the BayesTools JAGS module
- `JAGS_fit()` and `JAGS_extend()` gain `runtime_report`, a callback that collects small values from every process that ran chains, parallel workers included, into the `runtime_report_values` attribute
- `prior_R2()` adds R-squared variance-budget priors for BayesTools formula terms as a beta feature
- `parameter_relationships()` and `register_parameter_relationships()` expose allocation sources and consumers
- `parameter_plot_samples()` prepares a selected catalog quantity for posterior plotting
- `JAGS_sampler_sources()` and `JAGS_mixture_sources()` identify the JAGS nodes generated by bound priors
- `JAGS_fit()` supports package-declared joint samplers and optional traces of conditional indicator probabilities
- Nested one-sided cumulative selection priors can share their common weights during fitting
- `autofit_control$sample_extend = "auto"` sizes each automatic extension from the failed convergence check
- `JAGS_fit()` checks that the chains agree at the end of burn-in, extends burn-in with `autofit`, and warns when they do not (`burnin_max_Rhat`, `burnin_extend` and `burnin_max_extend` in `autofit_control`)

### Fixes
- Random-effect draws and prior densities respect the selected predictor scale
- Random-effect SDs and variances retain their scalar prior, discrete point masses, and component bounds for mixture-density estimation
- `parameter_gate_states()` reports monitored mixture inclusion events for individual draws
- on Apple silicon, numeric constants in generated JAGS models and the values of compiled hypotheses are exact
- on Apple silicon, predictions from random effects with non-integer numeric grouping levels no longer stop with a request to refit
- chains that visit the same values equally often (such as the states of an indicator) get an R-hat of 1 instead of a missing value
- `JAGS_fit()` and `JAGS_extend()` stop in a session whose numeric locale does not use a decimal point, where JAGS read the numeric constants of a model only up to the decimal point; refit models that were fitted in such a session
- the starting value of the publication-bias indicator of mixtures with selection or p-hacking components is drawn from its prior probabilities; draws differ from earlier versions
- sampling or fitting a mixture prior whose prior weights cannot be normalized (their sum overflows or underflows) stops with an explanation
- on Windows, fits run JAGS's linear algebra on one thread, which avoids a large slowdown of models with multivariate nodes
- `chains`, `adapt`, `burnin`, `sample`, `thin`, `cores`, `burnin_extend` and `sample_extend` given within rounding of a whole number run as that number

# version 0.4.0
### Breaking changes
- requires R >= 4.3.0 and the `reformulas` package; BayesTools now compiles a JAGS module (inverse-gamma, moment, inverse-moment, and LKJ distributions) and requires JAGS 4.x (>= 4.3.0), including its headers and libraries for installation from source
- fits, mixed and marginal posteriors, marginal likelihoods, and weight-function priors created with BayesTools 0.3.0 or earlier (including RoBMA 4.0.0 models) must be refitted or recreated; post-fit functions stop on them with a `BayesTools_refit_required` error
- marginal likelihoods are `BayesTools_marglik` objects (still inheriting from `"bridge"`), and the model-averaging functions accept only these; use `JAGS_bridgesampling()` or `bridgesampling_object(logml)`
- inverse-gamma priors use the module distribution `dbt_invgamma` on the parameter itself instead of a gamma prior on `inv_<parameter>`
- removes the deprecated `transform_orthonormal` argument (use `transform_factors`) and the ineffective `seed` argument of `JAGS_extend()`; pass the arguments that followed them by name
- `check_bool()` rejects `NA` by default and `check_int()` rejects infinite values
- fixed weight-function priors require a reference weight of exactly 1, and cumulative weight-function and Dirichlet priors require concentrations of at least 0.01
- stricter inputs: finite autofit convergence thresholds, named `add_bounds`, factor priors outside formulas need `prior_factor_levels()`, formula random effects need `prior_random()`, and mean-difference or orthonormal priors on indicator-coded interaction terms (e.g., `g:x` in `~ g + g:x`) and `multiply_by` on the intercept prior or on a component of a mixture or spike-and-slab term prior (where it was ignored) are rejected, and interaction priors that are not invariant to the mean-difference or orthonormal basis of a factor (anything but zero-mean normal and zero-spike priors, or symmetric priors for two-level factors) are rejected
- `JAGS_evaluate_formula()`, `transform_scale_samples()`, and original-scale transformations require the formula design stored by `JAGS_fit()`; attach it to draws without a fit with `JAGS_formula_draws()`
- chain seeds are drawn from `seed` with R's random-number generator instead of `seed + chain`, and `mix_posteriors()` allocates draws with multinomial counts, so seeded results differ from 0.3.0; seeded functions restore the caller's random-number state instead of resetting it
- `contr.orthonormal()` and `contr.meandif()` return a closed-form (normalised Helmert) basis identical on every platform, so raw orthonormal and mean-difference coefficients differ from 0.3.0
- conditioning on an unknown parameter name is an error instead of a warning
- `Savage_Dickey_BF()` requires an exact, finite, and nonzero prior ordinate at the null hypothesis (classed errors otherwise), returns a finite Bayes factor when the null lies outside the posterior draws, and returns `NA` with the reason for levels with a posterior point mass at the null
- `JAGS_check_convergence()` and autofit classify parameters by their declared roles: constant parameters are structural, sampled parameters with constant draws fail unless `allow_not_assessable = TRUE`, and indicators are identified from their priors rather than their names
- parameter labels are rendered from structured label parts, which changes some labels: contrast coefficients that are not levels are labelled `term{j}`, interaction cells and formula prefixes are named consistently across tables, Bayes factor MC-error warnings name parameters by their table labels, and individual weight-function omegas in plots follow the order of summary tables
- `JAGS_fit()` monitors point priors
- posterior draw metadata are stored in one validated attribute (`posterior_metadata()`); arithmetic drops the metadata, values modified in place stop with `BayesTools_stale_metadata`, and posterior plots take point masses only from declared posterior atoms

### Features
- adds formula random effects via `prior_random()`, `random_block()`, and related helpers, with lme4-like syntax (independent, nested, and interacted grouping, factor random slopes, where a mean-difference or orthonormal factor term is one exchangeable unit with one SD) and diagonal, unstructured (LKJ prior), compound-symmetry, AR(1), heterogeneous, and continuous-time AR(1) covariance structures
- adds random-effect variance allocations with Dirichlet weights and optional inclusion gates (`random_variance_allocation()`), known group covariance kernels (`random_group_covariance()`), external SD sources (`random_sd_source()`), spike-and-slab and mixture priors on random-effect SDs and correlations, and noncentered, centered, or mean-centered (hierarchically centered) parameterizations
- adds predictions with random effects (`JAGS_predict_formula()`; `formula_target`, `blocks`, and `new_levels` in `JAGS_evaluate_formula()`), marginal covariance helpers, and exact marginalization of Gaussian random-effect blocks in `JAGS_bridgesampling()`
- adds random-effect summaries to estimates tables (`random_effects_summary` and related filters) on the fitted or original scale, with level-cell correlations and multiple correlations (`cor_total`) of factor terms, and `random_effects_summary_posterior()`
- adds the `RandomEffects` vignette comparing BayesTools formula random effects with lme4 and brms
- adds `prior_ordered()` for ordered-factor priors that split a total effect across level increments with fixed or Dirichlet allocations
- adds Dirichlet simplex priors and moment and inverse-moment nonlocal priors
- adds `prior_factor_levels()` for attaching factor metadata to factor priors
- adds `selection_model()` for specifying how random effects and sampling errors enter selection models, and selection helpers for downstream packages
- adds a versioned parameter map stored with each fit, with `parameter_catalog()`, `parameter_catalog_resolve()`, `parameter_draws()`, `parameter_labels()`, and `parameter_mixed_posterior()` for selecting, extracting, and labelling model quantities
- adds `JAGS_deterministic_nodes()` and `JAGS_evaluate_deterministic()` for the deterministic quantities generated in JAGS models, and `parameter_source()` for referencing existing JAGS nodes
- adds `posterior_metadata()`, metadata constructors, and `posterior_transform()` for transforming posterior draws together with their supports, atoms, and densities
- adds `parameter_prior_density()`, `prior_density_ordinate()`, and `prior_ordinate_status()` for exact prior densities and ordinates of model quantities, including random-effect SDs, variance allocations, and LKJ correlations
- adds `hypothesis_BF()` for point and region hypotheses specified as expressions (including comparisons of factor levels), with the hypothesis parser `hypothesis_parse()` and `hypothesis_linear_target()`
- `hypothesis_BF()` also tests the quantities of a fitted model by the names of its parameter catalog
- adds `hypothesis_BF_model()`, `hypothesis_provider()`, and `hypothesis_density_backend()` for downstream model classes and density methods
- adds the `density_method` argument to `Savage_Dickey_BF()`, `plot_posterior()`, and `plot_marginal()` for posterior densities precomputed by downstream packages
- adds `JAGS_formula_coefficient_transform()` and `JAGS_formula_prior_density()` for original-scale prior densities of scaled formula coefficients
- adds `JAGS_formula_draws()` for evaluating formulas on draws without a fit
- adds `runtime_setup`, `runtime_cache`, and `worker_output` to `JAGS_fit()` and `JAGS_extend()`, `jags_modules` to `JAGS_fit()`, and the parallel cluster helpers `JAGS_runtime_cluster()` and `JAGS_runtime_cluster_stop()`
- adds `monitor` and `allow_not_assessable` to `JAGS_check_convergence()` and `autofit_control`, with per-parameter convergence diagnostics
- adds `seed`, `repetitions`, `method`, `cores`, and `nonfinite` to `JAGS_bridgesampling()`, and `JAGS_marglik_priors_rows()` for row-wise prior densities
- adds `on_failure` to the model-averaging functions for models whose marginal likelihood failed
- adds `harrell_davis_quantile()`; posterior PET-PEESE bands use Harrell-Davis quantiles
- adds `as_marginal_inference(compute_BF = FALSE)`
- exports helpers used by downstream packages (Bayes factor formatting, formula scaling, random-effect grouping, and posterior metadata helpers)

### Changes
- `JAGS_estimates_table()` uses `transform_scaled` for both fixed and random effects; original-scale rows that cannot be computed are reported as `NA` with a note
- marginal likelihoods exceeding the iteration limit keep their estimate and warn
- `JAGS_extend()` recompiles the model from the stored chain states, so repeated extensions and extensions of reloaded fits are reproducible
- estimates tables identify inclusion rows from the priors instead of the row labels
- small Bayes factor bounds print as reciprocals (e.g., `<1/10000`)

### Fixes
- prior densities of linear combinations (formula levels, marginal means, original-scale coefficients, and Savage-Dickey ordinates) use exact routes where available instead of a numerical grid, which was off by up to 20% for `multiply_by` products
- `mean()` and `var()` of truncated normal priors are computed analytically; numerical integration was wrong far in the tails and for narrow truncations
- far-tail truncated normal, t, and Cauchy priors sample and invert exactly
- the Savage-Dickey posterior ordinate is the exact kernel density at the null, reflected at exact support bounds; the previous grid estimate overestimated the density of long-tailed posteriors
- original-scale transformations of formulas such as `~ g + g:x` and `~ f/x` are derived from the fitted design; formulas without an original-scale representation stop
- prior densities of monitored formula coefficients no longer apply `multiply_by` scaling
- `expression()` formula terms are included in marginal-likelihood reconstruction
- `log(intercept)` formulas in `marginal_posterior()` and `as_mixed_posteriors(transform_scaled = TRUE)`
- `marginal_posterior()` for intercept-only formulas, predictors entering only through interactions, and model averages in which a model omits a factor term
- naming of interaction coefficients without main effects (e.g., `g:x` in `~ g + g:x`)
- formulas generating duplicate JAGS node names stop with an informative error
- `plot_posterior()` bias prior overlays follow the full conditioning of the samples
- prior overlays weight spike-and-slab priors by the inclusion probability instead of 50/50
- individual omega and weight-function posterior plots with duplicate or zero-weight bias priors
- factor plot labels of interaction cells and secondary axes of mixed density plots
- `marginal_estimates_table()` reports Bayes factor warnings of scalar parameters
- `stan_estimates_table()` handles matrix-valued parameters
- p-hacking null masses no longer become negative for far-tail cut points
- `JAGS_bridgesampling()` stops on rank-deficient bridge coordinates instead of returning a meaningless estimate
- package contrasts resolve without attaching BayesTools

### Performance
- `JAGS_fit()` resolves the JAGS executable once per session (about 0.8 s faster per fit)
- prior density curves and PET-PEESE prior bands are evaluated in batches (prior band plots take seconds instead of minutes)
- `JAGS_bridgesampling()` compiles formula and prior evaluators once per call
- two-bin cumulative weight-function priors are sampled through their Beta marginal
- saved fits no longer contain the compiled rjags model
- `as_mixed_posteriors(transform_scaled = TRUE)` caches the transformed prior densities

### Development
- vignettes generate missing or outdated fitted-model caches when knitted; set `BAYESTOOLS_VIGNETTE_REFIT=false` to render without fitting
- declares `waldo` as a test dependency

# version 0.3.0
### Features
- major refactoring and speed-up of unit tests
- adds support for `__default_factor` and `__default_continuous` priors in `JAGS_formula()` - when specified in the `prior_list`, these are used as default priors for factor and continuous predictors that are not explicitly specified
- adds automatic standardization of continuous predictors via `formula_scale` parameter in `JAGS_formula()` and `JAGS_fit()` - improves MCMC sampling efficiency and numerical stability
- adds `transform_scale_samples()` function to transform posterior samples back to original scale after standardization
- adds `transform_prior_samples()` function to generate and transform prior samples using the same matrix transformation as posterior samples - enables correct visualization of priors on the original (unscaled) predictor scale, including proper handling of the intercept which depends on multiple coefficient priors
- adds `transform_scaled` argument to `plot_posterior()` for visualizing prior and posterior distributions on the original (unscaled) scale when using formula-based models with auto-scaling
- adds `exp_lin` transformation type for log-intercept unscaling in density/plotting functions: `exp(a + b * log(x))`
- adds `log(intercept)` formula attribute for specifying models of the form `log(intercept) + sum(beta_i * x_i)` - useful for parameters that must be positive (e.g., standard deviation) while keeping the intercept on the original scale. Set via `attr(formula, "log(intercept)") <- TRUE`. Supported in `JAGS_formula()`, `JAGS_evaluate_formula()`, and marginal likelihood computation
- adds advanced parameter filtering options to `runjags_estimates_table()`:
  - `remove_parameters = TRUE` to remove all non-formula parameters
  - `remove_formulas` to remove all parameters from specific formulas
  - `keep_parameters` to keep only specified parameters
  - `keep_formulas` to keep only parameters from specified formulas
  - when `bias` is specified in `remove_parameters` or `keep_parameters`, the corresponding bias-related parameters (`PET`, `PEESE`, `omega`, `alpha`, `pi_null`, and `phack_kind`) are automatically included based on the bias prior type
- adds `probs` argument to `runjags_estimates_table()` and `runjags_estimates_empty_table()` for custom quantiles (default: `c(0.025, 0.5, 0.975)`)
- adds `effect_direction` argument to `plot_posterior()`, `plot_prior_list()`, `lines_prior_list()`, and `geom_prior_list()` for PET-PEESE regression plots - use `"positive"` (default) for `mu + PET*se + PEESE*se^2` or `"negative"` for `mu - PET*se - PEESE*se^2`
- redesigns `prior_weightfunction()` around a unified `side`, `steps`, and `weights` specification, with `wf_cumulative()`, `wf_fixed()`, and `wf_independent()` constructors for cumulative Dirichlet, fixed, independent, and log-independent weightfunction priors
- adds p-hacking and composed selection-bias priors via `prior_phacking()`, `prior_bias()`, calibration helpers, and `selection_backend_spec()` for compiling active step/p-hacking backend parameters
- adds error % for inclusion BF calculation

### Changes
- changes quantile column names in `runjags_estimates_table()` and `stan_estimates_table()` from `lCI`/`Median`/`uCI` to numeric values (e.g., `0.025`/`0.5`/`0.975`) for consistency with ensemble summary tables
- implied prior distributions for estimated marginal means, unstandardized coefficients, and PET-PEESE no longer require prior samples 
- implied prior distributions for weightfunction weights now use analytical forms for cumulative Dirichlet, fixed, independent, and log-independent priors, including mixture and model-averaged weightfunctions where possible
- independent weightfunction priors now allow non-reference weights above one via non-negative omega-scale priors or unrestricted log-omega priors
- replaces the legacy dot-named weightfunction prior specifications with the unified weightfunction prior API and updates JAGS generation, marginal likelihood computation, posterior extraction, diagnostics, and summary tables to use the new component-local `omega` representation
- composed selection-bias priors and publication-bias mixtures now support prior sampling and explicit unsupported-operation errors for ambiguous scalar prior generics

### Fixes
- reports inclusion Bayes factors as `NA` when the prior assigns probability 0 or 1 to inclusion, while keeping finite-sample bounds for posterior inclusion probabilities of 0 or 1
- fixes incorrect ordering the printed mixture priors
- fixes formula with no intercepts coded as `0` (instead of only `-1`)
- fixes bug in `.is.wholenumber` with NAs and `na.rm = TRUE`
- fixes ggplot prior spike layers for marginal factor plots with density and point components

# version 0.2.23
### Fixes
- `JAGS_diagnostics` functions now correctly handle factor parameters nested within mixture priors

# version 0.2.22
### Fixes
- `plot_posterior()` function with spike and slab priors 

### Changes
- unifies back-end of `prior_mixture()` and `prior_spike_and_slab()` 

# version 0.2.21
### Fixes
- `JAGS_formula()` function now replaces removed missing intercept with 0 (so the model matrix remains unchanged)
-  resetting `silent = FALSE` argument in the `JAGS_fit()` function now fits the model non-silently again 

# version 0.2.20
### Features
- extending prior functions to accept `expression()` instead of a parameter, such objects can be use to create prior distributions that depend on other parameters in JAGS
- extending the formula interface of `JAGS_fit()` function to accept expressions that are appended as literal text to the generated JAGS formula 
- extending the formula interface of `JAGS_fit()` function to handle uncorrelated random effects via `(x||y)` (lme4-like) notation

### Fixes
- `JAGS_estimates_table` not printing formula prefix when only spike and slab priors are supplied 

# version 0.2.19
### Features
- adds `max_extend` option to `autofit_control` argument in `JAGS_fit()` to limit the number of iterations for the model extension
- adds JASP progress bar integration

### Fixes
- `JAGS_diagnostics_density()` plots for mixture distributions
- prior and posterior `plot_posterior()` for simple `as_mixed_posteriors` objects
- `JAGS_evaluate_formula()` for mixture and spike and slab priors
- set Bayes factors based on alternative only prior distributions to NA
- better handling of posterior samples in `.fit_to_posterior()`

# version 0.2.18
### Features
- adding `prior_mixture()` function for creating a mixture of prior distributions
- adding `as_mixed_posteriors()` and `as_marginal_inference()` functions for a single JAGS models (with spike and slab or mixture priors) to enabling tables and figures based on the corresponding output
- adding `interpret2()` function for another way of creating textual summaries without the need of inference and samples objects
- speedup and improvements to the `runjags_estimates_table()` function

### Fixes
- small fixes for expansion of the RoBMA functionality

## version 0.2.17
### Features
- adding informed prior distributions for dichotomous and time to event outcomes based on Cochrane Database of Systematic Reviews to `prior_informed()` function
- adding bridge object convenience function `bridge_object()` (fixes: https://github.com/FBartos/BayesTools/issues/28)
- adding `Na/NaN` tests for `check_` functions (fixes: https://github.com/FBartos/BayesTools/issues/26)

### Fixes
- ability to run more than 4 chains (fixes: https://github.com/FBartos/BayesTools/issues/20)

## version 0.2.16
### Features
- update an existing JAGS fit with `JAGS_extend()` function
- new element of the `autofit_control` argument in `JAGS_fit()`: `"restarts"` allows to restart model initialization up to `restarts` times in case of failure

## version 0.2.15
### Fixes
- fixing repeated print of previous prior distribution in `model_summary_table()` in case of `prior_none()`

## version 0.2.14
### Features
- adding `contrast = "meandif"` to the `prior_factor` function which generates identical prior distributions for difference between the grand mean and each factor level
- adding `contrast = "independent"` to the `prior_factor` function which generates independent identical prior distributions for each factor level
- `remove_column` function for removing columns from `BayesTools_table` objects without breaking the attributes etc...
- adding empty table functions (https://github.com/FBartos/BayesTools/issues/10)
- adding `remove_parameters` argument to `model_summary_table()`
- adding multivariate point distribution functions
- adding `point` prior distribution as option to `prior_factor` with `"meandif"` and `"orthonormal"` contrasts
- adding `marginal_posterior()` function which creates marginal prior and posterior distributions (according to a model formula specification)
- adding `Savage_Dickey_BF()` function to compute density ratio Bayes factors based on `marginal_posterior` objects
- adding `marginal_inference()` function to combine information from `marginal_posterior()` and `Savage_Dickey_BF()`
- adding `marginal_estimates_table()` function to summarize `marginal_inference()` objects
- adding `plot_marginal()` function to visualize `marginal_inference()` objects

### Changes
- `contrast = "meandif"` is now the default setting for `prior_factor` function
- depreciating `transform_orthonormal` argument in favor of more general `transform_factors` argument 
- switching `dummy` contrast/factor attributes to `treatment` for consistency (https://github.com/FBartos/BayesTools/issues/23)

### Fixes
- zero length inputs to `check_bool()`, `check_char()`, `check_real()`, `check_int()`, and `check_list()` do not throw error if `allow_NULL = TRUE`
- properly aggregating identical priors in the plotting function (previously overlying multiple spikes on top of each other when attributes did not match)
- `student-t` allowed as a prior distribution `name`
- fixing factor contrast settings in `JAGS_evaluate_formula`
- fixing spike prior transformations

## version 0.2.13
### Features
- `runjags_estimates_table()` function can now handle factor transformations 
- `plot_posterior` function can now handle factor transformations 
- ability to remove parameters from the `runjags_estimates_table()` function via the `remove_parameters` argument

### Fixes
- inability to deal with constant intercept in marglik formula calculation
- `runjags_estimates_table()` function can now remove factor spike prior distributions
- marginal likelihood calculation for factor prior distributions with spike 
- mixing samples from vector priors of length 1
- same prior distributions not always combined together properly when part of them was generated via the formula interface

## version 0.2.12
### Features
- `stan_estimates_summary()` function
- reducing dependency on runjags/rjags

### Fixes
- dealing with posterior samples from rstan
- dealing with vector posterior samples
- fixing MCMC error of SD calculation for transformed samples (previously reported 100 times lower)

## version 0.2.11
### Features
- adding Bernoulli prior distribution
- adding spike and slab type of prior distributions (without marginal likelihood computations/model-averaging capabilities)
- new vignette comparing Bayes factor computation via marginal likelihood and spike and slab priors

### Fixes
- when a transformation is applied, JAGS summary tables now produce the mean of the transformed variable (previous versions incorrectly returned transformation of the mean) 

### Changes
- runjags_XXX_table functions are now also exported as JAGS_XXX_functions for consistency with the rest of the code

## version 0.2.10
### Features
- trace, density, and autocorrelation diagnostic plots for JAGS models

## version 0.2.9
### Fixes
- dealing with NaNs in inclusion Bayes factors due to overflow with very large marginal likelihoods

## version 0.2.8
### Fixes
- dealing with point prior distributions in `JAGS_marglik_parameters_formula` function
- posterior samples dropping name in `runjags_estimates_table` function
- `ensemble_summary_table` and `ensemble_diagnostics_table` function can create table without model components

## version 0.2.7
### Features
- `JAGS_evaluate_formula` for evaluating formulas based on data and posterior samples (for creating predictions etc)  
- `JAGS_parameter_names` for transforming formula names into the JAGS syntax

## version 0.2.6
### Features
- `plot_models` implementation for factor predictors
- `format_parameter_names` for cleaning parameter names from JAGS
- `mean`, `sd`, and `var` functions now return the corresponding values for differences from the mean for the orthonormal prior distributions

### Fixes
- proper splitting of transformed posterior samples based on orthonormal contrasts in `runjags_summary_table` function (previous version crashed under other than default `fit_JAGS` settings)
- always showing name of the comparison group for treatment contrasts  in `runjags_summary_table` function
- better handling of transformed parameter names in `plot_models` function

## version 0.2.5
### Features
- `add_column` function for extending `BayesTools_table` objects without breaking the attributes etc...
- ability to suppress the formula parameter prefix in `BayesTools_table` functions with with `formula_prefix` argument

### Fixes
- allowing to pass point prior distributions for factor type predictors

## version 0.2.4
### Features
- adding possibility to multiply a (formula) prior parameter by another term (via `multiply_by` attribute passed with the prior)
- t-test example vignette

## version 0.2.3
### Fixes
- fixing error from trying to rename formula parameters in BayesTools tables when multiple parameters were nested within a component

## version 0.2.2
### Fixes
- fixing layering of prior and posterior plots in `plot_posterior` (posterior is now plotted over the prior)

## version 0.2.1
### Fixes
- fixing JAGS code for multivariate-t prior distribution

## version 0.2.0
### Changes
- ensemble inference, summary, and plot functions now extract the prior list from attribute of the fit objects (previously, the prior_list needed to be passed for each model within the model_list as the priors argument

### Features
- adding formula interface for fitting and computing marginal likelihood of JAGS models
- adding factor prior distributions (with treatment and orthonormal contrasts)

## version 0.1.4
### Fixes
- fixing DOIs in the references file
- adds marglik argument `inclusion_BF` to deal with over/underflow (Issue #9)
- better passing of BF names through the `ensemble_inference_table()` (Issue #11)

### Features
- adding logBF and BF01 options to `ensemble_summary_table` (Issue #7)

## version 0.1.3
### Features
- `prior_informed` function for creating informed prior distributions based on the past psychological and medical research

## version 0.1.2
### Fixes
- `prior.plot` can't plot "spike" with `plot_type == "ggplot"` (Issue #6)
- `MCMC error/SD` print names in BayesTools tables (Issue #8)
- `JAGS_bridgesampling_posterior` unable to add a parameter via `add_parameters`

### Features
- `interpret` function for creating textual summaries based on inference and samples objects

## version 0.1.1
### Fixes
- `plot_posterior` fails with only mu & PET samples (Issue #5)
- ordering by "probabilities" does not work in 'plot_models' (Issue #3)
- BF goes to NaN when only a single model is present in 'models_inference' (Issue #2)
- summary tables unit tests unable to deal with numerical precision
- problems with aggregating samples across multiple spikes in `plot_posterior'

### Features
- allow density.prior with range lower == upper  (Issue #4)
- moving rstan towards suggested packages

## version 0.1.0
- published on CRAN

## version 0.0.0.9010
- plotting functions for models

## version 0.0.0.9009
- plotting functions for posterior samples

## version 0.0.0.9008
- plotting functions for mixture of priors

## version 0.0.0.9007
- improvements to prior plotting functions

## version 0.0.0.9006
- ensemble and model summary tables functions

## version 0.0.0.9005
- posterior mixing functions

## version 0.0.0.9004
- model-averaging functions

## version 0.0.0.9003
- JAGS fitting related functions

## version 0.0.0.9002
- JAGS bridgesampling related functions

## version 0.0.0.9001
- JAGS model building related functions

## version 0.0.0.9000
- priors and related methods
