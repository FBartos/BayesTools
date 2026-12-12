# Maintainer scenarios

Scenarios are maintainer-facing analyses of real data with locked text tables,
SVG figures, and timings. They are excluded from routine package tests and from
the built package. The framework mirrors RoBMA's `tests/scenarios/`.

Name each file `test-<scenario>.R` and run it with:

```text
Rscript tools/test-scenario.R <scenario>
```

Use `--refit` to refit wrapped models while comparing against the locked
outputs, `--update` to reuse valid fit caches and replace exercised text and
plot baselines, and `--regenerate` for both. Use `--update-timings` to accept
current timings explicitly, including slower ones. `--list` lists the
scenarios. Review all resulting Git diffs.

The project `.Rprofile` loads `test_scenarios()` for interactive sessions. It
reuses fit caches and compares without replacing text or plot baselines;
`filter` is a regular expression matched against scenario names:

```r
test_scenarios()
test_scenarios(filter = "penicillin")
test_scenarios(filter = "penicillin", refit = TRUE, update_timings = TRUE)
review_scenario_snapshots()
plot_scenario_times("penicillin", unit = "m")
plot_scenario_times(functions = c("JAGS_fit", "JAGS_bridgesampling"))
```

For a BayesTools–RStan comparison, run `test_scenarios(filter = "^regularized$")`
for Swiss fertility, or `test_scenarios(filter = "^regularized-contrasts$")` for
monthly ozone. Each prior has a BayesTools fit and a matching RStan program
in [`stan/`](stan/). Alongside the estimate table and interval plot, the
distribution plot overlays the BayesTools prior and both engines' posteriors.
The Swiss example shows the five fertility slopes. The ozone example shows the
five month deviations and the wind slope under each factor coding.

The model-comparison tables report each engine's bridge-sampled log marginal
likelihood and log Bayes factor for each prior relative to ridge on the same
data and coding. A positive log Bayes factor favors the listed prior.
The tables include approximate Monte Carlo standard errors. The two month
codings use the same coded-coefficient scale and imply different prior
widths for the month deviations, so each has its own ridge reference.
The `regularized-priors`
certification case checks the normalized Stan densities, cross-engine agreement,
and the ridge results against independent numerical integration.

### BayesFactor comparisons

The `bayesfactor` scenario includes a shared-g regression of `attitude`
ratings on complaints, learning and privileges. It compares bridge
sampling, `lmBF()` and quadrature using an orthogonal basis for the same
centred subspace. The `shared-g` certification case also checks fixed
g, hyper-g and the model probabilities of the six-covariate regression.

### Random slopes on fitted and original scales

Run `test_scenarios(filter = "^random-slope-scales$")` or step through
[`test-random-slope-scales.R`](test-random-slope-scales.R) in order. The six
sections use `lme4::sleepstudy` and keep the response in standard-deviation
units throughout.

1. A random slope for Days with no random intercept.
2. A correlated random intercept and Days slope.
3. A diagonal random intercept and Days slope.
4. An unstructured random intercept and two numeric slopes. Fit with Days and
   Late raw, with Days standardized, and with both predictors standardized.
5. A diagonal block with a numeric Days slope and a late-phase factor effect.
6. A diagonal intercept and slope with a common SD allocated across them.

The other sections fit Days raw and standardized. Each comparison pairs the
fits on the same design and reports each pair in its fitted predictor units.
lme4 is fitted directly to the raw or standardized columns for each pair.
The lme4 population intervals are 95% percentiles from 499 parametric
bootstrap refits. Correlations use the refits where both SDs are positive.
The tables also give lme4 fixed-effect standard errors. Subject 308's Days
slope uses a conditional interval at the fitted ML parameters. BayesTools
reports posterior means and 95% credible intervals. The allocation example
reuses the lme4 reference from the diagonal model.

`two-slopes-original` compares all three BayesTools fits on original units with
the direct raw-data lme4 fit. The unstructured covariance allows that comparison.
Centering changes the covariance restriction in a diagonal block and the zero
of the random contribution in a slope-only block. Their comparisons use the
lme4 fit on the matching design.
The fixed slopes agree closely between packages. The covariance estimates
have wide intervals with 18 subjects. For the partially standardized fit,
the Days–Late correlation is −0.77 at the likelihood maximum and has a
posterior median of −0.61 and mean of −0.52. The posterior mean averages over
the covariance uncertainty and reflects the LKJ and SD priors.
`partial-scale-lkj-prior` compares the fitted correlation's prior density with
the analytic three-dimensional LKJ marginal.

Minimal scenario:

```r
scenario_start("example")

testthat::test_that("Example analysis remains stable", {

  fit <- scenario_fit("fit", {
    JAGS_fit(...)
  })

  scenario_text("estimates", {
    JAGS_estimates_table(fit)
  })

  scenario_plot("posterior", {
    plot_posterior(...)
  })
})
```

When you step through a scenario directly in an interactive R console, tables
and figures appear as you run them. A changed output is saved beside its
baseline as a `.new.txt` or `.new.svg` candidate and the analysis continues.
Missing baselines are created by default in this mode. The managed scenario
runner reports snapshot differences as test failures.

- `scenario_fit()` caches a fit under the ignored `cache/` directory, keyed by
  its normalized fitting call; a changed call refits. The key covers only the
  code inside the block, not the values of objects it references, so define
  priors and other model settings inside the block (or refit). Pass a positive
  `cache_version` only when a package-internal change should invalidate an
  unchanged call. A cached BayesTools fit that the current build refuses (for
  example, an older parameter-map version) stops with an error of class
  `BayesTools_scenario_stale_cache`; refit with `--refit` or
  `test_scenarios(filter = "<scenario>", refit = TRUE)`. Bridge sampling run
  inside a fit block is timed as its `fit_marglik` phase.
- `scenario_text()` prints a visible returned value into `results/<scenario>/`.
  Changed text is stored as `<name>.new.txt` for review.
- `scenario_plot()` stores SVG baselines under `_snaps/<scenario>/` and
  requires `vdiffr`. `scenario_agreement_plot()` draws estimate-minus-reference
  differences against the reference with a band of 0.1 reference SD.
- `scenario_time()` times a block without storing its value.
- Comparisons with other software share small helpers:
  `scenario_comparison()` locks a parameter-by-parameter comparison twice,
  as the exact table of `scenario_comparison_table()` under `results/` and
  as a figure under `_snaps/` (`scenario_comparison_plot()`: each parameter
  on its own scale with its range printed, sources side by side, references
  as open diamonds and posteriors with 95% intervals); interactive runs show
  the figure and print the table only with `show_table = TRUE`.
  `scenario_comparison_table()` lists reference values (such as lme4 or
  metafor estimates, or an exact reference) and posterior summaries of draws
  (BayesTools, brms). A reference matrix can also supply interval endpoints
  (`lCI`, `uCI`) and standard errors (`SE`) alongside `estimate`. Set
  `paired = TRUE` to place each reference beside its posterior in list order.
  `scenario_draws()` selects and
  relabels draws for it, `scenario_bf_table()` and `scenario_log_bf_bridge()`
  tabulate log Bayes factors by method, and `scenario_prediction_table()`
  merges point predictions and prediction draws with their data rows.
  For RStan, `scenario_stan_model("ridge.stan")` compiles the file in
  `stan/` once and reuses it across designs in the same analysis.
  Passing `scenario_stan_version("ridge.stan")` as the fit's `cache_version`
  also refits after edits to that Stan program. Use `--refit` after changing
  data, priors, or fitting functions defined outside the fitting block.
  `scenario_gaussian_logml()` gives a reference log marginal likelihood for
  Gaussian mixed models with N(0, 1) coefficient and half-normal SD priors by
  integrating the coefficients and random effects analytically and
  importance-sampling the variance parameters.
  Scenarios that compare with brms, metafor, ape, or bain need those packages
  installed. The `bain` scenario prints the hypothesis tables from both packages
  for an intercept-only model and a formula regression on the attitude survey.
  The BayesTools fits use bain's fractional prior on the tested coefficients,
  including the prior correlation between the two regression slopes.

`scenario_text()` and `scenario_plot()` each reset the random seed to 1 before
evaluating an artifact. Text under `results/`, SVG files under `_snaps/`, and
timing baselines under `timings/<scenario>.tsv` are committed; fit caches and
`timings/<scenario>.new.tsv` (the last run) are not.

Timing comparison runs after the complete scenario file finishes. One warning
reports every call more than 25% and at least 0.5 seconds slower than its
baseline, and an unweighted mean regression across calls above 15%; calls
measured below 0.75 seconds are excluded. Missing and improved time and memory
measurements are written automatically; slower ones need `--update-timings`.
`memory_gb` is the peak of R's garbage collector and excludes external
processes such as JAGS.

An interactive `test_scenarios()` run collects all table and figure mismatches
and opens testthat's snapshot reviewer for Accept, Reject, or Skip decisions;
`review_scenario_snapshots()` reopens them. Non-interactive runs retain the
candidates and fail. Runs report locked artifacts that are no longer referenced
by a scenario and never delete them.
