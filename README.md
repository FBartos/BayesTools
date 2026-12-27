# BayesTools · independent rewrite

This is a development package. Install it before the matched RoBMA branch.
It has no dependency on another build of BayesTools or its native module.
Use a separate library with JAGS 5 and rjags 5-5 or later.

```r
library(BayesTools)
d <- data.frame(x = c(2, 4, 6), y = c(.1, .2, .4))
X <- bt_design(~x, d)
p <- prior("normal", list(0, 1))
m <- bt_regression(X, "for(i in 1:N){ y[i] ~ dnorm(eta[i], 4) }",
  data = list(y = d$y), priors = list(mu_intercept = p, mu_x = p),
  nulls = list(mu_x = prior("point", list(0))))
fit <- bt_fit(m, chains = 2L, sample = 1000L, seed = 35L)
bt_formula_at(fit, data.frame(x = c(3, 5)))
bt_samples(fit$population, c("mu_intercept", "mu_x"), event = "x")
```

## Implementation

- `laws.R` defines scalar priors, normalization and JAGS syntax.
- `design.R` records fitted axes and coefficient maps. The R coding mode records term-specific indicator and contrast columns. Prediction uses the stored basis even when a new dataset lacks some levels.
- `regression.R` binds shared coordinates once. A location coefficient can also provide a scale. A centered group mean can expose its standardized innovation. Both operations preserve the physical coordinates needed for bridge sampling.
- `model.R` binds coordinate IDs and shared gates. `engine.R` runs JAGS and records the chain states needed for extension. Parallel chains run in threads, each with its own JAGS model. Optional acceleration data can be removed with `bt_drop_module_cache()` without changing the posterior.
- `samples.R` records the source, ordered occurrences, events, weights and structural masks for each projection. A weighted ensemble samples all coordinates together.
- `linear.R` derives the prior of a linear contrast after cancellation and evaluates Gaussian-kernel and region tests.

- `covariance.R` defines random coefficient axes, variance shares and correlation coordinates. The same expressions drive the JAGS graph and R evaluation.
- `structured-laws.R` resolves ordered increments and regularized groups. `structured-bridge.R` maps independent prior coordinates to the corresponding physical coefficients.
- `bt_bridge()` fits the Gaussian proposal on a separate part of each chain and estimates evidence on the remaining draws. The normal and Warp-III solvers, uncertainty estimates and comparison methods run in BayesTools. Declared JAGS models use a private compiled likelihood automatically. Transformed and structured priors can replay the original predictor and observations against supplied physical coefficients. Alternative integration targets use explicit callbacks.
- The JAGS module uses graph declarations for gated and directional updates, finite probabilities and R-squared orbit proposals. Domain packages can request joint Gaussian updates and delayed corrections through the same engine.

## Verification

Run the installed testthat suite first. The model scripts in `tests/scenarios/rewrite` run from the package root. For the independent reference comparisons install ape, bain, BayesFactor, lme4, metadat, metafor and nlme. They cover the nineteen historical analysis families, including Gaussian and count mixed models, ordered predictors, shrinkage, constrained hypotheses and phylogenetic covariance. Each script specifies the estimand and comparison. Some use model-specific JAGS equations. Those equations do not imply a general high-level model builder.

This is a breaking development branch. Historical fits require their original software. Other downstream packages, vignettes and prior-version snapshots have separate migration and release work.

## Working with the matched packages

- Use `bt_draws()` for an original set of aligned chains. Bind per-model
  masses with `bt_ensemble()`, then select a shared population with
  `bt_samples()`. Conditioning happens before display resampling.
  `bt_summary()` uses the full row probabilities directly.
- A fitted JAGS model supplies its own normalized prior and can use
  `bt_bridge()`. For a different sampler, `bt_bridge_draws()` takes exact
  joint log scores in the supplied continuous coordinates. Include every
  change of variables up to that boundary.
- Model inclusion is a declared event. Use `bt_mixture()` for different
  laws within an inclusion state, including point alternatives.
- `bt_prepare_plot()` and `bt_draw_plot()` dispatch on the model and
  panel respectively. Load the domain package when rendering a saved
  panel in a new R process.
