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
- `design.R` records fitted axes and coefficient maps. `regression.R` uses that design for compilation and prediction.
- `model.R` binds coordinate IDs and shared gates. `engine.R` runs JAGS and records the chain states needed for extension.
- `samples.R` records the source, ordered occurrences, events, weights and structural masks for each projection. A weighted ensemble samples all coordinates together.
- `linear.R` derives the prior of a linear contrast after cancellation and evaluates Gaussian-kernel and region tests.

- `covariance.R` defines random coefficient axes, variance shares and correlation coordinates. The same expressions drive the JAGS graph and R evaluation.
- `structured-laws.R` resolves ordered increments and regularized groups. `structured-bridge.R` maps independent prior coordinates to the corresponding physical coefficients.
- `bridge.R` and `ordinates.R` evaluate marginal evidence and point densities. They require the likelihood of the declared target.

## Verification

Run the installed testthat suite first. The model scripts in `tests/scenarios/rewrite` run from the package root. For the independent reference comparisons install ape, bain, BayesFactor, lme4, metadat, metafor and nlme. They cover the nineteen historical analysis families, including Gaussian and count mixed models, ordered predictors, shrinkage, constrained hypotheses and phylogenetic covariance. Each script specifies the estimand and comparison. Some use model-specific JAGS equations. Those equations do not imply a general high-level model builder.

This is a breaking development branch. Historical fits require their original software. Other downstream packages, vignettes and prior-version snapshots have separate migration and release work.
