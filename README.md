# BayesTools · independent rewrite

This is a development package. It depends on R, rjags, coda and digest.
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

The first release target includes many more laws, mixed models, prior transformations, diagnostics, evidence and downstream consumers. This build cannot replace the released package. Historical fits require their original software.

## Verification

Run the installed testthat suite and `tests/scenarios/rewrite/linear.R`. The latter runs the eight ToothGrowth models using the original controls and independently integrates out coefficients and residual SD. Earlier scenarios, figures and vignettes are retained as migration references. They are outside the installed runtime and are not counted as passing tests.
