<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Posterior chains of a compiled model

| | |
| --- | --- |
| Function | `bt_fit()` in [R/model.R](../../R/model.R) |
| Refers to | [`.bind_fit()`](dot-bind_fit.md), [`.compile_model()`](dot-compile_model.md) |
| Referred to by | [`.compile_model()`](dot-compile_model.md), [`bt_autofit()`](bt_autofit.md), [`bt_initial()`](bt_initial.md) |
| Name also occurs in | `.bind_fit()`, `.onLoad()`, `.require_fit()`, `bt_autofit()`, `bt_drop_module_cache()` |

## Model and estimand of posterior sampling

For the prior measure $`\Pi`$ including any additional factors and
observation likelihood $`L`$, the target of each chain is

```math
P(du\mid y)=\frac{L(y\mid u)\,\Pi(du)}{\int L(y\mid v)\,\Pi(dv)}.
```

The denominator must be finite and positive. The output represents this
law through the monitored coordinates of `model`.

## Derivation

1. Supply `model$program` and `model$data` from [`.compile_model()`](dot-compile_model.md) to
   `bt_run()`. `.auxiliary_starts()` supplies defaults for latent variables
   and improper laws in `model$priors` once per owner. An improper
   auxiliary needs an explicit start under its generated JAGS node name.
2. [`.bind_fit()`](dot-bind_fit.md) retains each joint draw, including its gate states.
   `bt_refit()` extends these chains from their terminal states under
   the same target, optionally discarding the earlier rows.

## Decisions

None recorded

## Checks

`tests/testthat/test-jeffreys.R` and `tests/testthat/test-joint-design.R`
