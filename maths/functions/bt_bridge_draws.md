<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Evidence from external chains

| | |
| --- | --- |
| Function | `bt_bridge_draws()` in [R/bridge.R](../../R/bridge.R) |
| Refers to | [`.bridge_estimate()`](dot-bridge_estimate.md) |
| Referred to by | [`.bridge_log_target()`](dot-bridge_log_target.md) |
| Name also occurs in | none |

## Model and estimand of external evidence

For complete equally weighted draws from $`p(x\mid y)=f(x)/Z`$
on the open intervals `lower` to `upper`, estimate
$`\log Z=\log\int f(x)\,dx`$. The supplied `log_target` is
$`\log f(x)`$, including all priors and observation constants.

## Derivation

If the original free coordinates are $`\theta=g(x)`$ under a change
of variables, supply $`\log p(y,g(x))+\log|\det Dg(x)|`$ and leave
prior blocks empty in `plan` so [`.bridge_estimate()`](dot-bridge_estimate.md) adds only the
subsequent transformations.

## Decisions

None recorded

## Checks

`tests/testthat/test-bridge-native.R` and `tests/testthat/test-maths-regression.R`
