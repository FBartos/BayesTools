<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Logistic probability and its logarithm

The bridge solver uses both forms for relative weights.

| | |
| --- | --- |
| Function | `bt::logistic()` in [inst/include/BayesTools_cpp20.hpp](../../inst/include/BayesTools_cpp20.hpp) |
| Refers to | none |
| Referred to by | none |
| Name also occurs in | `.ordinate_integrate()`, `bt_ordinate_plan()`, `inst/include/BayesTools_cpp20.hpp`, `src/bt_bridge_core.h`, `src/latent_rows.h`, `src/mode-jumps.cpp`, `src/polya_gamma.h`, `src/reduced-sampler.cpp`, `src/row_families.h` |

## Model and estimand of a logistic weight

For a Bernoulli event with log odds $`x`$, return its probability
$`p`$ or $`\log p`$ as in the unit logistic CDF (stats `Logistic`).

## Derivation

**Step 1.** Solve $`x=\log[p/(1-p)]`$ to obtain

```math
p=(1+e^{-x})^{-1}=e^x/(1+e^x).
```

**Step 2.** Use the first form for nonnegative `x` and the second otherwise.
`log_logistic()` returns $`-\log(1+e^{-x})`$ or
$`x-\log(1+e^x)`$ respectively, using `log1p`.

## What must not change

* Compute the log probability before the probability can round to zero.

## Decisions

None recorded

## Checks

* Exact: `maths/checks/gaussian-scores.wl`
* Numerical: `maths/checks/gaussian-helpers.cpp`
