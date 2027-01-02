<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Joint change of scale of coefficients and variances

Moves several terms along one line in log variances.

| | |
| --- | --- |
| Function | `bt::budget::rescale()` in [src/budget_sweep.h](../../src/budget_sweep.h) |
| Refers to | [`bt::budget::log_parts()`](bt__budget__log_parts.md), [`bt::budget::slice()`](bt__budget__slice.md), [`bt::budget::update_fixed()`](bt__budget__update_fixed.md) |
| Referred to by | [`bt::ReducedSampler::sweep()`](bt__ReducedSampler__sweep.md) |
| Name also occurs in | `src/budget_sweep.h`, `src/effect-moves.cpp`, `src/reduced-sampler.cpp`, `src/samplers.cpp` |

## Model and estimand of the common scale

Condition on gates, directions, standardized innovations and ratios of
the moving variances. Keep the posterior of [`log_parts()`](bt__budget__log_parts.md) times the
Gaussian likelihood of [`update_fixed()`](bt__budget__update_fixed.md) along this line. Hold each open
random variance without explicit `random_columns` fixed since it enters
the integrated likelihood.

## Derivation

**Step 1.** At displacement `at` $`=t`$, multiply each moving variance by
`ratio` $`=e^{2t}`$. One reference log variance and the differences
from it have unit Jacobian. Its derivative in $`t`$ is two, constant.
The factors for logging all parts are already in [`log_parts()`](bt__budget__log_parts.md).

**Step 2.** Each affected coefficient scales by $`e^t`$. For normal coefficients
the scale Jacobian per coordinate cancels the inverse SD in the density.
For an exact direction only its radius changes.

**Step 3.** Split `e` into `own` entries $`x`$ and the rest $`z`$. Expanding
the quadratic leaves `linear` $`=x^\top(g_x-P_{xz}z)`$ and
`curvature` $`=x^\top P_{xx}x`$. Pass to [`budget::slice()`](bt__budget__slice.md)

```math
\log p_{\rm parts}(\mathrm{moved})+e^t\,\mathrm{linear}-e^{2t}\,\mathrm{curvature}/2.
```

## What must not change

Scale the stored directions times their lengths (`delta`) and the
likelihood coefficients together. Include closed parts in the prior.

## Decisions

None recorded

## Checks

* `tests/testthat/test-gaussian-sampler.R`
* `tests/testthat/test-r2-sampler.R`
