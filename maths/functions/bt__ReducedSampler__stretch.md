<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Common scale of the variance budget

| | |
| --- | --- |
| Function | `bt::ReducedSampler::stretch()` in [src/reduced-sampler.cpp](../../src/reduced-sampler.cpp) |
| Refers to | [`bt::budget::log_parts()`](bt__budget__log_parts.md) |
| Referred to by | [`bt::ReducedSampler::latent_update()`](bt__ReducedSampler__latent_update.md) |
| Name also occurs in | `src/reduced-sampler.cpp` |

## Model and estimand of common scale of the variance budget

Given group innovations, directions and gates, update the overall scale under the
original row likelihood. In the single Bernoulli proposal the direct intercept also
changes. Condition on ratios of the scaled quantities.

## Derivation

1. Subtract `part`, the contribution of the scaled coefficients and loadings, from
   `eta`. For log factor `at` equal to $`u`$, evaluate the original row likelihood
   at $`\eta_{\rm rest}+e^u\,\mathrm{part}`$.
2. Multiplication of `f` and `h` by $`e^{2u}`$ translates all log variances. Their
   Jacobian is one. Use [`log_parts()`](bt__budget__log_parts.md) at those amounts.
3. With `joint_beta`, the intercept changes from $`b`$ to $`e^u b`$. Its prior
   and the log Jacobian $`u`$ enter the slice. The reverse translation uses
   $`-u`$ with reciprocal Jacobian. Slicing in the common log scale preserves the
   conditional law.

## What must not change

Keep the offset outside the scaled predictor. Scale the intercept only when its
prior and volume factor enter the slice.

## Decisions

None recorded

## Checks

`maths/checks/variance-components.py` and
`glmmBMA/tests/testthat/test-component-anchors.R`.
