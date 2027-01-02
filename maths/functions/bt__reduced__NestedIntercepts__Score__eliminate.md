<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Nested Gaussian messages

| | |
| --- | --- |
| Function | `bt::reduced::NestedIntercepts::Score::eliminate()` in [src/nested_intercepts.h](../../src/nested_intercepts.h) |
| Refers to | [`bt::reduced::resolved()`](bt__reduced__resolved.md) |
| Referred to by | [`bt::ReducedSampler::component_step()`](bt__ReducedSampler__component_step.md), [`bt::reduced::resolved()`](bt__reduced__resolved.md) |
| Name also occurs in | `src/gaussian_reduced.h`, `src/nested_intercepts.h`, `src/reduced-sampler.cpp` |

## Model and estimand of nested Gaussian messages

Given coefficients, offset and independent intercepts, let a group send a kernel
$`\exp(ka-wa^2/2)`$ in its predictor increment. Its value $`a`$ given its parent
$`p`$ is normal with mean $`p`$ and variance `v`, or equal to $`p`$ at zero
variance. Integrate every group from `first` to the root.

## Derivation

1. The finest groups sum row weights and residual scores
   $`k_i-w_i(o_i+X_i\beta)`$. Only nested partitions permit one parent per group.
2. With $`d=1+vw`$, completing the square gives conditional mean $`(p+vk)/d`$
   and variance $`v/d`$. The integrated log kernel is $`(vk^2/d-\log d)/2+kp/d-wp^2/(2d)`$. Add the constant and pass $`(k/d,w/d)`$ to the parent.
   Setting $`v=0`$ gives the identity message.
3. Every incoming score retains fraction $`1/d`$. The smallest surviving product
   at the parent is the minimum over its children of `fraction` divided by `d`.
   Since all factors are at most one, a failed prefix implies a failed path.
4. A changed loading with any product below `kPrecisionFraction` has log score minus
   infinity. This applies the precision criterion of [`resolved()`](bt__reduced__resolved.md) path by path.
   Retain the current score when `trial` is false.

## What must not change

This path criterion is a numerical rejection, not an equality with the diagonal of
an arbitrary design matrix. Never raise a precision or shorten a path because its
gate is closed.

## Decisions

None recorded

## Checks

`maths/checks/variance-components.py` and
`glmmBMA/tests/testthat/test-component-anchors.R`.
