<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Elliptical slice for Gaussian innovations

Draw a common angle for all entries of the group.

| | |
| --- | --- |
| Function | `bt::Kernel::elliptical()` in [src/samplers.cpp](../../src/samplers.cpp) |
| Refers to | [`bt::Kernel::update()`](bt__Kernel__update.md), [`bt::eval_likelihood()`](bt__eval_likelihood.md) |
| Referred to by | [`bt::Kernel::update()`](bt__Kernel__update.md) |
| Name also occurs in | `src/row_updates.h`, `src/samplers.cpp` |

## Model and estimand of the innovation block

For independent standard normal coordinates `x` the conditional target
is $`\phi_I(x)T(x)`$ for likelihood [`eval_likelihood()`](bt__eval_likelihood.md). Augment
with independent `nu` $`\sim N(0,I)`$ and a uniform height under
$`T(x)`$.

## Derivation

1. Set `log_y` to the log likelihood minus a unit exponential. Propose
   `prop` $`=x\cos\theta+\nu\sin\theta`$. Completing the rotation
   with $`\nu'=\nu\cos\theta-x\sin\theta`$ preserves both the normal
   product and volume. The reverse angle is $`-\theta`$.
2. Start with a uniform angle and a full-circle bracket containing zero.
   On rejection shrink the side away from zero. The same rejected
   angles bracket the old and accepted points in the reverse path,
   with the same uniform densities.
3. Accept when the log likelihood exceeds `log_y`. If a surrogate was
   used the endpoint correction in [`Kernel::update()`](bt__Kernel__update.md) still applies.

## What must not change

Use the likelihood alone in the height test. The rotation already
accounts for the entire joint innovation prior.

## Decisions

None recorded

## Checks

* `tests/testthat/test-generic-samplers.R`
* `tests/testthat/test-cpp20-abi-codec.R`
* `maths/checks/sampler-maps.py`
