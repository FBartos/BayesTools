<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Masses of labels and gate patterns

Normalizes the finite conditional law for [`GaussianAverage::draw()`](bt__GaussianAverage__draw.md).

| | |
| --- | --- |
| Function | `bt::GaussianAverage::choose()` in [src/gaussian-average.cpp](../../src/gaussian-average.cpp) |
| Refers to | [`bt::GaussianAverage::draw()`](bt__GaussianAverage__draw.md) |
| Referred to by | [`bt::GaussianAverage::draw()`](bt__GaussianAverage__draw.md), [`bt::tail()`](bt__tail.md) |
| Name also occurs in | `.gate_pattern_mass()`, `bt_gate_prior()`, `src/gaussian-average.cpp`, `src/joint_gates.h`, `src/reduced-sampler.cpp`, `src/samplers.cpp` |

## Model and estimand of the conditional label probabilities

Among labels 1, 8 and 9, condition on the two mixing precisions and
scale coordinates. Each mask has the same prior probability. Label prior
weights are `mass` and the slope-free log integral is `c.score`.

## Derivation

1. Multiply the slope-free mass by its label weight.
2. For a positive slope put $`s=z\,\mathrm{sd}`$. Its half-normal density
   contributes $`\sqrt{\lambda}\,\mathrm{sd}`$ times the integral in `tail()`
   with tilt `c.t`. An absent slope integrates to one.
3. Store the log masses and sum their exponentials after subtracting `mx`.

## What must not change

Keep the half-normal constant and the change of scale. Invalid masses cannot be dropped from the sum.

## Decisions

None recorded

## Checks

`tests/testthat/test-gaussian-average.R` and RoBMA's `tests/testthat/test-gaussian-average.R`.
