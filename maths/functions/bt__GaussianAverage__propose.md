<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Trading a sampled component against the total SD

Moves the sampled gate, fraction and innovations at a fixed label.

| | |
| --- | --- |
| Function | `bt::GaussianAverage::propose()` in [src/gaussian-average.cpp](../../src/gaussian-average.cpp) |
| Refers to | [`bt::GaussianAverage::evaluate()`](bt__GaussianAverage__evaluate.md), [`bt::GaussianAverage::scale()`](bt__GaussianAverage__scale.md) |
| Referred to by | [`bt::GaussianAverage::evaluate()`](bt__GaussianAverage__evaluate.md), [`bt::GaussianAverage::scale()`](bt__GaussianAverage__scale.md), [`bt::GaussianAverage::update()`](bt__GaussianAverage__update.md) |
| Name also occurs in | `src/budget_sweep.h`, `src/gaussian-average.cpp`, `src/joint_gates.h`, `src/latent_rows.h`, `src/orbit.h`, `src/reduced-sampler.cpp`, `src/row_updates.h` |

## Model and estimand of the component acceptance ratio

Given all other variables, preserve $`d=\tau f(r,g)`$ with
$`f`$ from [`GaussianAverage::scale()`](bt__GaussianAverage__scale.md). Target the original posterior
of the split model including its selection likelihood.

## Derivation

1. Flip the sampled gate with probability 0.7. Otherwise keep an open
   gate or stay put if closed. These probabilities agree in reverse.
   Propose a fresh uniform share with the same reverse density.
2. Set $`\tau'=\tau f(r,g)/f(r',g')`$. At fixed `d` the coordinate
   density includes $`1/f=\tau/d`$, hence the Jacobian ratio
   $`\tau'/\tau`$.
3. [`GaussianAverage::evaluate()`](bt__GaussianAverage__evaluate.md) supplies `a` at the old state and `b`
   at the proposed state including their innovation proposals.
   Accept with probability $`\min(1,\exp(b-a))`$, restoring `old` otherwise.

## What must not change

Keep the SD Jacobian and the reverse innovation density. Both proposal laws must exist.

## Decisions

None recorded

## Checks

`maths/checks/gaussian-average.py` and RoBMA's `tests/testthat/test-gaussian-average.R`.
