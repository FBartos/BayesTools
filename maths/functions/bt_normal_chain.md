<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Standalone chain for a fixed Gaussian likelihood

Exercises [`Sweep::run()`](bt__normal__Sweep__run.md) with independent inclusion and scale priors.

| | |
| --- | --- |
| Function | `bt_normal_chain()` in [src/normal-sweep.cpp](../../src/normal-sweep.cpp) |
| Refers to | [`bt::normal::Scale::log_density()`](bt__normal__Scale__log_density.md), [`bt::normal::Sweep::run()`](bt__normal__Sweep__run.md) |
| Referred to by | none |
| Name also occurs in | `src/jags-target.cpp`, `src/normal-sweep.cpp` |

## Model and estimand of the normal chain

For fixed `P`, `g` and residual `sd`, preserve the posterior of
[`Sweep::run()`](bt__normal__Sweep__run.md). Finite `odds` entries are independent Bernoulli log
odds, and ungated units are always open. For positive shape and scale
an explicit multiplier has $`v=s^2\sim\mathrm{InvGamma}(a,b)`$.
The stated fixed case $`a=0`$ would give a point mass at $`s=1`$.
For latent scales `df` is positive for Student and negative for Laplace.

## Derivation

**Step 1.** `TestLaws` returns log odds for one gate. Exchanging two gates
subtracts the old log odds from the new ones.

**Step 2.** With `at` $`t=\log s`$, $`dv/dt=2v`$ gives

```math
p(t)=2 b^a\exp(-2at-b e^{-2t})/\Gamma(a).
```

`prior` omits the constant. `draw` uses
$`t=(\log b-\log X)/2`$ for $`X\sim\mathrm{Gamma}(a,1)`$.

**Step 3.** Alternate sweep directions. Each output column holds unit flags,
log scales, standardized coefficients and the latent log
scales as drawn by `Scale::draw()` before the sweep, in that order.

## What must not change

`TestLaws` has no branch for that point mass. Omit a fixed multiplier
of one from `scales`. Latent scales use [`Scale::log_density()`](bt__normal__Scale__log_density.md) and
ignore `a` and `b`.

## Decisions

None recorded

## Checks

* `tests/testthat/test-normal-sweep.R`
* `tests/testthat/test-maths-normal-scales.R`
