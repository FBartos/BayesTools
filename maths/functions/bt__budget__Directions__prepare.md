<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Proposal density for a vector direction

Constructs the proposal and its normalizer for [`update_fixed()`](bt__budget__update_fixed.md).

| | |
| --- | --- |
| Function | `bt::budget::Directions::prepare()` in [src/budget_sweep.h](../../src/budget_sweep.h) |
| Refers to | [`bt::budget::log_half_moment()`](bt__budget__log_half_moment.md), [`bt::budget::update_fixed()`](bt__budget__update_fixed.md) |
| Referred to by | [`bt::budget::log_half_moment()`](bt__budget__log_half_moment.md), [`bt::budget::update_fixed()`](bt__budget__update_fixed.md) |
| Name also occurs in | `src/budget_sweep.h`, `src/gaussian-nodes.cpp`, `src/gaussian_joint.h`, `src/latent_rows.h`, `src/nested_intercepts.h`, `src/reduced-sampler.cpp`, `src/samplers.cpp` |

## Model and estimand of the proposed direction

The target measure for a prior direction is uniform probability on
the unit sphere in $`q`$ dimensions. Find the density relative to it
of a mixture of uniform directions (weight `kUniform`) and normalized
Gaussian draws with precision $`H=\mathrm{Pt}+\rho I`$ and mean
$`H^{-1}b`$, where $`b`$ is `pull` and $`\rho`$ is `ridge`.

## Derivation

**Step 1.** Write $`H=LL^\top`$. `mean` is $`L^{-1}b`$. Apply `back`
to its sum with standard normal noise to obtain a Gaussian draw.
Completing the square gives `log_total`, the log integral of
$`\exp(b^\top x-x^\top Hx/2)`$, as

```math
\log Z=\tfrac q2\log(2\pi)-\sum_i\log L_{ii}+\tfrac12\|L^{-1}b\|^2.
```

**Step 2.** For squared radius $`f`$ the polar volume element is proportional
to $`f^{q/2}d\log f\,d\mu(u)`$. Subtract $`q/2`$ from `shape`
to differentiate the log Cartesian prior in $`f`$. Match `slope`
to $`-\rho/2`$ at `square` $`=\|H^{-1}b\|^2+\mathrm{tr}(H^{-1})`$,
iterating with a lower bound to keep the proposal proper.

**Step 3.** Put $`C=u^\top Hu`$, $`t=b^\top u/\sqrt C`$. Integrating radius
$`R`$ with Jacobian $`R^{q-1}`$ and substituting $`x=R\sqrt C`$
gives the Gaussian direction density using [`log_half_moment()`](bt__budget__log_half_moment.md),

```math
D_N(u)=\frac{2\pi^{q/2}}{\Gamma(q/2)Z C^{q/2}}J_{q-1}(t).
```

Return the log of $`w+(1-w)D_N(u)`$ for $`w`$ equal to `kUniform`.

## What must not change

The surface area converts to uniform probability. The ridge belongs
only to the proposal, including when design columns are dependent.

## Decisions

None recorded

## Checks

* `tests/testthat/test-gaussian-sampler.R`
* `tests/testthat/test-maths-budget-gates.R`
* `tests/testthat/test-r2-sampler.R`
