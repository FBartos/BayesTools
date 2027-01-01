<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Joint sweep of conditionally normal coefficients

Updates the normal block of [`bt_gaussian_sampler()`](bt_gaussian_sampler.md).

| | |
| --- | --- |
| Function | `bt::normal::Sweep::run()` in [src/normal_sweep.h](../../src/normal_sweep.h) |
| Refers to | [`bt::normal::Scale::log_density()`](bt__normal__Scale__log_density.md), [`bt::normal::Sweep::gain()`](bt__normal__Sweep__gain.md), [`bt::normal::Sweep::scale()`](bt__normal__Sweep__scale.md), [`bt::normal::Sweep::swap()`](bt__normal__Sweep__swap.md), [`bt_gaussian_sampler()`](bt_gaussian_sampler.md), [`prior_jeffreys()`](prior_jeffreys.md) |
| Referred to by | [`.sampler_normal()`](dot-sampler_normal.md), [`bt::ReducedSampler::coefficients()`](bt__ReducedSampler__coefficients.md), [`bt::ReducedSampler::decode()`](bt__ReducedSampler__decode.md), [`bt::normal::Scale::log_density()`](bt__normal__Scale__log_density.md), [`bt::normal::Sweep::gain()`](bt__normal__Sweep__gain.md), [`bt::normal::Sweep::scale()`](bt__normal__Sweep__scale.md), [`bt::normal::whiten()`](bt__normal__whiten.md), [`bt_normal_chain()`](bt_normal_chain.md) |
| Name also occurs in | `.engine_validate()`, `bt_extend()`, `inst/include/BayesTools_windows_math.h`, `src/effect-moves.cpp`, `src/jags-console.cpp`, `src/normal-sweep.cpp`, `src/normal_sweep.h`, `src/reduced-sampler.cpp`, `src/samplers.cpp` |

## Model and estimand of the coefficient sweep

Condition on the reduced Gaussian likelihood, residual SD $`\sigma`$
and all other coefficients. Let $`e=\beta/\sigma`$ and $`S`$ index
the open columns of this block. Closed entries are zero. Given flags
$`\gamma`$ and log scales $`t`$ (including auxiliary scales), let
$`m`$ be `mean_` and $`D`$ the diagonal matrix with entries `D_`.
With `gram` $`H`$ or the identity, the active prior precision is
$`J_S=D_S^{-1}H_{SS}D_S^{-1}`$. Preserve the joint posterior

```math
p(\gamma,t,e_S\mid\cdot)\propto p(\gamma,t)\exp(r_S^\top e_S-e_S^\top P_{SS}e_S/2)\,N(e_S;m_S,J_S^{-1}).
```

`Laws` and [`Scale::log_density()`](bt__normal__Scale__log_density.md) give the joint prior through conditional
ratios. Apply the normal density only to proper coordinates. An always
open flat coordinate has constant density and zero precision as in
[`prior_jeffreys()`](prior_jeffreys.md).

## Derivation

**Step 1.** For owned columns $`I`$ and outside columns $`O`$, the constructor
takes `P_` from the owned block and `r_` from $`g_I-P_{IO}e_O`$.
Divide `raw` locations and scales by $`\sigma`$, absorbing the
Jacobian $`\sigma`$ per raw density. Multiply each base scale by
its factors $`\exp(t_k)`$. Refresh latent scales given the old slabs.

**Step 2.** Multiplying the normal kernels gives precision and score

```math
A_{SS}=P_{SS}+J_S,\qquad b_S=r_S+J_S m_S.
```

`assemble` augments the full precision by the score in `T_`.
[`Sweep::gain()`](bt__normal__Sweep__gain.md), [`Sweep::swap()`](bt__normal__Sweep__swap.md) and [`Sweep::scale()`](bt__normal__Sweep__scale.md) update flags
and scales after integrating the coefficients.

**Step 3.** For $`A_{SS}=LL^\top`$, `draw` solves
$`e_S=L^{-\top}(L^{-1}b_S+z)`$, $`z\sim N(0,I)`$.
This has mean $`A_{SS}^{-1}b_S`$ and covariance $`A_{SS}^{-1}`$.
Refresh closed auxiliary coordinates from their conditional priors.

## What must not change

Reverse the order of the reversible marginal moves for `reversed`.
Always restore coefficients after the marginal moves.

## Decisions

None recorded

## Checks

* `tests/testthat/test-normal-sweep.R`
* `tests/testthat/test-jeffreys.R`
