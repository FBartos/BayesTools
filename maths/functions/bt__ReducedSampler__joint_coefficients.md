<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Bernoulli coefficient proposal

| | |
| --- | --- |
| Function | `bt::ReducedSampler::joint_coefficients()` in [src/reduced-sampler.cpp](../../src/reduced-sampler.cpp) |
| Refers to | [`bt::budget::log_parts()`](bt__budget__log_parts.md) |
| Referred to by | [`bt::ReducedSampler::latent_update()`](bt__ReducedSampler__latent_update.md), [`bt_gaussian_sampler()`](bt_gaussian_sampler.md) |
| Name also occurs in | `src/reduced-sampler.cpp` |

## Model and estimand of Bernoulli coefficient proposal

Given Bernoulli logit augmentation and one random-intercept variance, integrate all
group effects. For a single model with one coefficient per directional fixed unit,
target the intercept and fixed coefficients with log likelihood $`g^\top b-b^\top P b/2`$, the direct normal intercept prior and the declared budget.

## Derivation

1. On `active` columns factor $`LL^\top=P+I/25`$. Solving against `g` and
   independent normal noise gives $`b'=L^{-\top}(L^{-1}g+z)`$. This independent
   proposal has density proportional to likelihood times $`\exp(-b^\top b/50)`$.
2. For multiplier $`M_j`$, `delta` is $`b_j/M_j`$ and `f` its square. Each sign
   has mass one half and $`|d\log f_j/db_j|=2/|b_j|`$. Thus the log density in
   coefficient coordinates adds $`-\sum_{j>0}\log|b_j|`$ to [`log_parts()`](bt__budget__log_parts.md) and the
   intercept log prior.
3. Multiply the target ratio by $`q(b)/q(b')`$. The likelihood cancels. `change`
   adds the prior difference, $`(\|b'\|^2-\|b\|^2)/50`$ and
   $`\sum_{j>0}\log|b_j/b'_j|`$. Accept with the smaller of one and its
   exponential. The reverse flow has the same minimum of the two weighted proposal
   densities.

## What must not change

The normal proposal precision is auxiliary. Keep the actual intercept prior and the
Jacobian for every slope. A vector-valued direction has a different volume element.

## Decisions

None recorded

## Checks

`maths/checks/variance-components.py` and
`glmmBMA/tests/testthat/test-component-anchors.R`.
