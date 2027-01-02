<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Negative binomial dispersion exchange

| | |
| --- | --- |
| Function | `bt::ReducedSampler::dispersion()` in [src/reduced-sampler.cpp](../../src/reduced-sampler.cpp) |
| Refers to | [`bt::ReducedSampler::component_slice()`](bt__ReducedSampler__component_slice.md), [`bt::ShapeStep::change()`](bt__ShapeStep__change.md), [`bt::budget::log_parts()`](bt__budget__log_parts.md) |
| Referred to by | [`bt::ReducedSampler::latent_update()`](bt__ReducedSampler__latent_update.md), [`bt::ShapeStep::change()`](bt__ShapeStep__change.md), [`bt::reduced::RowTransport::warp()`](bt__reduced__RowTransport__warp.md) |
| Name also occurs in | `src/latent_rows.h`, `src/latent_shape.h`, `src/nested_intercepts.h`, `src/reduced-sampler.cpp` |

## Model and estimand of negative binomial dispersion exchange

For negative binomial rows with mean $`\exp(\eta_i)`$ and variance
$`\mu_i+\phi\mu_i^2`$, condition on all but the row variance `v`, its optional
fair gate `open`, reciprocal shape `phi`, direct normal intercept `b` and
independent standard normal row innovations. Integrate the row augmentation out. The
amount stays positive at a closed gate.

## Derivation

1. Hold $`F=\phi+gv`$ fixed with $`t=\log(v/\phi)`$. The determinant from
   $`(\log v,\log\phi)`$ to $`(\log F,t)`$ is $`-1`$ at either gate. Given
   `include` and `next_t`, set $`\phi'=F/(1+g'e^{t'})`$ and $`v'=\phi'e^{t'}`$.
2. Flip a free gate symmetrically with probability 0.18. A closed-to-closed proposal
   stays put. Each Gaussian walk in `t` is symmetric. For the independent move,
   $`\theta=\arctan(e^{t/2})`$ is uniform on the first quadrant. The induced
   density is $`q(t)=e^{t/2}/[\pi(1+e^t)]`$. Add $`\log q(t)-\log q(t')`$ only
   for this branch. Each branch uses its own reverse move.
3. With $`h=\sum_j v_j`$, add the change in [`log_parts()`](bt__budget__log_parts.md) plus
   $`\log(v'/v)-m\log(h'/h)`$ from [`component_slice()`](bt__ReducedSampler__component_slice.md). Add the graph log prior
   ratio of the reciprocal shape and $`\log(\phi'/\phi)`$. Translating the
   intercept by `shift` $`=(gv-g'v')/2`$ keeps the row-marginal mean fixed and has
   unit derivative. Include its prior ratio.
4. For each row keep `residual` $`a=T^{-1}(z)`$ and set $`z'=T'(a)`$ where the
   prime denotes the new map. Its Jacobian is the ratio of the new and old
   derivatives at $`a`$. The joint map is triangular after the parameter move. Add
   each log derivative ratio and $`(z^2-z'^2)/2`$.
5. Add the full likelihood difference from [`ShapeStep::change()`](bt__ShapeStep__change.md). Reversing restores
   the old gate, angle or walk, intercept and innovations, negating `change`.
   Acceptance $`\min(1,e^{\mathrm{change}})`$ therefore balances the two flows.

## What must not change

Keep the density of the actual graph coordinate, including its support. The row maps
only propose. The two sources of dispersion need not have identical likelihoods.

## Decisions

None recorded

## Checks

`maths/checks/variance-components.py` and
`glmmBMA/tests/testthat/test-component-anchors.R`.
