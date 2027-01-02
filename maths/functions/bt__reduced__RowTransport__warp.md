<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Negative binomial innovation map

| | |
| --- | --- |
| Function | `bt::reduced::RowTransport::warp()` in [src/nested_intercepts.h](../../src/nested_intercepts.h) |
| Refers to | [`bt::ReducedSampler::dispersion()`](bt__ReducedSampler__dispersion.md) |
| Referred to by | [`bt::reduced::RowTransport::invert()`](bt__reduced__RowTransport__invert.md) |
| Name also occurs in | `.bridge_estimate()`, `.bridge_product_estimate()`, `.bridge_score_piece()`, `.bridge_scores()`, `src/nested_intercepts.h` |

## Model and estimand of negative binomial innovation map

For one row let $`\mu=\exp(\mathrm{base}+s z)`$, $`z\sim N(0,1)`$, with loading
`sd` $`s`$ and reciprocal shape `phi` $`\phi`$. Construct a monotone map from a
residual `a` to a proposed innovation for [`ReducedSampler::dispersion()`](bt__ReducedSampler__dispersion.md).

## Derivation

1. With $`f=(1+\phi\mu)^{-1}`$, differentiating the NB2 log likelihood plus the
   normal log prior gives score $`s(y-\mu)f-z`$ and negative curvature
   $`P=1+s^2(1+\phi y)\mu f^2`$. Five Newton steps from zero define `mode_`. Set
   `scale_` to the last $`P^{-1/2}`$.
2. The standardized cubic coefficient is $`c=(2f-1)sP^{-1/2}(1/P-1)/6`$. Perturb a
   standard normal by $`c(2+a^2)`$. The first-order log density correction is
   $`ca(2+a^2)-2ca=ca^3`$. Bound the proposal coefficient to $`[-0.12,0.12]`$.
3. Continue linearly beyond three standard units. For `b` equal to `a` clipped to
   that interval, `warp` is $`a+c(2+b(2a-b))`$. The full map adds `mode_` after
   multiplying by `scale_`. Its derivative is $`P^{-1/2}(1+2cb)>0`$.

## What must not change

The local approximation defines only a proposal. Both tails extend to infinity and
the acceptance ratio uses the actual likelihood.

## Decisions

None recorded

## Checks

`maths/checks/variance-components.py` and
`glmmBMA/tests/testthat/test-component-anchors.R`.
