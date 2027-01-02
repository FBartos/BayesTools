<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Latent rows and a corrected Gaussian proposal

| | |
| --- | --- |
| Function | `bt::ReducedSampler::latent_update()` in [src/reduced-sampler.cpp](../../src/reduced-sampler.cpp) |
| Refers to | [`bt::ReducedSampler::component_step()`](bt__ReducedSampler__component_step.md), [`bt::ReducedSampler::dispersion()`](bt__ReducedSampler__dispersion.md), [`bt::ReducedSampler::joint_coefficients()`](bt__ReducedSampler__joint_coefficients.md), [`bt::ReducedSampler::stretch()`](bt__ReducedSampler__stretch.md), [`bt::ReducedSampler::sweep()`](bt__ReducedSampler__sweep.md), [`bt::ShapeStep::draw()`](bt__ShapeStep__draw.md), [`bt_latent_gaussian()`](bt_latent_gaussian.md) |
| Referred to by | [`bt::ReducedSampler::adaptOff()`](bt__ReducedSampler__adaptOff.md), [`bt::ReducedSampler::sweep()`](bt__ReducedSampler__sweep.md) |
| Name also occurs in | `src/reduced-sampler.cpp` |

## Model and estimand of latent rows and a corrected Gaussian proposal

For the model of [`bt_latent_gaussian()`](bt_latent_gaussian.md), target the joint posterior of parameters
and group innovations given the observations. With rows augmented, the likelihood in
the predictor is proportional to $`\exp(k^\top\eta-\eta^\top W\eta/2)`$. The
alternate proposal uses a frozen quadratic in place of the true row likelihood.

## Derivation

1. For the augmented step run [`ReducedSampler::sweep()`](bt__ReducedSampler__sweep.md) and the declared
   [`component_step()`](bt__ReducedSampler__component_step.md) or [`joint_coefficients()`](bt__ReducedSampler__joint_coefficients.md) with effects integrated out. Restore
   the innovations from their Gaussian conditional and form `eta`.
2. For the alternate step first restore the current effects from the augmented
   conditional. Under the working quadratic, the adjoint of a sweep followed by
   component updates is the reverse component sequence followed by the reversed
   sweep. Mixing these orders equally gives a reversible kernel on the integrated
   parameters.
3. Drawing `next_effects` from the working conditional supplies the new conditional
   density in the forward flow and the old one in reverse. The joint proposal ratio
   is therefore the old working posterior divided by the new. Common priors cancel,
   leaving `change` equal to the difference of `excess`, the true log likelihood
   less the working quadratic. Accept with probability
   $`\min(1,\exp(\mathrm{change}))`$.
4. With the row augmentation marginalized, apply the optional [`stretch()`](bt__ReducedSampler__stretch.md),
   [`ShapeStep::draw()`](bt__ShapeStep__draw.md) and [`dispersion()`](bt__ReducedSampler__dispersion.md) before refreshing all latent rows. Fit the
   working quadratic only during adaptation.

## What must not change

The joint coefficient move belongs only to the augmented branch. The likelihood
correction covers the surrogate proposal, not approximation errors in the row
augmentation or unrepresentable trials.

## Decisions

None recorded

## Checks

`tests/testthat/test-latent-sampler.R` and
`glmmBMA/tests/testthat/test-component-anchors.R`.
