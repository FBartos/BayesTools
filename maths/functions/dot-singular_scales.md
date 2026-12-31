<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Shared scales that can cause a pole

Screens regularized contrasts in [`.configuration_laws()`](dot-configuration_laws.md) before
[`bt_gaussian_ordinate()`](bt_gaussian_ordinate.md) reports a density.

| | |
| --- | --- |
| Function | `.singular_scales()` in [R/gaussian-ordinate.R](../../R/gaussian-ordinate.R) |
| Refers to | [`.configuration_laws()`](dot-configuration_laws.md), [`bt_gaussian_ordinate()`](bt_gaussian_ordinate.md) |
| Referred to by | [`.configuration_laws()`](dot-configuration_laws.md) |
| Name also occurs in | `.configuration_laws()` |

## Model and estimand of a possible singularity

For a contrast with conditional law $`N(c,S^2)`$ under a scale
mixture, the prior density at $`c`$ is
$`\mathrm E[1/S]/\sqrt{2\pi}`$. A positive continuous likelihood
there can preserve a pole. Identify shared scales that could make this
expectation infinite.

## Derivation

1. A scale with density bounded below near zero can give
   $`\int_0^\epsilon p(s)/s\,ds=\infty`$. Record global owners with
   positive or infinite density at zero and horseshoe local units.
2. For a g prior the SD is proportional to $`\sqrt g`$. A bounded
   density of $`g`$ suffices for integrability near zero. For
   $`g\sim\mathrm{Gamma}(a,1)`$ the screen flags every $`a<1`$,
   but $`\int_0^\epsilon g^{a-3/2}\,dg`$ diverges only for $`a\le1/2`$.
3. Within a configuration intersect scale labels across varying terms.
   Keep a candidate only if the weighted constant terms give one
   common location across draws, up to rounding.

## What must not change

A flag need not imply divergence. The screen can miss poles when a
continuous multiplier approaches zero or a discrete multiplier
shifts the center or removes a varying term.

## Decisions

None recorded

## Checks

`tests/testthat/test-gaussian-ordinate.R`
