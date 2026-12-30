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
   density of $`g`$ suffices for integrability near zero. `height`
   flags an infinite density as a possibility. For
   $`p(g)\propto g^{a-1}`$ near zero the actual integral
   $`\int_0^\epsilon g^{a-3/2}\,dg`$ diverges only for $`a\le1/2`$.
3. Intersect the labels of all varying terms within each configuration.
   Constant terms shift the possible pole to their weighted sum.

## What must not change

This is a conservative screen. A positive flag does not prove divergence.

## Decisions

None recorded

## Checks

`tests/testthat/test-gaussian-ordinate.R`
