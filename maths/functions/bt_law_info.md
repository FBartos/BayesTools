<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Effective support and declared density poles

Supplies prior metadata to print methods, scalar plots and [`bt_transform_poles()`](bt_transform_poles.md).

| | |
| --- | --- |
| Function | `bt_law_info()` in [R/law-display.R](../../R/law-display.R) |
| Refers to | [`bt_transform_poles()`](bt_transform_poles.md), [`prior()`](prior.md) |
| Referred to by | none |
| Name also occurs in | `.bt_open_endpoint_is_zero()`, `.bt_transform_poles()`, `bt_prepare_plot.bt_law()`, `bt_transform_poles()`, `print.bt_gate()`, `print.bt_law()` |

## Model and estimand of support bounds and one-sided divergence

Distinguish natural bounds from the retained bounds of [`prior()`](prior.md).
A pole is a location and approach side on which a continuous density
diverges. A point probability has no such density.

## Derivation

1. Use the family domain for `natural_support` and the declared
   limits for `support`. For mixtures take the hull of the corresponding
   bounds. This can enclose gaps. Correlations use the ambient interval
   $`[-1,1]`$ as the natural reference.
   The absolute bound tolerance $`10^{-12}`$ can hide truncation
   in the flag and label even when substantial mass is removed.
   A Student law with df approximately equal to one is labeled Cauchy.
2. At inward distance $`d`$, a density $`C d^{a-1}`$ with
   $`C>0`$ diverges for $`a<1`$. `.conv_end_asymp()` supplies the
   Gamma and Beta endpoint shapes. `.bt_law_poles()` tests beta prime
   separately at zero using its first shape.
3. Positive mixture terms cannot cancel a pole. Collect distinct
   location-side pairs. A horseshoe has a two-sided pole at zero
   since a normal scale mixture there integrates a term proportional
   to $`1/\lambda`$ near zero against a positive local scale density.

## What must not change

Truncation can remove a pole. Mapped correlations always report an
empty table, even when a Fisher-mapped Cauchy diverges at both ends.

## Decisions

None recorded

## Checks

`tests/testthat/test-plotting-core.R`, `tests/testthat/test-maths-laws.R`
