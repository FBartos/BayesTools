<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Effective support and declared density poles

Supplies prior metadata to print methods, scalar plots and [`bt_transform_poles()`](bt_transform_poles.md).

| | |
| --- | --- |
| Function | `bt_law_info()` in [R/law-display.R](../../R/law-display.R) |
| Uses | `.bt_fmt_law_num()`, `.bt_law_natural_support()`, `.bt_law_poles()`, `.law_error()`, `.law_improper()` |
| Used by | `.bt_open_endpoint_is_zero()`, `.bt_transform_poles()`, [`bt_prepare_plot.bt_law()`](bt_prepare_plot.bt_law.md), [`bt_transform_poles()`](bt_transform_poles.md), `print.bt_gate()`, `print.bt_law()` |

## Model and estimand of support bounds and one-sided divergence

Distinguish natural bounds from the retained bounds of [`prior()`](prior.md).
A pole is a location and approach side on which a continuous density
diverges. A point probability has no such density.

## Derivation

1. Use the family domain for `natural_support` and the declared
   limits for `support`. For mixtures take the hull of the corresponding
   bounds. This can enclose gaps. Correlations use the ambient interval
   $`[-1,1]`$ as the natural reference.
2. For inward distance $`d`$, `.bt_law_poles()` uses the endpoint
   order of `.conv_end_asymp()`. If $`f\sim C d^{a-1}`$ with
   $`C>0`$, divergence is equivalent to $`a<1`$. This gives the
   lower Gamma shape, lower Beta and beta-prime first shape, and
   upper Beta second shape at the respective natural boundaries.
3. Positive mixture terms cannot cancel a pole. Collect distinct
   location-side pairs. A horseshoe has a two-sided pole at zero
   since a normal scale mixture there integrates a term proportional
   to $`1/\lambda`$ near zero against a positive local scale density.

## What must not change

These are declared poles. An empty table need not certify boundedness,
especially for mapped correlations. A truncation can remove a pole.

## Decisions

None recorded

## Checks

`tests/testthat/test-plotting-core.R`, `tests/testthat/test-maths-t1.R`
