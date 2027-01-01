<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Normal-equivalent proposal width

Sets a starting width for a slice update at a direct scalar site.

| | |
| --- | --- |
| Function | `bt_sampler_scale()` in [R/laws.R](../../R/laws.R) |
| Refers to | [`bt_quantile()`](bt_quantile.md) |
| Referred to by | none |
| Name also occurs in | `.bind_samplers()` |

## Model and estimand of the scale matched by quartiles

For a proper direct prior use the SD of a normal distribution with
the same interquartile range. Improper priors have no quartiles.
Their tuning rule is Not stated in the help.

## Derivation

1. Normal symmetry gives an interquartile range of $`2s\Phi^{-1}(3/4)`$.
   Thus `width` is $`[Q(3/4)-Q(1/4)]/[2\Phi^{-1}(3/4)]`$
   using [`bt_quantile()`](bt_quantile.md). For improper direct sites the starting step is one.

## What must not change

This width exists for a Cauchy even though its SD does not. Fixed and
indirect bindings have no direct proposal width.

## Decisions

None recorded

## Checks

`tests/testthat/test-maths-laws.R`
