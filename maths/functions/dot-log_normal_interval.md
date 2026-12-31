<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Normal mass between support limits

Normalizes Gaussian rows of [`bt_ordinate()`](bt_ordinate.md) and compact proposals of
[`.chen_weight()`](dot-chen_weight.md).

| | |
| --- | --- |
| Function | `.log_normal_interval()` in [R/ordinate-control.R](../../R/ordinate-control.R) |
| Refers to | [`.chen_weight()`](dot-chen_weight.md), [`bt_ordinate()`](bt_ordinate.md) |
| Referred to by | [`bt_ordinate()`](bt_ordinate.md) |
| Name also occurs in | `.chen_weight()`, `bt_ordinate()` |

## Model and estimand of Gaussian support mass

For $`X\sim N(\mu,\sigma^2)`$ return $`\log P(l<X<h)`$.

## Derivation

Standardize `lo` and `hi` to `a` and `b` and evaluate
$`\log[\Phi(b)-\Phi(a)]`$, replacing the limits by $`-b,-a`$
when $`l>\mu`$ by symmetry.

## Decisions

None recorded

## Checks

`tests/testthat/test-ordinates.R`
