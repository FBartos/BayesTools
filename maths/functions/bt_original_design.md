<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Completion of the original predictor basis

Extends [`bt_basis()`](bt_basis.md) when centering induces missing products.

| | |
| --- | --- |
| Function | `bt_original_design()` in [R/design.R](../../R/design.R) |
| Refers to | [`.r_shift()`](dot-r_shift.md), [`bt_basis()`](bt_basis.md) |
| Referred to by | [`.r_shift()`](dot-r_shift.md), [`bt_basis()`](bt_basis.md) |
| Name also occurs in | none |

## Model and estimand of the completed design

Given fitted columns $`X`$, return original-unit columns $`X_0`$
and a possibly rectangular map $`B`$ with $`X_0 B=X`$ for all rows.
The model still has only the original fitted coordinates.

## Derivation

1. Use [`bt_basis()`](bt_basis.md) directly when it needs no extra rows. Otherwise,
   delete centered numeric axes in all combinations, keeping the other
   axes in each product. Include an intercept only for an empty product. Under R coding
   a level indicator can need the margins of its product or the order of the stated
   terms, too. Both are used if the shift has no representation without them.
2. Rebuild the centered `source` on these terms. Write $`E`$ for the
   representation of the old products in the completed basis. Match
   `keys` in declared coding. In R coding an added margin can change a
   contrast, so [`.r_shift()`](dot-r_shift.md) supplies each column of `express`.
3. For completed coefficient map $`M_*`$, compose $`B=M_* E`$
   and apply any column correction from `.design_unshift()`. Rebuild
   without outer centering or scaling and check the training identity.

## What must not change

Preserve the trained transformations, levels and coefficient order.
Completion introduces no new parameters or priors. Designs of independent
random effects of the same groups add up. They need a common reporting basis
only if the shift of one of them changes a coefficient of another one. For
example, `(1 | g) + (0 + x | g)` has the coefficients of `(1 + x || g)`.

## Decisions

* `2026-10-26-one-predictor-scale-per-summary`
* `2027-01-01-formula-parsing-changes-treatment-factors-only`

## Checks

`tests/testthat/test-design.R` and `tests/testthat/test-maths-factor-maps.R`.
