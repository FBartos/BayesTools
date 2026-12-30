<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Completion of the original predictor basis

Extends [`bt_basis()`](bt_basis.md) when centering induces missing products.

| | |
| --- | --- |
| Function | `bt_original_design()` in [R/design.R](../../R/design.R) |
| Uses | `.design_build()`, `.design_check()`, `.design_single()`, `.design_stop()`, `.design_unshift()`, [`.r_shift()`](dot-r_shift.md), [`bt_basis()`](bt_basis.md), `bt_match_terms()` |
| Used by | none |

## Model and estimand of the completed design

Given fitted columns $`X`$, return original-unit columns $`X_0`$
and a possibly rectangular map $`B`$ with $`X_0 B=X`$ for all rows.
The model still has only the original fitted coordinates.

## Derivation

1. Use [`bt_basis()`](bt_basis.md) directly when it needs no extra rows. Otherwise,
   deleting each centered axis in turn from all current `parts` produces
   all subsets in the product expansion, including the empty intercept.
2. Rebuild the centered `source` on these terms. Write $`E`$ for the
   representation of the old products in the completed basis. Match
   `keys` in declared coding. In R coding an added margin can change a
   contrast, so [`.r_shift()`](dot-r_shift.md) supplies each column of `express`.
3. For completed coefficient map $`M_*`$, compose $`B=M_* E`$
   and apply any column correction from `.design_unshift()`. Rebuild
   without outer centering or scaling and check the training identity.

## What must not change

Preserve the trained transformations, levels and coefficient order.
Completion introduces no new parameters or priors.

## Decisions

None recorded

## Checks

`tests/testthat/test-design.R` and `tests/testthat/test-maths-t2.R`.
