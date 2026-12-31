<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Location coefficients in predictor units

| | |
| --- | --- |
| Function | `bt_contributions()` in [R/regression.R](../../R/regression.R) |
| Refers to | none |
| Referred to by | [`bt_basis_inputs()`](bt_basis_inputs.md), [`bt_formula_at()`](bt_formula_at.md), [`bt_regression()`](bt_regression.md) |
| Name also occurs in | `bt_basis_inputs()`, `bt_formula_at()` |

## Model and estimand of a slope contribution

For draw $`r`$ of the fitted coefficients $`b_r`$, let
$`m_{rj}`$ be one, a fixed multiplier or a parameter in that draw.
The formula coefficient of column $`j`$ is $`c_{rj}=m_{rj}b_{rj}`$,
before any replacement by `gaussian$coefficients`.

## Derivation

Select the design columns of `draws` in fitted order and multiply each
marked column by its constant or the column named in `model$modifiers`.

## What must not change

`.formula_modifiers()` assigns one multiplier across branches. The prior
and bridge still use the raw coefficient.

## Decisions

None recorded

## Checks

`tests/testthat/test-joint-design.R` and `tests/testthat/test-maths-regression.R`
