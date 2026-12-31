<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Reference rows for a term

Provides data for `bt_design_at()` in the units of the original inputs.

| | |
| --- | --- |
| Function | `bt_grid()` in [R/design.R](../../R/design.R) |
| Refers to | [`.design_moments()`](dot-design_moments.md) |
| Referred to by | none |
| Name also occurs in | `bt_grid_cells()` |

## Model and estimand of the reference grid

For each input used by the term, vary a factor over its levels or a
continuous predictor over $`\bar x+s j`$ for $`j=-1,0,1`$.
Hold other inputs at the first level or training mean. Return the Cartesian
product of the settings.

## Derivation

1. `.design_references()` records source moments from [`.design_moments()`](dot-design_moments.md)
   and ranges for calls. Clamp their numeric settings to
   $`[\min_i x_i,\max_i x_i]`$ before evaluating a transformation.
2. For numeric inputs to categorical calls, combine distinct first examples
   per output label across the selected calls. Logical inputs use FALSE
   and TRUE. Keep unused factor levels only if all their calls accept them
   with the remaining inputs set to the first training row. A categorical
   call on several inputs takes them together from one observed row per
   level, because other combinations may give no fitted level. Categorical
   predictors that share an input with it take one row for each combination
   of their levels, observed if possible. A level that the data do not have
   is kept if the settings give it in every combination. Inputs that a
   numeric predictor of the term reads as well are crossed over their
   values in these rows. The grid is refused if a row has no fitted level
   or a combination of observed levels is missing.
3. `expand.grid()` crosses `settings` once per input, including a shared
   source only once. An intercept-only formula gives one empty row.

## What must not change

A mean of transformed values need not equal the transform of the mean.
These are evaluation points, with no probability weights.

## Decisions

None recorded

## Checks

`tests/testthat/test-design-transforms.R` and `tests/testthat/test-design.R`.
