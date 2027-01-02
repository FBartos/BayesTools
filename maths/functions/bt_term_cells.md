<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Contrasts of the cells of one term

Map fitted coordinates to effects and slopes on the declared axes.

| | |
| --- | --- |
| Function | `bt_term_cells()` in [R/cells.R](../../R/cells.R) |
| Refers to | [`.design_codes()`](dot-design_codes.md), [`.design_matrix()`](dot-design_matrix.md), [`bt_design()`](bt_design.md) |
| Referred to by | [`bt_coefficients()`](bt_coefficients.md), [`bt_random_coefficients()`](bt_random_coefficients.md) |
| Name also occurs in | `.random_elements()`, `bt_coefficients()`, `bt_random_coefficients()` |

## Model and estimand of term cells

For coefficients $`\beta`$ of `term` in [`bt_design()`](bt_design.md), return `block`
$`B`$ such that $`B\beta`$ gives the unshifted contribution at each
factor combination per unit of the selected numeric basis product.
A reference row is zero for every $`\beta`$.

## Derivation

**Step 1.** Use the product in [`.design_matrix()`](dot-design_matrix.md) before the column shift.
Enumerate factor levels and the columns of numeric axes with several in `grid`.
For coordinate $`j`$, read positions $`k_{jv}`$ from `design$columns`.

**Step 2.** At row $`r`$, multiply the factor entries of [`.design_codes()`](dot-design_codes.md)
and select the requested numeric columns.

```math
B_{rj}=\prod_{v\in F}C_v[\ell_{rv},k_{jv}] \prod_{v\in W}\mathbf{1}(k_{jv}=k_{rv}).
```

Here $`F`$ contains the factors and $`W`$ the wide axes.
Empty products give one for the intercept and scalar slopes.

**Step 3.** `is_ref` tests $`\sum_j |B_{rj}|=0`$. Omit such rows unless
`keep_reference` is true.

## What must not change

Use the stored positions even if the same factor has several codings.
These rows describe one term. Other terms can contribute at a reference level.

## Decisions

None recorded

## Checks

`tests/testthat/test-cells.R` and `tests/testthat/test-maths-gaussian-joint.R`.
