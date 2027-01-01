<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Coefficients in original predictor units

Used by [`bt_original_design()`](bt_original_design.md) and coefficient summaries.

| | |
| --- | --- |
| Function | `bt_basis()` in [R/design.R](../../R/design.R) |
| Refers to | [`.r_shift()`](dot-r_shift.md), [`bt_original_design()`](bt_original_design.md) |
| Referred to by | [`.r_shift()`](dot-r_shift.md), [`bt_basis_inputs()`](bt_basis_inputs.md), [`bt_design()`](bt_design.md), [`bt_original_design()`](bt_original_design.md) |
| Name also occurs in | `bt_basis_inputs()`, `bt_original_design()` |

## Model and estimand of the coefficient map

Given the fitted design $`X`$ and its uncentered, unscaled counterpart
$`X_0`$, find $`M`$ such that $`Xb=X_0Mb`$ for every coefficient
vector and every admissible predictor row. Include a derived constant in
$`X_0`$ if needed. The map acts on the outputs of trained calls.

## Derivation

**Step 1.** For a product with numeric axes $`A`$ and factor product $`F`$,
distribute the constants in each centered coordinate:

```math
F\prod_{v\in A}\frac{x_v-c_v}{s_v}=\frac{F}{\prod_{v\in A}s_v}\sum_{B\subseteq A}\prod_{v\in B}x_v\prod_{v\in A\setminus B}(-c_v).
```

Start `map` at the identity. For each axis divide its active rows
by `scale` and subtract `center` times each divided row from its lower
product. Later axes act on these updated rows. Thus a two-way slope
contributes $`c_1c_2 b_{12}/(s_1s_2)`$ to the intercept.

**Step 2.** `.design_shift_rows()` finds that lower product by its positions.
A missing factor can supply one by summing all indicators or using
the first cumulative-levels column. For R coding [`.r_shift()`](dot-r_shift.md) supplies
expansion weights. A missing constant can use the `induced` row.
Other unresolved shifts require [`bt_original_design()`](bt_original_design.md).

**Step 3.** For column shift $`q`$ the predictor loses the constant
$`q^\top b`$. With fitted intercept selector $`e_0`$,
`.design_unshift()` replaces $`M`$ by $`M-(Me_0)q^\top`$.
A joined design assigns each map to a square diagonal block, so it
fails if a component adds a derived intercept row.

## What must not change

Preserve the predictor off the training support. A derived intercept
is determined by fitted coefficients. This deterministic map changes
no density and applies no model-specific multiplier.

## Decisions

`2026-10-26-one-predictor-scale-per-summary`

## Checks

`tests/testthat/test-design.R` and `tests/testthat/test-maths-factor-maps.R`.
