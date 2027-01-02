<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Product columns and averages over factor levels

[`bt_design()`](bt_design.md) and `bt_design_at()` evaluate the same basis on any rows.

| | |
| --- | --- |
| Function | `.design_matrix()` in [R/design.R](../../R/design.R) |
| Refers to | [`bt_design()`](bt_design.md) |
| Referred to by | [`bt_design()`](bt_design.md), [`bt_term_cells()`](bt_term_cells.md) |
| Name also occurs in | `.design_build()`, `bt_design_at()`, `bt_design_rounding()` |

## Model and estimand of design evaluation

Conditional on training data and coefficients $`b`$, the linear predictor
is $`\eta_i=\sum_j X_{ij}b_j`$. For the factors in `average` return
columns whose product with $`b`$ equals the uniform mean of $`\eta_i`$
over their full Cartesian level grid, holding other axes fixed.

## Derivation

**Step 1.** For axis $`v`$, the position `rank` $`r_{jv}=0`$ contributes one.
Otherwise `values` is the selected numeric column
$`(x_{iv,r}-c_{vr})/s_{vr}`$ or the level entry
$`C_v[\ell_{iv},r]`$. Here $`x`$ includes trained calls,
$`c`$ is `center` and $`s`$ is `scale`.

**Step 2.** Write these entries as $`a_{ijv}`$. Each product contains at most one
column per axis, so finite summation over the grid separates:

```math
X_{ij}=\prod_{v\notin A}a_{ijv}\prod_{v\in A}\left[\frac1{k_v}\sum_{\ell=1}^{k_v}a_{ijv}(\ell)\right]-q_j.
```

`out` accumulates the products. Centered contrast means are exactly zero.
Subtract the saved column `shift` $`q_j`$ last (zero when absent).

## What must not change

Average on the linear predictor scale, with equal mass on every declared
level including unobserved levels. Preserve the shift even for a zero product.

## Decisions

None recorded

## Checks

`tests/testthat/test-design-R.R` and `tests/testthat/test-maths-factor-maps.R`.
