<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Term-specific factor columns in R formulas

[`bt_design()`](bt_design.md) uses this layout to reproduce the training model matrix.

| | |
| --- | --- |
| Function | `.r_coding()` in [R/design-R.R](../../R/design-R.R) |
| Refers to | [`.design_codes()`](dot-design_codes.md), [`bt_design()`](bt_design.md) |
| Referred to by | [`bt_design()`](bt_design.md) |
| Name also occurs in | `.design_build()` |

## Model and estimand of R factor coding

In R mode the product columns for a term must equal those assigned by
`model.matrix()` under its requested contrasts and indicator promotions.
The same factor can therefore encode differences in one term and separate
level coefficients in another.

## Derivation

**Step 1.** For axis $`v`$ and term $`t`$, `incidence` zero omits the axis,
one requests contrasts and two requests all indicators. Without an
intercept promote the first factor occurrence in term order.

**Step 2.** With the term override or default matrix $`C_v`$ from [`.design_codes()`](dot-design_codes.md),
the corresponding entry at level $`\ell`$ is

```math
a_{vtj}(\ell)=C_v[\ell,j]\quad\text{for code 1},\qquad a_{vtj}(\ell)=1[\ell=j]\quad\text{for code 2}.
```

Thus in a formula with only a factor main effect and its interaction
with a numeric predictor, each promoted interaction coefficient is the
slope for that level. Promotion of a fixed logical axis requires
conversion to a factor or standardized numeric predictor. Random logical
axes keep just TRUE even after overrides and promotion.

**Step 3.** Append each required matrix once to `codes`. `positions` selects its
columns per term. `.check_r_matrix()` compares products to `model.matrix()`
after numeric axis transformations and before column shifts, dropping
promoted random FALSE cells.

## What must not change

Promotion takes precedence over term overrides. Prediction must retain
the selected positions even when a level disappears.

## Decisions

None recorded

## Checks

`tests/testthat/test-design-R.R`.
