<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Factor coefficients in the declared basis

[`bt_design()`](bt_design.md) and the exported contrast constructors use these matrices.

| | |
| --- | --- |
| Function | `.design_codes()` in [R/design.R](../../R/design.R) |
| Refers to | [`bt_design()`](bt_design.md), [`prior_ordered()`](prior_ordered.md) |
| Referred to by | [`.r_coding()`](dot-r_coding.md), [`bt_design()`](bt_design.md), [`bt_term_cells()`](bt_term_cells.md), [`prior_ordered()`](prior_ordered.md) |
| Name also occurs in | `.check_r_matrix()`, `.design_build()`, `.factor_contrast()`, `.r_coding()` |

## Model and estimand of factor effects

For $`k`$ levels, let $`f=C\beta`$ be the unshifted effects, or slopes
per unit of the other coordinate in an interaction. Centered contrasts give
$`\sum_i f_i=0`$. In an additive model with other unshifted terms zero,
the equal-level mean is $`b_0-q^\top b`$ for column shifts $`q`$ and
coefficients $`b`$. It equals the intercept $`b_0`$ when shifts vanish.

## Derivation

**Step 1.** Independent coding takes $`C=I_k`$, so $`\beta_i=f_i`$.
Treatment drops column one, giving $`f_1=0`$ and
$`\beta_j=f_{j+1}-f_1`$. A separate intercept adds to every level.

**Step 2.** Cumulative levels use $`C_{ij}=1[i\ge j]`$.
Hence $`\beta_1=f_1`$ and $`\beta_j=f_j-f_{j-1}`$ thereafter.
Cumulative coding drops column one, fixing $`f_1=0`$ and leaving
$`\beta_j=f_{j+1}-f_j`$. [`prior_ordered()`](prior_ordered.md) constrains the increments.

**Step 3.** Helmert column $`h_j`$ has $`-1`$ in rows one through $`j`$,
$`j`$ in the next row and zeros below. It sums to zero, is orthogonal
to later columns (constant on its support), and has squared norm
$`j(j+1)`$. For `diagonal` $`\delta`$ the centered matrix is

```math
C_j=h_j/\sqrt{\delta j(j+1)},\quad C^\top C=I/\delta,\quad CC^\top=(I-\mathbf1\mathbf1^\top/k)/\delta.
```

The last identity follows because the normalized columns span the
centered space. Thus $`\beta=\delta C^\top f`$, or

```math
\beta_j=\sqrt{\frac{\delta j}{j+1}}\left(f_{j+1}-\frac{1}{j}\sum_{i=1}^j f_i\right).
```

**Step 4.** Orthonormal coding uses $`\delta=1`$. Mean-difference coding uses
$`\delta=1-1/k`$, giving row norm one. For covariance
$`\tau^2 I`$ on coefficients the level variance is
$`\tau^2(1-1/k)/\delta`$. Binary mean-difference coding gives
$`(-1,1)^\top`$, so the slope is half the level difference.

## What must not change

Preserve the level order, signs and normalization. With an intercept and
full indicators the term coefficients need not be separately identified
by the likelihood. Disabling contrasts gives indicators. Only independent
and cumulative-levels coding allow a single level.

## Decisions

`2026-10-31-centered-contrasts-have-a-fixed-basis`

## Checks

`tests/testthat/test-design.R` and `tests/testthat/test-maths-factor-maps.R`.
