<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Range of a contrast of coordinates of a divided total

| | |
| --- | --- |
| Function | `.budget_range()` in [R/total-budget.R](../../R/total-budget.R) |
| Refers to | [`bt_total_budget()`](bt_total_budget.md) |
| Referred to by | [`bt_continuous_support()`](bt_continuous_support.md) |
| Name also occurs in | `.budget_laws()`, `.linear_limits()` |

## Model and estimand of the range of a divided total

For weights $`w_j`$ of the coefficients and $`w_\tau`$ of the residual SD in
[`bt_total_budget()`](bt_total_budget.md), return the smallest and largest value of
$`\sum_jw_j^\top\beta_j+w_\tau\tau`$ over the support of the prior, given the
known states of gates.

## Derivation

1. With $`s_j=\lVert M_j^{-1/2\top}w_j\rVert`$, the largest value of
   $`w_j^\top\beta_j`$ over directions is $`\sqrt{V_j}s_j`$.
2. For a share $`r`$ of the open terms, Cauchy's inequality gives
   $`\max_\phi\sum_j\sqrt{r\phi_j}s_j=s\sqrt r`$ with $`s^2=\sum_js_j^2`$
   (`size`). The multiple of $`T`$ is between
   $`-s\sqrt r+w_\tau\sqrt{1-r}`$ and $`s\sqrt r+w_\tau\sqrt{1-r}`$.
3. For $`w_\tau>0`$ the upper one has its maximum at
   $`r=s^2/(s^2+w_\tau^2)`$ (`best`), or at the nearest possible share.
   Multiply the ends by the limits of $`T`$.
4. One coefficient that is always open has only the two values
   $`\pm s\sqrt r`$, which gives two intervals.
5. Under removal with a closed term the multiple is $`\pm s\sqrt{RX}+w_\tau\sqrt{1-R}`$
   with $`X\in(0,1)`$. It is linear in $`\sqrt X`$, so that its limits are those
   for $`X=0`$ and $`X=1`$ over the range of $`R`$. The range of a
   unit variance is not known here, so that $`\tau`$ then counts as unbounded.

## Decisions

None recorded

## Checks

`tests/testthat/test-total-budget.R`
