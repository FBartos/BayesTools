<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Random slope scales from an assigned variance

Binds random leaves of [`bt_r2_budget()`](bt_r2_budget.md) to coefficient columns.

| | |
| --- | --- |
| Function | `bt_r2_sds()` in [R/r2-budget.R](../../R/r2-budget.R) |
| Refers to | [`bt_r2_budget()`](bt_r2_budget.md) |
| Referred to by | [`bt_r2_budget()`](bt_r2_budget.md) |
| Name also occurs in | none |

## Model and estimand of random SDs sharing a leaf

Given leaf variance $`v`$ in residual units and scale $`\sigma`$, split
$`v`$ over $`k`$ distinct SDs using $`P\sim\mathrm{Dirichlet}(a,\ldots,a)`$.
With column mean squares $`m_j`$ and SD labels $`o(j)`$, require

```math
\sum_{j:o(j)=h}m_j s_h^2=\sigma^2 vP_h.
```

This allocates the diagonal contributions. Correlations can add cross terms.

## Derivation

1. Group `moments` by `owner` into $`M_h=\sum_{o(j)=h}m_j`$.
   Use `each` $`a=1`$ for exact allocation or the declared per-SD
   concentration for the other kernels. One SD gets the whole leaf.
2. Solve for `relative` $`s_h/\sigma=\sqrt{vP_h/M_h}`$ and replicate
   by label. The extra marginal `shares` law for $`k>1`$ is
   $`\mathrm{Beta}(a,(k-1)a)`$ by summing the other Gamma amounts.

## What must not change

Random columns use mean squares, including any intercept. Columns with
a common SD also share one draw of its allocation. Only their sum has to be positive:
a contrast of a level without rows can be zero in the data.

## Decisions

None recorded

## Checks

* `tests/testthat/test-r2-budget.R`
* `tests/testthat/test-maths-allocation.R`
