<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Product density at zero for shares of one sign

Used by the affine Beta, three-weight and uniform-sum product integrals.

| | |
| --- | --- |
| Function | `.ordered_zero_density_onesign()` in [R/ordered-boundaries.R](../../R/ordered-boundaries.R) |
| Refers to | [`.ordered_inv_abs_moment()`](dot-ordered_inv_abs_moment.md) |
| Referred to by | [`.ordered_affine_beta_prob()`](dot-ordered_affine_beta_prob.md), [`.ordered_dirichlet3_product_prob()`](dot-ordered_dirichlet3_product_prob.md), [`.ordered_irwin_hall_product_prob()`](dot-ordered_irwin_hall_product_prob.md), [`.ordered_scaled_beta_prob()`](dot-ordered_scaled_beta_prob.md) |
| Name also occurs in | `.ordered_affine_beta_prob()`, `.ordered_dirichlet3_product_prob()`, `.ordered_irwin_hall_product_prob()` |

## Model and estimand of the product limit

Let $`Y=\epsilon HUT`$, where $`\epsilon=\pm1`$, $`H`$ is positive
and bounded away from zero, $`U\sim\mathrm{Beta}(A,B)`$ or identically
one, and the continuous total $`T`$, $`H`$ and $`U`$ are independent.
Find the density limit from inside the support at zero. If both sides
occur, a common limit is required.

## Derivation

**Step 1.** Factor out `inv_s_tilde` $`=E[1/H]`$. For a side of the total
with order $`r`$, conditioning on $`U=u`$ introduces $`1/u`$.
Near zero the part with both factors small is proportional to

```math
|y|^{r-1}\int_{|y|/\delta}^{\delta} u^{A-r-1}\,du
```

for fixed small $`\delta`$. This gives order $`\min(A,r)`$
with a log multiplier at equality. A smaller order than one or
two unit orders gives infinity. Two orders above one give zero.

**Step 2.** For $`r=1<A`$, multiply the total's limit `c_eff` by
$`B(A-1,B)/B(A,B)=(A+B-1)/(A-1)`$ and `inv_s_tilde`.
For constant $`U`$ use factor one and order infinity.

**Step 3.** For $`A=1<r`$, condition on the total instead. The Beta density
at zero is $`B`$, so each supported side gives
$`B M_\pm E[1/H]`$ from [`.ordered_inv_abs_moment()`](dot-ordered_inv_abs_moment.md).
`s_sign` only exchanges the two limits. The code checks agreement
to $`10^{-6}`$ times the larger of one and the two compared values.

## What must not change

Compare the two sides when both exist. Adding two equal limits would
double the density. A divergent density does not create an atom.

## Decisions

None recorded

## Checks

`tests/testthat/test-ordinates.R`.
