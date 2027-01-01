<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Conditional densities of the total and of its share

| | |
| --- | --- |
| Function | `bt_total_budget_polar()` in [R/total-budget.R](../../R/total-budget.R) |
| Refers to | [`bt_ordinate()`](bt_ordinate.md), [`bt_total_budget()`](bt_total_budget.md), [`bt_total_budget_line()`](bt_total_budget_line.md), [`bt_total_budget_plan()`](bt_total_budget_plan.md) |
| Referred to by | none |
| Name also occurs in | none |

## Model and estimand of the density of the total and of the share

In [`bt_total_budget()`](bt_total_budget.md) return the kernel of the posterior of $`T`$ given
$`(R^*,\phi,u)`$, or of $`R^*`$ given $`(T,\phi,u)`$, for [`bt_ordinate()`](bt_ordinate.md).
Here $`\phi`$ is the division of $`R^*`$ between the open terms.

## Derivation

1. The prior is a product of the joint density $`f(T,R^*)`$ of `.budget_joint_density()`
   and the priors of $`\phi`$ and $`u`$. The kernel is therefore $`f(T',R^*)L`$ or
   $`f(T,r')L`$. Except under removal $`T`$ and $`R^*`$ are independent.
2. A new $`T'`$ multiplies all coordinates by $`T'/T`$. A new $`r'`$
   multiplies the coefficients by $`\sqrt{r'/r}`$ and sets the residual SD
   to $`T\sqrt{1-r'}`$. With a unit variance this is $`\sqrt{c(\psi)}\,\tau'`$,
   and the likelihood takes $`\tau'`$.
3. Integrate the share over the angle $`r=\sin^2a`$, with
   $`dr/da=\sin2a`$. For an order $`c`$ of $`f_{R^*}`$ at zero the
   density of the angle behaves as $`a^{2c-1}`$, which is bounded for
   $`c\ge1/2`$ up to a logarithm if both factors of $`R^*`$ have the order 1/2.
   The other end is analogous.
4. Under absorption and removal $`f(T,R^*)`$ depends on the open terms, whose
   concentrations define the strata.
5. Under removal with a closed term the limits are those of [`bt_total_budget_line()`](bt_total_budget_line.md), with
   $`\tau^2=T^2(1-R^*)`$.
6. IWMDE uses the normalized conditional density, as in [`bt_total_budget_plan()`](bt_total_budget_plan.md).

## What must not change

Hold the division and the directions fixed, not the coefficients.

## Decisions

`2026-12-31-heterogeneity-prior-is-the-total`

## Checks

`tests/testthat/test-total-budget.R`
