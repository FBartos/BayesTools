<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Conditional densities of the total and of its share

| | |
| --- | --- |
| Function | `bt_total_budget_polar()` in [R/total-budget.R](../../R/total-budget.R) |
| Refers to | [`bt_ordinate()`](bt_ordinate.md), [`bt_total_budget()`](bt_total_budget.md), [`bt_total_budget_plan()`](bt_total_budget_plan.md) |
| Referred to by | none |
| Name also occurs in | none |

## Model and estimand of the density of the total and of the share

In [`bt_total_budget()`](bt_total_budget.md) return the kernel of the posterior of $`T`$ given
$`(R^*,\phi,u)`$, or of $`R^*`$ given $`(T,\phi,u)`$, for [`bt_ordinate()`](bt_ordinate.md).

## Derivation

1. The prior is a product of the priors of $`T`$, $`R^*`$, $`\phi`$ and
   $`u`$. The kernel is therefore $`f_T(T')L`$ or $`f_{R^*}(r')L`$.
2. A new $`T'`$ multiplies all coordinates by $`T'/T`$. A new $`r'`$
   multiplies the coefficients by $`\sqrt{r'/r}`$ and sets
   $`\tau'=T\sqrt{1-r'}`$.
3. Integrate the share over the angle $`r=\sin^2a`$, with
   $`dr/da=\sin2a`$, whose density is bounded for shapes of at least one half.
4. Under removal $`f_{R^*}`$ depends on the open terms, whose
   concentrations define the strata.
5. IWMDE uses the normalized conditional density, as in [`bt_total_budget_plan()`](bt_total_budget_plan.md).

## What must not change

Hold the division and the directions fixed, not the coefficients.

## Decisions

`2026-12-31-heterogeneity-prior-is-the-total`

## Checks

`tests/testthat/test-total-budget.R`
