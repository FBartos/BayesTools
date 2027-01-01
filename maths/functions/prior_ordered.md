<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Signed totals and monotone increments

`.structured_side()` binds this law to an ordered term. `.structured_plan()`
and `.structured_simulation()` use the same allocation owners.

| | |
| --- | --- |
| Function | `prior_ordered()` in [R/structured-laws.R](../../R/structured-laws.R) |
| Refers to | [`.design_codes()`](dot-design_codes.md) |
| Referred to by | [`.design_codes()`](dot-design_codes.md), [`.linear_projection_plan()`](dot-linear_projection_plan.md), [`.structured_bridge()`](dot-structured_bridge.md), [`.structured_recipe()`](dot-structured_recipe.md), [`bt_ordered_contrast()`](bt_ordered_contrast.md), [`bt_structured_rng()`](bt_structured_rng.md) |
| Name also occurs in | none |

## Model and estimand of ordered effects

In each slice let $`T`$ have the proper scalar law `total`, independently
of the allocations. Each ordered axis $`a`$ has fixed fractions or a
Dirichlet vector $`p_a`$ with positive concentrations. For a vector of
length $`K`$, relative to its first $`K-1`$ fractions, the density is

```math
f(p)=\frac{\Gamma(\sum_j\alpha_j)}{\prod_j\Gamma(\alpha_j)}\prod_{j=1}^K p_j^{\alpha_j-1},\qquad p_j>0,\quad\sum_j p_j=1.
```

Distinct owners are independent. Matching `id` on the same axis in the
same predictor shares the allocation. Given term gate $`D`$, the fitted
increment and unshifted effect at ordered levels $`\ell`$ are

```math
\beta_j=DT\prod_a p_{a,j_a},\qquad F(\ell)=DT\prod_a\sum_{j_a\le\ell_a-h}p_{a,j_a}.
```

Here $`h=1`$ for cumulative coding and $`h=0`$ for cumulative levels.

## Derivation

1. A cumulative column of [`.design_codes()`](dot-design_codes.md) switches on at level
   $`j_a+h`$. Summing the increments over this rectangle factors into
   the displayed product. Each last-level sum is one, so the top corner
   gives the gated total, even for a negative effect.
2. `.structured_side()` gives each combination of other factor columns and
   multi-column numeric coordinates its own total. `own$at` indexes the
   corresponding fraction. A single increment has mass one at share one.
   Otherwise the default $`\alpha_j=1`$ gives density $`(K-1)!`$.
3. For an open gate multiply the fixed shares into `fixed`. Any remaining
   random product has support closure $`[0,1]`$. Thus for total endpoints
   $`L,U`$ and fixed product $`c>0`$, `limits` are $`c[L,U]`$ for
   fixed allocations or $`c[\min(0,L),\max(0,U)]`$ otherwise.
   A zero factor fixes the increment at zero.

## What must not change

The allocation survives a zero total. The product of axis shares generally
has fewer free coordinates than a simplex over all cells.

## Decisions

None recorded

## Checks

`tests/testthat/test-structured-laws.R` and `maths/checks/factor-maps-structured.wl`.
