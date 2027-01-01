<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Center, scale and limits of a divided total along a line

| | |
| --- | --- |
| Function | `bt_total_budget_line()` in [R/total-budget.R](../../R/total-budget.R) |
| Refers to | [`bt_total_budget()`](bt_total_budget.md), [`bt_total_budget_density()`](bt_total_budget_density.md) |
| Referred to by | [`bt_total_budget_plan()`](bt_total_budget_plan.md), [`bt_total_budget_polar()`](bt_total_budget_polar.md) |
| Name also occurs in | `bt_total_budget_plan()` |

## Model and estimand of a line through a divided total

For a draw $`(\beta,\tau)`$ of [`bt_total_budget()`](bt_total_budget.md) that moves by $`s`$ times a
direction, return the center and scale on which the prior density varies in
$`s`$, and the interval of $`s`$ around zero inside the support.

## Derivation

1. $`T^2(s)`$ and $`U(s)`$ are quadratic functions
   $`q_0+q_1s+q_2s^2`$ with minimum $`m`$ at $`s_0=-q_1/(2q_2)`$. Then
   $`q(s)=m+q_2(s-s_0)^2`$, which doubles at the distance
   $`\sqrt{m/q_2}`$ (`scale`).
2. The density of [`bt_total_budget_density()`](bt_total_budget_density.md) is a function of powers of
   $`T^2`$, $`U`$ and $`V_j`$. Use the smaller of the scales of $`T^2`$ and
   $`U`$. The coordinate $`\operatorname{asinh}((s-s_0)/\mathrm{scale})`$ is
   linear near $`s_0`$ and logarithmic far from it. It is a scale for integration.
   The density still has a cusp, a zero or a pole where a term passes through
   $`V_j=0`$ with $`\alpha_j\ne d_j/2`$, and the kinks of the priors.
3. The support is $`\tau\ge0`$, the range of $`T`$ and the range of the share,
   each a quadratic inequality in $`s`$ that holds at zero.
   `.quadratic_limits()` gives the nearest roots on both sides. The range of the share
   applies only with an open term.
4. Under removal with a closed term the declared total is larger than the realized one and the
   declared share is larger than the realized one. Their lower limits $`T_l`$ and $`R_l`$ hold for some
   variance of the closed terms if $`\tau^2\ge T_l^2(1-R_u)`$ and
   $`\tau^2\le T_u^2(1-R_l)`$. The first one always holds if $`R_u=1`$.

## What must not change

The center and scale only choose a coordinate for the integration. The limits are
part of the prior.

## Decisions

None recorded

## Checks

`tests/testthat/test-total-budget.R`
