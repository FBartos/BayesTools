<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Joint prior draws of structured terms

`.structured_simulation()` also generates draws with given gates.

| | |
| --- | --- |
| Function | `bt_structured_rng()` in [R/structured-laws.R](../../R/structured-laws.R) |
| Refers to | [`.structured_bridge()`](dot-structured_bridge.md), [`.structured_recipe()`](dot-structured_recipe.md), [`bt_prior_draws()`](bt_prior_draws.md), [`prior_g()`](prior_g.md), [`prior_ordered()`](prior_ordered.md) |
| Referred to by | none |
| Name also occurs in | none |

## Model and estimand of the structured prior population

A row samples the joint prior of the structured coordinates and their
monitors from [`.structured_recipe()`](dot-structured_recipe.md). Given gates and shared sources,
each unit uses fresh independent innovations. The output is in fitted
coordinates, before formula multipliers.

## Derivation

**Step 1.** Here gates are independent draws from `plan$inclusion`. For a compiled
model, [`bt_prior_draws()`](bt_prior_draws.md) supplies joint states to `.structured_simulation()`.
Generate each group scale, slab variance and allocation once per row.

**Step 2.** For Dirichlet shares draw independent $`Y_j\sim\Gamma(\alpha_j,1)`$
with unit rate. Put $`Y_j=t p_j`$, $`t=\sum Y_j`$. The determinant
$`t^{K-1}`$ leaves the joint density

```math
\frac{t^{A-1}e^{-t}}{\Gamma(A)} f(p),\qquad A=\sum_j\alpha_j,
```

with $`f`$ from [`prior_ordered()`](prior_ordered.md). Divide `raw` by row sums.

**Step 3.** When any shape is below one half, use the independent beta fractions
derived in [`.structured_bridge()`](dot-structured_bridge.md). Each logit is the log ratio of two
independent unit-rate gamma draws with the beta shapes. For small
$`a`$, generate $`Y=G U^{1/a}`$ with $`G\sim\Gamma(a+1,1)`$
independent of uniform $`U`$. Indeed, for $`y>0`$,

```math
f_Y(y)=\int_y^\infty \frac{a y^{a-1}}{g^a}\frac{g^a e^{-g}}{\Gamma(a+1)}\,dg=\frac{y^{a-1}e^{-y}}{\Gamma(a)}.
```

`draw_log_gamma` takes logs before the power. `rem` carries the unused
fraction. Both generators give the same allocation law.

**Step 4.** Multiply totals by `.ordered_shares()`, normals by `.structured_sd()`
or transform the active normals as in [`prior_g()`](prior_g.md). Select the gated
branch, retaining `events` and source-based `atom` flags.

## What must not change

Keep shared draws aligned across units, including allocations of closed terms.

## Decisions

None recorded

## Checks

`tests/testthat/test-structured-laws.R` and `tests/testthat/test-shared-g.R`.
