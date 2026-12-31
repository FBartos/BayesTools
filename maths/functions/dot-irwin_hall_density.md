<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Density, nodes and tails for equally spaced weights

[`.ordered_simplex_nodes()`](dot-ordered_simplex_nodes.md) and [`.ordered_irwin_hall_product_prob()`](dot-ordered_irwin_hall_product_prob.md) use
this law for the projection of a flat simplex.

| | |
| --- | --- |
| Function | `.irwin_hall_density()` in [R/ordered-rules.R](../../R/ordered-rules.R) |
| Refers to | [`.ordered_irwin_hall_product_prob()`](dot-ordered_irwin_hall_product_prob.md), [`.ordered_simplex_nodes()`](dot-ordered_simplex_nodes.md) |
| Referred to by | [`.ordered_simplex_nodes()`](dot-ordered_simplex_nodes.md) |
| Name also occurs in | `.irwin_hall_cdf()`, `.irwin_hall_nodes()`, `.ordered_eval_component()`, `.ordered_irwin_hall_product_prob()`, `.ordered_smooth_t_prob()` |

## Model and estimand of the uniform sum

Let $`X_n=\sum_{j=1}^n U_j`$ for independent standard uniforms. Find
its density $`f_n(x)`$, its CDF and a rule for $`E[g(X_n)]`$.

## Derivation

**Step 1.** Start with unit density on the unit interval. Convolution gives
$`f_k(t)=\int_{t-1}^t f_{k-1}(s)\,ds`$. Repeated integration
differences yield truncated powers for $`k\ge2`$,

```math
f_k(t)=\frac{1}{(k-1)!}\sum_{i=0}^k(-1)^i {k\choose i}(t-i)_+^{k-1}.
```

**Step 2.** Split the binomial coefficient by Pascal's identity. Since
$`i{k-1\choose i}=(k-i){k-1\choose i-1}`$, collecting equal
powers in the two shifted sums gives

```math
f_k(t)=\frac{t f_{k-1}(t)+(k-t) f_{k-1}(t-1)}{k-1}.
```

Initialize the shifted columns of `B` at $`t=x-j+1`$ with
$`1_{[0,1)}(t)`$ so each internal knot counts once. At $`x=n`$
the extra rightmost entry receives zero weight. The standalone
density for $`n=1`$ includes both endpoints.

**Step 3.** `.irwin_hall_nodes()` multiplies unit-panel quadrature weights by
$`f_n`$. `.irwin_hall_cdf()` integrates to `z`, scaling the nodes
and weights to the length of the last partial interval. The density
has degree at most $`n-1`$ between integers.

## What must not change

Use the knots at every integer. The upper tail follows by reflection
$`P(X_n>z)=P(X_n<n-z)`$.

## Decisions

None recorded

## Checks

`tests/testthat/test-maths-contrasts.R` and `tests/testthat/test-ordinates.R`.
