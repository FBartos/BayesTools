<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Density of an observation given the others with the same effect

Compiled integrals of `bt_deleted_loglik()` over the effect of a deleted observation.

| | |
| --- | --- |
| Function | `bt_deleted_loglik()` in [R/deleted-loglik.R](../../R/deleted-loglik.R) |
| Refers to | [`bt_averaged_loglik()`](bt_averaged_loglik.md) |
| Referred to by | none |
| Name also occurs in | `src/deleted_rows.h`, `src/row-families.cpp` |

## Model and estimand of a deleted observation

At each draw the location of row $`j`$ is $`c_j+M_jz`$ with one effect $`z\sim N(0,1)`$ of all rows. With the densities
$`f_j`$ of the rows given their locations, the score of row $`i`$ is

```math
\log p(y_i\mid y_{-i})=\log\int\varphi(z)\prod_jf_j\,dz-\log\int\varphi(z)\prod_{j\ne i}f_j\,dz.
```

## Derivation

1. `bt_deleted_rows` evaluates both integrands at the same nodes $`a+kh`$ of the trapezoidal rule. The second sum leaves out
   the term of row $`i`$. Terms of $`\log f_i`$ without $`z`$ cancel except in row $`i`$, and `rest()` adds them.
2. Newton steps from `start`, each at most five SDs $`P^{-1/2}`$, give a node $`a`$ near the maximum of the first log
   integrand. Its curvature there is $`-P`$, and $`P`$ is at least one. The step is $`h=\min\{.84P^{-1/2},.7/\max_j(|M_j|/s_j)\}`$, as in [`bt_averaged_loglik()`](bt_averaged_loglik.md).
   Here $`s_j`$ is the unit in which $`f_j`$ changes with its location: the scale $`\sigma`$ of Student errors,
   $`1/\mathrm{disc}`$ of ordered categories, and one for a log, logit or similar link.
3. Nodes are added on each side until every integrand decreases and is below $`e^{-20}`$ of its maximum.
4. The weights of `nodes` are the normalized second integrand, so that they average any function of $`z`$ over
   $`p(z\mid y_{-i})`$.

## What must not change

Both integrals use the same nodes, and the placement of the nodes has no effect on the target.

## Decisions

`2027-01-01-loo-averages-over-effects`

## Checks

`tests/testthat/test-deleted-loglik.R`
