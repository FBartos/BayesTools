<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Infinite densities and jumps of a sum over allocations

Finds the values at which the density of a sum of independent parts is infinite, has a narrow peak or jumps.

| | |
| --- | --- |
| Function | `.sum_ends()` in [R/ordered-eval.R](../../R/ordered-eval.R) |
| Refers to | none |
| Referred to by | none |
| Name also occurs in | `.ordered_sum_law()` |

## Model and estimand of the ends of a sum

The sum is $`Y=o+\sum_g Y_g`$. A part is a scalar law or an allocation
$`Y_g=\sum_k s_k(f_k+\sum_t c_{kt}T_t)`$ with $`s\sim\mathrm{Dirichlet}(\alpha)`$. The target is the set of
values at which the density of $`Y`$ has no finite, continuous value, and the order of the density there.

## Derivation

1. An end of an allocation is a value $`y_g`$ that the amount $`f_k+\sum_t c_{kt}T_t`$ of a set $`K`$ of levels takes while
   some totals $`V`$ are at an end of their own law, if no other total has a coefficient in $`K`$. An end of a total is a bound
   of its support, or zero. All shares outside of $`K`$ are then close to zero.
2. $`P(|Y_g-y_g|<\epsilon)`$ for such a corner is of the order $`\epsilon^{a}`$, $`a=\sum_{k\notin K}\alpha_k+\sum_{t\in V}a_t`$, where
   $`a_t`$ is the order of the prior of $`T_t`$ at its end. The smallest of these orders counts. In logarithms of the distances
   the corners with a common level and the same ends of their common totals are vertices of one linear program. If two of them
   have the smallest order, a whole edge has it, which adds a factor $`\log(1/\epsilon)`$.
3. For independent parts the orders add up at $`o+\sum_g y_g`$, $`a=\sum_g a_g`$, and the density there is of the order
   $`\epsilon^{a-1}`$ with the logarithms of all parts. It is infinite for $`a<1`$.
4. For $`a=1`$ it is infinite, too, with a logarithm, or if parts move to both sides, which adds one. Otherwise
   it jumps, and the density has no single value.
5. For $`a>1`$ the density is finite, and zero at the lowest or highest value of the sum.

## What must not change

An infinite density is reported as `Inf`, never as the value of a numerical integral. One that jumps has an infinite error,
as its value next to the jump is only good enough for a curve.

## Decisions

None recorded

## Checks

`tests/testthat/test-maths-contrasts.R`
