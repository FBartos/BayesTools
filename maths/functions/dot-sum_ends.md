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
$`Y_g=\sum_k s_k(f_k+\sum_t c_{tk}T_t)`$ with $`s\sim\mathrm{Dirichlet}(\alpha)`$. The target is the set of
values at which the density of $`Y`$ has no finite, continuous value.

## Derivation

1. Near an end $`y_g`$ of a part, $`P(|Y_g-y_g|<\epsilon)`$ is of the order $`\epsilon^{a_g}`$. For an allocation
   $`y_g=f`$ if all shares but those of a set $`M`$ go to levels with the fixed amount $`f`$ and no total.
   The sum of the shares in $`M`$ is a beta variable with $`a_g=\sum_{k\in M}\alpha_k`$. Where all
   fixed amounts equal $`f`$, a single total near zero gives this end, too, with the order of its prior at zero.
2. For independent parts the orders add up at $`o+\sum_g y_g`$, $`a=\sum_g a_g`$. The density there is of the order
   $`\epsilon^{a-1}`$ and infinite for $`a<1`$.
3. For $`a=1`$ it is finite if all parts move to the same side, where the density jumps and its value is the limit from
   that side. With parts that move to both sides, it grows as $`-\log\epsilon`$ and is infinite.
4. For $`a>1`$, and at values that are not the end of every part, the density is finite.

## What must not change

An infinite density is reported as `Inf`, never as the large finite value of a numerical integral.

## Decisions

None recorded

## Checks

`tests/testthat/test-maths-contrasts.R`
