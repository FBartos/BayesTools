<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Contrast prior with a shared multiplier

Averages coefficient laws to obtain the applied effect law.

| | |
| --- | --- |
| Function | `bt_effect_probability()` in [R/linear-probability.R](../../R/linear-probability.R) |
| Refers to | [`bt_effect_draws()`](bt_effect_draws.md), [`bt_law_probability()`](bt_law_probability.md), [`bt_linear_partition()`](bt_linear_partition.md) |
| Referred to by | [`bt_effect_draws()`](bt_effect_draws.md) |
| Name also occurs in | none |

## Model and estimand of a contrast of effects

After fixed multipliers, let $`S`$ be the common continuous multiplier
independent of the other prior coordinates $`X`$ under the inclusion event.
For $`T=a^\top X+S(b^\top X+d)`$, return density, strict tails and
atom probabilities. The multiplier can itself enter with weight $`d`$.

## Derivation

1. `.effect_parts()` applies fixed multipliers before selecting the
   default event, so a zero multiplier can remove a gate retained by
   [`bt_effect_draws()`](bt_effect_draws.md). If all weights vanish, a named point multiplier
   yields a point at zero while numeric scaling alone can raise a
   constant-contrast error. With random scaling form rows $`a,b`$
   and direct weight $`d`$. A direct, always included source opens its event.
2. Use `probe` avoiding coordinate cancellation and [`bt_linear_partition()`](bt_linear_partition.md)
   to isolate fixed branches. At `place` $`(A,B)`$ the law is
   $`A+BS`$. Add its `chance` times [`bt_law_probability()`](bt_law_probability.md).
   Only $`B=0`$ leaves an atom.
3. For the remaining branches, at `scale` $`s`$ put
   $`u=\max_j|a_j+sb_j|`$ (`unit`). With
   $`V_s=(a+sb)^\top X/u`$ and $`z=(t-ds)/u`$, `given` returns
   $`H(s)=[f_{V_s}(z)/u,P(V_s<z),P(V_s>z)]`$, excluding fixed branches.
4. `.multiplier_average()` adds $`\int_0^1 H(F_S^{-1}(p))\,dp`$
   since $`dp=f_S(s)\,ds`$. Small scales probe for a divergent
   height proportional to $`1/s`$. A suspected pole gives a missing density.
   For $`T=SX`$ with $`S>0`$, conditioning on $`X`$
   instead gives the right limit $`f_S(0+)\int_{x>0}dP_X(x)/x`$ when
   dominated convergence applies. Averaging at zero can miss this
   limit because every conditional height there may vanish.

## What must not change

Keep the joint multiplier in all terms. A moving point contributes a density. A missing density need not invalidate a tail.

## Decisions

None recorded

## Checks

* `tests/testthat/test-ordinates.R`
