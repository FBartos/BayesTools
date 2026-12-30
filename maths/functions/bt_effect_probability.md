<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Contrast prior with a shared multiplier

Averages coefficient laws to obtain the applied effect law.

| | |
| --- | --- |
| Function | `bt_effect_probability()` in [R/linear-probability.R](../../R/linear-probability.R) |
| Uses | `.draw_integer()`, `.effect_parts()`, `.multiplier_average()`, `.ordinate_error()`, [`bt_law_probability()`](bt_law_probability.md), [`bt_linear_density()`](bt_linear_density.md), [`bt_linear_partition()`](bt_linear_partition.md), [`bt_linear_probability()`](bt_linear_probability.md), [`bt_log_density()`](bt_log_density.md), [`bt_quantile()`](bt_quantile.md) |
| Used by | none |

## Model and estimand of a contrast of effects

After fixed multipliers, let $`S`$ be the common continuous multiplier
independent of the other prior coordinates $`X`$ under the inclusion event.
For $`T=a^\top X+S(b^\top X+d)`$, return density, strict tails and
atom probabilities. The multiplier can itself enter with weight $`d`$.

## Derivation

**Step 1.** `.effect_parts()` forms `parts` with rows $`a,b`$ and `direct`
$`d`$. A direct, always included source opens its event. Without
random scaling, evaluate the coefficients with the adjusted weights.

**Step 2.** Use `probe` avoiding coordinate cancellation and [`bt_linear_partition()`](bt_linear_partition.md)
to isolate fixed branches. At `place` $`(A,B)`$ the law is
$`A+BS`$. Add its `chance` times [`bt_law_probability()`](bt_law_probability.md).
Only $`B=0`$ leaves an atom.

**Step 3.** For the remaining branches, at `scale` $`s`$ put
$`u=\max_j|a_j+sb_j|`$ (`unit`). With
$`V_s=(a+sb)^\top X/u`$ and $`z=(t-ds)/u`$, `given` returns

```math
H(s)=[f_{V_s}(z)/u,P(V_s<z),P(V_s>z)]
```

with the fixed branches excluded and their mass left out.

**Step 4.** `.multiplier_average()` adds $`\int_0^1 H(F_S^{-1}(p))\,dp`$
since $`dp=f_S(s)\,ds`$. Compare full and half Legendre rules
on probability panels and subdivide at large discrepancies or tail steps.
A height behaving as $`1/s`$ near zero can give a divergent integral
when $`f_S(0)>0`$. Probe `small` scales and return a missing
density for a suspected pole or unresolved height.

## What must not change

Keep the joint multiplier in all terms. A moving point contributes a density. A missing density need not invalidate a tail.

## Decisions

None recorded

## Checks

* `tests/testthat/test-ordinates.R`
