<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Conditional cumulative probability and both tails

Provides prior probabilities and the tails used to invert a mixture.

| | |
| --- | --- |
| Function | `bt_cdf()` in [R/laws.R](../../R/laws.R) |
| Uses | `.correlation_inverse()`, [`.law_context()`](dot-law_context.md), `.law_error()`, `.law_logdiff()`, `.law_tail()`, `.law_values()`, [`.mixture_cdf_eval()`](dot-mixture_cdf_eval.md), `.require_proper()` |
| Used by | [`.mixture_cdf_eval()`](dot-mixture_cdf_eval.md), [`.ordered_smooth_t_prob()`](dot-ordered_smooth_t_prob.md), [`bt_prepare_plot.bt_law()`](bt_prepare_plot.bt_law.md) |

## Model and estimand of the right-continuous CDF

For a proper prior $`X`$, return $`P(X\le x)`$. The companion
`.law_log_tails()` gives its log and $`\log P(X>x)`$.

## Derivation

**Step 1.** For a point at $`m`$, use $`1[x\ge m]`$. Continuous laws give
zero at or below `lower` and one at or above `upper`.

**Step 2.** With the base CDF $`F`$, survival $`S`$ and normalizer $`Z`$
from [`.law_context()`](dot-law_context.md), the interior probabilities are

```math
P(X\le x)=[F(x)-F(L)]/Z=[S(L)-S(x)]/Z,
```

```math
P(X>x)=[F(U)-F(x)]/Z=[S(x)-S(U)]/Z.
```

`mass` uses the context's tail. For both log tails `left_half`
chooses the differences in $`F`$ when $`F(x)\le 1/2`$, otherwise
in $`S`$. Subtract `log_mass` from `num_lo` and `num_hi`.

**Step 3.** A symmetric nonlocal prior has exactly half its mass on each side.
For increasing correlation maps use the inverse image. For mixtures
use [`.mixture_cdf_eval()`](dot-mixture_cdf_eval.md).

## What must not change

Include the atom at the query in the lower tail only. Preserve the
smaller probability without subtracting a rounded CDF from one.

## Decisions

None recorded

## Checks

`tests/testthat/test-laws.R`, `tests/testthat/test-maths-t1.R`
