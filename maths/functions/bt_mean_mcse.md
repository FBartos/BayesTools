<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Monte Carlo standard error of the pooled mean

Combines [`.long_run_variance()`](dot-long_run_variance.md) and `.between_mean_variance()` for posterior
summaries, state occupancies and bridge scores.

| | |
| --- | --- |
| Function | `bt_mean_mcse()` in [R/mcse.R](../../R/mcse.R) |
| Refers to | [`.long_run_variance()`](dot-long_run_variance.md) |
| Referred to by | [`.bridge_discrete_diagnostics()`](dot-bridge_discrete_diagnostics.md), [`.evidence_error_pct()`](dot-evidence_error_pct.md), [`.long_run_variance()`](dot-long_run_variance.md), [`bt_chain_stats()`](bt_chain_stats.md), [`bt_gaussian_inclusion()`](bt_gaussian_inclusion.md), [`bt_gaussian_ordinate()`](bt_gaussian_ordinate.md), [`bt_shape_ordinate()`](bt_shape_ordinate.md) |
| Name also occurs in | `.bridge_discrete_diagnostics()`, `.bridge_uncertainty()`, `.evidence_error_pct()`, `bt_gaussian_inclusion()`, `bt_gaussian_ordinate()`, `bt_shape_ordinate()`, `src/bt_bridge_core.h` |

## Model and estimand of the pooled mean error

For independent stationary chains targeting the same expectation, let
$`n_j`$ be their lengths, $`N=\sum_j n_j`$ and $`u_j`$ their means.
Estimate the sampling SD of $`u=\sum_j n_j u_j/N`$. For a conditional
mean $`\mu=E[X\mid E]`$, the ratio of event totals to counts has
first-order score $`I_E(X-\mu)/P(E)`$. Insert the sample estimates
and keep zero scores outside the event.

## Derivation

**Step 1.** Independence gives `within` by substituting $`L_j/n_j`$ for
$`\mathrm{Var}(u_j)`$ in $`\sum_j(n_j/N)^2\mathrm{Var}(u_j)`$.

**Step 2.** If all $`L_j=L`$, then $`E[\sum_j n_j(u_j-u)^2]\simeq(k-1)L`$
for $`k`$ chains. Centering subtracts $`N\mathrm{Var}(u)\simeq L`$
from the sum of $`k`$ contributions. Thus the two variance estimates are

```math
W=\sum_j n_j\widehat L_j/N^2,\qquad B=\frac{\sum_j n_j(u_j-u)^2}{N(k-1)}.
```

**Step 3.** Set $`B=0`$ for one chain. Compute on scores divided by `scale`
(largest absolute value when positive), then return
$`\mathrm{scale}\sqrt{\max(W,B)}`$.

## What must not change

Use chain lengths even for unequal chains. A constant trace gives no
information about unvisited states. Bridge scores use the same calculation
in `chain_mean_mcse()`.

## Decisions

None recorded

## Checks

* `tests/testthat/test-mcse.R`
* `tests/testthat/test-maths-evidence.R`
