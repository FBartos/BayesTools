<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Precision of an average of posterior contributions

Estimates Monte Carlo uncertainty for densities and active mass in
[`bt_ordinate()`](bt_ordinate.md).

| | |
| --- | --- |
| Function | `.ordinate_precision()` in [R/ordinate-control.R](../../R/ordinate-control.R) |
| Refers to | [`bt_ordinate()`](bt_ordinate.md) |
| Referred to by | [`bt_ordinate()`](bt_ordinate.md) |
| Name also occurs in | `bt_ordinate()` |

## Model and estimand of ordinate precision

For independent stationary chains targeting the same posterior, let
$`X_i\ge0`$ be contributions with positive mean $`\mu`$ and finite
long-run variance. Estimate $`\sqrt{\mathrm{Var}(\bar X)}/\mu`$
and a diagnostic effective count allowing for unequal contributions,
serial dependence and chain disagreement.

## Derivation

**Step 1.** For chain lengths $`n_j`$ and total $`n`$, take nominal batch
size $`b=\max(2,\lfloor\sqrt{\min_j n_j}\rfloor)`$. Divide each
chain in order into $`\lfloor n_j/b\rfloor`$ nearly equal batches.
A batch mean of length $`m_k`$ has approximate variance
$`\tau^2/m_k`$ for common long-run variance $`\tau^2`$.
Pool the $`K`$ centered batch sums and divide by $`n`$:

```math
V_B=\frac{\sum_k m_k(\bar x_k-\bar x)^2}{(K-1)n}.
```

**Step 2.** Apply the same calculation to the $`J`$ chains in
`.between_mean_variance()`. For one chain set $`V_C=0`$,
otherwise

```math
V_C=\frac{\sum_j n_j(\bar x_j-\bar x)^2}{(J-1)n},\qquad \mathrm{relative}=\frac{\sqrt{\max(V_B,V_C)}}{\bar x}.
```

**Step 3.** The reciprocal sum of squared normalized weights is
$`K_w=(\sum x_i)^2/\sum x_i^2`$. For nonnegligible sample
variance $`s^2`$, compare `batch_variance` to $`s^2/n`$
and cap separately by the count giving variance `between`:

```math
\mathrm{ess}=\min\left[\frac{K_w}{\max(1,nV_B/s^2)},\frac{s^2}{V_C}\right].
```

Omit the cap when $`V_C=0`$. Constant contributions keep $`K_w`$.

## What must not change

Retain final draws. Return missing precision if any expected chain is
absent, has fewer than two batches, or the overall mean is zero.

## Decisions

None recorded

## Checks

`tests/testthat/test-mcse.R` and `tests/testthat/test-ordinates.R`
