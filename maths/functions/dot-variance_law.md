<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Density and lower tail of the variance product

Integrates the positive quantities underlying [`bt_r2_probability()`](bt_r2_probability.md).

| | |
| --- | --- |
| Function | `.variance_law()` in [R/r2-law.R](../../R/r2-law.R) |
| Refers to | [`.share_nodes()`](dot-share_nodes.md), [`bt_r2_probability()`](bt_r2_probability.md) |
| Referred to by | [`.share_nodes()`](dot-share_nodes.md), [`bt_r2_probability()`](bt_r2_probability.md) |
| Name also occurs in | `.resolve_variance_law()` |

## Model and estimand of a product with a transformed total

Let $`B`$ be the product of independent shares, independent of total
$`r`$, retained fraction $`S`$ (default one) and optional unit-variance
kernel $`U`$, all mutually independent. For a positive threshold $`t`$
compute $`P(Y<t)`$ and $`f_Y(t)`$ for

```math
Y=B\,r/(1-r),\quad B\,U^2 r/(1-r),\quad\text{or}\quad B\,Sr/(1-r+rS).
```

In the last case $`B`$ is a fraction within the retained budget.

## Derivation

**Step 1.** Removing a known multiplier $`c`$ replaces $`t`$ by $`t/c`$ and divides
the density by $`c`$. Thus subtract `constant` (log multiplier)
from both log threshold `x` and log `jacobian`. `expand` repeats
this at each node $`s`$ of [`.share_nodes()`](dot-share_nodes.md) by conditioning:

```math
F_{sX}(t\mid s)=F_X(t/s),\qquad f_{sX}(t\mid s)=f_X(t/s)/s.
```

`owner` keeps the original threshold and `weight` multiplies
probability weights. Split at ratios to products of support ends.
For continuous $`r`$ the outer share splits use the ends of $`r`$
even when $`Sr/(1-r+rS)`$ has different ends, which can prevent convergence.
`.share_below()` adds the whole lower tail where the remaining
product cannot reach the threshold.

**Step 2.** For odds $`y=r/(1-r)`$ invert to $`r=y/(1+y)`$, derivative
$`(1+y)^{-2}`$. `.odds_law()` uses $`F_r(r)`$ and $`f_r(r)/(1+y)^2`$.
For a full Beta this density is $`r^a(1-r)^b/[y\mathrm B(a,b)]`$.
Reflect the Beta for large odds to evaluate the upper tail.

**Step 3.** For a realized fraction after removing $`B`$, invert $`t<1`$ to
odds $`t/[S(1-t)]`$ with derivative $`1/[S(1-t)^2]`$.
`rest` holds $`\log(1-t)`$ before conditioning on $`S`$.
For fixed $`r`$ the earlier constant already removed $`r`$.
With the resulting threshold $`z`$, invert instead to

```math
S=\frac{(1-r)z}{1-rz},\qquad \frac{dS}{dz}=\frac{1-r}{(1-rz)^2}.
```

For fixed total without a retained variable, finish on the first
varying share. Values above the attainable range contribute only mass below.

**Step 4.** For a symmetric continuous kernel leave $`U^2`$ last.
Both roots at $`\pm\sqrt y`$ contribute $`1/(2\sqrt y)`$, giving
$`f_{U^2}(y)=f_U(\sqrt y)/\sqrt y`$. `.square_law()` uses
$`1-2\Phi(-\sqrt y)`$ for a standard normal and $`1-e^{-\sqrt{2y}}`$
for Laplace, whose density at the positive root is $`e^{-\sqrt{2y}}/\sqrt2`$.

**Step 5.** Sum by `owner`, including the accumulated Jacobian only in the
density. `.resolve_variance_law()` halves the step from 0.4,
requiring consecutive CDFs within 0.0005 and density changes at
most 0.005 times the new density. Unresolved thresholds raise an error.
The rules can agree while missing a concentrated prior because
the integrated mass is unchecked.

## What must not change

Use the derivative of the inverse on the original scale. Keep the
retained fraction inside the realized ratio before taking expectations.

## Decisions

None recorded

## Checks

* `tests/testthat/test-r2-law.R`
* `tests/testthat/test-maths-allocation.R`
