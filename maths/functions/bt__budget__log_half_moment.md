<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Gaussian integral along a ray

Computes the radial integral in [`Directions::prepare()`](bt__budget__Directions__prepare.md).

| | |
| --- | --- |
| Function | `bt::budget::log_half_moment()` in [src/budget_sweep.h](../../src/budget_sweep.h) |
| Refers to | [`bt::budget::Directions::prepare()`](bt__budget__Directions__prepare.md) |
| Referred to by | [`bt::budget::Directions::prepare()`](bt__budget__Directions__prepare.md), [`bt::tail()`](bt__tail.md) |
| Name also occurs in | `src/budget_sweep.h`, `src/gaussian-average.cpp` |

## Model and estimand of the half-line moment

For integer $`k\ge0`$ and real $`t`$, return $`\log J_k(t)`$ where

```math
J_k(t)=\int_0^\infty x^k\exp(tx-x^2/2)\,dx.
```

## Derivation

**Step 1.** Completing the square gives $`J_0=e^{t^2/2}\sqrt{2\pi}\Phi(t)`$.
Integration by parts gives $`J_1=1+tJ_0`$ and
$`J_{j+1}=tJ_j+jJ_{j-1}`$ for $`j\ge1`$. For $`t>-1/2`$,
`a` and `b` carry successive moments divided by $`e^{t^2/2}`$.

**Step 2.** For more negative shifts avoid subtraction. With $`R_j=J_j/J_{j-1}`$
the recurrence gives $`R_j=j/(R_{j+1}-t)`$. Seed the backward
recursion by equating adjacent ratios at `start` and taking the
positive root. Since $`J_0=1/(R_1-t)`$, return

```math
\sum_{j=1}^k\log R_j-\log(R_1-t).
```

## What must not change

The endpoint at zero contributes the one in $`J_1`$. The finite
backward recursion approximates the ratios.

## Decisions

None recorded

## Checks

* `tests/testthat/test-gaussian-sampler.R`
* `tests/testthat/test-maths-budget-gates.R`
