<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Marginal inclusion probability

Integrates the probability declaration of [`bt_gate()`](bt_gate.md) for one gate.

| | |
| --- | --- |
| Function | `bt_gate_mean()` in [R/budget.R](../../R/budget.R) |
| Refers to | [`bt_gate()`](bt_gate.md), [`bt_quantile()`](bt_quantile.md) |
| Referred to by | [`bt_gate()`](bt_gate.md), [`bt_variance_allocation()`](bt_variance_allocation.md), [`prior_R2()`](prior_R2.md) |
| Name also occurs in | `.budget_inclusion()`, `.r2_leaves()`, `bt_allocation_tree()`, `bt_r2_budget()` |

## Model and estimand of a single Bernoulli event

Let $`I\mid P\sim\mathrm{Bernoulli}(P)`$. The marginal inclusion
probability is $`P(I=1)=E[P]`$, including any declared truncation.

## Derivation

**Step 1.** A fixed number or point returns its value. For Beta shapes
$`a,b`$, write `mass` as $`Z(a)=I_U(a,b)-I_L(a,b)`$.
Multiplication by $`p`$ increases the first shape by one. Thus

```math
E[P]=\frac{B(a+1,b)Z(a+1)}{B(a,b)Z(a)}=\frac{a}{a+b}\frac{Z(a+1)}{Z(a)}.
```

For an interval in the upper half compute the difference of survivals.

**Step 2.** Otherwise $`Q(U)`$ for a fresh standard uniform has the declared
law. Integrate [`bt_quantile()`](bt_quantile.md) over $`0<u<1`$.

## What must not change

Both Beta probabilities use the same truncation bounds. One marginal
mean does not determine the joint law of gates sharing a random rate.

## Decisions

None recorded

## Checks

`tests/testthat/test-r2-budget.R`, `tests/testthat/test-maths-laws.R`, `maths/checks/scalar-laws.wl`
