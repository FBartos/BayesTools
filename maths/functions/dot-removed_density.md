<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Joint density of the realized total and share if closed terms remove their shares

| | |
| --- | --- |
| Function | `.removed_density()` in [R/total-budget.R](../../R/total-budget.R) |
| Refers to | [`bt_total_budget()`](bt_total_budget.md) |
| Referred to by | [`.budget_share_density()`](dot-budget_share_density.md), [`.removed_residual()`](dot-removed_residual.md) |
| Name also occurs in | `.budget_joint_density()`, `.budget_share_density()` |

## Model and estimand of the realized total and share under removal

In [`bt_total_budget()`](bt_total_budget.md) with removal let $`S`$ be the open terms and $`S^c`$ the closed ones,
both not empty. Return the density of $`(T_*,R^*)`$ with $`T_*^2=U+\tau^2`$ and
$`R^*=U/T_*^2`$, or the density of $`R^*`$ alone.

## Derivation

**Step 1.** $`X=\sum_{j\in S}\phi_j\sim\mathrm{Beta}(a,b)`$ with the sums $`a`$ and $`b`$ of the
concentrations of $`S`$ and $`S^c`$ is independent of $`(T,R)`$, and
$`U=T^2RX`$, $`\tau^2=T^2(1-R)`$.

**Step 2.** Given $`X=x`$ and $`(T_*,R^*)=(t,r)`$, let $`k=1-r+r/x`$. Then $`T=t\sqrt k`$ and
$`R=\rho=r/(xk)`$, with the Jacobian
$`|\partial(T,R)/\partial(t,r)|=\sqrt k\cdot1/(xk^2)`$. Hence

```math
f(t,r)=\int_0^1f_T(t\sqrt k)f_R(\rho)\,\frac{k^{-3/2}}{x}\,\frac{x^{a-1}(1-x)^{b-1}}{\mathrm B(a,b)}\,dx,\qquad f(r)=\int_0^1f_R(\rho)\,\frac{1}{xk^2}\,\frac{x^{a-1}(1-x)^{b-1}}{\mathrm B(a,b)}\,dx.
```

**Step 3.** The limits of $`x`$ follow from those of $`R`$ and $`T`$:
$`\rho\le R_u`$ for $`x\ge r(1-R_u)/(R_u(1-r))`$, $`\rho\ge R_l`$ for
$`x\le r(1-R_l)/(R_l(1-r))`$, $`t\sqrt k\le T_u`$ for $`x\ge r/(T_u^2/t^2-1+r)`$ and
$`t\sqrt k\ge T_l`$ for $`x\le r/(T_l^2/t^2-1+r)`$ if the denominator is positive. Components
of a mixture prior of $`T`$ have limits of their own.

**Step 4.** Use the trapezoidal rule in the logit $`u`$ of the position of $`x`$ between its limits.
The integrand changes at $`x`$ near $`r`$ and near one and is a power between and
beyond them, so that the nodes have equal steps from below $`\log r`$ to zero and then
increasing ones. The step resolves the narrowest factor.

**Step 5.** At $`r=0`$ the order of the density is the smaller of $`a`$ and the order of $`f_R`$, at
$`r=1`$ it is the order of $`f_R`$ at one.

## What must not change

$`T_*`$ and $`R^*`$ are dependent in general. Integrate the share of the closed terms instead of
setting it to a value.

## Decisions

`2026-12-31-heterogeneity-prior-is-the-total`

## Checks

* `tests/testthat/test-total-budget.R`
* `maths/checks/total-budget.py`
