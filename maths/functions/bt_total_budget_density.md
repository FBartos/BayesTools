<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Joint prior density of coefficients and residual SD

| | |
| --- | --- |
| Function | `bt_total_budget_density()` in [R/total-budget.R](../../R/total-budget.R) |
| Refers to | [`.budget_share_density()`](dot-budget_share_density.md), [`bt_total_budget()`](bt_total_budget.md) |
| Referred to by | [`bt_total_budget_line()`](bt_total_budget_line.md), [`bt_total_budget_plan()`](bt_total_budget_plan.md) |
| Name also occurs in | `.bridge_log_target()`, `bt_total_budget_plan()` |

## Model and estimand of the density of a divided total

The density of $`(\beta_{\mathrm{open}},\tau)`$ under [`bt_total_budget()`](bt_total_budget.md) given
which terms and whether the total are open, with respect to Lebesgue measure.

## Derivation

**Step 1.** Among the open terms the division of $`U`$ is
$`\mathrm{Dirichlet}(\alpha_{\mathrm{open}})`$, independent of $`T`$ and
of $`r=U/T^2`$, whose density $`f_{R^*}`$ is from [`.budget_share_density()`](dot-budget_share_density.md).

**Step 2.** From $`U=T^2r`$ and $`\tau=T\sqrt{1-r}`$,

```math
\left|\frac{\partial(U,\tau)}{\partial(T,r)}\right|=\frac{T^2}{\sqrt{1-r}},\qquad\text{so that}\qquad f(U,\tau)=f_T(T)f_{R^*}(r)\frac{\tau}{T^3}.
```

**Step 3.** The map $`(U,\phi)\mapsto V`$ has Jacobian $`U^{k-1}`$:

```math
f(V,\tau)=f(U,\tau)\,\frac{\Gamma(\sum_j\alpha_j)}{\prod_j\Gamma(\alpha_j)}\,U^{1-\sum_j\alpha_j}\prod_jV_j^{\alpha_j-1}.
```

**Step 4.** A uniform direction $`u_j`$ in $`d_j`$ dimensions gives
$`x_j=\sqrt{V_j}u_j`$ the density
$`f(V_j)\,\Gamma(d_j/2)\pi^{-d_j/2}V_j^{1-d_j/2}`$, and
$`\beta_j=M_j^{-1/2}x_j`$ multiplies it by $`|M_j|^{1/2}`$.

**Step 5.** Collect the powers: $`V_j^{\alpha_j-d_j/2}`$ (`dirichlet`), the constants
(`direction`) and $`\tau/T^3`$. With one open term
$`U^{1-\alpha}V^{\alpha-d/2}=U^{1-d/2}`$.

**Step 6.** A unit variance $`c`$ replaces $`\tau`$ by $`\sqrt c\,\tau`$ and
multiplies the density by $`\sqrt c`$.

## What must not change

Under absorption $`f_{R^*}`$ depends on the closed terms. A closed total has no
continuous coordinate and returns zero on the log scale. Variances below
$`10^{-16}\tau^2`$ are raised to it, because the density at coefficients of zero
can be zero, infinite or depend on the path.

## Decisions

`2026-12-31-heterogeneity-prior-is-the-total`

## Checks

* `tests/testthat/test-total-budget.R`
* `maths/checks/total-budget.py`
