<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Joint prior of the log variances in a budget

Expresses the allocation of [`bt_r2_budget()`](bt_r2_budget.md) in sampler coordinates.

| | |
| --- | --- |
| Function | `bt::budget::log_parts()` in [src/budget_sweep.h](../../src/budget_sweep.h) |
| Refers to | [`bt_r2_budget()`](bt_r2_budget.md) |
| Referred to by | [`.sampler_budget()`](dot-sampler_budget.md), [`bt::ReducedSampler::coefficient_prior()`](bt__ReducedSampler__coefficient_prior.md), [`bt::ReducedSampler::coefficients()`](bt__ReducedSampler__coefficients.md), [`bt::ReducedSampler::component_slice()`](bt__ReducedSampler__component_slice.md), [`bt::ReducedSampler::decode()`](bt__ReducedSampler__decode.md), [`bt::ReducedSampler::dispersion()`](bt__ReducedSampler__dispersion.md), [`bt::ReducedSampler::joint_coefficients()`](bt__ReducedSampler__joint_coefficients.md), [`bt::ReducedSampler::stretch()`](bt__ReducedSampler__stretch.md), [`bt::budget::conditional()`](bt__budget__conditional.md), [`bt::budget::refresh_closed()`](bt__budget__refresh_closed.md), [`bt::budget::rescale()`](bt__budget__rescale.md), [`bt_budget_chain()`](bt_budget_chain.md) |
| Name also occurs in | `src/budget-sweep.cpp`, `src/budget_sweep.h`, `src/reduced-sampler.cpp` |

## Model and estimand of the joint variance density

Given the gates, take independent $`r\sim\mathrm{Beta}(a,b)`$,
$`\phi\sim\mathrm{Dirichlet}(\alpha)`$ and, at split units,
$`\lambda_j\sim\mathrm{Beta}(c_j,d_j)`$. Return the log density of
all existing log parts (`f` fixed, `h` random), up to a common constant.
An exchangeable factor has one unit across contrasts.
Write $`A=\sum_j\alpha_j`$ (`total_shape`), $`W=r/(1-r)`$.

## Derivation

**Step 1.** Under removal every unit keeps $`v_j=W\phi_j`$, even if closed.
Under redistribution divide all these amounts by the sum of open
unit shares, using one if none open. A unit is open if either half
is open. Write $`V=\sum_jv_j`$ and $`U=W`$, the sum over open
units under redistribution if any open, otherwise $`V`$.

**Step 2.** Inverting, $`\phi_j=v_j/V`$. The Jacobian from $`v`$ to
$`(V,\phi_{1:K-1})`$ is $`V^{1-K}`$ for $`K`$ units.
At fixed shares $`dU/dV=U/V`$ and $`dr/dU=(1+U)^{-2}`$.
Hence the density in amounts, with multivariate beta $`\mathrm B`$, is

```math
\frac{U^a(1+U)^{-a-b}}{\mathrm B(a,b)}\frac{\prod_j v_j^{\alpha_j-1}}{V^A\mathrm B(\alpha)}.
```

**Step 3.** For a split write $`m=f+h`$, $`\lambda=f/m`$. Here `amount()`
$`v=m`$ except under redistribution with one open half, when
$`v`$ equals that half. With both halves counted this is the usual split
$`(f,h)=v(\lambda,1-\lambda)`$. In all three cases
$`|\partial(v,\lambda)/\partial(f,h)|=v/m^2`$.
Multiply by the Beta density and this determinant, then by $`fh`$
for logging both parts (by $`v`$ for an unsplit unit). This gives

```math
p_{\rm parts}=\frac{U^a(1+U)^{-a-b}\prod_j v_j^{\alpha_j}}{\mathrm B(a,b)V^A\mathrm B(\alpha)}\prod_{j\ {\rm split}}\frac{f_j^{c_j}h_j^{d_j}}{\mathrm B(c_j,d_j)(f_j+h_j)^{c_j+d_j}}.
```

**Step 4.** `log_total()` gives the log factors in $`U`$. Only the beta
normalizers are omitted. They are common across gates.

## What must not change

Keep closed amounts in $`V`$ and their shapes in $`A`$. An empty
open set has zero effective variance but still has a latent total.

## Decisions

`2026-12-31-factor-share-of-r2-priors`

## Checks

* `tests/testthat/test-gaussian-sampler.R`
* `tests/testthat/test-maths-budget-gates.R`
* `maths/checks/budget-parts.wl`
