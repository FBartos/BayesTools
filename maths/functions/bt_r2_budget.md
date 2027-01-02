<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Variance assigned to each leaf of a regression

Binds [`prior_R2()`](prior_R2.md) to the design for [`bt_r2_coefficients()`](bt_r2_coefficients.md), [`bt_r2_sds()`](bt_r2_sds.md) and [`bt_r2_draws()`](bt_r2_draws.md).

| | |
| --- | --- |
| Function | `bt_r2_budget()` in [R/r2-budget.R](../../R/r2-budget.R) |
| Refers to | [`.sampler_components()`](dot-sampler_components.md), [`bt_r2_coefficients()`](bt_r2_coefficients.md), [`bt_r2_draws()`](bt_r2_draws.md), [`bt_r2_sds()`](bt_r2_sds.md), [`prior_R2()`](prior_R2.md) |
| Referred to by | [`bt::ReducedSampler::decode()`](bt__ReducedSampler__decode.md), [`bt::ReducedSampler::encode()`](bt__ReducedSampler__encode.md), [`bt::ReducedSampler::fraction()`](bt__ReducedSampler__fraction.md), [`bt::budget::log_parts()`](bt__budget__log_parts.md), [`bt_program()`](bt_program.md), [`bt_r2_atoms()`](bt_r2_atoms.md), [`bt_r2_draws()`](bt_r2_draws.md), [`bt_r2_gate_prior()`](bt_r2_gate_prior.md), [`bt_r2_law()`](bt_r2_law.md), [`bt_r2_sds()`](bt_r2_sds.md), [`prior_R2()`](prior_R2.md) |
| Name also occurs in | `src/budget_sweep.h`, `src/reduced-sampler.cpp` |

## Model and estimand of allocated variance in residual units

Let $`r`$ be the declared full explained fraction when the total gate is
open, zero otherwise. The residual variance is the unit. Independent of
the gates and active total, a Dirichlet partition $`\phi`$ divides the
signal among units. Within unit $`u`$, let $`h_{\ell|u}`$ be the fraction
assigned to leaf $`\ell`$. For open indicators $`g_\ell`$, removal keeps
the original fractions and redistribution splits the signal among open
units, then among their open parts. The target is the effective variance

```math
v_\ell=g_\ell W\phi_u^* h_{\ell|u}^*,\qquad W/(1+W)=r.
```

Stars indicate the fractions after the chosen action. The signal
variance sums these contributions and excludes cross-products between terms.

## Derivation

**Step 1.** Solve for `variance` $`W=r/(1-r)`$. `.r2_leaves()` takes fixed
probabilities from `terms` and random probabilities from the declaration.
A point split at zero or one excludes the empty half. A concentration
without a term represents an always closed unit. Unused exact units
can be pooled by adding concentrations.

**Step 2.** With the exact kernel give each term one Dirichlet cell. For fixed
and random halves draw independent `fixedShare` $`\lambda_u`$ from
`share` (one or zero for a sole fixed or random half). Allocate
$`\lambda_u`$ to the fixed leaf and $`(1-\lambda_u)B_{ub}`$ to block
$`b`$, where $`B_u`$ is an independent Dirichlet over that term's
blocks with `block_weights`. Only a uniform partition across several
blocks records `weight_ids` for [`.sampler_components()`](dot-sampler_components.md). Its successive
ratios have first shape one and second shape the number of blocks left.
A paired spline instead splits one
cell uniformly between linear and smooth leaves.

**Step 3.** Normal and Laplace kernels give each ordinary fixed coefficient and
each distinct random SD its own concentration, following the
variance decomposition of Aguilar and Buerkner (2023, Eq. 11).
A smooth has one cell, and so has a term with meandif or orthonormal
contrasts, whose coefficients have the exact kernel (`kernels`). Sum the
concentrations of a leaf for `alpha`.
`fractions` retains fixed cells. Random SD cells are aggregated
and divided later by [`bt_r2_sds()`](bt_r2_sds.md) using Dirichlet neutrality.

**Step 4.** Under removal the stars do nothing. Under redistribution let $`A_u`$
indicate any open leaf. For an open unit, divide `parts` by
`retained` $`=\sum_u A_u\phi_u`$. If $`F,H`$ indicate open fixed
and random halves, their respective fractions when active are

```math
\lambda_u+(1-\lambda_u)(1-H),\qquad 1-\lambda_u+\lambda_u(1-F).
```

For open random blocks divide $`B_{ub}`$ by the sum over open blocks
(`use`). Normalized Gamma amounts retain exactly the shapes of the
open children. Empty sets add one to their denominator and contribute zero.

**Step 5.** `amount` is the expression used when open. Random `variance` nodes
explicitly multiply by `open`. Fixed leaves use zero coordinates when
closed and retain the amount node in the table. [`bt_r2_draws()`](bt_r2_draws.md)
applies all gates to the amounts to obtain $`v_\ell`$.

## What must not change

Renormalize at each level separately. A surviving half inherits the
whole unit under redistribution. Do not assign each spline half a
separate term concentration under the exact law. A factor with exchangeable
contrasts has one share for every kernel, never one for each contrast.

## Decisions

`2026-12-31-factor-share-of-r2-priors`

## Checks

* `tests/testthat/test-r2-budget.R`
* `tests/testthat/test-r2-sampler.R`
* `tests/testthat/test-maths-allocation.R`
