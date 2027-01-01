<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Prior allocation of explained variance

Records the model for [`bt_r2_budget()`](bt_r2_budget.md), which binds it to a design.

| | |
| --- | --- |
| Function | `prior_R2()` in [R/budget.R](../../R/budget.R) |
| Refers to | [`bt_gate_mean()`](bt_gate_mean.md), [`bt_r2_budget()`](bt_r2_budget.md), [`bt_r2_gate_prior()`](bt_r2_gate_prior.md), [`bt_total_budget()`](bt_total_budget.md) |
| Referred to by | [`bt_r2_budget()`](bt_r2_budget.md), [`bt_total_budget()`](bt_total_budget.md) |
| Name also occurs in | none |

## Model and estimand of a variance budget

Let $`T`$ be the declared total fraction of explained variance.
Before gates the ratio of explained to residual variance is
$`V=T/(1-T)`$. Allocate it using simplex proportions
$`D\sim\mathrm{Dirichlet}(\alpha)`$ with `concentration` $`\alpha`$.
The target is the joint declaration, before any coefficients are drawn.

## Derivation

1. Solve $`T=V/(1+V)`$. For `exact`, term $`j`$ receives
   $`VD_j`$. For a term with both parts, `share` $`S_j`$
   assigns $`VD_jS_j`$ to the fixed part and
   $`VD_j(1-S_j)B_{jk}`$ to random block $`k`$, with Dirichlet
   proportions $`B_j`$ from `weights`. A sole part takes the whole.
   A point share at zero or one excludes the zero part. A paired spline
   instead splits one unit uniformly between separately gated linear
   and smooth parts, independently of `share`.
2. Normal and Laplace kernels allocate directly to coefficients and
   random SDs. An allocated coefficient variance $`v`$ in standardized
   units sets the normal SD to $`\sqrt v`$ or the Laplace scale to
   $`\sqrt{v/2}`$. Exact ordinary terms instead constrain contribution
   variance. Under every kernel a smooth has one Gaussian SD and
   expected contribution variance equal to its square times the sum
   of column variances.
3. Multiple SDs in a random leaf divide its variance by a symmetric
   Dirichlet with shape one for `exact` or the leaf concentration
   otherwise. For allocation $`v`$ and column mean squares $`m_i`$,
   the relative SD is $`\sqrt{v/\sum_i m_i}`$.
4. `remove` zeros excluded allocations. `absorb` does too and adds them to
   the residual variance of [`bt_total_budget()`](bt_total_budget.md). For `redistribute` restrict
   each division to participating parts and divide their shares by
   their sum. With no included part the contribution is zero.
5. Fixed leaves take probabilities from `terms` in [`bt_r2_budget()`](bt_r2_budget.md).
   Named inclusion laws give independent Bernoulli rates before
   conditioning. Integrating a shared untruncated $`\mathrm{Beta}(a,b)`$
   rate gives each configuration with $`k`$ of $`n`$ gates open
   probability $`B(a+k,b+n-k)/B(a,b)`$.
   With a total gate, term gates and no compulsory leaf,
   [`bt_r2_gate_prior()`](bt_r2_gate_prior.md) conditions on a nonempty selection.
   The total opens with probability given by [`bt_gate_mean()`](bt_gate_mean.md)
   applied to `total_inclusion`.
   A closed total makes all leaves ineffective.
6. For positive `dilution` $`\delta`$, multiply open-budget weights by
   $`\det(Q_M^\top Q_M)^\delta`$ and renormalize within the open
   budget, preserving its probability. Count each regression term with
   any included leaf once. To form $`Q_M`$, project out common columns,
   group terms by predictor set and remove included strict subsets
   before orthonormalizing each group.

## What must not change

Keep allocation, inclusion and coefficient kernel separate. A point at
one would require infinite variance. An allocated prior variance need
not equal the realized variance of a random coefficient draw.

## Decisions

None recorded

## Checks

`tests/testthat/test-r2-budget.R`, `tests/testthat/test-r2-law.R`
