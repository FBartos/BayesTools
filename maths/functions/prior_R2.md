<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Prior allocation of explained variance

Records the model for [`bt_r2_budget()`](bt_r2_budget.md), which binds it to a design.

| | |
| --- | --- |
| Function | `prior_R2()` in [R/budget.R](../../R/budget.R) |
| Refers to | [`bt_r2_budget()`](bt_r2_budget.md) |
| Referred to by | [`bt_r2_budget()`](bt_r2_budget.md) |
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
2. Normal and Laplace kernels allocate directly to coefficients and
   random SDs. An allocated coefficient variance $`v`$ in standardized
   units sets the normal SD to $`\sqrt v`$ or the Laplace scale to
   $`\sqrt{v/2}`$. Exact ordinary terms instead constrain contribution
   variance. A smooth uses its expected contribution variance.
3. `remove` zeros excluded allocations. For `redistribute` restrict
   each division to participating parts and divide their shares by
   their sum. With no included part the contribution is zero.
   `total_inclusion` can switch off the entire budget.
4. For a model $`M`$, dilution multiplies the baseline configuration
   weight by $`\det(Q_M^\top Q_M)^\delta`$, where $`\delta`$ is
   `dilution` and the compiler constructs orthonormalized predictor
   groups in $`Q_M`$. Zero dilution leaves the weights unchanged.

## What must not change

Keep allocation, inclusion and coefficient kernel separate. A point at
one would require infinite variance. An allocated prior variance need
not equal the realized variance of a random coefficient draw.

## Decisions

None recorded

## Checks

`tests/testthat/test-r2-budget.R`, `tests/testthat/test-r2-law.R`
