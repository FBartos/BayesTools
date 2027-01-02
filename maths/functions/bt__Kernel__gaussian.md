<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Collapsed Gaussian sweep and conditional restoration

Update scales, slope, indicators, coefficients and cluster innovations.

| | |
| --- | --- |
| Function | `bt::Kernel::gaussian()` in [src/samplers.cpp](../../src/samplers.cpp) |
| Refers to | [`bt::Kernel::line()`](bt__Kernel__line.md), [`bt::gaussian_collapsed()`](bt__gaussian_collapsed.md), [`bt::gaussian_slope()`](bt__gaussian_slope.md) |
| Referred to by | [`bt::Kernel::update()`](bt__Kernel__update.md) |
| Name also occurs in | `.bind_samplers()`, `.check_gaussian_model()`, `.check_gaussian_parts()`, `.gaussian_check()`, `.gaussian_code()`, `.gaussian_values()`, `.ordinate_model()`, `.reduce_linear_component()`, `.row_response()`, `bt_deleted_loglik()`, `bt_gaussian_effects()`, `bt_gaussian_loglik()`, `bt_gaussian_sampler()`, `bt_ordinate()`, `bt_ordinate_plan()`, `bt_regression()`, `bt_rows()`, `bt_sampler_program()`, `bt_total_budget_plan()`, `inst/include/BayesTools_cpp20.hpp`, `src/bt_sampler_plan.h`, `src/budget-sweep.cpp`, `src/budget_sweep.h`, `src/gaussian-average.cpp`, `src/gaussian-nodes.cpp`, `src/gaussian_joint.h`, `src/gaussian_reduced.h`, `src/jags-console.cpp`, `src/normal_sweep.h`, `src/reduced-sampler.cpp`, `src/row-families.cpp`, `src/row_updates.h`, `src/samplers.cpp` |

## Model and estimand of the Gaussian graph block

Given outside nodes, the observations are independent normals with
mean $`o_i+X_{i,A}\beta_A+l_i z_{c(i)}`$ and precision `d.precision`.
The active set $`A`$ follows `gates`. Raw coefficients have independent
normal priors with declared means and SDs, and cluster innovations
$`z_c`$ are standard normal. Preserve the joint posterior with the
graph priors on the remaining parameters $`\lambda`$.

## Derivation

**Step 1.** `refresh_base` reads precisions or uses
$`1/(v_i+\tau^2)`$ with zero spread under a closed gate. Add any
slope times its supplied predictor to `offset`. `verify_gaussian`
compares the conditional log density with the graph at probe states.

**Step 2.** `marginal` integrates cluster innovations, adding $`l_c l_c^\top`$
to each cluster covariance. With stacked loadings $`U`$ and
diagonal conditional precision $`P`$, [`gaussian_collapsed()`](bt__gaussian_collapsed.md)
integrates active coefficients as well. The resulting law has

```math
E[Y]=o+X_A m_A,\quad V=P^{-1}+UU^\top+X_A\,\mathrm{diag}(s_A^2)X_A^\top.
```

**Step 3.** Add `prior` to that log density, retaining spread factors that
depend on a parameter or indicator. Draw the scale gate with
probability $`1/(1+\exp(\mathrm{off}-\mathrm{on}))`$. Refresh a
dormant spread from its prior and slice active continuous entries
using [`Kernel::line()`](bt__Kernel__line.md). For a slope increment $`t`$,
[`gaussian_slope()`](bt__gaussian_slope.md) gives the log likelihood difference
$`t\,\mathrm{score}-t^2\,\mathrm{information}/2`$.

**Step 4.** `gaussian_joint_update()` updates coefficient gates and draws the
coefficients conditionally, including inactive prior draws. Restore
each innovation given those coefficients with precision
$`1+l_c^\top P_c l_c`$ and mean
$`l_c^\top P_c(y_c-o_c-X_{c,A}\beta_A)/(1+l_c^\top P_c l_c)`$.
Composing these conditional updates preserves the joint posterior.

## What must not change

Use the same transformed slope and observations. Never condition a
collapsed step on the old innovations or restore them before the slabs.

## Decisions

None recorded

## Checks

* `tests/testthat/test-generic-samplers.R`
* `tests/testthat/test-maths-gaussian-joint.R`
