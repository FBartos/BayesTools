<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Moving coefficients at fixed group predictors

A change of coordinates can separate some coefficients from the rows.

| | |
| --- | --- |
| Function | `bt::rows::Effects::center()` in [src/row_updates.h](../../src/row_updates.h) |
| Refers to | [`.rows_code()`](dot-rows_code.md), [`bt::rows::Approximation::excess()`](bt__rows__Approximation__excess.md) |
| Referred to by | none |
| Name also occurs in | `.bridge_score_piece()`, `.bridge_space()`, `.bridge_standardize()`, `.bridge_unwhiten()`, `.bridge_whiten()`, `.check_r_matrix()`, `.conditional_priors()`, `.design_build()`, `.design_matrix()`, `.further_peaks()`, `.gauss_rule()`, `.lattice_average()`, `.law_log_tails()`, `.line_average()`, `.line_sums()`, `.location_rows()`, `.log_smoothed_density()`, `.normal_law()`, `.ordered_eval_component()`, `.same_law()`, `.transform_bind()`, `bt_averaged_loglik()`, `bt_basis()`, `bt_deleted_loglik()`, `bt_design()`, `bt_design_rounding()`, `bt_distribution_range()`, `bt_effect_loglik()`, `bt_grid()`, `bt_linear_law()`, `bt_original_design()`, `bt_quantile()`, `bt_total_budget_line()`, `bt_total_budget_plan()`, `src/gaussian-average.cpp`, `src/group_quadrature.h`, `src/joint_gates.h`, `src/log_gamma_mixture.h`, `src/mode-jumps.cpp`, `src/reduced-sampler.cpp`, `src/row-families.cpp`, `src/row_updates.h`, `src/samplers.cpp` |

## Model and estimand of the centered coefficient step

Preserve the conditional law in [`.rows_code()`](dot-rows_code.md). For one term with
factor $`A`$, suppose the selected columns satisfy $`X_{gC}=Z_g M_g`$
in every group. The predictor uses $`\beta_C,z_g`$ only through
$`A z_g+M_g\beta_C`$, with $`z_g\sim N(0,I)`$ independently.

## Derivation

**Step 1.** `span` matches columns or uses `combine` to solve by pivoted
orthogonalization within groups. Solve $`A W_g=M_g`$ on free
axes. Drop columns requiring a zero row and skip a term with a
zero pivot and nonzero entries to its left.

**Step 2.** Hold `t` $`t_g=z_g+W_g\beta_C`$ fixed. This translation has
unit Jacobian. `innovations` recovers $`t_g-W_g\beta'_C`$.
The normal log prior contributes $`-\sum_g\|t_g-W_g\beta_C\|^2/2`$
up to a constant.

**Step 3.** For the proposal quadratic $`\beta^\top h-\beta^\top P\beta/2`$
at the old innovations, `condition` fixes the old $`\beta_C`$
in the row part. For remaining columns $`D`$ subtract
$`P_{DC}\beta_C`$ from $`h_D`$. Replace the other blocks by

```math
P_{DC}=0,\quad P_{CC}=\sum_g W_g^\top W_g,\quad h_C=\sum_g W_g^\top t_g.
```

Keep the coefficient prior and apply [`Approximation::excess()`](bt__rows__Approximation__excess.md).

**Step 4.** For ordinal location, adding $`c`$ to all thresholds and
$`cW_{g,1}`$ to innovations preserves the threshold differences
from the predictor when column one is an intercept. `threshold_steps`
slices the prior product along this translation. `slope` gives
$`\sum_g\|W_{g,1}\|^2`$ for its width.

## What must not change

Require the span in every group. Keep innovations on inactive axes.

## Decisions

None recorded

## Checks

* `tests/testthat/test-rows.R`
* `tests/testthat/test-r2-sampler.R`
