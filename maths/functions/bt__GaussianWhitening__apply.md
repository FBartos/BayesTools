<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Whitening a Gaussian proposal

Supply unit-precision rows to the working regression in `fit_working_chart()`.

| | |
| --- | --- |
| Function | `bt::GaussianWhitening::apply()` in [src/gaussian_joint.h](../../src/gaussian_joint.h) |
| Refers to | [`bt::gaussian_collapsed()`](bt__gaussian_collapsed.md) |
| Referred to by | none |
| Name also occurs in | `.bridge_discrete_partition()`, `.budget_share_density()`, `.budget_simulation()`, `.design_build()`, `.effect_block()`, `.ordered_eval_component()`, `.r2_balanced_moment()`, `.r2_basis()`, `.realized_share_density()`, `.structured_limits()`, `.structured_side()`, `.structured_simulation()`, `.summarize_columns()`, `bt_basis()`, `bt_chain_stats()`, `bt_gate_probability()`, `bt_gaussian_ordinate()`, `bt_ordered_contrast()`, `bt_ordinate()`, `bt_original_design()`, `bt_r2_atoms()`, `bt_shape_ordinate()`, `bt_total_budget_line()`, `post_prob.bt_bridge_result()`, `src/budget_sweep.h`, `src/effect-moves.cpp`, `src/gaussian-nodes.cpp`, `src/gaussian_joint.h`, `src/row_updates.h`, `src/samplers.cpp` |

## Model and estimand of the working covariance

For fixed parameters outside a gate, take working residuals
$`r=y-o-X\beta-u e`$ with independent blocks
$`r_b\sim N(0,V_b)`$. The optional loading `extra_vec` multiplies one
cluster innovation within each block. Preserve the quadratic form and the
posterior odds between the transported states of `finite()`.

## Derivation

**Step 1.** A positive block order supplies $`V_b`$. Factor its lower triangle as
$`V_b=L_b L_b^\top`$. A negative order supplies `lower` $`L_b`$ directly.

**Step 2.** Forward substitution on $`y-o`$, every column of `X` and any loading
gives residual $`L_b^{-1}r_b`$ at zero offset and unit precision.
With $`L`$ block diagonal the working density on the original rows is

```math
(2\pi)^{-n/2}|L|^{-1}\exp(-\|L^{-1}r\|^2/2).
```

**Step 3.** For the gate move, `condition()` from [`gaussian_collapsed()`](bt__gaussian_collapsed.md) gives
mode $`\hat v`$, diagonal scaling $`H`$ and precision factor $`F`$.
Write the closed slab as $`m+D z`$ with prior SD matrix $`D`$.
Its open value and the absolute determinant of this change are

```math
m+DH^{-1}(\hat v+F^{-\top}z),\qquad J=1/(|H||F|).
```

**Step 4.** Translating cluster innovations has unit Jacobian. For full graph
densities $`\pi_0,\pi_1`$ at the paired states the odds are
$`R=J\pi_1/\pi_0`$. Enumeration selects open with probability
$`R/(1+R)`$. This Gibbs proposal has acceptance probability one.

## What must not change

Use the graph density even when the working covariance is approximate.
Only the slab Jacobian enters `log_jac`. Whitening changes the working
data, not the sampled coordinates.

## Decisions

None recorded

## Checks

`tests/testthat/test-cpp20-abi-codec.R` and `maths/checks/gaussian-joint.wl`.
