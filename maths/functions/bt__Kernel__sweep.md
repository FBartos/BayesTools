<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Reversible sweep over a declared group

Compose conditional transitions for [`Kernel::update()`](bt__Kernel__update.md).

| | |
| --- | --- |
| Function | `bt::Kernel::sweep()` in [src/samplers.cpp](../../src/samplers.cpp) |
| Refers to | [`bt::Kernel::finite()`](bt__Kernel__finite.md), [`bt::Kernel::joint_branch_gate()`](bt__Kernel__joint_branch_gate.md), [`bt::Kernel::line()`](bt__Kernel__line.md), [`bt::Kernel::update()`](bt__Kernel__update.md), [`bt::eval_likelihood()`](bt__eval_likelihood.md) |
| Referred to by | [`bt::Kernel::finite()`](bt__Kernel__finite.md), [`bt::Kernel::fit_pca()`](bt__Kernel__fit_pca.md), [`bt::Kernel::joint_branch_gate()`](bt__Kernel__joint_branch_gate.md), [`bt::Kernel::update()`](bt__Kernel__update.md) |
| Name also occurs in | `.bridge_score_piece()`, `.bridge_standardize()`, `.bridge_unwhiten()`, `.bridge_whiten()`, `.budget_share_density()`, `.check_r_matrix()`, `.design_build()`, `.design_codes()`, `.design_matrix()`, `.dilution_weight()`, `.effect_block()`, `.ordered_eval_component()`, `.ordinate_integrate()`, `.r2_balanced_moment()`, `.r2_basis()`, `.r2_moment()`, `.removed_density()`, `.removed_residual()`, `.shared_gram()`, `.smooth_columns()`, `.structured_limits()`, `bt_basis()`, `bt_gate_dilution()`, `bt_gate_draws()`, `bt_gate_probability()`, `bt_rows()`, `post_prob.bt_bridge_result()`, `src/budget-sweep.cpp`, `src/effect-moves.cpp`, `src/gaussian-average.cpp`, `src/gaussian_joint.h`, `src/normal-sweep.cpp`, `src/normal_sweep.h`, `src/reduced-sampler.cpp`, `src/row_updates.h`, `src/samplers.cpp` |

## Model and estimand of the sweep proposal

For fixed outside nodes, use density $`F(x)=p(x)T(x)`$ with all
graph prior factors $`p`$ and likelihood [`eval_likelihood()`](bt__eval_likelihood.md). A
corrected sweep needs a kernel satisfying
$`F(x)q(x,dy)=F(y)q(y,dx)`$.

## Derivation

1. For continuous blocks choose between coordinate lines and a frame.
   When all are active, `pca_ready` permits a random permutation of
   frozen principal axes. Otherwise orthogonalize normal directions in
   scalar and simplex tangent coordinates, reverse the frame with
   probability one half and apply the fixed widths. Inactive coordinates
   remain fixed during these lines. Sparse shapes reduce the probability
   of this route.
2. On the coordinate route, use [`Kernel::line()`](bt__Kernel__line.md) for active scalars.
   A slope step can subtract `shift` times that step from the intercept,
   a shear with unit Jacobian. For a simplex choose a uniform pivot and
   visit partners in either cyclic direction with opposite displacements.
3. For an inactive node, or a sparse simplex chosen for refresh, draw
   from its conditional prior. Forward and reverse prior probabilities
   cancel the prior ratio. Accept with $`\min(1,T(y)/T(x))`$ or
   directly when the dormant likelihood is declared invariant.
4. For discrete sites use [`Kernel::finite()`](bt__Kernel__finite.md). With an eligible pair
   `do_joint_bg` sometimes substitutes [`Kernel::joint_branch_gate()`](bt__Kernel__joint_branch_gate.md)
   at the branch position and omits the separate gate step.
5. The adjoint of a sequence of reversible updates is that sequence in
   reverse. Pair the two entry orders, the pivot orders and each frame
   with its reverse. Directional blocks have fixed gates during the
   frame. Dormant prior refreshes commute with the active moves when
   the likelihood is invariant. A corrected block must preserve these
   conditions for a single endpoint correction to suffice.

## What must not change

Do not use a fixed systematic coordinate order for a corrected sweep.
Keep gate membership and frame selection probabilities consistent
between paired paths.

## Decisions

None recorded

## Checks

* `tests/testthat/test-generic-samplers.R`
* `RoBMA/tests/testthat/test-sampler-ownership.R`
* `RoBMA/tests/testthat/test-selection-exchange.R`
* `maths/checks/sampler-maps.py`
