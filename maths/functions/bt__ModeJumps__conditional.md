<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Conditional mode of a study innovation

Build the working conditional for each group at fixed proposed global
parameters.

| | |
| --- | --- |
| Function | `bt::ModeJumps::conditional()` in [src/mode-jumps.cpp](../../src/mode-jumps.cpp) |
| Refers to | none |
| Referred to by | [`bt::ModeJumps::innovation_proposal()`](bt__ModeJumps__innovation_proposal.md) |
| Name also occurs in | `.budget_contrast()`, `.budget_partition()`, `.budget_probability()`, `.effect_parts()`, `.expand_priors()`, `.format_tests()`, `.linear_states()`, `.simulate_budget_contrast()`, `bt_continuous_support()`, `bt_effect_draws()`, `bt_effect_probability()`, `bt_gaussian_ordinate()`, `bt_hypothesis_table()`, `bt_linear_density()`, `bt_linear_law()`, `bt_linear_partition()`, `bt_linear_probability()`, `bt_project()`, `bt_r2_law()`, `bt_structured_draws()`, `bt_test()`, `inst/include/BayesTools_cpp20.hpp`, `src/bt_bridge_core.h`, `src/budget-sweep.cpp`, `src/budget_sweep.h`, `src/effect-moves.cpp`, `src/gaussian-average.cpp`, `src/gaussian-nodes.cpp`, `src/gaussian_joint.h`, `src/gaussian_reduced.h`, `src/group_quadrature.h`, `src/jags-target.cpp`, `src/joint_gates.h`, `src/latent_rows.h`, `src/latent_shape.h`, `src/log_gamma_mixture.h`, `src/mode-jumps.cpp`, `src/nested_intercepts.h`, `src/normal_sweep.h`, `src/orbit.h`, `src/polya_gamma.h`, `src/reduced-sampler.cpp`, `src/row-families.cpp`, `src/row_updates.h`, `src/samplers.cpp` |

## Model and estimand of conditional mode of a study innovation

Let $`z_j\sim N(0,1)`$ independently. Given $`z_j`$, row $`i`$ in group
$`j`$ has mean $`m_i+a z_j`$ and precision `P`, where `mean` is read at
zero innovations and $`a`$ is `loading`. In a selected branch multiply the
Gaussian density by the observed interval weight divided by the reporting
probability.

## Derivation

**Step 1.** Completing the square gives `Q` and `b`. Start `center` at $`b_j/Q_j`$.

```math
Q_j=1+a^2\sum_{i\in j}P_i,\qquad b_j=a\sum_{i\in j}P_i(y_i-m_i).
```

**Step 2.** For sign $`d`$, decreasing cuts $`c_k`$, standard errors $`s_i`$ and
weights $`w_k`$, set $`t_k=[d(m_i+a z_j)-c_ks_i]\sqrt{P_i}`$. Sum
interval probabilities by differences $`\Delta_k=w_k-w_{k+1}`$. The
observed numerator is fixed as the innovation changes.

```math
M_i=w_{\rm last}+\sum_k\Delta_k\Phi(t_k),\quad F_i=\sum_k\Delta_k\phi(t_k),\quad S_i=-\sum_k t_k\Delta_k\phi(t_k).
```

**Step 3.** `mass`, `first` and `second` are $`M_i,F_i,S_i`$. The first derivative
of $`\log M_i`$ is `change` $`D_i=da\sqrt{P_i}F_i/M_i`$. Subtract it
in `score` and add the second derivative in the negative Hessian
`precision`.

```math
g_j=b_j-Q_jz_j-\sum_{i\in j}D_i,\qquad H_j=Q_j+\sum_{i\in j}(a^2P_i S_i/M_i-D_i^2).
```

**Step 4.** The selected normal is an exponential family in its mean. Its negative log
curvature in the innovation is
$`a^2P_i^2\mathrm{Var}(Y_i\mid\mathrm{reported})`$. Including the prior
gives $`H_j\ge1`$, so the mode lies between `center` and `center` plus
`score`. Intersect these intervals and take five Newton steps, bisecting
if needed. Recompute the final curvature.

## What must not change

Use the sampling SE in the cutoff and the full working precision in the
normal probability. Begin at zero innovations in both directions. The
approximation only proposes a state.

## Decisions

None recorded

## Checks

`tests/testthat/test-clustered-jumps.R` and `maths/checks/jump-identities.py`
