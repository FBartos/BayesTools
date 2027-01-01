<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Joint proposal of the study innovations

Draw or score all innovations at one endpoint of the jump.

| | |
| --- | --- |
| Function | `bt::ModeJumps::innovations()` in [src/mode-jumps.cpp](../../src/mode-jumps.cpp) |
| Refers to | [`bt::ModeJumps::conditional()`](bt__ModeJumps__conditional.md) |
| Referred to by | [`bt::ModeJumps::endpoint()`](bt__ModeJumps__endpoint.md) |
| Name also occurs in | `.effect_block()`, `.effect_pair()`, `.effect_plan()`, `.jump_plan()`, `bt_sampler_program()`, `src/bt_sampler_plan.h`, `src/budget_sweep.h`, `src/effect-moves.cpp`, `src/gaussian-nodes.cpp`, `src/gaussian_joint.h`, `src/jags-console.cpp`, `src/latent_rows.h`, `src/mode-jumps.cpp`, `src/normal_sweep.h`, `src/reduced-sampler.cpp`, `src/row_nodes.h`, `src/row_updates.h`, `src/samplers.cpp` |

## Model and estimand of joint proposal of the study innovations

For fixed switches and globals, [`ModeJumps::conditional()`](bt__ModeJumps__conditional.md) gives center
$`m_j`$ and precision $`H_j`$. The target includes independent standard
normal priors and the full graph likelihood. The proposal density is with
respect to the unscaled innovations.

## Derivation

**Step 1.** Set the innovation entries of `zero` to zero before reading the graph. Use
$`r_j=\sqrt{H_j}(z_j-m_j)`$. The change of measure contributes
$`\prod_j\sqrt{H_j}`$.

**Step 2.** In a selected branch with nonzero loading use one coin for the entire
vector. On the heavy branch divide each normal by an independent
$`\sqrt{\chi^2_8/8}`$. With
$`t_8(r)=\Gamma(9/2)(1+r^2/8)^{-9/2}/(\sqrt{8\pi}\Gamma(4))`$, the joint
density is

```math
h(z)=\left(\prod_j\sqrt{H_j}\right)\left[0.9\prod_j\phi(r_j)+0.1\prod_j t_8(r_j)\right].
```

**Step 3.** `normal` and `student` include the log scale factors. For a Gaussian
branch use only `normal`. At zero loading the proposal is the prior and
the correction is zero.

**Step 4.** `Draw` generates the proposed vector. `Current` scores the old vector as a
reverse draw. Both return $`\sum_j\log\phi(z_j)-\log h(z)`$. Only
`Center` sets the vector to the mode and uses the Gaussian height for the
Laplace approximation.

## What must not change

Mix the products, with the same weights in the draw and density. Do not
condition the proposal center on the current innovations.

## Decisions

None recorded

## Checks

`tests/testthat/test-generic-samplers.R` and
`tests/testthat/test-clustered-jumps.R` and `maths/checks/jump-identities.py`
