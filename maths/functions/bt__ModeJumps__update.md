<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Acceptance of a model jump

Append an independence Metropolis step to the primary sampler.

| | |
| --- | --- |
| Function | `bt::ModeJumps::update()` in [src/mode-jumps.cpp](../../src/mode-jumps.cpp) |
| Refers to | [`bt::ModeJumps::endpoint()`](bt__ModeJumps__endpoint.md) |
| Referred to by | none |
| Name also occurs in | `bt_gaussian_ordinate()`, `src/budget-sweep.cpp`, `src/budget_sweep.h`, `src/deleted_rows.h`, `src/effect-moves.cpp`, `src/gaussian-average.cpp`, `src/gaussian-nodes.cpp`, `src/gaussian_average.h`, `src/gaussian_joint.h`, `src/jags-console.cpp`, `src/jags-target.cpp`, `src/joint_gates.h`, `src/latent_rows.h`, `src/latent_shape.h`, `src/mode-jumps.cpp`, `src/normal_sweep.h`, `src/reduced-sampler.cpp`, `src/row-families.cpp`, `src/row_updates.h`, `src/samplers.cpp` |

## Model and estimand of acceptance of a model jump

Let $`x=(c,u,z)`$ contain the switches, active unbounded coordinates and
any study innovations. The target $`\pi(x)`$ is the joint posterior with
inactive parameters integrated out. Propose independently with $`Q(x)=w_c q_c(u) h_c(z\mid u)`$ using the fixed cell law, global mixture and conditional
study proposal.

## Derivation

**Step 1.** Locate the old cell `from`. If outside the proposal, stay. Evaluate the
reverse endpoint `current` at the actual old innovations. Choose `to` by
cumulative mass, draw its globals and evaluate `next` with a fresh
conditional draw.

**Step 2.** [`ModeJumps::endpoint()`](bt__ModeJumps__endpoint.md) returns $`D(x)=\log\pi(x)-\log h_c(z\mid u)`$
including the coordinate Jacobians. For proposed $`y=(d,v,z')`$ use

```math
\log r=D(y)-D(x)+\log w_c+\log q_c(u)-\log w_d-\log q_d(v).
```

**Step 3.** Accept when the log uniform is below `ratio`. Both flows equal
$`\min(\pi(x)Q(y),\pi(y)Q(x))`$. On rejection restore every old node.

**Step 4.** After acceptance refresh all dormant parameters from their priors
conditional on the new switches. These normalized factors cancel in the
full ratio.

## What must not change

Use the old proposal in the numerator, including its study density. Keep the
primary sampler for states outside the proposal.

## Decisions

None recorded

## Checks

`tests/testthat/test-generic-samplers.R` and
`tests/testthat/test-clustered-jumps.R` and `maths/checks/jump-identities.py`
