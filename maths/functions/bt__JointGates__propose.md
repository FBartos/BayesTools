<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Joint Metropolis move for location gates and group intercepts

Proposes the full location block at a held selection label.

| | |
| --- | --- |
| Function | `bt::JointGates::propose()` in [src/joint_gates.h](../../src/joint_gates.h) |
| Refers to | [`bt::JointGates::condition()`](bt__JointGates__condition.md), [`bt::JointGates::directions()`](bt__JointGates__directions.md), [`bt::JointGates::row()`](bt__JointGates__row.md), [`bt::JointGates::solve()`](bt__JointGates__solve.md) |
| Referred to by | [`.joint_gate_plan()`](dot-joint_gate_plan.md), [`bt::JointGates::directions()`](bt__JointGates__directions.md), [`bt::JointGates::update()`](bt__JointGates__update.md) |
| Name also occurs in | `src/budget_sweep.h`, `src/gaussian-average.cpp`, `src/joint_gates.h`, `src/latent_rows.h`, `src/orbit.h`, `src/reduced-sampler.cpp`, `src/row_updates.h` |

## Model and estimand of the gate acceptance ratio

Write the fitted mean as $`o+Xb+Zz`$, where `beta` $`b`$ is the
gated coefficient vector and $`z`$ consists of independent standard normal
innovations. Given the label, scale, weights and all other terms, preserve
$`u=z+Hb`$ and target the graph likelihood times the prior of the raw
coefficients, switches and innovations.

## Derivation

**Step 1.** [`JointGates::directions()`](bt__JointGates__directions.md) gives `H` and $`W=X-ZH`$. The map
$`(b,z)\mapsto(b,z+Hb)`$ is a shear of determinant one at each
mask. Subtract $`Wb`$ from the mean to recover `offset` $`o+Zu`$.

**Step 2.** Expanding $`-\|u-Hb\|^2/2`$ gives `zQ` equal to $`H^\top H`$
and `zh` equal to $`H^\top u`$. Add row contributions to form
`Q` and `h`. At anchor increment `x` a row of score `g` and information
`v` adds $`W_i^\top(g+vx)`$ and $`vW_i^\top W_i`$.

**Step 3.** Start with Gaussian rows. If the smallest held weight exceeds the
largest times the square root of machine precision, refine twice using
[`JointGates::row()`](bt__JointGates__row.md) at the preceding all-active mean. These anchors
depend on `u` and held data only, so the reverse proposal is identical.

**Step 4.** Sample a mask by [`JointGates::condition()`](bt__JointGates__condition.md), use [`JointGates::solve()`](bt__JointGates__solve.md)
for the active coefficients, draw the dormant ones from their priors
and set $`z'=z+H(b-b')`$. The proposal density is proportional to the
joint prior at fixed `u` times $`\exp A(b)`$, with

```math
A(b)=(h-\mathrm{zh})^\top b-b^\top(Q-\mathrm{zQ})b/2.
```

**Step 5.** The reverse to forward density ratio cancels all prior terms in the
target ratio. Subtract `approx` equal to $`A(b')-A(b)`$ from the
exact log likelihood difference. Accept with probability
$`\min(1,\exp(\mathrm{diff}))`$. A rejection restores `old`.

## What must not change

Keep the current gate pattern out of the anchors. Include both off-diagonal terms once in the half quadratic. An undefined ratio cannot accept.

## Decisions

None recorded

## Checks

`tests/testthat/test-joint-gates.R` and `maths/checks/joint-gates.py`.
