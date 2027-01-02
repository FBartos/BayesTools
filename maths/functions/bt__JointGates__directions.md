<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Compensating directions for the group intercepts

Builds the shift of the sampled innovations in [`JointGates::propose()`](bt__JointGates__propose.md).

| | |
| --- | --- |
| Function | `bt::JointGates::directions()` in [src/joint_gates.h](../../src/joint_gates.h) |
| Refers to | [`bt::JointGates::propose()`](bt__JointGates__propose.md) |
| Referred to by | [`bt::JointGates::propose()`](bt__JointGates__propose.md) |
| Name also occurs in | `.budget_plan()`, `.effect_basis()`, `inst/include/BayesTools_cpp20.hpp`, `src/bt_sampler_plan.h`, `src/budget_sweep.h`, `src/effect-law.cpp`, `src/effect-moves.cpp`, `src/effect_moves.h`, `src/gaussian-average.cpp`, `src/gaussian-nodes.cpp`, `src/gaussian_joint.h`, `src/group_quadrature.h`, `src/jags-console.cpp`, `src/joint_gates.h`, `src/mode-jumps.cpp`, `src/normal-sweep.cpp`, `src/reduced-sampler.cpp`, `src/samplers.cpp` |

## Model and estimand of the compensating directions

With fixed precision `P`, design `X` and loaded group matrix $`Z`$,
choose `H` to approximately minimize
$`\|P^{1/2}(X-ZH)\|_F^2+\|H\|_F^2`$. Return `W` equal to $`X-ZH`$.

## Derivation

1. Differentiating gives $`(I+Z^\top P Z)H=Z^\top P X`$.
2. Within term `t` the groups have disjoint rows. Add back its current
   contribution to `W`. For each column and group divide the sum of
   $`sP_i W_i`$ by $`1+s^2\sum P_i`$, using the term loading `s`.
3. Subtract the new contribution. One pass solves one term. With several
   terms take four block Gauss-Seidel passes from zero.

## What must not change

Both directions must use the same fixed number of passes. Exactness requires the same shift, not an exact solution.

## Decisions

None recorded

## Checks

`tests/testthat/test-joint-gates.R` checks the posterior with one sampled intercept.
RoBMA's `tests/testthat/test-joint-gates.R` exercises two grouping terms.
