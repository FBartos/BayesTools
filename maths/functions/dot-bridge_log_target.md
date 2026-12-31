<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Joint density in free model coordinates

Scores a batch for [`.bridge_scores()`](dot-bridge_scores.md) or a fixed state for `.bridge_integrand()`.
The default JAGS likelihood uses [`Likelihood::evaluate()`](Likelihood__evaluate.md).

| | |
| --- | --- |
| Function | `.bridge_log_target()` in [R/bridge-score.R](../../R/bridge-score.R) |
| Refers to | [`.bridge_scores()`](dot-bridge_scores.md), [`Likelihood::evaluate()`](Likelihood__evaluate.md), [`bt_bridge_draws()`](bt_bridge_draws.md) |
| Referred to by | [`.bridge_binding()`](dot-bridge_binding.md), [`.bridge_estimate()`](dot-bridge_estimate.md), [`.bridge_state_binding()`](dot-bridge_state_binding.md), [`.structured_bridge()`](dot-structured_bridge.md), [`Likelihood::evaluate()`](Likelihood__evaluate.md) |
| Name also occurs in | `.bridge_integrand()`, `.bridge_score_piece()` |

## Model and estimand of the unnormalized posterior

Given data $`y`$, independent primitive coordinates $`x_j\sim\pi_j`$
and physical parameters $`h(x)`$, the target with respect to $`dx`$ is

```math
f(x)=p(y\mid h(x))\prod_j\pi_j(x_j),\qquad Z=\int f(x)\,dx.
```

For a product model this is conditional on the discrete state. For
[`bt_bridge_draws()`](bt_bridge_draws.md) the callback supplies the entire joint density in
the given coordinates, including prior and any earlier Jacobian.

## Derivation

**Step 1.** For a beta variable with shapes $`a,b`$ monitored as log odds $`z`$,
write $`u=S(z)`$ for the logistic function. Multiply its density by
$`du/dz=u(1-u)`$. The log contribution to `prior` is

```math
a\log S(z)+b\log S(-z)-\log B(a,b).
```

**Step 2.** For each remaining `block`, sum normalized log densities over its
columns. For a truncated law divide the base density by its mass
on the declared interval. An improper law retains its arbitrary scale.

**Step 3.** On rows with finite `prior`, `.bridge_values()` restores points, converts
logits and reconstructs physical coefficients and aliases. Ordered sticks
use both logit tails in the reconstruction. Add the joint log likelihood
once, including all observation constants. For integrated auxiliaries
$`v`$, the callback supplies $`\log\int p(y\mid h(x),v)\pi(v\mid x)\,dv`$.

**Step 4.** With no free coordinates the empty product is one. With an external
joint callback the prior blocks are also empty.

## What must not change

Do not charge density for aliases or for reporting a deterministic coefficient.
Only models with matching improper factors can cancel their unknown constants.

## Decisions

None recorded

## Checks

* `maths/checks/bridge-identities.wl`
* `tests/testthat/test-bridge.R`
* `tests/testthat/test-structured-bridge.R`
* `tests/testthat/test-maths-evidence.R`
