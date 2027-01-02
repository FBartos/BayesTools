<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Conditional log length of one variance part

Supplies the prior terms and their derivatives for a proposed gate state.

| | |
| --- | --- |
| Function | `bt::budget::conditional()` in [src/budget_sweep.h](../../src/budget_sweep.h) |
| Refers to | [`bt::budget::log_parts()`](bt__budget__log_parts.md), [`bt::budget::update_fixed()`](bt__budget__update_fixed.md) |
| Referred to by | [`bt::ReducedSampler::coefficients()`](bt__ReducedSampler__coefficients.md), [`bt::ReducedSampler::random_steps()`](bt__ReducedSampler__random_steps.md), [`bt::budget::Envelope::build()`](bt__budget__Envelope__build.md), [`bt::budget::refresh_closed()`](bt__budget__refresh_closed.md), [`bt::budget::update_fixed()`](bt__budget__update_fixed.md) |
| Name also occurs in | `.budget_contrast()`, `.budget_partition()`, `.budget_probability()`, `.effect_parts()`, `.expand_priors()`, `.format_tests()`, `.linear_states()`, `.simulate_budget_contrast()`, `bt_continuous_support()`, `bt_effect_draws()`, `bt_effect_probability()`, `bt_gaussian_ordinate()`, `bt_hypothesis_table()`, `bt_linear_density()`, `bt_linear_law()`, `bt_linear_partition()`, `bt_linear_probability()`, `bt_project()`, `bt_r2_law()`, `bt_structured_draws()`, `bt_test()`, `inst/include/BayesTools_cpp20.hpp`, `src/bt_bridge_core.h`, `src/budget-sweep.cpp`, `src/budget_sweep.h`, `src/effect-moves.cpp`, `src/gaussian-average.cpp`, `src/gaussian-nodes.cpp`, `src/gaussian_joint.h`, `src/gaussian_reduced.h`, `src/group_quadrature.h`, `src/jags-target.cpp`, `src/joint_gates.h`, `src/latent_rows.h`, `src/latent_shape.h`, `src/log_gamma_mixture.h`, `src/mode-jumps.cpp`, `src/nested_intercepts.h`, `src/normal_sweep.h`, `src/orbit.h`, `src/polya_gamma.h`, `src/reduced-sampler.cpp`, `src/row-families.cpp`, `src/row_updates.h`, `src/samplers.cpp` |

## Model and estimand of a log length

Fix all other parts and gates. For the proposed `open` status of this
part $`x=f`$ or $`h`$, evaluate the density in $`y=\log\sqrt{x}`$
from [`log_parts()`](bt__budget__log_parts.md), optionally multiplied by the likelihood along a
fixed direction in [`update_fixed()`](bt__budget__update_fixed.md). Keep relative mass between gates.

## Derivation

**Step 1.** Since $`dx/dy=2x`$, the density in log variance needs just a common
factor two. For an unsplit unit `shape` is $`\alpha_j`$. For a split
start with $`c_j`$ or $`d_j`$ and `half` equal to the partner
$`h_*`$. The denominator gives `half_power` $`=-c_j-d_j`$.

**Step 2.** The unit contributes $`v_j^{\alpha_j}`$. If $`v_j=x+h_*`$,
add $`\alpha_j`$ to `half_power`. For a sole open half under
redistribution, add it to `shape` if this part is open. Otherwise
$`v_j=h_*`$ and the unit power and both totals enter `level`.

**Step 3.** Write the remaining factors as $`V^{-A}U^a(1+U)^{-a-b}`$.
For removal or no open units combine the powers in `rest_power`. Otherwise
`rest` offsets $`V`$, `used` offsets a varying $`U`$, and
`tail_at` offsets $`1+U`$. Put fixed factors in `level`.

**Step 4.** Thus `Radial::eval()` adds terms with powers $`p`$ and offsets $`z`$
to `level` and $`2\,\mathrm{shape}\,y`$. For $`s=x/(z+x)`$,

```math
p\log(z+x)\quad\Rightarrow\quad 2ps,\quad 4ps(1-s).
```

The likelihood term $`\ell e^y-Cx/2`$ has derivatives
$`\ell e^y-Cx`$ and $`\ell e^y-2Cx`$.

## What must not change

A closed part can still change the full latent total if all gates are
closed. A constant in length can vary with the gate.

## Decisions

None recorded

## Checks

* `tests/testthat/test-gaussian-sampler.R`
* `tests/testthat/test-maths-budget-gates.R`
* `maths/checks/budget-parts.wl`
