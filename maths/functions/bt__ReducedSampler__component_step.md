<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Integrated intercept and slope moves

| | |
| --- | --- |
| Function | `bt::ReducedSampler::component_step()` in [src/reduced-sampler.cpp](../../src/reduced-sampler.cpp) |
| Refers to | [`bt::ReducedSampler::component_slice()`](bt__ReducedSampler__component_slice.md), [`bt::ReducedSampler::integrated()`](bt__ReducedSampler__integrated.md), [`bt::reduced::NestedIntercepts::Score::eliminate()`](bt__reduced__NestedIntercepts__Score__eliminate.md) |
| Referred to by | [`bt::ReducedSampler::latent_update()`](bt__ReducedSampler__latent_update.md), [`bt::ReducedSampler::update_components()`](bt__ReducedSampler__update_components.md), [`bt_gaussian_sampler()`](bt_gaussian_sampler.md) |
| Name also occurs in | `src/reduced-sampler.cpp` |

## Model and estimand of integrated intercept and slope moves

Given a Gaussian row kernel with linear terms `k` and weights `w`, fixed
coefficients, correlation and other budget halves, integrate independent standard
normal innovations over all groups. Update either the nested intercept amounts or
one gated slope amount by [`component_slice()`](bt__ReducedSampler__component_slice.md).

## Derivation

1. For intercepts use $`v_j=h\,\mathrm{fractions}_j`$. A present intercept
   contributes variance $`\mathrm{scale}^2v_j`$.
   [`NestedIntercepts::Score::eliminate()`](bt__reduced__NestedIntercepts__Score__eliminate.md) integrates children first. Within a slice,
   constants below the changing level cancel.
2. For a slope, `direction` is the complete open loading row divided by $`\sqrt h`$, evaluated from the graph even at a closed start. Multiplying it by $`\sqrt v`$ or zero preserves its correlation with the intercept whenever present.
   [`integrated()`](bt__ReducedSampler__integrated.md) supplies the Gaussian likelihood with that row replaced.
3. Each amount and indicator step is reversible by marginal slicing and conditional
   sampling. The adjoint of the sequence visits the levels in reverse order. Store
   the sum and fractions, including closed components. Refresh the reduced quadratic
   before a backward sweep uses the changed loadings.
4. As in [`integrated()`](bt__ReducedSampler__integrated.md), keep the current likelihood but give a changed loading no
   acceptable density if the precision is unresolved. For the tree this tests the
   product of the surviving fractions on each path. This numerical rejection does
   not replace a precision by a floor.

## What must not change

Conditional balance is an exact-arithmetic statement. A start outside numerical
resolution can move back in without a representable reverse trial. The ordinary
slope update shares this limitation at extreme grouped logistic trial counts.

## Decisions

None recorded

## Checks

`maths/checks/variance-components.py` and
`tests/testthat/test-variance-components.R`.
