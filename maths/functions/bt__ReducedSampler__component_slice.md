<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Log variance and optional indicator

| | |
| --- | --- |
| Function | `bt::ReducedSampler::component_slice()` in [src/reduced-sampler.cpp](../../src/reduced-sampler.cpp) |
| Refers to | [`bt::budget::log_parts()`](bt__budget__log_parts.md) |
| Referred to by | [`bt::ReducedSampler::component_step()`](bt__ReducedSampler__component_step.md), [`bt::ReducedSampler::dispersion()`](bt__ReducedSampler__dispersion.md) |
| Name also occurs in | `src/reduced-sampler.cpp` |

## Model and estimand of log variance and optional indicator

At fixed coefficients, other amounts and Gaussian rows, let $`v_i>0`$ be
`amounts`, $`h=\sum_i v_i`$ the random half in [`log_parts()`](bt__budget__log_parts.md), and $`L_j(gv_j)`$
the likelihood integrated over group effects. The shares have a uniform Dirichlet
prior. The indicator $`g`$ is compulsory or independently fair. Target the joint
conditional of $`(\log v_j,g)`$.

## Derivation

1. Changing $`(h,v_1/h,\ldots,v_{m-1}/h)`$ to amounts has absolute determinant
   $`h^{m-1}`$. Thus the density in log amounts is that in $`\log h`$ times
   $`\prod_i v_i/h^m`$. The loop adds the log fractions. For one slope the factor
   is one, even when a fixed half shares its unit.
2. Evaluate `closed` at zero loading, retaining the positive amount in the prior.
   Slice the log amount against this prior times $`L_j(v_j)+L_j(0)`$ for a fair
   gate, or just $`L_j(v_j)`$ when compulsory.
3. Recompute `odds` at the accepted amount and draw the gate with probability
   $`L_j(v_j)/(L_j(v_j)+L_j(0))`$. If $`K`$ balances the marginal $`m(x)`$,
   the forward flow is $`m(x)K(x,dy)p(g\mid x)p(g'\mid y)`$. Swapping the
   endpoints leaves this unchanged.

## What must not change

A rejected open trial contributes zero likelihood to that branch only. The balance
argument applies where both endpoints can be evaluated. Retain the prior mass of a
closed amount.

## Decisions

None recorded

## Checks

`maths/checks/variance-components.py` and
`glmmBMA/tests/testthat/test-component-anchors.R`.
