<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Unit-rate gamma variates

Used for Polya-Gamma series terms, Student precisions, mixed Poisson
rates and the probit moment approximation.

| | |
| --- | --- |
| Function | `bt::polya::gamma()` in [src/polya_gamma.h](../../src/polya_gamma.h) |
| Refers to | none |
| Referred to by | none |
| Name also occurs in | `.bt_component_open_limit()`, `.budget_simulation()`, `.conv_end_asymp()`, `.conv_end_order()`, `.conv_law_tails()`, `.conv_log_density()`, `.law_parameters()`, `.ordered_inv_abs_moment()`, `.row_response()`, `.sampler_budget()`, `.sampler_normal()`, `.structured_bridge()`, `bt_program()`, `bt_r2_orbit()`, `src/bt_allocation_conv.h`, `src/gaussian-nodes.cpp`, `src/gaussian_reduced.h`, `src/latent_rows.h`, `src/log_gamma_mixture.h`, `src/normal-sweep.cpp`, `src/normal_sweep.h`, `src/polya_gamma.h`, `src/row_families.h`, `src/row_updates.h`, `src/samplers.cpp` |

## Model and estimand of a gamma draw

For `shape` $`a>0`$, draw from
$`f(t)=t^{a-1}e^{-t}/\Gamma(a)`$ on the positive half-line.

## Derivation

**Step 1.** For $`a<1/2`$, multiply an independent $`\Gamma(a+1,1)`$
by $`U^{1/a}`$. The latter is beta with parameters $`a,1`$.
Integrating their product density gives
$`a t^{a-1}\int_t^\infty e^{-u}du/\Gamma(a+1)=f(t)`$.

**Step 2.** Otherwise use the cubic proposal of Marsaglia and Tsang (2000).
For standard normal $`x`$, `d` $`=a-1/3`$,
`c` $`=1/\sqrt{9d}`$, keep `s` $`=1+cx>0`$ and put
`v` $`=s^3`$. The Jacobian of $`t=dv`$ is $`3dcs^2`$.
Dividing by the normal density and scaling to one at zero gives

```math
\log P(\mathrm{accept}\mid x)=x^2/2+d-dv+d\log v.
```

Its derivative in $`s`$ is $`-3d(s-1)^3/s`$, so zero
on the normal scale maximizes the ratio.

## What must not change

A gamma draw with rate $`r`$ requires division by $`r`$.

## Decisions

None recorded

## Checks

* `tests/testthat/test-latent-rows.R`
