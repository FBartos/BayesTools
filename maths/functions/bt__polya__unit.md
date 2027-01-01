<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Alternating series sampler for one Polya-Gamma unit

[`bt::polya::draw()`](bt__polya__draw.md) sums these units for small integer shapes.

| | |
| --- | --- |
| Function | `bt::polya::unit()` in [src/polya_gamma.h](../../src/polya_gamma.h) |
| Refers to | [`bt::polya::draw()`](bt__polya__draw.md) |
| Referred to by | [`bt::polya::draw()`](bt__polya__draw.md) |
<<<<<<< HEAD
| Name also occurs in | `.bridge_coefficients()`, `.bridge_standardize()`, `.bt_build_gg_layers()`, `.budget_plan()`, `.conditional_priors()`, `.effect_block()`, `.expired()`, `.linear_projection_plan()`, `.ordered_axis_unit()`, `.ordered_eval_component()`, `.ordered_linear_partition()`, `.ordered_share_rows()`, `.ordered_shares()`, `.prior_draws()`, `.r2_contrast()`, `.r2_open_shapes()`, `.r2_share_draws()`, `.rows_code()`, `.sampler_budget()`, `.sampler_correlations()`, `.sampler_normal()`, `.singular_scales()`, `.structured_limits()`, `.structured_masks()`, `.structured_plan()`, `.structured_projection()`, `.structured_recipe()`, `.structured_sd()`, `.structured_side()`, `.structured_simulation()`, `.unit_budget()`, `bt_autofit_control()`, `bt_coefficients()`, `bt_covariance()`, `bt_effect_probability()`, `bt_linear_coordinates()`, `bt_ordered_contrast()`, `bt_r2_atoms()`, `bt_r2_budget()`, `bt_r2_gate_prior()`, `bt_r2_law()`, `bt_r2_sampler()`, `bt_r2_sds()`, `bt_random_units()`, `bt_structured_draws()`, `bt_total_budget_density()`, `bt_total_budget_line()`, `bt_total_budget_plan()`, `bt_total_budget_polar()`, `theme_bayestools()`, `inst/include/BayesTools_cpp20.hpp`, `inst/include/BayesTools_windows_math.h`, `src/bt_allocation_conv.h`, `src/bt_covariance_factors.h`, `src/bt_sampler_plan.h`, `src/budget-sweep.cpp`, `src/budget_sweep.h`, `src/effect-moves.cpp`, `src/gaussian-nodes.cpp`, `src/gaussian_joint.h`, `src/gaussian_reduced.h`, `src/jags-console.cpp`, `src/latent_rows.h`, `src/normal-sweep.cpp`, `src/normal_sweep.h`, `src/orbit.h`, `src/polya_gamma.h`, `src/reduced-sampler.cpp`, `src/row-families.cpp`, `src/row_nodes.h`, `src/row_updates.h`, `src/samplers.cpp`, `src/windows-math.c` |
=======
| Name also occurs in | `.bridge_coefficients()`, `.bridge_standardize()`, `.bt_build_gg_layers()`, `.budget_plan()`, `.conditional_priors()`, `.effect_block()`, `.expired()`, `.linear_projection_plan()`, `.ordered_axis_unit()`, `.ordered_eval_component()`, `.ordered_linear_partition()`, `.ordered_shares()`, `.prior_draws()`, `.r2_contrast()`, `.r2_open_shapes()`, `.r2_share_draws()`, `.rows_code()`, `.sampler_budget()`, `.sampler_correlations()`, `.sampler_normal()`, `.singular_scales()`, `.structured_limits()`, `.structured_masks()`, `.structured_plan()`, `.structured_projection()`, `.structured_recipe()`, `.structured_sd()`, `.structured_side()`, `.structured_simulation()`, `.unit_budget()`, `bt_autofit_control()`, `bt_covariance()`, `bt_effect_probability()`, `bt_linear_coordinates()`, `bt_ordered_contrast()`, `bt_r2_atoms()`, `bt_r2_budget()`, `bt_r2_gate_prior()`, `bt_r2_law()`, `bt_r2_sampler()`, `bt_r2_sds()`, `bt_structured_draws()`, `bt_total_budget_density()`, `bt_total_budget_line()`, `bt_total_budget_plan()`, `bt_total_budget_polar()`, `theme_bayestools()`, `inst/include/BayesTools_cpp20.hpp`, `inst/include/BayesTools_windows_math.h`, `src/bt_allocation_conv.h`, `src/bt_covariance_factors.h`, `src/bt_sampler_plan.h`, `src/budget-sweep.cpp`, `src/budget_sweep.h`, `src/deleted_rows.h`, `src/effect-moves.cpp`, `src/gaussian-nodes.cpp`, `src/gaussian_joint.h`, `src/gaussian_reduced.h`, `src/jags-console.cpp`, `src/latent_rows.h`, `src/normal-sweep.cpp`, `src/normal_sweep.h`, `src/orbit.h`, `src/polya_gamma.h`, `src/reduced-sampler.cpp`, `src/row-families.cpp`, `src/row_nodes.h`, `src/row_updates.h`, `src/samplers.cpp`, `src/windows-math.c` |
>>>>>>> 8513bc1c

## Model and estimand of one tilted unit

For $`W\sim\mathrm{PG}(1,c)`$ draw $`X=4W`$ by the Devroye
method of Polson, Scott and Windle (2013, section 4). With
$`z=|c|/2`$, the density of $`X`$ is
$`\cosh(z)e^{-z^2 x/2}\sum_{n\ge0}(-1)^n a_n(x)`$.

## Derivation

**Step 1.** For $`h=n+1/2`$ use the two series for `term`, switching at
`t` $`=0.64`$ so the terms decrease:

```math
a_n(x)=\pi h\begin{cases}(2/(\pi x))^{3/2}e^{-2h^2/x},&x\le t,\\e^{-\pi^2h^2x/2},&x>t.\end{cases}
```

**Step 2.** The tilted first term envelopes the sum. Above `t` its integral
is $`\pi e^{-rt}/(2r)`$ with `rate` $`r=\pi^2/8+z^2/2`$.
Below `t` it is the truncated inverse Gaussian integral

```math
2[e^{-z}\Phi((tz-1)/\sqrt t)+e^z\Phi(-(tz+1)/\sqrt t)].
```

`right` is the upper integral divided by their sum. For
$`z\ge30`$ the upper mass is treated as negligible.

**Step 3.** Draw above by a shifted exponential. Below, for $`tz<1`$,
the substitution $`x=t/(1+te)^2`$ gives a density in $`e>0`$
proportional to $`\exp[-e-te^2/2-z^2x/2]`$. Thin a unit
exponential twice. Otherwise use an inverse Gaussian of mean
$`1/z`$ and shape one truncated above at `t`.

**Step 4.** Compare `level` uniform under the first term to the alternating
partial sums. Odd partial sums bound below and even ones above.
Accept below a lower bound and restart above an upper bound.

## What must not change

The tilt cancels from the comparison. Divide the accepted draw by four.

## Decisions

None recorded

## Checks

* `tests/testthat/test-latent-rows.R`
