<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Model with shared inclusion indicators

| | |
| --- | --- |
| Function | `bt_model()` in [R/model.R](../../R/model.R) |
| Refers to | [`.compile_model()`](dot-compile_model.md) |
| Referred to by | [`.beta_logit_code()`](dot-beta_logit_code.md), [`bt::gaussian_joint_update()`](bt__gaussian_joint_update.md), [`bt_sampler_program()`](bt_sampler_program.md) |
| Name also occurs in | `.compile_model()`, `.effect_parts()`, `.linear_projection_plan()`, `.linear_states()`, `.predictor_view()`, `.prior_draws()`, `bt_component_scales()`, `bt_contributions()`, `bt_fit()`, `bt_gaussian_sampler()`, `bt_initial()`, `bt_linear_coordinates()`, `bt_model_add_monitors()`, `bt_model_modules()`, `bt_program_law()`, `bt_r2_orbit()`, `bt_sampler_program()`, `bt_total_budget_part()`, `src/gaussian_joint.h` |

## Model and estimand of a scalar model

Given data $`y`$, let $`G_k`$ select the alternative or null
law for all coordinates of group $`k`$. The posterior is

```math
p(G,\theta\mid y)\propto L(y\mid\theta)\,p(G)\prod_j\pi_{j,G_{k(j)}}(\theta_j).
```

Here `syntax` supplies the observation model. Ungated groups are always
included and points have unit mass at their declared values.

## Derivation

[`.compile_model()`](dot-compile_model.md) binds `priors` and `nulls` to `nodes` in the order
of their identifiers, sharing one Bernoulli draw per gated group.

## Decisions

None recorded

## Checks

`tests/testthat/test-projection.R` and `tests/testthat/test-maths-regression.R`
