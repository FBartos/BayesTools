<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Prior components within one inclusion state

Builds the law used by `prior_mixture()`, the model compiler and [`bt_components()`](bt_components.md).

| | |
| --- | --- |
| Function | `bt_mixture()` in [R/mixture.R](../../R/mixture.R) |
| Refers to | [`bt_components()`](bt_components.md), [`bt_law_jags()`](bt_law_jags.md) |
| Referred to by | [`bt_log_density()`](bt_log_density.md), [`bt_spike_gate()`](bt_spike_gate.md), [`prior()`](prior.md) |
| Name also occurs in | `.bridge_declared_states()`, `.bridge_is_all_point_model()`, `.bridge_state_binding()`, `.bt_component_open_limit()`, `.bt_law_natural_support()`, `.bt_law_poles()`, `.budget_plan()`, `.check_term_priors()`, `.compile_model()`, `.conditional_priors()`, `.configuration_laws()`, `.deterministic_law_location()`, `.effect_parts()`, `.has_atom()`, `.law_improper()`, `.log_smoothed_density()`, `.mixture_laws()`, `.mixture_terms_density()`, `.proper_sd()`, `.sampler_linked()`, `.sampler_positive()`, `.simulate_budget_contrast()`, `.single_law_probability()`, `.stratified_rng()`, `.symmetric_law()`, `.threshold_orders()`, `bt_cdf()`, `bt_components()`, `bt_frozen()`, `bt_law_info()`, `bt_law_probability()`, `bt_law_range()`, `bt_light_tails()`, `bt_log_density()`, `bt_prepare_plot.bt_law()`, `bt_program_law()`, `bt_quantile()`, `bt_rescale()`, `bt_rng()`, `bt_spike_gate()`, `bt_tail_index()`, `bt_total_budget()`, `bt_total_budget_fraction()`, `bt_transform_poles()`, `bt_zero_order()`, `prior_g()`, `prior_mixture()` |

## Model and estimand of a mixture and its relative weight

For positive weights $`w_j`$ let $`W=\sum_j w_j`$,
$`P(J=j)=\pi_j=w_j/W`$ and $`X\mid J=j\sim P_j`$.
The prior measure is $`\sum_j\pi_j P_j`$. The state has weight $`W`$.

## Derivation

**Step 1.** Normalize `weights` once into `probability`. Retain `raw_weights`
for CDF comparisons, allowing a common power of two. Bounds are the
outermost component limits. For any integrable $`h`$,

```math
E[h(X)]=\sum_j\pi_j E_j[h(X)].
```

This gives moments with $`h(x)=x^k`$ and atom masses with
$`h(x)=1[x=t]`$. If means and variances exist, expanding around
$`\mu=\sum_j\pi_j\mu_j`$ gives
$`\mathrm{Var}(X)=\sum_j\pi_j[v_j+(\mu_j-\mu)^2]`$.

**Step 2.** `.mixture_code()` draws `choice` by `dcat` and one value per
component via [`bt_law_jags()`](bt_law_jags.md). The inner product selects
$`\sum_j1[J=j]X_j`$. Unused proper priors integrate to one.

**Step 3.** Against a null of weight $`w_0`$, ordinary prior odds are
$`W/w_0`$. Conditional component probabilities still sum to one.

## What must not change

Normalize each truncated component before mixing. A point alternative
is still an alternative. Component identity does not define inclusion.

## Decisions

None recorded

## Checks

`tests/testthat/test-component-law.R`, `tests/testthat/test-maths-laws.R`
