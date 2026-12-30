<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Continuous and atomic parts of a prior curve

Constructs density and spike data for scalar prior plots.

| | |
| --- | --- |
| Function | `bt_prepare_plot.bt_law()` in [R/law-display.R](../../R/law-display.R) |
| Uses | `.bt_half_iqr_window()`, `.bt_open_endpoint_is_zero()`, `.bt_transform_eval()`, `.bt_transform_inv()`, `.bt_transform_poles()`, `.bt_validate_range_controls()`, `.model_stop()`, [`bt_cdf()`](bt_cdf.md), [`bt_components()`](bt_components.md), [`bt_law_info()`](bt_law_info.md), `bt_law_range()`, [`bt_log_density()`](bt_log_density.md), `bt_plot_spec()`, `bt_pretty_axes()`, [`bt_quantile()`](bt_quantile.md), `bt_resolve_layout()`, [`bt_transform_support()`](bt_transform_support.md) |
| Used by | none |

## Model and estimand of the displayed prior measure

For a monotone display map $`g`$ let $`C`$ index continuous
components and $`A`$ points at $`m_j`$. The target is the law of
$`g(X)`$ with the original component probabilities $`\pi_j`$.

## Derivation

**Step 1.** Resolve [`bt_components()`](bt_components.md) and separate points. Sum `spike_m` at
coincident locations before and after mapping. The mass at $`y`$
is $`\sum_{j\in A}\pi_j 1[g(m_j)=y]`$.

**Step 2.** On the displayed `grid` use `.bt_transform_inv()` for `x_eval`
and `jac_eval`. Exponentiate [`bt_log_density()`](bt_log_density.md) for each component.

```math
f_Y(y)=|(g^{-1})'(y)|\sum_{j\in C}\pi_j f_j(g^{-1}(y)).
```

Its full integral is `expected_mass` $`=\sum_{j\in C}\pi_j`$.

**Step 3.** `grid_mass` sums $`(y_i+y_{i+1})\Delta x_i/2`$ over the finite
plotted ordinates and abscissae. This measures only the grid area.

## What must not change

Preserve the continuous mass alongside the spikes. Neither cropping
nor a change of units justifies normalizing the visible curve to one.

## Decisions

None recorded

## Checks

`tests/testthat/test-plotting-core.R`, `tests/testthat/test-maths-t1.R`
