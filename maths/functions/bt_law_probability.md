<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Density, strict tails and mass of an affine law

Supplies the four contributions for a single coordinate in a contrast.

| | |
| --- | --- |
| Function | `bt_law_probability()` in [R/linear-coordinates.R](../../R/linear-coordinates.R) |
| Uses | [`.law_context()`](dot-law_context.md), `.law_log_density()`, `.law_log_tails()`, `.law_scalar()`, `.ordinate_error()`, `.require_proper()` |
| Used by | `.atom_mixture()`, `.conv_law_tails()`, [`.convolve_pair()`](dot-convolve_pair.md), [`.log_smoothed_density()`](dot-log_smoothed_density.md), `.multiplier_average()`, `.odds_law()`, [`.ordered_affine_beta_prob()`](dot-ordered_affine_beta_prob.md), [`.ordered_dirichlet3_product_prob()`](dot-ordered_dirichlet3_product_prob.md), [`.ordered_inv_abs_moment()`](dot-ordered_inv_abs_moment.md), [`.ordered_irwin_hall_product_prob()`](dot-ordered_irwin_hall_product_prob.md), [`.ordered_scaled_beta_prob()`](dot-ordered_scaled_beta_prob.md), `.share_below()`, `.single_law_probability()`, [`.variance_law()`](dot-variance_law.md), [`bt_effect_probability()`](bt_effect_probability.md), [`bt_program_law()`](bt_program_law.md), [`bt_r2_average()`](bt_r2_average.md), [`bt_r2_law()`](bt_r2_law.md), [`bt_r2_probability()`](bt_r2_probability.md), [`bt_shape_ordinate()`](bt_shape_ordinate.md) |

## Model and estimand of an affine prior

Let $`X`$ have the declared proper law, including its truncation
and mixture weights. For $`T=b+sX`$ return
$`(f_T(t),P(T<t),P(T>t),P(T=t))`$ where density refers only to the
continuous part.

## Derivation

**Step 1.** A fixed value gives zero density and three indicators. If `scale` is
zero the value is `offset`. Allow relative rounding of a point by
$`10^{-12}\max(|b|,|T|,|t|)`$.

**Step 2.** Otherwise set `from` to $`z=(t-b)/s`$. For a continuous component
with original density $`f`$ and retained probability $`M`$
between $`l,u`$, inside its support use

```math
f_T(t)=\frac{f(z)}{|s|M},\quad L=\frac{\int_l^z f(x)\,dx}{M},\quad R=\frac{\int_z^u f(x)\,dx}{M}.
```

The inverse slope gives the density factor. Swap `left` and `right`
for negative `scale`. Outside, use zero density and the entire mass on one side.

**Step 3.** `.single_law_probability()` keeps fixed products separate in
$`d_{lo}=(t-b-sl)/s`$ and $`d_{hi}=(su+b-t)/s`$.
`.conv_log_density()` and `.conv_law_tails()` use these distances
near an end. Use the reflected beta law at one, gamma probabilities
near zero, distance over width for a uniform and $`f(e)d/M`$
to first order at a smooth end $`e`$.

**Step 4.** Average all four entries with the component probabilities.

## What must not change

Use the absolute slope only on density. A continuous endpoint height carries no discrete mass.

## Decisions

None recorded

## Checks

* `tests/testthat/test-ordinates.R`
* `tests/testthat/test-laws.R`
* `tests/testthat/test-component-law.R`
