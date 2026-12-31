<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Density integral on one side of zero

Used for affine Beta, uniform-sum and three-weight projections.

| | |
| --- | --- |
| Function | `.ordered_product_s_density()` in [R/ordered-beta.R](../../R/ordered-beta.R) |
| Refers to | none |
| Referred to by | [`.ordered_affine_beta_prob()`](dot-ordered_affine_beta_prob.md), [`.ordered_dirichlet3_product_prob()`](dot-ordered_dirichlet3_product_prob.md), [`.ordered_irwin_hall_product_prob()`](dot-ordered_irwin_hall_product_prob.md) |
| Name also occurs in | `.ordered_affine_beta_prob()`, `.ordered_dirichlet3_product_prob()`, `.ordered_irwin_hall_product_prob()` |

## Model and estimand of a product panel

For independent continuous $`S,T`$ and nonzero $`y`$, find the
contribution to the density of $`ST`$ at $`y`$ from an interval
$`I`$ of projection values with one sign.

## Derivation

**Step 1.** For fixed $`s`$, $`t=y/s`$ has absolute derivative $`1/|s|`$
with respect to $`y`$. Thus the contribution is

```math
\int_I f_S(s) f_T(y/s)\,\frac{ds}{|s|}.
```

`.ordered_active_s_intervals()` intersects each sign of the projection
support with the image $`s=y/t`$ of the part of the total support
with the required sign. A zero total bound maps to infinity in
magnitude and an infinite bound to zero.

**Step 2.** `mid_eval_fn` integrates the ordinary panels. For a wide range of
magnitudes near zero, `eval_log_s_band` uses
$`s=\mathrm{sign}(s)\exp(w)`$. In increasing log magnitude
$`|ds|/|s|=dw`$. Subdivide at transformed knots.

**Step 3.** At a moving endpoint $`s_e`$ with $`t_e=y/s_e`$, let
$`d=|s-s_e|`$, $`f_S(s)\sim C_s d^{p-1}`$ and
$`f_T(t)\sim C_t |t-t_e|^{q-1}`$. Since
$`|t-t_e|\sim |y|d/s_e^2`$, the integrand is asymptotic to

```math
\frac{C_s C_t}{|s_e|}\left(\frac{|y|}{s_e^2}\right)^{q-1}d^{p_c-1},\qquad p_c=p+q-1.
```

For `p_comb_lo` or `p_comb_hi` at most zero the integral diverges.
For $`0<p_c<1`$, `eval_end` sets $`d=\Delta z^{1/p_c}`$.
Then $`d^{p_c-1}|ds|=(\Delta^{p_c}/p_c)dz`$. Multiplying
the leading constant by this factor gives `exp(log_small_const)`.

## What must not change

Only a genuine total boundary adds its power. A fixed extrapolation
of a density at the endpoint cannot replace this integrable limit.

## Decisions

None recorded

## Checks

`tests/testthat/test-ordinates.R` and `tests/testthat/test-maths-contrasts.R`.
