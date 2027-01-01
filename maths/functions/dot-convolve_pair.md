<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Convolution of two weighted prior coordinates

Integrates the two continuous terms left by [`bt_linear_probability()`](bt_linear_probability.md) and [`bt_linear_partition()`](bt_linear_partition.md).

| | |
| --- | --- |
| Function | `.convolve_pair()` in [R/linear-convolution.R](../../R/linear-convolution.R) |
| Refers to | [`bt_law_end_asymp()`](bt_law_end_asymp.md), [`bt_linear_partition()`](bt_linear_partition.md), [`bt_linear_probability()`](bt_linear_probability.md) |
| Referred to by | [`.ordered_eval_component()`](dot-ordered_eval_component.md), [`bt_exact_sum_prods()`](bt_exact_sum_prods.md), [`bt_law_end_asymp()`](bt_law_end_asymp.md), [`bt_linear_probability()`](bt_linear_probability.md) |
| Name also occurs in | `.ordered_eval_component()`, `bt_linear_partition()`, `bt_linear_probability()` |

## Model and estimand of the two-term prior

Within one prior branch take independent continuous $`Y,Z`$
with normalized densities $`f,g`$ (`selected`, `mixture`). For
$`T=c+aY+bZ`$, with weights `w_l`, `w_s` and fixed sum
$`c=\sum_j w_j x_j`$, find its density and strict tails at `at`.
The atom probability is zero.

## Derivation

**Step 1.** Condition on $`Z=z`$. The inverse and its slope are
$`y(z)=(t-c-bz)/a`$ (`y_sel`) and $`\partial y/\partial t=1/a`$.
Write $`F_a=F_Y`$ if $`a>0`$, and $`F_a=1-F_Y`$ otherwise.
Then `eval_points` integrates

```math
(f_T(t),P(T<t),P(T>t))=\int g(z)\left[\frac{f(y(z))}{|a|},F_a(y(z)),1-F_a(y(z))\right]dz.
```

**Step 2.** Intersect the support of $`Z`$ with the inverse images of the ends
of $`Y`$ to get `z_a`, `z_b`. Outside this intersection the entire
lower strip contributes to `base_bel` if $`b>0`$ and to `base_abv`
otherwise. Reverse for the upper strip. `corner_res` sums
$`ay+bz+c-t`$ before rounding to retain signed distances.

**Step 3.** At outer contact, let the two inward densities be asymptotic to
$`C_1 d^{r-1}`$ and $`C_2 d^{s-1}`$ for $`Z,Y`$ respectively
as in [`bt_law_end_asymp()`](bt_law_end_asymp.md). At distance $`h`$ into the sum, split
it into $`hu,h(1-u)`$. The substitution contributes $`h\,du`$.

```math
f_T(t)\sim\frac{C_1 C_2 h^{r+s-1}}{|b|^r |a|^s}\int_0^1 u^{r-1}(1-u)^{s-1}\,du.
```

`touch_density` uses the beta integral when the power is zero, zero
for positive power and infinity for negative power. At a shared end
of a nonempty overlap the integrand behaves as $`d^{r+s-2}`$,
so `dens_inf` includes equality at $`r+s=1`$.

**Step 4.** Split at quantiles of both laws. `.conv_gl_rule()` maps Legendre
eigenvalues to the unit interval with squared first eigenvector
entries as weights. For panel width $`D`$, use distance
$`Du^q`$ and derivative $`Dqu^{q-1}`$. `.conv_end_order()`
supplies beta and gamma powers for `q_l`, `q_r`. A narrow overlap
uses two half-width panels. Infinite tails use $`Lu/(1-u)`$
and derivative $`L/(1-u)^2`$, with `tail_sc` $`L`$.

**Step 5.** Compare successive rules and integrated `mix_mass` against `active_mass`.
Fall back to adaptive integration if needed. Divide the two tails by
their checked sum `tot_f`.

## What must not change

Keep both scale factors at contact. A density pole can coexist with finite probabilities.

## Decisions

None recorded

## Checks

* `maths/checks/contrast-identities.wl`
* `tests/testthat/test-maths-hypotheses.R`
* `tests/testthat/test-ordinates.R`
