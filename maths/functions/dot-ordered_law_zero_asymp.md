<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# One-sided orders of a continuous total at zero

The product integrals use these orders to classify the density at the offset.

| | |
| --- | --- |
| Function | `.ordered_law_zero_asymp()` in [R/ordered-boundaries.R](../../R/ordered-boundaries.R) |
| Uses | `.conv_end_asymp()`, [`.law_context()`](dot-law_context.md), `.law_log_density()` |
| Used by | [`.ordered_affine_beta_prob()`](dot-ordered_affine_beta_prob.md), [`.ordered_dirichlet3_product_prob()`](dot-ordered_dirichlet3_product_prob.md), [`.ordered_inv_abs_moment()`](dot-ordered_inv_abs_moment.md), [`.ordered_irwin_hall_product_prob()`](dot-ordered_irwin_hall_product_prob.md), [`.ordered_scaled_beta_prob()`](dot-ordered_scaled_beta_prob.md), [`.ordered_zero_density_onesign()`](dot-ordered_zero_density_onesign.md) |

## Model and estimand of the zero order

For a total with normalized density $`f_T`$, identify which sides of
zero the support reaches and how the density behaves as $`x\downarrow0`$
on each active side $`\epsilon=\pm1`$. For power behavior write

```math
f_T(\epsilon x)\sim C_\epsilon x^{r_\epsilon-1}.
```

The product limit needs the coefficient when $`r_\epsilon=1`$.

## Derivation

1. Check `lower` and `upper` separately. An absent side contributes
   nothing. At a regular interior point $`r=1`$ and $`C=f_T(0)`$.
   A centered moment law of order $`k`$ contains $`x^{2k}`$,
   hence $`r=2k+1`$. Its `coeff` field is a zero placeholder.
2. At a support endpoint use `.conv_end_asymp()`. For retained probability
   $`Z`$, a Beta law with shapes $`a,b`$ at its natural lower end
   has $`r=a,C=1/[Z B(a,b)]`$. For gamma shape $`a`$ and rate
   $`\lambda`$, $`C=\lambda^a/[Z\Gamma(a)]`$. More generally
   a factor $`x^{a-1}`$ times a smooth positive function gives
   order $`a`$, even if the density itself is infinite at zero.

## What must not change

A side outside the support differs from a vanishing density on an
active side. The reciprocal moment near zero requires order above one.

## Decisions

None recorded

## Checks

`tests/testthat/test-ordinates.R`.
