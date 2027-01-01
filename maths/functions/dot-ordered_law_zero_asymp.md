<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# One-sided orders of a continuous total at zero

The product integrals use these orders to classify the density at the offset.

| | |
| --- | --- |
| Function | `.ordered_law_zero_asymp()` in [R/ordered-boundaries.R](../../R/ordered-boundaries.R) |
| Refers to | none |
| Referred to by | none |
| Name also occurs in | `.ordered_affine_beta_prob()`, `.ordered_dirichlet3_product_prob()`, `.ordered_inv_abs_moment()`, `.ordered_irwin_hall_product_prob()`, `.ordered_scaled_beta_prob()`, `.ordered_zero_density_onesign()` |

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
   $`\lambda`$, $`C=\lambda^a/[Z\Gamma(a)]`$. A beta-prime law
   with shapes $`a,b`$ and scale $`s`$ has the same order $`a`$
   and $`C=1/[Zs^a B(a,b)]`$ since $`(1+x/s)^{-a-b}\to1`$.
   For beta-prime $`a\ne1`$ the helper returns infinite order at zero,
   which can give a wrong product limit or reciprocal moment.

## What must not change

A side outside the support differs from a vanishing density on an
active side. The reciprocal moment near zero requires order above one.

## Decisions

None recorded

## Checks

`tests/testthat/test-ordinates.R`.
