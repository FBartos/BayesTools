<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Reciprocal moment on one side of zero

Used in product densities when the total has a finite reciprocal moment.

| | |
| --- | --- |
| Function | `.ordered_inv_abs_moment()` in [R/ordered-boundaries.R](../../R/ordered-boundaries.R) |
| Uses | [`.law_context()`](dot-law_context.md), `.law_log_density()`, `.ordered_gl_rule()`, [`.ordered_law_zero_asymp()`](dot-ordered_law_zero_asymp.md), [`bt_law_probability()`](bt_law_probability.md), [`bt_quantile()`](bt_quantile.md) |
| Used by | [`.ordered_affine_beta_prob()`](dot-ordered_affine_beta_prob.md), [`.ordered_dirichlet3_product_prob()`](dot-ordered_dirichlet3_product_prob.md), [`.ordered_irwin_hall_product_prob()`](dot-ordered_irwin_hall_product_prob.md), [`.ordered_scaled_beta_prob()`](dot-ordered_scaled_beta_prob.md), [`.ordered_zero_density_onesign()`](dot-ordered_zero_density_onesign.md) |

## Model and estimand of a signed reciprocal integral

For the declared continuous total $`T`$ and `sign_dir`
$`\epsilon=\pm1`$, compute

```math
M_\epsilon=E[1_{\epsilon T>0}/|T|]=\int_{\mathrm{lo}}^{\mathrm{hi}} f_T(\epsilon x)\,\frac{dx}{x}.
```

The limits are the positive part of the reflected or original support.

## Derivation

**Step 1.** For a gamma density of shape $`r>1`$ and rate $`\lambda`$,
division by $`x`$ lowers its shape by one. For a Beta density
it lowers the first shape $`a>1`$. With $`Z`$ denoting the mass
of the integration interval under each indicated untruncated law,
`num` and `den` give the ratios in

```math
M_+^{\mathrm{gamma}}=\frac{\lambda}{r-1}\frac{Z_{r-1}}{Z_r},\qquad M_+^{\mathrm{beta}}=\frac{a+b-1}{a-1}\frac{Z_{a-1,b}}{Z_{a,b}}.
```

**Step 2.** For inverse gamma shape $`a`$ and scale $`b`$, the reciprocal
has gamma density with rate $`b`$ by the Jacobian $`1/u^2`$
of $`x=1/u`$. Multiplication by $`u`$ raises its shape by one.
On the reciprocal interval the result is $`(a/b) Z_{a+1}/Z_a`$.

**Step 3.** Otherwise split at `q_raw`. Near zero with order $`1<r<2`$,
$`u=x^{r-1}`$ gives $`dx/x=du/[(r-1)u]`$. In an infinite
tail substitute $`x=\mathrm{cap}/t`$ and reverse the limits,
giving $`dt/t`$. Compare 32 and 64 nodes per panel, using 96
if they disagree beyond $`10^{-6}\max(1,|M_{64}|)`$.

## What must not change

Retain the probability of the side. Only the original prior truncation
enters the denominator.

## Decisions

None recorded

## Checks

`tests/testthat/test-ordinates.R` and `tests/testthat/test-maths-t9.R`.
