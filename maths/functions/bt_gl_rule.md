<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Gauss-Legendre integration on the unit interval

`.ordered_gl_rule()` caches these rules for ordered contrast integrals.

| | |
| --- | --- |
| Function | `bt_gl_rule()` in [R/ordered-rules.R](../../R/ordered-rules.R) |
| Uses | `.ordered_gl_rule()`, `.ordinate_error()` |
| Used by | [`.log_smoothed_density()`](dot-log_smoothed_density.md), `.multiplier_average()`, [`bt_shape_ordinate()`](bt_shape_ordinate.md) |

## Model and estimand of the uniform integral

For $`U\sim\mathrm{Uniform}(0,1)`$, approximate
$`E[g(U)]=\int_0^1 g(u)\,du`$ by $`\sum_i w_i g(x_i)`$.

## Derivation

**Step 1.** On $`[-1,1]`$ under density $`1/2`$, the orthonormal Legendre
polynomials are $`\sqrt{2j+1}P_j`$. Their three-term recurrence
gives multiplication by the argument a symmetric matrix with zero
diagonal and off-diagonal $`j/\sqrt{4j^2-1}`$, as in `.conv_gl_rule()`.

**Step 2.** The first diagonal entry of its $`k`$th power integrates the
monomial of degree $`k`$. Truncating to order $`n`$ preserves it
through $`2n-1`$ since reaching degree $`n`$ and returning to zero
takes at least $`2n`$ steps. Diagonalizing and mapping to the unit
interval gives, for eigenvalues and unit eigenvectors,

```math
x_i=(1+\lambda_i)/2,\qquad w_i=Q_{1i}^2.
```

## What must not change

The weights already sum to one. A panel of length $`h`$ needs
weights $`h w_i`$.

## Decisions

None recorded

## Checks

`tests/testthat/test-phase-ab-contracts.R`.
