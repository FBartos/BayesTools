<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Change the scale of a prior

Rescales coefficient and SD declarations, including the active law of a gate.

| | |
| --- | --- |
| Function | `bt_rescale()` in [R/budget.R](../../R/budget.R) |
| Refers to | [`.moment_density()`](dot-moment_density.md), [`prior_factor()`](prior_factor.md) |
| Referred to by | none |
| Name also occurs in | none |

## Model and estimand of a change in prior spread

For multiplier $`c>0`$ transform the base variable to
$`Y=m+c(X_0-m)`$ around its location, with $`m=0`$ for positive
families. Then impose the original truncation limits. Uniform bounds
move with the variable. Points and improper kernels stay fixed.

## Derivation

1. The inverse gives $`f_Y(y)=f_0(m+(y-m)/c)/c`$ before truncation.
   This multiplies `sd` or `scale` by `multiplier` for normal, Student,
   Cauchy, Laplace, inverse gamma, inverse chi and beta prime.
2. The radii in [`.moment_density()`](dot-moment_density.md) are proportional to $`\sqrt\tau`$,
   so multiply `tau` by $`c^2`$. Gamma and exponential rates become
   $`b/c`$. A lognormal's `meanlog` increases by $`\log c`$.
   Multiply both natural and effective uniform limits by $`c`$.
3. Apply the operation componentwise to mixtures and to the total of
   an ordered term. A regularized term changes its multiplier, or
   both its shared scale and marginal declaration for [`prior_factor()`](prior_factor.md).
4. Dirichlet and mapped correlation laws are rejected even at one.
   A unit multiplier preserves other declarations. Nonunit scaling
   requires a supported family and excludes Beta.

## What must not change

Recompute retained probability at evaluation. Scaling an already
truncated draw generally changes its bounds. Preserve weights and gates.

## Decisions

None recorded

## Checks

`tests/testthat/test-laws.R`, `tests/testthat/test-structured-laws.R`
