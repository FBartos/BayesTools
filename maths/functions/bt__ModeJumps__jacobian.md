<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Jacobian of a jump coordinate

Convert a prior density on graph values to one on the proposal coordinates.

| | |
| --- | --- |
| Function | `bt::ModeJumps::jacobian()` in [src/mode-jumps.cpp](../../src/mode-jumps.cpp) |
| Refers to | none |
| Referred to by | [`bt::ModeJumps::evaluate()`](bt__ModeJumps__evaluate.md), [`bt::ModeJumps::to_unbounded()`](bt__ModeJumps__to_unbounded.md) |
| Name also occurs in | `.ordinate_integrate()`, `.variance_law()`, `src/effect-moves.cpp`, `src/group_quadrature.h`, `src/mode-jumps.cpp`, `src/samplers.cpp` |

## Model and estimand of jacobian of a jump coordinate

For a continuous coordinate $`x=x(u)`$, add $`\log|\det(\partial x/\partial u)|`$ to its log density. Use the first $`k-1`$ entries of a
simplex as its free values.

## Derivation

1. Differentiating the real and one-sided maps gives absolute derivatives one
   and the distance from the finite bound.
2. On an interval the logistic derivative is $`(x-a)(b-x)/(b-a)`$.
3. On the simplex the derivative for the free entries $`v`$ is
   $`\mathrm{diag}(v)-vv^\top`$. Its determinant is $`(1-\sum_i v_i)\prod_i v_i=\prod_{i=1}^k x_i`$.

## What must not change

Include the reference mass. The same change of variables applies to the prior
component of the proposal.

## Decisions

None recorded

## Checks

`tests/testthat/test-generic-samplers.R` and
`tests/testthat/test-clustered-jumps.R` and `maths/checks/jump-identities.py`
