<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Normal coordinates of an active g prior

Maps the open coordinates of a structured regression prior through `btgram`.

| | |
| --- | --- |
| Function | <code>Gram::evaluate()</code> in [src/gaussian-nodes.cpp](../../src/gaussian-nodes.cpp) |
| Uses | none |
| Used by | none |

## Model and estimand of the active prior

For the selected columns $`S`$, `man/structured-laws.Rd` uses
$`G=X^\top X/n`$ from centered predictors. Before the common scale
factor, the target is $`u_S\sim N(0,G_{SS}^{-1})`$ and $`u_{S^c}=0`$.

## Derivation

1. `whiten` receives gated standard normal coordinates in `arg[0]`.
   It selects the nonzero entries and factors the corresponding
   principal submatrix of `arg[1]` as $`G_{SS}=LL^\top`$.
2. Solve $`L^\top u_S=z_S`$. The covariance is
   $`L^{-\top}L^{-1}`$. The inverse map has Jacobian $`|L|`$,
   giving the precision normalizer $`|G_{SS}|^{1/2}`$ in coefficient units.

## What must not change

* Subset the precision before solving and retain zeros elsewhere.
  The normal prior is already on the innovations.

## Decisions

None recorded

## Checks

* Exact: `maths/checks/gaussian.wl`
* Numerical: `tests/testthat/test-shared-g.R`

