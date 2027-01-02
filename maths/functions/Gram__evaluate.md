<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Normal coordinates of an active g prior

Maps the open coordinates of a structured regression prior through `btgram`.

| | |
| --- | --- |
| Function | `Gram::evaluate()` in [src/gaussian-nodes.cpp](../../src/gaussian-nodes.cpp) |
| Refers to | none |
| Referred to by | none |
| Name also occurs in | `.smooth_bind()`, `.transform_bind()`, `.transform_values()`, `bt_averaged_loglik()`, `bt_covariance_at()`, `bt_gaussian_inclusion()`, `bt_gaussian_ordinate()`, `bt_group_loglik()`, `bt_hypothesis()`, `bt_linear_probability()`, `src/budget_sweep.h`, `src/effect-moves.cpp`, `src/gaussian-average.cpp`, `src/gaussian-nodes.cpp`, `src/jags-target.cpp`, `src/latent_shape.h`, `src/log_gamma_mixture.h`, `src/mode-jumps.cpp`, `src/reduced-sampler.cpp`, `src/row-families.cpp`, `src/row_nodes.h`, `src/samplers.cpp` |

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
