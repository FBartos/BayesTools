<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Scale and correlation updates in two coordinate systems

`loading_steps` uses both representations of the same group effects.

| | |
| --- | --- |
| Function | `bt::rows::Effects::log_prior()` in [src/row_updates.h](../../src/row_updates.h) |
| Refers to | [`.rows_code()`](dot-rows_code.md), [`bt::rows::Conditional::sum()`](bt__rows__Conditional__sum.md) |
| Referred to by | none |
| Name also occurs in | `.bridge_declared_states()`, `.bridge_discrete_diagnostics()`, `.bridge_discrete_partition()`, `.bridge_product_estimate()`, `.bridge_state_binding()`, `.bridge_validate_discrete()`, `src/reduced-sampler.cpp`, `src/row_updates.h` |

## Model and estimand of the conditional loading density

Under [`.rows_code()`](dot-rows_code.md) let $`u_g=A z_g`$, $`z_g\sim N_q(0,I)`$
independently for $`G`$ groups. Given coefficients and other
parameters preserve $`p(a)\prod_g\varphi(z_g)e^{\ell(u)}`$ for
loading parameters $`a`$ with factor $`A=A(a)`$.

## Derivation

**Step 1.** In innovation coordinates hold $`z`$ fixed. Slice the prior
times the likelihood from [`Conditional::sum()`](bt__rows__Conditional__sum.md) at the new effects.
The innovation prior is constant and no determinant enters.

**Step 2.** In centered coordinates hold $`u`$ fixed. `keep` takes the old
factor $`B`$ and solves $`A z'_g=B z_g`$ in triangular order.
At a structurally zero row retain its innovation. For free pivots
$`J`$ the inverse Jacobian per group is
$`\prod_{j\in J}|A_{jj}|^{-1}`$. The likelihood cancels.
`log_prior` returns the following up to $`-Gq\log(2\pi)/2`$.

```math
-\tfrac12\sum_g\|z'_g\|^2-G\sum_{j\in J}\log|A_{jj}|.
```

**Step 3.** Add the parameter log prior in either slice coordinate. For a
positive primitive $`r`$ and `own_log` $`y=p\log r`$,
$`\log|dr/dy|=y/p-\log|p|`$. `random_steps` drops the constant.
A budget variance $`f=e^{2y}`$ instead has Jacobian $`2f`$
already in `Radial`. Each conditional slice preserves the same
posterior after transforming back.

## What must not change

The centered derivation requires unchanged effects and a fixed set
of free pivots. With a zero diagonal and a nonzero row, as for two
effects with one innovation, $`A z'_g=B z_g`$ has no solution in
general. `keeps` gives such proposals density zero, so the centered
slice conditions on the set $`J`$. From such a state the centered
sweep is skipped for all terms of the predictor. The update in
innovation coordinates moves between the sets.

## Decisions

None recorded

## Checks

* `tests/testthat/test-rows.R`
* `tests/testthat/test-maths-row-gates.R`
* `tests/testthat/test-r2-sampler.R`
