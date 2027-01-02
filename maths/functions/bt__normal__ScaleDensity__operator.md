<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Integrated likelihood of a scale

Evaluates the normal integral used by [`Sweep::scale()`](bt__normal__Sweep__scale.md).

| | |
| --- | --- |
| Function | `bt::normal::ScaleDensity::operator()` in [src/normal_sweep.h](../../src/normal_sweep.h) |
| Refers to | [`bt::normal::Sweep::scale()`](bt__normal__Sweep__scale.md) |
| Referred to by | [`bt::normal::Sweep::scale()`](bt__normal__Sweep__scale.md) |
| Name also occurs in | `.transform_double()`, `bt_affine()`, `inst/include/BayesTools_cpp20.hpp`, `src/bt_sampler_runtime.h`, `src/budget_sweep.h`, `src/jags-console.cpp`, `src/latent_rows.h`, `src/nested_intercepts.h`, `src/normal_sweep.h`, `src/row_updates.h` |

## Model and estimand of the scale likelihood

For $`y\sim N_q(0,I)`$ and $`s=\exp(t)`$ with `log_scale` $`t`$,
the likelihood relative to $`s=0`$ is

```math
M(s)=E_y\exp(s w^\top y-s^2 y^\top K y/2).
```

## Derivation

**Step 1.** Complete the square at $`sB^{-1}w`$, $`B=I+s^2K`$. The normal
integral contributes $`(2\pi)^{q/2}|B|^{-1/2}`$, cancelling the
prior's power of $`2\pi`$. Hence

```math
\log M(s)=(s^2 w^\top B^{-1}w-\log|B|)/2.
```

**Step 2.** The constructor applies orthogonal reflections $`Q=I-\tau vv^\top`$
to both `K` and `w`. This preserves the integral and reduces `K`
to `diagonal_` and `off_`.

**Step 3.** In the tridiagonal system let $`b_i=B_{i,i-1}`$ (`off`).
Elimination gives `ratio` $`b_i/d_{i-1}`$, `pivot`
$`d_i=B_{ii}-b_i^2/d_{i-1}`$ and `x`
$`x_i=w_i-b_i x_{i-1}/d_{i-1}`$, starting with zero ratio.
Sum $`(s^2x_i^2/d_i-\log d_i)/2`$ over pivots.

## What must not change

Transform the score with the matrix. Retain every determinant term.

## Decisions

None recorded

## Checks

* `tests/testthat/test-normal-sweep.R`
