<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Coefficient density at fixed physical effects

Supplies the coefficient term of the residual SD update.

| | |
| --- | --- |
| Function | `bt::normal::Rescaled::operator()` in [src/normal_sweep.h](../../src/normal_sweep.h) |
| Refers to | [`bt::normal::Scale::log_density()`](bt__normal__Scale__log_density.md), [`bt_gaussian_sampler()`](bt_gaussian_sampler.md), [`prior()`](prior.md) |
| Referred to by | none |
| Name also occurs in | `.transform_double()`, `bt_affine()`, `inst/include/BayesTools_cpp20.hpp`, `src/bt_sampler_runtime.h`, `src/budget_sweep.h`, `src/jags-console.cpp`, `src/latent_rows.h`, `src/nested_intercepts.h`, `src/normal_sweep.h`, `src/row_updates.h` |

## Model and estimand of the rescaling move

In [`bt_gaussian_sampler()`](bt_gaussian_sampler.md) hold physical coefficients $`\beta`$,
gates and explicit prior scales fixed. Change the residual SD from
$`\sigma`$ to $`\sigma'`$ with `at` $`t=\log(\sigma/\sigma')`$.
For the `count_` $`d`$ open columns with priors in residual SD units,
preserve their conditional prior density in physical units

```math
p(\beta\mid\sigma')=(\sigma')^{-d}p_e(\beta/\sigma').
```

## Derivation

1. With `ratio` $`r=e^t`$, the proposed standardized vector is
   $`re`$ for $`e=\beta/\sigma`$. The Jacobian relative to the
   starting point contributes $`d\,t`$ to the log density.
2. On the normal block set $`J=D^{-1}H D^{-1}`$ using only explicit
   scales in `D`. Expanding $`-(re-m)^\top J(re-m)/2`$ leaves
   $`r\,m^\top Je-r^2 e^\top Je/2`$ up to constants in `at`.
   These products use `linear_` and `square_`. Nonzero means occur
   only on independent axes.
3. For each `heavy_` entry integrate its latent variance as in
   [`Scale::log_density()`](bt__normal__Scale__log_density.md). For $`z=(re_i-m_i)/D_i`$ add
   $`-(\nu+1)\log(1+z^2/\nu)/2`$ or $`-\sqrt{2}|z|`$.
   The normalizers of [`prior()`](prior.md) and $`1/D_i`$ are constant here.

## What must not change

Count each open standardized column, including heavy tails. Closed
columns and `raw` priors contribute no such factor. The caller adds
the likelihood, SD prior and any separate budget terms.

## Decisions

None recorded

## Checks

* `tests/testthat/test-gaussian-sampler.R`
* `maths/checks/normal-sweep.wl`
