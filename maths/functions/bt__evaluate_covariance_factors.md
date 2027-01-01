<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Random coefficient covariance factors for one draw

Evaluates the native plan of `bt_covariance_at()`.

| | |
| --- | --- |
| Function | `bt::evaluate_covariance_factors()` in [src/bt_covariance_factors.h](../../src/bt_covariance_factors.h) |
| Refers to | [`bt_correlation_factor()`](bt_correlation_factor.md), [`bt_covariance()`](bt_covariance.md) |
| Referred to by | [`bt_component_scales()`](bt_component_scales.md), [`bt_covariance()`](bt_covariance.md) |
| Name also occurs in | `src/api.cpp`, `src/bt_covariance_factors.h` |

## Model and estimand of the covariance factors

Given the primitives of [`bt_covariance()`](bt_covariance.md), the random coefficients
have covariance $`DRD`$ per unit of common variance. Return the
diagonal `mult` of $`D`$, and for each stored pair the correlation
$`R_{ij}`$ and covariance weight $`D_{ii}R_{ij}D_{jj}`$.

## Derivation

1. Use the allocation and correlation laws derived in [`bt_covariance()`](bt_covariance.md).
   `share_cols` split the remaining stick into `prop`. Map distinct
   SDs to columns by `sd_index`, taking the square root of each
   proportion times `variance_multiplier`. Common multipliers are one.
   Separate `axis_cols` instead use SDs divided by their RMS over
   distinct axes, with denominator one when all vanish.
2. In vine order start `rem` at one for each row. For the columns before
   its unit (`vine_first`) store `rem` times the partial
   $`c=2\,\mathrm{raw}-1`$, multiply `rem` by $`\sqrt{1-c^2}`$
   and finish with `rem` on the diagonal. Rotate the stored entries by the
   partials of the earlier columns of the unit, as in [`bt_covariance()`](bt_covariance.md).
   The correlations within a unit are zero. For the permutation $`U`$
   taking vine rows to design order, a covariance factor is $`DUL`$.
   Row dot products scattered by `vine_order` give $`R=ULL^\top U^\top`$.
3. Without a vine, fill the off-diagonals directly with zero for
   independence, $`\rho`$ for compound symmetry or $`\rho^h`$
   for autoregression. Use column distance for AR and absolute
   `car_index` distance for CAR. [`bt_correlation_factor()`](bt_correlation_factor.md) supplies
   the corresponding triangular factors separately.
4. Write `sd_out` in design order and `cor_out` and `weights_out`
   in pair order. These are deterministic values. No density changes
   variables here.

## What must not change

Leave the common variance outside. A shared SD enters the RMS once.
The kernel already accounts for both orders of an off-diagonal pair.

## Decisions

`2026-10-30-centered-factors-are-exchangeable-units`

## Checks

* `tests/testthat/test-covariance.R`
* `tests/testthat/test-maths-allocation.R`
* `tests/testthat/test-maths-normal-scales.R`
