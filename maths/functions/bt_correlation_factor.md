<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Correlation loadings with a shared switch

Adds correlation coordinates of [`bt_covariance()`](bt_covariance.md) to [`bt_program()`](bt_program.md).

| | |
| --- | --- |
| Function | `bt_correlation_factor()` in [R/covariance.R](../../R/covariance.R) |
| Refers to | [`bt_covariance()`](bt_covariance.md), [`bt_program()`](bt_program.md) |
| Referred to by | [`bt::evaluate_covariance_factors()`](bt__evaluate_covariance_factors.md), [`bt_covariance()`](bt_covariance.md) |
| Name also occurs in | `src/bt_covariance_factors.h` |

## Model and estimand of the correlation factor in design order

For $`G\sim\mathrm{Bernoulli}(p)`$ independent of an unrestricted
correlation $`R`$, the requested lower factor satisfies

```math
LL^\top=(1-G)I+GR.
```

Other structures use $`G=1`$. The SDs of the effects enter separately.

## Derivation

**Step 1.** Multiply a scalar correlation by `gate`. For a vine replace each
primitive $`u`$ by $`1/2+G(u-1/2)`$ so the partial becomes $`G(2u-1)`$.
A closed gate therefore gives identity and leaves the prior intact.

**Step 2.** Use `plan`'s factor when `ordered`. Otherwise for target entries
$`C_{ij}`$ subtract the products in the earlier shared columns `both`:

```math
v=C_{ij}-\sum_{k<j}L_{ik}L_{jk},\qquad L_{jj}=\sqrt v\ (i=j),\quad L_{ij}=v/L_{jj}\ (i>j).
```

This solves the row inner products after a permutation or for unsorted times.

## What must not change

Permuting a triangular factor need not yield a triangular factor.
A zero SD must leave the other correlations unchanged.

## Decisions

None recorded

## Checks

* `tests/testthat/test-covariance.R`
* `tests/testthat/test-maths-allocation.R`
