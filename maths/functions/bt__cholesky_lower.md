<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Lower covariance factor

Used by `api_cholesky_lower()` and `api_project_gaussian_batch()`.

| | |
| --- | --- |
| Function | `bt::cholesky_lower()` in [inst/include/BayesTools_cpp20.hpp](../../inst/include/BayesTools_cpp20.hpp) |
| Refers to | none |
| Referred to by | none |
| Name also occurs in | `inst/include/BayesTools_api.h`, `inst/include/BayesTools_cpp20.hpp`, `src/api.cpp` |

## Model and estimand of the covariance factor

For a covariance matrix $`V`$, find lower triangular $`L`$ with
nonnegative diagonal such that $`LL^\top=V`$, the transpose convention
of base R `chol`. Then $`Lz`$ for $`z\sim N(0,I)`$ has covariance
$`V`$, including degenerate directions when allowed.

## Derivation

**Step 1.** Equating entries for $`i\ge j`$, subtract previously formed columns
from `sym` to leave `z` equal to

```math
V_{ij}-\sum_{k<j} L_{ik}L_{jk}=L_{ij}L_{jj}.
```

**Step 2.** Take the positive square root on the diagonal, otherwise divide by
`lower(j,j)`. With `allow_singular`, pivots within `global_tol`
$`=64n\epsilon\max_i|V_{ii}|`$ of zero are set to zero.
Positive semidefiniteness then requires the remaining entries of
that residual column to vanish, checked to the same scale.

## What must not change

* Preserve the factor orientation. A zero pivot permits no residual
  covariance. The tolerance scales with the covariance units.

## Decisions

None recorded

## Checks

* Exact: `maths/checks/gaussian.wl`
* Numerical: `maths/checks/gaussian-helpers.cpp`
