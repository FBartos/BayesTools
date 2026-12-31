<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Triangular factor of a one-parameter correlation

Builds the analytic factor for [`bt_covariance()`](bt_covariance.md) in design order.

| | |
| --- | --- |
| Function | `.structured_factor()` in [R/covariance.R](../../R/covariance.R) |
| Refers to | [`bt_covariance()`](bt_covariance.md) |
| Referred to by | none |
| Name also occurs in | `bt_covariance()` |

## Model and estimand of the innovation loadings

For standardized effects $`X=L\epsilon`$ with independent unit-variance
innovations, seek lower triangular $`L`$ with nonnegative diagonal and
$`LL^\top=R`$. Off-diagonals of $`R`$ are $`\rho`$ for compound symmetry
and two-axis `us`, or $`\rho^{|t_i-t_j|}`$ for autoregression.

## Derivation

**Step 1.** With increasing `time` (integer positions in discrete time),
$`X_i=\rho^{t_i-t_{i-1}}X_{i-1}+a_i\epsilon_i`$ gives unit variance
for `root` $`a_i=\sqrt{1-\rho^{2(t_i-t_{i-1})}}`$, $`a_1=1`$.
Iterating multiplies the intervening powers, so
$`L_{ij}=a_j\rho^{t_i-t_j}`$ below the diagonal and $`L_{ii}=a_i`$.

**Step 2.** For compound symmetry let $`A_k=1+k\rho`$. After eliminating $`j-1`$
columns the common subtracted covariance is
$`(j-1)\rho^2/A_{j-2}`$, since the preceding block maps the ones
vector to $`A_{j-2}`$ times itself. Subtract this from one and
from $`\rho`$, then divide the latter by the square root of the former:

```math
L_{jj}=\sqrt{\frac{(1-\rho)A_{j-1}}{A_{j-2}}},\qquad L_{ij}=\rho\sqrt{\frac{1-\rho}{A_{j-2}A_{j-1}}}\quad(i>j>1).
```

Column one starts with one followed by $`\rho`$. The simplified
expressions extend to singular endpoints by continuity.

## What must not change

Only sorted continuous times admit this recursion in physical order.
Keep negative discrete correlations and their lag parity.

## Decisions

None recorded

## Checks

* `tests/testthat/test-covariance.R`
* `tests/testthat/test-maths-allocation.R`
* `maths/checks/covariance-orbit.wl`
