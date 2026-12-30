<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Signed sums of products at support boundaries

Evaluates the residual used to position a threshold in [`.convolve_pair()`](dot-convolve_pair.md).

| | |
| --- | --- |
| Function | `bt_exact_sum_prods()` in [R/linear-exact.R](../../R/linear-exact.R) |
| Refers to | [`.convolve_pair()`](dot-convolve_pair.md) |
| Referred to by | none |
| Name also occurs in | none |

## Model and estimand of the signed inner product

For supplied coordinates `xs` and weights `ws`, target
$`r=\sum_i w_i x_i`$. At a support corner include the threshold
with weight minus one so the sign determines which side contains it.

## Derivation

**Step 1.** Split each factor with `split_c` $`=2^{27}+1`$. For example,
rounding after each operation gives $`c=\mathrm{fl}((2^{27}+1)w)`$,
$`w_h=c-(c-w)`$ and $`w_l=w-w_h`$.

**Step 2.** For rounded product `p` the residual `ep` follows by expansion.

```math
wx-p=(w_h x_h-p)+w_h x_l+w_l x_h+w_l x_l
```

**Step 3.** `.exact_sum_prods()` inserts both terms into `e` with `grow`,
retaining TwoSum residuals at every addition. Compress from both
directions and return the leading double.

## What must not change

Keep product residuals through cancellation. The expansion assumes representable intermediates.

## Decisions

None recorded

## Checks

* `tests/testthat/test-phase-ab-contracts.R`
* `tests/testthat/test-ordinates.R`
