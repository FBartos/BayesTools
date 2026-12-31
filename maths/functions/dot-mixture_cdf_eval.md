<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Weighted CDF including point masses

Computes [`bt_cdf()`](bt_cdf.md) for a mixture using the same weights as its inverse.

| | |
| --- | --- |
| Function | `.mixture_cdf_eval()` in [R/mixture.R](../../R/mixture.R) |
| Refers to | [`.mixture_cdf_sign()`](dot-mixture_cdf_sign.md), [`bt_cdf()`](bt_cdf.md) |
| Referred to by | [`.mixture_cdf_sign()`](dot-mixture_cdf_sign.md), [`bt_cdf()`](bt_cdf.md) |
| Name also occurs in | `bt_cdf()` |

## Model and estimand of a mixture probability

With component CDFs $`F_j`$ from [`bt_cdf()`](bt_cdf.md), conditioning on component
membership gives $`F(x)=\sum_j w_jF_j(x)/\sum_jw_j`$.

## Derivation

**Step 1.** Each row of `c_mat` contains the component CDFs at one value.
`dd_num` sums their products with `w` and `dd_tot` sums the weights.
All-zero and all-one rows give the corresponding support limits.

**Step 2.** Each pair represents a leading value and its rounding residual.
`.dd_two_sum()` recovers the parts missed by addition. Splitting
each factor into high and low parts in `.dd_two_prod()` gives

```math
ab-p=(a_h b_h-p)+a_h b_l+a_l b_h+a_l b_l
```

for rounded product $`p`$. Accumulate the residuals as well.

**Step 3.** For numerator $`N`$ and denominator $`D`$, refine the leading
quotient `q1` by $`(N-q_1D)/D`$ using `rem` and the leading
denominator. Return the rounded ratio within the probability bounds.

## What must not change

The denominator contains all components even at a jump. Use the same
rounded ratio for a purely discrete comparison in [`.mixture_cdf_sign()`](dot-mixture_cdf_sign.md).

## Decisions

None recorded

## Checks

`tests/testthat/test-component-law.R`, `tests/testthat/test-maths-laws.R`
