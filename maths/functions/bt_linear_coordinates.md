<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Scalar prior coordinates of a contrast

Resolves the laws needed by [`bt_linear_probability()`](bt_linear_probability.md) and [`bt_linear_partition()`](bt_linear_partition.md).

| | |
| --- | --- |
| Function | `bt_linear_coordinates()` in [R/linear-coordinates.R](../../R/linear-coordinates.R) |
| Refers to | [`bt_linear_partition()`](bt_linear_partition.md), [`bt_linear_probability()`](bt_linear_probability.md), [`bt_ordered_contrast()`](bt_ordered_contrast.md) |
| Referred to by | [`bt_linear_probability()`](bt_linear_probability.md) |
| Name also occurs in | `.linear_projection_plan()`, `.ordered_linear_partition()`, `bt_linear_partition()`, `bt_linear_probability()` |

## Model and estimand of the reduced contrast

Represent $`T=\sum_j w_j X_j`$ under the declared joint prior,
preserving the law on each side of each gate and all shared scales.

## Derivation

1. `.fold_aliases()` adds weights of identical coordinates. Remove zero
   sums. For ordered increments $`X_j=D\prod_k P_{k,j_k}`$ with
   simplex shares, [`bt_ordered_contrast()`](bt_ordered_contrast.md) contracts fixed shares and
   removes axes with equal weights since $`\sum_i P_{ki}=1`$. Use
   the resulting coefficient of the total $`D`$ if no random share remains.
2. Work before the effect multiplier `multiply_by`. Write $`m`$
   for `law$multiplier` (default one). A ridge coefficient is
   $`m S Z`$ with standard normal $`Z`$. Fixed $`S`$ gives SD
   $`m S`$. For untruncated inverse-chi $`S=s\sqrt{\nu/V}`$ with
   independent $`V\sim\chi^2_\nu`$, the quotient $`Z/\sqrt{V/\nu}`$ is
   Student with $`\nu`$ degrees of freedom. Store scale $`ms`$
   and the common owner in `scale_ids` or `null_scale_ids`.
3. For the g prior, `.shared_gram()` uses $`G=X_c^\top X_c/n`$
   for centered design columns and $`n`$ rows. Use one coordinate
   of this block only if no other term in it is gated. Its marginal
   under covariance $`m^2 g G^{-1}`$ has SD $`c\sqrt{g}`$ for
   fixed $`g`$, where $`c=m\sqrt{(G^{-1})_{jj}}`$.
   For untruncated inverse gamma with shape $`a`$ and scale
   $`b`$, $`2b/g\sim\chi^2_{2a}`$ gives Student scale
   $`c\sqrt{b/a}`$ and $`2a`$ degrees of freedom.

## What must not change

Preserve the gate of an ordered total even at zero weight. Refuse correlated terms that need a joint calculation.

## Decisions

None recorded

## Checks

* `tests/testthat/test-ordinates.R`
* `tests/testthat/test-shared-g.R`
* `tests/testthat/test-structured-laws.R`
