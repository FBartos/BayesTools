<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Reduction of conditionally Gaussian rows

Forms the cross-products for integrating group innovations and
drawing them in the joint sampler and in [`bt_gaussian_ordinate()`](bt_gaussian_ordinate.md).

| | |
| --- | --- |
| Function | `bt::reduced::weigh()` in [src/latent_rows.h](../../src/latent_rows.h) |
| Refers to | [`bt::ReducedSampler::gaussian_update()`](bt__ReducedSampler__gaussian_update.md), [`bt::rows::Conditional::gaussian_rows()`](bt__rows__Conditional__gaussian_rows.md), [`bt_gaussian_ordinate()`](bt_gaussian_ordinate.md) |
| Referred to by | [`bt::ReducedSampler::condition()`](bt__ReducedSampler__condition.md), [`bt::reduced::RowLaw::draw()`](bt__reduced__RowLaw__draw.md), [`bt::rows::Conditional::gaussian_rows()`](bt__rows__Conditional__gaussian_rows.md), [`bt_row_draws()`](bt_row_draws.md) |
| Name also occurs in | `.symmetric_law()`, `src/gaussian-nodes.cpp`, `src/latent_rows.h`, `src/reduced-sampler.cpp`, `src/row-families.cpp`, `src/row_updates.h` |

## Model and estimand of a weighted Gaussian plan

Given `linear` $`=l`$ and `w` from an auxiliary draw, Gaussian row
or quadratic proposal, put $`W=\mathrm{diag}(w)`$, $`v=X\beta+Zu`$
and $`\eta=o+v`$. The columns of $`Z`$ here include group indicators.
The unit-scale layout uses $`\exp(l^\top\eta-\eta^\top W\eta/2)`$.
In the Student layout $`l=Wy`$ and the required factor is

```math
(2\pi s^2)^{-n/2}\exp[-(y-\eta)^\top W(y-\eta)/(2s^2)].
```

This layout also serves the Gaussian mean update with `average`
$`s`$. Here [`gaussian_update()`](bt__ReducedSampler__gaussian_update.md) multiplies both response-scale
coefficients from [`gaussian_rows()`](bt__rows__Conditional__gaussian_rows.md) by $`s^2`$, so the relative
precisions stay fixed as $`s`$ varies. The plan omits the constant
$`\prod_i\sqrt{w_i}`$ before integrating $`u=sAz`$, $`z\sim N(0,I)`$.

## Derivation

**Step 1.** Expand minus twice the log kernel in units of $`s^2`$. With
`k` $`=l-Wo`$ it is $`v^\top Wv-2k^\top v+D`$, where

```math
D=-(l+k)^\top o+1_{\mathrm{kStudent}}l^\top y.
```

This is `constant` in `out[10]`. Only the Student layout keeps
the sample count in `weighted_rows()` for the term $`-n\log s`$.

**Step 2.** Collect the coefficients of $`\beta`$ and $`u`$:

```math
G=X^\top WX,\quad c=X^\top k,\quad T=Z^\top[k,\ WX],\quad S=Z^\top WZ.
```

`t` supplies one row of the bracket. `cell` records whether to
store the block transposed. Each cross term enters one triangle.

## What must not change

Keep the offset in both the constant and the linear term. A working
response $`l_i/w_i`$ would introduce a spurious square for count data.

## Decisions

None recorded

## Checks

* `tests/testthat/test-latent-rows.R`
* `maths/checks/row-identities.wl`
