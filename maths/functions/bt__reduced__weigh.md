<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Reduction of conditionally Gaussian rows

Forms the cross-products for integrating group innovations and
drawing them in the joint sampler and in [`bt_gaussian_ordinate()`](bt_gaussian_ordinate.md).

| | |
| --- | --- |
| Function | `bt::reduced::weigh()` in [src/latent_rows.h](../../src/latent_rows.h) |
| Refers to | [`bt::reduced::RowLaw::draw()`](bt__reduced__RowLaw__draw.md), [`bt_gaussian_ordinate()`](bt_gaussian_ordinate.md) |
| Referred to by | [`bt::reduced::RowLaw::draw()`](bt__reduced__RowLaw__draw.md) |
| Name also occurs in | `.symmetric_law()`, `src/gaussian-nodes.cpp`, `src/latent_rows.h`, `src/reduced-sampler.cpp` |

## Model and estimand of a weighted Gaussian plan

Given `linear` $`=l`$ and `w` from [`bt::reduced::RowLaw::draw()`](bt__reduced__RowLaw__draw.md)
or a quadratic proposal, put $`W=\mathrm{diag}(w)`$, $`v=X\beta+Zu`$
and $`\eta=o+v`$. The columns of $`Z`$ here include group indicators.
For unit scale the kernel is $`\exp(l^\top\eta-\eta^\top W\eta/2)`$.
For Student rows $`l=Wy`$ and the required factor is

```math
(2\pi s^2)^{-n/2}\exp[-(y-\eta)^\top W(y-\eta)/(2s^2)].
```

This keeps all terms depending on coefficients, loadings and scale given
the auxiliaries. The normal precision factor $`\prod_i\sqrt{w_i}`$
is constant in that update. The plan represents the quadratic before
averaging over $`u=sAz`$ with $`z\sim N(0,I)`$.

## Derivation

**Step 1.** Expand minus twice the log kernel in units of $`s^2`$. With
`k` $`=l-Wo`$ it is $`v^\top Wv-2k^\top v+D`$, where

```math
D=-(l+k)^\top o+1_{\mathrm{Student}}l^\top y.
```

This is `constant` in `out[10]`. `weighted_rows` sets the sample
count for the normalizing term to zero except for Student rows.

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
