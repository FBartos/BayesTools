<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Expressing a lower product across R contrast bases

[`bt_basis()`](bt_basis.md) and [`bt_original_design()`](bt_original_design.md) use these weights to carry
centering shifts between terms with different columns.

| | |
| --- | --- |
| Function | `.r_shift()` in [R/design-R.R](../../R/design-R.R) |
| Refers to | [`bt_basis()`](bt_basis.md), [`bt_original_design()`](bt_original_design.md) |
| Referred to by | [`bt_basis()`](bt_basis.md), [`bt_original_design()`](bt_original_design.md) |
| Name also occurs in | `.complete_designs()`, `bt_basis()` |

## Model and estimand of a factor expansion

After matching numeric positions, write $`t(\ell)`$ for the target
factor product and $`A_j(\ell)`$ for a candidate product at joint level
$`\ell`$. Seek weights $`w`$ satisfying $`Aw=t`$ on every declared
cell, including cells absent from training.

## Derivation

**Step 1.** Use uniform mass on each factor grid. For product columns $`f,g`$
(one on absent axes) the inner product separates:

```math
\langle f,g\rangle=\prod_v\left[\frac1{k_v}\sum_{\ell=1}^{k_v} f_v(\ell)g_v(\ell)\right].
```

Multiply the axis cross-products to form `metric` for $`[A,t]`$.

**Step 2.** Write its blocks as `gram` $`G`$, `rhs` $`r`$ and
$`q=\langle t,t\rangle`$. An exact match has
$`G_{jj}=r_j=q`$. Accept a single column if
$`|r_j-q|+|G_{jj}-q|\le 10^{-12}q`$. Otherwise minimizing
$`q-2r^\top w+w^\top G w`$ gives $`Gw=r`$. The remaining squared
error is $`q-r^\top w`$. Accept a solve only within $`10^{-10}q`$
of zero. Every cell has positive weight, so exact zero means equality
throughout the grid.

**Step 3.** Prefer a single matching column, then the target axes alone, then
their margins, then all eligible columns. This permits an exact local
representation even when unrelated terms duplicate columns. Among dependent
columns keep those of the products with the most factors, so that a level
indicator is a sum over the levels of its own term.

## What must not change

Training-row agreement alone cannot establish this identity. Only an
unrepresented constant may fall back to a derived intercept.

## Decisions

None recorded

## Checks

`tests/testthat/test-design-R.R` and `tests/testthat/test-maths-factor-maps.R`.
