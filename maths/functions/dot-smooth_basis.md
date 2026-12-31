<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Penalized and unpenalized spline coordinates

`.smooth_bind()` stores one constrained spline basis per call for
`.smooth_part()` to evaluate at training or prediction rows.

| | |
| --- | --- |
| Function | `.smooth_basis()` in [R/design-smooths.R](../../R/design-smooths.R) |
| Refers to | none |
| Referred to by | [`.transform_bind()`](dot-transform_bind.md), [`bt_design()`](bt_design.md) |
| Name also occurs in | `.smooth_bind()` |

## Model and estimand of a penalized smooth

For a single penalty $`S`$ and constrained spline basis $`B`$,
write the fitted function as an unpenalized part plus a deviation.
The target is a representation of $`B\theta`$ whose penalty
$`\theta^\top S\theta`$ equals $`u^\top u`$ on the deviation
coefficients. In declared mode the deviation is also orthogonal to the
constant and the unpenalized columns under the training frequencies.
In R mode keep the mixed-model columns of mgcv. With a ridge prior of
SD $`\tau`$ the $`r`$ penalized coefficients have density

```math
p(u\mid\tau)=(2\pi\tau^2)^{-r/2}\exp[-u^\top u/(2\tau^2)].
```

## Derivation

**Step 1.** `smoothCon()` absorbs the constraints and diagonalizes the penalty.
In the coordinates supplied by `smooth2random()`, `.smooth_columns()`
applies `rotation` and column `scale` to `PredictMat()`. Call their
combined map $`T`$. Scaling positive penalty directions by their
inverse square roots gives

```math
T^\top S T=\mathrm{diag}(1[\mathrm{penalized}]),\qquad BT\gamma=L\alpha+Zu.
```

`penalized` selects $`Z`$. The other columns $`L`$ span the null
space in function values. An absent rotation or scale acts as identity.

**Step 2.** In declared mode put $`A=[\mathbf1,L]`$ and
$`W=\mathrm{diag}(w_i)`$ with unit weights by default. `root` applies
$`W^{1/2}`$ to both matrices. QR least squares computes `projection`
$`P`$ from

```math
P=\arg\min_H\|W^{1/2}(Z-AH)\|_F^2,\qquad A^\top W(Z-AP)=0.
```

**Step 3.** Return $`Z_*=Z-AP`$. When the full unpenalized block is present,
$`Aa+Zu=A(a+Pu)+Z_*u`$, so the penalty and span are preserved.
For new rows use $`Z_{\rm new}-A_{\rm new}P`$. R mode uses $`P=0`$.

## What must not change

Keep the penalty scale on the deviation. A separate prior on the
unpenalized coefficients need not be invariant to the shift $`Pu`$.
Do not recompute the projection from prediction rows.

## Decisions

None recorded

## Checks

`tests/testthat/test-design-smooths.R` and `tests/testthat/test-maths-factor-maps.R`.
