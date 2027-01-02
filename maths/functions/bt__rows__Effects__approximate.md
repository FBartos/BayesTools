<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Density correction for the gate proposal

Tasks zero, one and two find modes, draw innovations and score them.

| | |
| --- | --- |
| Function | `bt::rows::Effects::approximate()` in [src/row_updates.h](../../src/row_updates.h) |
| Refers to | [`bt::rows::Effects::propose()`](bt__rows__Effects__propose.md), [`bt::rows::Effects::update()`](bt__rows__Effects__update.md) |
| Referred to by | [`bt::rows::Effects::propose()`](bt__rows__Effects__propose.md) |
| Name also occurs in | `src/gaussian_joint.h`, `src/joint_gates.h`, `src/latent_rows.h`, `src/log_gamma_mixture.h`, `src/polya_gamma.h`, `src/reduced-sampler.cpp`, `src/row_updates.h` |

## Model and estimand of the innovation proposal ratio

For a term in [`Effects::propose()`](bt__rows__Effects__propose.md) return $`\log[\varphi(z)/q(z)]`$
with standard normal prior and the actual proposal density, including
any independent replacement of the common level.

## Derivation

**Step 1.** Per group start `at` at zero. With `V` as in [`Effects::update()`](bt__rows__Effects__update.md)
and row slopes and negative curvatures $`g,h`$, use score
$`V^\top g-z`$ and precision $`H=I+V^\top\mathrm{diag}(\max(h,0))V`$.
Halve the Newton step until the working log posterior does not
decrease. Stack the final centers $`m`$ and factors $`LL^\top=H`$.

**Step 2.** Draw $`z=m+L^{-\top}e`$ with standard normal `e`, or recover
$`e=L^\top(z-m)`$. The Jacobian $`|L|`$ gives `log_det`.
The equal normalizing powers of $`2\pi`$ cancel in `answer`.

```math
\log(\varphi/q_0)=(e^\top e-z^\top z)/2-\log|L|.
```

**Step 3.** If `level` supplies a unit direction $`v`$ shifting all log
scales equally, `refresh` replaces `own` $`u=v^\top z`$ by an
independent standard normal. The exact likelihood ignores it.
Integrate the original proposal along that line. Set `curvature`
$`C=\|L^\top v\|^2`$ and `slope` $`S=e^\top L^\top v`$.

```math
\int q_0(z+tv)dt=q_0(z)\sqrt{2\pi/C}\exp(S^2/(2C)).
```

**Step 4.** Multiply by $`\varphi_1(u)`$ for the new coordinate. Thus add
$`(u^2+\log C-S^2/C)/2`$ to `answer`. The result is independent
of the coordinate replaced, so it can be computed before refresh.

## What must not change

Use the same factors for drawing and scoring. Integrate one common
direction across the entire term, only when `level` finds it.

## Decisions

None recorded

## Checks

* `tests/testthat/test-rows.R`
* `tests/testthat/test-maths-row-gates.R`
* `maths/checks/row-proposals.wl`
