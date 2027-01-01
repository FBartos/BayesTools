<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Score and information for an additive slope

Evaluate the collapsed likelihood for any change in the bias slope.

| | |
| --- | --- |
| Function | `bt::gaussian_slope()` in [src/gaussian_joint.h](../../src/gaussian_joint.h) |
| Refers to | [`bt::GaussianClusters::integrate()`](bt__GaussianClusters__integrate.md), [`bt::gaussian_collapsed()`](bt__gaussian_collapsed.md) |
| Referred to by | [`bt::Kernel::gaussian()`](bt__Kernel__gaussian.md), [`bt::gaussian_joint_update()`](bt__gaussian_joint_update.md) |
| Name also occurs in | `src/gaussian_joint.h`, `src/samplers.cpp` |

## Model and estimand of the slope update

Keep gates and scales fixed in [`gaussian_collapsed()`](bt__gaussian_collapsed.md). With the current
slope already in the offset, let $`d=y-o-Xm`$,
$`C=W^{-1}+XD^2 X^\top`$. For the change $`o\mapsto o+t z`$,
return `score` $`S=\ell'(0)`$ and `information` $`I=-\ell''(0)`$.

## Derivation

**Step 1.** Expand $`-(d-tz)^\top C^{-1}(d-tz)/2`$. The determinant is constant.

```math
\ell(t)-\ell(0)=t(S-t I/2),\qquad S=z^\top C^{-1}d,\quad I=z^\top C^{-1}z.
```

**Step 2.** For input $`x`$, stack `residual` and `mode` times `inverse` from
`gaussian_detail::condition()` as $`T x=(W^{1/2}x-B\hat v_x,H^{-1}\hat v_x)`$.
The collapsed quadratic gives $`\|T x\|^2=x^\top C^{-1}x`$.

**Step 3.** The solves are linear, so polarization gives $`S=(Tz)^\top Td`$
and $`I=\|Tz\|^2`$. Use `current` for $`d`$ and `trial` for $`z`$,
clearing `shift` for the latter. The slice adds the candidate log prior.

## What must not change

Apply [`GaussianClusters::integrate()`](bt__GaussianClusters__integrate.md)'s map to `z` too. Keep both prior terms.
A change in the residual SD changes $`C`$ and needs a new integral.

## Decisions

None recorded

## Checks

`tests/testthat/test-generic-samplers.R`, `tests/testthat/test-maths-gaussian-joint.R`
and `maths/checks/gaussian-joint.wl`.
