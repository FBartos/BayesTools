<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Elliptical slice update of a group

The slice step of Murray, Adams and MacKay (2010) uses the exact rows.

| | |
| --- | --- |
| Function | `bt::rows::Effects::elliptical()` in [src/row_updates.h](../../src/row_updates.h) |
| Refers to | [`bt::rows::Effects::update()`](bt__rows__Effects__update.md) |
| Referred to by | [`bt::rows::Effects::update()`](bt__rows__Effects__update.md) |
| Name also occurs in | `src/row_updates.h`, `src/samplers.cpp` |

## Model and estimand of the angular update

Preserve $`\varphi(z)e^{\ell(b+Vz)}`$ up to normalization, conditional
on all other groups as in [`Effects::update()`](bt__rows__Effects__update.md). Here $`\varphi`$ is
standard normal and $`\ell`$ is the joint log likelihood.

## Derivation

**Step 1.** Draw an independent standard normal vector `other` $`u`$. Rotating
$`(z,u)`$ preserves the joint normal density and has unit Jacobian.
The first vector becomes $`z\cos\theta+u\sin\theta`$.

**Step 2.** Draw a uniform height below the current likelihood. Its log relative
to that likelihood is `level` $`\sim-\mathrm{Exp}(1)`$. Conditional
on the height the angle is uniform on the allowed part of the circle.

**Step 3.** Use `base`, `own` and `turn` to test that slice.

```math
\ell(b+Vz\cos\theta+Vu\sin\theta)-\ell(b+Vz)>\mathrm{level}.
```

A random full turn brackets zero. On rejection shrink the side
containing the rejected angle. The same rejected angles would keep
both endpoints of the move in the bracket in reverse, giving equal
path probabilities. Exhausting the attempts leaves the state fixed.

## What must not change

Use `Conditional::change` with full totals for normalized scales.
The Gaussian prior is already in the rotation.

## Decisions

None recorded

## Checks

* `tests/testthat/test-rows.R`
* `tests/testthat/test-maths-row-gates.R`
