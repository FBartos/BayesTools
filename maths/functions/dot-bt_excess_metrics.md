<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Area hidden above a display cap

Checks the width and mass limits for finite peaks in `bt_resolve_ycap()`.

| | |
| --- | --- |
| Function | `.bt_excess_metrics()` in [R/plot-axes.R](../../R/plot-axes.R) |
| Refers to | none |
| Referred to by | none |
| Name also occurs in | `bt_resolve_ycap()` |

## Model and estimand of the excess of a piecewise linear curve

For displayed ordinate $`f`$ and candidate height $`h`$, measure

```math
W=\int 1[f(x)>h]\,dx,\qquad A=\int\max(f(x)-h,0)\,dx.
```

## Derivation

1. On a segment of width `dx`, let `e1` and `e2` be endpoint excesses.
   Skip breaks and wholly nonpositive segments. A full segment above
   the cap contributes `dx` and $`\Delta x(e_1+e_2)/2`$.
2. For a crossing, solving $`(1-t)e_1+te_2=0`$ gives
   $`t=e_1/(e_1-e_2)`$. Take width `seg` equal to $`t\Delta x`$
   or $`(1-t)\Delta x`$ on the positive side and half that width
   times the positive excess for the triangular area.
3. Sum within each group. The finite-peak rule tests each affected
   group separately and reports the largest clipped area.

## What must not change

This is area of the plotted curve above the cap. A declared pole or a
manual cap does not supply the same mass estimate.

## Decisions

None recorded

## Checks

`tests/testthat/test-plotting-core.R`, `tests/testthat/test-maths-t1.R`
