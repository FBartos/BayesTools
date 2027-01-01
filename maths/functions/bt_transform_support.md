<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Support and Jacobian of a display transformation

Supplies transformed bounds to prior plots. `.bt_transform_eval()`
and `.bt_transform_inv()` evaluate the same map in either direction.

| | |
| --- | --- |
| Function | `bt_transform_support()` in [R/plot-axes.R](../../R/plot-axes.R) |
| Refers to | none |
| Referred to by | [`bt_transform_poles()`](bt_transform_poles.md) |
| Name also occurs in | `bt_prepare_plot.bt_law()`, `bt_transform_poles()` |

## Model and estimand of a transformed law

For a monotone map $`Y=g(X)`$ valid on the source support, the
target bounds are the ordered one-sided images of its endpoints.
A continuous density satisfies $`f_Y(y)=f_X(x)J`$ with
$`x=g^{-1}(y)`$ and $`J=|dx/dy|`$. A point keeps its mass.

## Derivation

**Step 1.** Sort the two limiting images. Only `negate` reverses the order.
Equality of masses in corresponding small intervals gives
`jac` $`=1/|g'(x)|`$. Identity and negation have unit Jacobian.

**Step 2.** Exponentiation gives $`J=1/y`$ and logarithm gives $`J=x`$.
For square root $`x=y^2`$ gives $`J=2y`$ in the interior.
For `tanh` (`z_to_r`) use $`J=1/(1-y^2)`$ and for `atanh`
(`r_to_z`) use $`J=1-x^2`$.

**Step 3.** For `inv_logit` (`plogis`), $`y=1/(1+e^{-x})`$ gives
$`J=1/[y(1-y)]`$. For `logit` (`qlogis`) use $`J=x(1-x)`$.

**Step 4.** For `d_to_r`, solving for the inverse with the sign preserved gives

```math
r=d/\sqrt{d^2+4},\quad d=2r/\sqrt{1-r^2},\quad |dd/dr|=2/(1-r^2)^{3/2}=(d^2+4)^{3/2}/4.
```

`r_to_d` takes the reciprocal derivative. These are display conventions.

**Step 5.** For `d_to_logor`, $`y=cx`$ with `c_or` $`c=\pi/\sqrt3`$
gives $`J=1/c`$. `logor_to_d` uses $`J=c`$.
`d_to_or` exponentiates that log odds ratio, so $`J=1/(cy)`$.

## What must not change

Apply the absolute inverse derivative once. A limiting support image
does not make the transformation defined at an atom on an open boundary.

## Decisions

None recorded

## Checks

`tests/testthat/test-plotting-core.R`, `maths/checks/scalar-laws.wl`, `tests/testthat/test-maths-laws.R`
