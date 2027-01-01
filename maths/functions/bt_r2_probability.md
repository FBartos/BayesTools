<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Induced laws of a continuous or fixed budget

Transforms variance products for the mixtures in [`bt_r2_law()`](bt_r2_law.md).

| | |
| --- | --- |
| Function | `bt_r2_probability()` in [R/r2-law.R](../../R/r2-law.R) |
| Refers to | [`.coefficient_at_zero()`](dot-coefficient_at_zero.md), [`.variance_law()`](dot-variance_law.md), [`bt_r2_average()`](bt_r2_average.md), [`bt_r2_law()`](bt_r2_law.md) |
| Referred to by | [`.coefficient_at_zero()`](dot-coefficient_at_zero.md), [`.variance_law()`](dot-variance_law.md), [`bt_r2_law()`](bt_r2_law.md) |
| Name also occurs in | `bt_r2_law()` |

## Model and estimand of the SD, coefficient and explained fraction

For independent total $`r`$, product of shares $`B`$, retained fraction
$`S`$ (default one) and direction $`U`$, set $`V=B r/(1-r)`$.
With scale $`c`$ the respective targets are

```math
D=c\sqrt V,\qquad X=c\sqrt V U,\qquad H=B\frac{Sr}{1-r+rS}.
```

Here $`U`$ is a coordinate of a uniform unit direction in $`d`$ dimensions
or an independent standard normal or unit-variance Laplace draw.
Report continuous density, both strict tail probabilities and equality mass.

## Derivation

**Step 1.** A fixed zero multiplier puts unit mass at zero. Fixed $`r,S`$
determine a single realized total. With all factors fixed, $`D,H`$
are points and a one-dimensional exact $`X`$ has two equiprobable
signs. Evaluate their atoms separately.

**Step 2.** A normalized standard normal vector gives the uniform direction.
Its first squared coordinate is one for $`d=1`$ or the ratio of
independent chi-square components with degrees $`1,d-1`$ to their
sum, hence $`\mathrm{Beta}(1/2,(d-1)/2)`$ for $`d>1`$.
Include that factor in `shares`. For the other kernels integrate
the squared draw in [`.variance_law()`](dot-variance_law.md).

**Step 3.** For $`D`$ use $`Y=V`$, for $`X`$ use $`Y=VU^2`$. At $`t>0`$ evaluate the
squared threshold $`y=(t/c)^2`$. The SD density is $`2t f_Y(y)/c^2`$
with CDF $`F_Y(y)`$. Splitting equally over signs gives for $`t\ne0`$

```math
f_X(t)=|t|f_Y((t/c)^2)/c^2,\qquad F_X(t)=[1+\mathrm{sign}(t)F_Y((t/c)^2)]/2.
```

**Step 4.** At zero use [`.coefficient_at_zero()`](dot-coefficient_at_zero.md) divided by $`c`$, doubled for
the SD's right limit. For $`H`$ use the realized product directly
on $`(0,1)`$, with zero density returned outside that open interval.

## What must not change

Equality mass belongs to neither strict tail. Use the independent
within-retained share here, unlike the paired draws of [`bt_r2_average()`](bt_r2_average.md).

## Decisions

None recorded

## Checks

* `tests/testthat/test-r2-law.R`
* `tests/testthat/test-maths-allocation.R`
* `tests/testthat/test-maths-allocation-gates.R`
* `maths/checks/gate-retained.wl`
