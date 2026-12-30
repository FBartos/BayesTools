<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# One-sided poles after a monotone transformation

Determines where the prior display needs special endpoint handling.

| | |
| --- | --- |
| Function | `bt_transform_poles()` in [R/law-display.R](../../R/law-display.R) |
| Uses | `.bt_law_poles()`, `.bt_transform_poles()`, `.law_error()`, [`bt_components()`](bt_components.md), [`bt_law_info()`](bt_law_info.md), [`bt_transform_support()`](bt_transform_support.md) |
| Used by | none |

## Model and estimand of a singularity of the transformed density

For a continuous component with density $`f`$, examine the one-sided
limit of $`f(x)/|g'(x)|`$ as $`g(x)`$ approaches a finite boundary.
A positive mixture diverges if any positive-weight term diverges.

## Derivation

**Step 1.** A finite nonzero derivative preserves a pole. Reverse its side for
decreasing maps. For square root at zero, $`x=y^2`$ gives

```math
2y f(y^2)\sim 2C y^{2a-1}\quad\text{if}\quad f(x)\sim Cx^{a-1}.
```

Thus the threshold is $`a<1/2`$. The `still_pole` switch tests
Gamma and Beta shapes.

**Step 2.** At an infinite source endpoint `.bt_component_open_limit()` uses
`exp_rate` $`c`$ of the inverse Jacobian from [`bt_transform_support()`](bt_transform_support.md).
This is one for exp at the lower end and logistic at either end,
$`\pi/\sqrt3`$ for `d_to_or` at the lower end and two for tanh.
A source tail $`C|x|^b e^{-\lambda|x|}`$ becomes proportional to
$`|x|^b e^{(c-\lambda)|x|}`$. Compare the rates, then the power
for a tie. Gamma has $`b=a-1`$, Laplace and exponential have zero.

**Step 3.** Normal and moment tails dominate any such Jacobian. Power tails
and the lognormal instead give poles for $`c>0`$. For `d_to_r`
the Jacobian grows like $`|x|^3/4`$. A density with tail index
$`\nu`$ and power $`-1-\nu`$ therefore gives order
$`|x|^{2-\nu}`$, with a finite positive limit at two.

**Step 4.** `.bt_transform_poles()` collects distinct finite poles. Close an
open endpoint at zero density only when every contributing infinite
tail is classified as zero. Unclassified cases remain unknown.

## What must not change

Use the transformed density, including the Jacobian. The current open
limit cases omit beta prime. Atoms retain their mass without a pole.

## Decisions

None recorded

## Checks

`tests/testthat/test-plotting-core.R`, `tests/testthat/test-maths-t1.R`, `maths/checks/scalar-laws.wl`
