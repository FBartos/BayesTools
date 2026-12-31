<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Conditional precision in a Normal scale mixture

Completes the draws used by [`.conditional_priors()`](dot-conditional_priors.md).

| | |
| --- | --- |
| Function | `.mixture_precision()` in [R/gaussian-ordinate.R](../../R/gaussian-ordinate.R) |
| Refers to | [`.conditional_priors()`](dot-conditional_priors.md) |
| Referred to by | [`.conditional_priors()`](dot-conditional_priors.md) |
| Name also occurs in | `.conditional_priors()` |

## Model and estimand of the mixing precision

For location $`m`$ and scale $`s`$ (`sd`), write
$`z=(x-m)/s`$, with $`Z\mid L\sim N(0,1/L)`$.
Draw the precision $`L/s^2`$ given $`X=x`$. The Normal prior
has $`L=1`$. A flat prior has zero quadratic penalty.

## Derivation

**Step 1.** For Student t with $`\nu`$ degrees of freedom, including Cauchy
at $`\nu=1`$, multiply the Gamma prior with shape and rate
$`\nu/2`$ by $`\sqrt{L/(2\pi)}\exp(-Lz^2/2)/s`$. Hence

```math
L\mid z\sim\mathrm{Gamma}((\nu+1)/2,(\nu+z^2)/2).
```

**Step 2.** For Laplace density $`e^{-|z|}/(2s)`$, the variance
$`V=1/L`$ is exponential with rate $`1/2`$. Changing variables
contributes $`L^{-2}`$. With $`a=|z|`$ this gives

```math
p(L\mid z)=(2\pi L^3)^{-1/2}\exp[-(aL-1)^2/(2L)].
```

**Step 3.** Set $`2y=(aL-1)^2/L`$. For $`a>0`$ each half chi-square
draw `y` gives roots $`1/r,r/a^2`$ with
$`r=a+y+\sqrt{y(2a+y)}`$ (`root`). Multiplying the density
$`e^{-y}/\sqrt{\pi y}`$ by
$`|dy/dL|=|a^2-L^{-2}|/2`$ gives $`(1+aL)p(L\mid z)`$.
Thus choose the small root with probability $`r/(r+a)`$
and the large one otherwise. At zero use $`L=1/(2y)`$.

## What must not change

Use the Laplace scale, whose corresponding SD is $`\sqrt{2}s`$.
Divide the standardized precision by $`s^2`$ once.

## Decisions

None recorded

## Checks

`maths/checks/conditional-ordinates.wl` and `tests/testthat/test-maths-draws.R`
