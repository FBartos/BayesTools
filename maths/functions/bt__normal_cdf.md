<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Standard normal probability and density

Shared scalar helpers for normal probabilities and log densities.

| | |
| --- | --- |
| Function | `bt::normal_cdf()` in [inst/include/BayesTools_cpp20.hpp](../../inst/include/BayesTools_cpp20.hpp) |
| Refers to | none |
| Referred to by | none |
| Name also occurs in | `inst/include/BayesTools_cpp20.hpp`, `src/polya_gamma.h` |

## Model and estimand of the normal functions

For $`Z\sim N(0,1)`$, compute $`\Pr(Z\le x)`$ and
$`\log\varphi(x)`$ for standard normal density $`\varphi`$
(stats `Normal`).

## Derivation

**Step 1.** In the lower tail integral set $`t=-z/\sqrt{2}`$. Reversing
the limits and including the Jacobian gives

```math
\Phi(x)=\frac{1}{\sqrt{\pi}}\int_{-x/\sqrt{2}}^\infty e^{-t^2}\,dt=\tfrac12\mathrm{erfc}(-x/\sqrt{2}).
```

`kInvSqrt2` is the scale of the argument.

**Step 2.** Taking logs of the integrand in the original coordinates gives
`normal_log_pdf()` as $`-(\log(2\pi)+x^2)/2`$, using `kLog2Pi`.

## What must not change

* Keep the lower tail and the density normalizer.

## Decisions

None recorded

## Checks

* Exact: `maths/checks/gaussian-scores.wl`
* Numerical: `maths/checks/gaussian-helpers.cpp`
