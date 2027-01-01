<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Draw on the logit scale of a beta law

Supplies `dbtbetalogit` draws for beta priors in [`bt_regression()`](bt_regression.md).

| | |
| --- | --- |
| Function | `BetaLogit::randomSample()` in [src/gaussian-nodes.cpp](../../src/gaussian-nodes.cpp) |
| Refers to | [`bt_regression()`](bt_regression.md) |
| Referred to by | none |
| Name also occurs in | `src/gaussian-nodes.cpp`, `src/mode-jumps.cpp`, `src/reduced-sampler.cpp`, `src/row_nodes.h`, `src/samplers.cpp` |

## Model and estimand of the beta logit

For $`p\sim\mathrm{Beta}(a,b)`$, $`a,b>0`$, draw
$`z=\log[p/(1-p)]`$ in the coordinates of `man/bt_bridge.Rd`.

## Derivation

**Step 1.** Take independent unit-rate gamma draws $`X,Y`$ with shapes
$`a,b`$ from `par`. Set $`p=X/(X+Y)`$, $`t=X+Y`$.
The inverse Jacobian is $`t`$. The joint density factors as

```math
\frac{p^{a-1}(1-p)^{b-1}}{B(a,b)}\frac{t^{a+b-1}e^{-t}}{\Gamma(a+b)}.
```

**Step 2.** `x` holds $`\log X`$. Subtracting $`\log Y`$ gives the logit.
Since $`dp/dz=p(1-p)`$, `logDensity` uses

```math
az-(a+b)\log(1+e^z)-\log B(a,b).
```

For positive $`z`$, extract $`z`$ from the logarithm.

## What must not change

* Use independent gamma draws. Include the logit Jacobian exactly once.

## Decisions

None recorded

## Checks

* Exact: `maths/checks/gaussian-scores.wl`
* Numerical: `tests/testthat/test-laws.R`
