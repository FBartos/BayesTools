<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Central density of a budget coefficient

Computes the limiting ordinate used by [`bt_r2_probability()`](bt_r2_probability.md) before rescaling.

| | |
| --- | --- |
| Function | `.coefficient_at_zero()` in [R/r2-law.R](../../R/r2-law.R) |
| Refers to | [`bt_r2_probability()`](bt_r2_probability.md) |
| Referred to by | [`.share_nodes()`](dot-share_nodes.md), [`bt_r2_probability()`](bt_r2_probability.md) |
| Name also occurs in | `bt_r2_probability()` |

## Model and estimand of the continuous height at zero

Let $`V`$ be the product of independent positive factors $`X_i`$ (the total
odds and the shares). For an independent symmetric direction or kernel
$`U`$, seek the density limit of $`\sqrt V U`$ at zero, excluding point masses.

## Derivation

**Step 1.** For a continuous kernel the conditional height is $`f_U(0)/\sqrt V`$.
The normal, Laplace and spherical heights in dimension $`d>1`$ are
$`1/\sqrt{2\pi}`$, $`1/\sqrt2`$ and $`1/\mathrm B(1/2,(d-1)/2)`$.
Independence gives `height` times $`\prod_i E[X_i^{-1/2}]`$.

**Step 2.** A factor with density behaving as $`c x^{p-1}`$ at zero has finite
inverse root moment only if $`p>1/2`$. For full Beta shapes $`a,b`$
integrate the changed powers to obtain

```math
E[X^{-1/2}]=\frac{\mathrm B(a-1/2,b+\delta/2)}{\mathrm B(a,b)},
```

with $`\delta=1`$ for odds and zero for a share. `root` evaluates
constants directly. For other densities its fixed grid (step 0.05)
uses the original order $`p`$ instead of the integrand's $`p-1/2`$,
so it can miss lower tail mass or a narrow interior peak.

**Step 3.** For a fair sign, the density at $`x>0`$ is $`x f_V(x^2)`$.
Conditioning on the remaining product $`D`$ gives a leading term
$`c x^{2p-1} E[D^{-p}]`$ for a unique smallest finite `order` $`p`$.
Equal leading powers introduce a log factor by integration of
$`1/s`$. Hence the limit vanishes if all orders exceed one half,
diverges below one half or for tied halves, and for a unique
half is $`c E[D^{-1/2}]`$ with $`c=1/\mathrm B(1/2,b)`$ for a full Beta.
For a beta prime with lower bound zero, `.conv_end_order()` uses
$`p=1`$ regardless of the first shape, so the reported limit can be wrong.

## What must not change

Do not substitute the continuous kernel height for a random sign.
An unsupported critical constant requires a diagnostic.

## Decisions

None recorded

## Checks

* `tests/testthat/test-r2-law.R`
