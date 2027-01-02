<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Reversible proposal at fixed active variance

Updates the coordinates declared by [`bt_r2_orbit()`](bt_r2_orbit.md) for the JAGS sampler.

| | |
| --- | --- |
| Function | `bt::orbit_proposal()` in [src/orbit.h](../../src/orbit.h) |
| Refers to | [`bt::orbit_detail::log_gamma()`](bt__orbit_detail__log_gamma.md), [`bt_program()`](bt_program.md), [`bt_r2_orbit()`](bt_r2_orbit.md) |
| Referred to by | [`bt::Kernel::orbit()`](bt__Kernel__orbit.md), [`bt::orbit_detail::log_gamma()`](bt__orbit_detail__log_gamma.md), [`bt_r2_orbit()`](bt_r2_orbit.md) |
| Name also occurs in | `src/orbit.h`, `src/samplers.cpp` |

## Model and estimand of the R-squared orbit

Condition on the gates and all other coordinates. Let $`r`$ be
$`\mathrm{Beta}(a,b)`$, independent of amounts $`X_j`$ with independent
$`\mathrm{Gamma}(\alpha_j,1)`$ priors. For likelihood $`L(y\mid r,X)`$
the posterior is proportional to the product of these priors and $`L`$.
Preserve the relative open amounts and

```math
W=S\,r/(1-r),\qquad S=\sum_{j\ \mathrm{open}}X_j/T,\qquad T=\sum_j X_j.
```

The proposal must be reversible under the prior so the full likelihood
ratio suffices for posterior invariance.

## Derivation

**Step 1.** Let $`I,E`$ be sums of open and closed shapes (`included`, `excluded`).
By the Gamma partition in [`bt_program()`](bt_program.md), $`T`$ has unit-rate Gamma
shape $`I+E`$, $`S`$ has Beta shapes $`I,E`$ when both are positive,
and each group's proportions are Dirichlet with its own shapes.
These four variables are independent.

**Step 2.** Set $`\theta=\mathrm{logit}(S)`$ and $`w=\log W`$ (`log_w`).
Then $`\mathrm{logit}(r)=w-\log S`$. The triangular inverse
Jacobian is $`r(1-r)S(1-S)`$, so the joint density in $`w,\theta`$ is

```math
\frac{S^I(1-S)^E r^a(1-r)^b}{\mathrm B(I,E)\mathrm B(a,b)}.
```

`density` keeps the log terms varying with $`\theta`$ at fixed $`w`$.

**Step 3.** Put $`p=W/(1+W)`$, $`u=e^\theta`$, so $`r=p(1+u)/(p+u)`$.
When $`a=I+E`$, multiplying by $`d\theta/du=1/u`$ gives a density
proportional to $`u^{I+b-1}/(p+u)^{I+b+E}`$. Thus $`u/p`$ has
the Beta prime law of $`Y/X`$ for independent unit-rate Gammas
of shapes $`I+b,E`$. `propose` returns $`\log p+\log Y-\log X`$.

**Step 4.** Otherwise the derivative of the conditional log density is
$`[I-a+(a+b)r](1-S)-ES`$. Its zero solves

```math
Eu^2-Bu-C=0,\quad B=(I-a)(1-p)+(I+b-E)p,\quad C=(I+b)p.
```

`width` uses the positive root, rationalized for negative $`B`$.
Substituting the mode into minus the second derivative gives
$`ES+(a+b)r(1-r)(1-S)^2`$. Twice its inverse square root (fallback
one) depends only on the invariant and the shapes.

**Step 5.** `step` subtracts a unit exponential from the log density for a
uniform slice height. Double a randomly aligned interval on a random
side up to 30 times. Neal's doubling test (`reachable`) rejects a
candidate whose reverse expansion would stop earlier. Shrink on
the rejected side, staying put after 200 attempts. Matching the
alignment, expansion and rejected draws in reverse gives the same
probability on the slice. Three repetitions of this same reversible
transition remain reversible.

**Step 6.** Use [`log_gamma()`](bt__orbit_detail__log_gamma.md) to draw a new `log_total` and independent
amounts to normalize within the closed group. Scale
open amounts by $`T'S'/\sum_{\mathrm{open}}X_j`$ (`open_shift` in
logs) and closed proportions by $`T'(1-S')`$. Recover $`r'`$ from
step 2. With no closed amounts only $`T`$ changes. With no open
amounts redraw all priors, using a Gamma ratio for $`r`$.

**Step 7.** These independent refreshes and the conditional move balance under
the prior. Hence the caller accepts with
$`\min(1,L(y\mid r',X')/L(y\mid r,X))`$.

## What must not change

Other likelihood terms may see individual amounts. Retain the full
likelihood check and skip proposals outside the representable interior.

## Decisions

None recorded

## Checks

* `tests/testthat/test-orbit.R`
* `maths/checks/covariance-orbit.wl`
