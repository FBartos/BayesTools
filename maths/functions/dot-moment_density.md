<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Moment and inverse-moment laws

Supplies both nonlocal families to [`prior()`](prior.md) and their signed Gamma
representation to [`bt_law_jags()`](bt_law_jags.md).

| | |
| --- | --- |
| Function | `.moment_density()` in [R/laws.R](../../R/laws.R) |
| Refers to | [`bt_law_jags()`](bt_law_jags.md), [`bt_quantile()`](bt_quantile.md), [`prior()`](prior.md) |
| Referred to by | [`bt_law_jags()`](bt_law_jags.md), [`bt_rescale()`](bt_rescale.md), [`bt_tail_index()`](bt_tail_index.md), [`prior()`](prior.md) |
| Name also occurs in | none |

## Model and estimand of a signed radius

For location $`\mu`$, positive integer order $`r`$, scale parameter
$`\tau>0`$ and independent fair sign $`S`$, let $`X=\mu+SD`$.
With $`G\sim\mathrm{Gamma}(a,1)`$ the two specifications in the scalar law help are

```math
D=C G^h,\quad (a,C,h)=(r+1/2,\sqrt{2\tau},1/2)\quad\text{or}\quad(\nu/(2r),\sqrt{\tau},-1/(2r)).
```

The second uses `df` $`\nu>0`$. We need the density, both tails,
quantile and sampling law conditional on the requested interval.

## Derivation

**Step 1.** At `distance` $`d=|x-\mu|>0`$, `log_g` is the logarithm of
$`g=(d/C)^{1/h}`$. Since $`|dg/dd|=g/(|h|d)`$, one sign gives

```math
f(x)=\frac{g^a e^{-g}}{2|h|d\,\Gamma(a)},\qquad f(\mu)=0.
```

Thus `multiplier` is $`1/(2|h|)`$, either 1 or $`r`$. Setting the
log derivative $`(a-g)/h-1`$ with respect to $`\log d`$ to zero
gives $`g=a-h`$. Solving at mode distance $`m`$ gives `tau`
$`m^2/(2r)`$ or $`m^2[(\nu+1)/(2r)]^{1/r}`$.

**Step 2.** The smaller tail is $`P(D\ge d)/2`$. Thus `small` is the log of
$`P(G\ge g)/2`$ for positive $`h`$, or $`P(G\le g)/2`$ for
negative $`h`$. This is the lower tail on the left. For its inverse,
`qgamma` takes the log tail probability plus $`\log 2`$, then
`radius` restores $`C g^h`$. Use [`bt_quantile()`](bt_quantile.md) for conditional probabilities.

**Step 3.** Intersect `lo`, `hi` with each side of the center and map its distances
to sorted Gamma bounds $`[l_s,u_s]`$. Write $`P_a`$ for the unit-rate
Gamma CDF and $`A_s=P_a(u_s)-P_a(l_s)`$. Retained mass is
$`\sum_s A_s/2`$. With both signs present the intervals start at
zero distance, so `mass` needs only one Gamma tail per side.
`.moment_jags()` uses `dgamma(a,1)` truncated to each interval and
`dbern(prob)` with $`\mathrm{prob}=A_+/(A_++A_-)`$. Equal intervals
share one draw. One surviving sign is fixed. An unused draw integrates to one.

**Step 4.** For integer $`k\ge0`$, multiply the Gamma density by
$`(s C g^h)^k`$ on each side. The conditional centered moment is

```math
E[(X-\mu)^k\mid L\le X\le U]=\frac{\sum_s(sC)^k\int_{l_s}^{u_s}g^{a+hk-1}e^{-g}\,dg}{\Gamma(a)\sum_s A_s}.
```

Without truncation the radial moment is $`C^k\Gamma(a+hk)/\Gamma(a)`$
for $`a+hk>0`$. Odd signed moments then vanish when finite.

## What must not change

Keep the sign probability and absolute Jacobian. Using fair signs after
asymmetric truncation changes both the CDF and the mean.

## Decisions

None recorded

## Checks

`maths/checks/scalar-laws.wl`, `tests/testthat/test-maths-laws.R`, `tests/testthat/test-nonlocal-laws.R`
