<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Rao-Blackwell estimate of a regression contrast density

Averages the conditional laws of a Gaussian or conditionally Gaussian
regression, including configurations absent from the sample.

| | |
| --- | --- |
| Function | `bt_gaussian_ordinate()` in [R/gaussian-ordinate.R](../../R/gaussian-ordinate.R) |
| Refers to | [`.configuration_laws()`](dot-configuration_laws.md), [`bt_mean_mcse()`](bt_mean_mcse.md) |
| Referred to by | [`.configuration_laws()`](dot-configuration_laws.md), [`.singular_scales()`](dot-singular_scales.md), [`bt::reduced::weigh()`](bt__reduced__weigh.md), [`bt_gaussian_conditional()`](bt_gaussian_conditional.md), [`bt_ordinate()`](bt_ordinate.md) |
| Name also occurs in | `src/gaussian-nodes.cpp`, `src/latent_rows.h` |

## Model and estimand of the regression ordinate

Let $`Y`$ have the fitted regression likelihood with predictor
$`o+XM\theta+sZLb`$, coefficient prior given the inclusion gates,
and standard Normal group innovations $`b`$. Here $`M`$ is diagonal
and $`sL`$ gives group loadings. Report the continuous density of
$`T=w^\top\theta`$ or, with `multiplied`, $`T=w^\top M\theta`$.
Let $`E`$ mean that at least one requested term's own gate is open,
even if a total gate is closed. By default use nonzero contributors,
excluding ungated constants. Use all states if conditioning is off,
no groups remain or any retained group is ungated.
For the continuous part of the joint posterior measure the target is

```math
f_E(t)=\frac{dP_{\mathrm{cont}}(T\le t,E\mid y)/dt}{P(E\mid y)}.
```

A point has no density contribution but can count towards $`P(E\mid y)`$.

## Derivation

**Step 1.** Enumerate at most six gates of the contrast. Only a contrast with
one nonzero weight qualifies for separate prior quadrature.
[`.configuration_laws()`](dot-configuration_laws.md) integrates free Gaussian coefficients and
group effects given nuisance draw $`u_i`$, including any sampled
scales and latent variables. Normalize across all configurations
before restricting to `event`:

```math
p_{ic}=P(c\mid y,u_i)=B_{ic}/\sum_d B_{id}.
```

**Step 2.** For positive width use the conditional Normal density $`f_{ic}`$
of the contrast. With a separate prior $`\pi`$ for $`x`$ and
$`T=wx`$, Bayes' rule and $`|dx/dt|=1/|w|`$ give

```math
f_{ic}(t)=\frac{\pi(t/w)\phi(t/w;\mu,\sigma^2)}{|w|\int\pi(x)\phi(x;\mu,\sigma^2)\,dx}.
```

For an idle coefficient retain the transformed prior, or a point
at zero for its product. A point moving with a continuous multiplier
cannot be evaluated by averaging conditional densities this way.

**Step 3.** By total expectation the joint height and event probability are
averages of `height` and `share` after a common rescaling:

```math
H_i=\sum_{c\in E}p_{ic}f_{ic}(t),\quad S_i=\sum_{c\in E}p_{ic},\quad \widehat f_E=\bar H/\bar S.
```

The code divides both by $`\exp(\mathrm{scale})`$, restoring it
for the event probability. This integrates out sampled gate noise.

**Step 4.** Linearize $`\log\bar H-\log\bar S`$. For a positive density
[`bt_mean_mcse()`](bt_mean_mcse.md) estimates the relative error from the chain of
$`H_i/\bar H-S_i/\bar S`$. Report $`\max_i H_i/\sum_i H_i`$
and, for separate priors, the absolute relative change on halving
`nodes`. Neither measures error in the latent approximation.

## What must not change

Divide the two averages only after integrating over nuisance draws.
Require positive event probability. Keep the declared units of the contrast.

## Decisions

None recorded

## Checks

`tests/testthat/test-maths-draws.R` and `tests/testthat/test-gaussian-ordinate.R`
