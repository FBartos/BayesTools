<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Integrated likelihood and contrast law for each configuration

Supplies the conditional probabilities used by [`bt_gaussian_ordinate()`](bt_gaussian_ordinate.md)
and [`bt_gaussian_inclusion()`](bt_gaussian_inclusion.md).

| | |
| --- | --- |
| Function | `.configuration_laws()` in [R/gaussian-ordinate.R](../../R/gaussian-ordinate.R) |
| Refers to | [`.conditional_priors()`](dot-conditional_priors.md), [`.gate_log_prior()`](dot-gate_log_prior.md), [`.likelihood_draws()`](dot-likelihood_draws.md), [`.log_smoothed_density()`](dot-log_smoothed_density.md), [`.singular_scales()`](dot-singular_scales.md), [`bt_gaussian_conditional()`](bt_gaussian_conditional.md), [`bt_gaussian_inclusion()`](bt_gaussian_inclusion.md), [`bt_gaussian_ordinate()`](bt_gaussian_ordinate.md) |
| Referred to by | [`.conditional_priors()`](dot-conditional_priors.md), [`.gate_log_prior()`](dot-gate_log_prior.md), [`.likelihood_draws()`](dot-likelihood_draws.md), [`.singular_scales()`](dot-singular_scales.md), [`bt_gaussian_conditional()`](bt_gaussian_conditional.md), [`bt_gaussian_inclusion()`](bt_gaussian_inclusion.md), [`bt_gaussian_ordinate()`](bt_gaussian_ordinate.md) |
| Name also occurs in | `bt_gaussian_inclusion()`, `bt_gaussian_ordinate()` |

## Model and estimand of the configuration law

For a nuisance draw $`u`$ and gate configuration $`c`$, let
$`\beta=M\theta`$ with diagonal multipliers $`M`$. Given any
latent variables, integrate the Normal group effects. The Gaussian
model then has mean $`o+X\beta`$ and covariance

```math
s^2 V=s^2[\mathrm{diag}(1/v_i)+ZLL^\top Z^\top],
```

with residual unit $`s`$, relative precisions $`v_i`$ and group
loadings $`L`$. For augmented likelihoods use the corresponding
quadratic kernel. With coefficient prior $`\pi_c`$, find

```math
B_c=P(c\mid u)\int p(y\mid\theta,u,c)\,\pi_c(d\theta\mid u)
```

up to a common factor, and the conditional posterior law of
$`T=w^\top\theta`$ or $`w^\top M\theta`$ given $`y,u,c`$.
Here the gate prior conditions on retained gates. Augmentation factors
common to all configurations cancel.

## Derivation

**Step 1.** [`.likelihood_draws()`](dot-likelihood_draws.md) and the native reduction give
$`P=X^\top V^{-1}X`$ and $`h=X^\top V^{-1}(y-o)`$.
After subtracting any `shift`, set $`r=h/s`$ (`score`).
Write $`\beta/s=d+D z`$ with fixed part $`d`$ (`held`),
free coordinates $`z`$ (`moving`) and their columns $`D`$
of $`M/s`$. For a Gaussian response the common factor is

```math
(2\pi s^2)^{-n/2}|V|^{-1/2}\exp[-(y-o)^\top V^{-1}(y-o)/(2s^2)].
```

The remaining log likelihood is
$`(d+Dz)^\top r-(d+Dz)^\top P(d+Dz)/2`$.

**Step 2.** [`.conditional_priors()`](dot-conditional_priors.md) supplies precision $`Q`$ and linear term
$`Qm`$. With $`p`$ proper Gaussian coordinates and determinant
$`|Q_+|`$ on them, the prior factor is

```math
(2\pi)^{-p/2}|Q_+|^{1/2}\exp[-(z-m)^\top Q(z-m)/2].
```

Flat directions have unit density. A genuine improper factor must
be common to the compared models and the posterior must be proper.

**Step 3.** Collect terms in [`bt_gaussian_conditional()`](bt_gaussian_conditional.md):

```math
A=D^\top P D+Q,\quad b=D^\top(r-Pd)+Qm,\quad C=d^\top r-(d^\top P d+m^\top Qm)/2.
```

For positive definite $`A`$, completing the square gives mean
$`A^{-1}b`$ and covariance $`A^{-1}`$. Integrating $`k`$
free coordinates gives the factor

```math
(2\pi)^{(k-p)/2}\sqrt{|Q_+|/|A|}\,\exp[C+b^\top A^{-1}b/2].
```

The native log mass omits the power of $`2\pi`$. Common flat
dimensions cancel. Add [`.gate_log_prior()`](dot-gate_log_prior.md) to form `marginal`.

**Step 4.** Write $`T=t_0+a^\top z`$, including fixed terms in $`t_0`$
and multipliers in the weights only for `multiplied`. For
$`A=HH^\top`$, forward solves give `mean` and `width`:

```math
t_0+(H^{-1}a)^\top H^{-1}b,\qquad \|H^{-1}a\|.
```

**Step 5.** For a single coefficient $`x`$ with separate prior density
$`\pi`$, the temporary flat fit gives $`T=wx`$ and a Normal
likelihood window with $`\mu=\mathrm{mean}/w`$ and
$`\sigma=\mathrm{width}/|w|`$. Restore the omitted flat constant
and average the prior under that window:

```math
I=\int \pi(x)\phi(x;\mu,\sigma^2)\,dx,\qquad B_c\propto\exp(\mathrm{marginal}_c)\sqrt{2\pi}\,I.
```

[`.log_smoothed_density()`](dot-log_smoothed_density.md) gives $`\log I`$. With zero predictor
multiplier (`idle`) the likelihood is constant in $`x`$. A
temporary unit Normal integrates to one and the correction is zero
on the log scale. The coefficient keeps its prior.

## What must not change

Use the same nuisance draw for competing states. Retain determinant
terms when dimension changes. A zero width marks a point. Screen for
moving points and shared scales with [`.singular_scales()`](dot-singular_scales.md).

## Decisions

None recorded

## Checks

`maths/checks/conditional-ordinates.wl` and `tests/testthat/test-gaussian-ordinate.R`
