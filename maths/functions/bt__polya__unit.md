<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Alternating series sampler for one Polya-Gamma unit

[`bt::polya::draw()`](bt__polya__draw.md) sums these units for small integer shapes.

| | |
| --- | --- |
| Function | `bt::polya::unit()` in [src/polya_gamma.h](../../src/polya_gamma.h) |
| Uses | none |
| Used by | [`bt::polya::draw()`](bt__polya__draw.md) |

## Model and estimand of one tilted unit

For $`W\sim\mathrm{PG}(1,c)`$ draw $`X=4W`$ by the Devroye
method of Polson, Scott and Windle (2013, section 4). With
$`z=|c|/2`$, the density of $`X`$ is
$`\cosh(z)e^{-z^2 x/2}\sum_{n\ge0}(-1)^n a_n(x)`$.

## Derivation

**Step 1.** For $`h=n+1/2`$ use the two series for `term`, switching at
`t` $`=0.64`$ so the terms decrease:

```math
a_n(x)=\pi h\begin{cases}(2/(\pi x))^{3/2}e^{-2h^2/x},&x\le t,\\e^{-\pi^2h^2x/2},&x>t.\end{cases}
```

**Step 2.** The tilted first term envelopes the sum. Above `t` its integral
is $`\pi e^{-rt}/(2r)`$ with `rate` $`r=\pi^2/8+z^2/2`$.
Below `t` it is the truncated inverse Gaussian integral

```math
2[e^{-z}\Phi((tz-1)/\sqrt t)+e^z\Phi(-(tz+1)/\sqrt t)].
```

`right` is the upper integral divided by their sum. For
$`z\ge30`$ the upper mass is treated as negligible.

**Step 3.** Draw above by a shifted exponential. Below, for $`tz<1`$,
the substitution $`x=t/(1+te)^2`$ gives a density in $`e>0`$
proportional to $`\exp[-e-te^2/2-z^2x/2]`$. Thin a unit
exponential twice. Otherwise use an inverse Gaussian of mean
$`1/z`$ and shape one truncated above at `t`.

**Step 4.** Compare `level` uniform under the first term to the alternating
partial sums. Odd partial sums bound below and even ones above.
Accept below a lower bound and restart above an upper bound.

## What must not change

The tilt cancels from the comparison. Divide the accepted draw by four.

## Decisions

None recorded

## Checks

* `tests/testthat/test-latent-rows.R`
