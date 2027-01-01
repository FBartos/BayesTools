<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Unit-rate Gamma draws on the log scale

Draws amounts and Beta ratios for [`orbit_proposal()`](bt__orbit_proposal.md).

| | |
| --- | --- |
| Function | `bt::orbit_detail::log_gamma()` in [src/orbit.h](../../src/orbit.h) |
| Refers to | [`bt::orbit_proposal()`](bt__orbit_proposal.md) |
| Referred to by | [`bt::orbit_proposal()`](bt__orbit_proposal.md) |
| Name also occurs in | `src/budget_sweep.h`, `src/gaussian-nodes.cpp`, `src/latent_rows.h`, `src/log_gamma_mixture.h`, `src/orbit.h` |

## Model and estimand of a log amount

For `shape` $`k>0`$, draw $`\log X`$ where $`X`$ has density
$`x^{k-1}e^{-x}/\Gamma(k)`$ for $`x>0`$.

## Derivation

**Step 1.** Use $`h=k`$ for $`k\ge1`$ and $`h=k+1`$ otherwise. In the
Marsaglia and Tsang rejection sampler let $`d=h-1/3`$,
$`v=1+z/(3\sqrt d)>0`$, $`t=3\log v`$ and $`x=dv^3`$.
The Jacobian $`\sqrt d\,v^2`$ gives transformed Gamma density
$`d^{h-1/2}\exp[d(t-e^t)]/\Gamma(h)`$.

**Step 2.** Divide by the standard normal density and normalize the ratio
by its value at zero. The log ratio is `threshold`

```math
z^2/2+d(t-e^t+1).
```

Its derivative in $`v`$ is $`-3d(v-1)^3/v`$, so zero in $`z`$
is the maximum. Accept if minus an independent unit exponential
is below this bound. The accepted log amount is $`\log d+t`$.

**Step 3.** For $`k<1`$ multiply by an independent $`\mathrm{Beta}(k,1)`$
variable $`U^{1/k}`$. Gamma splitting gives shape $`k`$, hence
subtract one unit exponential divided by $`k`$ on the log scale.

## What must not change

Reject nonpositive cube roots. Exhausting the attempts signals
failure without putting mass at a positive floor.

## Decisions

None recorded

## Checks

* `tests/testthat/test-orbit.R`
