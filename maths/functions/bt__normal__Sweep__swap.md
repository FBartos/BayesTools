<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Exchange of two inclusion units

Proposes a direct transition between models of equal gate count.

| | |
| --- | --- |
| Function | `bt::normal::Sweep::swap()` in [src/normal_sweep.h](../../src/normal_sweep.h) |
| Refers to | [`bt::normal::Sweep::gain()`](bt__normal__Sweep__gain.md) |
| Referred to by | [`bt::normal::Sweep::run()`](bt__normal__Sweep__run.md) |
| Name also occurs in | `src/effect-moves.cpp`, `src/gaussian-average.cpp`, `src/gaussian_joint.h`, `src/gaussian_reduced.h`, `src/group_quadrature.h`, `src/normal_sweep.h`, `src/orbit.h`, `src/reduced-sampler.cpp`, `src/row_families.h`, `src/samplers.cpp` |

## Model and estimand of an exchange

Given the scales and remaining units $`S`$, preserve the collapsed
posterior of [`Sweep::gain()`](bt__normal__Sweep__gain.md). Replace open unit `a` with closed unit
`b`. Write $`\pi_j`$ for the joint prior weight and $`M_j`$
for the integrated likelihood with $`j`$ added to $`S`$.

## Derivation

**Step 1.** With $`o`$ open and $`c`$ closed gated units, each proposal
has probability $`1/(oc)`$ in either direction.

**Step 2.** `exchange` supplies the log prior ratio of the two endpoints.
Subtract the gain of `a`, remove it and add the gain of `b`.
The common baseline likelihood cancels, giving

```math
\mathrm{change}=\log(\pi_b/\pi_a)+\log(M_b/M_a).
```

**Step 3.** Open `b` with probability $`\min(1,\exp(\mathrm{change}))`$.
On rejection reopen `a`.

## What must not change

The intermediate state can have zero prior mass. Never divide by it.
Unit sizes in columns need not match.

## Decisions

None recorded

## Checks

* `tests/testthat/test-gaussian-sampler.R`
