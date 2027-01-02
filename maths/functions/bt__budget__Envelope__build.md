<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Piecewise exponential proposal for a length

Builds the independence proposal used by `refresh()` and `refresh_half()`.

| | |
| --- | --- |
| Function | `bt::budget::Envelope::build()` in [src/budget_sweep.h](../../src/budget_sweep.h) |
| Refers to | [`bt::budget::conditional()`](bt__budget__conditional.md) |
| Referred to by | [`bt::budget::refresh_closed()`](bt__budget__refresh_closed.md), [`bt::budget::update_fixed()`](bt__budget__update_fixed.md), [`bt_budget_chain()`](bt_budget_chain.md) |
| Name also occurs in | `bt_bridge()`, `bt_original_design()`, `src/bt_allocation_conv.h`, `src/budget-sweep.cpp`, `src/budget_sweep.h`, `src/effect-moves.cpp`, `src/gaussian-nodes.cpp`, `src/gaussian_reduced.h`, `src/mode-jumps.cpp`, `src/reduced-sampler.cpp` |

## Model and estimand of the length proposal

For the log target $`G(y)`$ of [`budget::conditional()`](bt__budget__conditional.md), preserve
$`e^{G(y)}/\int e^{G(v)}\,dv`$. Approximate its log by chords with
exponential tails. This is a Metropolis proposal. No upper bound on
the target is needed.

## Derivation

**Step 1.** Choose knots using target scales and local curvature. Subtract the
highest log value `top` and floor the knot heights at $`-600`$.
Write $`H`$ for the linear interpolant plus `top`. Extend it
with slopes `left` positive and `right` negative. Prior slopes at
minus infinity include only zero offsets and at plus infinity all
powers. A Gaussian upper tail uses the endpoint derivative.

**Step 2.** A segment of width $`w`$ starting at shifted height $`h`$ with
rise $`d`$ integrates to $`w e^h(e^d-1)/d`$. A tail integrates to
its endpoint density divided by the absolute slope. Thus `log_mass`
is `top` plus the log sum. Select by cumulative mass and invert at
fraction $`u`$ within the segment to get distance

```math
w\log(1+u(e^d-1))/d.
```

For $`|d|<10^{-8}`$ use $`1+d/2`$ in the integral and the flat
limit $`wu`$ in the inverse. Invert tails by log probabilities.

**Step 3.** For proposal $`z`$, accept with probability

```math
\min\{1,\exp[G(z)-H(z)-G(y)+H(y)]\}.
```

This makes the forward and reverse probability flows equal for the
ideal proposal. Rejection retains $`y`$.

## What must not change

Use the same shifted heights and tails for drawing and scoring.
Only a within-proposal ratio cancels the normalizer.

## Decisions

None recorded

## Checks

* `tests/testthat/test-gaussian-sampler.R`
* `tests/testthat/test-maths-budget-gates.R`
