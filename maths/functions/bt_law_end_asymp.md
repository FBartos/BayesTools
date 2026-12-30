<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Leading density at a support end

Supplies one-sided coefficients to [`.convolve_pair()`](dot-convolve_pair.md).

| | |
| --- | --- |
| Function | `bt_law_end_asymp()` in [R/linear-exact.R](../../R/linear-exact.R) |
| Refers to | [`.convolve_pair()`](dot-convolve_pair.md) |
| Referred to by | [`.convolve_pair()`](dot-convolve_pair.md) |
| Name also occurs in | none |

## Model and estimand of the boundary power

At a finite end $`e`$ approach from inside by distance $`d`$.
Find `order` $`a`$ and `log_c` $`\log C`$ such that the
normalized density is asymptotic to $`Cd^{a-1}`$.

## Derivation

**Step 1.** Write $`M`$ (log stored in `ctx$log_mass`) for retained probability.
At zero, a beta density with shapes $`a,b`$ loses the factor
$`(1-d)^{b-1}\to1`$, leaving $`C=1/[M B(a,b)]`$.
Exchange shapes at one. For gamma shape $`a`$, rate $`r`$,
$`e^{-rd}\to1`$ leaves $`C=r^a/[M\Gamma(a)]`$.

**Step 2.** At the location of a moment prior put $`k=r+1/2`$ for moment
order $`r`$. Removing the Gaussian exponential leaves

```math
a=2r+1,\qquad C=[M(2\tau)^k\Gamma(k)]^{-1}.
```

**Step 3.** At a positive finite regular height use order one and that height.
`.conv_end_asymp()` returns infinite order and negative infinite
log coefficient for an infinite end or an unhandled nonfinite log height.

## What must not change

Keep the truncation probability and distinguish the two ends.

## Decisions

None recorded

## Checks

* `tests/testthat/test-phase-ab-contracts.R`
