<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Correction of a quadratic proposal

`excess` gives the log weight used by `approximate_update`.

| | |
| --- | --- |
| Function | `bt::rows::Approximation::excess()` in [src/row_updates.h](../../src/row_updates.h) |
| Refers to | [`bt::rows::Approximation::fit()`](bt__rows__Approximation__fit.md), [`bt::rows::Conditional::sum()`](bt__rows__Conditional__sum.md) |
| Referred to by | [`bt::rows::Approximation::fit()`](bt__rows__Approximation__fit.md), [`bt::rows::Effects::center()`](bt__rows__Effects__center.md), [`bt::rows::Effects::update()`](bt__rows__Effects__update.md) |
| Name also occurs in | `src/latent_rows.h`, `src/reduced-sampler.cpp`, `src/row_updates.h` |

## Model and estimand of the corrected predictor sweep

Write $`a`$ for the state, $`p(a)`$ for its prior including
innovations, and $`x`$ for its predictor. Preserve
$`\pi(a)\propto p(a)e^{\ell(x)}`$ with [`Conditional::sum()`](bt__rows__Conditional__sum.md) giving
$`\ell`$. [`Approximation::fit()`](bt__rows__Approximation__fit.md) supplies a frozen proposal score
$`F(x)=\sum_i(k_i x_i-w_i x_i^2/2)`$.

## Derivation

**Step 1.** Ordinarily set $`B=F`$. For normalized log scales allow an
auxiliary shift $`c`$. With `pull` $`R=\sum_i(k_i-w_i x_i)`$
and `weight` $`W=\sum_i w_i`$, complete the square.

```math
F(x+c)=F(x)+cR-Wc^2/2,\quad B(x)=\log\int e^{F(x+c)}dc=F(x)+R^2/(2W)+\tfrac12\log(2\pi/W).
```

**Step 2.** `linear` draws $`c\mid x\sim N(R/W,1/W)`$ and returns
$`k_i-w_i c`$. Given this shift the sweep mixes forward and
reverse orders equally. Integrating out the shift thus gives a
proposal $`K`$ reversible for $`\tilde\pi(a)\propto p(a)e^{B(x)}`$.
When effects are integrated, a fresh conditional draw after a
reversible marginal move restores joint reversibility.

**Step 3.** For proposal $`a'`$ with predictor $`x'`$, detailed balance gives

```math
\frac{\pi(a')K(a',a)}{\pi(a)K(a,a')}=\frac{\pi(a')\tilde\pi(a)}{\pi(a)\tilde\pi(a')}=\exp\{[\ell-B](x')-[\ell-B](x)\}.
```

Accept with this ratio capped at one. `excess` drops the constant
in $`B`$. The prior cancels even with a non-Gaussian coefficient.

## What must not change

Use the same fitted rows both ways. Correct against the integrated
quadratic when `linear` draws a level.

## Decisions

None recorded

## Checks

* `tests/testthat/test-rows.R`
* `tests/testthat/test-r2-sampler.R`
* `tests/testthat/test-maths-row-gates.R`
* `maths/checks/row-proposals.wl`
