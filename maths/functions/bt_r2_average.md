<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Average conditional laws over paired share draws

Integrates the total analytically when [`bt_r2_law()`](bt_r2_law.md) simulates dependent shares.

| | |
| --- | --- |
| Function | `bt_r2_average()` in [R/r2-law.R](../../R/r2-law.R) |
| Refers to | [`bt_r2_law()`](bt_r2_law.md) |
| Referred to by | [`bt_r2_law()`](bt_r2_law.md), [`bt_r2_probability()`](bt_r2_probability.md) |
| Name also occurs in | `bt_r2_law()` |

## Model and estimand of the law averaged over allocations

Let $`(B_i,S_i)`$ be independent draws of paired selected and retained
shares of the original allocation with $`B_i\le S_i`$, and $`S_i=1`$
when absent. For an independent total $`r`$ average the conditional
laws of $`c\sqrt{B_i r/(1-r)}`$ or $`B_i r/[1-r(1-S_i)]`$.

## Derivation

**Step 1.** For positive threshold $`q`$ and positive $`B`$, invert the SD with
$`v=(q/c)^2`$ or the explained fraction with $`d=1-S`$:

```math
r_D=\frac{v}{v+B},\quad r_D'=\frac{2r_D B}{q(v+B)},\qquad r_H=\frac q{B+qd},\quad r_H'=\frac B{(B+qd)^2}.
```

**Step 2.** Evaluate the total CDF at the inverse, capped at one. Multiply
its density by `slope` inside the range. A zero share contributes
a point at zero. With fixed total count the three sides directly,
treating differences within $`10^{-12}|q|`$ as equality.

**Step 3.** Average over all $`n`$ draws. For conditional densities $`f_i`$ the
estimated standard error is

```math
\sqrt{\frac{\sum_i(f_i-\bar f)^2}{n(n-1)}}.
```

`spread` includes zeros for closed draws. The SD density limit
at zero is left missing when there are positive shares.

## What must not change

Keep selected and retained draws paired. A fixed total gives empirical
probabilities without a smoothed density or density error.

## Decisions

None recorded

## Checks

* `tests/testthat/test-r2-law.R`
* `tests/testthat/test-maths-allocation.R`
