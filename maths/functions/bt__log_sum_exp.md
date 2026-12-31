<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Sum of masses on the log scale

Combines log contributions. The allocation convolution uses the
two-term form `logaddexp()`.

| | |
| --- | --- |
| Function | `bt::log_sum_exp()` in [inst/include/BayesTools_cpp20.hpp](../../inst/include/BayesTools_cpp20.hpp) |
| Refers to | none |
| Referred to by | none |
| Name also occurs in | `inst/include/BayesTools_cpp20.hpp` |

## Model and estimand of a log sum

For finite log masses $`x_i`$ or $`-\infty`$ for zero, compute
$`\log\sum_i e^{x_i}`$. This uses the ordinary sum and natural
logarithm (base R `sum` and `log`), with no probability normalization.

## Derivation

**Step 1.** Set `hi` to $`h=\max_i x_i`$. Factor out $`e^h`$ to give

```math
h+\log\sum_i e^{x_i-h}.
```

**Step 2.** For two masses `a` and `b`, one scaled term is one, so add
$`\log(1+\exp(-|a-b|))`$ to the larger log mass using `log1p`.

## What must not change

* The empty or all-zero sum has log mass $`-\infty`$.
  Remove zero terms before subtracting infinities.

## Decisions

None recorded

## Checks

* Exact: `maths/checks/gaussian-scores.wl`
* Numerical: `maths/checks/gaussian-helpers.cpp`
