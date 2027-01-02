<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Rounding error of a design matrix

Bounds the rounding error of each entry, to tell which rows are linearly dependent.

| | |
| --- | --- |
| Function | `bt_design_rounding()` in [R/design.R](../../R/design.R) |
| Refers to | [`bt_design()`](bt_design.md) |
| Referred to by | none |
| Name also occurs in | none |

## Model and estimand of the rounding error

Entry $`(i,j)`$ of the matrix is a product $`\prod_va_v`$ over the predictors $`v`$ of its term. The result is a bound $`E_{ij}`$ of its
distance from the product for exact values of the predictors. The means and SDs of [`bt_design()`](bt_design.md) are constants of the design and have no error.

## Derivation

**Step 1.** Let $`\epsilon=2^{-52}`$. A numeric predictor enters as $`a=(x-\bar x)/s`$. The subtraction and the division are wrong by at most $`\epsilon|a|`$. A value such
as .1 is not a number of the computer and is itself rounded, which adds $`\epsilon|x|/s`$. Whole numbers are exact. The bound is

```math
e=2\epsilon|a|+4\epsilon|x|/s,
```

without the first part if $`\bar x=0`$ and $`s=1`$, and without the second part for whole numbers. The larger constants allow for values that were computed.

**Step 2.** The columns of a call with several operations, such as `poly(x, 2)`, get $`16\epsilon\max_i|x_i|/s`$ in place of $`4\epsilon|x|/s`$.

**Step 3.** Whole numbers in a contrast matrix are exact. Other contrasts have $`e=2\epsilon|a|`$.

**Step 4.** A product has the bound $`E\leftarrow E|a|+|A|e+Ee+\epsilon|Aa|`$, where $`A`$ is the product so far. The last part is left out if $`A`$ and $`a`$ are whole.

## What must not change

An entry without an error must have the bound zero, so that no difference between rows is lost because it is small.

## Checks

`tests/testthat/test-design.R`
