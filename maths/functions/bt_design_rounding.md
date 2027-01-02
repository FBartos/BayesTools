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

**Step 1.** Let $`\epsilon=2^{-52}`$, twice the relative error of one operation. A numeric predictor enters as $`a=(x-\bar x)/s`$. The subtraction and the division are wrong by at most $`\epsilon|a|`$. A value such
as .1 is not a number of the computer and is itself rounded. Its error is taken as $`d=4\epsilon|x|`$, which allows for values that were computed by a few operations. Whole numbers are exact. The bound is

```math
e=\epsilon|a|+d/s,
```

without the first part if $`\bar x=0`$ and $`s=1`$.

**Step 2.** For a predictor written as a call, `.transform_error()` follows the errors $`d`$ of the data through its operations. With $`v`$ the result of values $`a,b`$ with errors $`d_a,d_b`$,

```math
a\pm b:\ d_a+d_b,\qquad ab:\ |a|d_b+|b|d_a+d_ad_b,\qquad a/b:\ (d_a+|v|d_b)/(|b|-d_b),
```

each plus $`\epsilon|v|`$. The remainder $`a-b\lfloor a/b\rfloor`$ has $`d_a+|\lfloor a/b\rfloor|d_b`$, because its step is the one of the values. Rounded values and numbers in the call have $`\epsilon|v|`$. Other functions have the change of $`v`$ if their arguments move by their errors, plus $`2\epsilon|v|`$, or $`16\epsilon\max_i|v_i|`$ for the columns of a polynomial or spline
basis. Thus `I(year - 2000)` has the error of the year, and `I(time^3)` a small one where the time is small. Whole results of exact values are exact, each row on its own. Values that do not exist
in a branch of `ifelse()` that a row does not select have no error.

**Step 3.** Whole numbers in a contrast matrix are exact. Other contrasts have $`e=2\epsilon|a|`$.

**Step 4.** A product has the bound $`E\leftarrow E|a|+|A|e+Ee+\epsilon|Aa|`$, where $`A`$ is the product so far. The last part is left out if $`A`$ and $`a`$ are whole.
Columns that are centered afterwards have $`\epsilon`$ times the centered entry in addition.

## What must not change

An entry without an error must have the bound zero, so that no difference between rows is lost because it is small. A predictor that was computed before, such as a column with
`year - 2000` of fractional years, has a larger error than its values show.
The bound of a function with steps, such as `%%`, must not contain the height of a step. A bound of this size would remove a real difference between rows.

## Checks

`tests/testthat/test-design.R`
