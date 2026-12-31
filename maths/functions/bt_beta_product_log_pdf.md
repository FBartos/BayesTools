<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Log densities of nested beta shares

Calls [`beta_product_log_pdf()`](bt__beta_product_log_pdf.md) for independent allocation fractions.

| | |
| --- | --- |
| Function | `bt_beta_product_log_pdf()` in [R/native-kernels.R](../../R/native-kernels.R) |
| Refers to | [`bt::beta_product_log_pdf()`](bt__beta_product_log_pdf.md) |
| Referred to by | [`bt::beta_product_log_pdf()`](bt__beta_product_log_pdf.md) |
| Name also occurs in | `src/bt_allocation_conv.h` |

## Model and estimand of a beta product

For independent $`X_j\sim\mathrm{Beta}(a_j,b_j)`$, return the log
density of $`U=\prod_j X_j`$ or of $`S=-\log U`$.

## Derivation

1. [`beta_product_log_pdf()`](bt__beta_product_log_pdf.md) convolves the densities of $`-\log X_j`$
   to obtain $`f_S`$. With `log_scale` true, `u` already contains
   values of $`S`$.
2. Otherwise $`|ds/du|=1/u`$ gives
   $`\log f_U(u)=\log f_S(-\log u)-\log u`$.

## What must not change

Change the density and the argument together. Both modes return logs.

## Decisions

None recorded

## Checks

* `tests/testthat/test-astra-final-fixes.R`
* `tests/testthat/test-maths-hypotheses.R`
