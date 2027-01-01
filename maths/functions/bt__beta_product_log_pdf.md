<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Convolution of negative log beta shares

Implements [`bt_beta_product_log_pdf()`](bt_beta_product_log_pdf.md) for both choices of units.

| | |
| --- | --- |
| Function | `bt::beta_product_log_pdf()` in [src/bt_allocation_conv.h](../../src/bt_allocation_conv.h) |
| Refers to | [`bt_beta_product_log_pdf()`](bt_beta_product_log_pdf.md) |
| Referred to by | [`bt_beta_product_log_pdf()`](bt_beta_product_log_pdf.md) |
| Name also occurs in | `src/api.cpp`, `src/bt_allocation_conv.h` |

## Model and estimand of the product of independent beta variables

Let $`X_j`$ be independent with density
$`x^{a_j-1}(1-x)^{b_j-1}/B(a_j,b_j)`$ on the unit interval.
Find the log density of $`U=\prod_j X_j`$, or of
$`S=\sum_j(-\log X_j)`$ for `neg_log_input`.

## Derivation

**Step 1.** `reduce_beta_factors()` uses the moments

```math
E[X_j^k]=\frac{\Gamma(a_j+k)\Gamma(a_j+b_j)}{\Gamma(a_j)\Gamma(a_j+b_j+k)}.
```

If $`a_i=a_j+b_j`$, multiplication cancels gamma factors,
giving all moments of a beta with shapes $`a_j,b_i+b_j`$.
Moments determine the law on the unit interval. The code treats
differences within $`10^{-12}\max(1,a_i,a_j+b_j)`$ as equality.

**Step 2.** Put $`x=e^{-s}`$. The Jacobian $`e^{-s}`$ gives
$`g_j(s)=e^{-a_j s}(1-e^{-s})^{b_j-1}/B(a_j,b_j)`$.
This solves one factor. For equal $`a_j=a`$ and all $`b_j=1`$
the sum of $`d`$ exponentials has density
$`a^d s^{d-1}e^{-as}/\Gamma(d)`$. After reduction this shortcut
uses $`a=a_1`$ when every $`|a_j-a_1|\le 10^{-12}\max(1,a_1)`$
and $`|b_j-1|\le 10^{-13}`$.

**Step 3.** Factor out `alpha_min` $`m`$ and the singular power.
`log_base` returns the logarithm of

```math
\phi_j(s)=\frac{e^{-(a_j-m)s}}{B(a_j,b_j)}\left(\frac{1-e^{-s}}s\right)^{b_j-1}.
```

Thus $`g_j(s)=e^{-ms}s^{b_j-1}\phi_j(s)`$.

**Step 4.** Suppose the partial sum has this form with power parameter
$`a`$ (`B_prev`) and remainder $`\phi_L`$. Add a factor with
parameter $`b`$ and remainder $`\phi_R`$. Set the partial
sum to $`sw`$ in the convolution. Its differential $`s\,dw`$
leaves power $`a+b-1`$ and `convolve_log` takes the log of
$`\int_0^1 w^{a-1}(1-w)^{b-1}\phi_L(sw)\phi_R(s(1-w))\,dw`$.
At zero the integral is $`B(a,b)\phi_L(0)\phi_R(0)`$.

**Step 5.** For $`a<1`$, set $`w=u^{1/a}/2`$ on the left half, giving
$`w^{a-1}dw=2^{-a}du/a`$. For $`b<1`$, use the same map for
$`1-w`$ with $`b`$. Subtract `shift` near the mode, integrate
exponentials with `gk15_adaptive()`, restore `shift` on the log scale
and combine halves by log addition. For each scaled integral
$`I`$, the summed error estimate must be at most
$`\max(\mathrm{abs\_tol},\mathrm{rel\_tol})|I|+10^{-300}`$.

**Step 6.** `LogPhiSpline` interpolates log remainders between convolutions and
for large batches. On each panel use degree 24 Chebyshev polynomials,
cosine coefficients with half endpoint weights and Clenshaw evaluation.
Restore the common factors with `B_total` $`B_*=\sum_j b_j`$.

```math
\log f_S(s)=-ms+(B_*-1)\log s+\mathrm{lp},\qquad \log f_U(e^{-s})=\log f_S(s)+s.
```

## What must not change

Use the beta normalizer at every step. Only the original product density needs the final inverse Jacobian.

## Decisions

None recorded

## Checks

* `maths/checks/contrast-identities.wl`
* `tests/testthat/test-maths-hypotheses.R`
* `tests/testthat/test-astra-final-fixes.R`
