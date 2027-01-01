<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Density of an observation given the others with the same effect

Compiled integrals of `bt_deleted_loglik()` over the effect of a deleted observation.

| | |
| --- | --- |
| Function | `bt_deleted_loglik()` in [R/deleted-loglik.R](../../R/deleted-loglik.R) |
| Refers to | [`bt_averaged_loglik()`](bt_averaged_loglik.md) |
| Referred to by | none |
| Name also occurs in | `src/deleted_rows.h`, `src/row-families.cpp` |

## Model and estimand of a deleted observation

At each draw the location of row $`j`$ is $`c_j+M_jz`$ with one effect $`z\sim N(0,1)`$ of all rows. With the densities
$`f_j`$ of the rows given their locations, the score of row $`i`$ is

```math
\log p(y_i\mid y_{-i})=\log\int\varphi(z)\prod_jf_j\,dz-\log\int\varphi(z)\prod_{j\ne i}f_j\,dz.
```

## Derivation

1. `bt_deleted_rows` evaluates both integrands at the same nodes $`a+kh`$ of the trapezoidal rule. The second sum leaves out
   the term of row $`i`$. Terms of $`\log f_i`$ without $`z`$ cancel except in row $`i`$, and `rest()` adds them.
2. Newton steps from `start`, each at most three prior SDs and halved until the integrand does not decrease, give a
   node $`a`$ near a maximum of the first log integrand. Its curvature there is $`-P`$, and $`P`$ is at least one.
   The step is $`h=\min\{.84P^{-1/2},.7/\max_j(|M_j|/s_j)\}`$, as in [`bt_averaged_loglik()`](bt_averaged_loglik.md).
   Here $`s_j`$ is the unit in which $`f_j`$ changes with its location: the scale $`\sigma`$ of Student errors,
   $`1/\mathrm{disc}`$ of ordered categories, $`\sqrt{y/\mathrm{shape}}`$ of an inverse Gaussian response if it is below
   one, and one for most log or logit links. With $`N`$ trials in total, $`\{1-\exp(-e^x)\}^N`$ changes within
   $`1/\log N`$, and $`\Phi(x)^N`$ within $`1/\sqrt{2\log N}`$.
3. A product of densities without a concave logarithm can have several modes. Each lies between zero and the values of
   $`z`$ at which single rows peak, and the nodes cover all of these within ten prior SDs. For Student errors $`P`$ is at least
   $`1+\sum_jM_j^2/s_j^2`$, because another mode can be narrower than the one of step 2. The slope of a Student log density
   in $`z`$ is at most $`(\nu_j+1)|M_j|/(2\sigma_j\sqrt{\nu_j})`$. Nodes at which this bound keeps every integrand below
   $`e^{-20}`$ of its maximum are left out.
4. Nodes are added on each side until every integrand decreases and is below $`e^{-20}`$ of its maximum.
5. The weights of `nodes` are the normalized second integrand, so that they average functions of $`z`$ over
   $`p(z\mid y_{-i})`$. With a log link the square of the mean is proportional to $`e^{2M_iz}`$, and the variance
   of an inverse Gaussian response to $`e^{3M_iz}`$. The rule of step 4 also applies to the product with the second integrand.
6. With $`\eta=c_j+M_jz`$, the log densities of Poisson, logit, negative binomial, gamma, inverse Gaussian and cumulative logit
   rows are $`a_j\eta-\sum_kw_{jk}g_{jk}(e^{p_{jk}+q_{jk}\eta})`$ and a constant, with $`g(u)=u`$ or $`\log(1+u)`$. Each exponential
   changes by a constant factor between nodes, and logarithms with weight one are the logarithm of a product. Student rows have
   $`-w_j\log(1+r_j^2)`$ with $`r_j`$ linear in $`z`$.

## What must not change

Both integrals use the same nodes, and the placement of the nodes has no effect on the target.

## Decisions

`2027-01-01-loo-averages-over-effects`

## Checks

`tests/testthat/test-deleted-loglik.R`
