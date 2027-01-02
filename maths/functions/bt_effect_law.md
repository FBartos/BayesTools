<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Normal law of shared effects given a likelihood

Places the nodes of [`bt_averaged_loglik()`](bt_averaged_loglik.md) for several effects.

| | |
| --- | --- |
| Function | `bt_effect_law()` in [R/effect-law.R](../../R/effect-law.R) |
| Refers to | [`bt_averaged_loglik()`](bt_averaged_loglik.md) |
| Referred to by | [`bt_averaged_loglik()`](bt_averaged_loglik.md) |
| Name also occurs in | `.effect_sites()`, `src/effect-law.cpp`, `src/jags-target.cpp` |

## Model and estimand of the normal law

At each draw let $`z\sim N(0,I_r)`$. The rows have the locations $`x_j=m_j^\top z`$ and the joint log likelihood
$`l(x)=l_0(x)+f(x)`$. The normal part $`l_0`$ has independent rows $`r_i\sim N(w_i^\top z,1)`$ with powers $`p_i`$, and can be
empty. The result is a normal law $`N(c,P^{-1})`$ near the law of $`z`$ with density proportional to $`\varphi(z)e^{l(x)}`$.
It only places nodes and is not an estimate.

## Derivation

**Step 1.** Approximate $`f`$ by $`\sum_j(\nu_jx_j-\lambda_jx_j^2/2)`$. Then

```math
P=I+\sum_ip_iw_iw_i^\top+\sum_j\lambda_jm_jm_j^\top,\qquad Pc=\sum_ip_iw_ir_i+\sum_j\nu_jm_j,
```

and $`x_j`$ has the mean $`t_j=m_j^\top c`$ and variance $`v_j=m_j^\top P^{-1}m_j`$ (`bt_effect_law` in C++).

**Step 2.** Expectation propagation: replace the term of row $`j`$ by $`f`$ along $`x_j`$, with the other locations at their means, which is
`ratio(mean, step)`. Five Gauss-Hermite nodes of $`N(t_j,v_j)`$ give the mean $`t_j'`$ and variance $`v_j'`$ of this law. The new
term has the same moments,

```math
\lambda_j\leftarrow\lambda_j+1/v_j'-1/v_j,\qquad\nu_j\leftarrow\nu_j+t_j'/v_j'-t_j/v_j.
```

The five nodes have no moments of a law far from $`t_j`$. If $`|t_j'-t_j|>1.5\sqrt{v_j}`$ the term gets the slope and curvature of $`f`$ at $`t_j`$ instead,
which is a Newton step. All rows are updated at once until no mean $`t_j`$ moves by more than a tenth of its SD, at most `passes` times.
An update that moves a mean by more than $`1.5\max(2\sqrt{v_j},|m_j|)`$ is shortened by a common factor of all terms of the draw, at most 20 times, because the curvature of
counts far above the mean is much larger than at the mean.

**Step 3.** If $`P`$ is not positive definite the terms are halved, and dropped after three times.

**Step 4.** $`P-I=LL^\top`$ gives $`r`$ rows with the loadings $`L^\top`$ and the residuals $`L^{-1}Pc`$, for which
[`bt_averaged_loglik()`](bt_averaged_loglik.md) has the same $`P`$ and $`c`$. Pivots below $`10^{-4}`$ are replaced by that value, or by zero if the slope is zero too. $`v_j'/v_j`$ is at least .01, and
terms with $`v_j\le10^{-24}|m_j|^2`$ stay.
A replaced pivot has no exact meaning. All rows are projected on the directions that change a location at their draw (`.effect_basis()`).

**Step 5.** A likelihood can be flat along every $`x_j`$ at the means and still depend on them jointly, as a publication probability of the best of
several results. $`L`$ then lacks a direction. Therefore $`r`$ more rows with the power zero span all $`w_i`$ and $`m_j`$. If several effects
change a location, each has the length of the largest projection of a $`w_i`$ with the power zero, or one without such rows. For a single effect
it has the length of the largest projection of any $`w_i`$, and at least eight without rows with the power zero, which is a step of less than .09 SDs of the effect.

**Step 6.** The updates find one region. Further functions in `ratio` replace $`f`$ by others that are large only in another region, and each gives a law with its own rows and
column of powers.

**Step 7.** The law of $`z`$ has one peak if $`l(z)-|z|^2/2`$ is concave. Let $`d_j\ge0`$ be the largest second derivative of $`f`$ in $`x_j`$ that the slopes between neighboring nodes of any update show, less a margin of
$`10^{-6}(1+|f|)`$ for the rounding of $`f`$. With
the curvature of the normal part this is so if

```math
I+\sum_ip_iw_iw_i^\top-\sum_jd_jm_jm_j^\top
```

is positive definite. If it is not at any draw, or if a draw has a single effect, the result has `search = TRUE` for
[`bt_averaged_loglik()`](bt_averaged_loglik.md). A larger second derivative between the nodes, and mixed ones of two rows, are missed.

## What must not change

An average over the effects must not depend on this law apart from its numerical error. The law must not decide which effects are averaged.

## Decisions

`2027-01-01-loo-averages-over-effects`

## Checks

`tests/testthat/test-averaged-loglik.R`
