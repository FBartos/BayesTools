<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Integration over shared normal effects

Averages a likelihood supplied by a package at values of the effects.

| | |
| --- | --- |
| Function | `bt_averaged_loglik()` in [R/averaged-loglik.R](../../R/averaged-loglik.R) |
| Refers to | [`bt_effect_law()`](bt_effect_law.md) |
| Referred to by | [`bt_deleted_loglik()`](bt_deleted_loglik.md), [`bt_effect_law()`](bt_effect_law.md), [`bt_effect_loglik()`](bt_effect_loglik.md), [`bt_normal_effects()`](bt_normal_effects.md) |
| Name also occurs in | `src/effect-law.cpp` |

## Model and estimand of the averages

At each draw let $`z\sim N(0,I_r)`$ and let $`l_s(z)`$ be the log likelihoods of `log_lik`. The target is

```math
I_s=\log\int\varphi_r(z)\,e^{l_s(z)}\,dz.
```

## Derivation

**Step 1.** The Gaussian working model $`r_i=w_i^\top z+\epsilon_i`$ with $`\epsilon_i\sim N(0,1)`$ and powers $`p_i`$ gives

```math
P=I+\sum_i p_iw_iw_i^\top,\qquad c=P^{-1}\sum_i p_iw_ir_i.
```

It only places the nodes.

**Step 2.** One effect: the trapezoidal rule with nodes $`c+kh`$. For an integrand analytic in a strip of half width $`d`$ its
error is of order $`e^{-2\pi d/h}`$, and for a normal factor of SD $`\sigma`$ of order
$`e^{-2\pi^2\sigma^2/h^2}`$. Normal probabilities of row $`i`$ change on the scale $`1/|w_i|`$. Therefore

```math
h=\min\{.84P^{-1/2},.7/\max_i|w_i|\}.
```

`.line_sums()` adds nodes on each side until every integrand decreases and is below $`e^{-20}`$ of its maximum. Further peaks beyond a deeper
valley would be missed. With `search` `.line_peaks()` first evaluates the integrand over $`\pm6.5`$ and
6.5 SDs plus one around each working law at the distance $`1/\max_i|w_i|`$, or the smallest SD of a law, and farther while the likelihood increases outward by more than $`|z|/10`$ per unit of $`z`$. More than 50,000
steps beyond this range are an error of class `bt_quadrature_unavailable`. It
refines every largest value between two others. The nodes extend to all peaks within
$`e^{-20}`$ of the largest, and $`h`$ is at most .84 times the distance at which the narrowest of them is lower by one half.
The even and the odd nodes are two rules with the step $`2h`$. `.line_average()` halves $`h`$ while the logarithms of the two sums
differ by more than .01, at most 12 times, and half of this difference is the returned error. The two rules can agree by chance if the step is
wider than the peaks of the likelihood. Therefore the rows have to contain the scale of the narrowest observation, and after a search the rules have to
agree for two steps in a row.

**Step 3.** Several effects: $`w_i^\top z`$ depends on the projection of $`z`$ on the span of the rows. `.effect_basis()` has its
orthonormal basis $`B`$ at each draw, and the other directions integrate to one. It eliminates the rows with the largest remaining entry as the pivot and a bound of the
rounding error of every entry (`bt::echelon_rows()` in C++). Only an entry within its bound is zero, so that no direction is lost because it is small. A row whose rest is below
$`10^{-13}`$ of its length after the rotation to orthonormal directions has no direction of its own (`bt::append_orthonormal()`). Draws with one
direction use step 2 also if others have more. With nodes $`u_t`$ of the standard normal and
$`z=c+Lu`$, where $`LL^\top=P^{-1}`$ at first, `.lattice_average()` averages importance ratios.
The nodes come from a mixture of normal laws $`q_m=N(c_m,s_m^2L_mL_m^\top)`$ with shares $`\pi_m`$ of the nodes, and the ratios use its density,

```math
e^{l_s(z_t)}\varphi(z_t)\Big/\sum_m\pi_mq_m(z_t).
```

The working model of each column of `weights` has $`n`$ nodes, at first 64 for one column. Its copy with $`s^2=1+3/\sqrt r`$ has $`n/4`$, because
likelihoods with publication weights can have wider tails, and the averages would then be too small by more than their standard error shows.
The variance of the log ratio of these two laws does not grow with $`r`$. The distribution $`N(0,I)`$ of the effects also has $`n/4`$ nodes, so
that the ratios stay bounded for a bounded likelihood. The probabilities of $`u_t`$ are the fractional parts of $`t\sqrt{p_j}`$ with primes $`p_j`$,
with an irregular shift for each draw, law and number of nodes (`.lattice_shift()`), so that the errors average out over draws. Every node
$`c+sLu`$ comes with $`c-sLu`$, which cancels the odd terms around the center of a law.
The densities $`q_m`$ have integral one. `.lattice_controls()` regresses the ratios on $`q_m(z_t)/\sum_l\pi_lq_l(z_t)-1`$, which have
mean zero, so that the average of a normal likelihood with the law $`q_m`$ is exact up to the ridge $`10^{-8}`$ of the regression. The values without the regression are used if their error is smaller
or if the regression removes more than 90 percent of the average.
Eight interleaved parts of the nodes give the standard error. Draws with an error above .03 get 256, 1024, 2048 and 4096 nodes.
The parts cannot show a region that all nodes miss. If the trace of $`P^{-1}`$ is above 1.5, the working model leaves several effects
near their distribution, and the first nodes are 512. They are 1024 if it leaves the location of a row without a power more than 1.5 of its units wide.
Such a row stands for a deleted estimate that is published with others, and its publication probability can change within a small part of this width.
Before that, a law with few effective nodes gets the weighted moments of the nodes for its likelihood.
Many nodes do not replace a law in a rare region that holds a relevant part of the average. Columns of `weights` beyond the likelihoods add such laws
$`q_m`$, one for each further function in the `ratio` of [`bt_effect_law()`](bt_effect_law.md). Their mass is about $`e^{l_s(c_m)}\varphi(c_m)|L_m|`$. A law with less than
$`e^{-10}`$ of the largest mass in every column adds no nodes at this draw, which changes the nodes but not the average. Laws of a draw that are nearly equal (`.same_law()`)
count once. With further laws all components have $`n`$ nodes and the limit of the error is .015, because the edges between the regions are steep.

**Step 4.** With `search` `.further_peaks()` looks along lines through the center of the first law, at the distance of the scale of the rows
without a power: along the directions of the effects and the principal axes of the covariance of this law. `.climb()` follows each peak that is less than 50 log units below the center to its top with Newton steps, whose slopes and curvatures are differences of the likelihood. The normal law at the top,
with a precision of at least one in every direction, is a further law $`q_m`$ of this draw unless another law with nodes covers it (its center is within one SD, and it is less than three times as wide in
every direction) or its mass is below $`e^{-8}`$ of the one of the first law.
Lines through each new peak are searched in the same way until there are no others. More than 64 peaks at a draw are an error of class `bt_quadrature_unavailable`.
A peak that none of these lines meets is not found.

## What must not change

All columns of `log_lik` use the same nodes. Each column with its own column of `weights` has its own law in the mixture, because the likelihood without some rows can be
much wider. The nodes never use or change the random number generator of the session.

## Decisions

`2027-01-01-loo-averages-over-effects`

## Checks

`tests/testthat/test-averaged-loglik.R`
