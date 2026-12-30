<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Poisson process representation of a count

Supplies the Poisson step of [`bt::reduced::RowLaw::draw()`](bt__reduced__RowLaw__draw.md).

| | |
| --- | --- |
| Function | `bt::reduced::RowLaw::arrivals()` in [src/latent_rows.h](../../src/latent_rows.h) |
| Refers to | [`bt::log_gamma::Mixture::draw()`](bt__log_gamma__Mixture__draw.md), [`bt::reduced::RowLaw::draw()`](bt__reduced__RowLaw__draw.md) |
| Referred to by | [`bt::log_gamma::Mixture::draw()`](bt__log_gamma__Mixture__draw.md), [`bt::reduced::RowLaw::draw()`](bt__reduced__RowLaw__draw.md) |
| Name also occurs in | `src/latent_rows.h`, `src/log_gamma_mixture.h` |

## Model and estimand of the arrival time update

For observed count $`y`$ and log mean $`x+r`$ (`rate` is
$`r`$), target the conditional Gaussian coefficients of the
Poisson kernel $`\exp[y(x+r)-e^{x+r}]`$. Use `parts` $`m`$
independent processes of rate $`\lambda=e^{x+r}/m`$, each with
artificial count `count` $`c`$ by time one. The arrival errors
are approximated by [`bt::log_gamma::Mixture::draw()`](bt__log_gamma__Mixture__draw.md).

## Derivation

**Step 1.** The product mass is $`e^{-m\lambda}\lambda^{mc}/(c!)^m`$.
Its ratio to the desired mass is
$`y!\exp[(mc-y)(x+r)]/[m^{mc}(c!)^m]`$. At fixed $`r,m,c`$,
restore the slope by starting `k` at $`y-mc`$.

**Step 2.** Before conditioning, the last time $`T_c`$ and following gap
$`D=T_{c+1}-T_c`$ are independent gamma variables of shapes
$`c,1`$ and rate $`\lambda`$. Condition on
$`T_c\le1<T_c+D`$. The maximum of $`c`$ uniforms gives
$`T_c=U^{1/c}`$. By memorylessness
$`D=1-T_c+E/\lambda`$, $`E\sim\mathrm{Exp}(1)`$.
For zero counts set $`T_0=0`$ and use only the gap.

**Step 3.** For each time or gap $`t`$, `value` $`=-\log t`$ has error
$`e=\mathrm{value}-x-\mathrm{shift}`$ with
`shift` $`=r-\log m`$. Given mixture component $`j`$, expand
$`-p_j(\mathrm{value}-x-\mathrm{shift}-\mu_j)^2/2`$.
Add precision $`p_j`$ to `w` and
$`p_j(\mathrm{value}-\mathrm{shift}-\mu_j)`$ to `k`.

**Step 4.** `cover` tries increasing $`m`$ and selects the smallest $`c`$
whose upper limit covers the high log mean minus $`\log m`$,
then checks the lower limit. For positive counts the interval is

```math
\log c+[-d,2.5]/\sqrt{c+1},\qquad d=4\ (c<6),\quad d=3.1\ (c\ge6).
```

Zero covers log means through $`\log 7`$. `margin` adds space
on the scale $`1/\sqrt{1+\exp(x+r)}`$. `prepare` covers supplied
predictors using the conditional mean of $`U`$ for mixed counts.
`at` covers the realized log mean. `settle` uses recent adaptation
windows with a limit of 100 parts. Later the range only expands.

## What must not change

Use the gap after the last arrival, including the time left until one.
Keep the linear correction even when the observed and artificial
counts differ greatly. The mixture score errors can accumulate across parts.

## Decisions

None recorded

## Checks

* `tests/testthat/test-latent-rows.R`
* `tests/testthat/test-latent-sampler.R`
* `maths/checks/row-identities.wl`
