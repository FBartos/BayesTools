<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# One group given all other effects

Each group gets a Gaussian proposal followed by [`Effects::elliptical()`](bt__rows__Effects__elliptical.md).

| | |
| --- | --- |
| Function | `bt::rows::Effects::update()` in [src/row_updates.h](../../src/row_updates.h) |
| Refers to | [`bt::rows::Approximation::excess()`](bt__rows__Approximation__excess.md), [`bt::rows::Conditional::sum()`](bt__rows__Conditional__sum.md), [`bt::rows::Effects::elliptical()`](bt__rows__Effects__elliptical.md) |
| Referred to by | [`bt::rows::Effects::approximate()`](bt__rows__Effects__approximate.md), [`bt::rows::Effects::elliptical()`](bt__rows__Effects__elliptical.md) |
| Name also occurs in | `bt_gaussian_ordinate()`, `src/budget-sweep.cpp`, `src/budget_sweep.h`, `src/deleted_rows.h`, `src/effect-moves.cpp`, `src/gaussian-average.cpp`, `src/gaussian-nodes.cpp`, `src/gaussian_average.h`, `src/gaussian_joint.h`, `src/jags-console.cpp`, `src/jags-target.cpp`, `src/joint_gates.h`, `src/latent_rows.h`, `src/latent_shape.h`, `src/mode-jumps.cpp`, `src/normal_sweep.h`, `src/reduced-sampler.cpp`, `src/row-families.cpp`, `src/row_updates.h`, `src/samplers.cpp` |

## Model and estimand of a group innovation update

For one group let $`x=b+Vz`$ in its rows, with all other terms in
$`b`$. Preserve $`\pi(z)\propto\varphi(z)e^{\ell(x)}`$ where
$`\varphi`$ is standard normal and [`Conditional::sum()`](bt__rows__Conditional__sum.md) gives
the full score, including rows outside this group.

## Derivation

**Step 1.** `loading` forms each row $`v_i^\top=Z_i A`$ of `V`. Use the
auxiliary `level` $`c`$ from [`Approximation::excess()`](bt__rows__Approximation__excess.md), zero
for ordinary links. With $`W=\mathrm{diag}(w_i)`$ the proposal
log kernel is $`-z^\top z/2+F(b+Vz+c)`$ for the working rows.
Its precision and linear term are

```math
H=I+V^\top WV,\qquad h=V^\top[k-W(b+c)].
```

**Step 2.** `factor` overwrites `H` by $`L`$ with $`LL^\top=H`$.
`forward` and `backward` put the draw
$`L^{-\top}(L^{-1}h+\epsilon)`$ in `mean` for standard normal
$`\epsilon`$. This is the exact conditional for the working rows.

**Step 3.** Given $`c`$ the draw is independent of the old group. Averaging
over its conditional shift makes the proposal reversible for
$`\varphi(z)e^{B(x)}`$ as in [`Approximation::excess()`](bt__rows__Approximation__excess.md).
With `by` the increments from changed rows, `change` computes
$`\Delta\ell-\Delta B`$. For normalized scales use `rest`
$`=R`$, `pull` $`=\Delta R`$ and `weight` $`=T`$ over all rows.

```math
\Delta B=\sum_i[k_i-w_i(x_i'+x_i)/2](x_i'-x_i)+\Delta R(2R+\Delta R)/(2T).
```

## What must not change

Omit the last term only without the shift. Keep `eta`, `all` and
`rest` current through both moves before visiting the next group.

## Decisions

None recorded

## Checks

* `tests/testthat/test-rows.R`
* `tests/testthat/test-maths-row-gates.R`
* `maths/checks/row-proposals.wl`
