<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Fixed gate, direction and length under a Gaussian likelihood

Updates one exact term of [`bt_r2_coefficients()`](bt_r2_coefficients.md) given the other parts.

| | |
| --- | --- |
| Function | `bt::budget::update_fixed()` in [src/budget_sweep.h](../../src/budget_sweep.h) |
| Refers to | [`bt::budget::Directions::prepare()`](bt__budget__Directions__prepare.md), [`bt::budget::Envelope::build()`](bt__budget__Envelope__build.md), [`bt::budget::conditional()`](bt__budget__conditional.md), [`bt_r2_coefficients()`](bt_r2_coefficients.md) |
| Referred to by | [`bt::ReducedSampler::sweep()`](bt__ReducedSampler__sweep.md), [`bt::budget::Directions::prepare()`](bt__budget__Directions__prepare.md), [`bt::budget::conditional()`](bt__budget__conditional.md), [`bt::budget::rescale()`](bt__budget__rescale.md), [`bt_budget_chain()`](bt_budget_chain.md) |
| Name also occurs in | `src/budget-sweep.cpp`, `src/budget_sweep.h`, `src/reduced-sampler.cpp` |

## Model and estimand of a fixed gate

Write $`e=\beta/\sigma`$ and $`L(e)\propto\exp(g^\top e-e^\top P e/2)`$.
For term columns $`J`$ let `map` be $`M`$. When open,
$`e_J=M\delta`$, $`\delta=e^y u`$ for uniform direction $`u`$
and $`y=\log\sqrt f`$. When closed, $`e_J=0`$ and the latent
length remains. An exchangeable factor has one shared length.
Preserve their joint conditional posterior, including
the conditional prior odds $`O=\exp(\mathrm{log\_odds})`$ of opening.

## Derivation

**Step 1.** Expanding $`\log L`$ gives `pull` $`=M^\top(g_J-P_{J,-J}e_{-J})`$
and `Pt` $`=M^\top P_{JJ}M`$. In [`budget::conditional()`](bt__budget__conditional.md) add the
linear and quadratic terms along $`u`$ only when open. Call the log
kernels $`G_1(y,u),G_0(y)`$ with the same constants omitted.
Here $`\ell=u^\top\mathrm{pull}`$ and $`C=u^\top\mathrm{Pt}\,u`$.

**Step 2.** Integrating out length and direction gives the collapsed odds, with
$`\mu`$ uniform probability on the sphere,

```math
O\,\frac{\int e^{G_1(y,u)}\,dy\,d\mu(u)}{\int e^{G_0(y)}\,dy}.
```

**Step 3.** Avoid integration by labeling the open state uniformly among
$`K`$ slots. For one coordinate use the two signs as separate
slots of prior mass one half. Otherwise use `kCandidates` slots with
proposal density $`D`$ from [`Directions::prepare()`](bt__budget__Directions__prepare.md) relative to
$`\mu`$. Keep the current slot and draw all others independently,
using normalized length proposals $`q_i`$ from [`Envelope::build()`](bt__budget__Envelope__build.md).

**Step 4.** The augmented density is the selected target times all unused proposals.
Dividing by the product of all proposals gives selection weights

```math
w_{\rm shut}=e^{G_0}/q_{\rm shut},\qquad w_k=O e^{G_1}/(K D(u_k)q_k).
```

Use $`D=1`$ for signs. Exchangeability permits keeping slot zero
for a current vector. For a compulsory term omit the closed slot and odds.

**Step 5.** Drawing unused slots then resampling the label is a two-block Gibbs
update. Marginalizing the unused draws gives a reversible step. Refresh length after selection, or
before it for the reverse transition (`backward`).

## What must not change

Use the exact target at the retained candidate too. Keep `log_mass`
in the weights since proposal normalizers differ across slots.

## Decisions

`2026-12-31-factor-share-of-r2-priors`

## Checks

* `tests/testthat/test-gaussian-sampler.R`
* `tests/testthat/test-maths-budget-gates.R`
