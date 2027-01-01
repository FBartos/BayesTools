<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Joint prior on inclusion configurations

Reweights the reference gates of [`bt_regression()`](bt_regression.md) and supplies `bt_gate_draws()`.

| | |
| --- | --- |
| Function | `bt_gate_prior()` in [R/gate-prior.R](../../R/gate-prior.R) |
| Refers to | [`.compile_model()`](dot-compile_model.md), [`bt_regression()`](bt_regression.md) |
| Referred to by | [`.compile_model()`](dot-compile_model.md), [`bt_gate_dilution()`](bt_gate_dilution.md), [`bt_gate_probability()`](bt_gate_probability.md), [`bt_gate_sum()`](bt_gate_sum.md), [`bt_program()`](bt_program.md), [`bt_r2_gate_prior()`](bt_r2_gate_prior.md) |
| Name also occurs in | `.budget_gate_prior()`, `.gate_check()`, `.gate_priors()`, `bt_r2_gate_prior()`, `bt_r2_law()` |

## Model and estimand of a configuration before and after the total gate

Let $`Z`$ be the $`n`$ term switches and $`T`$ the total switch with probability
$`q`$ (one if absent). Start with independent Bernoulli probabilities $`p_j`$
or draw one common $`\theta\sim\mathrm{Beta}(a,b)`$ and use independent
Bernoulli draws given $`\theta`$. Condition on at least one open term if
`required`. Apply log `weight` $`h(Z)`$ only when $`T=1`$, preserving $`q`$.
The effective terms are $`TZ`$. A sampler retains $`Z`$ on both branches.

## Derivation

**Step 1.** For $`k=\sum z_j`$, the independent reference has log mass
$`\sum_j\log(1-p_j)+\sum_j z_j\mathrm{logit}(p_j)`$.
Use that mass or integrate the common rate for one pattern:

```math
m(z)=\int_0^1\frac{\theta^{a+k-1}(1-\theta)^{b+n-k-1}}{\mathrm B(a,b)}d\theta=\frac{\mathrm B(a+k,b+n-k)}{\mathrm B(a,b)}.
```

Zero the forbidden empty pattern. `bt_gate_heredity()` adds zero
if each active interaction has all (strong) or any (weak) required
parents active and $`-\infty`$ otherwise. An empty name is always on.

**Step 2.** With $`w_0=1,w_1=\exp h`$, `normalize` gives per-pattern probabilities

```math
P(T=t,Z=z)=P(T=t)\frac{m(z)w_t(z)}{\sum_u m(u)w_t(u)}.
```

Count cells have `stride` one and `size` $`\binom nk`$ in the sum.
Pattern cells use binary strides $`2^{j-1}`$ and size one. The total
shifts by `cells`. `mode` maximizes raw pattern probability, whereas
`configurations` counts positive effective patterns including one
state for a closed total. A pattern table allows at most 20 term
gates. Without a total its positive patterns must be connected by
single-gate changes.

**Step 3.** Divide the joint probability by the independent reference including
the total. `ratio` divides again by the largest such ratio, so the
observed Bernoulli success added by [`.compile_model()`](dot-compile_model.md) replaces the
reference prior up to one common constant. Use $`P(Z_j=1)`$ for
a raw primitive and $`P(TZ_j=1)`$ for its masked effect.

**Step 4.** `bt_gate_draws()` draws the total and the appropriate cell with
probability proportional to mass times size. Ranking independent
uniforms selects a uniform subset of size $`k`$ in a count cell.
Independent gates can use the uniforms directly. For effective draws
all terms are set to zero under a closed total.

## What must not change

Normalize separately for each total state. The required condition
holds for raw terms even on the closed branch. Keep multiplicity out
of individual pattern masses and the prior correction out of the data likelihood.

## Decisions

None recorded

## Checks

* `tests/testthat/test-gate-prior.R`
* `tests/testthat/test-maths-allocation.R`
* `tests/testthat/test-maths-allocation-gates.R`
* `maths/checks/gate-retained.wl`
