<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Child likelihoods and the domain correction

Evaluate the proposal likelihood and optionally pair its endpoints.

| | |
| --- | --- |
| Function | `bt::eval_likelihood()` in [src/samplers.cpp](../../src/samplers.cpp) |
| Refers to | [`bt::ExchangeStep::finish()`](bt__ExchangeStep__finish.md) |
| Referred to by | [`bt::ExchangeStep::finish()`](bt__ExchangeStep__finish.md), [`bt::Kernel::elliptical()`](bt__Kernel__elliptical.md), [`bt::Kernel::exchange_move()`](bt__Kernel__exchange_move.md), [`bt::Kernel::sweep()`](bt__Kernel__sweep.md), [`bt::Kernel::update()`](bt__Kernel__update.md), [`bt::eval_full_conditional()`](bt__eval_full_conditional.md) |
| Name also occurs in | `src/samplers.cpp` |

## Model and estimand of the domain hook

For a fixed graph view let $`L_c(x)`$ be the likelihood contribution
of child $`c`$ and $`T_c(x)`$ its proposal counterpart. The target
likelihood is their original product $`\prod_c L_c(x)`$. Unhooked
children have $`T_c=L_c`$.

## Derivation

**Step 1.** Without a grid use the graph directly. Otherwise add the children's
log scores, substituting the domain hook only for registered children.
With `step` save each hooked child's parents, density and usage flag
before the graph changes.

**Step 2.** At the second endpoint the domain receives both parent vectors and
the coin from [`ExchangeStep::finish()`](bt__ExchangeStep__finish.md). If the parents agree, the
entire child ratio is one. For a deterministic correction return

```math
D_c=\log\frac{L_c(y)T_c(x)}{L_c(x)T_c(y)}.
```

**Step 3.** For an auxiliary law with forward density $`f_c`$ and paired
reverse density $`g_c`$ on common coordinates, `pair.correction`
also includes $`\log(g_c/f_c)`$. The domain can cancel unknown
constants algebraically. Conditional independence given endpoints
and direction makes `step.correction` the sum of these log ratios.

## What must not change

Keep `term` deterministic for the proposal. Simulate only at the paired
endpoint. Do not retain graph pointers as copies of the old values or
accept an unanswered request as a zero correction.

## Decisions

None recorded

## Checks

* `RoBMA/tests/testthat/test-selection-exchange.R`
* `RoBMA/tests/testthat/test-corrected-sampler.R`
* `maths/checks/sampler-maps.py`
