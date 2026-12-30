<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Gate inclusion and posterior model frequencies

Summarizes effective states for `bt_model_space()`.

| | |
| --- | --- |
| Function | `.model_space()` in [R/model-space.R](../../R/model-space.R) |
| Uses | `.count_models()`, `.effective_states()`, `.gate_priors()`, `bt_gate_inclusion()`, [`bt_gate_probability()`](bt_gate_probability.md) |
| Used by | `bt_model_space()` |

## Model and estimand of inclusion odds and model mass

Given observations $`y`$ and posterior gate draws, collapse terms under
a closed total. For a gate with an applicability rule $`U_j`$, define
inclusion among models with $`U_j=1`$. The target for a gate or model
event $`A`$ is its prior and posterior probability and

```math
\mathrm{BF}_{A:\bar A}=\frac{P(A\mid y,U)/P(\bar A\mid y,U)}{P(A\mid U)/P(\bar A\mid U)},
```

where $`U`$ is applicability for that gate and the entire space for a
model or ordinary gate. Models identify states differing solely in
inapplicable switches.

## Derivation

1. `.effective_states()` computes `used` in dependency order and sets
   unused switches to false. An applicable gate with its own independent
   prior retains its Bernoulli probability since it cannot decide its
   own use. Joint gates use `bt_gate_inclusion()`.
2. Count each effective bit string. Its prior is the product of joint
   pattern probabilities and the Bernoulli masses of applicable independent
   gates. Each idle switch sums to $`p+(1-p)=1`$.
3. Divide event counts by eligible draw counts $`N`$ (`size`), using all
   rows for models. For `against`, bound posterior odds to
   $`[1/(N-1),N-1]`$. Return missing for $`N<2`$ or a degenerate prior.
   A gate with no eligible draws has missing posterior probability.
4. Without rules, multiply joint configuration counts by two for each
   free independent switch. With rules, `.count_models()` enumerates
   possible base states and forks only applicable switches. It returns
   missing above sixteen base gates or $`2^{16}`$ intermediate states.

## What must not change

Use eligible draws for gate odds but all draws for model odds. The
number of possible models includes those with no visits.

## Decisions

None recorded

## Checks

* `tests/testthat/test-gate-prior.R`
