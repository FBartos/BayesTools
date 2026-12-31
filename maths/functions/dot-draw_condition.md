<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Conditioning joint model and row masses

Updates the full population before projection or resampling in [`bt_samples()`](bt_samples.md).

| | |
| --- | --- |
| Function | `.draw_condition()` in [R/samples.R](../../R/samples.R) |
| Refers to | [`bt_samples()`](bt_samples.md) |
| Referred to by | [`bt_ensemble()`](bt_ensemble.md), [`bt_samples()`](bt_samples.md) |
| Name also occurs in | `bt_samples()` |

## Model and estimand of an event in the ensemble

Let $`\alpha_m`$ be model probabilities and $`w_{mi}`$ original
row probabilities within each model. Given the intersection $`E`$
of all requested conditions, the desired joint probabilities are

```math
P(m,i\mid E)=\alpha_m w_{mi} I_E(m,i)/P(E).
```

## Derivation

**Step 1.** Filter current rows by `keep`. Recover original log weights from
`block` by source index. Within each surviving model compute
`fraction` as the log of $`f_m=\sum_{i:(m,i)\in E}w_{mi}`$.

**Step 2.** `joint` contains $`\log(\alpha_m f_m)`$. Taking the log of the sum
of their exponentials gives `log_event_mass`. Normalizing yields
`log_model_mass`, with zero mass for excluded models.

**Step 3.** Add that log model probability to the normalized within-model log
weights. On retained rows the two factors give

```math
\frac{\alpha_m f_m}{\sum_k\alpha_k f_k}\frac{w_{mi}}{f_m}=\frac{\alpha_m w_{mi}}{P(E)}.
```

## What must not change

Each refinement reports the probability of the entire intersection
under the original law. Reject an empty event.

## Decisions

None recorded

## Checks

* `tests/testthat/test-samples.R`
* `tests/testthat/test-maths-evidence.R`
