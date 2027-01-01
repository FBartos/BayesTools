<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Primitive of a shape prior

| | |
| --- | --- |
| Function | `.sampler_shape()` in [R/gaussian-sampler.R](../../R/gaussian-sampler.R) |
| Refers to | [`bt::ShapeStep::draw()`](bt__ShapeStep__draw.md) |
| Referred to by | none |
| Name also occurs in | `bt_gaussian_sampler()` |

## Model and estimand of primitive of a shape prior

A latent likelihood can have a fixed shape or one inferred jointly with the latent
rows. The prior belongs to its sampled graph coordinate.

## Derivation

1. Leave fixed shapes unclaimed. For an ungated inverse gamma or inverse chi law
   locate the positive primitive. Otherwise claim the direct node for
   [`ShapeStep::draw()`](bt__ShapeStep__draw.md).

## What must not change

The sampled coordinate need not equal the shape used by the row likelihood.

## Decisions

None recorded

## Checks

`tests/testthat/test-latent-sampler.R` and `tests/testthat/test-latent-rows.R`.
