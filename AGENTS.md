# BayesTools

This branch is the independent infrastructure for the coordinated package
migration. Read README.md and the matching source before extending a feature.
The statistical contracts in .agents/instructions remain references. Paths
and class names in the pre-migration notes describe the historical packages.

## Ownership

- R/laws.R, mixture.R and structured-laws.R define scalar, mixture and joint
  probability laws. Bind a source once. Apply its density once, including
  any required transformation Jacobian.
- R/design.R and design-R.R freeze the predictor basis. R/design-transforms.R
  owns predictors written as calls, such as log(x), design-smooths.R the
  penalized splines s(x) of mgcv. Both bind everything that
  depends on more than one row to the training data. R/regression.R owns
  predictor transformations and R/covariance.R owns variance units, component
  weights and correlation bases. Resolve missing columns before sampling.
- R/coefficient-coding.R owns the rows of reported fixed and random effects, in fitted
  and original units. R/derived-law.R owns priors of functions of several
  coordinates.
- R/model.R owns declared nodes and events. R/engine.R owns JAGS 5 execution
  and continuation. R/sampler-program.R, src/jags-console.cpp, and
  src/samplers.cpp bind declared samplers directly to compiled JAGS nodes via
  a lifecycle-scoped factory and explicit v2 domain proposal hooks. Keep the
  JAGS model graph free of sampler-only marker nodes.
- R/gaussian.R and src/gaussian_reduced.h own the reduced likelihood of Gaussian
  mixed models: the data reduction, the integration of every group effect
  and their conditional draws. src/gaussian-nodes.cpp holds the JAGS nodes.
  Loadings are in units of the residual SD, which must not enter a
  factorization.
- R/samples.R owns row identity, including conditioning, weights, atoms and
  repeated draws. Keep one allocation across columns. A report, plot or
  backend matrix cannot define inclusion or an atom by inspecting its values.
- R/bridge.R, bridge-space.R, bridge-score.R and bridge-root.R own bridge
  fitting. An explicit JAGS callback supplies the joint log likelihood only.
  An external sampler supplies the entire joint log target. Both feed the
  same solver. R/jags-target.R and src/jags-target.cpp own private graph replay.
- R/expressions.R parses scalar expressions without evaluating calls.
  R/linear.R, ordinates.R and weighted.R own projections, uncertainty and
  summaries. Domains supply label resolution and likelihood-specific work.
- R/domain-methods.R and plot-dispatch.R own shared generics. Register
  methods in consumers. Verify both attachment orders when adding a route.

## Working and verifying

Use the workspace agent R launcher and an isolated library. Install BayesTools
first. Keep production independent of prior versions and the external bridge
package. A stale fit requires refitting. Change a field or capability at its
declaration and trace its use through prediction, summaries and serialization.

Run focused tests under tests/testthat and the installed suite in R CMD check.
Use independent calculations for numerical tests. The scripts under
tests/scenarios/rewrite run from the package root in separate R processes.
Keep historical outputs and vignette caches unchanged until release review.
Maintain NAMESPACE, man pages and NEWS.md with changes to the public API.
The parent workspace's development, validation and numerical policies apply.
