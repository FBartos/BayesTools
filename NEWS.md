# BayesTools 1.0.0.9000

- Refit analyses with the matching BayesTools and RoBMA releases.

- Specify models, joint draws and contrasts using the new BayesTools interfaces.
- Fit ordered predictors and shared shrinkage priors and evaluate their marginal likelihoods.

- Estimate marginal likelihoods with built-in normal and Warp-III bridges, including product-space bridges for gated and mixture models, and a direct JAGS likelihood for eligible models.
- Register external `bridgesampling` S3 methods regardless of package load order.
- Select gated, factor, indicator and R-squared budget samplers when fitting a declared model.
- Add `bt_model_add_monitors()`, `bt_reflect_kde()`, and `bt_beta_product_log_pdf()`, and expose a versioned C++20 native API (`BayesTools_api.h`) for downstream packages.

- Evaluate bridge evidence directly from continuous posterior draws with a full log density.
- Declare scalar mixtures, inclusion probabilities and explained-variance budgets.
- Use frequency-weighted design moments and summarize weighted sample populations.
- Prepare and render domain plots through common generics.
