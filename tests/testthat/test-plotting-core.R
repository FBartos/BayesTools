test_that("bt_law_info returns canonical metadata, truncation, and declared poles", {
  n0 <- prior("normal", list(0, 1))
  in0 <- bt_law_info(n0)
  expect_identical(in0$family_label, "Normal")
  expect_false(in0$truncated)
  expect_equal(in0$support, c(-Inf, Inf))
  expect_identical(nrow(in0$poles), 0L)

  nt <- prior("normal", list(0, 1), list(0, Inf))
  int <- bt_law_info(nt)
  expect_true(int$truncated)
  expect_equal(int$support, c(0, Inf))
  expect_true(grepl("\\[0, Inf\\]", int$label))

  t1 <- prior("t", list(0, 1, 1))
  expect_identical(bt_law_info(t1)$family_label, "Cauchy")

  b1 <- prior("beta", list(0.5, 1))
  ib1 <- bt_law_info(b1)
  expect_identical(nrow(ib1$poles), 1L)
  expect_equal(ib1$poles$x, 0)
  expect_identical(ib1$poles$side, "right")

  b2 <- prior("beta", list(0.2, 0.2))
  ib2 <- bt_law_info(b2)
  expect_identical(nrow(ib2$poles), 2L)
  expect_equal(sort(ib2$poles$x), c(0, 1))

  g1 <- prior("gamma", list(0.5, 1))
  expect_identical(nrow(bt_law_info(g1)$poles), 1L)

  hs <- prior_regularized("horseshoe", 1)
  ihs <- bt_law_info(hs)
  expect_identical(nrow(ihs$poles), 1L)
  expect_equal(ihs$poles$x, 0)
  expect_identical(ihs$poles$side, "both")
})

test_that("bt_pretty_axes strictly encloses data while respecting support bounds", {
  ax <- bt_pretty_axes(c(-2.698, 2.698))
  expect_lte(min(ax$ticks), -2.698)
  expect_gte(max(ax$ticks), 2.698)
  expect_equal(ax$limits, range(ax$ticks))

  ax_pos <- bt_pretty_axes(c(0.05, 1.44), support = c(0, Inf), include_zero = TRUE)
  expect_equal(min(ax_pos$ticks), 0)
  expect_gte(max(ax_pos$ticks), 1.44)

  ax_cor <- bt_pretty_axes(c(-0.92, 0.95), support = c(-1, 1))
  expect_gte(min(ax_cor$ticks), -1)
  expect_lte(max(ax_cor$ticks), 1)
  expect_lte(min(ax_cor$ticks), -0.92)
  expect_gte(max(ax_cor$ticks), 0.95)

  ax_deg <- bt_pretty_axes(c(0, 0), support = c(0, 1))
  expect_equal(ax_deg$limits, c(0, 1))
})

test_that("bt_transform_support resolves analytic endpoints and monotone direction", {
  expect_equal(bt_transform_support(c(-Inf, Inf), "exp")$support, c(0, Inf))
  expect_equal(bt_transform_support(c(0, Inf), "exp")$support, c(1, Inf))
  expect_equal(bt_transform_support(c(-Inf, Inf), "tanh")$support, c(-1, 1))
  expect_equal(bt_transform_support(c(-Inf, Inf), "d_to_r")$support, c(-1, 1))
  expect_equal(bt_transform_support(c(-Inf, Inf), "inv_logit")$support, c(0, 1))
  neg <- bt_transform_support(c(0, 2), "negate")
  expect_equal(neg$support, c(-2, 0))
  expect_false(neg$increasing)
})

test_that("half-IQR range rule calibrates standard laws and survives 80% structural atoms", {
  r_c <- bt_law_range(prior("cauchy", list(0, 1)))
  expect_equal(r_c$limits, c(-4, 4), tolerance = 1e-6)

  r_cs <- bt_law_range(prior("cauchy", list(5, 1)))
  expect_equal(r_cs$limits, c(1, 9), tolerance = 1e-6)

  r_n <- bt_law_range(prior("normal", list(0, 1)))
  expect_equal(r_n$limits, c(-4 * stats::qnorm(0.75), 4 * stats::qnorm(0.75)), tolerance = 1e-6)
  expect_equal(bt_pretty_axes(r_n$limits)$limits, c(-3, 3))

  r_e <- bt_law_range(prior("exp", list(1)))
  expect_equal(r_e$limits[1L], 0)
  expect_equal(r_e$limits[2L], stats::qexp(0.5) + 4 * (stats::qexp(0.75) - stats::qexp(0.5)), tolerance = 1e-6)

  # 82% structural mass at zero MUST NOT collapse continuous slab window to [0, 0]
  set.seed(42)
  draws <- c(rep(0, 820), stats::rnorm(180, mean = 0.4, sd = 0.2))
  mask <- c(rep(TRUE, 820), rep(FALSE, 180))
  r_mix <- bt_distribution_range(draws = draws, atom_mask = mask)
  expect_lte(r_mix$limits[1L], 0)
  expect_gt(r_mix$limits[2L], 0.5)
  expect_true(0 %in% r_mix$atoms)

  # Atom-only distribution produces finite window
  r_pt <- bt_distribution_range(draws = rep(0, 100), atom_mask = rep(TRUE, 100))
  expect_true(all(is.finite(r_pt$limits)) && diff(r_pt$limits) > 0)
})

test_that("two-regime y-cap and Cue-4 clipping handle poles, needles, and regular peaks", {
  # Declared pole (Beta(0.5, 1)) triggers pole cap and dotted fade
  spec_b <- bt_prepare_plot(prior("beta", list(0.5, 1)), "prior")
  expect_true(spec_b$clipping$y_capped)
  expect_identical(spec_b$clipping$reason, "declared_pole")
  cd <- spec_b$layers[[1L]]$clipped_data
  expect_true(all(c("solid", "dotted") %in% cd$cue))
  expect_lte(max(cd$y), spec_b$clipping$cap_height + 1e-12)

  # Exp(10) is steep but NOT a pole or narrow <2% needle: must NOT be capped
  spec_e10 <- bt_prepare_plot(prior("exp", list(10)), "prior")
  expect_false(spec_e10$clipping$y_capped)

  # Narrow finite needle (0.5% weight N(0, 0.0005) + 99.5% N(0, 1)) triggers finite_needle cap
  x <- sort(unique(c(seq(-3, 3, length.out = 600), seq(-0.01, 0.01, length.out = 200))))
  y <- 0.005 * stats::dnorm(x, 0, 0.0005) + 0.995 * stats::dnorm(x, 0, 1)
  cap <- bt_resolve_ycap(data.frame(x = x, y = y, group = "g"))
  expect_true(cap$capped)
  expect_identical(cap$reason, "finite_needle")
  expect_lte(cap$omitted_mass, 0.01)

  # Uncapped secondary peak inside [0.88*cap, cap] stays solid while clipped peak splits cleanly
  x2 <- seq(0, 10, length.out = 1001)
  y2 <- ifelse(abs(x2 - 2) < 0.5, 10 * (1 - 2 * abs(x2 - 2)),
               ifelse(abs(x2 - 7) < 0.5, 0.95 * (1 - 2 * abs(x2 - 7)), 0.1))
  c2 <- bt_clip_cue4(data.frame(x = x2, y = y2, group = "g"), cap_height = 1.0)
  # Around x = 7 (uncapped peak at 0.95), NO dotted edges
  near_7 <- c2[c2$x > 6.4 & c2$x < 7.6, , drop = FALSE]
  expect_true(all(near_7$cue == "solid"))
  # Around x = 2 (clipped peak), rising and falling edges are dotted and separated (no horizontal plateau)
  near_2_dot <- c2[c2$x > 1.4 & c2$x < 2.6 & c2$cue == "dotted", , drop = FALSE]
  expect_gte(length(unique(near_2_dot$segment_id)), 2L)
})

test_that("bt_prepare_plot.bt_law, combine_plots, bt_plot_collection, and renderers work cleanly", {
  n1 <- prior("normal", list(0, 1))
  n2 <- prior("normal", list(3, 1))
  mix <- bt_mixture(list(prior("point", list(0)), prior("normal", list(0.5, 0.4))))

  s1 <- bt_prepare_plot(n1, "prior")
  expect_s3_class(s1, "bt_plot_spec")
  expect_true(s1$layout$resolved)

  # Dual spike + continuous mixture has aligned secondary axis and attr(g, "sec_axis") == TRUE
  smix <- bt_prepare_plot(mix, "prior")
  expect_true(smix$metadata$dual_axis)
  expect_equal(smix$axes$y2$ratio, max(smix$axes$y$ticks) / max(smix$axes$y2$ticks))
  g_mix <- bt_draw_plot(smix, plot_type = "ggplot")
  expect_true(inherits(g_mix, "ggplot"))
  expect_identical(attr(g_mix, "sec_axis"), TRUE)
  expect_silent(ggplot2::ggplot_build(g_mix))

  # Density-only plot has attr(g, "sec_axis") == FALSE
  g1 <- bt_draw_plot(s1, plot_type = "ggplot")
  expect_identical(attr(g1, "sec_axis"), FALSE)
  expect_silent(ggplot2::ggplot_build(g1))

  # Pure spike has primary probability axis and sec_axis == FALSE
  s_pt <- bt_prepare_plot(prior("point", list(0)), "prior")
  expect_true(s_pt$metadata$pure_spike)
  g_pt <- bt_draw_plot(s_pt, plot_type = "ggplot")
  expect_identical(attr(g_pt, "sec_axis"), FALSE)
  expect_silent(ggplot2::ggplot_build(g_pt))

  # combine_plots recomputes joint enclosing range before drawing
  comb <- combine_plots(n1, n2, labels = c("Prior A", "Prior B"))
  expect_s3_class(comb, "bt_plot_spec")
  expect_lte(comb$axes$x$limits[1L], -2.5)
  expect_gte(comb$axes$x$limits[2L], 5.5)
  expect_true(comb$legend$show)
  g_comb <- bt_draw_plot(comb, plot_type = "ggplot")
  expect_silent(ggplot2::ggplot_build(g_comb))

  # Base rendering preserves .Random.seed
  set.seed(123)
  seed_before <- .Random.seed
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  expect_silent(plot(n1))
  expect_silent(plot(mix))
  expect_silent(plot(comb))
  expect_identical(.Random.seed, seed_before)

  # bt_plot_collection preserves class and S7 ggplot elements across subsetting
  col <- bt_plot_collection(list(a = g1, b = g_mix), title = "Demo")
  expect_s3_class(col, "bt_plot_collection")
  expect_identical(length(col), 2L)
  expect_identical(names(col), c("a", "b"))
  sub <- col[1L]
  expect_s3_class(sub, "bt_plot_collection")
  expect_true(inherits(sub[[1L]], "ggplot"))
})

test_that("Phase 2 cross-review regressions: plain-data validation, mixtures, transforms, overlays, combine_plots", {
  # Strict plain-data validator rejects environments, functions, calls, expressions, and attributes
  expect_error(bt_plot_spec("series", list(), axes = list(x = list(labels = identity))),
               class = "BayesTools_plot_spec_error")
  expect_error(bt_plot_spec("series", list(), layout = list(cache = new.env())),
               class = "BayesTools_plot_spec_error")
  expect_error(bt_plot_spec("series", list(), title = expression(mu)),
               class = "BayesTools_plot_spec_error")
  mf <- stats::model.frame(mpg ~ wt, data = mtcars[1:5, ])
  expect_error(bt_plot_spec("series", list(list(type = "point", data = mf))),
               class = "BayesTools_plot_spec_error")

  # Narrow mixture component is resolved accurately (trapezoid mass ~ 1, needle peak captured)
  narrow_mix <- bt_mixture(list(prior("normal", list(0, 0.001)), prior("normal", list(0, 1))))
  sn <- bt_prepare_plot(narrow_mix, "prior")
  cd <- sn$layers[[1L]]$data
  area <- sum(0.5 * (cd$y[-1L] + cd$y[-nrow(cd)]) * diff(cd$x))
  expect_gt(max(cd$y), 150)
  expect_equal(area, 1, tolerance = 0.03)
  expect_false(sn$clipping$y_capped)
  # Finite narrow needle carrying < 1% probability mass triggers Regime 2 y-cap end-to-end
  needle_mix <- bt_mixture(list(
    prior("normal", list(0, 0.0005), prior_weights = 0.005),
    prior("normal", list(0, 1), prior_weights = 0.995)
  ))
  sn_needle <- bt_prepare_plot(needle_mix, "prior")
  expect_gt(max(sn_needle$layers[[1L]]$data$y), 3.5)
  expect_true(sn_needle$clipping$y_capped)

  # Standalone law plot supports transform, prior_range, n_points, and rejects unknown options
  n0 <- prior("normal", list(0, 1))
  st <- plot(n0, transform = "exp", prior_range = c(-1, 1), n_points = 100L, as_data = TRUE)
  expect_equal(nrow(st$layers[[1L]]$data), 100L)
  expect_equal(range(st$layers[[1L]]$data$x), exp(c(-1, 1)), tolerance = 1e-6)
  expect_error(plot(n0, typo_arg = 3), class = "BayesTools_plot_input")

  # Host-aware lines.bt_law() rescales spikes to host secondary axis in ggplot and base
  mix_fn <- function(s) bt_mixture(list(prior("point", list(0)), prior("normal", list(0, s))))
  g_host <- plot(mix_fn(0.1), plot_type = "ggplot")
  g_over <- g_host + lines(mix_fn(1), plot_type = "ggplot")
  built <- ggplot2::ggplot_build(g_over)$data
  segs <- Filter(function(df) "yend" %in% names(df), built)
  expect_equal(segs[[1L]]$yend, segs[[2L]]$yend, tolerance = 1e-8)

  # Re-rendering a resolved spec with legend = FALSE preserves explicit limits & y_cap
  comb <- combine_plots(prior("normal", list(0, 1)), prior("normal", list(2, 1)),
                        xlim = c(-0.5, 0.5), ylim = c(0, 20), y_cap = FALSE)
  g_a <- plot(comb, plot_type = "ggplot")
  g_b <- plot(comb, plot_type = "ggplot", legend = FALSE)
  expect_equal(attr(g_a, "bt_plot_spec")$axes$y$limits, c(0, 20))
  expect_equal(attr(g_b, "bt_plot_spec")$axes$y$limits, c(0, 20))
  expect_false(attr(g_b, "bt_plot_spec")$clipping$y_capped)

  # Coverage validation and dynamic re-resolution
  s0 <- bt_prepare_plot(n0, "prior")
  expect_error(bt_resolve_layout(s0, coverage = 5), class = "BayesTools_plot_input")
  s50 <- bt_resolve_layout(s0, coverage = 0.5)
  expect_lt(diff(s50$axes$x$limits), diff(s0$axes$x$limits))

  # Point-first + continuous-second combination uses Density as primary y-axis title
  c_pt_norm <- combine_plots(prior("point", list(0)), prior("normal", list(0, 1)))
  expect_identical(c_pt_norm$axes$y$title, "Density")
  expect_null(c_pt_norm$axes$x$title)

  # Secondary ticks align 1:1 with primary ticks on clean tick counts
  smix_align <- bt_prepare_plot(bt_mixture(list(prior("point", list(0)), prior("normal", list(0, 0.4)))), "prior")
  expect_equal(smix_align$axes$y2$ticks * smix_align$axes$y2$ratio, smix_align$axes$y$ticks, tolerance = 1e-10)

  # Numeric R colour normalization in ggplot renderer
  g_numcol <- plot(n0, plot_type = "ggplot", col = 2)
  expect_silent(ggplot2::ggplot_build(g_numcol))

  # bt_plot_collection deduplicates auto IDs and rejects duplicate explicit IDs
  col2 <- bt_plot_collection(list(bt_prepare_plot(n0, "prior"),
                                  bt_prepare_plot(prior("normal", list(5, 1)), "prior")))
  expect_equal(length(unique(names(col2))), 2L)
  expect_error(bt_plot_collection(list(s0, s0), ids = c("dup", "dup")), class = "BayesTools_plot_input")

  # Round 2 regressions: standalone col/lty/lwd, transform domain, transformed prior_range,
  # bounded mixture step mass, uncapped host overlay, coverage < 0.999 combine, plotmath legend, POSIXlt
  g_styled <- plot(n0, plot_type = "ggplot", col = "blue", lty = 3, lwd = 2)
  b_styled <- ggplot2::ggplot_build(g_styled)$data[[1L]]
  expect_identical(b_styled$colour[1L], "blue")
  expect_equal(b_styled$linewidth[1L], 2)
  expect_error(bt_prepare_plot(prior("normal", list(0, 1)), "prior", transform = "log"),
               class = "BayesTools_plot_input")
  expect_error(bt_prepare_plot(prior("point", list(0)), "prior", transform = "log"),
               class = "BayesTools_plot_input")
  s_tr <- bt_prepare_plot(n0, "prior", transform = "exp", prior_range = c(2, 3))
  expect_equal(s_tr$axes$x$limits, exp(c(2, 3)), tolerance = 1e-6)
  mix_u <- bt_mixture(list(prior("normal", list(0, 1)), prior("uniform", list(-0.001, 0.001))))
  su <- bt_prepare_plot(mix_u, "prior")
  du <- su$layers[[1L]]$data
  area_u <- sum(0.5 * (du$y[-1L] + du$y[-nrow(du)]) * diff(du$x))
  expect_equal(area_u, 1, tolerance = 0.02)
  g_uncapped <- plot(prior("normal", list(0.5, 0.02)), plot_type = "ggplot", y_cap = FALSE)
  g_ov_beta <- g_uncapped + lines(prior("beta", list(0.5, 1)), plot_type = "ggplot")
  ov_data <- ggplot2::ggplot_build(g_ov_beta)$data
  expect_gt(max(ov_data[[length(ov_data)]]$y), 10)
  s95a <- bt_prepare_plot(n0, "prior", coverage = 0.95)
  s95b <- bt_prepare_plot(prior("normal", list(1, 1)), "prior", coverage = 0.95)
  expect_s3_class(combine_plots(s95a, s95b), "bt_plot_spec")
  g_pm_leg <- plot(n0, plot_type = "ggplot", legend = TRUE, xlab = expression(mu))
  expect_silent(ggplot2::ggplot_build(g_pm_leg))
  ts_val <- as.POSIXlt(as.POSIXct("2026-01-01", tz = "UTC"))
  expect_s3_class(bt_plot_spec("series", list(), metadata = list(ts = ts_val)), "bt_plot_spec")
})
