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

  # Dual spike + continuous mixture auto-scales right axis so highest spike sits ~10% above density
  smix <- bt_prepare_plot(mix, "prior")
  expect_true(smix$metadata$dual_axis)
  spike_y <- max(smix$layers[[2L]]$draw_data$y)
  curve_y <- max(smix$layers[[1L]]$draw_data$y)
  expect_gte(spike_y, 1.09 * curve_y)
  expect_equal(max(smix$axes$y2$ticks), 0.5)
  # Explicit ylim2 = c(0, 1) pins right axis flush 1:1 with left axis
  smix_pinned <- bt_resolve_layout(smix, ylim2 = c(0, 1))
  expect_equal(smix_pinned$axes$y2$limits, c(0, 1))
  expect_equal(smix_pinned$axes$y2$ratio, max(smix_pinned$axes$y$ticks) / 1)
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

  # Dual-axis auto-scaling positions highest spike ~10% above highest density;
  # explicit ylim2 = c(0, 1) aligns ticks 1:1 with primary ticks on clean counts
  smix_align <- bt_prepare_plot(bt_mixture(list(prior("point", list(0)), prior("normal", list(0, 0.4)))), "prior")
  expect_gte(max(smix_align$layers[[2L]]$draw_data$y), 1.09 * max(smix_align$layers[[1L]]$draw_data$y))
  smix_align_1 <- bt_resolve_layout(smix_align, ylim2 = c(0, 1))
  expect_equal(smix_align_1$axes$y2$ticks * smix_align_1$axes$y2$ratio, smix_align_1$axes$y$ticks, tolerance = 1e-10)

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
  g_uncapped <- plot(prior("normal", list(0.2, 0.1)), plot_type = "ggplot", y_cap = FALSE)
  g_ov_beta <- g_uncapped + lines(prior("beta", list(0.5, 1)), plot_type = "ggplot")
  ov_data <- ggplot2::ggplot_build(g_ov_beta)$data
  expect_gt(max(ov_data[[length(ov_data)]]$y), 10)
  # Nonlinear transforms: exp(Normal) stays strictly inside x-axis ticks and reaches 0 at x=0;
  # tanh(Normal) reaches 0 at +/-1; tanh(Cauchy) registers genuine poles and triggers Cue-4 cap;
  # tanh(Normal[-1, 1]) keeps clean natural-domain ticks without 10-digit clamped labels.
  s_exp <- bt_prepare_plot(n0, "prior", transform = "exp")
  d_exp <- s_exp$layers[[1L]]$draw_data
  expect_gte(min(d_exp$x), s_exp$axes$x$limits[1L] - 1e-12)
  expect_lte(max(d_exp$x), s_exp$axes$x$limits[2L] + 1e-12)
  expect_equal(d_exp$x[1L], 0)
  expect_equal(d_exp$y[1L], 0)
  s_tanh <- bt_prepare_plot(n0, "prior", transform = "tanh")
  d_tanh <- s_tanh$layers[[1L]]$draw_data
  expect_equal(range(d_tanh$x), c(-1, 1))
  expect_equal(c(d_tanh$y[1L], d_tanh$y[nrow(d_tanh)]), c(0, 0))
  s_tc <- bt_prepare_plot(prior("cauchy", list(0, 1)), "prior", transform = "tanh")
  expect_true(s_tc$clipping$y_capped)
  expect_equal(sort(s_tc$layers[[1L]]$poles$x), c(-1, 1))
  s_tt <- bt_prepare_plot(prior("normal", list(0, 1), list(-1, 1)), "prior", transform = "tanh")
  expect_true(all(nchar(s_tt$axes$x$labels) <= 5L))
  s95a <- bt_prepare_plot(n0, "prior", coverage = 0.95)
  s95b <- bt_prepare_plot(prior("normal", list(1, 1)), "prior", coverage = 0.95)
  expect_s3_class(combine_plots(s95a, s95b), "bt_plot_spec")
  g_pm_leg <- plot(n0, plot_type = "ggplot", legend = TRUE, xlab = expression(mu))
  expect_silent(ggplot2::ggplot_build(g_pm_leg))
  ts_val <- as.POSIXlt(as.POSIXct("2026-01-01", tz = "UTC"))
  expect_s3_class(bt_plot_spec("series", list(), metadata = list(ts = ts_val)), "bt_plot_spec")

  # Round 3 regressions: interior pretty ticks for explicit xlim/ylim, union x_range default, par(cex.*) inheritance
  ax_int <- bt_pretty_axes(c(-1.8, 0.6), enclose = FALSE)
  expect_equal(ax_int$limits, c(-1.8, 0.6))
  expect_equal(ax_int$ticks, c(-1.5, -1, -0.5, 0, 0.5))
  ax_small <- bt_pretty_axes(c(-0.08, 0.03), enclose = FALSE)
  expect_equal(ax_small$limits, c(-0.08, 0.03))
  expect_gte(length(ax_small$ticks), 4L)
  expect_true(all(ax_small$ticks >= -0.08 - 1e-12 & ax_small$ticks <= 0.03 + 1e-12))
  s_explicit <- bt_resolve_layout(s0, xlim = c(-1.8, 0.6))
  expect_equal(s_explicit$axes$x$limits, c(-1.8, 0.6))
  expect_equal(s_explicit$axes$x$ticks, c(-1.5, -1, -0.5, 0, 0.5))

  # Default x_range = "union" includes both prior and posterior; "posterior" opts into posterior-only
  spec_pp <- bt_plot_spec(
    kind = "distribution",
    layers = list(
      list(type = "line", role = "prior", group = "mu",
           data = data.frame(x = seq(-3, 5, length.out = 200), y = stats::dnorm(seq(-3, 5, length.out = 200), 0, 1), group = "mu"),
           support = c(-Inf, Inf), range_window = c(-2.7, 2.7)),
      list(type = "line", role = "posterior", group = "mu",
           data = data.frame(x = seq(2.5, 4.5, length.out = 200), y = stats::dnorm(seq(2.5, 4.5, length.out = 200), 3.5, 0.2), group = "mu"),
           support = c(-Inf, Inf), range_window = c(2.9, 4.1))
    )
  )
  res_union <- bt_resolve_layout(spec_pp)
  expect_lte(res_union$axes$x$limits[1L], -2.5)
  expect_gte(res_union$axes$x$limits[2L], 4.1)
  res_post <- bt_resolve_layout(spec_pp, x_range = "posterior")
  expect_gte(res_post$axes$x$limits[1L], 2.0)

  # Base renderer inherits graphics::par(cex.axis, cex.lab, cex.main) cleanly when cex.* = NULL
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  op <- graphics::par(cex.axis = 0.8, cex.lab = 0.8, cex.main = 0.75)
  on.exit(graphics::par(op), add = TRUE)
  expect_silent(plot(n0, main = "Inherited par"))

  # Round 4 regressions: concentrated transformed grids, analytic poles, adaptive ticks,
  # cleared clipped_data, off-scale spike warnings, spike x-filtering, and styling dots
  trapz <- function(x, y) sum(diff(x) * 0.5 * (y[-1L] + y[-length(y)]))
  s_exp_narrow <- bt_prepare_plot(prior("normal", list(-4, 0.1)), "prior", transform = "exp", xlim = c(0, 5))
  c_en <- s_exp_narrow$layers[[1L]]$data
  expect_equal(trapz(c_en$x, c_en$y), 1, tolerance = 0.01)
  expect_gt(max(c_en$y), 210)
  s_tanh_narrow <- bt_prepare_plot(prior("normal", list(4, 0.1)), "prior", transform = "tanh", xlim = c(-1, 1))
  c_tn <- s_tanh_narrow$layers[[1L]]$data
  expect_equal(trapz(c_tn$x, c_tn$y), 1, tolerance = 0.01)

  # Analytic pole classification (no false poles on finite peaks or removed sqrt poles)
  expect_equal(nrow(bt_prepare_plot(prior("normal", list(0, 2)), "prior", transform = "tanh")$layers[[1L]]$poles), 0L)
  expect_equal(nrow(bt_prepare_plot(prior("normal", list(0, 4)), "prior", transform = "exp")$layers[[1L]]$poles), 0L)
  expect_equal(nrow(bt_prepare_plot(prior("normal", list(0, 4)), "prior", transform = "inv_logit")$layers[[1L]]$poles), 0L)
  expect_equal(nrow(bt_prepare_plot(prior("gamma", list(0.5, 1)), "prior", transform = "sqrt")$layers[[1L]]$poles), 0L)
  expect_equal(nrow(bt_prepare_plot(prior("gamma", list(0.25, 1)), "prior", transform = "sqrt")$layers[[1L]]$poles), 1L)
  expect_equal(nrow(bt_prepare_plot(prior("cauchy", list(0, 1)), "prior", transform = "exp")$layers[[1L]]$poles), 1L)

  # Adaptive tick formatting prevents collapsed labels
  ax_hi <- bt_pretty_axes(c(100, 100.002), enclose = FALSE)
  expect_equal(length(unique(ax_hi$labels)), length(ax_hi$ticks))
  expect_equal(ax_hi$labels, c("100", "100.0005", "100.001", "100.0015", "100.002"))

  # Re-resolving outside support clears stale clipped_data
  s_unif <- bt_resolve_layout(bt_prepare_plot(prior("uniform", list(0, 1)), "prior"))
  expect_gt(nrow(s_unif$layers[[1L]]$clipped_data), 0L)
  s_out <- bt_resolve_layout(s_unif, xlim = c(1.01, 2))
  expect_equal(nrow(s_out$layers[[1L]]$draw_data), 0L)
  expect_equal(nrow(s_out$layers[[1L]]$clipped_data), 0L)

  # Point-mass spikes outside explicit xlim are filtered out
  p_mix_sp <- bt_mixture(list(prior("point", list(0), prior_weights = 0.4),
                              prior("normal", list(0.5, 0.2), prior_weights = 0.6)))
  s_mix_sp <- bt_resolve_layout(bt_prepare_plot(p_mix_sp, "prior"), xlim = c(0.05, 1))
  sp_layer <- Filter(function(l) identical(l$type, "spike"), s_mix_sp$layers)[[1L]]
  expect_equal(nrow(sp_layer$draw_data), 0L)

  # Off-scale spike overlay emits a warning
  p_small_sp <- bt_mixture(list(prior("point", list(0), prior_weights = 0.01),
                                prior("normal", list(0, 1), prior_weights = 0.99)))
  p_big_sp   <- bt_mixture(list(prior("point", list(0), prior_weights = 0.80),
                                prior("normal", list(0, 1), prior_weights = 0.20)))
  g_host_sp <- plot(p_small_sp, plot_type = "ggplot")
  expect_warning(g_host_sp + lines(p_big_sp, plot_type = "ggplot"), "exceeds the host probability axis")

  # Styling dots: ggplot aliases & Base par forwarding; bogus option still fails
  g_styled <- plot(n0, plot_type = "ggplot", colour = "steelblue", linewidth = 1.1, linetype = "dashed", alpha = 0.7)
  expect_silent(ggplot2::ggplot_build(g_styled))
  expect_silent(plot(n0, col = "navy", lwd = 2, col.main = "darkred", sub = "Subtitle", xlim = c(-2, 2.5)))
  expect_error(plot(n0, not_a_real_option = 1), class = "BayesTools_plot_input")
})

test_that("Round 5 plotting fixes: all laws, poles, interior mixture boundaries, axes, and overlays", {
  trapz <- function(x, y) sum(0.5 * (y[-1L] + y[-length(y)]) * diff(x))

  # 1. Canonical law names & d_to_or analytic poles match equivalent distributions
  s_exp <- bt_resolve_layout(bt_prepare_plot(prior("exponential", list(0.5)), "prior", transform = "tanh", xlim = c(0, 1)))
  s_gam <- bt_resolve_layout(bt_prepare_plot(prior("gamma", list(1, 0.5)), "prior", transform = "tanh", xlim = c(0, 1)))
  expect_equal(nrow(s_exp$layers[[1L]]$poles), 1L)
  expect_equal(s_exp$layers[[1L]]$poles$x, s_gam$layers[[1L]]$poles$x, tolerance = 1e-12)
  expect_equal(s_exp$axes$y$limits, s_gam$axes$y$limits, tolerance = 1e-6)
  expect_lte(s_exp$axes$y$limits[2L], 20)

  s_d_or <- bt_resolve_layout(bt_prepare_plot(prior("cauchy", list(0, 1)), "prior", transform = "d_to_or", xlim = c(0, 5)))
  expect_equal(nrow(s_d_or$layers[[1L]]$poles), 1L)
  expect_equal(s_d_or$layers[[1L]]$poles$x, 0)
  expect_lt(s_d_or$axes$y$limits[2L], 20)

  s_lap <- bt_prepare_plot(prior("laplace", list(0, 2)), "prior", transform = "exp", xlim = c(0, 5))
  expect_equal(nrow(s_lap$layers[[1L]]$poles), 1L)
  expect_equal(s_lap$layers[[1L]]$poles$x, 0)

  s_invchi <- bt_prepare_plot(prior("invchi", list(2, 1)), "prior", transform = "tanh", xlim = c(0, 1))
  expect_equal(nrow(s_invchi$layers[[1L]]$poles), 1L)
  s_invmom <- bt_prepare_plot(prior("invmoment", list(mode = 1, df = 2)), "prior", transform = "exp", xlim = c(0, 5))
  expect_equal(nrow(s_invmom$layers[[1L]]$poles), 1L)

  # 2. All registered laws prepare cleanly under identity transform
  sample_laws <- list(
    normal = prior("normal", list(0, 1)),
    t = prior("t", list(0, 1, 3)),
    laplace = prior("laplace", list(0, 1)),
    cauchy = prior("cauchy", list(0, 1)),
    moment = prior("moment", list(mode = 1)),
    invmoment = prior("invmoment", list(mode = 1, df = 2)),
    point = prior("point", list(0)),
    gamma = prior("gamma", list(2, 1)),
    invchi = prior("invchi", list(3, 1)),
    invgamma = prior("invgamma", list(2, 1)),
    beta = prior("beta", list(2, 2)),
    uniform = prior("uniform", list(0, 1)),
    exponential = prior("exponential", list(1)),
    lognormal = prior("lognormal", list(0, 0.5)),
    betaprime = prior("betaprime", list(2, 3, 1))
  )
  improper <- c("flat", "reciprocal", "gammashape")
  expect_setequal(c(names(sample_laws), improper), names(BayesTools:::.law_registry))
  for (nm in improper) expect_error(bt_prepare_plot(prior(nm, list()), "prior"), class = "BayesTools_prior_improper")
  expect_equal(bt_prepare_plot(prior("betaprime", list(0.5, 2, 1)), "prior")$layers[[1L]]$poles$x, 0)
  for (nm in names(sample_laws)) {
    sp <- bt_resolve_layout(bt_prepare_plot(sample_laws[[nm]], "prior"))
    expect_s3_class(sp, "bt_plot_spec")
  }

  # 3. Transformed mixtures at open support endpoints succeed with and without xlim
  m_beta <- bt_mixture(list(prior("beta", list(0.5, 0.5)), prior("beta", list(2, 2))))
  expect_s3_class(bt_resolve_layout(bt_prepare_plot(m_beta, "prior", transform = "logit", xlim = c(-4, 4))), "bt_plot_spec")
  expect_s3_class(bt_resolve_layout(bt_prepare_plot(m_beta, "prior", transform = "logit")), "bt_plot_spec")
  m_pos <- bt_mixture(list(prior("exponential", list(1)), prior("gamma", list(2, 1))))
  expect_s3_class(bt_resolve_layout(bt_prepare_plot(m_pos, "prior", transform = "log")), "bt_plot_spec")
  expect_error(bt_prepare_plot(prior("normal", list(0, 1)), "prior", transform = "sq"),
               class = "BayesTools_plot_input")

  # 4. Interior mixture pole preserves finite-side knot & unit area (default and n_points = 100L)
  m_int <- bt_mixture(list(prior("beta", list(0.5, 0.5)), prior("uniform", list(0, 2))))
  for (tr in c("identity", "negate", "sqrt", "exp")) {
    for (np in c(500L, 100L)) {
      s_int <- bt_prepare_plot(m_int, "prior", transform = tr, n_points = np)
      d_int <- s_int$layers[[1L]]$data
      expect_lte(nrow(d_int), np)
      expect_equal(trapz(d_int$x, d_int$y), 1, tolerance = 0.03)
    }
  }

  # 5. n_points budget respected after open-endpoint refinement
  for (tr in c("exp", "tanh", "logit")) {
    lw <- if (tr == "logit") prior("beta", list(2, 2)) else prior("normal", list(0, 1))
    s_np <- bt_prepare_plot(lw, "prior", transform = tr, n_points = 100L)
    expect_lte(nrow(s_np$layers[[1L]]$data), 100L)
  }

  # 6. Tick formatting on tiny & huge-offset scales never collapses labels
  ax_tiny <- bt_pretty_axes(c(0, 2e-12), enclose = FALSE)
  expect_equal(length(unique(ax_tiny$labels)), length(ax_tiny$ticks))
  ax_huge <- bt_pretty_axes(c(1e6, 1e6 + 1e-5), enclose = FALSE)
  expect_equal(length(unique(ax_huge$labels)), length(ax_huge$ticks))

  # 7. Explicit ylim dual-axis does not overshoot user ylim
  p_mix <- bt_mixture(list(prior("point", list(0), prior_weights = 0.5),
                           prior("normal", list(0, 1), prior_weights = 0.5)))
  s_pin <- bt_resolve_layout(bt_prepare_plot(p_mix, "prior"), ylim = c(0, 0.37))
  expect_equal(s_pin$axes$y$limits, c(0, 0.37))
  expect_lte(max(s_pin$axes$y2$ticks) * s_pin$axes$y2$ratio, 0.37 + 1e-9)

  # 8. Conflicting graphical aliases rejected; lwd.ticks & yaxt = "n" work with explicit xlim
  n0 <- prior("normal", list(0, 1))
  expect_error(plot(n0, col = "red", color = "blue"), class = "BayesTools_plot_input")
  expect_error(plot(n0, color = "red", colour = "blue", plot_type = "ggplot"), class = "BayesTools_plot_input")
  expect_error(plot(n0, lty = 2, linetype = 3), class = "BayesTools_plot_input")
  expect_error(plot(n0, lwd = 2, linewidth = 3), class = "BayesTools_plot_input")

  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  expect_no_error(plot(n0, xlim = c(0.02, 1), lwd.ticks = 2))
  seen_sides <- integer(0)
  seen_at_1 <- numeric(0)
  testthat::local_mocked_bindings(
    axis = function(side, at = NULL, ...) {
      seen_sides <<- c(seen_sides, as.integer(side))
      if (identical(as.integer(side), 1L) && !is.null(at)) seen_at_1 <<- c(seen_at_1, at)
      invisible(NULL)
    },
    .package = "graphics"
  )
  plot(p_mix, xlim = c(0.02, 1), yaxt = "n", lwd.ticks = 2)
  expect_false(4L %in% seen_sides)
  expect_true(all(seen_at_1 >= 0.02 - 1e-9 & seen_at_1 <= 1 + 1e-9))

  # 9. Conflicting explicit overlay ratio rejected against authoritative host
  g_h <- plot(p_mix, plot_type = "ggplot", ylim = c(0, 2), ylim2 = c(0, 1))
  expect_error(g_h + lines(p_mix, plot_type = "ggplot", ylim = c(0, 2), ylim2 = c(0, 0.2)),
               class = "BayesTools_plot_input")
})

test_that("Round 6 fixes: nonfinite outer quantiles, central pole protection, coarse n_points, and dots_prior aliases", {
  trapz <- function(x, y) sum(0.5 * (y[-1L] + y[-length(y)]) * diff(x))

  # 1. Transformed mixtures retain components whose outer quantile is nonfinite
  m_logit <- bt_mixture(list(prior("beta", list(5, 0.1)), prior("beta", list(10, 10))))
  s_ml <- bt_resolve_layout(bt_prepare_plot(m_logit, "prior", transform = "logit"))
  d_ml <- s_ml$layers[[1L]]$draw_data
  expect_gt(s_ml$axes$x$limits[2L], 15)
  expect_gt(trapz(d_ml$x, d_ml$y), 0.90)

  m_dor <- bt_mixture(list(prior("cauchy", list(0, 0.707)), prior("normal", list(1, 0.1))))
  s_md <- bt_resolve_layout(bt_prepare_plot(m_dor, "prior", transform = "d_to_or"))
  d_md <- s_md$layers[[1L]]$draw_data
  expect_equal(s_md$axes$x$limits[1L], 0)
  expect_lt(s_md$axes$x$limits[2L], 30)
  expect_gt(trapz(d_md$x, d_md$y), 0.85)

  # 2. Single-law d_to_or windows stay IQR-capped and never exclude the central OR = 1 peak
  for (sc in c(0.707, 1, 2)) {
    g_d <- plot(prior("cauchy", list(0, sc)), transform = "d_to_or", plot_type = "ggplot")
    sp_d <- attr(g_d, "bt_plot_spec")
    expect_lt(sp_d$axes$x$limits[2L], 250)
    b_d <- ggplot2::ggplot_build(g_d)$data[[1L]]
    expect_lt(min(b_d$x), 1)
    true_y1 <- stats::dcauchy(0, 0, sc) * sqrt(3) / pi
    expect_gt(sp_d$axes$y$limits[2L], true_y1)
  }

  # 3. Coarse n_points = 16 preserves essential interior pole/boundary knots; Beta(0.25,0.25) n_points = 100 accurate
  m3 <- bt_mixture(list(prior("beta", list(0.5, 0.5)), prior("uniform", list(-1, 2)),
                        prior("uniform", list(-0.5, 0.5))))
  s_16 <- bt_prepare_plot(m3, "prior", n_points = 16L)
  d_16 <- s_16$layers[[1L]]$data
  expect_lte(nrow(d_16), 16L)
  y_110 <- stats::approx(d_16$x, d_16$y, xout = 1.10)$y
  expect_equal(y_110, 1 / 9, tolerance = 1e-4)

  s_b25 <- bt_prepare_plot(prior("beta", list(0.25, 0.25)), "prior", n_points = 100L)
  d_b25 <- s_b25$layers[[1L]]$data
  expect_lte(nrow(d_b25), 100L)
  expect_equal(trapz(d_b25$x, d_b25$y), 1, tolerance = 0.15)

  # 4. Local tolerance in bt_clip_curve_x preserves small interior knots on huge spans
  big_df <- data.frame(x = c(0.1, 1, 10, 1e10, 1e140), y = c(1, 0.5, 0.1, 1e-10, 1e-140), group = "g")
  clipped <- bt_clip_curve_x(big_df, c(0, 1e140))
  expect_equal(nrow(clipped), 5L)

  # 5. Nested dots_prior rejects conflicting aliases consistently
  n0 <- prior("normal", list(0, 1))
  expect_error(plot(n0, dots_prior = list(col = "blue", colour = "red"), plot_type = "ggplot"),
               class = "BayesTools_plot_input")
  expect_error(plot(n0, dots_prior = list(lty = 3, linetype = 2), plot_type = "ggplot"),
               class = "BayesTools_plot_input")
  expect_error(plot(n0, dots_prior = list(lwd = 2, linewidth = 4), plot_type = "ggplot"),
               class = "BayesTools_plot_input")
})

test_that("Explicit user ylim clips solid lines cleanly without Cue-4 dotted fade; include_zero anchors series x-axis", {
  n0 <- prior("normal", list(0, 0.1)) # peak ~ 3.99
  sp_ylim <- bt_resolve_layout(bt_prepare_plot(n0, "prior"), ylim = c(0, 3))
  expect_false(isTRUE(sp_ylim$clipping$y_capped))
  cd_ylim <- sp_ylim$layers[[1L]]$clipped_data
  expect_true(all(cd_ylim$cue == "solid"))

  # Explicit numeric y_cap still applies Cue-4 even alongside explicit ylim
  sp_cap <- bt_resolve_layout(bt_prepare_plot(n0, "prior"), ylim = c(0, 3), y_cap = 2.5)
  expect_true(isTRUE(sp_cap$clipping$y_capped))
  expect_equal(sp_cap$clipping$cap_height, 2.5)
  expect_true("dotted" %in% sp_cap$layers[[1L]]$clipped_data$cue)

  # Series x-axis with include_zero starts at 0 even for interior batch midpoints
  s_tr <- bt_plot_spec(
    kind = "series",
    layers = list(list(type = "line", role = "series", group = "c1",
                       data = data.frame(x = c(250, 750), y = c(0.4, 0.6), group = "c1"))),
    axes = list(x = list(title = "Iteration", support = c(0, Inf), include_zero = TRUE),
                y = list(title = "Value", support = c(0, 1), include_bounds = c(0, 1)))
  )
  r_tr <- bt_resolve_layout(s_tr)
  expect_equal(r_tr$axes$x$limits[1L], 0)
  expect_equal(r_tr$axes$x$ticks[1L], 0)
  expect_false(isTRUE(r_tr$axes$y$explicit))
  expect_equal(r_tr$axes$y$limits, c(0, 1))
  expect_equal(r_tr$axes$y$ticks, seq(0, 1, by = 0.25))
  # Explicit user ylim overrides include_bounds and switches to explicit mode
  r_tr_exp <- bt_resolve_layout(s_tr, ylim = c(0.2, 0.8))
  expect_true(isTRUE(r_tr_exp$axes$y$explicit))
  expect_equal(r_tr_exp$axes$y$limits, c(0.2, 0.8))

  # Explicit user ylim with y_cap = "auto": fade visible poles per-layer while keeping smooth curves solid
  b_pole <- prior("beta", list(0.5, 1))
  p_pole_spec <- bt_prepare_plot(b_pole, "prior")
  xs <- seq(0.05, 0.95, length.out = 200L)
  smooth_lay <- list(
    type = "line", role = "posterior", group = "smooth",
    data = data.frame(x = xs, y = stats::dnorm(xs, mean = 0.5, sd = 0.05), group = "smooth"),
    support = c(0, 1)
  )
  mixed_spec <- bt_plot_spec(
    kind = "distribution",
    layers = list(p_pole_spec$layers[[1L]], smooth_lay),
    axes = list(x = list(support = c(0, 1)), y = list(support = c(0, Inf)))
  )
  r_mix <- bt_resolve_layout(mixed_spec, ylim = c(0, 5))
  expect_true(isTRUE(r_mix$clipping$pole_only))
  expect_identical(r_mix$clipping$reason, "pole_ylim")
  expect_true("dotted" %in% r_mix$layers[[1L]]$clipped_data$cue)
  expect_true(all(r_mix$layers[[2L]]$clipped_data$cue == "solid"))

  # Zoomed explicit ylim fades only the top 12% of the visible window [y_floor, ylim[2]]
  r_zoom <- bt_resolve_layout(p_pole_spec, ylim = c(3, 5))
  dot_z <- r_zoom$layers[[1L]]$clipped_data
  dot_z <- dot_z[dot_z$cue == "dotted", , drop = FALSE]
  expect_gt(nrow(dot_z), 0L)
  expect_gte(min(dot_z$y), 5 - 0.12 * (5 - 3) - 1e-6)

  # y_cap = FALSE disables pole fade even under explicit ylim
  r_off <- bt_resolve_layout(mixed_spec, ylim = c(0, 5), y_cap = FALSE)
  expect_true(all(r_off$layers[[1L]]$clipped_data$cue == "solid"))
  expect_true(all(r_off$layers[[2L]]$clipped_data$cue == "solid"))

  # High explicit ylim above finite pole grid max still anchors to (px, Inf) and fades
  r_hi <- bt_resolve_layout(p_pole_spec, ylim = c(0, 5000))
  expect_true("dotted" %in% r_hi$layers[[1L]]$clipped_data$cue)

  # Smooth ggplot overlay onto explicit-ylim pole host stays solid; pole overlay fades
  g_pole_host <- bt_draw_plot(p_pole_spec, plot_type = "ggplot", ylim = c(0, 5))
  expect_null(attr(g_pole_host, "bt_cap_height", exact = TRUE))
  smooth_spec <- bt_plot_spec(kind = "distribution", layers = list(smooth_lay),
                              axes = list(x = list(support = c(0, 1)), y = list(support = c(0, Inf))))
  g_ov_smooth <- g_pole_host + bt_draw_plot(smooth_spec, plot_type = "ggplot", add = TRUE)
  b_ov_smooth <- ggplot2::ggplot_build(g_ov_smooth)$data
  expect_identical(unique(b_ov_smooth[[length(b_ov_smooth)]]$linetype), 1L)
  g_ov_pole <- g_pole_host + bt_draw_plot(p_pole_spec, plot_type = "ggplot", add = TRUE)
  b_ov_pole <- ggplot2::ggplot_build(g_ov_pole)$data
  expect_true("dotted" %in% unlist(lapply(b_ov_pole, function(d) as.character(unique(d$linetype)))))
})

test_that("P3 boundary-pole guides appear strictly for visible one-sided support-endpoint poles", {
  # Beta(0.5, 1): lower support-endpoint pole at 0
  r_b05 <- bt_resolve_layout(bt_prepare_plot(prior("beta", list(0.5, 1)), "prior"))
  expect_equal(nrow(r_b05$guides), 1L)
  expect_equal(r_b05$guides$x, 0)
  expect_equal(r_b05$guides$ymin, 0)
  expect_equal(r_b05$guides$ymax, r_b05$clipping$cap_height)

  # Beta(1, 0.5): upper support-endpoint pole at 1
  r_b15 <- bt_resolve_layout(bt_prepare_plot(prior("beta", list(1, 0.5)), "prior"))
  expect_equal(nrow(r_b15$guides), 1L)
  expect_equal(r_b15$guides$x, 1)

  # Beta(0.5, 0.5): both endpoints
  r_both <- bt_resolve_layout(bt_prepare_plot(prior("beta", list(0.5, 0.5)), "prior"))
  expect_equal(sort(r_both$guides$x), c(0, 1))

  # Explicit xlim excluding the boundary (including tiny positive offset 1e-8) suppresses guide
  expect_equal(nrow(bt_resolve_layout(bt_prepare_plot(prior("beta", list(0.5, 1)), "prior"), xlim = c(0.05, 1))$guides), 0L)
  expect_equal(nrow(bt_resolve_layout(bt_prepare_plot(prior("beta", list(0.5, 1)), "prior"), xlim = c(1e-8, 1))$guides), 0L)

  # Explicit xlim extending below 0 retains guide at 0; zoomed ylim clamps guide ymin/ymax
  r_neg <- bt_resolve_layout(bt_prepare_plot(prior("beta", list(0.5, 1)), "prior"), xlim = c(-0.3, 1.3))
  expect_equal(r_neg$guides$x, 0)
  r_zoom <- bt_resolve_layout(bt_prepare_plot(prior("beta", list(0.5, 1)), "prior"), ylim = c(3, 5))
  expect_equal(c(r_zoom$guides$ymin, r_zoom$guides$ymax), c(3, 5))

  # y_cap = FALSE suppresses guide
  expect_equal(nrow(bt_resolve_layout(bt_prepare_plot(prior("beta", list(0.5, 1)), "prior"), y_cap = FALSE)$guides), 0L)

  # Interior mixture pole (Beta(0.5, 1) + Uniform(-1, 2): support [-1, 2], pole at 0) -> no guide!
  m_int <- bt_mixture(list(prior("beta", list(0.5, 1)), prior("uniform", list(-1, 2))))
  expect_equal(nrow(bt_resolve_layout(bt_prepare_plot(m_int, "prior"))$guides), 0L)

  # Interior two-sided pole -> no guide!
  xs_2 <- c(seq(-1, -1e-4, length.out = 50L), seq(1e-4, 1, length.out = 50L))
  s_2 <- bt_plot_spec(
    kind = "distribution",
    layers = list(list(
      type = "line", role = "prior", group = "g",
      data = data.frame(x = xs_2, y = 1 / sqrt(abs(xs_2)), group = "g"),
      support = c(-Inf, Inf),
      poles = data.frame(x = 0, side = "both", kind = "declared_pole", stringsAsFactors = FALSE)
    )),
    axes = list(x = list(support = c(-Inf, Inf)), y = list(support = c(0, Inf)))
  )
  expect_equal(nrow(bt_resolve_layout(s_2, ylim = c(0, 5))$guides), 0L)

  # Both Base and ggplot render P3 guide cleanly (grey75 dotted segment behind curves)
  g_p3 <- bt_draw_plot(r_b05, plot_type = "ggplot")
  b_p3 <- ggplot2::ggplot_build(g_p3)$data
  expect_identical(b_p3[[1L]]$colour[1L], "grey75")
  expect_identical(b_p3[[1L]]$linetype[1L], "dotted")
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  expect_no_error(bt_draw_plot(r_b05, plot_type = "base"))
})

test_that("the line of the x-axis leaves out a declared gap", {
  panel <- function(gap) bt_plot_spec("distribution",
    list(list(type = "spike", role = "prior", group = "g", data = data.frame(x = c(5, 46), mass = c(.6, .4)))),
    axes = list(x = list(limits = c(0, 46), gap = gap, fixed_ticks = c(0, 20, 40, 46), fixed_labels = c(0, 20, 40, "Inf"))),
    metadata = list(fixed_x_ticks = TRUE))
  parts <- function(...) .bt_axis_parts(bt_resolve_layout(...)$axes$x)
  alone <- parts(panel(c(40, 46)))
  expect_equal(alone[1L, ], c(0, 40))
  expect_true(alone[2L, 1L] > 40 && alone[2L, 1L] < 46 && alone[2L, 2L] > 46)
  expect_equal(parts(panel(c(20, 40))), rbind(c(0, 20), c(40, 46)))
  expect_null(parts(panel(NULL)))
  # A window that ends before the gap has an ordinary axis.
  expect_null(parts(panel(c(40, 46)), xlim = c(0, 30)))
  expect_equal(parts(combine_plots(panel(c(40, 46)), panel(c(40, 46)), labels = c("a", "b"))), alone)
  # Short lines on both sides, and a gap much shorter than the axis
  expect_true(all(diff(t(parts(panel(c(40, 46)), xlim = c(40, 46)))) > 0))
  narrow <- parts(bt_plot_spec("distribution", list(list(type = "spike", role = "prior", group = "g", data = data.frame(x = 5, mass = 1))),
    axes = list(x = list(limits = c(0, 101), gap = c(100, 101), fixed_ticks = c(0, 50, 100, 101), fixed_labels = c(0, 50, 100, "Inf"))),
    metadata = list(fixed_x_ticks = TRUE)))
  expect_gt(narrow[2L, 1L], narrow[1L, 2L])
  for (gap in list(c(46, 40), c(40, NA), 40, "a")) expect_error(panel(gap), "two increasing finite positions", class = "BayesTools_plot_input")
  expect_error(combine_plots(panel(c(40, 46)), panel(NULL), labels = c("a", "b")), class = "BayesTools_plot_input")
  expect_identical(.bt_axis_labels(c("-Inf", "0", "Inf")), as.expression(list(quote(-infinity), "0", quote(infinity))))
  expect_identical(.bt_axis_labels(c("0", "1")), c("0", "1"))
  chart <- ggplot2::ggplot_build(bt_draw_plot(panel(c(40, 46)), "ggplot"))
  expect_identical(chart$layout$panel_params[[1L]]$x$get_labels()[[4L]], quote(infinity))
  drawn <- chart$data
  expect_true(any(vapply(drawn, function(d) identical(as.numeric(d$xend), as.numeric(alone[, 2L])), logical(1))))
  # The line stays at the bottom of a reversed vertical axis.
  series <- bt_plot_spec("series", list(list(type = "line", role = "posterior", group = "g", data = data.frame(x = c(0, 40), y = c(0, 1)))),
    axes = list(x = list(limits = c(0, 46), gap = c(40, 46), fixed_ticks = c(0, 20, 40, 46), fixed_labels = c(0, 20, 40, "Inf"))),
    metadata = list(fixed_x_ticks = TRUE))
  edges <- lapply(list(c(0, 1), c(1, 0)), function(ylim) {
    drawn <- ggplot2::ggplot_build(bt_draw_plot(series, "ggplot", ylim = ylim))$data
    unique(as.numeric(Filter(function(d) identical(as.numeric(d$xend), as.numeric(alone[, 2L])), drawn)[[1L]]$y))
  })
  expect_identical(edges, list(-Inf, -Inf))
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  expect_no_error(bt_draw_plot(panel(c(40, 46)), "base"))
})
