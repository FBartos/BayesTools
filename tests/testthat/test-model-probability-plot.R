skip_if_not_test_profile(c("unit", "visual"))

.model_probability_plot_fixture <- function(){

  probabilities <- c(model_3 = 0.25, model_1 = 0.5, model_2 = 0.25, model_zero = 0)
  cells <- data.frame(
    model = rep(rev(names(probabilities)), 4L),
    row = rep(c("tau", "mu", "loc", "bias"), each = 4L),
    label = rep(c("Heterogeneity", "Effect", "Dose", "Publication bias"), each = 4L),
    group = rep(c("Components", "Components", "Location", "Components"), each = 4L),
    state = c("excluded", "included", "excluded", "included",
              "excluded", "negative", "positive", "positive",
              "excluded", "positive", "excluded", "positive",
              "negative", "adjustment", "excluded", "adjustment")
  )
  list(probabilities = probabilities, cells = cells, col = c(adjustment = "#6C4590"))
}

test_that("model strips preserve posterior masses and declared tie and row order", {
  skip_if_not_test_profile("unit")
  fixture <- .model_probability_plot_fixture()
  probabilities <- fixture$probabilities
  probabilities["model_1"] <- 0.5 - 1e-10
  data <- .model_probability_plot_data(
    probabilities, fixture$cells, TRUE, c(loc = "Dose (mg)"), TRUE,
    fixture$col, c(adjustment = "Selection model"), separator_probability = 0
  )
  first_row <- data$cells[data$cells$row == "tau", ]
  models <- c("model_1", "model_3", "model_2")
  ends <- c(0, cumsum(unname(probabilities[models])))

  expect_identical(first_row$model, models)
  expect_identical(first_row$xmin, ends[1:3])
  expect_identical(first_row$xmax, ends[2:4])
  expect_identical(data$boundaries$xmin, rep(ends[2:3], 4L))
  # Separators are half-transparent strokes composited over their neighbouring fills:
  # grey between white and black, pale between two black fills.
  expect_identical(data$boundaries$colour[1:2], c("#7D8388", "#929292"))
  expect_true(all(grepl("^#[[:xdigit:]]{6}$", data$boundaries$colour)))
  # Axis ticks mark every model split; separators are opt-in and bound the models
  # with at least the requested probability.
  expect_identical(data$model_ticks, ends[2:3])
  args <- list(probabilities, fixture$cells, TRUE, NULL, TRUE, fixture$col, NULL)
  expect_identical(nrow(do.call(.model_probability_plot_data, args)$boundaries), 0L)
  wide <- do.call(.model_probability_plot_data, c(args, separator_probability = 0.3))
  expect_identical(wide$boundaries$xmin, rep(ends[2], 4L))
  expect_identical(do.call(.model_probability_plot_data, c(args, model_ticks = FALSE))$model_ticks, numeric())
  expect_identical(data$rows$row, c("tau", "mu", "loc", "bias"))
  expect_identical(data$rows$label, c("Heterogeneity", "Effect", "Dose (mg)", "Publication bias"))
  expect_identical(data$runs$label, c("Components", "Location", "Components"))
  expect_identical(data$runs$y, c(3.5, 2, 1))
  expect_identical(data$row_rules$group_boundary, c(FALSE, TRUE, TRUE))
  expect_identical(unname(data$palette["adjustment"]), "#6C4590")
  expect_identical(unname(data$legend_labels["adjustment"]), "Selection model")

  one_row <- fixture$cells[fixture$cells$row == "bias", ]
  ascending <- .model_probability_plot_data(
    fixture$probabilities, one_row, FALSE, NULL, FALSE, fixture$col, NULL
  )
  expect_identical(ascending$cells$model, c("model_3", "model_2", "model_1"))
  expect_identical(ascending$cells$xmax, c(0.25, 0.5, 1))
  expect_identical(names(ascending$palette), c("excluded", "adjustment"))
  # The larger neighbour decides: 0.25 | 0.25 is omitted, 0.25 | 0.5 is kept at the exact threshold.
  ascending_args <- list(fixture$probabilities, one_row, FALSE, NULL, FALSE, fixture$col, NULL)
  threshold <- do.call(.model_probability_plot_data, c(ascending_args, separator_probability = 0.5))
  expect_identical(threshold$boundaries$xmin, 0.5)
  # A stroke over a translucent fill stays translucent; its background is unknown.
  ascending_args[[6L]] <- c(fixture$col, excluded = "#FFFFFF80")
  translucent <- do.call(.model_probability_plot_data, c(ascending_args, separator_probability = 0))
  expect_identical(translucent$boundaries$xmin, c(0.25, 0.5))
  expect_match(translucent$boundaries$colour[1L], "^#[[:xdigit:]]{6}$")
  expect_identical(translucent$boundaries$colour[2L], "#68747E80")
  # A threshold that selects no separator, and a single model, give the empty boundary set.
  none <- do.call(.model_probability_plot_data, c(ascending_args, separator_probability = 1))
  only_cell <- one_row[1L, ]
  only_cell$model <- "only"
  single <- .model_probability_plot_data(c(only = 1), only_cell, FALSE, NULL, TRUE, fixture$col, NULL,
                                         separator_probability = 0)
  omitted <- do.call(.model_probability_plot_data, ascending_args)
  expect_identical(none$boundaries, omitted$boundaries)
  expect_identical(lapply(single$boundaries, class), lapply(omitted$boundaries, class))
  expect_identical(nrow(single$boundaries), 0L)
  # Pale or dark strokes follow the released brightness rule at the cutoff.
  ascending_args[[6L]] <- c(excluded = "#1B02CA78", adjustment = "#1B02CA78")
  cutoff <- do.call(.model_probability_plot_data, c(ascending_args, separator_probability = 0))
  expect_identical(cutoff$boundaries$colour, rep("#68747E80", 2L))
})

test_that("the public model probability plot dispatches and preserves row count", {
  skip_if_not_test_profile("unit")
  fixture <- .model_probability_plot_fixture()
  cells <- fixture$cells[fixture$cells$row != "mu", ]
  p <- plot_model_probabilities(
    fixture$probabilities, cells, group_labels = TRUE, col = fixture$col,
    legend = TRUE, legend_position = "top", plot_type = "ggplot"
  )
  expect_s3_class(p, "ggplot")
  expect_identical(attr(p, "n_rows", exact = TRUE), 3L)
  expect_identical(p$theme$legend.position, "top")
  expect_identical(p$scales$get_scales("x")$minor_breaks, c(0.5, 0.75))
  built <- ggplot2::ggplot_build(p)
  expect_identical(nrow(built$layout$layout), 3L)
  separators <- built$data[[4L]]
  separators <- separators[order(separators$PANEL, -separators$y), ]
  expect_identical(as.integer(separators$PANEL), c(1L, 2L, 2L, 3L))
  expect_identical(separators$y, c(2.5, 2.5, 1.5, 1.5))
  expect_identical(
    built$layout$panel_params[[1L]]$x$get_labels(),
    c("0", "0.25", "0.50", "0.75", "1")
  )
  expect_no_warning(ggplot2::ggplotGrob(p))

  ungrouped <- cells[setdiff(names(cells), "group")]
  p <- plot_model_probabilities(fixture$probabilities, ungrouped, "ggplot", group_labels = TRUE, col = fixture$col)
  expect_identical(attr(p, "n_rows", exact = TRUE), 3L)
  expect_identical(nrow(ggplot2::ggplot_build(p)$layout$layout), 1L)

  one_cell <- data.frame(model = "m", row = "tau", label = "Heterogeneity", group = "", state = "included")
  p <- plot_model_probabilities(c(m = 1), one_cell, legend = TRUE, plot_type = "ggplot")
  expect_identical(attr(p, "n_rows", exact = TRUE), 1L)
  expect_no_warning(ggplot2::ggplotGrob(p))

  output <- tempfile(fileext = ".pdf")
  withr::defer(unlink(output))
  withr::local_pdf(output)
  margin <- graphics::par("mai")
  base <- withVisible(plot_model_probabilities(
    fixture$probabilities, cells, group_labels = TRUE, col = fixture$col, legend = TRUE
  ))
  expect_identical(base, list(value = NULL, visible = FALSE))
  expect_identical(graphics::par("mai"), margin)
})

test_that("base row labels are positioned using the current layout panel", {
  skip_if_not_test_profile("unit")
  probabilities <- c(a = 0.6, b = 0.4)
  cells <- data.frame(model = names(probabilities), row = "effect", label = "Effect",
                      state = c("positive", "negative"))
  withr::local_pdf(file = NULL, width = 9, height = 4)
  draw_text <- graphics::text
  label_gaps <- numeric()
  testthat::local_mocked_bindings(
    text = function(x, y, labels, ...){
      if(identical(labels, "Effect")){
        label_gaps <<- c(label_gaps, diff(graphics::grconvertX(c(x, 0), "user", "inches")))
      }
      draw_text(x, y, labels, ...)
    },
    .package = "graphics"
  )
  plot_model_probabilities(probabilities, cells)
  graphics::layout(matrix(1:2, 1L), widths = c(1, 3))
  graphics::plot.new()
  graphics::plot.new()
  plot_model_probabilities(probabilities, cells)
  plot_model_probabilities(probabilities, cells)

  expect_equal(label_gaps, rep(0.1, 3L))
})

test_that("base plots reject margins that leave no room for the panel", {
  skip_if_not_test_profile("unit")
  cells <- data.frame(model = "m", row = "effect", label = strrep("Long row label ", 5L), state = "included")
  withr::local_pdf(file = NULL, width = 2, height = 2)
  margins <- graphics::par("mai")
  expect_error(
    plot_model_probabilities(c(m = 1), cells),
    "The current figure is too small for the plot margins. Enlarge the graphics device or shorten the labels.",
    fixed = TRUE
  )
  expect_identical(graphics::par("mai"), margins)
})

test_that("states wholly beyond the probability axis are absent from the legend", {
  skip_if_not_test_profile("unit")
  probabilities <- c(a = 0.6, b = 0.40000001, c = 1e-9)
  cells <- data.frame(
    model = names(probabilities), row = "effect", label = "Effect", group = "",
    state = c("positive", "negative", "included")
  )
  p <- plot_model_probabilities(probabilities, cells, legend = TRUE, plot_type = "ggplot")
  expect_identical(p$scales$get_scales("fill")$breaks, c("positive", "negative"))
  expect_identical(p$data$xmax, cumsum(unname(probabilities[1:2])))
})

test_that("legend keys follow the requested edge and omit states labelled on their rows", {
  skip_if_not_test_profile("unit")
  fixture <- .model_probability_plot_fixture()
  withr::local_pdf(file = NULL, width = 10, height = 4)
  draw_legend <- graphics::legend
  base_legend <- NULL
  testthat::local_mocked_bindings(
    legend = function(..., plot = TRUE){
      result <- draw_legend(..., plot = plot)
      if(plot) base_legend <<- result$text
      result
    }, .package = "graphics"
  )
  for(side in c("bottom", "top", "left", "right")){
    args <- list(model_probabilities = fixture$probabilities, cells = fixture$cells,
                 col = fixture$col, legend = TRUE, legend_position = side,
                 state_labels = c(adjustment = NA_character_))
    do.call(plot_model_probabilities, args)
    p <- do.call(plot_model_probabilities, c(args, list(plot_type = "ggplot")))
    scale <- p$scales$get_scales("fill")
    expect_identical(scale$breaks, c("excluded", "positive", "negative", "included"))
    expect_identical(unname(scale$palette(5)["adjustment"]), "#6C4590")
    grid <- ggplot2::ggplotGrob(p)
    box <- match(paste0("guide-box-", side), grid$layout$name)
    if(is.na(box)) box <- match("guide-box", grid$layout$name)
    guide <- grid$grobs[[box]]$grobs[[1L]]$layout
    labels <- guide[startsWith(guide$name, "label"), ]
    horizontal <- side %in% c("bottom", "top")
    expect_length(unique(labels$t), if(horizontal) 1L else 4L)
    expect_length(unique(labels$l), if(horizontal) 4L else 1L)
    expect_length(unique(base_legend$y), if(horizontal) 1L else 4L)
    expect_length(unique(base_legend$x), if(horizontal) 4L else 1L)
  }

  white <- .model_probability_plot_data(
    fixture$probabilities, fixture$cells, FALSE, NULL, TRUE, c(adjustment = "white"),
    c(adjustment = NA_character_)
  )
  expect_identical(unique(white$outlined$state), "adjustment")
  expect_identical(white$outlined$model, white$cells$model[white$cells$state == "adjustment"])
  expect_false("adjustment" %in% names(white$legend_labels))

  only <- data.frame(model = "m", row = "prior", label = "Normal prior", state = "adjustment")
  base_legend <- NULL
  plot_model_probabilities(c(m = 1), only, col = fixture$col, legend = TRUE,
                           state_labels = c(adjustment = NA_character_))
  expect_null(base_legend)
  p <- plot_model_probabilities(c(m = 1), only, "ggplot", col = fixture$col, legend = TRUE,
                                state_labels = c(adjustment = NA_character_))
  expect_identical(p$theme$legend.position, "none")
  expect_no_warning(ggplot2::ggplotGrob(p))
})

test_that("the public model probability plot rejects invalid inputs", {
  skip_if_not_test_profile("unit")
  fixture <- .model_probability_plot_fixture()
  probabilities <- fixture$probabilities
  cells <- fixture$cells
  expect_error(plot_model_probabilities(probabilities * 0.8, cells),
               "The 'model_probabilities' argument must sum to one.", fixed = TRUE)
  expect_error(plot_model_probabilities(probabilities, cells, separator_probability = 1.5),
               "separator_probability", fixed = TRUE)
  expect_error(plot_model_probabilities(probabilities, cells, model_ticks = NA),
               "model_ticks", fixed = TRUE)
  expect_error(plot_model_probabilities(unname(probabilities), cells),
               "The 'model_probabilities' argument must have unique, nonempty names.", fixed = TRUE)
  expect_error(plot_model_probabilities(probabilities, cells[-1L, ]),
               "The 'cells' argument must contain exactly one cell for each model and row.", fixed = TRUE)
  expect_error(plot_model_probabilities(probabilities, cells[c(2L, 2:nrow(cells)), ]),
               "The 'cells' argument must contain exactly one cell for each model and row.", fixed = TRUE)
  cells$label[2L] <- "Inconsistent"
  expect_error(plot_model_probabilities(probabilities, cells),
               "The 'label' and 'group' in 'cells' must be constant within each row.", fixed = TRUE)
  cells <- fixture$cells
  cells$group[2L] <- NA_character_
  expect_error(plot_model_probabilities(probabilities, cells),
               "The 'cells$group' argument cannot contain NA/NaN values.", fixed = TRUE)
  expect_error(plot_model_probabilities(probabilities, fixture$cells),
               "Supply a colour in 'col' for each state without a default: 'adjustment'.", fixed = TRUE)
  expect_error(plot_model_probabilities(probabilities, fixture$cells, col = c(adjustment = "invalid")),
               "The 'col' argument must contain valid R colours.", fixed = TRUE)
  expect_error(plot_model_probabilities(probabilities, fixture$cells, labels = c(eta = "Wrong ID"),
                                        col = fixture$col),
               "The 'labels' argument must contain nonempty labels keyed by displayed row IDs.", fixed = TRUE)
})

# Swatch positions at a rounding boundary can differ by one 0.01 pt SVG unit.
# Compare their x coordinates in those units and every other attribute as text.
.compare_model_legend_svg <- function(old, new){

  old <- readLines(old, warn = FALSE)
  new <- readLines(new, warn = FALSE)
  if(length(old) != length(new)){
    return(FALSE)
  }
  different <- old != new
  swatches <- function(lines){
    pattern <- "^<rect x='([0-9]+[.][0-9]{2})' (.*stroke: #[[:xdigit:]]+; fill:.*)$"
    strcapture(pattern, lines, list(x = double(), attributes = character()))
  }
  old <- swatches(old[different])
  new <- swatches(new[different])
  !anyNA(old$x) && !anyNA(new$x) && identical(old$attributes, new$attributes) &&
    all(abs(round(100 * old$x) - round(100 * new$x)) <= 1)
}

test_that("the model probability matrix renders in both graphics backends", {
  skip_if_not_test_profile("visual")
  skip_if_not_installed("vdiffr")
  fixture <- .model_probability_plot_fixture()
  row_order <- c("mu", "tau", "bias", "loc")
  cells <- fixture$cells[order(match(fixture$cells$row, row_order)), ]

  vdiffr::expect_doppelganger("model probabilities ggplot", plot_model_probabilities(
    fixture$probabilities, cells, labels = c(loc = "Dose (mg)"), group_labels = TRUE,
    col = fixture$col, state_labels = c(adjustment = "Selection model"),
    legend = TRUE, legend_position = "top", plot_type = "ggplot"
  ))
  svg <- tempfile(fileext = ".svg")
  withr::defer(unlink(svg))
  vdiffr::write_svg(function(){
    plot_model_probabilities(
      fixture$probabilities, cells, labels = c(loc = "Dose (mg)"), group_labels = TRUE,
      col = fixture$col, state_labels = c(adjustment = "Selection model"), legend = TRUE,
      separator_probability = 0
    )
  }, svg, "model probabilities base")
  expect_snapshot_file(svg, "model-probabilities-base.svg", compare = .compare_model_legend_svg)

  # Model splits away from the probability ticks draw as shorter ggplot minor ticks.
  splits <- data.frame(model = c("a", "b", "c"), row = "mu", label = "Effect",
                       state = c("positive", "positive", "excluded"))
  vdiffr::expect_doppelganger("model split ticks ggplot", plot_model_probabilities(
    c(a = 0.45, b = 0.35, c = 0.2), splits, plot_type = "ggplot"
  ))
})
