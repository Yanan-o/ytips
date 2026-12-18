test_that("plotting helpers return usable objects", {
  expect_length(color_y(5), 5)
  expect_s3_class(theme_y(), "theme")
  expect_s3_class(ytips:::no_legend, "theme")

  p <- ggplot2::ggplot(mtcars, ggplot2::aes(wt, mpg)) +
    ggplot2::geom_point()

  expect_s3_class(
    y_ggsave(
      p,
      plot.background = ggplot2::element_rect(fill = "white", linewidth = 0)
    ),
    "ggplot"
  )

  path <- tempfile("ytips-plot")
  expect_invisible(y_ggsave(p, save = path))
  expect_true(file.exists(paste0(path, ".tiff")))

  invisible(capture.output(
    expect_s3_class(y_ggsave(list(p, p), nrow = 1), "patchwork")
  ))
  invisible(capture.output(
    expect_s3_class(y_ggsave(list(p, p, p), spacer = 2, show.legend = c(3, 4)), "patchwork")
  ))
  expect_error(y_ggsave(list(p, p), show.legend = 3), "panel positions")

  expect_s3_class(
    y_classplot(mtcars[, c("mpg", "cyl", "am")], plot = "bar"),
    "ggplot"
  )
})

test_that("plotting exposes consistent line and point arguments", {
  expect_false("..." %in% names(formals(y_classplot)))
  expect_true("..." %in% names(formals(y_fit_classplot)))
  expect_true("..." %in% names(formals(y_fit_partial_plot)))

  expect_true(all(c("line.width", "point.size") %in%
    names(formals(y_classplot))))
  expect_true(all(c("rr.loc", "rr.inc") %in%
    names(formals(y_fit_classplot))))
  expect_true(all(c("line.width", "line.alpha", "point.size", "point.alpha", "rr.loc", "rr.inc") %in%
    names(formals(y_fit_linesplot))))
  expect_true(all(c("line.width", "line.alpha") %in%
    names(formals(y_fit_addline))))
})

test_that("spacers do not affect shared axes or panel titles", {
  p <- ggplot2::ggplot(mtcars, ggplot2::aes(wt, mpg)) + ggplot2::geom_point()
  invisible(capture.output(
    result <- y_ggsave(
      list(p, p, p, p),
      spacer = 2,
      x.axis = FALSE,
      y.axis = FALSE,
      x.lab = FALSE,
      y.lab = FALSE,
      title.p = letters[1:4]
    )
  ))

  expect_s3_class(result[[2]], "spacer")
  expect_true(inherits(result[[1]]$theme$axis.text.x, "element_blank"))
  expect_false(inherits(result[[1]]$theme$axis.text.y, "element_blank"))
  expect_true(inherits(result[[3]]$theme$axis.text.x, "element_blank"))
  expect_false(inherits(result[[3]]$theme$axis.text.y, "element_blank"))
  expect_false(inherits(result[[4]]$theme$axis.text.x, "element_blank"))
  expect_true(inherits(result[[4]]$theme$axis.text.y, "element_blank"))
  expect_false(inherits(result[[5]]$theme$axis.text.x, "element_blank"))
  expect_false(inherits(result[[5]]$theme$axis.text.y, "element_blank"))
  expect_equal(vapply(c(1, 3, 4, 5), function(i) result[[i]]$labels$title, character(1)),
    letters[1:4])

  invisible(capture.output(
    trailing <- y_ggsave(list(p, p, p, p), spacer = 5, x.axis = FALSE)
  ))
  expect_true(inherits(trailing[[1]]$theme$axis.text.x, "element_blank"))
  expect_true(inherits(trailing[[2]]$theme$axis.text.x, "element_blank"))
  expect_false(inherits(trailing[[3]]$theme$axis.text.x, "element_blank"))
  expect_false(inherits(trailing[[4]]$theme$axis.text.x, "element_blank"))
  expect_s3_class(trailing[[5]], "spacer")
})

test_that("y_corrplot handles negative-only limits", {
  df <- data.frame(
    name_x = rep(c("a", "b"), each = 2),
    name_y = rep(c("a", "b"), 2),
    value = c(-1, -0.5, -0.5, -1),
    p.sig = "*"
  )

  p <- y_corrplot(df, fill.lim = c(-1, -0.2))
  built <- ggplot2::ggplot_build(p)
  expect_false(anyNA(built$data[[2]]$size))
  expect_gt(length(unique(built$data[[2]]$size)), 1)
})

test_that("y_corrplot handles values at the default scale boundary", {
  df <- data.frame(
    name_x = c("a", "b"),
    name_y = c("b", "a"),
    value = c(0.1, 0.7)
  )

  built <- ggplot2::ggplot_build(y_corrplot(df))
  expect_false(anyNA(built$data[[2]]$size))
})

test_that("partial plots support lm and lmer model options", {
  set.seed(1)
  df <- data.frame(
    block = rep(1:6, each = 4),
    x1 = stats::rnorm(24),
    x2 = stats::rnorm(24)
  )
  df$response <- df$x1 + 0.3 * df$x2 + stats::rnorm(24)

  lm_fit <- stats::lm(response ~ x1 + x2, data = df)
  lm_result <- y_fit_partial_plot(
    lm_fit,
    x.fixed = "x1"
  )
  expect_s3_class(lm_result$plot, "ggplot")

  lmer_fit <- lmerTest::lmer(
    response ~ x1 + x2 + (1 | block),
    data = df
  )
  lmer_result <- suppressWarnings(y_fit_partial_plot(
    lmer_fit,
    x.fixed = "x1"
  ))
  expect_s3_class(lmer_result$plot, "ggplot")
  expect_true(all(c("residual.y", "residual.x.fixed") %in%
    names(lmer_result$df_resid)))
})

test_that("line plots combine multiple mixed models", {
  fits <- list(
    "All sample" = lmerTest::lmer(
      Reaction ~ Days + (1 | Subject),
      data = lme4::sleepstudy
    ),
    "Func all" = lmerTest::lmer(
      Reaction ~ Days + (1 | Subject),
      data = lme4::sleepstudy
    ),
    "Func x" = lmerTest::lmer(
      Reaction ~ Days + (1 | Subject),
      data = lme4::sleepstudy
    )
  )

  plot <- suppressWarnings(y_fit_linesplot(
    fits,
    cols = color_y(3),
    show.se = TRUE
  ))
  expect_s3_class(plot, "ggplot")
})

test_that("decomposition plots accept custom response columns", {
  set.seed(2)
  df <- data.frame(
    block = rep(1:6, each = 4),
    pred1 = stats::rnorm(24),
    pred2 = stats::rnorm(24)
  )
  df$response <- df$pred1 + 0.5 * df$pred2 + stats::rnorm(24)
  df$between <- df$pred1 + stats::rnorm(24, sd = 0.1)
  df$within <- df$pred2 + stats::rnorm(24, sd = 0.1)
  lmer_fit <- lmerTest::lmer(
    response ~ pred1 + pred2 + (1 | block),
    data = df
  )

  result <- suppressWarnings(y_fit_decomposition_plot(
    lmer_fit,
    y1 = "between",
    y2 = "within",
    name.yy = c("component 1", "component 2")
  ))
  expect_s3_class(result$plot, "ggplot")
  expect_equal(nrow(result$df_p), 2)
  expect_equal(result$df_p$name, c("component 1", "component 2"))
  expect_equal(sum(result$df_p$explanatory.power), 1)

  lm_result <- y_fit_decomposition_plot(
    stats::lm(response ~ pred1 + pred2, data = df),
    y1 = "between",
    y2 = "within"
  )
  expect_s3_class(lm_result$plot, "ggplot")
  expect_equal(sum(lm_result$df_p$explanatory.power), 1)

  interaction_result <- y_fit_decomposition_plot(
    stats::lm(response ~ pred1 * pred2, data = df),
    y1 = "between",
    y2 = "within"
  )
  expect_s3_class(interaction_result$plot, "ggplot")
})
