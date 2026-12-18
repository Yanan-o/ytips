test_that("ordination helpers run on vegan example data", {
  skip_if_not_installed("vegan")

  data(varespec, package = "vegan")
  data(varechem, package = "vegan")
  spe <- varespec[1:12, 1:20]
  env <- varechem[1:12, 1:3]
  trt <- factor(rep(c("CK", "A", "B"), each = 4))

  expect_s3_class(y_alpha_diversity(spe), "data.frame")
  expect_s3_class(y_pca_plot(spe, trt, cols = color_y(3)), "ggplot")
  expect_s3_class(
    y_pcoa_plot(spe, trt, show.p = 0.1, rr.inc = 0.04),
    "ggplot"
  )
  expect_s3_class(y_rda_plot(spe, trt, env), "ggplot")
  expect_s3_class(y_cca_plot(spe, trt, env), "ggplot")
  expect_s3_class(y_db_rda_plot(spe, trt, env), "ggplot")
})

test_that("ordination forwarding signatures are explicit", {
  expect_false("..." %in% names(formals(ytips:::yy_adonis_summary)))
  expect_false("..." %in% names(formals(ytips:::yy_ord_plot)))

  pcoa.args <- names(formals(y_pcoa_plot))
  nmds.args <- names(formals(y_nmds_plot))
  expect_true(all(c("show.p", "show.adonis.pairs", "rr.loc", "rr.inc", "pair.inc", "...") %in%
    pcoa.args))
  expect_true(all(c("show.p", "show.adonis.pairs", "rr.loc", "rr.inc", "pair.inc", "...") %in%
    nmds.args))
})

test_that("p.adjust defaults to none and adjusts stored p-values", {
  adjusted <- list(
    y_beta_simper = y_beta_simper,
    y_beta_indispecies = y_beta_indispecies,
    y_pcoa_plot = y_pcoa_plot,
    y_nmds_plot = y_nmds_plot,
    y_rda_plot = y_rda_plot,
    y_cca_plot = y_cca_plot,
    y_db_rda_plot = y_db_rda_plot
  )
  expect_true(all(vapply(adjusted, function(x) identical(formals(x)$p.adjust, "none"), logical(1))))
  expect_identical(formals(ytips:::yy_adonis_summary)$p.adjust, "none")

  skip_if_not_installed("vegan")
  set.seed(1)
  spe <- matrix(stats::rpois(60, 3), nrow = 12, ncol = 5,
    dimnames = list(paste0("s", 1:12), paste0("sp", 1:5)))
  env <- data.frame(a = stats::rnorm(12), b = stats::rnorm(12), c = stats::rnorm(12))
  ord <- vegan::rda(spe ~ ., data = env)

  expect_named(ytips:::yy_anova_cca_summary(ord, p.adjust = "none")$arrow.p, "color")
  expect_length(ytips:::yy_envfit_arrow(ord, env, p.adjust = "none"), 4)
})

test_that("indicator species p-values are adjusted in place", {
  skip_if_not_installed("indicspecies")
  set.seed(11)
  spe <- matrix(stats::rpois(60, 3), nrow = 12, ncol = 5,
    dimnames = list(paste0("s", 1:12), paste0("sp", 1:5)))
  trt <- rep(c("A", "B", "C"), each = 4)
  set.seed(2)
  raw <- y_beta_indispecies(spe, trt, p.adjust = "none")
  set.seed(2)
  corrected <- y_beta_indispecies(spe, trt, p.adjust = "bonferroni")

  expect_false("p.adjusted" %in% names(corrected$indval.res))
  expect_equal(corrected$indval.res$p.value,
    stats::p.adjust(raw$indval.res$p.value, method = "bonferroni"))
})

test_that("Price equation plotting uses default colors", {
  spe <- matrix(
    c(1, 2, 0, 1, 3, 1), nrow = 3,
    dimnames = list(c("CK1", "A1", "B1"), c("s1", "s2"))
  )
  price <- y_price_part(spe)

  expect_s3_class(y_price_part_plot(price), "ggplot")
})
