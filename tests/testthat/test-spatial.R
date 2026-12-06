# =============================================================================
# Spatial modality adapter tests
# =============================================================================

fake_spatial_models <- function() {
  set.seed(7)
  df <- data.frame(
    y = stats::rnorm(20),
    g1 = stats::rnorm(20),
    g2 = stats::rnorm(20)
  )
  fit <- stats::lm(y ~ g1 + g2, data = df)
  fit$coefnames <- c("g1", "g2")
  list(drugA = list(model = fit))
}

spatial_fixture <- function() {
  xy <- as.matrix(expand.grid(x = 0:2, y = 0:2))
  rownames(xy) <- paste0("s", seq_len(nrow(xy)))
  m <- matrix(
    stats::rnorm(5 * nrow(xy), mean = 10, sd = 2),
    nrow = 5,
    dimnames = list(paste0("g", 1:5), rownames(xy))
  )
  list(expr = m, coords = xy)
}

test_that("prepare_spatial_data builds spot and region profiles", {
  fx <- spatial_fixture()
  prep <- prepare_spatial_data(
    fx$expr,
    coords = fx$coords,
    region_method = "grid",
    grid_size = 1
  )

  expect_equal(ncol(prep$spot_expression_rnorm), 9L)
  expect_equal(nrow(prep$spot_meta), 9L)
  expect_equal(ncol(prep$region_expression_rnorm), 9L)
  expect_true(all(grepl("@@", prep$region_clone_keys)))
  expect_equal(nrow(prep$clone_counts), 1L)
})

test_that("predict_spatial returns spot, region and sample outputs", {
  fx <- spatial_fixture()
  prep <- prepare_spatial_data(
    fx$expr,
    coords = fx$coords,
    region_method = "kmeans",
    n_regions = 3,
    seed = 1
  )
  models <- fake_spatial_models()

  spot_pred <- predict_spatial(models, prep, level = "spot")
  expect_equal(nrow(spot_pred), 9L)
  expect_true("drugA" %in% colnames(spot_pred))

  region_pred <- predict_spatial(models, prep, level = "region")
  expect_equal(nrow(region_pred), ncol(prep$region_expression_rnorm))
  expect_true(all(
    c("region_key", "region", "drugA") %in% colnames(region_pred)
  ))

  sample_pred <- predict_spatial(models, prep, level = "sample")
  expect_equal(nrow(sample_pred), 1L)
  expect_true("drugA" %in% colnames(sample_pred))
})

test_that("tumour-content filtering removes low-content spots", {
  fx <- spatial_fixture()
  score <- stats::setNames(rep(1, ncol(fx$expr)), colnames(fx$expr))
  score[["s1"]] <- 0

  prep <- prepare_spatial_data(
    fx$expr,
    coords = fx$coords,
    tumor_score = score,
    min_tumor_score = 0.5,
    region_method = "grid",
    grid_size = 1
  )

  expect_equal(nrow(prep$spot_meta), 8L)
  expect_false("s1" %in% prep$spot_meta$spot)
  expect_equal(ncol(prep$region_expression_rnorm), 8L)
})

test_that("spatial adapter accepts a gene column and duplicate genes", {
  xy <- as.matrix(expand.grid(x = 0:1, y = 0:1))
  dt <- data.table::data.table(
    gene = c("g1", "g1", "g2"),
    s1 = c(1, 3, 5),
    s2 = c(2, 4, 6),
    s3 = c(3, 5, 7),
    s4 = c(4, 6, 8)
  )
  prep <- prepare_spatial_data(
    dt,
    coords = xy,
    region_method = "none"
  )
  expect_equal(nrow(prep$spot_expression_rnorm), 2L)
  expect_equal(ncol(prep$region_expression_rnorm), 4L)
})

test_that("predict_spatial errors when no model covers the matrix", {
  m <- matrix(
    stats::rnorm(3 * 4),
    nrow = 3,
    dimnames = list(c("x1", "x2", "x3"), paste0("s", 1:4))
  )
  prep <- prepare_spatial_data(m, region_method = "none")
  expect_error(
    suppressWarnings(predict_spatial(
      fake_spatial_models(),
      prep,
      level = "spot"
    )),
    "No model has enough feature coverage"
  )
})
