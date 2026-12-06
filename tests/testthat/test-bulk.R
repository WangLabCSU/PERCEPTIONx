# =============================================================================
# Bulk modality adapter tests
# =============================================================================

fake_bulk_models <- function() {
  set.seed(42)
  df <- data.frame(
    y = stats::rnorm(20),
    g1 = stats::rnorm(20),
    g2 = stats::rnorm(20)
  )
  fit <- stats::lm(y ~ g1 + g2, data = df)
  # viability_from_model_internal() uses coefnames for feature matching.
  fit$coefnames <- c("g1", "g2")
  list(drugA = list(model = fit))
}

test_that("prepare_bulk_data rank-normalises genes x samples", {
  m <- matrix(
    stats::rnorm(5 * 4, mean = 10, sd = 2),
    nrow = 5,
    dimnames = list(paste0("g", 1:5), paste0("s", 1:4))
  )

  prep <- prepare_bulk_data(m)

  expect_equal(dim(prep$bulk_expression_rnorm), c(5L, 4L))
  expect_true(all(prep$bulk_expression_rnorm >= 0))
  expect_true(all(prep$bulk_expression_rnorm <= 1))
  expect_equal(
    colnames(prep$clone_expression_rnorm),
    paste0("s", 1:4, "@@s", 1:4)
  )
  expect_equal(prep$clone_viability_template$patient, paste0("s", 1:4))
  expect_equal(nrow(prep$clone_counts), 4L)
})

test_that("prepare_bulk_data collapses duplicate genes and reads gene columns", {
  m <- rbind(
    g1 = c(1, 2),
    g1 = c(3, 4),
    g2 = c(5, 6)
  )
  prep <- prepare_bulk_data(m)
  expect_equal(nrow(prep$bulk_expression), 2L)
  expect_equal(unname(prep$bulk_expression["g1", ]), c(2, 3))

  dt <- data.table::data.table(
    gene = c("g1", "g2"),
    s1 = c(1, 2),
    s2 = c(3, 4)
  )
  prep_dt <- prepare_bulk_data(dt)
  expect_equal(rownames(prep_dt$bulk_expression), c("g1", "g2"))
  expect_equal(colnames(prep_dt$bulk_expression), c("s1", "s2"))
})

test_that("predict_bulk returns one row per sample", {
  m <- matrix(
    stats::rnorm(5 * 4, mean = 10, sd = 2),
    nrow = 5,
    dimnames = list(paste0("g", 1:5), paste0("s", 1:4))
  )

  pred <- predict_bulk(fake_bulk_models(), m)

  expect_s3_class(pred, "data.frame")
  expect_equal(nrow(pred), 4L)
  expect_equal(ncol(pred), 1L)
  expect_equal(rownames(pred), paste0("s", 1:4))
  expect_true(all(is.finite(pred[[1L]])))
})

test_that("bulk prepared object works with predict_patients", {
  m <- matrix(
    stats::rnorm(5 * 4, mean = 10, sd = 2),
    nrow = 5,
    dimnames = list(paste0("g", 1:5), paste0("s", 1:4))
  )
  models <- fake_bulk_models()
  prep <- prepare_bulk_data(m)

  clone_pred <- predict_drugs(models, prep$clone_expression_rnorm)
  patient_pred <- predict_patients(
    clone_pred,
    prep,
    mode = "weighted_average",
    zscore = FALSE
  )

  expect_s3_class(patient_pred, "data.frame")
  expect_equal(nrow(patient_pred), 4L)
})

test_that("predict_bulk errors when no model covers the matrix", {
  m <- matrix(
    stats::rnorm(3 * 2),
    nrow = 3,
    dimnames = list(c("x1", "x2", "x3"), c("s1", "s2"))
  )
  expect_error(
    suppressWarnings(predict_bulk(fake_bulk_models(), m)),
    "No model has enough feature coverage"
  )
})
