# ---------------------------------------------------------------------------
# Bulk transcriptomics adapter
#
# The PERCEPTION models were trained on DepMap bulk expression and predict a
# viability score from a rank-normalised profile. A bulk cohort therefore only
# needs an input adapter: collapse duplicate genes, optionally log-transform,
# and rank-normalise each sample. One sample is one prediction unit, so no
# clone aggregation is required.
# ---------------------------------------------------------------------------

#' Prepare bulk expression for PERCEPTIONx prediction
#'
#' Adapter for bulk RNA-seq / microarray cohorts. The models expect a
#' rank-normalised genes x samples matrix; this function performs the three
#' preprocessing steps needed to put a bulk matrix on that scale: duplicate
#' gene collapsing, optional log transformation, and per-sample rank
#' normalisation.
#'
#' The returned object also contains a trivial clone representation
#' (\code{"sample@@sample"} keys with one unit of abundance per sample), so
#' downstream functions that expect clone keys (for example
#' \code{\link[=predict_patients]{predict_patients()}}) can be used without
#' changes.
#'
#' @param expr Numeric matrix, data.frame or data.table with genes as rows and
#'   samples as columns. A data.table/data.frame whose first column is
#'   non-numeric is treated as gene identifiers followed by samples.
#' @param gene_col Optional name of the gene-identifier column.
#' @param log_transform One of \code{"auto"} (default; log1p only when values
#'   look like integer counts, i.e. non-negative, integer-like and max > 30),
#'   \code{"none"} or \code{"log1p"}.
#' @param rank_normalize Logical. Rank-normalise each sample to the 0--1
#'   range. Default \code{TRUE}; keep it \code{TRUE} unless the matrix is
#'   already rank-normalised.
#' @param sample_ids Optional sample names; defaults to the matrix colnames.
#' @param build_clone_counts Logical. Build the identity clone-count table used
#'   by \code{\link[=predict_patients]{predict_patients()}}. The table is
#'   samples x samples and can be large for big cohorts; set to \code{FALSE}
#'   when only \code{\link[=predict_bulk]{predict_bulk()}} is needed.
#'
#' @return A list with
#'   \itemize{
#'     \item \code{bulk_expression}: processed linear-scale matrix
#'     \item \code{bulk_expression_rnorm}: rank-normalised matrix
#'     \item \code{clone_expression_rnorm}: same matrix with
#'       \code{"sample@@sample"} column names
#'     \item \code{clone_counts}: one row per sample, one unit per sample
#'       (or \code{NULL} when \code{build_clone_counts = FALSE})
#'     \item \code{clone_viability_template}: parsed clone keys
#'     \item \code{samples}: sample identifiers
#'   }
#'
#' @examples
#' \dontrun{
#' bulk <- prepare_bulk(tcga_expr) # genes x samples
#' pred <- predict_bulk(models, bulk)
#' }
#' @export
prepare_bulk <- function(
  expr,
  gene_col = NULL,
  log_transform = c("auto", "none", "log1p"),
  rank_normalize = TRUE,
  sample_ids = NULL,
  build_clone_counts = TRUE
) {
  log_transform <- match.arg(log_transform)

  m <- .px_as_gene_matrix(expr, gene_col)
  m <- .px_collapse_duplicate_genes(m)
  m <- .px_log_transform_auto(m, log_transform)

  if (is.null(sample_ids)) {
    sample_ids <- colnames(m)
  }
  if (is.null(sample_ids)) {
    sample_ids <- paste0("sample", seq_len(ncol(m)))
  }
  if (length(sample_ids) != ncol(m)) {
    cli::cli_abort(
      "sample_ids must have one value per column of expr ({ncol(m)}), not {length(sample_ids)}."
    )
  }
  colnames(m) <- make.unique(as.character(sample_ids))

  m_rnorm <- if (rank_normalize) rank_normalization_mat(m) else m
  if (rank_normalize) {
    colnames(m_rnorm) <- colnames(m)
  }

  samples <- colnames(m_rnorm)
  keys <- build_clone_key(samples, samples)
  clone_expr <- m_rnorm
  colnames(clone_expr) <- keys

  clone_counts <- NULL
  if (build_clone_counts) {
    n <- length(samples)
    counts <- matrix(0, nrow = n, ncol = n)
    counts[cbind(seq_len(n), seq_len(n))] <- 1
    dimnames(counts) <- list(samples, keys)
    clone_counts <- data.frame(
      patients = samples,
      counts,
      check.names = FALSE,
      stringsAsFactors = FALSE
    )
    rownames(clone_counts) <- NULL
  }

  list(
    bulk_expression = m,
    bulk_expression_rnorm = m_rnorm,
    clone_expression_rnorm = clone_expr,
    clone_counts = clone_counts,
    clone_viability_template = parse_clone_keys(keys),
    samples = samples
  )
}

#' Predict drug response for bulk samples
#'
#' Thin wrapper around \code{\link[=prepare_bulk]{prepare_bulk()}} and
#' \code{\link[=predict_drugs]{predict_drugs()}}. Lower predicted viability
#' means higher predicted sensitivity.
#'
#' @param models Named list of PERCEPTIONx models (from
#'   \code{\link[=load_model]{load_model()}} or
#'   \code{\link[=train_models]{train_models()}}).
#' @param expr Bulk expression matrix (genes x samples) or an object returned
#'   by \code{\link[=prepare_bulk]{prepare_bulk()}}.
#' @param ... Passed to \code{\link[=prepare_bulk]{prepare_bulk()}}
#'   when \code{expr} is a matrix.
#'
#' @return A data.frame with samples as rows and drugs as columns.
#'
#' @examples
#' \dontrun{
#' pred <- predict_bulk(models, tcga_expr)
#' }
#' @export
predict_bulk <- function(models, expr, ...) {
  prepared <- if (is.list(expr) && !is.null(expr$clone_expression_rnorm)) {
    expr
  } else {
    prepare_bulk(expr, ..., build_clone_counts = FALSE)
  }

  models <- .px_filter_models_by_coverage(
    models,
    prepared$clone_expression_rnorm
  )
  if (!length(models)) {
    cli::cli_abort("No model has enough feature coverage for this bulk matrix.")
  }

  pred <- predict_drugs(models, prepared$clone_expression_rnorm)
  pred <- as.data.frame(pred)
  # predict_drugs() keeps the "sample@@sample" clone keys as row names; bulk
  # users expect the original sample identifiers.
  if (
    !is.null(prepared$samples) &&
      length(prepared$samples) == nrow(pred)
  ) {
    rownames(pred) <- prepared$samples
  }
  pred
}

# Backwards-compatible alias for the prototype name used before the
# prepare_* family was unified.
#' @rdname prepare_bulk
#' @export
prepare_bulk_data <- function(...) prepare_bulk(...)
