# ---------------------------------------------------------------------------
# Shared helpers for non-single-cell modality adapters (bulk, spatial).
# These are internal: they only normalise input shape and model coverage, and
# deliberately do not change the rank-normalised representation the models
# were trained on.
# ---------------------------------------------------------------------------

# Coerce a matrix / data.frame / data.table into a numeric genes x samples
# matrix. A data.table (or a data.frame whose first column is non-numeric) is
# assumed to carry gene identifiers in its first column.
.px_as_gene_matrix <- function(expr, gene_col = NULL) {
  if (inherits(expr, "data.table") || is.data.frame(expr)) {
    df <- as.data.frame(expr, stringsAsFactors = FALSE)
    if (is.null(gene_col)) {
      first <- df[[1L]]
      if (!is.numeric(first)) {
        gene_col <- colnames(df)[1L]
      }
    }
    if (!is.null(gene_col)) {
      genes <- as.character(df[[gene_col]])
      df <- df[, setdiff(colnames(df), gene_col), drop = FALSE]
      m <- as.matrix(df)
      rownames(m) <- genes
    } else {
      m <- as.matrix(df)
    }
  } else {
    m <- as.matrix(expr)
  }

  storage.mode(m) <- "double"
  if (is.null(rownames(m))) {
    cli::cli_abort("Expression matrix must have gene identifiers as row names.")
  }
  m
}

# Collapse duplicated gene symbols by averaging, so rank normalisation and
# model feature matching see one row per gene.
.px_collapse_duplicate_genes <- function(m) {
  if (!anyDuplicated(rownames(m))) {
    return(m)
  }
  g <- rownames(m)
  sums <- rowsum(m, group = g)
  cnt <- as.numeric(table(g)[rownames(sums)])
  message(
    "Averaging ",
    sum(duplicated(g)),
    " duplicated gene rows before prediction."
  )
  sums / cnt
}

# Log-transform raw counts when the caller did not specify the scale.
# The auto rule is deliberately conservative: only integer-like, non-negative
# values with a maximum above 30 are treated as counts. This avoids logging
# microarray / already-log-normalised matrices whose scale can also exceed 30.
.px_log_transform_auto <- function(m, method = c("auto", "none", "log1p")) {
  method <- match.arg(method)
  if (method == "none") {
    return(m)
  }
  if (method == "log1p") {
    return(log1p(m))
  }

  finite <- is.finite(m)
  if (!any(finite)) {
    return(m)
  }
  values <- m[finite]
  looks_like_counts <- min(values) >= 0 &&
    max(values) > 30 &&
    mean(abs(values - round(values)) < 1e-8) > 0.9

  if (looks_like_counts) log1p(m) else m
}

# Keep only models whose features are present in the input, mirroring
# predict_drugs()'s 50% missing-feature rule but failing gracefully (drop the
# model) instead of aborting the whole prediction.
.px_filter_models_by_coverage <- function(models, expr, min_coverage = 0.5) {
  if (is.null(models)) {
    cli::cli_abort("models must not be NULL.")
  }

  # Accept a single model object as well as a named list, matching predict_drugs().
  if (!is.null(models$model)) {
    drug_name <- attr(models, "drug_name")
    if (is.null(drug_name)) {
      drug_name <- "drug1"
    }
    models <- stats::setNames(list(models), drug_name)
  }

  if (!is.list(models) || is.null(names(models))) {
    cli::cli_abort(
      "models must be a named list of model objects, or a single model object."
    )
  }

  rn <- rownames(expr)
  rn_made <- make.names(rn, unique = TRUE)

  coverage <- vapply(
    models,
    function(m) {
      if (is.null(m) || is.null(m$model) || is.null(m$model$coefnames)) {
        return(0)
      }
      coef <- m$model$coefnames
      hit <- coef %in% rn
      if (!all(hit)) {
        hit <- hit | make.names(coef, unique = TRUE) %in% rn_made
      }
      mean(hit)
    },
    numeric(1)
  )

  keep <- coverage >= min_coverage
  if (!all(keep)) {
    warning(
      "Dropping ",
      sum(!keep),
      " model(s) with <",
      round(100 * min_coverage),
      "% feature coverage: ",
      paste(names(models)[!keep], collapse = ", "),
      call. = FALSE
    )
  }

  models[keep]
}
