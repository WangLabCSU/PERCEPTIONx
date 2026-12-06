# ---------------------------------------------------------------------------
# Spatial transcriptomics adapter
#
# A spatial spot is a mixture of tumour and microenvironment cells, whereas the
# PERCEPTION models expect a tumour-cell expression profile. The adapter exposes
# two prediction units:
#   * spot   -- each spot is a pseudo-clone, useful for tissue maps but diluted
#              by immune/stromal content;
#   * region -- spatially contiguous spots are merged into regions before
#              prediction, which averages out spot-level mixture noise and is
#              the recommended unit for sample-level calls.
# Region-level predictions remain tissue-level estimates, not pure malignant
# cell sensitivity; validate against bulk/pseudo-bulk data before clinical use.
# ---------------------------------------------------------------------------

.px_assign_spatial_regions <- function(
  coords,
  expr,
  method = c("kmeans", "none", "grid"),
  n_regions = 8L,
  grid_size = NULL,
  seed = 42L
) {
  method <- match.arg(method)
  n <- ncol(expr)

  if (method == "none") {
    return(list(region = colnames(expr), centers = NULL))
  }

  if (method == "grid") {
    if (is.null(coords)) {
      cli::cli_abort("region_method = 'grid' requires spot coordinates.")
    }
    coords <- as.matrix(coords)
    if (ncol(coords) < 2L) {
      cli::cli_abort("coords must have at least two columns (x and y).")
    }
    if (is.null(grid_size)) {
      rng <- apply(coords[, 1:2, drop = FALSE], 2L, function(z) {
        diff(range(z, na.rm = TRUE))
      })
      grid_size <- max(rng, na.rm = TRUE) / sqrt(n_regions)
    }
    bx <- floor(coords[, 1L] / grid_size)
    by <- floor(coords[, 2L] / grid_size)
    return(
      list(region = paste0("x", bx, "_y", by), centers = NULL)
    )
  }

  features <- if (!is.null(coords)) {
    coords <- as.matrix(coords)
    if (ncol(coords) < 2L) {
      cli::cli_abort("coords must have at least two columns (x and y).")
    }
    coords[, 1:2, drop = FALSE]
  } else {
    v <- apply(expr, 1L, stats::var, na.rm = TRUE)
    top <- names(sort(v, decreasing = TRUE))[seq_len(min(2000L, length(v)))]
    t(expr[top, , drop = FALSE])
  }

  # k-means fails when asked for more centres than distinct feature rows.
  k <- min(as.integer(n_regions), nrow(unique(features)))
  if (k < 2L) {
    return(list(region = rep("R1", n), centers = NULL))
  }

  set.seed(seed)
  km <- tryCatch(
    stats::kmeans(features, centers = k, nstart = 10L, iter.max = 50L),
    error = function(e) NULL
  )
  if (is.null(km)) {
    warning(
      "k-means region assignment failed; using one region.",
      call. = FALSE
    )
    return(list(region = rep("R1", n), centers = NULL))
  }

  list(region = paste0("R", km$cluster), centers = km$centers)
}

#' Prepare spatial transcriptomics data for PERCEPTIONx prediction
#'
#' Spatial spots are mixtures of tumour and microenvironment cells, whereas the
#' PERCEPTION models expect a tumour-cell expression profile. This adapter
#' therefore exposes two prediction units:
#'
#' \itemize{
#'   \item \strong{spot}: each spot is treated as a pseudo-clone. Useful for
#'     mapping predicted sensitivity onto the tissue slide, but a spot's
#'     prediction is diluted by immune/stromal content.
#'   \item \strong{region}: spatially contiguous spots are merged into regions
#'     (k-means on coordinates, a square grid, or no merging). Region-level
#'     predictions average out spot-level mixture noise and are the recommended
#'     unit for patient/sample-level calls.
#' }
#'
#' When a per-spot tumour-content score is supplied (for example the
#' \code{"Cancer cell"} abundance from a deconvolution tool), spots below
#' \code{min_tumor_score} are removed and the remaining spots are weighted by
#' tumour content in the sample-level aggregation.
#'
#' @param expr Genes x spots expression matrix (counts, log-normalised values,
#'   or a data.table whose first column holds gene identifiers).
#' @param coords Optional spots x 2 coordinate matrix (Visium pixel or array
#'   coordinates). Required for \code{region_method = "grid"} and strongly
#'   recommended for \code{"kmeans"}.
#' @param spot_meta Optional data.frame of spot metadata, carried through to
#'   the output for plotting. Rows must be in the same order as the columns of
#'   \code{expr}.
#' @param tumor_score Optional named numeric vector of per-spot tumour content.
#'   Names must match the spot column names of \code{expr}.
#' @param min_tumor_score Optional numeric cutoff; spots with
#'   \code{tumor_score < min_tumor_score} are removed.
#' @param region_method One of \code{"kmeans"} (default), \code{"none"} or
#'   \code{"grid"}.
#' @param n_regions Number of spatial regions for \code{"kmeans"} (default 8).
#' @param grid_size Bin side length for \code{"grid"}; derived from the
#'   coordinate range when \code{NULL}.
#' @param sample_id Sample identifier used in clone keys
#'   (\code{"sample@@region"}).
#' @param log_transform \code{"auto"} (default), \code{"none"} or
#'   \code{"log1p"}.
#' @param rank_normalize Logical. Rank-normalise each spot/region profile.
#' @param seed Random seed for k-means.
#'
#' @return A list with
#'   \itemize{
#'     \item \code{spot_expression_rnorm}: rank-normalised genes x spots
#'     \item \code{spot_clone_keys}: \code{"sample@@spot"} keys
#'     \item \code{region_expression_rnorm}: rank-normalised genes x regions
#'     \item \code{region_clone_keys}: \code{"sample@@region"} keys
#'     \item \code{spot_meta}: spot metadata plus \code{region},
#'       \code{spot_key}, \code{region_key}
#'     \item \code{coords}: coordinates kept for plotting
#'     \item \code{clone_counts}, \code{clone_viability_template}: region-level
#'       aggregation inputs expected by \code{\link[=predict_patients]{predict_patients()}}
#'   }
#'
#' @section Caveats:
#' A Visium spot contains several cells. Even after tumour-content filtering,
#' region-level predictions remain a tumour-content-weighted average rather
#' than a pure malignant-cell sensitivity. Report them as tissue-level
#' predictions and validate against bulk/pseudo-bulk cohorts before drawing
#' clinical conclusions.
#'
#' @examples
#' \dontrun{
#' sp <- prepare_spatial(
#'   expr = counts, coords = xy, tumor_score = cancer_abundance,
#'   min_tumor_score = 0.2, region_method = "kmeans", n_regions = 10
#' )
#' maps <- predict_spatial(models, sp, level = "spot")
#' sample_calls <- predict_spatial(models, sp, level = "sample")
#' }
#' @export
prepare_spatial <- function(
  expr,
  coords = NULL,
  spot_meta = NULL,
  tumor_score = NULL,
  min_tumor_score = NULL,
  region_method = c("kmeans", "none", "grid"),
  n_regions = 8L,
  grid_size = NULL,
  sample_id = "sample1",
  log_transform = c("auto", "none", "log1p"),
  rank_normalize = TRUE,
  seed = 42L
) {
  region_method <- match.arg(region_method)
  log_transform <- match.arg(log_transform)

  m <- .px_as_gene_matrix(expr)
  spots <- colnames(m)
  if (is.null(spots)) {
    spots <- paste0("spot", seq_len(ncol(m)))
    colnames(m) <- spots
  }
  m <- .px_collapse_duplicate_genes(m)
  m <- .px_log_transform_auto(m, log_transform)

  if (!is.null(coords)) {
    coords <- as.matrix(coords)
    if (nrow(coords) != ncol(m)) {
      cli::cli_abort(
        "coords must have one row per spot ({ncol(m)}), not {nrow(coords)}."
      )
    }
  }

  # Spot filtering / weighting by tumour content.
  weight <- rep(1, ncol(m))
  names(weight) <- colnames(m)
  if (!is.null(tumor_score)) {
    if (is.null(names(tumor_score))) {
      cli::cli_abort(
        "tumor_score must be a named vector aligned to spot column names."
      )
    }
    weight <- as.numeric(tumor_score[colnames(m)])
    weight[is.na(weight)] <- 0
  }

  keep <- rep(TRUE, ncol(m))
  if (!is.null(min_tumor_score)) {
    if (is.null(tumor_score)) {
      cli::cli_abort("min_tumor_score requires tumor_score.")
    }
    keep <- weight >= min_tumor_score
  }
  if (!any(keep)) {
    cli::cli_abort("No spot passes min_tumor_score.")
  }

  m <- m[, keep, drop = FALSE]
  weight <- weight[keep]
  if (!is.null(coords)) {
    coords <- coords[keep, , drop = FALSE]
  }
  if (!is.null(spot_meta)) {
    spot_meta <- spot_meta[keep, , drop = FALSE]
  }

  # Spot-level rank profiles.
  spot_rnorm <- if (rank_normalize) rank_normalization_mat(m) else m
  if (rank_normalize) {
    colnames(spot_rnorm) <- colnames(m)
  }
  spot_keys <- build_clone_key(sample_id, colnames(spot_rnorm))
  spot_expr <- spot_rnorm
  colnames(spot_expr) <- spot_keys

  # Region assignment on the linear scale.
  reg <- .px_assign_spatial_regions(
    coords = coords,
    expr = m,
    method = region_method,
    n_regions = n_regions,
    grid_size = grid_size,
    seed = seed
  )
  region <- reg$region
  regions <- unique(region)

  # Regions with no tumour weight cannot produce a region profile.
  region_weight <- vapply(
    regions,
    function(r) sum(weight[region == r]),
    numeric(1)
  )
  names(region_weight) <- regions
  drop_region <- region_weight <= 0
  if (any(drop_region)) {
    warning(
      "Dropping ",
      sum(drop_region),
      " region(s) with zero total tumour weight.",
      call. = FALSE
    )
    regions <- regions[!drop_region]
    region_weight <- region_weight[!drop_region]
    if (!length(regions)) {
      cli::cli_abort("All regions have zero tumour weight.")
    }
  }

  keep_region <- region %in% regions
  region_keep <- region[keep_region]
  m_keep <- m[, keep_region, drop = FALSE]
  weight_keep <- weight[keep_region]

  # Region profile = weighted mean of its spots on the linear scale, then
  # rank-normalised per region.
  region_linear <- vapply(
    regions,
    function(r) {
      idx <- region_keep == r
      w <- weight_keep[idx]
      if (sum(w) <= 0) {
        return(rep(NA_real_, nrow(m_keep)))
      }
      as.numeric(m_keep[, idx, drop = FALSE] %*% (w / sum(w)))
    },
    numeric(nrow(m_keep))
  )
  rownames(region_linear) <- rownames(m_keep)
  colnames(region_linear) <- regions

  region_rnorm <- if (rank_normalize) {
    rank_normalization_mat(region_linear)
  } else {
    region_linear
  }
  if (rank_normalize) {
    colnames(region_rnorm) <- regions
  }
  region_keys <- build_clone_key(sample_id, regions)
  region_expr <- region_rnorm
  colnames(region_expr) <- region_keys

  # predict_patients() expects per-region abundance in "sample@@region" columns.
  region_counts <- as.data.frame(
    matrix(
      region_weight,
      nrow = 1L,
      dimnames = list(sample_id, region_keys)
    ),
    check.names = FALSE
  )
  region_counts <- cbind(
    patients = sample_id,
    region_counts,
    stringsAsFactors = FALSE
  )
  rownames(region_counts) <- NULL

  meta <- if (is.null(spot_meta)) {
    data.frame(spot = colnames(m), stringsAsFactors = FALSE)
  } else {
    cbind(
      data.frame(spot = colnames(m), stringsAsFactors = FALSE),
      spot_meta
    )
  }
  meta$region <- region
  meta$spot_key <- spot_keys
  meta$region_key <- build_clone_key(sample_id, region)
  meta$tumor_score <- as.numeric(weight)

  list(
    spot_expression_rnorm = spot_expr,
    spot_clone_keys = spot_keys,
    region_expression_rnorm = region_expr,
    region_clone_keys = region_keys,
    region_linear = region_linear,
    spot_meta = meta,
    coords = coords,
    region_centers = reg$centers,
    # Aliases so predict_patients(prepared_data = <this list>) works directly.
    clone_expression_rnorm = region_expr,
    clone_counts = region_counts,
    clone_viability_template = parse_clone_keys(region_keys)
  )
}

#' Predict drug response for spatial data
#'
#' @param models Named list of PERCEPTIONx models.
#' @param prepared Output of
#'   \code{\link[=prepare_spatial]{prepare_spatial()}}.
#' @param level One of \code{"spot"} (per-spot viability map), \code{"region"}
#'   (per-region viability) or \code{"sample"} (aggregate regions to a
#'   sample-level call with \code{\link[=predict_patients]{predict_patients()}}).
#' @param patient_mode Aggregation used for \code{level = "sample"}; passed to
#'   \code{\link[=predict_patients]{predict_patients()}}. Default
#'   \code{"weighted_average"} on the raw model scale (\code{zscore = FALSE}),
#'   which keeps values comparable across samples and cohorts.
#'
#' @return For \code{"spot"}/\code{"region"}, a data.frame with one row per
#'   spot or region, metadata columns and one viability column per drug. For
#'   \code{"sample"}, a data.frame with samples as rows and drugs as columns.
#'
#' @examples
#' \dontrun{
#' maps <- predict_spatial(models, sp, level = "spot")
#' calls <- predict_spatial(models, sp, level = "sample")
#' }
#' @export
predict_spatial <- function(
  models,
  prepared,
  level = c("region", "spot", "sample"),
  patient_mode = "weighted_average"
) {
  level <- match.arg(level)

  if (level == "spot") {
    m <- .px_filter_models_by_coverage(
      models,
      prepared$spot_expression_rnorm
    )
    if (!length(m)) {
      cli::cli_abort(
        "No model has enough feature coverage for this spatial matrix."
      )
    }
    pred <- predict_drugs(m, prepared$spot_expression_rnorm)
    meta_cols <- intersect(
      c("spot", "region", "tumor_score"),
      colnames(prepared$spot_meta)
    )
    out <- cbind(
      prepared$spot_meta[, meta_cols, drop = FALSE],
      as.data.frame(pred)
    )
    return(out)
  }

  if (level == "region") {
    m <- .px_filter_models_by_coverage(
      models,
      prepared$region_expression_rnorm
    )
    if (!length(m)) {
      cli::cli_abort(
        "No model has enough feature coverage for this spatial matrix."
      )
    }
    pred <- predict_drugs(m, prepared$region_expression_rnorm)
    keys <- rownames(pred)
    if (is.null(keys)) {
      keys <- prepared$region_clone_keys
    }
    tmpl <- parse_clone_keys(keys)
    out <- cbind(
      data.frame(
        region_key = keys,
        region = tmpl$clone_id,
        stringsAsFactors = FALSE
      ),
      as.data.frame(pred)
    )
    rownames(out) <- NULL
    return(out)
  }

  m <- .px_filter_models_by_coverage(
    models,
    prepared$region_expression_rnorm
  )
  if (!length(m)) {
    cli::cli_abort(
      "No model has enough feature coverage for this spatial matrix."
    )
  }
  region_pred <- predict_drugs(m, prepared$region_expression_rnorm)
  pat <- predict_patients(
    region_pred,
    prepared,
    mode = patient_mode,
    zscore = FALSE
  )
  as.data.frame(pat)
}

# Backwards-compatible alias for the prototype name used before the
# prepare_* family was unified.
#' @rdname prepare_spatial
#' @export
prepare_spatial_data <- function(...) prepare_spatial(...)
