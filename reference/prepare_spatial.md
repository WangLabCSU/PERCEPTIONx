# Prepare spatial transcriptomics data for PERCEPTIONx prediction

Spatial spots are mixtures of tumour and microenvironment cells, whereas
the PERCEPTION models expect a tumour-cell expression profile. This
adapter therefore exposes two prediction units:

## Usage

``` r
prepare_spatial(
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
)
```

## Arguments

- expr:

  Genes x spots expression matrix (counts, log-normalised values, or a
  data.table whose first column holds gene identifiers).

- coords:

  Optional spots x 2 coordinate matrix (Visium pixel or array
  coordinates). Required for `region_method = "grid"` and strongly
  recommended for `"kmeans"`.

- spot_meta:

  Optional data.frame of spot metadata, carried through to the output
  for plotting. Rows must be in the same order as the columns of `expr`.

- tumor_score:

  Optional named numeric vector of per-spot tumour content. Names must
  match the spot column names of `expr`.

- min_tumor_score:

  Optional numeric cutoff; spots with `tumor_score < min_tumor_score`
  are removed.

- region_method:

  One of `"kmeans"` (default), `"none"` or `"grid"`.

- n_regions:

  Number of spatial regions for `"kmeans"` (default 8).

- grid_size:

  Bin side length for `"grid"`; derived from the coordinate range when
  `NULL`.

- sample_id:

  Sample identifier used in clone keys (`"sample@region"`).

- log_transform:

  `"auto"` (default), `"none"` or `"log1p"`.

- rank_normalize:

  Logical. Rank-normalise each spot/region profile.

- seed:

  Random seed for k-means.

## Value

A list with

- `spot_expression_rnorm`: rank-normalised genes x spots

- `spot_clone_keys`: `"sample@spot"` keys

- `region_expression_rnorm`: rank-normalised genes x regions

- `region_clone_keys`: `"sample@region"` keys

- `spot_meta`: spot metadata plus `region`, `spot_key`, `region_key`

- `coords`: coordinates kept for plotting

- `clone_counts`, `clone_viability_template`: region-level aggregation
  inputs expected by
  [`predict_patients()`](https://wanglabcsu.github.io/PERCEPTIONx/reference/predict_patients.md)

## Details

- **spot**: each spot is treated as a pseudo-clone. Useful for mapping
  predicted sensitivity onto the tissue slide, but a spot's prediction
  is diluted by immune/stromal content.

- **region**: spatially contiguous spots are merged into regions
  (k-means on coordinates, a square grid, or no merging). Region-level
  predictions average out spot-level mixture noise and are the
  recommended unit for patient/sample-level calls.

When a per-spot tumour-content score is supplied (for example the
`"Cancer cell"` abundance from a deconvolution tool), spots below
`min_tumor_score` are removed and the remaining spots are weighted by
tumour content in the sample-level aggregation.

## Caveats

A Visium spot contains several cells. Even after tumour-content
filtering, region-level predictions remain a tumour-content-weighted
average rather than a pure malignant-cell sensitivity. Report them as
tissue-level predictions and validate against bulk/pseudo-bulk cohorts
before drawing clinical conclusions.

## Examples

``` r
if (FALSE) { # \dontrun{
sp <- prepare_spatial(
  expr = counts, coords = xy, tumor_score = cancer_abundance,
  min_tumor_score = 0.2, region_method = "kmeans", n_regions = 10
)
maps <- predict_spatial(models, sp, level = "spot")
sample_calls <- predict_spatial(models, sp, level = "sample")
} # }
```
