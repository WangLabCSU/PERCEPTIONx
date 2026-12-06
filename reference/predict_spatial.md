# Predict drug response for spatial data

Predict drug response for spatial data

## Usage

``` r
predict_spatial(
  models,
  prepared,
  level = c("region", "spot", "sample"),
  patient_mode = "weighted_average"
)
```

## Arguments

- models:

  Named list of PERCEPTIONx models.

- prepared:

  Output of
  [`prepare_spatial()`](https://wanglabcsu.github.io/PERCEPTIONx/reference/prepare_spatial.md).

- level:

  One of `"spot"` (per-spot viability map), `"region"` (per-region
  viability) or `"sample"` (aggregate regions to a sample-level call
  with
  [`predict_patients()`](https://wanglabcsu.github.io/PERCEPTIONx/reference/predict_patients.md)).

- patient_mode:

  Aggregation used for `level = "sample"`; passed to
  [`predict_patients()`](https://wanglabcsu.github.io/PERCEPTIONx/reference/predict_patients.md).
  Default `"weighted_average"` on the raw model scale
  (`zscore = FALSE`), which keeps values comparable across samples and
  cohorts.

## Value

For `"spot"`/`"region"`, a data.frame with one row per spot or region,
metadata columns and one viability column per drug. For `"sample"`, a
data.frame with samples as rows and drugs as columns.

## Examples

``` r
if (FALSE) { # \dontrun{
maps <- predict_spatial(models, sp, level = "spot")
calls <- predict_spatial(models, sp, level = "sample")
} # }
```
