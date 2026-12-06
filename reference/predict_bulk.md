# Predict drug response for bulk samples

Thin wrapper around
[`prepare_bulk()`](https://wanglabcsu.github.io/PERCEPTIONx/reference/prepare_bulk.md)
and
[`predict_drugs()`](https://wanglabcsu.github.io/PERCEPTIONx/reference/predict_drugs.md).
Lower predicted viability means higher predicted sensitivity.

## Usage

``` r
predict_bulk(models, expr, ...)
```

## Arguments

- models:

  Named list of PERCEPTIONx models (from
  [`load_model()`](https://wanglabcsu.github.io/PERCEPTIONx/reference/load_model.md)
  or
  [`train_models()`](https://wanglabcsu.github.io/PERCEPTIONx/reference/train_models.md)).

- expr:

  Bulk expression matrix (genes x samples) or an object returned by
  [`prepare_bulk()`](https://wanglabcsu.github.io/PERCEPTIONx/reference/prepare_bulk.md).

- ...:

  Passed to
  [`prepare_bulk()`](https://wanglabcsu.github.io/PERCEPTIONx/reference/prepare_bulk.md)
  when `expr` is a matrix.

## Value

A data.frame with samples as rows and drugs as columns.

## Examples

``` r
if (FALSE) { # \dontrun{
pred <- predict_bulk(models, tcga_expr)
} # }
```
