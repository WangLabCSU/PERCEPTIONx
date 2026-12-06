# Prepare bulk expression for PERCEPTIONx prediction

Adapter for bulk RNA-seq / microarray cohorts. The models expect a
rank-normalised genes x samples matrix; this function performs the three
preprocessing steps needed to put a bulk matrix on that scale: duplicate
gene collapsing, optional log transformation, and per-sample rank
normalisation.

## Usage

``` r
prepare_bulk(
  expr,
  gene_col = NULL,
  log_transform = c("auto", "none", "log1p"),
  rank_normalize = TRUE,
  sample_ids = NULL,
  build_clone_counts = TRUE
)
```

## Arguments

- expr:

  Numeric matrix, data.frame or data.table with genes as rows and
  samples as columns. A data.table/data.frame whose first column is
  non-numeric is treated as gene identifiers followed by samples.

- gene_col:

  Optional name of the gene-identifier column.

- log_transform:

  One of `"auto"` (default; log1p only when values look like integer
  counts, i.e. non-negative, integer-like and max \> 30), `"none"` or
  `"log1p"`.

- rank_normalize:

  Logical. Rank-normalise each sample to the 0–1 range. Default `TRUE`;
  keep it `TRUE` unless the matrix is already rank-normalised.

- sample_ids:

  Optional sample names; defaults to the matrix colnames.

- build_clone_counts:

  Logical. Build the identity clone-count table used by
  [`predict_patients()`](https://wanglabcsu.github.io/PERCEPTIONx/reference/predict_patients.md).
  The table is samples x samples and can be large for big cohorts; set
  to `FALSE` when only
  [`predict_bulk()`](https://wanglabcsu.github.io/PERCEPTIONx/reference/predict_bulk.md)
  is needed.

## Value

A list with

- `bulk_expression`: processed linear-scale matrix

- `bulk_expression_rnorm`: rank-normalised matrix

- `clone_expression_rnorm`: same matrix with `"sample@sample"` column
  names

- `clone_counts`: one row per sample, one unit per sample (or `NULL`
  when `build_clone_counts = FALSE`)

- `clone_viability_template`: parsed clone keys

- `samples`: sample identifiers

## Details

The returned object also contains a trivial clone representation
(`"sample@sample"` keys with one unit of abundance per sample), so
downstream functions that expect clone keys (for example
[`predict_patients()`](https://wanglabcsu.github.io/PERCEPTIONx/reference/predict_patients.md))
can be used without changes.

## Examples

``` r
if (FALSE) { # \dontrun{
bulk <- prepare_bulk(tcga_expr) # genes x samples
pred <- predict_bulk(models, bulk)
} # }
```
