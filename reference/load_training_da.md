# Load training differential analysis results

Load training summary statistics from differential analysis (DA) that
tests the effect of training on each feature within each sex. Results
are downloaded from the MoTrPAC CDN.

## Usage

``` r
load_training_da(assay, tissue, metareg = TRUE, ...)
```

## Arguments

- assay:

  character, assay abbreviation, one of
  [MotrpacRatTraining6moData::ASSAY_ABBREV](https://motrpac.github.io/MotrpacRatTraining6moData/reference/ASSAY_ABBREV.html)

- tissue:

  character, tissue abbreviation, one of
  [MotrpacRatTraining6moData::TISSUE_ABBREV](https://motrpac.github.io/MotrpacRatTraining6moData/reference/TISSUE_ABBREV.html)

- metareg:

  bool, whether to return the meta-regression results for METAB. Return
  the upstream differential analysis results if `FALSE`. `TRUE` by
  default.

- ...:

  additional arguments passed to
  [`get_file_from_url()`](https://motrpac.github.io/MotrpacRatTraining6mo/reference/get_file_from_url.md)

## Value

data frame, or data table with argument `return_data_table = TRUE`

## See also

[MotrpacRatTraining6moData::TRAINING_DA](https://motrpac.github.io/MotrpacRatTraining6moData/reference/TRAINING_DA.html)

## Examples

``` r
res = load_training_da("ACETYL", "HEART")
if (FALSE) res = load_training_da("ATAC", "SKM-GN") # \dontrun{}
res = load_training_da("IMMUNO", "ADRNL")
res = load_training_da("METAB", "SKM-GN", metareg = TRUE)
res = load_training_da("METAB", "SKM-GN", metareg = FALSE)
if (FALSE) res = load_training_da("METHYL", "SKM-GN") # \dontrun{}
res = load_training_da("PHOSPHO", "LIVER")
res = load_training_da("PROT", "KIDNEY")
res = load_training_da("TRNSCRPT", "BLOOD")
res = load_training_da("UBIQ", "HEART")
```
