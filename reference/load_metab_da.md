# Load metabolomics differential analysis

Load training or timewise metabolomics differential analysis results for
a single tissue. For timewise results, load from
[MotrpacRatTraining6moData::METAB_DA](https://motrpac.github.io/MotrpacRatTraining6moData/reference/METAB_DA.html).
For training results, load from the MoTrPAC CDN. These are the
redundant, non-meta-analyzed differential analysis that were used as
input for the metabolomics meta-analysis and meta-regression but not
otherwise directly used in the manuscript. The differential analysis
results provided by
[MotrpacRatTraining6moData::METAB_DA_METAREG](https://motrpac.github.io/MotrpacRatTraining6moData/reference/METAB_DA_METAREG.html)
are the non-redundant, meta-regression analysis results used in the
manuscript.

## Usage

``` r
load_metab_da(tissue, type = "timewise", ...)
```

## Arguments

- tissue:

  character, tissue abbreviation, one of
  [MotrpacRatTraining6moData::TISSUE_ABBREV](https://motrpac.github.io/MotrpacRatTraining6moData/reference/TISSUE_ABBREV.html)

- type:

  character, type of differential analysis summary statistics to return.
  One of 'timewise', 'training'. Note that the adjusted p-value from
  `type="training"` is already include in `type="timewise"` as
  `selection_fdr`.

- ...:

  additional arguments passed to
  [`get_file_from_url()`](https://motrpac.github.io/MotrpacRatTraining6mo/reference/get_file_from_url.md)

## Value

data frame. For detailed column descriptions, see
[MotrpacRatTraining6moData::METAB_DA](https://motrpac.github.io/MotrpacRatTraining6moData/reference/METAB_DA.html)
and
[MotrpacRatTraining6moData::TRAINING_DA](https://motrpac.github.io/MotrpacRatTraining6moData/reference/TRAINING_DA.html).

## See also

[`metab_meta_analysis()`](https://motrpac.github.io/MotrpacRatTraining6mo/reference/metab_meta_analysis.md),
[`metab_meta_regression()`](https://motrpac.github.io/MotrpacRatTraining6mo/reference/metab_meta_regression.md),
[MotrpacRatTraining6moData::METAB_DA](https://motrpac.github.io/MotrpacRatTraining6moData/reference/METAB_DA.html),
[MotrpacRatTraining6moData::TRAINING_DA](https://motrpac.github.io/MotrpacRatTraining6moData/reference/TRAINING_DA.html),
[`load_training_da()`](https://motrpac.github.io/MotrpacRatTraining6mo/reference/load_training_da.md)

## Examples

``` r
# Get timewise differential analysis results for the liver
res = load_metab_da("LIVER")

# Get training differential analysis results for the liver
res = load_metab_da("LIVER", type="training")
```
