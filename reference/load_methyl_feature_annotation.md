# Load METHYL feature annotation

Load METHYL feature annotation from the MoTrPAC CDN. See
[MotrpacRatTraining6moData::METHYL_FEATURE_ANNOT](https://motrpac.github.io/MotrpacRatTraining6moData/reference/METHYL_FEATURE_ANNOT.html)
for more details.

## Usage

``` r
load_methyl_feature_annotation(scratchdir = ".")
```

## Source

<https://dphqiv9oyjcoc.cloudfront.net/feature-annot/METHYL_FEATURE_ANNOT.rda>

## Arguments

- scratchdir:

  character, local directory in which to download data from the MoTrPAC
  CDN. Current working directory by default.

## Value

data frame. See
[MotrpacRatTraining6moData::METHYL_FEATURE_ANNOT](https://motrpac.github.io/MotrpacRatTraining6moData/reference/METHYL_FEATURE_ANNOT.html)
for details.

## See also

[`load_feature_annotation()`](https://motrpac.github.io/MotrpacRatTraining6mo/reference/load_feature_annotation.md),
[MotrpacRatTraining6moData::METHYL_FEATURE_ANNOT](https://motrpac.github.io/MotrpacRatTraining6moData/reference/METHYL_FEATURE_ANNOT.html)

## Examples

``` r
if (FALSE) { # \dontrun{
feature_annot = load_methyl_feature_annotation("/tmp")
} # }
```
