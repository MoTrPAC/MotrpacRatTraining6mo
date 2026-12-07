# Annotate clustering results

Add "ome", "tissue", and "feature_ID" columns to the input. Run within
[`check_cluster_res_format()`](https://motrpac.github.io/MotrpacRatTraining6mo/reference/check_cluster_res_format.md).

## Usage

``` r
annotate_cluster_res(cluster_res)
```

## Arguments

- cluster_res:

  data frame with at least two columns: "feature" and "cluster". The
  "feature" column must be in the format
  "[MotrpacRatTraining6moData::ASSAY_ABBREV](https://motrpac.github.io/MotrpacRatTraining6moData/reference/ASSAY_ABBREV.html);[MotrpacRatTraining6moData::TISSUE_ABBREV](https://motrpac.github.io/MotrpacRatTraining6moData/reference/TISSUE_ABBREV.html);feature_ID".

## Value

the input as a data frame with additional "ome", "tissue", and
"feature_ID" columns and unfactorized "cluster" and "feature" columns

## See also

[`check_cluster_res_format()`](https://motrpac.github.io/MotrpacRatTraining6mo/reference/check_cluster_res_format.md)
