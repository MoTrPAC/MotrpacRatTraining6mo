# Plot sample-level data for a feature

Plot normalized sample-level data for a single feature. Small points are
individual animals. Large points are group means, and vertical bars span
the mean plus or minus one standard deviation (SD). The number of
animals in each group is shown under each week, and dashed lines mark
the mean of the sedentary controls. With `facet_by_sex = TRUE`, each sex
gets its own panel, a grey band marks the control mean plus or minus one
SD, and a dashed grey line shows the group means of the other sex. For
training-regulated features, the subtitle gives the path of the feature
through the graphical states (see
[MotrpacRatTraining6moData::GRAPH_STATES](https://motrpac.github.io/MotrpacRatTraining6moData/reference/GRAPH_STATES.html)).

## Usage

``` r
plot_feature_normalized_data(
  assay = NULL,
  tissue = NULL,
  feature_ID = NULL,
  feature = NULL,
  title = NULL,
  add_gene_symbol = FALSE,
  facet_by_sex = FALSE,
  scale_x_by_time = TRUE,
  return_data = FALSE,
  exclude_outliers = TRUE,
  add_adj_p = FALSE,
  ...
)
```

## Arguments

- assay:

  NULL or character, assay abbreviation, one of
  [MotrpacRatTraining6moData::ASSAY_ABBREV](https://motrpac.github.io/MotrpacRatTraining6moData/reference/ASSAY_ABBREV.html)

- tissue:

  NULL or character, tissue abbreviation, one of
  [MotrpacRatTraining6moData::TISSUE_ABBREV](https://motrpac.github.io/MotrpacRatTraining6moData/reference/TISSUE_ABBREV.html)

- feature_ID:

  NULL or character, MoTrPAC feature identifier or metabolite RefMet ID

- feature:

  NULL or character, unique feature identifier in the format
  '[MotrpacRatTraining6moData::ASSAY_ABBREV](https://motrpac.github.io/MotrpacRatTraining6moData/reference/ASSAY_ABBREV.html);[MotrpacRatTraining6moData::TISSUE_ABBREV](https://motrpac.github.io/MotrpacRatTraining6moData/reference/TISSUE_ABBREV.html);feature_ID'
  only for training-regulated features at 5% IHW FDR. For redundant
  differential features, 'feature_ID' is prepended with the specific
  platform to make unique identifiers. See
  [MotrpacRatTraining6moData::REPEATED_FEATURES](https://motrpac.github.io/MotrpacRatTraining6moData/reference/REPEATED_FEATURES.html)
  for details.. If NULL, `assay`, `tissue`, and `feature_ID` must all be
  specified.

- title:

  character, plot title. By default, the title gives the feature ID (or
  the gene symbol if `add_gene_symbol = TRUE`), the tissue and the
  assay, and the full `feature` is shown in the subtitle. If `title` is
  given and `add_gene_symbol = TRUE`, the gene symbol is added to it.

- add_gene_symbol:

  bool, whether to add corresponding gene symbol to plot title. Default:
  FALSE

- facet_by_sex:

  bool, whether to facet the plot by sex. If `TRUE`, lines are colored
  by tissue. If `FALSE`, lines are colored by sex. Default: FALSE

- scale_x_by_time:

  bool, whether to scale the x-axis by time. If `FALSE`, space the time
  points (0w, 1w, 2w, 4w, 8w) evenly. Default: TRUE

- return_data:

  bool, whether to return data instead of plot. Default: FALSE

- exclude_outliers:

  bool, whether to exclude data from sample outliers. Default: TRUE (see
  [MotrpacRatTraining6moData::OUTLIERS](https://motrpac.github.io/MotrpacRatTraining6moData/reference/OUTLIERS.html))

- add_adj_p:

  bool, whether to include the training adjusted p-value (AKA selection
  FDR) in the plot subtitle. Default: FALSE

- ...:

  additional arguments passed to
  [`load_sample_data()`](https://motrpac.github.io/MotrpacRatTraining6mo/reference/load_sample_data.md)

## Value

a
[`ggplot2::ggplot()`](https://ggplot2.tidyverse.org/reference/ggplot.html)
object or a data frame if `return_data = TRUE` or NULL if the data
cannot be found

## Examples

``` r
# Plot a differential feature and add gene symbol
plot_feature_normalized_data(feature = "ACETYL;HEART;NP_001003673.1_K477k",
                             add_gene_symbol = TRUE)

                             
# Plot a differential epigenetic feature and facet by sex
plot_feature_normalized_data(feature = "METHYL;HEART;chr20-38798_cluster11",
                             add_gene_symbol = TRUE,
                             facet_by_sex = TRUE)


# Plot a redundant differential feature
plot_feature_normalized_data(assay = "IMMUNO",
                             tissue = "PLASMA",
                             feature_ID = "BDNF",
                             facet_by_sex = TRUE)
#> Multiple features correspond to 'IMMUNO;PLASMA;BDNF'. Plotting them together.

                             
# Plot one measurement of a redundant feature
plot_feature_normalized_data(assay = "IMMUNO",
                             tissue = "PLASMA",
                             feature_ID = "rat-myokine:BDNF",
                             facet_by_sex = TRUE)

                             
# Plot a non-differential feature
plot_feature_normalized_data(assay = "PROT",
                             tissue = "SKM-GN",
                             feature_ID = "YP_665629.1")
#> 'PROT;SKM-GN;YP_665629.1' is not a training-regulated feature. Looking in all sample-level data.
#> PROT_SKMGN_NORM_DATA

                             
# Plot a merged feature from meta-regression,
# don't scale the x-axis, facet by sex, and include the training p-value
plot_feature_normalized_data(assay = "METAB",
                             tissue = "PLASMA",
                             feature_ID = "glucose",
                             scale_x_by_time = FALSE,
                             add_adj_p = TRUE,
                             facet_by_sex = TRUE)
#> Multiple features correspond to 'METAB;PLASMA;glucose'. Plotting them together.
#> Adding differential analysis p-value...
#> METAB_PLASMA_DA_METAREG

                             
```
