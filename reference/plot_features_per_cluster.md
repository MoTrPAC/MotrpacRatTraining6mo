# Plot feature composition of clusters

Plot number of features in each cluster and fractions of features that
belong to each ome and tissue.

## Usage

``` r
plot_features_per_cluster(cluster_res)
```

## Arguments

- cluster_res:

  Either a data frame or a list of lists. If a data frame, it needs at
  least two columns: "feature" and "cluster". The "feature" column
  should be in the format
  '[MotrpacRatTraining6moData::ASSAY_ABBREV](https://motrpac.github.io/MotrpacRatTraining6moData/reference/ASSAY_ABBREV.html);[MotrpacRatTraining6moData::TISSUE_ABBREV](https://motrpac.github.io/MotrpacRatTraining6moData/reference/TISSUE_ABBREV.html);feature_ID'.
  If a list of lists, each sublist must be named with the cluster name
  (character string), and the values must be features in the format
  '[MotrpacRatTraining6moData::ASSAY_ABBREV](https://motrpac.github.io/MotrpacRatTraining6moData/reference/ASSAY_ABBREV.html);[MotrpacRatTraining6moData::TISSUE_ABBREV](https://motrpac.github.io/MotrpacRatTraining6moData/reference/TISSUE_ABBREV.html);feature_ID'.

## Value

[`ggplot2::ggplot()`](https://ggplot2.tidyverse.org/reference/ggplot.html)
object

## Details

Each row is a cluster, with the largest cluster at the top. If the
cluster names are graph nodes, edges or paths (for example, "8w_F1_M1",
"1w_F1_M1—2w_F1_M1" or "1w_F1_M1-\>2w_F1_M1-\>4w_F1_M1-\>8w_F1_M1"), the
first panel shows the graph state of each sex at each time point in the
cluster name: a red triangle pointing up for up-regulated, a blue
triangle pointing down for down-regulated and a grey dot for no change.
The next panels show the number of features and, when the clusters
contain more than one ome or tissue, the percentage of features from
each ome and tissue.

## Examples

``` r
# Get top 10 largest paths, nodes, edges in gastrocnemius 
# Exclude additional 8-week nodes
clusters = extract_tissue_sets("SKM-GN", k=10, add_week8=FALSE)
# Select paths only 
clusters = clusters[grepl("->", names(clusters))]

# Plot distribution of features
plot_features_per_cluster(clusters)

```
