# Merge sites by cluster

Merge an `edgeR`
[`edgeR::DGEList()`](https://rdrr.io/pkg/edgeR/man/DGEList.html) object
using a clustering of the sites.

## Usage

``` r
merge_sites_by_clusters(yall, new_clusters)
```

## Arguments

- yall:

  A [`edgeR::DGEList()`](https://rdrr.io/pkg/edgeR/man/DGEList.html)
  object, where yall\$genes is a metadata data frame with the locus
  coordinates (see details), and these fields at minimum: "Chr",
  "EntrezID", "Symbol", and "Strand".

- new_clusters:

  A character vector. Contains the clustering solution of the sites in
  `yall`.

## Value

A new [`edgeR::DGEList()`](https://rdrr.io/pkg/edgeR/man/DGEList.html)
object that represents the clusters

## Details

The `yall` object has a metadata framework `yall$genes`. This data frame
has either a "Locus" field or a pair of fields ("LocStart", "LocEnd").
Assuming that there are no clusters that merge sites across different
chromosomes and that clusters represent a continuous window in the
genome, the function goes over the clustering solutions in new_clusters
and merges the sites from the same cluster. The new genomic features
contain the sum of counts of their sites, and the merged metadata of the
sites (e.g., a comma separated character with all gene symbols
associated with the cluster). See example of the full RRBS read count
data pre-processing pipeline in
[`analyze_tile()`](https://motrpac.github.io/MotrpacRatTraining6mo/reference/analyze_tile.md).

## See also

[`analyze_tile()`](https://motrpac.github.io/MotrpacRatTraining6mo/reference/analyze_tile.md)
