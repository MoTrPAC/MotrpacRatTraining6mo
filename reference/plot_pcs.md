# Plot 2D scatter plot of principal components

Plot pairs of principal components and highlight indicated outliers.
Each point is a sample.

## Usage

``` r
plot_pcs(pcA, pcB, pcax, outliers, pca, title = NULL)
```

## Arguments

- pcA:

  character, PC for x-axis, e.g. "PC1"; also a column name in `pcax`

- pcB:

  character, PC for y-axis, e.g. "PC2"; also a column name in `pcax`

- pcax:

  e.g., `prcomp(data)$x`

- outliers:

  vector of viallabels corresponding to PC outliers

- pca:

  result returned by [`prcomp()`](https://rdrr.io/r/stats/prcomp.html)

- title:

  optional character, plot title

## Value

ggplot object

## See also

[`call_pca_outliers()`](https://motrpac.github.io/MotrpacRatTraining6mo/reference/call_pca_outliers.md)
