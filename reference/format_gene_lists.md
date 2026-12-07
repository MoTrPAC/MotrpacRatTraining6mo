# Format gene lists

Apply
[`add_line_breaks()`](https://motrpac.github.io/MotrpacRatTraining6mo/reference/add_line_breaks.md)
to the `points$enriched` column. Function is used internally in
[`enrichment_network_vis()`](https://motrpac.github.io/MotrpacRatTraining6mo/reference/enrichment_network_vis.md).

## Usage

``` r
format_gene_lists(x)
```

## Arguments

- x:

  value in `points$enriched` column

## Value

character, new value with additional line breaks

## See also

[`enrichment_network_vis()`](https://motrpac.github.io/MotrpacRatTraining6mo/reference/enrichment_network_vis.md),
[`add_line_breaks()`](https://motrpac.github.io/MotrpacRatTraining6mo/reference/add_line_breaks.md)
