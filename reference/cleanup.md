# Clean up pathway names

Remove punctuation, numbers, and common words to determine qualitative
overlap between pathways enriched by metabolites versus other pathways.
Function used internally in
[`enrichment_network_vis()`](https://motrpac.github.io/MotrpacRatTraining6mo/reference/enrichment_network_vis.md).

## Usage

``` r
cleanup(x)
```

## Arguments

- x:

  character, pathway names

## Value

vector of candidate words to determine overlap

## See also

[`enrichment_network_vis()`](https://motrpac.github.io/MotrpacRatTraining6mo/reference/enrichment_network_vis.md)
