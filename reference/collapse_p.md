# Collapse p-values

Collapse p-values using
[`metap::sumlog()`](https://rdrr.io/pkg/metap/man/sumlog.html) when
multiple are present. Function is used internally in
[`enrichment_network_vis()`](https://motrpac.github.io/MotrpacRatTraining6mo/reference/enrichment_network_vis.md).

## Usage

``` r
collapse_p(ps)
```

## Arguments

- ps:

  vector of nominal p-values

## Value

merged p-value

## See also

[`enrichment_network_vis()`](https://motrpac.github.io/MotrpacRatTraining6mo/reference/enrichment_network_vis.md)
