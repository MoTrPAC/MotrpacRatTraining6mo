# Make KEGG database

Make KEGG database for `FELLA` pathway enrichment with metabolites. Run
internally in
[`cluster_pathway_enrichment()`](https://motrpac.github.io/MotrpacRatTraining6mo/reference/cluster_pathway_enrichment.md).

## Usage

``` r
make_kegg_db(kegg_db_destination)
```

## Arguments

- kegg_db_destination:

  character, target directory for KEGG database. Parent directories are
  created if they do not yet exist.

## See also

[`cluster_pathway_enrichment()`](https://motrpac.github.io/MotrpacRatTraining6mo/reference/cluster_pathway_enrichment.md),
[`run_fella()`](https://motrpac.github.io/MotrpacRatTraining6mo/reference/run_fella.md)

## Examples

``` r
if (FALSE) { # \dontrun{
make_kegg_db("KEGGDB/20220921")
} # }
```
