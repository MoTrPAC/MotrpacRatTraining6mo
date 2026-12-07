# Get genomic peak annotations

Get and fix peak annotations from
[`ChIPseeker::annotatePeak()`](https://rdrr.io/pkg/ChIPseeker/man/annotatePeak.html)

## Usage

``` r
get_peak_annotations(
  counts,
  species = "Rattus norvegicus",
  release = 96,
  txdb = NULL
)
```

## Arguments

- counts:

  data table or data frame with columns 'chrom','start','end', and
  'feature_ID' OR for ATAC only, data frame with row names as feature
  IDs in the format format 'chrom:start-end'

- species:

  character, scientific name of the organism for which to create the
  Ensembl database with
  [`txdbmaker::makeTxDbFromEnsembl()`](https://rdrr.io/pkg/txdbmaker/man/makeTxDbFromEnsembl.html)

- release:

  integer, the Ensembl release to query. If set to NA, the current
  release is used.

- txdb:

  optional
  [GenomicFeatures::TxDb](https://rdrr.io/pkg/GenomicFeatures/man/TxDb-class.html)
  object, in which case the database is not regenerated

## Value

data frame with formatted
[`ChIPseeker::annotatePeak()`](https://rdrr.io/pkg/ChIPseeker/man/annotatePeak.html)
output and additional columns "custom_annotation" and
"relationship_to_gene".

## Details

"relationship_to_gene" is the shortest distance between the feature and
the start or end of the closest gene. It is 0 if the feature has any
overlap with the gene. "custom_annotation" fixes many issues with the
`ChIPseeker` annotation (v1.22.1).

## Examples

``` r
if (FALSE) { # \dontrun{
# Load raw ATAC-seq counts for one tissue 
raw_counts = load_sample_data("SKM-GN",
                              "ATAC",
                              normalized = FALSE,
                              scratchdir = "/tmp")
pa = get_peak_annotations(raw_counts)
} # }
```
