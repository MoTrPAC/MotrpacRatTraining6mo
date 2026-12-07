# Gene pathway enrichment

Perform pathway enrichment for a list of genes. Wrapper for
[`gprofiler2::gost()`](https://rdrr.io/pkg/gprofiler2/man/gost.html).

## Usage

``` r
gene_pathway_enrichment(
  input,
  background,
  organism = "rnorvegicus",
  databases = c("REAC", "WP", "KEGG"),
  min_pw_set_size = 10,
  max_pw_set_size = 200,
  return_gem = FALSE
)
```

## Arguments

- input:

  vector of gene identifiers

- background:

  vector of gene identifiers in universe/background. Must include the
  input. Should include all genes that were candidates for `input`,
  e.g., expressed genes. If performing pathway enrichment on genes
  identified through `MotrpacRatTraining6moData`, see
  [MotrpacRatTraining6moData::GENE_UNIVERSES](https://motrpac.github.io/MotrpacRatTraining6moData/reference/GENE_UNIVERSES.html).
  See `custom_bg` argument for
  [`gprofiler2::gost()`](https://rdrr.io/pkg/gprofiler2/man/gost.html).

- organism:

  character, species name. Default: "rnorvegicus" See `organism`
  argument for
  [`gprofiler2::gost()`](https://rdrr.io/pkg/gprofiler2/man/gost.html).

- databases:

  character, vector of databases in which to search. See `sources`
  argument for
  [`gprofiler2::gost()`](https://rdrr.io/pkg/gprofiler2/man/gost.html).

- min_pw_set_size:

  integer, exclude pathways smaller than this. Default: 10

- max_pw_set_size:

  integer, exclude pathways larger than this. Default: 200

- return_gem:

  bool, whether to return a data frame compatible with the Generic
  Enrichment Map (GEM) file format, which can be used as an input for
  the [Cytoscape EnrichmentMap
  application](https://apps.cytoscape.org/apps/enrichmentmap). Default:
  FALSE

## Value

a data frame of pathway enrichment results. If `return_gem=TRUE`, column
names are changed add added to be compatible with the Generic Enrichment
Map (GEM) file format. Otherwise, the columns are defined as follows:

- `query`:

  character, the name of the input query which by default is the order
  of query with the prefix "query\_"

- `significant`:

  bool, whether the
  [`gprofiler2::gost()`](https://rdrr.io/pkg/gprofiler2/man/gost.html)
  enrichment p-value is less than 0.05

- `term_size`:

  integer, number of genes that are annotated to the term

- `query_size`:

  integer, number of genes that were included in the query (from
  [`gprofiler2::gost()`](https://rdrr.io/pkg/gprofiler2/man/gost.html))

- `intersection_size`:

  integer, the number of genes in the input query that are annotated to
  the corresponding term

- `precision`:

  double, the proportion of genes in the input list that are annotated
  to the function, defined as `intersection_size/query_size`

- `recall`:

  double, the proportion of functionally annotated genes that the query
  recovers, defined as `intersection_size/term_size`

- `term_id`:

  character, unique term/pathway identifier

- `source`:

  character, the abbreviation of the data source for the term/pathway

- `term_name`:

  character, term/pathway name

- `effective_domain_size`:

  integer, the total number of genes in the universe used for the
  hypergeometric test

- `source_order`:

  integer, numeric order for the term within its data source

- `parents`:

  list of term IDs that are hierarchically directly above the term. For
  non-hierarchical data sources this points to an artificial root node

- `evidence_codes`:

  character, comma-separated evidence codes

- `intersection`:

  character, input gene IDs that intersect with the term/pathway

- `gost_adj_p_value`:

  double, improperly adjusted hypergeometric p-value from
  [`gprofiler2::gost()`](https://rdrr.io/pkg/gprofiler2/man/gost.html).
  For reference only; should not be used to filter results unless there
  was only a single list of genes in the input.

- `computed_p_value`:

  double, nominal hypergeometric p-value, computed from the
  [`gprofiler2::gost()`](https://rdrr.io/pkg/gprofiler2/man/gost.html)
  output

- `BH_adj_p_value`:

  double, BH-adjusted p-values, calculated on `computed_p_value`

## Examples

``` r
# Perform pathway enrichment for differential transcripts in the liver
diff = MotrpacRatTraining6moData::TRAINING_REGULATED_FEATURES
input_feat = diff$feature_ID[diff$tissue == "LIVER" & diff$assay == "TRNSCRPT"]
map = MotrpacRatTraining6moData::FEATURE_TO_GENE_FILT
input = unique(map$gene_symbol[map$feature_ID %in% input_feat])
background = MotrpacRatTraining6moData::GENE_UNIVERSES$gene_symbol$TRNSCRPT$LIVER
res = gene_pathway_enrichment(input, background)
head(res)
#>     query significant term_size query_size intersection_size  precision
#> 1 query_1        TRUE        18        247                 8 0.03238866
#> 2 query_1        TRUE        18        247                 7 0.02834008
#> 3 query_1        TRUE        73        247                 9 0.03643725
#> 4 query_1        TRUE        17        247                 5 0.02024291
#> 5 query_1        TRUE        46        247                 7 0.02834008
#> 6 query_1        TRUE        57        247                 7 0.02834008
#>      recall            term_id source
#> 1 0.4444444         KEGG:00100   KEGG
#> 2 0.3888889           WP:WP632     WP
#> 3 0.1232877         KEGG:04976   KEGG
#> 4 0.2941176  REAC:R-RNO-191273   REAC
#> 5 0.1521739          WP:WP2562     WP
#> 6 0.1228070 REAC:R-RNO-8957322   REAC
#>                                    term_name effective_domain_size source_order
#> 1                       Steroid biosynthesis                 14246           14
#> 2                     Cholesterol metabolism                 14246          121
#> 3                             Bile secretion                 14246          421
#> 4                   Cholesterol biosynthesis                 14246          280
#> 5 Relationship between glutathione and NADPH                 14246           62
#> 6                     Metabolism of steroids                 14246          866
#>              parents                               evidence_codes
#> 1         KEGG:00000      KEGG,KEGG,KEGG,KEGG,KEGG,KEGG,KEGG,KEGG
#> 2          WP:000000                         WP,WP,WP,WP,WP,WP,WP
#> 3         KEGG:00000 KEGG,KEGG,KEGG,KEGG,KEGG,KEGG,KEGG,KEGG,KEGG
#> 4 REAC:R-RNO-8957322                     REAC,REAC,REAC,REAC,REAC
#> 5          WP:000000                         WP,WP,WP,WP,WP,WP,WP
#> 6  REAC:R-RNO-556833           REAC,REAC,REAC,REAC,REAC,REAC,REAC
#>                                              intersection gost_adj_p_value
#> 1         Hsd17b7,Cyp51,Sqle,Dhcr7,Tm7sf2,Fdft1,Msmo1,Lss     7.336104e-08
#> 2                    Idi1,Apoc2,Dhcr7,Fdft1,Msmo1,Mvk,Lss     7.957249e-07
#> 3 Ugt2a3,Abcg8,Slc2a1,Rxra,Car2,Kcnn2,Slc27a5,Atp1a1,Aqp9     4.023382e-04
#> 4                            Cyp51,Sqle,Dhcr7,Fdft1,Msmo1     1.731456e-03
#> 5                     Ltc4s,Ugp2,Txn1,Gclm,Ptgr1,Fas,G6pd     2.948397e-04
#> 6           Cyp51,Serpina6,Sqle,Slc27a5,Dhcr7,Fdft1,Msmo1     8.031914e-03
#>   computed_p_value BH_adj_p_value
#> 1     2.747604e-10   1.706262e-07
#> 2     1.170184e-08   3.633420e-06
#> 3     4.520654e-06   9.357754e-04
#> 4     7.852407e-06   1.219086e-03
#> 5     1.300763e-05   1.615548e-03
#> 6     5.463887e-05   5.655123e-03
```
