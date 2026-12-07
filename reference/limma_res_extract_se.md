# Extract standard errors

Extract standard errors from `limma` results

## Usage

``` r
limma_res_extract_se(limma_res, effect_col = "logFC", t_col = "t")
```

## Arguments

- limma_res:

  data frame returned by
  [`limma::topTable()`](https://rdrr.io/pkg/limma/man/toptable.html)

- effect_col:

  character, name of column containing the effect size

- t_col:

  character, column name containing the t statistic

## Value

numeric vector of standard errors for effect sizes
