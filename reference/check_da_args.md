# Check arguments for DA functions

Internal function used to check arguments for differential analysis
functions

## Usage

``` r
check_da_args(tissue, outfile, overwrite, outfile_is_rdata = TRUE)
```

## Arguments

- tissue:

  character, tissue abbreviation, one of
  [MotrpacRatTraining6moData::TISSUE_ABBREV](https://motrpac.github.io/MotrpacRatTraining6moData/reference/TISSUE_ABBREV.html)

- outfile:

  character, output file

- overwrite:

  bool, whether to overwrite `outfile` if it exists

- outfile_is_rdata:

  bool, whether `outfile` is intended to save RData
