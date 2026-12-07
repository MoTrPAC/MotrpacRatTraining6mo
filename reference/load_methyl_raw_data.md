# Load raw METHYL data

Load METHYL raw data for a tissue from the MoTrPAC CDN. See
[MotrpacRatTraining6moData::METHYL_RAW_DATA](https://motrpac.github.io/MotrpacRatTraining6moData/reference/METHYL_RAW_DATA.html)
for more details.

## Usage

``` r
load_methyl_raw_data(tissue, scratchdir = ".")
```

## Arguments

- tissue:

  character, tissue abbreviation, one of "BAT", "HEART", "HIPPOC",
  "KIDNEY", "LIVER", "LUNG", "SKM-GN", "WAT-SC"

- scratchdir:

  character, local directory in which to download data from the MoTrPAC
  CDN. Current working directory by default.

## Value

named list of three items:

- `counts`:

  data frame of raw counts with features in rows and samples
  (unmethylated or methylated) in columns

- `samples`:

  data frame of sample-level metadata, including `group`, `lib.size`,
  and `norm.factors`

- `genes`:

  data frame of feature-level gene information, including `Chr` and
  `Locus`

## Examples

``` r
if (FALSE) { # \dontrun{
# Load raw METHYL data for gastrocnemius 
data = load_methyl_raw_data("SKM-GN", "/tmp")
} # }
```
