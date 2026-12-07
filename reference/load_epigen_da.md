# Load epigenetic differential analysis results

Load ATAC or METHYL timewise differential analysis results for a tissue
from the MoTrPAC CDN. See
[MotrpacRatTraining6moData::ATAC_DA](https://motrpac.github.io/MotrpacRatTraining6moData/reference/ATAC_DA.html)
and
[MotrpacRatTraining6moData::METHYL_DA](https://motrpac.github.io/MotrpacRatTraining6moData/reference/METHYL_DA.html)
for more details.

## Usage

``` r
load_epigen_da(tissue, assay, scratchdir = ".")
```

## Arguments

- tissue:

  character, tissue abbreviation, one of "BAT", "HEART", "HIPPOC",
  "KIDNEY", "LIVER", "LUNG", "SKM-GN", "WAT-SC"

- assay:

  character, one of "METHYL" (RRBS) or "ATAC"

- scratchdir:

  character, local directory in which to download data from the MoTrPAC
  CDN. Current working directory by default.

## Value

data frame. See
[MotrpacRatTraining6moData::ATAC_DA](https://motrpac.github.io/MotrpacRatTraining6moData/reference/ATAC_DA.html)
and
[MotrpacRatTraining6moData::METHYL_DA](https://motrpac.github.io/MotrpacRatTraining6moData/reference/METHYL_DA.html)
for details.

## Examples

``` r
if (FALSE) { # \dontrun{
# Return ATAC-seq differential analysis results for gastrocnemius skeletal muscle
data = load_epigen_da("SKM-GN", "METHYL")
} # }
```
