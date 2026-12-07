# Load UniProt human canonical protein FASTA file

Load UniProt human canonical protein FASTA file

## Usage

``` r
load_uniprot_human_fasta(scratchdir = ".")
```

## Arguments

- scratchdir:

  character, directory in which the file from the MoTrPAC CDN should be
  downloaded

## Value

[Biostrings::XStringSet](https://rdrr.io/pkg/Biostrings/man/XStringSet-class.html)
object returned from reading in the FASTA file with
[`Biostrings::readAAStringSet()`](https://rdrr.io/pkg/Biostrings/man/XStringSet-io.html)

## Details

The human proteome FATSA for canonical proteins was downloaded from
UniProt on 2/3/2021 (UniProtKB query "reviewed:true AND
proteome:up000005640").

## See also

[`find_flanks()`](https://motrpac.github.io/MotrpacRatTraining6mo/reference/find_flanks.md)

## Examples

``` r
fasta = load_uniprot_human_fasta()
head(fasta)
#> AAStringSet object of length 6:
#>     width seq                                               names               
#> [1]   349 MKGLYFQQSSTDEEITFVFQEKE...YEAKVSMEAVQKNQGRKKQVVQF O95825
#> [2]   694 MTDTVFSNSSNRWMYPSDRPLQS...LKNKDKKIERWHQLQNENHVSSD Q9Y2J0
#> [3]  1077 MDTDSQRSHLSSFTMKLMDKFHS...WELSLKIKPRNITRRKTDREEKT Q13905
#> [4]   716 MEDSTSPKQEKENQEELGETRRP...EAVLLAAENEESEEDEDEEDDYD Q5TD94
#> [5]   442 MALPGARARGWAAAARAAQRRRR...LLTLLPQLQEAWQQRTPSPVPGG Q9HA92
#> [6]    77 MSVAFVPDWLRGKAEVNQETIQR...HRNLIYLATIADASPTSTSKAME Q9UHA2
```
