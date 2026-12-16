# Hart

Hart Scoring algorithm based on a hypergeometric distribution error
model (Hart et al.,2007).

## Usage

``` r
Hart(datInput)
```

## Arguments

- datInput:

  A dataframe with column names: idRun, idPrey. Each row represent one
  unique protein captured in one pull-down experiment.

## Value

A dataframe consists of pairwise combindation of preys identified in the
input with Hart scores indicating interacting probabilities computed
from negative log transformed Hypergeometric test P-values.

## References

Hart, G. Traver, Insuk Lee, and Edward M. Marcotte. 'A high-accuracy
consensus map of yeast protein complexes reveals modular nature of gene
essentiality.' BMC bioinformatics 8.1 (2007): 236.
[doi:10.1186/1471-2105-8-236](https://doi.org/10.1186/1471-2105-8-236)

## Author

Qingzhou Zhang, <zqzneptune@hotmail.com>

## Examples

``` r
data(TestDatInput)
datScore <- Hart(TestDatInput)
head(datScore)
#>         PPI InteractorA InteractorB Freq TnA TnB totTn     Hart
#> 1  A2M~ACLY         A2M        ACLY    1   1   8  5000 6.437752
#> 2   A2M~AGK         A2M         AGK    1   1   5  5000 6.907755
#> 3  A2M~AGO1         A2M        AGO1    1   1  10  5000 6.214608
#> 4  A2M~AHCY         A2M        AHCY    1   1  13  5000 5.952244
#> 5 A2M~AHSA1         A2M       AHSA1    1   1   2  5000 7.824046
#> 6 A2M~AKAP8         A2M       AKAP8    1   1   2  5000 7.824046
```
