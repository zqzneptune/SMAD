# DICE

DICE The Dice coefficient is used to score the interaction affinity
between two proteins.

## Usage

``` r
DICE(datInput)
```

## Arguments

- datInput:

  A dataframe with column names: idRun, idPrey. Each row represent one
  unique protein captured in one pull-down experiment.

## Value

A dataframe consists of pairwise combindation of preys identified in the
input with DICE scores.

## References

Bing Zhang et al., From pull-down data to protein interaction networks
and complexes with biological relevance, Bioinformatics, Volume 24,
Issue 7, 1 April 2008, Pages 979–986,
[doi:10.1093/bioinformatics/btn036](https://doi.org/10.1093/bioinformatics/btn036)

## Author

Qingzhou Zhang, <zqzneptune@hotmail.com>

## Examples

``` r
data(TestDatInput)
datScore <- DICE(TestDatInput)
head(datScore)
#>   InteractorA InteractorB DICE          PPI
#> 1         A2M        AARS    0     A2M~AARS
#> 2         A2M       AARS2    0    A2M~AARS2
#> 3         A2M    AASDHPPT    0 A2M~AASDHPPT
#> 4         A2M        ABAT    0     A2M~ABAT
#> 5         A2M       ABCD3    0    A2M~ABCD3
#> 6         A2M       ABCE1    0    A2M~ABCE1
```
