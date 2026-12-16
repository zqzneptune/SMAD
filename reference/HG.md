# HGScore

HGScore Scoring algorithm based on a hypergeometric distribution error
model (Hart et al.,2007) with incorporation of NSAF (Zybailov, Boris, et
al., 2006) . This algorithm was first introduced to predict the protein
complex network of Drosophila melanogaster (Guruharsha, K. G., et al.,
2011). This scoring algorithm was based on matrix model.

## Usage

``` r
HG(datInput)
```

## Arguments

- datInput:

  A dataframe with column names: idRun, idPrey, countPrey, lenPrey. Each
  row represent one unique protein captured in one pull-down experiment.

## Value

A dataframe consists of pairwise combindation of preys identified in the
input with HG scores indicating interacting probabilities computed from
negative log transformed Hypergeometric test P-values.

## References

Guruharsha, K. G., et al. 'A protein complex network of Drosophila
melanogaster.' Cell 147.3 (2011): 690-703.
[doi:10.1016/j.cell.2011.08.047](https://doi.org/10.1016/j.cell.2011.08.047)

Hart, G. Traver, Insuk Lee, and Edward M. Marcotte. 'A high-accuracy
consensus map of yeast protein complexes reveals modular nature of gene
essentiality.' BMC bioinformatics 8.1 (2007): 236.
[doi:10.1186/1471-2105-8-236](https://doi.org/10.1186/1471-2105-8-236)

Zybailov, Boris, et al. 'Statistical analysis of membrane proteome
expression changes in Saccharomyces c erevisiae.' Journal of proteome
research 5.9 (2006): 2339-2347.
[doi:10.1021/pr060161n](https://doi.org/10.1021/pr060161n)

## Author

Qingzhou Zhang, <zqzneptune@hotmail.com>

## Examples

``` r
data(TestDatInput)
datScore <- HG(TestDatInput)
head(datScore)
#>   InteractorA InteractorB ppiTN tnA  tnB       PPI NMinTn       HG
#> 1         A2M        ACLY     1 122 1197  A2M~ACLY 477317 1.332237
#> 2         A2M         AGK     1 122  940   A2M~AGK 477317 1.542777
#> 3         A2M        AGO1     1 122 1501  A2M~AGO1 477317 1.142332
#> 4         A2M        AHCY     1 122 2349  A2M~AHCY 477317 0.793501
#> 5         A2M       AHSA1     1 122  386 A2M~AHSA1 477317 2.364497
#> 6         A2M       AKAP8     1 122  317 A2M~AKAP8 477317 2.552811
```
