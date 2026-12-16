# CompPASS

CompPASS Comparative Proteomic Analysis Software Suite (CompPASS) scores
for bait-prey pairs in a spoke model (Sowa et al., 2009), with the
weighted D-score (Behrends et al., 2010) and replicate entropy (Huttlin
et al., 2015) used in BioPlex.

## Usage

``` r
CompPASS(datInput)
```

## Arguments

- datInput:

  A dataframe with column names: idRun, idBait, idPrey, countPrey. Each
  row represent one unique protein captured in one pull-down experiment

## Value

A data frame with one row per bait-prey pair detected at least once,
with columns idBait, idPrey, AvePSM, scoreZ, scoreS, scoreD, Entropy and
scoreWD.

## Details

The stats table has one column per bait. Runs that share a bait are
treated as replicates of that bait: the bait's TSC for a prey is the
average over all of its runs, and a run in which the prey was not
detected counts as 0 (rows with `countPrey = 0` may be given but are not
needed). If a run lists the same prey more than once, the largest count
is used. With \\X\_{i,j}\\ the average TSC of prey \\j\\ with bait
\\i\\, \\k\\ the number of baits, \\f_j\\ the number of baits in which
\\j\\ was detected and \\p\_{i,j}\\ the number of runs of bait \\i\\ in
which \\j\\ was detected:

- `scoreZ`: \\(X\_{i,j} - \bar{X}\_j) / \sigma_j\\, where the mean and
  standard deviation are taken over all \\k\\ baits, counting 0 for
  baits without the prey (Sowa et al., 2009, Eq. 1-2).

- `scoreS`: \\\sqrt{X\_{i,j} k / f_j}\\.

- `scoreD`: \\\sqrt{X\_{i,j} (k / f_j)^{p\_{i,j}}}\\, the raw D-score
  (Sowa et al., 2009, Eq. 3).

- `scoreWD`: \\\sqrt{X\_{i,j} ((k / f_j) (\sigma_j /
  \bar{X}\_j))^{p\_{i,j}}}\\ (Behrends et al., 2010), divided by its
  98th percentile so that the top 2% score 1 or more (Huttlin et al.,
  2015).

- `Entropy`: Shannon entropy (base 2) of the prey's TSC across the
  bait's runs, with a pseudocount of 0.5 added to each run (Huttlin et
  al., 2015, Figure S1). It is 0 for baits with one run.

At least two baits are required.

## References

Sowa, Mathew E., et al. "Defining the human deubiquitinating enzyme
interaction landscape." Cell 138.2 (2009): 389-403.
[doi:10.1016/j.cell.2009.04.042](https://doi.org/10.1016/j.cell.2009.04.042)

Behrends, Christian, et al. "Network organization of the human autophagy
system." Nature 466.7302 (2010): 68-76.
[doi:10.1038/nature09204](https://doi.org/10.1038/nature09204)

Huttlin, Edward L., et al. "The BioPlex network: a systematic
exploration of the human interactome." Cell 162.2 (2015): 425-440.
[doi:10.1016/j.cell.2015.06.043](https://doi.org/10.1016/j.cell.2015.06.043)

Huttlin, Edward L., et al. "Architecture of the human interactome
defines protein communities and disease networks." Nature 545.7655
(2017): 505.
[doi:10.1038/nature22366](https://doi.org/10.1038/nature22366)

## Author

Qingzhou Zhang, <zqzneptune@hotmail.com>

## Examples

``` r
data(TestDatInput)
datScore <- CompPASS(TestDatInput)
head(datScore)
#>   idBait idPrey AvePSM    scoreZ    scoreS    scoreD Entropy   scoreWD
#> 1  AIFM3  AIFM1     20 7.9382230 36.055513 36.055513       0 1.6903085
#> 2  AIFM3  ALDOA     14 2.6586313  9.095453  9.095453       0 0.2308028
#> 3  AIFM3 ATP5A1      5 0.5826082  5.700877  5.700877       0 0.1529845
#> 4  AIFM3   CALR      4 0.8703043  4.654747  4.654747       0 0.1161689
#> 5  AIFM3   CCT2     24 3.1558989 12.489996 12.489996       0 0.3398374
#> 6  AIFM3   CCT4     20 2.8371693  9.013878  9.013878       0 0.2135599
```
