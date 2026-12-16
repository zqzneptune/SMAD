# Changelog

## SMAD 1.31.1

### Bug fixes

- [`HG()`](https://zqzneptune.github.io/SMAD/reference/HG.md),
  [`Hart()`](https://zqzneptune.github.io/SMAD/reference/Hart.md),
  [`DICE()`](https://zqzneptune.github.io/SMAD/reference/DICE.md) and
  [`PE()`](https://zqzneptune.github.io/SMAD/reference/PE.md) again list
  each unordered protein pair once. Since 1.27.10 (Bioconductor 3.23 and
  3.24 releases, SMAD 1.28.0 and 1.30.0) they called
  [`RcppAlgos::comboGeneral()`](https://jwood000.github.io/RcppAlgos/reference/combinatoricsGeneral.html)
  on character IDs with `nThreads = 1`. With RcppAlgos 2.10.x that
  returns ordered permutations instead of combinations. Pairs appeared
  twice (A~B and B~A),
  [`PE()`](https://zqzneptune.github.io/SMAD/reference/PE.md) split
  co-occurrence counts across the two orders, and
  [`HG()`](https://zqzneptune.github.io/SMAD/reference/HG.md) and
  [`DICE()`](https://zqzneptune.github.io/SMAD/reference/DICE.md) could
  attach scores to the wrong pair. Pairs are now generated from integer
  indices by an internal helper.
- [`Hart()`](https://zqzneptune.github.io/SMAD/reference/Hart.md) and
  [`HG()`](https://zqzneptune.github.io/SMAD/reference/HG.md) now
  compute the hypergeometric p-value as P(X \>= k), following Hart et
  al. (2007). They previously computed P(X \> k) and used N - m instead
  of N - n as the number of non-interacting draws.
- [`Hart()`](https://zqzneptune.github.io/SMAD/reference/Hart.md) no
  longer silently drops pairs that co-occur in every run where either
  protein was seen. The old P(X \> k) gave these pairs an infinite
  score, and a filter removed them. On `TestDatInput` this affected 28%
  of co-occurring pairs (50,207 of 177,975), all of them pairs that
  always co-occur. Scores from
  [`Hart()`](https://zqzneptune.github.io/SMAD/reference/Hart.md) and
  [`HG()`](https://zqzneptune.github.io/SMAD/reference/HG.md) therefore
  change in this version.
- [`HG()`](https://zqzneptune.github.io/SMAD/reference/HG.md) and
  [`DICE()`](https://zqzneptune.github.io/SMAD/reference/DICE.md) no
  longer pass numeric scores through text, which lost precision.
- [`PE()`](https://zqzneptune.github.io/SMAD/reference/PE.md) again adds
  the bait-prey evidence from both directions, PE = S_ij + S_ji + M_ij
  (Collins et al., 2007, Eq. 4). Since 1.27.9 it added S_ij twice and
  never S_ji, so a protein that failed to pull down its partner when
  used as a bait no longer counted against the pair. A bait that never
  pulled down the other protein now also contributes log10(1 - r) per
  run when that protein was never seen as a prey, instead of nothing. On
  `TestDatInput` 6,682 of 182,740 PE scores change.
- [`CompPASS()`](https://zqzneptune.github.io/SMAD/reference/CompPASS.md)
  was rewritten from the published formulas (Sowa et al., 2009; Behrends
  et al., 2010; Huttlin et al., 2015). Runs that share a bait are now
  treated as that bait’s replicates: a run in which the prey was not
  detected counts as 0 in the average TSC and in the entropy, and the WD
  exponent p is the number of runs in which the prey was detected. The
  old code counted input rows instead, so a prey seen in one of two
  replicates got twice its average TSC and an entropy of 0 (0.81 in
  BioPlex), and zero or repeated rows inflated p. Results no longer
  depend on whether the input lists undetected runs. The mean and SD of
  a prey now include the run in which it was itself the bait, as in Sowa
  et al. (2009); this changes Z and WD for preys that are also baits. On
  `TestDatInput`, which has one run per bait, only 3 of 5,000 Z and WD
  scores change.
  [`CompPASS()`](https://zqzneptune.github.io/SMAD/reference/CompPASS.md)
  now needs at least two baits.

### Other changes

- Added unit tests for all scoring functions (testthat 3rd edition),
  including hand-computed checks against the published formulas.
- Corrected the
  [`PE()`](https://zqzneptune.github.io/SMAD/reference/PE.md) reference
  to Collins et al. (2007), Mol Cell Proteomics 6:439, and documented
  the defaults of `rBait` and `cntPseudo`.
- Removed the top-level `cleanup` script.
- Added a session-information section to the vignette.

## SMAD 1.3.2

- Add [`Hart()`](https://zqzneptune.github.io/SMAD/reference/Hart.md)
  function
- Add [`DICE()`](https://zqzneptune.github.io/SMAD/reference/DICE.md)
  function

## SMAD 1.3.1

- Add [`PE()`](https://zqzneptune.github.io/SMAD/reference/PE.md)
  function combing Spoke and Matrix model

## SMAD 0.1.0

### New functions

- Spoke model
  [`CompPASS()`](https://zqzneptune.github.io/SMAD/reference/CompPASS.md)
  function.

- Matrix model
  [`HG()`](https://zqzneptune.github.io/SMAD/reference/HG.md) function.

### Improved speed by Rcpp computing
