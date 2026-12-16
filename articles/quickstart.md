# SMAD Quick Start

## Introduction

This R package implements statistical modelling of affinity
purification–mass spectrometry (AP-MS) data to compute confidence scores
to identify *bona fide* protein-protein interactions (PPI).

## Prepare Input Data

Prepare input data into the dataframe *datInput* with the following
format:

| idRun        | idBait  | idPrey  |     countPrey      |       lenPrey       |
|--------------|:-------:|:-------:|:------------------:|:-------------------:|
| AP-MS run ID | Bait ID | Prey ID | Prey peptide count | Prey protein length |

``` r

library(SMAD)
data("TestDatInput")
head(TestDatInput)
#>       idRun idBait idPrey countPrey lenPrey
#> 7452  68982  TIMP2  ACTC1        15     377
#> 8016  66491  CASP1   CDK4         9     303
#> 7162  68486   BTG3  RPL24         3     157
#> 8086  66491  CASP1 IMPDH2         9     514
#> 23653 72934    LUM  THOP1         7     689
#> 9196  67747    FAS   RFC5         9     340
```

The test data is subset from the unfiltered BioPlex 2.0 data, which
consists of apoptosis proteins as baits.

## Methods

### CompPASS

Comparative Proteomic Analysis Software Suite (CompPASS) is based on
spoke model. This algorithm was developed by Dr. Mathew Sowa for
defining the human deubiquitinating enzyme interaction landscape [(Sowa,
Mathew E., et al., 2009)](https://doi.org/10.1016/j.cell.2009.04.042),
following Dr. Sowa’s CompPASS tutorial (formerly online at the Harvard
Medical School IP-MS/MS database site). The output includes Z-score,
S-score, D-score and the weighted D-score (WD) [(Behrends, Christian, et
al., 2010)](https://doi.org/10.1038/nature09204), normalized so that the
top 2% of scores are at least 1, and the replicate entropy used in
BioPlex 1.0 [(Huttlin, Edward L., et al.,
2015)](https://doi.org/10.1016/j.cell.2015.06.043) and BioPlex 2.0
[(Huttlin, Edward L., et al.,
2017)](https://www.nature.com/articles/nature22366). Runs that share a
bait are treated as replicates of that bait. BioPlex also adds a naive
Bayes classifier (CompPASS-Plus), which is not part of this function.

``` r

scoreCompPASS <- CompPASS(TestDatInput)
head(scoreCompPASS)
#>   idBait idPrey AvePSM    scoreZ    scoreS    scoreD Entropy   scoreWD
#> 1  AIFM3  AIFM1     20 7.9382230 36.055513 36.055513       0 1.6903085
#> 2  AIFM3  ALDOA     14 2.6586313  9.095453  9.095453       0 0.2308028
#> 3  AIFM3 ATP5A1      5 0.5826082  5.700877  5.700877       0 0.1529845
#> 4  AIFM3   CALR      4 0.8703043  4.654747  4.654747       0 0.1161689
#> 5  AIFM3   CCT2     24 3.1558989 12.489996 12.489996       0 0.3398374
#> 6  AIFM3   CCT4     20 2.8371693  9.013878  9.013878       0 0.2135599
```

Based on the scores, bait-prey interactions could be ranked and ready
for downstream analyses.

![](quickstart_files/figure-html/CompPASS_output_figure-1.png)

### HGScore

HGScore Scoring algorithm based on a hypergeometric distribution error
model [(Hart et al., 2007)](https://doi.org/10.1186/1471-2105-8-236)
with incorporation of NSAF [(Zybailov, Boris, et al.,
2006)](https://doi.org/10.1021/pr060161n). This algorithm was first
introduced to predict the protein complex network of Drosophila
melanogaster [(Guruharsha, K. G., et al.,
2011)](https://doi.org/10.1016/j.cell.2011.08.047). This scoring
algorithm was based on matrix model. Unlike CompPASS, we need protein
length for each prey in the additional column.

``` r

scoreHG <- HG(TestDatInput)
head(scoreHG)
#>   InteractorA InteractorB ppiTN tnA  tnB       PPI NMinTn       HG
#> 1         A2M        ACLY     1 122 1197  A2M~ACLY 477317 1.332237
#> 2         A2M         AGK     1 122  940   A2M~AGK 477317 1.542777
#> 3         A2M        AGO1     1 122 1501  A2M~AGO1 477317 1.142332
#> 4         A2M        AHCY     1 122 2349  A2M~AHCY 477317 0.793501
#> 5         A2M       AHSA1     1 122  386 A2M~AHSA1 477317 2.364497
#> 6         A2M       AKAP8     1 122  317 A2M~AKAP8 477317 2.552811
```

![](quickstart_files/figure-html/HG_output_figure-1.png)

Note that HG scoring implements matrix models, which leads to a large
increase in the number of inferred protein-protein interactions.

## Session information

``` r

sessionInfo()
#> R version 4.6.2 (2026-10-29)
#> Platform: x86_64-pc-linux-gnu
#> Running under: Ubuntu 26.04.1 LTS
#> 
#> Matrix products: default
#> BLAS:   /usr/lib/x86_64-linux-gnu/openblas-pthread/libblas.so.3 
#> LAPACK: /usr/lib/x86_64-linux-gnu/openblas-pthread/libopenblasp-r0.3.32.so;  LAPACK version 3.12.0
#> 
#> locale:
#>  [1] LC_CTYPE=C.UTF-8       LC_NUMERIC=C           LC_TIME=C.UTF-8       
#>  [4] LC_COLLATE=C.UTF-8     LC_MONETARY=C.UTF-8    LC_MESSAGES=C.UTF-8   
#>  [7] LC_PAPER=C.UTF-8       LC_NAME=C              LC_ADDRESS=C          
#> [10] LC_TELEPHONE=C         LC_MEASUREMENT=C.UTF-8 LC_IDENTIFICATION=C   
#> 
#> time zone: UTC
#> tzcode source: system (glibc)
#> 
#> attached base packages:
#> [1] stats     graphics  grDevices utils     datasets  methods   base     
#> 
#> other attached packages:
#> [1] SMAD_1.31.1      BiocStyle_2.40.0
#> 
#> loaded via a namespace (and not attached):
#>  [1] jsonlite_2.0.0      dplyr_1.2.1         compiler_4.6.2     
#>  [4] BiocManager_1.30.27 tidyselect_1.2.1    Rcpp_1.1.2         
#>  [7] parallel_4.6.2      tidyr_1.3.2         jquerylib_0.1.4    
#> [10] systemfonts_1.3.6   RcppAlgos_2.10.5    textshaping_1.1.0  
#> [13] yaml_2.3.12         fastmap_1.2.0       R6_2.6.1           
#> [16] generics_0.1.4      knitr_1.52          tibble_3.3.1       
#> [19] bookdown_0.48       desc_1.4.3          bslib_0.12.0       
#> [22] pillar_1.11.1       rlang_1.3.0         cachem_1.1.0       
#> [25] xfun_0.63           fs_2.1.0            sass_0.5.0         
#> [28] otel_0.3.0          cli_3.6.6           withr_3.0.3        
#> [31] pkgdown_2.2.1       magrittr_2.0.5      digest_0.6.39      
#> [34] gmp_0.7-5.1         lifecycle_1.0.5     vctrs_0.7.4        
#> [37] evaluate_1.0.5      glue_1.8.1          data.table_1.18.6.1
#> [40] ragg_1.6.0          purrr_1.2.2         rmarkdown_2.32     
#> [43] tools_4.6.2         pkgconfig_2.0.3     htmltools_0.5.9
```
