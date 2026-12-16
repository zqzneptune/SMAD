#' HGScore
#' Scoring algorithm based on a hypergeometric distribution error model 
#' (Hart et al.,2007) with incorporation of NSAF (Zybailov, Boris, et al., 2006)
#' . This algorithm was first introduced to predict the protein complex network 
#' of Drosophila melanogaster (Guruharsha, K. G., et al., 2011). This scoring 
#' algorithm was based on matrix model.
#'
#' @title HGScore
#' @param datInput A dataframe with column names: idRun, idPrey, countPrey, 
#' lenPrey. Each row represent one unique protein captured in one pull-down 
#' experiment.
#'
#' @return A dataframe consists of pairwise combindation of preys identified in 
#' the input with HG scores indicating interacting probabilities computed from 
#' negative log transformed Hypergeometric test P-values.
#'
#' @author Qingzhou Zhang, \email{zqzneptune@hotmail.com}
#' @references Guruharsha, K. G., et al. 'A protein complex network of 
#' Drosophila melanogaster.' Cell 147.3 (2011): 690-703.
#' \doi{10.1016/j.cell.2011.08.047}
#' @references Hart, G. Traver, Insuk Lee, and Edward M. Marcotte. 
#' 'A high-accuracy consensus map of yeast protein complexes reveals modular 
#' nature of gene essentiality.' BMC bioinformatics 8.1 (2007): 236.
#' \doi{10.1186/1471-2105-8-236}
#' @references Zybailov, Boris, et al. 'Statistical analysis of membrane 
#' proteome expression changes in Saccharomyces c erevisiae.' Journal of 
#' proteome research 5.9 (2006): 2339-2347.
#' \doi{10.1021/pr060161n}

#' @importFrom dplyr group_by
#' @importFrom dplyr summarise
#' @importFrom dplyr mutate
#' @importFrom dplyr left_join
#' @importFrom dplyr filter
#' @importFrom dplyr n
#' @importFrom tidyr spread
#' @importFrom magrittr %>%
#' @importFrom dplyr bind_rows
#' @importFrom stats setNames
#' @importFrom stats phyper
#' @importFrom RcppAlgos comboGeneral
#' @import Rcpp
#' @importFrom Rcpp evalCpp
#' @useDynLib SMAD
#' @export
#' @examples
#' data(TestDatInput)
#' datScore <- HG(TestDatInput)
#' head(datScore)


HG <- function(datInput) {
    .checkInput(datInput, c("idRun", "idPrey", "countPrey", "lenPrey"))
    datPPI <- .hgPairTn(datInput)
    colTn <- c("UniprotID", "ppiTN")
    tnProtein <-
        bind_rows(setNames(datPPI[, c("InteractorA", "ppiTN")], colTn),
            setNames(datPPI[, c("InteractorB", "ppiTN")], colTn)) %>%
        group_by(`UniprotID`) %>%
        summarise(minTn = sum(`ppiTN`))
    sumMinTnInteractorA <- setNames(tnProtein, c("InteractorA", "tnA"))
    sumMinTnInteractorB <- setNames(tnProtein, c("InteractorB", "tnB"))
    scorePPI <-
        datPPI %>%
        left_join(., sumMinTnInteractorA, by = "InteractorA") %>%
        left_join(., sumMinTnInteractorB, by = "InteractorB") %>%
        mutate(`PPI` = paste(`InteractorA`, `InteractorB`, sep = "~")) %>%
        mutate(`NMinTn` = sum(tnProtein$minTn) / 2) %>%
        ## P(X >= k) with X ~ Hypergeometric(N, n, m), as in Hart et al. (2007)
        mutate(`HG` = -phyper(`ppiTN` - 1, `tnA`, `NMinTn` - `tnA`,
            `tnB`, lower.tail = FALSE, log.p = TRUE))
    return(scorePPI)
}

## NSAF-based shared counts of each co-occurring prey pair: a data.frame with
## columns InteractorA, InteractorB (A < B) and ppiTN (> 0).
.hgPairTn <- function(datInput) {
    datCnt <-
        datInput %>%
        mutate(`NormalSpec` = `countPrey` / `lenPrey`) %>%
        group_by(`idRun`) %>%
        mutate(`SumNS` = sum(`NormalSpec`)) %>%
        mutate(`NSAF` = `NormalSpec` / `SumNS`) %>%
        group_by(`idRun`) %>%
        mutate(`NormalNSAF` = `NSAF` / min(`NSAF`)) %>%
        mutate(`Tn` = as.integer(sqrt(`NormalNSAF`)))
    d <- spread(datCnt[, c("idRun", "idPrey", "Tn")], `idRun`, `Tn`)
    g <- as.matrix(d[, -1])
    g[is.na(g)] <- 0
    g <- t(g)
    colnames(g) <- d$idPrey
    pps <- .pairs2(colnames(g))
    PPN <- .GetPPN(g)
    CppPPN <- PPN[lower.tri(PPN, diag = FALSE)]
    keep <- CppPPN != 0
    data.frame(
        `InteractorA` = pps[keep, 1],
        `InteractorB` = pps[keep, 2],
        `ppiTN` = CppPPN[keep],
        stringsAsFactors = FALSE
    )
}
