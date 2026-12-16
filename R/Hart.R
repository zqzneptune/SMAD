#' Hart
#' Scoring algorithm based on a hypergeometric distribution error model
#' (Hart et al.,2007).
#'
#' @title Hart
#' @param datInput A dataframe with column names: idRun, idPrey. 
#' Each row represent one unique protein captured in one pull-down experiment.
#'
#' @return A dataframe of pairwise combinations of preys identified in the
#' input, with Hart scores indicating interacting probabilities computed from
#' negative log transformed hypergeometric test P-values.
#'
#' @author Qingzhou Zhang, \email{zqzneptune@hotmail.com}
#' @references Hart, G. Traver, Insuk Lee, and Edward M. Marcotte. 
#' 'A high-accuracy consensus map of yeast protein complexes reveals modular 
#' nature of gene essentiality.' BMC bioinformatics 8.1 (2007): 236.
#' \doi{10.1186/1471-2105-8-236}

#' @importFrom dplyr group_by
#' @importFrom dplyr summarise
#' @importFrom dplyr mutate
#' @importFrom dplyr left_join
#' @importFrom dplyr filter
#' @importFrom dplyr n
#' @importFrom tidyr separate
#' @importFrom tidyr spread
#' @importFrom magrittr %>%
#' @importFrom stats phyper
#' @importFrom stats setNames
#' @importFrom RcppAlgos comboGeneral
#' @importFrom utils unstack
#' @useDynLib SMAD
#' @export
#' @examples
#' data(TestDatInput)
#' datScore <- Hart(TestDatInput)
#' head(datScore)


Hart <- function(datInput) {
    .checkInput(datInput, c("idRun", "idPrey"))
    datCnt <- unique(datInput[, c("idRun", "idPrey")])
    tnInteractor <-
        datCnt %>%
        group_by(`idPrey`) %>%
        summarise(`Tn` = n())
    tnA <- setNames(tnInteractor, c("InteractorA", "TnA"))
    tnB <- setNames(tnInteractor, c("InteractorB", "TnB"))
    scorePPI <-
        .hartPairCounts(datCnt) %>%
        left_join(., tnA, by = "InteractorA") %>%
        left_join(., tnB, by = "InteractorB") %>%
        mutate(`totTn` = sum(tnInteractor$Tn)) %>%
        ## Hart et al. (2007): P(X >= k) with X ~ Hypergeometric(N, n, m),
        ## i.e. n = TnA "white" balls, N - n "black" balls, m = TnB draws.
        mutate(`Hart` = -phyper(`Freq` - 1, `TnA`, `totTn` - `TnA`,
            `TnB`, lower.tail = FALSE, log.p = TRUE))
    return(scorePPI)
}

## Number of runs in which each pair of preys co-occurs, as a data.frame with
## columns PPI ("A~B", A < B), InteractorA, InteractorB and Freq.
.hartPairCounts <- function(datCnt) {
    listCnt <- unstack(datCnt[, c("idPrey", "idRun")])
    listPPI <- lapply(listCnt, function(prt) {
        if (length(prt) > 1) {
            ps <- .pairs2(sort(prt))
            return(paste(ps[, 1], ps[, 2], sep = "~"))
        }
        return(NA)
    })
    datPPI <- as.data.frame(table(unlist(listPPI)), stringsAsFactors = FALSE)
    colnames(datPPI) <- c("PPI", "Freq")
    separate(data = datPPI, col = "PPI",
        into = c("InteractorA", "InteractorB"),
        sep = "~", remove = FALSE)
}
