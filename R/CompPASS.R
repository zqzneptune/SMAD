#' CompPASS
#' Comparative Proteomic Analysis Software Suite (CompPASS) scores for
#' bait-prey pairs in a spoke model (Sowa et al., 2009), with the weighted
#' D-score (Behrends et al., 2010) and replicate entropy (Huttlin et al.,
#' 2015) used in BioPlex.
#'
#' The stats table has one column per bait. Runs that share a bait are
#' treated as replicates of that bait: the bait's TSC for a prey is the
#' average over all of its runs, and a run in which the prey was not
#' detected counts as 0 (rows with \code{countPrey = 0} may be given but are
#' not needed). If a run lists the same prey more than once, the largest
#' count is used. With \eqn{X_{i,j}} the average TSC of prey \eqn{j} with
#' bait \eqn{i}, \eqn{k} the number of baits, \eqn{f_j} the number of baits
#' in which \eqn{j} was detected and \eqn{p_{i,j}} the number of runs of bait
#' \eqn{i} in which \eqn{j} was detected:
#' \itemize{
#'   \item \code{scoreZ}: \eqn{(X_{i,j} - \bar{X}_j) / \sigma_j}, where the
#'     mean and standard deviation are taken over all \eqn{k} baits,
#'     counting 0 for baits without the prey (Sowa et al., 2009, Eq. 1-2).
#'   \item \code{scoreS}: \eqn{\sqrt{X_{i,j} k / f_j}}.
#'   \item \code{scoreD}: \eqn{\sqrt{X_{i,j} (k / f_j)^{p_{i,j}}}}, the raw
#'     D-score (Sowa et al., 2009, Eq. 3).
#'   \item \code{scoreWD}: \eqn{\sqrt{X_{i,j} ((k / f_j)
#'     (\sigma_j / \bar{X}_j))^{p_{i,j}}}} (Behrends et al., 2010), divided
#'     by its 98th percentile so that the top 2\% score 1 or more
#'     (Huttlin et al., 2015).
#'   \item \code{Entropy}: Shannon entropy (base 2) of the prey's TSC across
#'     the bait's runs, with a pseudocount of 0.5 added to each run
#'     (Huttlin et al., 2015, Figure S1). It is 0 for baits with one run.
#' }
#' At least two baits are required.
#'
#' @title CompPASS
#' @param datInput A dataframe with column names: idRun, idBait, idPrey,
#' countPrey. Each row represent one unique protein captured in one
#' pull-down experiment
#' @return A data frame with one row per bait-prey pair detected at least
#' once, with columns idBait, idPrey, AvePSM, scoreZ, scoreS, scoreD,
#' Entropy and scoreWD.
#'
#' @author Qingzhou Zhang, \email{zqzneptune@hotmail.com}
#'
#' @references Sowa, Mathew E., et al. "Defining the human deubiquitinating
#' enzyme interaction landscape." Cell 138.2 (2009): 389-403.
#' \doi{10.1016/j.cell.2009.04.042}
#' @references Behrends, Christian, et al. "Network organization of the
#' human autophagy system." Nature 466.7302 (2010): 68-76.
#' \doi{10.1038/nature09204}
#' @references Huttlin, Edward L., et al. "The BioPlex network: a systematic
#' exploration of the human interactome." Cell 162.2 (2015): 425-440.
#' \doi{10.1016/j.cell.2015.06.043}
#' @references Huttlin, Edward L., et al. "Architecture of the human
#' interactome defines protein communities and disease networks."
#' Nature 545.7655 (2017): 505.
#' \doi{10.1038/nature22366}
#'
#' @importFrom data.table as.data.table
#' @importFrom data.table uniqueN
#' @importFrom data.table setorder
#' @importFrom stats quantile
#' @export
#' @examples
#' data(TestDatInput)
#' datScore <- CompPASS(TestDatInput)
#' head(datScore)

CompPASS <- function(datInput) {
    colInput <- c("idRun", "idBait", "idPrey", "countPrey")
    .checkInput(datInput, colInput)

    dt <- data.table::as.data.table(datInput[, colInput])
    k <- data.table::uniqueN(dt$idBait)
    if (k < 2L) {
        stop("CompPASS needs runs from at least two baits")
    }

    ## Runs of each bait; all of them are replicates of that bait.
    nRun <- dt[, list(nRun = data.table::uniqueN(idRun)), by = "idBait"]
    ## One TSC per run and prey.
    tsc <- dt[, list(tsc = max(countPrey)), by = c("idBait", "idPrey", "idRun")]
    tsc <- merge(tsc, nRun, by = "idBait")

    ## Average TSC over all runs of the bait (undetected runs count as 0),
    ## number of runs with the prey, and replicate entropy.
    st <- tsc[, list(
        AvePSM = sum(tsc) / nRun[1L],
        p = sum(tsc > 0),
        Entropy = .runEntropy(tsc, nRun[1L])
    ), by = c("idBait", "idPrey")]
    st <- st[st$p > 0, ]

    ## Per-prey statistics over all k baits, with 0 for baits without it.
    st[, `:=`(f = .N, Mean = sum(AvePSM) / k), by = "idPrey"]
    st[, SD := sqrt((sum((AvePSM - Mean)^2) + (k - f) * Mean^2) / (k - 1)),
        by = "idPrey"]

    st[, `:=`(
        scoreZ = (AvePSM - Mean) / SD,
        scoreS = sqrt(AvePSM * k / f),
        scoreD = sqrt(AvePSM * (k / f)^p),
        scoreWD = sqrt(AvePSM * ((k / f) * (SD / Mean))^p)
    )]
    wd <- st$scoreWD[is.finite(st$scoreWD)]
    st[, scoreWD := scoreWD / unname(stats::quantile(wd, 0.98))]

    data.table::setorder(st, idBait, idPrey)
    colOut <- c("idBait", "idPrey", "AvePSM", "scoreZ", "scoreS", "scoreD",
        "Entropy", "scoreWD")
    as.data.frame(st[, colOut, with = FALSE])
}

## Shannon entropy (bits) of one prey's TSC over the n runs of a bait, with
## a pseudocount of 0.5 per run (Huttlin et al., 2015). Runs without the
## prey are not listed in x and count as 0.
.runEntropy <- function(x, n) {
    x <- c(x, numeric(n - length(x))) + 0.5
    q <- x / sum(x)
    -sum(q * log2(q))
}
