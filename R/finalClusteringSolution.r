#' S4 Class for Single Dataset's Final Clustering Solution
#' 
#' Contains the final clustering solution for a given dataset (see [getFinalSolution()]),
#'  as well as any information describing any other splits in the hierarchy that may be
#'  of biological relevance.
#' 
#' @slot solution A numeric vector describing the final clusters spectra have been sorted into.
#' @slot extraSplits A list of numeric vectors describing other splits of potential biological
#'  relevance.

#class definition
finalClusteringSolution <- setClass("finalClusteringSolution",
                                    slots = c(solution = "numeric",
                                              extraSplits = "numeric"))