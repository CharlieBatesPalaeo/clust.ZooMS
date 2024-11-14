#' S4 Class for Single Dataset's Clustering Solutions
#' 
#' Contains the optimal clustering solutions (see [getOptimalTreeCuts()]) for a given dataset, at all levels of K, as well
#' as associated silhouette width information.
#' 
#' @slot solutions A list containing optimal clustering solutions for all levels of K.
#' @slot meanSilWidths A vector containing the mean silhouette widths of all clustering solutions.

#class definition
clusteringSolutions <- setClass("clusteringSolutions",
                                slots = c(solutions = "list",
                                meanSilWidths = "numeric",
                                nodeLabels = "numeric")
)