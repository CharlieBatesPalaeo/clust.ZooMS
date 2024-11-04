#' S4 Class for the Clustering Solutions of Multiple Datasets
#' 
#' Contains the optimal clustering solutions, for all levels of K, of multiple datasets.
#' 
#' @slot solutionLists A list of 'clusteringSolutions' objects (see [clusteringSolutions()]).
#' @slot names A character vector of names for corresponding solution lists (inherited from 'hierarchyList' object)

#class definition
clusteringSolutionsList <- setClass("clusteringSolutionsList",
                                    slots = c(solutionsList = "list",
                                              names = "character")
)
