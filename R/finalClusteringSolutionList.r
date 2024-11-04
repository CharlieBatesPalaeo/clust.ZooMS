#' S4 Class for the Final Clustering Solutions of Multiple Datasets
#' 
#' Contains the final clustering (see [getFinalSolution()])solutions
#'  for multiple datasets, as well as associated dataset names.
#' 
#' @slot solutions A list of 'finalClusteringSolution()' objects
#'  (see [finalClusteringSolution()]).
#' @slot names A character vector of names for corresponding solution lists
#'  (inherited from 'clusteringSolutionsList' object)

#class definition
finalClusteringSolutionList <- setClass("finalClusteringSolutionList",
                                        slots = c(solutions = "list",
                                                  names = "character"))