#' S4 Class for Multiple Hierarchy Objects
#' 
#' Contains multiple 'peakOccuranceMatrix' objects.
#' 
#' @slot hierarchies A list of hierarchies
#' @slot names A vector of names for corresponding peak-occurance matrices (inherited from 'peakOccuranceMatrix' object).

hierarchyList <- setClass("hierarchyList",
                          slots = c(hierarchies = "list",
                                    names = "character")
)