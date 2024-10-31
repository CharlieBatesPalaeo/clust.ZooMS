#' S4 Class for Multiple Hierarchy Objects
#' 
#' Contains multiple 'peakOccuranceMatrix' objects.
#' 
#' @slot hierarchies A list of hierarchies
#' @slot names A vector of names for corresponding hierarchies (inherited from 'peakOccuranceMatrix' object).

#class definition
hierarchyList <- setClass("hierarchyList",
                          slots = c(hierarchies = "list",
                                    names = "character")
)