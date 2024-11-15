#' S4 Class for the Higher-Level Real Classes of Multiple Datasets
#' 
#' Contains multiple [higherLevelTaxa()] objects.
#' 
#' @slot data A list of [higherLevelTaxa()] objects.
#' @slot names A vector of names for corresponding [higherLevelTaxa()] objects (inherited from 'peakOccuranceMatrix' object).

#class definition
higherLevelTaxaList <- setClass("higherLevelTaxaList",
                                slots = c(data = "list",
                                          names = "character"))