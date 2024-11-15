#' S4 Class for Single Dataset's Higher-Level Real Classes
#' 
#' Contains higher-level taxonomic groupings of spectra within a given dataset
#'  (only use if manual identifications are available).
#' 
#' @slot taxa Character vector listing any higher-level taxonomic groupings present within the dataset.
#' @slot subTaxa List specifying the listed taxa (those in peak occurance matrix) within each taxa in the 'taxa'slot.

#class definition
higherLevelTaxa <- setClass("higherLevelTaxa",
                            slots = c(taxa = "character",
                                      subTaxa = "list"))