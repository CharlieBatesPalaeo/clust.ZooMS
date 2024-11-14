#' S4 Class for the Plot Labels of a Single Dataset
#' Contains a character vector describing labels for plots. Can contain samples
#'  names or manually determined taxonomic identities

#class definition
spectraLabels <- setClass("spectraLabels",
                        contains = "character") 