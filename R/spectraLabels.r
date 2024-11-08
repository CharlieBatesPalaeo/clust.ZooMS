#' S4 Class for the pre-determined Identities of Mass Spectra in a Single Dataset
#' 
#' Contains a character vector describing the manually assigned taxonomic
#' identities of all spectra in a dataset.

#class definition
spectraLabels <- setClass("spectraLabels",
                        contains = "character") 