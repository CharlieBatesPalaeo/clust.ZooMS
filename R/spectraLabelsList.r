#' S4 Class for the pre-determined Identities of Mass Spectra from Multiple Datasets
#'
#' @slot data A list of 'realClasses' objects (see [realClasses()])
#' @slot names A character vector of names for corresponding solution lists
#'  (inherited from 'peakOccuranceMatrixList' object)

#class definition
spectraLabelsList <- setClass("spectraLabelsList",
                            slots = c(data = "list",
                                      names = "character"))