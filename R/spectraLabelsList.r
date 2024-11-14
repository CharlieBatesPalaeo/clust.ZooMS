#' S4 Classfor the Plot Labels of a Multiple Datasets
#'
#' @slot data A list of [spectraLabels()] objects.
#' @slot names A character vector of names for corresponding solution lists
#'  (inherited from 'peakOccuranceMatrixList' object)

#class definition
spectraLabelsList <- setClass("spectraLabelsList",
                            slots = c(data = "list",
                                      names = "character"))
