#' S4 Class for Multiple Peak-Occurance Matrices
#' 
#' Contains multiple 'peakOccuranceMatrix' objects.
#' 
#' @slot matrices A list of peak-occurance matrices
#' @slot names A vector of names for corresponding peak-occurance matrices.

peakOccuranceMatrixList <- setClass("peakOccuranceMatrixList",
                                     slots = c(matrices = "list",
                                               names = "character")
)