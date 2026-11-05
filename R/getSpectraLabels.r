#' Extract Real Classes From PeakOccuranceMatrix
#' 
#' This function extracts the data from the 'Class' column of a
#'  Peak-Occurance Matrix. Should only be used if manually-determined
#'  identities have been recorded added (will return 'Unknown' otherwise).
#' 
#' @param matrices An object of class 'peakOccuranceMatrix' or 'peakOccuranceMatrixList' (outputs of
#'  [readPeakMatrices()]).
#' @param realClasses Logical. If TRUE, extract manually assigned classes;
#'  otherwise extract sample names. Defaults to FALSE.
#' 
#' @return object of class [spectraLabels()] or [spectraLabelsList()].
#' 
#' @examples
#' \dontrun{
#' getSpectraLabels(matrices = matrices)
#' }

#' @export
#generic function
getSpectraLabels <- function(matrices,
                             realClasses = FALSE) {
  message(paste("ERROR: 'matrices' must be of class 'peakOccuranceMatrix'",
                "or 'peakOccuranceMatrixList'"))
}

#method for single dataset
#' @rdname getSpectraLabels
setMethod("getSpectraLabels",
          signature = c(matrices = "peakOccuranceMatrix"),
          definition = function(matrices,
                                realClasses) {
    #if real classes
    if (realClasses == TRUE) {
      labels <- spectraLabels(matrices[,'Class'])
    #if not
    } else if (realClasses == FALSE) {
      labels <- spectraLabels(.getSampleNames(matrices))
    #if non-boolean input
    } else {
      stop("ERROR: realClasses must be TRUE or FALSE")
    }
    return(labels)
})

#method for multiple datasets
#' @rdname getSpectraLabels
setMethod("getSpectraLabels",
          signature = c(matrices = "peakOccuranceMatrixList"),
          definition = function(matrices,
                                realClasses) {
    #for all datasets
    labelsAll <- lapply(matrices@matrices, function(x) {
        labels <- getSpectraLabels(matrices = x,
                                   realClasses = realClasses)
    })
    #format as class realClassesList
    labelsAll <- spectraLabelsList(data = labelsAll,
                                   names = matrices@names)
    return(labelsAll)
})

#subfunction for isolating sample names
.getSampleNames <- function(matrices) {
  #isolate first column
  paths <- matrices[,1]
  #for all samples
  names <- lapply(paths, basename)    
  return(unlist(names))
}