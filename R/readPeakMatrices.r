#' Read Peak-Occurace Matrices 
#' 
#' This function reads all '.csv' files in in the provided directory,
#' saving them as 'peakOccuranceMatrix' objects (within a
#' 'peakOccuranceMatrixList' object if there are multiple).
#' 
#' @param matrixDir A path. Should direct to a folder containing ONLY peak-occurance 
#'  matrices, all of which will be loaded. 
#' @param names A vector of names for the loaded peak-occurance matrices.
#'  Defaults to NULL (names of original '.csv' files will be used).
#' @return 'peakOccuranceMatrix'(see [peakOccuranceMatrix()]) or 'peakOccuranceMatrixList'
#'  (see [peakOccuranceMatrixList()]).
#' 
#' @examples
#' \dontrun{
#' readPeakMatrices(matrixDir = pathToMatrices)
#' 
#' readPeakMatrices(matrixDir = pathToMatrices, names = c("dataset1", "dataset2", "dataset3"))
#' }

#' @importFrom utils read.csv
#' @export
readPeakMatrices <- function(matrixDir,
                             names = NULL) {
  #get list of .csv files in folder#
  matrixPaths <- list.files(path = matrixDir,
                            pattern = ".csv",
                            full.names = FALSE)
  #Error if no .csv files in directory#
  if (length(matrixPaths) == 0) {
    stop("No '.csv' files in provided directory")
  }
  #read#
  matrices <- lapply(matrixPaths,
                       function(x) {
    matrix <- read.csv(paste0(matrixDir,
                              "/",
                              x))
    #convert to 'peakOccuranceMatrix'#
    matrix <- peakOccuranceMatrix(as.matrix(matrix))
  })
  #check for multiple matrices#
  if (length(matrices) > 1) {
    #format default names if needed#
    if (length(names) < length(matrices)) {
        message(paste("Warning: Dataset names were either not specified,",
                      "or too few dataset names were specified:",
                      "Default names have been assigned instead."))
        names <- matrixPaths
    }
    #convert matrix list to 'peakOccurancMatrixlist'#
    matrices <- peakOccuranceMatrixList(matrices = matrices,
                                        names = names)
    #return#
    return(matrices)
  }
  #otherwise return singular 'peakOccuranceMatrix'
  return(matrices[[1]])
}
