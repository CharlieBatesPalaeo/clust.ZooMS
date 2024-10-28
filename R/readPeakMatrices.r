

## helper function for creating custom class
peakOccuranceMatrix <- setClass("peakOccuranceMatrix",
                                 contains = "data.frame")

## master function
#' @export
readPeakMatrices <- function(matrixDir,
                             outputName) {
  #get list of .csv files in folder#
  matrixPaths <- list.files(path = matrixDir,
                            pattern = ".csv",
                            full.names = FALSE)
  #read#
  matrixList <- lapply(matrixPaths,
                       function(x) {
    matrix <- read.csv(paste0(matrixDir,
                              "\\",
                              x))
    #save as class 'peakOccuranceMatrix'#
    matrix <- peakOccuranceMatrix(matrix)
  })
  #check for multiple matrices#
  if (length(matrixList) > 1) {
    #if multiple matrices, save as class 'peakOccurancMatrixlist'#
    matrixList <- structure(matrixList,
                            class = "peakOccuranceMatrixList")
    #Save with names of .csv files#
    names(matrixList) <- matrixPaths 
    assign(outputName,
           matrixList,
           parent.frame())
  } else {
    #if not, save as class 'PeakOccuranceMatrix'#
    assign(outputName,
          matrixList[[1]],
          envir = parent.frame())
  }
}