#' Function
#' 

#' @export
#generic function
getRealClasses <- function(matrices) {
  message(paste("ERROR: 'matrices' must be of class 'peakOccuranceMatrix'",
                "or 'peakOccuranceMatrixList'"))
}

#method for single dataset
setMethod("getRealClasses",
          signature = c(matrices = "peakOccuranceMatrix"),
          definition = function(matrices) {
    #get real classes#
    return(matrices$Class)
})