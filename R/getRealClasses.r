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
    #get real classes (class = realClasses)
    realClasses <- realClasses(matrices[,'Class'])
    return(realClasses)
})

#method for multiple datasets
setMethod("getRealClasses",
          signature = c(matrices = "peakOccuranceMatrixList"),
          definition = function(matrices) {
    #for all datasets
    realClassesAll <- lapply(matrices@matrices, function(x) {
        realClasses <- realClasses(x[,'Class'])
    })
    #format as class realClassesList
    realClassesAll <- realClassesList(data = realClassesAll,
                                      names = matrices@names)
    return(realClassesAll)
})




setMethod("getRealClasses",
          signature = c(matrices = "peakOccuranceMatrixList"),
          definition = function(matrices) {
    #list to fill#
    realClassList <- c()
    #apply to all matrices#
            for (i in seq_along(matrices)) {
              getRealClasses(matrices = matrices[[i]],
                             outputName = outputName)
              realClassList[[i]] <- get(outputName)
            }
            #save with names of original .csv files#
            names(realClassList) <- names(matrices)
            assign(outputName,
                   realClassList,
                   envir = parent.frame())
          })