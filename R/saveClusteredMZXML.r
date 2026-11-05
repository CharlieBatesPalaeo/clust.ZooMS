#' Save Clustering Results as Folders containing Contsituent Spectra
#' 
#' This function copies spectra into newly created folders for each of a
#'  given final clustering solution's clusters and extra splits.
#' 
#' @param matrices An object of class [peakOccuranceMatrix()] or
#'  [peakOccuranceMatrixList()].
#' @param solution An object of class [finalClusteringSolution()] or
#'  [finalClusteringSolutionList()].
#' @param solutionDir A Path. Should direct to the folder you wish
#'  to save results into.
#' 
#' @return NULL
#' 
#' @details For solutions with 2 or more extra splits, folders are named
#'  alphabetically starting with the root-most split.
#' 
#' @examples
#' \dontrun{
#' saveClusteredMZXML(matrices = matrices,
#'                              solution = finalClusteringSolution,
#'                              solutionDir = pathToResultsFolder) 
#' }

#' @export
#generic function
saveClusteredMZXML <- function(matrices,
                               solution,
                               solutionDir) {
    stop("'matrices' and 'solution' must be compatible supported classes")
}

#method for single dataset
#' @rdname saveClusteredMZXML
setMethod("saveClusteredMZXML",
          signature = c(matrices = "peakOccuranceMatrix",
                        solution = "finalClusteringSolution"),
          definition = function(matrices,
                                solution,
                                solutionDir) {
    ##clusters in final solution
    #for all clusters
    for (i in unique(solution@solution)) {
        #isolate spectra dirs
        spectraDirs <- .isolateCluster(cluster = i,
                                       solution = solution@solution,
                                       matrix = matrices)
        #save cluster
        .saveCluster(cluster = i,
                     spectraDirs = spectraDirs,
                     solutionDir = solutionDir)
    }
    ##clusters in extra splits
    #for all extra splits
    for (i in 1:length(solution@extraSplits)) {
        #do nothing if length = 0
        if (length(solution@extraSplits) == 0) {
            next
        }
        #for both sides of split
        for (x in 1:2) {
            #isolate spectra dirs
            spectraDirs <- .isolateCluster(cluster = x,
                                           solution = solution@extraSplits[[i]],
                                           matrix = matrices)
            #save
            .saveCluster(cluster = paste0("extraSplit",
                                          LETTERS[i],
                                          x),
                         spectraDirs = spectraDirs,
                         solutionDir = solutionDir)
        }
    }
})

#method for multiple datasets
#' @rdname saveClusteredMZXML
setMethod("saveClusteredMZXML",
          signature = c(matrices = "peakOccuranceMatrixList",
                        solution = "finalClusteringSolutionList"),
          definition = function(matrices,
                                solution,
                                solutionDir) {
    #for all datasets
    for (i in seq_along(matrices@names)) {
        #create folder for dataset
        datasetDir <- file.path(solutionDir,
                                matrices@names[i])
        dir.create(datasetDir,
                   showWarnings = FALSE)
        #save clusters
        saveClusteredMZXML(matrices = matrices@matrices[[i]],
                           solution = solution@solutions[[i]],
                           solutionDir = datasetDir)
    }
})

#sub-function for isolating cluster
.isolateCluster <- function(cluster,
                            solution,
                            matrix) {
    #get indices of cluster in solution
    clusterIndices <- which(solution %in% cluster)
    #get directories to corresponding spectra
    spectraDirs <-  matrix[clusterIndices,1]
    #return
    return(spectraDirs)
}

#sub-function for creating a cluster's folder and copying spectra into it
.saveCluster <- function(cluster,
                         spectraDirs,
                         solutionDir) {
    #create folder if necessary
    clusterDir <- file.path(solutionDir,
                            cluster)
    dir.create(clusterDir,
               showWarnings = FALSE)
    #copy mzXML files into folder
    sapply(spectraDirs, function(x) {
        file.copy(from = x,
                  to = clusterDir,
                  overwrite = TRUE)
    })
}