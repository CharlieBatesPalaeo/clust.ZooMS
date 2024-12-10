#' Save Clustering Results as Folders containing Contsituent Spectra
#' 
#' 

#' @export
#generic function
saveClusteredMZXML <- function(matrices,
                               solution,
                               solutionDir) {
    message("ERROR MESSAGE")
}

#method for single dataset
setMethod("saveClusteredMZXML")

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