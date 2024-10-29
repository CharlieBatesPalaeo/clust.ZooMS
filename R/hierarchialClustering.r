#'
#' 

#generic function
hierarchialClustering <- function(matrices,
                                  distanceMetric = "euclidean",
                                  clusteringMethod = c("agnes", "average")) {
  message(paste("ERROR: 'matrix' must be of class 'peakOccuranceMatrix'",
                "or 'peakOccuranceMatrixList'"))
}

#method for single dataset#
setMethod("hierarchialClustering",
          signature = c(matrices = "peakOccuranceMatrix"),
          definition = function(matrices,
                                distanceMetric = "euclidean",
                                clusteringMethod = c("agnes", "average")) {
    #compute distance matrix#
    distances <- dist(matrices[,2:(ncol(matrices)-1)],
                    method = distanceMetric)
    #instructions for different clustering methods#
    if ("agnes" %in% clusteringMethod) {
        #stop if more/less than two arguments in clusteringMethod#
        if (length(clusteringMethod) != 2) {
            stop(paste("clusteringMethod must also specify merging method",
                       "if for agens clustering. Run help(hierarchicalClustering)",
                       "for more information"))
        }
        hierarchy <- hclust(distances,
                        method = clusteringMethod[2])
    } else if (clusteringMethod == "diana") {
        hierarchy <- diana(distances)
    } else if (clusteringMethod == "hdbscan") {
        hierarchy <- hdbscan(distances, minPts = 2)
    } else {
        stop("clusteringMethod is not valid. Must be 'agnes',"
             "'diana', or 'hdbscan'.")
    }
    #format as class hierarchy#
    hierarchy <- hierarchy(tree = hierarchy,
                           distances = distances)
})