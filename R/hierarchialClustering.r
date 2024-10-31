#'
#' 

#generic function
hierarchicalClustering <- function(matrices,
                                  distanceMetric = "euclidean",
                                  clusteringMethod = c("agnes", "average")) {
  message(paste("ERROR: 'matrix' must be of class 'peakOccuranceMatrix'",
                "or 'peakOccuranceMatrixList'"))
}

#method for single dataset#
setMethod("hierarchicalClustering",
          signature = c(matrices = "peakOccuranceMatrix"),
          definition = function(matrices,
                                distanceMetric,
                                clusteringMethod) {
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
        hierarchy <- cluster::diana(distances)
    } else if (clusteringMethod == "hdbscan") {
        hierarchy <- dbscan::hdbscan(distances, minPts = 2)
    } else {
        stop(paste("clusteringMethod is not valid. Must be 'agnes',",
             "'diana', or 'hdbscan'."))
    }
    #format as class hierarchy#
    h <- hierarchy(tree = hierarchy,
                   distances = distances)
    return(h)
})

#method for multiple datasets
setMethod("hierarchicalClustering",
          signature = c(matrices = "peakOccuranceMatrixList"),
          definition = function(matrices,
                                distanceMetric,
                                clusteringMethod) {
    #for all datasets#
    hList <- lapply(matrices@matrices, function(x) {
        #perform clustering#
        h <- hierarchicalClustering(matrices = x,
                                   distanceMetric = distanceMetric,
                                   clusteringMethod = clusteringMethod)
    })
    #format as class hierarchyList#
    hList <- hierarchyList(hierarchies = hList,
                           names = matrices@names)
    #return
    return(hList)
})