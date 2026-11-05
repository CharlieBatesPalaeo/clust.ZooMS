#' Perform Hierarchical Clustering on Peak-Occurance Matrices
#' 
#' This function performs the requested hierarchical clustering on the inputted
#' peak-occurance matrices, outputting both clustering objects and distances
#' objects.
#' 
#' @param matrices An object of class 'peakOccuranceMatrix' or 'peakOccuranceMatrixList' (outputs of
#'  [readPeakMatrices()]).
#' @param distanceMetric OPTIONAL: A character string. Specifies the distance metric used to calculate
#'  the distances between spectra. As per the function used ([stats::dist()]), must be one of 
#'  "euclidean", "maximum", "manhattan", "canberra", "binary" or "minkowski". default is "euclidean".
#' @param clusteringMethod A character string or vector of character strings. Specifies the
#'  clustering method to be performed. Must be one of "agnes" (see [stats::hclust()]), "diana"
#'  (see [cluster::diana()]), or "hdbscan" (see [dbscan::hdbscan()]). In the case of "agnes",
#'  the method for inter-cluster distance calculation must also be specified (format as c("agnes", "x")).
#'  As per the function used, must be one of "ward.D", "ward.D2", "single", "complete",
#'  "average" (= UPGMA), "mcquitty" (= WPGMA), "median" (= WPGMC) or "centroid" (= UPGMC). default is
#'  c("agnes", "average").
#' 
#' @return 'hierachy' (see [hierarchy()]) or 'hierarchyList' (see [hierarchyList()]).
#' 
#' @details Default settings are those recommended for best results (see Bates...).
#' 
#' @references Bates, C. & Buckley, M. (...)...
#' 
#' @examples
#' \dontrun{
#' hierarchicalClustering(matrices = peakOccuranceMatrix)
#' 
#' hierarchicalClustering(matrices = peakOccuranceMatrix,
#'                        distanceMetric = "binary",
#'                        clusteringMethod = c("agnes", "single"))
#' 
#' hierarchicalClustering(matrices = peakOccuranceMatrix,
#'                        clusteringMethod = "diana")
#' }

#' @importFrom stats dist
#' @importFrom stats hclust
#' @export
#generic function
hierarchicalClustering <- function(matrices,
                                  distanceMetric = "euclidean",
                                  clusteringMethod = c("agnes", "average")) {
  message(paste("ERROR: 'matrix' must be of class 'peakOccuranceMatrix'",
                "or 'peakOccuranceMatrixList'"))
}

#method for single dataset#
#' @rdname hierarchicalClustering
setMethod("hierarchicalClustering",
          signature = c(matrices = "peakOccuranceMatrix"),
          definition = function(matrices,
                                distanceMetric,
                                clusteringMethod) {
    #convert matrix to numerix
    matricesNumeric <- matrices[,2:(ncol(matrices)-1)]
    matricesNumeric <- matrix(as.numeric(matricesNumeric), ncol = ncol(matricesNumeric))  
    #compute distance matrix#
    #distances <- dist(matrices[,2:(ncol(matrices)-1)],
    #                method = distanceMetric)
    distances <- dist(matricesNumeric,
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
#' @rdname hierarchicalClustering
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