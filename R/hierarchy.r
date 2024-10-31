#' S4 class for Single Hierarchy
#' 
#' Contains the output of hierarchical clustering
#' 
#' @slot tree An object of class 'hclust' (see [stats::hclust()]), 'diana' (see [cluster::diana()]), or 'hdbscan' (see [dbscan::hdbscan()]).
#' @slot distances An object of class 'dist' (see [stats::dist()])

#as to not confuse roxygen2
hierarchy <- setClass("hierarchy")

#set-up for accepting custom classes (definietly not the proper way but
#blame other packages for not defining their classes properly)
setClass("hclust")
setClass("diana")
setClass("hdbscan")
setClassUnion("allClusteringClasses", c("hclust","diana", "hdbscan"))

setClass("dist")

#class definition
hierarchy <- setClass("hierarchy",
                      slots = c(tree = "allClusteringClasses",
                                distances = "dist")
)
