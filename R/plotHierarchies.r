#' Function
#' 

#' @export
#generic function#
plotHierarchies <- function(hierarchies,
                            finalSolutions,
                            title = "Final Solution",
                            nodeLabels = NULL,
                            realClasses = NULL,
                            outputDir = NULL) {
  message(paste("ERROR: 'hierarchies' and 'finalSolutions' must be of class 'hierarchy'/",
                "\n",
                "      'hierarchyList' and 'finalClusteringSolution'/'finalClusteringSolutionList'", 
                "respectively"))
}

#single dataset method
setMethod("plotHierarchies",
          signature = c(hierarchies = "hierarchy",
                        finalSolutions = "finalClusteringSolution"),
          definition = function(hierarchies,
                                finalSolutions,
                                title,
                                nodeLabels,
                                realClasses,
                                outputDir) {
    #plot#
    .plotHierarchy(hierarchy = hierarchies,
                 solution = finalSolutions@solution,
                 extraSplits = finalSolutions@extraSplits,
                 title = title,
                 nodeLabels = nodeLabels,
                 realClasses = realClasses,
                 outputDir = outputDir)
})

#multiple dataset method
setMethod("plotHierarchies",
          signature = c(hierarchies = "hierarchyList",
                        finalSolutions = "finalClusteringSolutionList"),
          definition = function(hierarchies,
                                finalSolutions,
                                title,
                                nodeLabels,
                                realClasses,
                                outputDir) {
    #format titles
    if (all(title == "Final Solution")) {
        title = hierarchies@names
    }
    #error if invalid title input
    print(length(title))
    if (length(title) != length(hierarchies@hierarchies)) {
        stop(paste("ERROR: incorrect number of",
                      "names specified"))
    }
    #format nodeLabels
    nodeLabels <- lapply(nodeLabels@solutionsList, function(x) {
        return(x@nodeLabels)
    })
    #for all datasets
    for (i in seq_along(hierarchies@hierarchies)) {
        #plot
        plotHierarchies(hierarchies = hierarchies@hierarchies[[i]],
                        finalSolutions = finalSol@solutions[[i]],
                        nodeLabels = nodeLabels[[i]],
                        title = title[[i]],
                        outputDir = outputDir)
    }
})

#subfunction for formatting rectangles around extraSplits
#adapted from dendextend's rect.dendrogram function
.highlightExtraSplit <- function(dendrogram,
                                 extraSplit,
                                 lty) {
    #get dendrogram order#
    orderedLabels <- extraSplit[order.dendrogram(dendrogram)]
    #change labels after split to 3#
    endOfSplit1 <- max(which(orderedLabels %in% 1))
    endOfSplit2 <- max(which(orderedLabels %in% 2))
    orderedLabels[(max(c(endOfSplit1, endOfSplit2))+1):length(orderedLabels)] <- 3
    #get boundaries between clusters#
    clusterHeights <- table(orderedLabels)[unique(orderedLabels)+1]
    ClusterBoundaries <- c(0, cumsum(clusterHeights))
    ##get boundaries for rectangles##
    #get right boundary (same for both)#
    rectLimitR <- 0
    #get left boundary (same for both)#
    mergeHeights <- as.matrix(cophenetic(dendrogram))
    mergeHeights <- mergeHeights[order.dendrogram(dendrogram),
                                 order.dendrogram(dendrogram)]
    rectLimitL <- mergeHeights[endOfSplit1,
                               endOfSplit2]
    #for both sides of split#
    for (i in c(1,2)) {
        #get upper boundary#
        rectLimitT <- ClusterBoundaries[i + 2] + 0.5
        #get lower boundary#
        rectLimitB <- ClusterBoundaries[i+1] + 0.5
        #plot rectangle#
        rect(rectLimitL,
             rectLimitB,
             rectLimitR,
             rectLimitT,
             border = 2, 
             angle = 45,
             lwd = 2,
             lty = lty)
    }
}

#subfunction for formatting node labels
.addNodeLabels <- function(nodeLables,
                           dend) {
    #get location of nodes
    nodesXY <- get_nodes_xy(dend)
    #flip
    colnames(nodesXY) <- c("Y",
                           "X")
    #add labels
    nodesXY <- cbind(nodesXY,
                     Label = nodeLables)
    #background shapes
    points(nodesXY[,'X'][is.na(nodesXY[,'Label']) == FALSE],
           nodesXY[,'Y'][is.na(nodesXY[,'Label']) == FALSE],
           pch = 21,
           cex = 5 * ((100/length(order.dendrogram(dend)))),
           col = "black",
           bg = "grey")
    #labels
    text(nodesXY[,'X'],
         nodesXY[,'Y'],
         nodesXY[,'Label'],
         cex = 1 * (100/length(order.dendrogram(dend))))
}

#subfunction for plotting single hierarchy
.plotHierarchy <- function(hierarchy,
                           solution,
                           extraSplits,
                           title,
                           nodeLabels,
                           realClasses,
                           outputDir) {
    #convert to dendrogram
    dend <- as.dendrogram(hierarchy@tree)
    #colour mapping (by cluster)
    suppressWarnings(dend <- color_branches(dend,
                             clusters = unlist(solution)[order.dendrogram(dend)],
                             col = carto_pal(max(unlist(solution)),
                                             "Safe")))
  #add real class labels
    if (is.null(realClasses) == FALSE) {
        labels(dend) <- realClasses[order.dendrogram(dend)]
    }
    labels_cex(dend) <- 3 * 100/length(order.dendrogram(dend))
    #initialize pdf if required
    if (is.null(outputDir) == FALSE) {
        pdf(file = paste0(outputDir,
                          "/",
                          title,
                          ".pdf"),
                   height = 50,
                   width = 25)
    }
    #plot
    dend %>% plot(horiz = TRUE,
                  main = title,
                  cex.main = 2)
    #add rectangles for extra splits
    for (i in seq_along(extraSplits)) {
        .highlightExtraSplit(dendrogram = dend,
                             extraSplit = extraSplits[[i]],
                             lty = i+1)
    }
    #add node labels if required
    if (is.null(nodeLabels) == FALSE) {
        .addNodeLabels(nodeLabels,
                       dend)
    }
    #save pdf if required
    if (is.null(outputDir) == FALSE) {
        dev.off()
    }
}
