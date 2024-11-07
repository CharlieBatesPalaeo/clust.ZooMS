#' Function
#' 

@export
#generic function#
plotHierarchies <- function(hierarchies,
                            finalSolutions,
                            title = "Final Solution",
                            ...) {
  message(paste("ERROR: 'hierarchies' and 'selectedSolutions' must be of class 'hierarchy'/",
                "\n",
                "      'hierarchyList' and 'selectedSolutions'/'selectedSolutionsList'", 
                "respectively"))
}

#single dataset method

#multiple dataset method

#subfunction for formatting rectangles around extraSplits
.highlightExtraSplit <- function(tree, extraSplit, lty) {
  #convert tree to dendrogram#
  dendrogram <- as.dendrogram(tree)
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
  mergeHeights <- as.matrix(cophenetic(tree))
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
         lwd = 0.5,
         lty = lty)
  }
}

#subfunction for formatting node labels
.addNodeLabels <- function(nodeLables,
                           hierarchy) {
    #get location of nodes
    nodesXY <- get_nodes_xy(as.dendrogram(hierarchy))
    colnames(nodesXY) <- c("X",
                           "Y")
    #add labels
    nodesXY <- cbind(nodesXY,
                     Label = nodeLables)
    #background shapes
    points(nodesXY[,'X'],
           nodesXY[,'Y'],
           pch = 16,
           cex = 3,
           col = "grey")
    points(nodesXY[,'X'],
           nodesXY[,'Y'],
           pch = 21,
           cex = 3,
           col = "black")
    #labels
    text(nodesXY[,'X'],
         nodesXY[,'Y'],
         nodesXY[,'Label'],
         cex = 0.75)
}

#subfunction for plotting single hierarchy
.plotHierarchy <- function(hierarchy,
                           solution,
                           extraSplits,
                           title,
                           addNodeLabels = FALSE,
                           realClasses = NULL,
                           outputDir = NULL) {
    #convert to dendrogram
    dend <- as.dendrogram(hierarchy@tree)
    #colour mapping (by cluster)
    dend <- color_branches(dend,
                           clusters = unlist(solution)[order.dendrogram(dend)],
                           col = carto_pal(max(unlist(solution)),
                                           "Safe"))
  #add real class labels
    if (is.null(realClasses) == FALSE) {
        labels(dend) <- realClasses[order.dendrogram(dend)]
    }
    #initialize pdf if required
    if (is.null(outputDir) == FALSE) {
        pdf(file = outputDir,
                   height = 12,
                   width = 3)
    }
    #plot
    dend %>% plot(horiz = TRUE,
                  main = title,
                  cex.main = 2)
    #add rectangles for extra splits
    for (i in seq_along(extraSplits)) {
        .highlightExtraSplit(tree = hierarchy,
                             extraSplit = extraSplits[[i]],
                             lty = i+1)
    }
    #add node labels if required
    if (addNodeLabels == TRUE) {
        .addNodeLabels(nodeLabels)
    }
}