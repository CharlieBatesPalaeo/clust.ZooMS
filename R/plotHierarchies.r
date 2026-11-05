#' Display Final Clustering Solutions on top of Hierarchies
#' 
#' This function maps final clustering solutions onto hierarchies as a colour axis
#'  (one colour per cluster).
#' 
#' @param hierarchies An object of class 'hierarchy' or 'hierarchyList' (outputs
#'  of [hierarchicalClustering()]).
#' @param finalSolutions An object of class [finalClusteringSolution()] or
#'  [finalClusteringSolutionList()] (outputs of [getFinalSolution()]).
#' @param title A character string or vector listing the titles for hierarchies
#'  being plotted. Must be of equal length to the number of datasets. Defaults to
#' 'Final Solution' for a single dataset and 'names' slot of the inputted
#'  hierarchiesList object (names of .csv files read by [readPeakMatrices()])
#'  for multiple datasets.
#' @param nodeLabels (OPTIONAL) An object of class [clusteringSolutions()]
#'  or [clusteringSolutionsList()] (only 'nodeLabels' slot for dataset(s) is used).
#'  Defaults to NULL (no labels plotted).
#' @param spectraLabels (OPTIONAL) An object of class [spectraLabels()] or
#'  [spectraLabelsList()]. Contains either sample names or manual identifications
#'  (see [getSpectraLabels()]). Defaults to NULL (labels describe spectra
#'  no. in dataset).
#' @param outputDir (OPTIONAL) A path. specifies where to save PDF versions of plots.
#'  Defaults to NULL (plots are not saved automatically, and must be saved via
#'  your plot window instead).
#' @param pal Character vector of colours used for clusters.
#' @param circlize Logical. If TRUE, draw circular dendrograms.
#' 
#' @return NULL (plots are not returned as objects).
#' 
#' @details Final clusters are mapped onto underlying hierarchies as a colour variable.
#'  Extra splits are highlighted with red boxes (multiple line types in multiple
#'  extra splits need to be displayed).
#' 
#' @examples
#' \dontrun{
#' plotHierarchies(hierarchies = hierarchy,
#'                           finalSolutions = finalSolution)
#' 
#' plotHierarchies(hierarchies = hierarchies,
#'                 finalSolutions = finalSolutions,
#'                 title = c("dataset1", "dataset2"),
#'                 nodeLabels = clusteringSolutions,
#'                 spectraLabels = spectraLabels)
#' 
#' plotHierarchies(hierarchies = hierarchy, 
#'                 finalSolutions = finalSolution,
#'                 outputDir = outputDir)
#' }

#' @importFrom graphics par points rect text
#' @importFrom grDevices dev.off pdf
#' @importFrom stats as.dendrogram
#' @importFrom stats order.dendrogram
#' @export
#generic function#
plotHierarchies <- function(hierarchies,
                            finalSolutions,
                            title = "Final Solution",
                            nodeLabels = NULL,
                            spectraLabels = NULL,
                            outputDir = NULL,
                            pal = c("#f3c300", "#875692", "#f38400", "#a1caf1",
                                    "#be0032", "#c2b280", "#848482", "#008856",
                                    "#e68fac", "#0067a5", "#f99379", "#604e97",
                                    "#f6a600", "#b3446c", "#dcd300", "#882d17",
                                    "#8db600", "#654522", "#e25822", "#2b3d26"),
                            circlize = FALSE) {
  message(paste("ERROR: 'hierarchies' and 'finalSolutions' must be of class 'hierarchy'/",
                "\n",
                "      'hierarchyList' and 'finalClusteringSolution'/'finalClusteringSolutionList'", 
                "respectively"))
}

#single dataset method
#' @rdname plotHierarchies
setMethod("plotHierarchies",
          signature = c(hierarchies = "hierarchy",
                        finalSolutions = "finalClusteringSolution"),
          definition = function(hierarchies,
                                finalSolutions,
                                title,
                                nodeLabels,
                                spectraLabels,
                                outputDir,
                                pal,
                                circlize) {
    #plot with node labels
    if (is.null(nodeLabels) == FALSE) {
        .plotHierarchy(hierarchy = hierarchies,
                       solution = finalSolutions@solution,
                       extraSplits = finalSolutions@extraSplits,
                       title = title,
                       nodeLabels = nodeLabels@nodeLabels,
                       spectraLabels = spectraLabels,
                       outputDir = outputDir,
                       pal,
                       circlize)    
    #plot without node labels
    } else {
        .plotHierarchy(hierarchy = hierarchies,
                       solution = finalSolutions@solution,
                       extraSplits = finalSolutions@extraSplits,
                       title = title,
                       nodeLabels = nodeLabels,
                       spectraLabels = spectraLabels,
                       outputDir = outputDir,
                       pal,
                       circlize)    
    }
})

#multiple dataset method
#' @rdname plotHierarchies
setMethod("plotHierarchies",
          signature = c(hierarchies = "hierarchyList",
                        finalSolutions = "finalClusteringSolutionList"),
          definition = function(hierarchies,
                                finalSolutions,
                                title,
                                nodeLabels,
                                spectraLabels,
                                outputDir,
                                pal,
                                circlize) {
    #format titles
    if (all(title == "Final Solution")) {
        title = hierarchies@names
    }
    #error if invalid title input
    if (length(title) != length(hierarchies@hierarchies)) {
        stop(paste("ERROR: incorrect number of",
                      "names specified"))
    }
    #format spectra labels
    if (is.null(spectraLabels) == FALSE) {
        spectraLabels <- lapply(spectraLabels@data, function(x) {return(x)})
    }
    #for all datasets
    for (i in seq_along(hierarchies@hierarchies)) {
        #if node labels
        if (is.null(nodeLabels) == FALSE) {
            plotHierarchies(hierarchies = hierarchies@hierarchies[[i]],
                            finalSolutions = finalSolutions@solutions[[i]],
                            nodeLabels = nodeLabels@solutionsList[[i]],
                            spectraLabels = spectraLabels[[i]],
                            title = title[[i]],
                            outputDir = outputDir,
                            pal,
                            circlize)
        #if not
        } else {
            plotHierarchies(hierarchies = hierarchies@hierarchies[[i]],
                            finalSolutions = finalSolutions@solutions[[i]],
                            nodeLabels = nodeLabels,
                            spectraLabels = spectraLabels[[i]],
                            title = title[[i]],
                            outputDir = outputDir,
                            pal,
                            circlize)      
        }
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
    if (max(c(endOfSplit1, endOfSplit2)) < length(orderedLabels)) {
        orderedLabels[(max(c(endOfSplit1, endOfSplit2))+1):length(orderedLabels)] <- 3
    }
    #get boundaries between clusters#
    clusterHeights <- table(orderedLabels)[unique(orderedLabels) + 1]
    ClusterBoundaries <- c(0, cumsum(clusterHeights)) 
    ##get boundaries for rectangles##
    #get right boundary (same for both)#
    rectLimitR <- 0
    #get left boundary (same for both)#
    subdend <- dendextend::find_dendrogram(dendrogram, which(extraSplit %in% c(1,2)))
    rectLimitL <- dendextend::get_nodes_xy(subdend)[1,2]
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
    nodesXY <- dendextend::get_nodes_xy(dend)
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
                           spectraLabels,
                           outputDir,
                           pal,
                           circlize) {
    #palette
    #pal <- c("#f3c300", "#875692", "#f38400", "#a1caf1",
    #         "#be0032", "#c2b280", "#848482", "#008856",
    #         "#e68fac", "#0067a5", "#f99379", "#604e97",
    #         "#f6a600", "#b3446c", "#dcd300", "#882d17",
    #         "#8db600", "#654522", "#e25822", "#2b3d26")
    #convert to dendrogram
    if (class(hierarchy@tree)[1] == "hdbscan") {
        dend <- as.dendrogram(hierarchy@tree$hc)  
    } else {
       dend <- as.dendrogram(hierarchy@tree)        

    }
    #dendrogram with original labels preserved (for plotting of extraSplits)
    dend_old <- dend
    #colour mapping (by cluster)
    suppressWarnings(dend <- dendextend::color_branches(dend,
                             clusters = unlist(solution)[order.dendrogram(dend)],
                             col = pal))
  #add real class labels
    if (is.null(spectraLabels) == FALSE) {
        dend <- dendextend::set(dend,
                                "labels",
                                spectraLabels[order.dendrogram(dend)])
    }
    dendextend::labels_cex(dend) <- 3 * 100/length(order.dendrogram(dend))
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
    par(mar = c(5,5,5,(40/((length(order.dendrogram(dend))/100)))))
    #circle if requested
    if (circlize == TRUE) {
        dendextend::circlize_dendrogram(dend,
                    labels_track_height = NA,
                    dend_track_height = 0.5)
    #verticle hierarchy otherwise
    } else {
        plot(dend,
             horiz = TRUE,
             main = title,
             cex.main = 2)
    }
    #add rectangles for extra splits
    for (i in seq_along(extraSplits)) {
        .highlightExtraSplit(dendrogram = dend_old,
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
