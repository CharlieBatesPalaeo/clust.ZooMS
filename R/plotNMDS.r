#' Function
#' 
#' 

#' @export
# generic function
plotNMDS <- function(matrices,
                     finalSolutions,
                     distanceMetric = "euclidean",
                     realClasses = "unknown",
                     title = "Final Solution",
                     outputDir = NULL) {
  message(paste("ERROR: 'matrices' and 'finalSolutions'", 
                "must be of class 'peakOccuranceMatrix'/'peakOccuranceMatrixList'",
                "\n",
                "      and 'finalClusteringSolution'/'FinalClusteringSolutionlist'",
                "respectively"))
}

#method for single dataset
setMethod("plotNMDS",
          signature = c(matrices = "peakOccuranceMatrix",
                        finalSolutions = "finalClusteringSolution"),
          definition = function(matrices,
                                finalSolutions,
                                distanceMetric,
                                realClasses,
                                title,
                                outputDir) {
    #compute and format
    nmds <- .formatNMDS(matrix = matrices,
                        solution = finalSolutions,
                        distanceMetric = distanceMetric,
                        realClasses = realClasses)
    #plot
    .plotNMDS(nmdsData = nmds,
              title = title,
              outputDir = outputDir)
})

#method for multiple datasets
setMethod("plotNMDS",
          signature = c(matrices = "peakOccuranceMatrixList",
                        finalSolutions = "finalClusteringSolutionList"),
          definition = function(matrices,
                                finalSolutions,
                                distanceMetric,
                                realClasses,
                                title,
                                outputDir) {
    #format titles
    if (all(title == "Final Solution")) {
        title = hierarchies@names
    }
    #error if invalid title input
    if (length(title) != length(matrices@matrices)) {
        stop(paste("ERROR: incorrect number of",
                      "names specified"))
    }
    #for all datasets
    for (i in seq_along(matrices@matrices)) {
        #if real classes specified
        if (class(realClasses) != "character") {
            plotNMDS(matrices = matrices@matrices[[i]],
                 finalSolutions = finalSolutions@solutions[[i]],
                 realClasses = realClasses@data[[i]],
                 outputDir = outputDir,
                 title = title[[i]])
        #if not
        } else {
            plotNMDS(matrices = matrices@matrices[[i]],
                    finalSolutions = finalSolutions@solutions[[i]],
                    outputDir = outputDir,
                    title = title[[i]]) 
        }     
    }
})

#subfunction for computing and formatting ndms data
.formatNMDS <- function(matrix,
                        solution,
                        distanceMetric,
                        realClasses) {
    #convert matrix to numeric
    m <- matrix[,2:(ncol(matrix)-1)]
    m <- matrix(as.numeric(m), ncol = ncol(m))
    #set seed for reproducibility
    set.seed(123)
    #perform nmds
    nmds <- metaMDS(m,
                    distance = distanceMetric,
                    trymax = 200)
    #format for plotting
    nmds <- data.frame(Sample = matrix[,1],
                       scores(nmds)$sites,
                       Cluster = as.character(solution@solution),
                       Class = realClasses)
    #add columns for extra splits
    for (i in seq_along(solution@extraSplits)) {
        nmds <- cbind(nmds,
                      solution@extraSplits[[i]])
        colnames(nmds)[ncol(nmds)] <- paste0("split",
                                             i)
    }
    #return dataframe
    return(nmds)
}

#subfunction for plotting
.plotNMDS <- function(nmdsData,
                      title,
                      outputDir) {
    #colour mapping
    colNum <- max(as.numeric(nmdsData$Cluster))
    #initialize pdf if required
    if (is.null(outputDir) == FALSE) {
        pdf(file = paste0(outputDir,
                          "/",
                          title,
                          ".pdf"),
                   height = 10,
                   width = 10)
    }
    #initialise plot
    p <- ggplot(data = nmdsData,
                aes(x = NMDS1,
                    y = NMDS2,
                    colour = Cluster,
                    fill = Cluster))
    #add points
    p <- p + geom_point(aes(shape = Class)) +
             scale_shape_manual(values = seq_along(unique(nmdsData$Class)))
    #add cluster elipses
    p <- p + stat_ellipse(geom = 'polygon', alpha = 0.4)
    #add elipses for extra splits
    shapePairs <- list(c(0,5),
                       c(2,6),
                       c(1,10))
    for (i in seq_along(nmdsData)[seq_along(nmdsData) > 5]) {
        p <- p + geom_point(data = nmdsData[nmdsData[,i] == 1,],
                            colour = "black",
                            shape = shapePairs[[i-5]][1],
                            size = 5,
                            show_guide = FALSE) +
                geom_point(data = nmdsData[nmdsData[,i] == 2,],
                            colour = "black",
                            shape = shapePairs[[i-5]][2],
                            size = 5,
                            show_guide = FALSE)
    }
    #add formatting arguments
    p <- p + theme_classic() +
             ggtitle(title) +
             theme(plot.title = element_text(hjust = 0.5,
                                             size = 14)) +
             scale_colour_manual(values = carto_pal(colNum,"Safe")) +
             scale_fill_manual(values = carto_pal(colNum,"Safe"))
    plot(p)
    #save pdf if required
    if (is.null(outputDir) == FALSE) {
        dev.off()
    }
}